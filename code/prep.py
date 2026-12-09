"""Shared loading, quality control and derived variables for the analysis and figure scripts.

Reads data/visits.csv (one row per participant visit), applies the
echocardiographic quality control and adds log PTH, log FGF23, body surface
area, LVH and LV geometry. Writes nothing. Taken from the dataset as they are:
  Age    completed years at the visit
  eGFR   CKD-EPI 2021 creatinine equation without race
  BMI    weight / height squared
  RWT    2 x posterior wall thickness / LV internal dimension, in diastole
  LVMI   Devereux LV mass divided by Du Bois body surface area; blank where
         the echocardiogram fails quality control
"""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

# Covariate sets.
PRIMARY_COVS = ["Age", "male", "BMI", "SBP", "DBP", "Heart_rate", "eGFR"]
PRESPECIFIED_COVS = ["Age", "male", "BMI", "SBP", "eGFR"]
VOLUME_PROXIES = ["Weight", "Albumin", "Calcium"]

# LVH: LV mass index above 115 g/m2 in men and 95 g/m2 in women.
# Increased relative wall thickness: above 0.42.
LVH_THRESHOLD = {1: 115.0, 0: 95.0}   # key: 1 = male, 0 = female
RWT_INCREASED = 0.42

# Numeric columns of data/visits.csv. E/A is recalculated from E and A, not taken from EA_reported.
NUMERIC = ["Age", "Height", "Weight", "BMI", "SBP", "DBP", "Heart_rate",
           "Creatinine", "Calcium", "Phosphate", "Albumin", "eGFR", "PTH", "FGF23",
           "LVIDd", "LVIDs", "IVSd", "IVSs", "PWd_used", "LVMI", "RWT",
           "E", "A", "EA_reported", "e_septal", "e_lateral", "E_e_avg", "TRV", "LAVI", "GLS"]
REQUIRED = ["Patient_ID", "Visit", "Sex"] + NUMERIC

# Participant flow: the screening log is not public, so the file holds the four counts only.
FLOW_FILE = ROOT / "outputs" / "02_participant_flow.csv"
FLOW_STAGES = ["screened", "excluded_at_screening", "enrolled", "analysed"]

# FGF23 assay: calibrated range of the standard curve (pg/mL).
CALIBRATED_RANGE = (78.1, 5000.0)

# PTH assay (Architect i2000, Abbott): upper reference limit (interval 15.00-68.30 pg/mL).
PTH_UPPER_REFERENCE = 68.3

# Plausible range of each echocardiographic measurement (mm).
QC_RANGES = {"IVSd": (5, 20), "IVSs": (6, 25), "LVIDd": (30, 60), "LVIDs": (15, 45)}


def read_visits(path=None):
    df = pd.read_csv(path or DATA / "visits.csv", encoding="utf-8")
    df.columns = [c.strip() for c in df.columns]
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"data/visits.csv lacks columns {missing}")
    return df


def read_flow(path=None):
    """Participant flow counts, checked to add up."""
    flow = pd.read_csv(path or FLOW_FILE, dtype={"stage": str, "n": int})
    if list(flow.columns) != ["stage", "n"] or list(flow["stage"]) != FLOW_STAGES:
        raise ValueError("outputs/02_participant_flow.csv: unexpected layout")
    n = {stage: int(count) for stage, count in zip(flow["stage"], flow["n"])}
    if n["screened"] != n["enrolled"] + n["excluded_at_screening"] or \
            n["analysed"] != n["enrolled"]:
        raise ValueError("outputs/02_participant_flow.csv: counts do not add up")
    return n


def enrolment_counts(path=None, flow_path=None):
    flow = read_flow(flow_path)
    analysed = read_visits(path)["Patient_ID"].nunique()
    if analysed != flow["analysed"]:
        raise ValueError(f"data/visits.csv holds {analysed} participants; "
                         f"outputs/02_participant_flow.csv gives {flow['analysed']} analysed")
    return {"enrolled": flow["enrolled"], "analysed": analysed}


def load_visits(path=None):
    df = read_visits(path).copy()
    df["visit"] = pd.to_numeric(df["Visit"], errors="raise").astype(int)
    for c in NUMERIC:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    sex = df["Sex"].str.strip().str.lower()
    if not sex.isin(["male", "female"]).all():
        raise ValueError("Sex must be Male or Female in every row")
    df["male"] = (sex == "male").astype(int)

    df["logPTH"] = np.log10(df["PTH"])
    df["logFGF23"] = np.log10(df["FGF23"])
    df["PWTd"] = df["PWd_used"]
    df["FS"] = 100 * (df["LVIDd"] - df["LVIDs"]) / df["LVIDd"]   # fractional shortening, %
    df["EA"] = df["E"] / df["A"]

    # Body surface area (Du Bois); LVH by sex-specific threshold; LV geometry from LVH and RWT.
    df["BSA"] = 0.007184 * df["Height"] ** 0.725 * df["Weight"] ** 0.425
    df["lvh_threshold"] = df["male"].map(LVH_THRESHOLD)
    df["LVH"] = (df["LVMI"] > df["lvh_threshold"]).astype("Int64").where(df["LVMI"].notna())
    df["RWT_high"] = (df["RWT"] > RWT_INCREASED).astype("Int64").where(df["RWT"].notna())
    lvh = df["LVH"].fillna(-1).astype(int)
    rwt_high = df["RWT_high"].fillna(-1).astype(int)
    df["geometry"] = np.select(
        [(lvh == 0) & (rwt_high == 0), (lvh == 0) & (rwt_high == 1),
         (lvh == 1) & (rwt_high == 0), (lvh == 1) & (rwt_high == 1)],
        ["Normal geometry", "Concentric remodelling", "Eccentric hypertrophy",
         "Concentric hypertrophy"], default=None)
    return df


def echo_qc(df):
    """Return all echocardiograms and those passing quality control.

    An echocardiogram is a visit with LVIDd recorded (visits 1, 3 and 5). It
    passes when each measurement is within its QC_RANGES range (a missing IVSs is
    allowed) and LV mass index is recorded; stops if these two conditions disagree.
    """
    echo = df[df["LVIDd"].notna()].copy()
    ok = pd.Series(True, index=echo.index)
    for var, (lo, hi) in QC_RANGES.items():
        ok &= echo[var].between(lo, hi) | (echo[var].isna() & (var == "IVSs"))
    has_lvmi = echo["LVMI"].notna()
    assert (ok == has_lvmi).all(), \
        f"quality control and recorded LV mass index disagree in {int((ok != has_lvmi).sum())} echocardiograms"
    return echo, echo[ok & has_lvmi].copy()


def load_linkage(path=None):
    """Load the FGF23 assay batch of each of the 865 measurements (data/lab_linked_v2.csv).

    Columns used:
      pid, tp          participant and study visit
      batch            assay batch, B01 to B15 in the order assayed
      plate_year       year the sample was assayed
      limit, bound     "below" and the limit of quantification, for values
                       reported below it
    """
    link = pd.read_csv(path or DATA / "lab_linked_v2.csv",
                       dtype={"pid": str, "batch": str, "limit": str})
    required = {"pid", "tp", "batch", "plate_year", "limit", "bound"}
    missing = required - set(link.columns)
    if missing:
        raise ValueError(f"data/lab_linked_v2.csv lacks columns {sorted(missing)}")
    link["Patient_ID"] = pd.to_numeric(link["pid"].str.strip())
    link["visit"] = link["tp"].astype(int)
    link["run"] = link["batch"].astype(str).str.strip()
    link["limit"] = link["limit"].fillna("")
    link["plate_year"] = pd.to_numeric(link["plate_year"])
    return link.drop_duplicates(["Patient_ID", "visit"])


def cluster_ols(y, columns, groups):
    """Linear regression with small-sample-corrected patient-clustered SEs; returns coefficients (intercept first) and covariance."""
    X = np.column_stack([np.ones(len(y))] + [np.asarray(c, dtype=float) for c in columns])
    n, k = X.shape
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    residual = y - X @ beta
    bread = np.linalg.solve(X.T @ X, np.eye(k))
    bread = (bread + bread.T) / 2
    meat = np.zeros((k, k))
    for g in np.unique(groups):
        u = X[groups == g].T @ residual[groups == g]
        meat += np.outer(u, u)
    G = len(np.unique(groups))
    V = bread @ meat @ bread * (G / (G - 1)) * ((n - 1) / (n - k))
    return beta, V


def primary_frame(qc):
    """Echocardiograms with complete primary-model covariates, plus each patient's mean log10 PTH and each visit's deviation from it."""
    covs = ["logPTH", "Age", "BMI", "SBP", "DBP", "Heart_rate", "eGFR"]
    d = qc.dropna(subset=covs).copy()
    d["mean_lp"] = d.groupby("Patient_ID")["logPTH"].transform("mean")
    d["dev_lp"] = d["logPTH"] - d["mean_lp"]
    return d
