#!/usr/bin/env python3
"""Regression-dilution correction of the FGF23 and PTH associations with LV mass index.

Reliability ratio lambda = var(usual) / var(measured): the intraclass
correlation of log10 FGF23 (or log10 PTH) across visits after removing the
model covariates; all within-participant variation counts as error. Corrected
estimates are observed / lambda, with 95% intervals from a participant-level
cluster bootstrap that re-estimates both the regression and lambda. Also fits
the FGF23 model with the prespecified covariates.

Needs numpy and pandas only. Reads data/visits.csv and data/lab_linked_v2.csv;
writes outputs/13_fgf23_measurement_error.csv.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / "data", ROOT / "outputs"
PRIMARY = ["Age", "male", "BMI", "SBP", "DBP", "Heart_rate", "eGFR"]
PRESPEC = ["Age", "male", "BMI", "SBP", "eGFR"]
Z = 1.959964
B = 2000
SEED = 20261202


def ols_cluster(y, X, g):
    """OLS with cluster-robust SEs (statsmodels' small-sample correction)."""
    n, k = X.shape
    XtX_inv = np.linalg.inv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    r = y - X @ beta
    groups, inv = np.unique(g, return_inverse=True)
    U = np.zeros((len(groups), k))
    np.add.at(U, inv, X * r[:, None])
    meat = U.T @ U
    G = len(groups)
    V = XtX_inv @ meat @ XtX_inv * (G / (G - 1)) * ((n - 1) / (n - k))
    return beta, np.sqrt(np.diag(V))


def design(d, cols, fe=None):
    parts = [np.ones(len(d))] + [d[c].to_numpy(float) for c in cols]
    X = np.column_stack(parts)
    if fe is not None:
        dummies = pd.get_dummies(d[fe], drop_first=True).to_numpy(float)
        X = np.column_stack([X, dummies])
    return X


def icc(values, groups):
    """One-way random-effects ICC (method of moments, unbalanced groups)."""
    df = pd.DataFrame({"v": values, "g": groups})
    k = df["g"].nunique()
    N = len(df)
    ni = df.groupby("g").size().to_numpy()
    grand = df["v"].mean()
    means = df.groupby("g")["v"].transform("mean")
    ssw = ((df["v"] - means) ** 2).sum()
    gm = df.groupby("g")["v"].mean().to_numpy()
    ssb = (ni * (gm - grand) ** 2).sum()
    msw = ssw / (N - k)
    msb = ssb / (k - 1)
    n0 = (N - (ni ** 2).sum() / N) / (k - 1)
    s2b = max((msb - msw) / n0, 0.0)
    return s2b / (s2b + msw)


def reliability(allv, col, covs, fe=None):
    m = allv.dropna(subset=[col] + covs + ([fe] if fe else []))
    X = design(m, covs, fe)
    y = m[col].to_numpy(float)
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    return icc(y - X @ beta, m["Patient_ID"].to_numpy())


def slope(echo, col, covs, scale=1.0):
    m = echo.dropna(subset=[col, "LVMI"] + covs)
    X = design(m, covs)
    X = np.column_stack([X[:, :1], m[col].to_numpy(float) / scale, X[:, 1:]])
    beta, se = ols_cluster(m["LVMI"].to_numpy(float), X, m["Patient_ID"].to_numpy())
    return beta[1], se[1], len(m), m["Patient_ID"].nunique()


def main():
    v = pd.read_csv(DATA / "visits.csv")
    lab = pd.read_csv(DATA / "lab_linked_v2.csv").drop_duplicates(["pid", "tp"])
    v = v.merge(lab[["pid", "tp", "batch"]], left_on=["Patient_ID", "Visit"],
                right_on=["pid", "tp"], how="left")
    sex = v["Sex"].str.strip().str.lower()
    v["male"] = (sex == "male").astype(int)
    for c in ["Age", "BMI", "SBP", "DBP", "Heart_rate", "eGFR", "PTH", "FGF23", "LVMI"]:
        v[c] = pd.to_numeric(v[c], errors="coerce")
    v["logFGF23"] = np.log10(v["FGF23"])
    v["logPTH"] = np.log10(v["PTH"])
    echo = v[v["LVMI"].notna()].copy()
    assert len(echo) == 523, len(echo)

    rows = []

    def add(label, est, lo, hi, n="", pts="", note=""):
        rows.append({"quantity": label, "estimate": est, "ci_low": lo, "ci_high": hi,
                     "n": n, "patients": pts, "note": note})

    # 1. Primary FGF23 model, then the prespecified set
    b, se, n, p = slope(echo, "logFGF23", PRIMARY)
    assert abs(b - (-0.12)) < 0.01 and abs(b - Z * se - (-2.07)) < 0.01, (b, se)
    add("FGF23, primary covariates (per 10-fold)", b, b - Z * se, b + Z * se, n, p, "reproduces Table 8B")
    b2, se2, n2, p2 = slope(echo, "logFGF23", PRESPEC)
    add("FGF23, prespecified covariates (per 10-fold)", b2, b2 - Z * se2, b2 + Z * se2, n2, p2,
        "age, sex, BMI, systolic BP, eGFR")

    # 2. Per-SD estimates (SD over the 523 echocardiograms)
    sd_f = echo["logFGF23"].std()
    sd_p = echo["logPTH"].std()
    bf, sef, _, _ = slope(echo, "logFGF23", PRIMARY, sd_f)
    bp, sep, _, _ = slope(echo, "logPTH", PRIMARY, sd_p)
    add("FGF23 per SD, observed", bf, bf - Z * sef, bf + Z * sef, note="SD of log10 FGF23 = %.3f" % sd_f)
    add("PTH per SD, observed", bp, bp - Z * sep, bp + Z * sep, note="SD of log10 PTH = %.3f" % sd_p)

    # 3. Reliability: ICC of covariate-residualised log values, all visits
    lam_f = reliability(v, "logFGF23", PRIMARY)
    lam_fb = reliability(v, "logFGF23", PRIMARY, fe="batch")
    lam_p = reliability(v, "logPTH", PRIMARY)
    raw_f = icc(v.dropna(subset=["logFGF23"])["logFGF23"].to_numpy(), v.dropna(subset=["logFGF23"])["Patient_ID"].to_numpy())
    raw_p = icc(v.dropna(subset=["logPTH"])["logPTH"].to_numpy(), v.dropna(subset=["logPTH"])["Patient_ID"].to_numpy())

    # 4. Cluster bootstrap of corrected estimates
    rng = np.random.default_rng(SEED)
    ids = v["Patient_ID"].unique()
    pos = {pid: np.flatnonzero(v["Patient_ID"].to_numpy() == pid) for pid in ids}
    boot = {k: [] for k in ["lam_f", "lam_fb", "lam_p", "f10", "f10b", "fsd", "psd"]}
    for _ in range(B):
        pick = rng.choice(ids, size=len(ids), replace=True)
        rows_idx = np.concatenate([pos[pid] for pid in pick])
        new_id = np.concatenate([np.full(len(pos[pid]), j) for j, pid in enumerate(pick)])
        vb = v.iloc[rows_idx].copy()
        vb["Patient_ID"] = new_id
        eb = vb[vb["LVMI"].notna()]
        lf, lfb, lp = (reliability(vb, "logFGF23", PRIMARY), reliability(vb, "logFGF23", PRIMARY, fe="batch"),
                       reliability(vb, "logPTH", PRIMARY))
        f10 = slope(eb, "logFGF23", PRIMARY)[0]
        fsd = slope(eb, "logFGF23", PRIMARY, sd_f)[0]
        psd = slope(eb, "logPTH", PRIMARY, sd_p)[0]
        for k, val in zip(boot, [lf, lfb, lp, f10 / lf, f10 / lfb, fsd / lf, psd / lp]):
            boot[k].append(val)
    q = {k: np.percentile(np.array(x), [2.5, 97.5]) for k, x in boot.items()}

    add("Reliability of log10 FGF23 (ICC, covariate-adjusted)", lam_f, *q["lam_f"], note="raw ICC %.3f" % raw_f)
    add("Reliability of log10 FGF23 (ICC, covariate- and batch-adjusted)", lam_fb, *q["lam_fb"])
    add("Reliability of log10 PTH (ICC, covariate-adjusted)", lam_p, *q["lam_p"], note="raw ICC %.3f" % raw_p)
    add("FGF23 per 10-fold, corrected for reliability", b / lam_f, *q["f10"], note="bootstrap %d" % B)
    add("FGF23 per 10-fold, corrected (batch-adjusted reliability)", b / lam_fb, *q["f10b"], note="bootstrap %d" % B)
    add("FGF23 per SD, corrected", bf / lam_f, *q["fsd"], note="bootstrap %d" % B)
    add("PTH per SD, corrected", bp / lam_p, *q["psd"], note="bootstrap %d" % B)
    # Non-bootstrap corrected interval
    add("FGF23 per 10-fold, corrected, CI divided by reliability", b / lam_f, (b - Z * se) / lam_f, (b + Z * se) / lam_f)

    OUT.mkdir(exist_ok=True)
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "13_fgf23_measurement_error.csv", index=False)
    pd.set_option("display.width", 250)
    print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
