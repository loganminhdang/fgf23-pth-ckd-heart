"""Relation of measured FGF23 to eGFR, phosphate and PTH.

Writes outputs/tables/table_s4_fgf23_assay_validity.csv (Supplementary Table 8A).

Run from the repository root:  python code/12_fgf23_assay_validity.py

Uses all 865 visits of the 200 participants. Values below the limit of
quantification keep their extrapolated concentrations, as in the primary
analysis; one row repeats the eGFR correlation without them. Needs only numpy
and pandas.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "outputs" / "tables"
OUT.mkdir(parents=True, exist_ok=True)


def spearman(df, a, b):
    x = df[[a, b]].dropna()
    return x[a].rank().corr(x[b].rank()), len(x)


def ols_cluster(y, X, groups):
    """OLS with group-clustered standard errors, using statsmodels' small-sample correction G/(G-1) * (n-1)/(n-k)."""
    xtx_inv = np.linalg.inv(X.T @ X)
    beta = xtx_inv @ X.T @ y
    resid = y - X @ beta
    meat = np.zeros((X.shape[1], X.shape[1]))
    for g in np.unique(groups):
        idx = groups == g
        score = X[idx].T @ resid[idx]
        meat += np.outer(score, score)
    n, k = X.shape
    n_groups = len(np.unique(groups))
    cov = xtx_inv @ meat @ xtx_inv * (n_groups / (n_groups - 1)) * ((n - 1) / (n - k))
    return beta, np.sqrt(np.diag(cov))


def egfr_slope(df, fixed_effects):
    m = df.dropna(subset=["log10_fgf23", "eGFR"] + fixed_effects)
    dummies = pd.get_dummies(m[fixed_effects].astype(str), drop_first=True).astype(float)
    X = np.column_stack([np.ones(len(m)), m["eGFR"].to_numpy() / 10.0, dummies.to_numpy()])
    # Drop collinear columns.
    _, r = np.linalg.qr(X)
    X = X[:, np.abs(np.diag(r)) > 1e-8]
    beta, se = ols_cluster(m["log10_fgf23"].to_numpy(), X, m["Patient_ID"].to_numpy())
    lo, hi = beta[1] - 1.96 * se[1], beta[1] + 1.96 * se[1]
    pct = lambda b: 100.0 * (10.0 ** b - 1.0)
    return pct(beta[1]), pct(lo), pct(hi), len(m)


def main():
    visits = pd.read_csv(DATA / "visits.csv")
    lab = pd.read_csv(DATA / "lab_linked_v2.csv").drop_duplicates(["pid", "tp"])
    d = visits.merge(lab, left_on=["Patient_ID", "Visit"], right_on=["pid", "tp"], how="left")
    d["log10_fgf23"] = np.log10(d["FGF23"])
    d["below_limit"] = d["limit"].eq("below")

    rows = []

    rho, n = spearman(d, "FGF23", "eGFR")
    rows.append(("Spearman correlation with eGFR, all visits", n, f"{rho:.2f}"))
    for visit, g in d.groupby("Visit"):
        rho, n = spearman(g, "FGF23", "eGFR")
        rows.append((f"Visit {visit}", n, f"{rho:.2f}"))
    rho, n = spearman(d[~d["below_limit"]], "FGF23", "eGFR")
    rows.append(("Quantifiable values only", n, f"{rho:.2f}"))

    for marker, label in (("Phosphate", "phosphate"), ("PTH", "PTH")):
        rho, n = spearman(d, "FGF23", marker)
        rows.append((f"Spearman correlation with {label}, all visits", n, f"{rho:.2f}"))

    bins = [0, 30, 45, 60, np.inf]
    labels = ["eGFR <30", "eGFR 30-44", "eGFR 45-59", "eGFR >=60"]
    d["egfr_category"] = pd.cut(d["eGFR"], bins=bins, labels=labels, right=False)
    med = d.groupby("egfr_category", observed=True)["FGF23"].agg(["median", "count"])
    for label in reversed(labels):
        rows.append((f"Median FGF23 (pg/ml), {label}", int(med.loc[label, "count"]), f"{med.loc[label, 'median']:.1f}"))

    est, lo, hi, n = egfr_slope(d, ["Visit"])
    rows.append(("Difference in FGF23 per 10 ml/min/1.73 m2 higher eGFR, visit-adjusted", n, f"{est:.1f}% ({lo:.1f}% to {hi:.1f}%)"))
    est, lo, hi, n = egfr_slope(d, ["Visit", "batch"])
    rows.append(("Difference in FGF23 per 10 ml/min/1.73 m2 higher eGFR, visit- and batch-adjusted", n, f"{est:.1f}% ({lo:.1f}% to {hi:.1f}%)"))

    table = pd.DataFrame(rows, columns=["Measure", "n (visits)", "Value (95% CI)"])
    table.to_csv(OUT / "table_s4_fgf23_assay_validity.csv", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
