#!/usr/bin/env python3
"""PTH1R alongside the FGF-receptor genes, and detection per donor.

Reads the extraction cache (metadata.npz, expr_X.npz) written by 02_extract.py
with PTH1R among the genes, and writes to <outdir>:
  celltype_detection.csv      detection (% of nuclei with any transcript) and mean
                              expression by cell type, all cached genes
  vcm_by_stratum.csv          ventricular cardiomyocytes by study, chemistry, region and disease
  vcm_chaffin_by_disease.csv  ventricular cardiomyocytes in Chaffin et al., by disease
  vcm_donor_detection.csv     per-donor detection in ventricular cardiomyocytes
                              (donors with at least MIN_NUCLEI such nuclei)
  vcm_donor_summary.csv       distribution of per-donor detection, by gene

Needs numpy and pandas only.
usage: python3 05_pth1r_and_donors.py <cache> <outdir>
"""
import os
import sys

import numpy as np
import pandas as pd

VCM = "regular ventricular cardiac myocyte"
MIN_NUCLEI = 100
ORDER = ["FGFR1", "FGFR2", "FGFR3", "KLB", "KL", "FGFR4", "FGF23", "PTH1R"]


def load(cache):
    z = np.load(os.path.join(cache, "metadata.npz"), allow_pickle=True)
    n = int(z["n_cells"])
    cols = [str(c) for c in z["columns"]]
    meta = pd.DataFrame({c: pd.Categorical.from_codes(z[f"{c}__code"], categories=[str(x) for x in z[f"{c}__cat"]])
                         for c in cols})
    e = np.load(os.path.join(cache, "expr_X.npz"), allow_pickle=True)
    genes = [str(g) for g in e["genes"]]
    vals = {}
    for g in genes:
        v = np.zeros(n, dtype=np.float32)
        v[e[f"{g}__cells"]] = e[f"{g}__vals"]
        vals[g] = v
    return meta, vals, [g for g in ORDER if g in genes], n


def summarise(meta, vals, genes, keys, mask=None):
    m = meta if mask is None else meta[mask]
    idx_all = np.flatnonzero(mask) if mask is not None else np.arange(len(meta))
    rows = []
    for name, ix in m.groupby(keys, observed=True).indices.items():
        name = name if isinstance(name, tuple) else (name,)
        rows_ix = idx_all[ix]
        row = dict(zip(keys, name))
        row["n_nuclei"] = len(rows_ix)
        for g in genes:
            v = vals[g][rows_ix]
            row[f"{g}_pct"] = 100.0 * np.count_nonzero(v) / len(v)
            row[f"{g}_mean"] = float(v.mean())
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    cache, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    meta, vals, genes, n = load(cache)
    assert n == 2479674 and len(meta) == n, n
    ct = "cell_type__ontology_label"

    # 1. By cell type
    by_ct = summarise(meta, vals, genes, [ct]).sort_values("n_nuclei", ascending=False)
    by_ct.to_csv(os.path.join(out, "celltype_detection.csv"), index=False)
    v = by_ct[by_ct[ct] == VCM].iloc[0]
    assert v["n_nuclei"] == 724971, v["n_nuclei"]
    assert abs(v["FGFR4_pct"] - 0.061) < 0.001 and abs(v["FGFR1_pct"] - 40.6) < 0.05, (v["FGFR4_pct"], v["FGFR1_pct"])

    # 2. Ventricular cardiomyocytes by stratum
    vmask = (meta[ct].astype(str) == VCM).to_numpy()
    parts = []
    for key in ["study", "library_preparation_protocol__ontology_label", "organ__ontology_label",
                "disease__ontology_label"]:
        t = summarise(meta, vals, genes, [key], vmask).rename(columns={key: "group"})
        t.insert(0, "stratum", key)
        parts.append(t)
    pd.concat(parts).to_csv(os.path.join(out, "vcm_by_stratum.csv"), index=False)
    cmask = vmask & (meta["study"].astype(str) == "Chaffin").to_numpy()
    summarise(meta, vals, genes, ["disease__ontology_label"], cmask).to_csv(
        os.path.join(out, "vcm_chaffin_by_disease.csv"), index=False)

    # 3. Per donor, ventricular cardiomyocytes
    d = summarise(meta, vals, genes, ["donor_id"], vmask)
    d = d[d["n_nuclei"] >= MIN_NUCLEI].copy()
    d.to_csv(os.path.join(out, "vcm_donor_detection.csv"), index=False)
    rows = []
    for g in genes:
        p = d[f"{g}_pct"]
        rows.append({"gene": g, "donors": len(d), "median_pct": p.median(), "q1_pct": p.quantile(0.25),
                     "q3_pct": p.quantile(0.75), "min_pct": p.min(), "max_pct": p.max(),
                     "donors_zero": int((p == 0).sum()), "donors_above_0.5pct": int((p > 0.5).sum()),
                     "donors_above_1pct": int((p > 1).sum())})
    s = pd.DataFrame(rows)
    s.to_csv(os.path.join(out, "vcm_donor_summary.csv"), index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    show = [ct, "n_nuclei"] + [f"{g}_pct" for g in genes]
    print(by_ct[show].round(3).to_string(index=False))
    print()
    print(pd.concat(parts)[["stratum", "group", "n_nuclei", "FGFR1_pct", "FGFR4_pct", "PTH1R_pct"]].round(3).to_string(index=False))
    print()
    print(summarise(meta, vals, genes, ["disease__ontology_label"], cmask)[["disease__ontology_label", "n_nuclei", "FGFR1_pct", "FGFR4_pct", "PTH1R_pct"]].round(3).to_string(index=False))
    print()
    print(s.round(3).to_string(index=False))
    print("\nVCM mean expression (X):", {g: round(float(v[f"{g}_mean"]), 4) for g in genes})


if __name__ == "__main__":
    main()
