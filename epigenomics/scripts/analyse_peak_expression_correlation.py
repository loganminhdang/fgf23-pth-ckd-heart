"""Correlate each deposited peak's accessibility with its locus gene's detection across cell types.

For each peak in the FGFR4 and PTH1R windows, computes the Spearman correlation
across the twelve cardiac cell types between the peak's snATAC accessibility and
the gene's Paired-Tag detection rate (Zenodo 15232790). Writes
``peak_expression_correlation.tsv``. The correlation assigns by cell-type profile
and is not evidence of physical contact.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, bootstrap

bootstrap()

import numpy as np
import pandas as pd
from scipy import stats

#: Grouped rows, excluded; the other twelve cell types are labelled identically in both assays.
GROUPED = ("vCM_eGFR_ge60", "vCM_eGFR_lt60")


def main():
    t = pd.read_csv(DERIVED / "cohort_atac_by_celltype.tsv", sep="\t",
                    index_col="cell_type")
    t = t.loc[[i for i in t.index if i not in GROUPED]]
    r = pd.read_csv(DERIVED / "cohort_rna_receptors_by_celltype.tsv", sep="\t")
    pct = r.pivot(index="cell_type", columns="gene", values="pct_positive")

    cts = [c for c in t.index if c in pct.index]
    rows = []
    for locus in ("FGFR4", "PTH1R"):
        y = pct.loc[cts, locus].values.astype(float)
        cols = sorted([c for c in t.columns if c.startswith(locus + "_")],
                      key=lambda c: int(c.split("_")[1]))
        for c in cols:
            x = t.loc[cts, c].values.astype(float)
            rho, p = stats.spearmanr(x, y)
            order = t.loc[cts, c].sort_values(ascending=False)
            rows.append(dict(locus=locus, peak=c, start=int(c.split("_")[1]),
                             rho=rho, p=p, n_cell_types=len(cts),
                             top1=order.index[0], top2=order.index[1],
                             top3=order.index[2],
                             max_signal=float(order.iloc[0])))

    out = pd.DataFrame(rows).sort_values(["locus", "start"])
    dest = DERIVED / "peak_expression_correlation.tsv"
    out.to_csv(dest, sep="\t", index=False)
    print("wrote", dest)
    for locus in ("FGFR4", "PTH1R"):
        s = out[out.locus == locus].sort_values("rho", ascending=False)
        print(f"\n{locus}: top five peaks by correlation with its own transcript")
        print(s.head(5)[["peak", "rho", "p", "top1", "top2"]].to_string(index=False))


if __name__ == "__main__":
    main()
