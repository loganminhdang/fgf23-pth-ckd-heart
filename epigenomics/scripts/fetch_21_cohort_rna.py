"""Receptor transcripts from the Paired-Tag RNA of Zenodo 15232790.

The deposited RNA is a Seurat object serialised with ``qs``, which has no Python
reader. A short R script written and run by this file extracts the counts; the
per-nucleus table it returns is read in Python. ``qs::qread`` loads the whole
object, so a small machine needs swap. The object is the Paired-Tag subset of
131,297 nuclei.

Writes
------
``cohort_rna_receptors_by_celltype.tsv``  detection and mean expression per type
``cohort_rna_vcm_by_band.tsv``            ventricular CM pooled within eGFR band
``cohort_rna_vcm_by_donor.tsv``           ventricular CM per donor
"""
import subprocess
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, RAW, bootstrap

bootstrap()

import numpy as np
import pandas as pd
from scipy import stats

from fgfr4lic import cohort

R_SCRIPT = """
suppressMessages({{library(qs); library(Matrix)}})
obj <- qread("{src}", nthreads = 1)
a  <- obj@assays[["RNA"]]
an <- names(attributes(a))                 # attributes(), not slotNames(): the
cnt <- if ("layers" %in% an) attr(a, "layers")[["counts"]] else attr(a, "counts")
if (is.null(dimnames(cnt)[[1]]) && "features" %in% an) {{
  dimnames(cnt) <- list(attr(attr(a, "features"), "dimnames")[[1]],
                        attr(attr(a, "cells"),    "dimnames")[[1]])
}}
genes <- intersect(c({genes}), rownames(cnt))
res <- data.frame(cell = colnames(cnt),
                  total_umi = as.numeric(Matrix::colSums(cnt)),
                  as.matrix(t(cnt[genes, , drop = FALSE])),
                  check.names = FALSE)
write.csv(res, "{counts}", row.names = FALSE)
write.csv(obj@meta.data, "{meta}", row.names = TRUE)
"""


def run_r(src, counts, meta):
    """Extract counts and metadata with R. Needs R with qs and Matrix."""
    genes = ", ".join(f'"{g}"' for g in cohort.RECEPTORS + cohort.MARKERS)
    script = RAW / "extract_rna.R"
    script.write_text(R_SCRIPT.format(src=src, genes=genes, counts=counts,
                                      meta=meta))
    subprocess.run(["Rscript", "--vanilla", str(script)], check=True)


def wilson(k, n):
    lo, hi = stats.binomtest(int(k), int(n)).proportion_ci(0.95, method="wilson")
    return 100 * lo, 100 * hi


def main():
    src = cohort.download("RNA")
    counts, meta = RAW / "rna_counts.csv", RAW / "rna_meta.csv"
    if not (counts.exists() and meta.exists()):
        run_r(src, counts, meta)

    m = pd.read_csv(meta, index_col=0, low_memory=False)
    c = pd.read_csv(counts, index_col=0, low_memory=False)
    d = m.join(c, how="inner")
    print(f"{len(d):,} nuclei with RNA, "
          f"{d['predicted.celltype'].nunique()} cell types")

    genes = [g for g in cohort.RECEPTORS if g in d.columns]
    norm = np.log1p(d[genes].div(d.total_umi, axis=0) * 1e4)
    cls = d["predicted.celltype"]
    tab = ((d[genes] > 0).groupby(cls, observed=True).mean() * 100).stack()
    tab = tab.rename("pct_positive").to_frame().join(
        norm.groupby(cls, observed=True).mean().stack().rename("mean_log1p_cp10k"))
    tab = tab.reset_index()
    tab.columns = ["cell_type", "gene", "pct_positive", "mean_log1p_cp10k"]
    tab["n_nuclei"] = tab.cell_type.map(cls.value_counts())
    tab.to_csv(DERIVED / "cohort_rna_receptors_by_celltype.tsv", sep="\t",
               index=False, float_format="%.6g")

    clinical = pd.read_csv(DERIVED / "cohort_clinical.tsv", sep="\t", index_col=0)
    v = d[d["predicted.celltype"] == "vCM"].copy()
    v["eGFR"] = v["Patient.ID"].map(clinical.eGFR)
    v["band"] = [cohort.egfr_band(c_, g_) for c_, g_ in zip(v.condition, v.eGFR)]
    vb = v.dropna(subset=["band"])

    rows = []
    for band, _, _ in cohort.BANDS:
        s = vb[vb.band == band]
        for gene in ("FGFR4", "PTH1R", "FGFR1"):
            k, n = int((s[gene] > 0).sum()), len(s)
            lo, hi = wilson(k, n)
            rows.append(dict(band=band, gene=gene, k=k, n=n, pct=100 * k / n,
                             lo=lo, hi=hi))
    pd.DataFrame(rows).to_csv(DERIVED / "cohort_rna_vcm_by_band.tsv", sep="\t",
                              index=False, float_format="%.6g")

    per = vb.groupby(["Patient.ID", "band"], observed=True).apply(
        lambda s: pd.Series(dict(
            n_nuclei=len(s), eGFR=s.eGFR.iloc[0],
            median_umi=float(s.total_umi.median()),
            FGFR4_k=int((s.FGFR4 > 0).sum()),
            FGFR4=100 * (s.FGFR4 > 0).mean(),
            PTH1R=100 * (s.PTH1R > 0).mean(),
            FGFR1=100 * (s.FGFR1 > 0).mean())), include_groups=False).reset_index()
    per = per.rename(columns={"Patient.ID": "donor"})
    per.to_csv(DERIVED / "cohort_rna_vcm_by_donor.tsv", sep="\t", index=False,
               float_format="%.6g")
    print(f"ventricular CM: {len(vb):,} nuclei, {per.donor.nunique()} donors")


if __name__ == "__main__":
    main()
