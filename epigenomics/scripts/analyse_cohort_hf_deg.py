"""Heart-failure differential expression of the receptor set in ventricular cardiomyocytes.

Reads the DESeq2 table of Zenodo 15232790 (heart failure against non-failing,
per cell type) and writes ``cohort_hf_deg_vcm.tsv`` with the receptors of
``cohort.RECEPTORS`` in vCM.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, bootstrap

bootstrap()

import pandas as pd

from fgfr4lic import cohort

CELLTYPE = "vCM"
CONTRAST = "HF_vs_NON_HF"


def main():
    src = cohort.download("DEG_HF")
    raw = pd.read_csv(src, sep="\t", index_col=0)
    raw.index.name = "gene"

    sel = raw[(raw.celltype == CELLTYPE) & (raw.contrast == CONTRAST)]
    keep = [g for g in cohort.RECEPTORS if g in sel.index]
    out = sel.loc[keep, ["baseMean", "log2FoldChange", "lfcSE", "pvalue",
                         "padj"]].copy()
    out.insert(0, "cell_type", CELLTYPE)

    # Genes absent from the table get NaN statistics.
    for g in cohort.RECEPTORS:
        if g not in out.index:
            out.loc[g] = [CELLTYPE] + [float("nan")] * 5
    out = out.loc[cohort.RECEPTORS]

    dest = DERIVED / "cohort_hf_deg_vcm.tsv"
    out.to_csv(dest, sep="\t")
    print("wrote", dest)
    print(out.to_string())


if __name__ == "__main__":
    main()
