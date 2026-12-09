"""H3K27ac and H3K27me3 at FGFR4, from the Paired-Tag histone objects.

Counts are in fixed 15-kb bins, so a value describes the locus, not E8 alone.
Four windows are kept: FGFR4 (the TAD holding E7 and E8, with flanks), PTH1R, and
the controls HOXD and MYH7. Signal is fragments per 10,000 per nucleus.

Writes
------
``cohort_histone_by_celltype.tsv``  mean signal per bin per cell type, both marks
``cohort_histone_by_donor.tsv``     FGFR4 and MYH7 per donor and cell type
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, bootstrap

bootstrap()

import re

import numpy as np
import pandas as pd

from fgfr4lic import cohort

BIN = cohort.HISTONE_BIN

#: Windows kept, as (chrom, start, stop). FGFR4 is the TAD at chr5:177.09-177.30 Mb, with flanks.
WINDOWS = {"FGFR4": ("chr5", 176_880_000, 177_480_000),
           "PTH1R": ("chr3", 46_680_000, 47_130_000),
           "HOXD": ("chr2", 175_950_000, 176_400_000),
           "MYH7": ("chr14", 23_300_000, 23_520_000)}

#: The two bins covering FGFR4 and the two covering MYH7, summed per donor.
FGFR4_BINS = [("chr5", 177_075_000), ("chr5", 177_090_000)]
MYH7_BINS = [("chr14", 23_400_000), ("chr14", 23_415_000)]

MIN_NUCLEI = 30


def read_bins(path):
    """Per-nucleus counts in the kept bins, with cell type, donor and depth.

    The matrix is CSR, so indices are read in chunks and mapped to rows through
    indptr to bound memory.
    """
    import h5py
    with h5py.File(path, "r") as f:
        var = [x.decode() for x in f["var"][f["var"].attrs.get("_index", "_index")]]
        index = {}
        for i, n in enumerate(var):
            c, rest = n.split(":")
            index[(c, int(rest.split("-")[0]))] = i
        cols, labels = [], []
        for locus, (c, lo, hi) in WINDOWS.items():
            for s in range((lo // BIN) * BIN, hi, BIN):
                j = index.get((c, s))
                if j is not None:
                    cols.append(j); labels.append(f"{locus}|{c}|{s}")
        order = np.argsort(cols)
        cols = np.array(cols)[order]
        labels = [labels[i] for i in order]
        at = {c: i for i, c in enumerate(cols)}

        X = f["X"]
        indptr = X["indptr"][:]
        res = np.zeros((indptr.shape[0] - 1, len(cols)), dtype=np.float32)
        wanted = np.zeros(len(var), dtype=bool)
        wanted[cols] = True
        nnz = X["indices"].shape[0]
        step = 20_000_000
        for s in range(0, nnz, step):
            e = min(s + step, nnz)
            ind = X["indices"][s:e]
            hit = wanted[ind]
            if not hit.any():
                continue
            p = np.nonzero(hit)[0]
            val = X["data"][s:e][p]
            rows = np.searchsorted(indptr, s + p, side="right") - 1
            ic = ind[p]
            for c in np.unique(ic):
                m = ic == c
                np.add.at(res[:, at[c]], rows[m], val[m])

        obs = f["obs"]

        def column(name):
            g = obs[name]
            if isinstance(g, h5py.Group):
                cats = [x.decode() if isinstance(x, bytes) else str(x)
                        for x in g["categories"][:]]
                return pd.Categorical.from_codes(g["codes"][:], cats)
            a = g[:]
            return ([x.decode() for x in a] if a.dtype.kind == "S" else a)

        d = pd.DataFrame(res, columns=labels)
        for k in ("nn2.celltype", "Donor", "condition", "n_fragment"):
            d[k] = column(k)
    return d, labels


def donor_id(s):
    """The deposit labels donors like ``3_NICM-NDM-FNIH-LV2-DTX060``."""
    m = re.search(r"(DTX\d+|D\d+)$", str(s))
    return m.group(1) if m else None


def main():
    tracks, donors = [], []
    for mark in ("H3K27ac", "H3K27me3"):
        d, labels = read_bins(cohort.download(mark))
        d["nf"] = pd.to_numeric(d.n_fragment, errors="coerce")
        norm = d[labels].div(d.nf, axis=0) * 1e4
        print(f"{mark}: {len(d):,} nuclei, {len(labels)} bins")

        t = norm.groupby(d["nn2.celltype"], observed=True).mean().stack()
        t = t.rename("signal").reset_index()
        t.columns = ["cell_type", "bin", "signal"]
        t[["locus", "chrom", "start"]] = t["bin"].str.split("|", expand=True)
        t["mark"] = mark
        tracks.append(t[["mark", "locus", "chrom", "start", "cell_type", "signal"]])

        pick = lambda bins: [f"{lab}" for lab in labels
                             if any(lab.endswith(f"|{c}|{s}") for c, s in bins)]
        g = pd.DataFrame({"FGFR4": norm[pick(FGFR4_BINS)].sum(axis=1),
                          "MYH7": norm[pick(MYH7_BINS)].sum(axis=1),
                          "donor": [donor_id(x) for x in d.Donor],
                          "cell_type": d["nn2.celltype"].astype(str),
                          "condition": d.condition.astype(str)})
        agg = g.groupby(["donor", "cell_type"], observed=True).agg(
            n_nuclei=("FGFR4", "size"), condition=("condition", "first"),
            FGFR4=("FGFR4", "mean"), MYH7=("MYH7", "mean")).reset_index()
        agg["mark"] = mark
        donors.append(agg)

    pd.concat(tracks).to_csv(DERIVED / "cohort_histone_by_celltype.tsv", sep="\t",
                             index=False, float_format="%.6g")
    out = pd.concat(donors)[["mark", "donor", "cell_type", "condition", "n_nuclei",
                             "FGFR4", "MYH7"]]
    out.to_csv(DERIVED / "cohort_histone_by_donor.tsv", sep="\t", index=False,
               float_format="%.6g")
    print(f"wrote {len(out)} donor-by-cell-type rows "
          f"({MIN_NUCLEI} nuclei is the floor the figures apply)")


if __name__ == "__main__":
    main()
