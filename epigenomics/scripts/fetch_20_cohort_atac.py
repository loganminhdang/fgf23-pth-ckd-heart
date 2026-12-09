"""Accessibility at both loci, from the raw snATAC matrices of Zenodo 15232790.

Reads the deposited matrices (527,268 annotated nuclei, 285,873 fixed 300-bp
peaks) and keeps the 32 peaks in the two locus windows.

Writes
------
``cohort_atac_by_celltype.tsv``  mean signal per peak per cell type, plus two
                                 rows splitting ventricular cardiomyocytes on
                                 eGFR 60
``cohort_atac_by_donor.tsv``     per donor and cell type, summed over each
                                 element set, with the donor's total over all
                                 32 peaks as a scale factor

Units are counts per 10,000 fragments of each nucleus, averaged over nuclei.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, RAW, bootstrap

bootstrap()

import numpy as np
import pandas as pd

from fgfr4lic import cohort
from fgfr4lic.loci import FGFR4_WINDOW, PTH1R_WINDOW

MIN_FRAGMENTS = 500      # nuclei below this are dropped as empty droplets
MIN_NUCLEI = 100         # donor-by-cell-type cells below this are not reported
WINDOWS = {"FGFR4": FGFR4_WINDOW, "PTH1R": PTH1R_WINDOW}


def peak_columns(var_names):
    """Indices and labels of the deposited peaks inside the two windows."""
    keep = {}
    for i, name in enumerate(var_names):
        chrom, start, end = name.rsplit("-", 2)
        start = int(start)
        for locus, (c, lo, hi) in WINDOWS.items():
            if chrom == c and lo <= start < hi:
                keep[i] = f"{locus}_{start}"
    return keep


def read_object(path, meta):
    """Per-nucleus counts at the kept peaks, plus each nucleus' fragment total.

    Cell type and donor come from the nuclei table through the barcode.
    """
    import h5py
    with h5py.File(path, "r") as f:
        var = [x.decode() for x in f["var"][f["var"].attrs.get("_index", "_index")]]
        obs = [x.decode() for x in f["obs"][f["obs"].attrs.get("_index", "_index")]]
        keep = peak_columns(var)
        X = f["X"]
        indptr = X["indptr"][:]
        n_cells = len(obs)
        out = np.zeros((n_cells, len(keep)), dtype=np.float32)
        for j, (col, _) in enumerate(sorted(keep.items())):
            lo, hi = indptr[col], indptr[col + 1]
            rows = X["indices"][lo:hi]
            out[rows, j] = X["data"][lo:hi]
        # CSC indices are row ids, so a weighted bincount gives each nucleus' total.
        total = np.zeros(n_cells, dtype=np.float64)
        step = 20_000_000
        nnz = X["indices"].shape[0]
        for s in range(0, nnz, step):
            e = min(s + step, nnz)
            total += np.bincount(X["indices"][s:e], weights=X["data"][s:e],
                                 minlength=n_cells)[:n_cells]
    labels = [lab for _, lab in sorted(keep.items())]
    df = pd.DataFrame(out, columns=labels)
    df["total"] = total
    key = cohort.normalise_barcodes(obs, meta.index)
    df["key"] = key
    return df.join(meta, on="key", how="inner")


def main():
    nuclei = pd.read_csv(cohort.download("nuclei"), index_col=0, low_memory=False)
    meta = nuclei[["Patient.ID", "condition", "nn2.celltype"]]

    frames = []
    for cohort_key in ("ATAC_FNIH", "ATAC_CAREHF"):
        path = cohort.gunzip(cohort.download(cohort_key))
        d = read_object(path, meta)
        d["source"] = cohort_key
        frames.append(d)
    cells = pd.concat(frames, ignore_index=True)
    cells = cells[cells.total >= MIN_FRAGMENTS]
    peaks = [c for c in cells.columns if c.startswith(("FGFR4_", "PTH1R_"))]
    cells[peaks] = cells[peaks].div(cells.total, axis=0) * 1e4
    print(f"{len(cells):,} nuclei, {len(peaks)} peaks, "
          f"{cells['Patient.ID'].nunique()} donors")

    by_type = cells.groupby("nn2.celltype", observed=True)[peaks].mean()

    clinical = pd.read_csv(DERIVED / "cohort_clinical.tsv", sep="\t", index_col=0)
    egfr = clinical.eGFR
    v = cells[(cells["nn2.celltype"] == "vCM")
              & cells["Patient.ID"].isin(egfr.index)].copy()
    v["below60"] = v["Patient.ID"].map(egfr) < 60
    split = v.groupby("below60")[peaks].mean().rename(
        index={False: "vCM_eGFR_ge60", True: "vCM_eGFR_lt60"})
    out = pd.concat([by_type, split[by_type.columns]])
    out.index.name = "cell_type"
    out.to_csv(DERIVED / "cohort_atac_by_celltype.tsv", sep="\t", float_format="%.6g")

    rows = []
    for (donor, ct), g in cells.groupby(["Patient.ID", "nn2.celltype"], observed=True):
        if len(g) < MIN_NUCLEI:
            continue
        row = dict(donor=donor, cell_type=ct, n_nuclei=len(g),
                   condition=g.condition.iloc[0], cohort=g.source.iloc[0],
                   eGFR=egfr.get(donor, np.nan),
                   median_fragments=float(g.total.median()))
        for label, cols in cohort.PEAKS.items():
            present = [c for c in cols if c in g.columns]
            row[label] = float(g[present].sum(axis=1).mean())
        row["all_32_peaks"] = float(g[peaks].sum(axis=1).mean())
        if ct == "vCM":
            # Bootstrap interval over this donor's nuclei (2,000 resamples, seed 0).
            x = g[cohort.PEAKS["FGFR4_E7_E8"]].sum(axis=1).values
            rng = np.random.default_rng(0)
            bs = np.array([x[rng.integers(0, len(x), len(x))].mean()
                           for _ in range(2000)])
            row["FGFR4_E7_E8_ci_lo"] = float(np.percentile(bs, 2.5))
            row["FGFR4_E7_E8_ci_hi"] = float(np.percentile(bs, 97.5))
        rows.append(row)
    donors = pd.DataFrame(rows).sort_values(["cell_type", "donor"])
    donors.to_csv(DERIVED / "cohort_atac_by_donor.tsv", sep="\t", index=False,
                  float_format="%.6g")
    print(f"wrote {len(by_type) + 2} cell-type rows and {len(donors)} donor rows")


if __name__ == "__main__":
    main()
