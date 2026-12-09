"""Derive the FGF receptor / Klotho / PTH1R protein tables from two public proteomics resources.

Sources:
  CellSurfer (Berg Luecke et al., Nat Cardiovasc Res 2023, PMC10030153): the
    cell-surface N-glycoproteins identified (1 = yes, 0 = no) in primary adult
    human cardiomyocytes, cardiac fibroblasts, endothelial cells and smooth muscle
    cells, from sheet 1 of the Excel supplement in the PMC open-access bucket.
  Human Protein Atlas Deep Visual Proteomics (Weiss et al. 2026): dvp_cell_type.tsv,
    protein intensity per gene and cell type (27 cell types, one adult donor).

Writes to DERIVED:
  cellsurfer_FGFR_KL_PTH1R_matrix.tsv  0/1 presence matrix for the chosen genes;
      genes absent from the table are 0 with in_table False.
  dvp_FGFR_KL_PTH1R_by_cell_type.tsv  the chosen genes, with each intensity as a
      percentile (average ranks) among the proteins quantified in that cell type.

Downloads go under RAW/cellsurfer and RAW/dvp (about 1 MB and 20 MB zipped) and are
reused. Needs numpy, pandas, scipy (rankdata) and openpyxl (read_excel).
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

import glob
import os
import time
import urllib.request
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from fgfr4lic.paths import DERIVED, RAW, bootstrap

bootstrap()

# ----------------------------------------------------------------------------
# Constants
# ----------------------------------------------------------------------------
CELLSURFER_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10030153.1/NIHMS1874059-supplement-Supplemental_Tables.xlsx"
CELLSURFER_FILE = "NIHMS1874059-supplement-Supplemental_Tables.xlsx"
DVP_URL = "https://www.proteinatlas.org/download/tsv/dvp_cell_type.tsv.zip"

CT = ["Cardiomyocytes", "Cardiac fibroblasts", "Endothelial cells", "Smooth muscle cells"]
MIN = ["PTH1R", "VDR", "CASR", "SLC20A1", "SLC20A2"]      # mineral-axis receptors and transporters
# (block, gene) rows of the CellSurfer matrix, in output order
CELLSURFER_ROWS = (
    [("FGF receptors", g) for g in ["FGFR1", "FGFR2", "FGFR3", "FGFR4", "FGFRL1"]]
    + [("Klotho co-receptors", "KL"), ("Klotho co-receptors", "KLB")]
    + [("Mineral-axis receptors and transporters", g) for g in MIN]
    + [("Detected reference receptors", g) for g in ["ERBB2", "IGF1R", "INSR", "PDGFRB"]]
    + [("Cell-type markers", "LSMEM2"), ("Cell-type markers", "PECAM1")]
)
# genes kept from the DVP table
DVP_GENES = ["FGFR1", "FGFR2", "FGFR3", "FGFR4", "FGFRL1", "KL", "KLB", "PTH1R", "VDR", "CASR", "SLC20A1", "SLC20A2"]

CELLSURFER = RAW / "cellsurfer"
DVP = RAW / "dvp"


def download(url, dest):
    """Download url to dest unless dest already exists and is not empty."""
    dest = pathlib.Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "fgfr4lic-fetch"})
    for attempt in range(3):          # The server sometimes returns 503.
        try:
            with urllib.request.urlopen(req, timeout=600) as r, open(part, "wb") as fh:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    fh.write(b)
            break
        except Exception:
            if attempt == 2:
                raise
            time.sleep(5)
    os.replace(part, dest)
    return dest


def write_cellsurfer_matrix():
    xlsx = download(CELLSURFER_URL, CELLSURFER / CELLSURFER_FILE)
    t = pd.read_excel(xlsx, sheet_name=0, header=2, usecols=range(6))
    t.columns = ["accession"] + CT + ["gene"]
    t[CT] = t[CT].apply(pd.to_numeric)
    cs = pd.DataFrame(CELLSURFER_ROWS, columns=["block", "gene"]).merge(t[["gene", "accession"] + CT], on="gene", how="left")
    cs["in_table"] = cs.accession.notna()
    cs[CT] = cs[CT].fillna(0).astype(int)
    cs.to_csv(DERIVED / "cellsurfer_FGFR_KL_PTH1R_matrix.tsv", sep="\t", index=False)


def write_dvp_table():
    z = download(DVP_URL, DVP / "cell_type.zip")
    ex = DVP / "cell_type"
    ex.mkdir(parents=True, exist_ok=True)
    if not glob.glob(str(ex / "**" / "dvp_cell_type.tsv"), recursive=True):
        with zipfile.ZipFile(z) as zf:
            zf.extractall(ex)
    ct = pd.read_csv(glob.glob(str(ex / "**" / "dvp_cell_type.tsv"), recursive=True)[0], sep="\t")
    ct.columns = ["ens", "gene", "cell_type", "intensity"]
    ct["pct"] = ct.groupby("cell_type").intensity.transform(
        lambda v: pd.Series(np.where(v.notna(), rankdata(v.fillna(0)) - v.isna().sum(), np.nan), index=v.index)
        / v.notna().sum() * 100)
    sel = ct[ct.gene.isin(DVP_GENES)]
    sel.to_csv(DERIVED / "dvp_FGFR_KL_PTH1R_by_cell_type.tsv", sep="\t", index=False)


def main():
    write_cellsurfer_matrix()
    write_dvp_table()


if __name__ == "__main__":
    main()
