"""Access to the heart-failure cohort deposit, Zenodo 15232790, and helpers for its tables.

Files used from the deposit:

===========================  ======  =================================================
file                           size  what is taken from it
===========================  ======  =================================================
ATAC_FNIH_Multiome.h5ad.gz    2.1 GB  chromatin accessibility at both loci
ATAC_CAREHF_Multiome.h5ad.gz  1.5 GB  the same, second cohort
FNIH_..._matched.RNA.qs       4.2 GB  Paired-Tag transcriptome, receptor counts
FNIH_Heart_pool.H3K27ac...    2.7 GB  H3K27ac in 15-kb bins
FNIH_Heart_pool.H3K27me3...   3.3 GB  H3K27me3 in 15-kb bins
Table_S1_Clinical metadata     55 kB  eGFR and the echocardiographic measurements
Table_S6_Metadata for nuclei  109 MB  donor and cell type for every nucleus
===========================  ======  =================================================

The ATAC objects hold peak-by-cell counts over fixed 300-bp peaks, with no
fragment files, so an accessibility track is a peak profile: flat over each peak
and zero between. The histone objects are counted in fixed 15-kb bins, so E7, E8
and the FGFR4 gene body share a bin.
"""
import gzip
import hashlib
import shutil
import urllib.request

import numpy as np
import pandas as pd

from .paths import RAW

#: The Zenodo deposit, addressed by file name through the record's API.
RECORD = 15232790
API = f"https://zenodo.org/api/records/{RECORD}"

#: Files used. Checksums are verified on download.
FILES = {
    "ATAC_FNIH": ("ATAC_FNIH_Multiome.h5ad.gz", None),
    "ATAC_CAREHF": ("ATAC_CAREHF_Multiome.h5ad.gz", None),
    "RNA": ("FNIH_Heart_pool_histone_matched.RNA.qs", None),
    "H3K27ac": ("FNIH_Heart_pool.H3K27ac.DNA.h5ad", None),
    "H3K27me3": ("FNIH_Heart_pool.H3K27me3.DNA.h5ad", None),
    "clinical": ("Table_S1_Clinical metadata for subjects involved in study.xlsx", None),
    "nuclei": ("Table_S6_Metadata for nuclei integrated from all modalities.csv", None),
    "cCRE_catalog": ("Table_S9_Catalog of cell type-specific cCREs.txt", None),
    "ABC_links": ("Table_S12_ABC distal cCRE-gene links across all cardiac cell types.txt", None),
    "DEG_HF": ("Table_S15_Differentially expressed genes (DEGs) in HF.txt", None),
}

#: Bin width of the deposited histone matrices.
HISTONE_BIN = 15_000

#: Peak width of the deposited ATAC matrices.
ATAC_PEAK = 300

#: Peaks of the deposited atlas in each element set, read from the var index.
PEAKS = {
    "FGFR4_promoter": ["FGFR4_177086671"],
    "FGFR4_E7_E8": ["FGFR4_177094268", "FGFR4_177094764", "FGFR4_177095322",
                    "FGFR4_177098425"],
    "PTH1R_elements": ["PTH1R_46888755", "PTH1R_46889607", "PTH1R_46893021",
                       "PTH1R_46893420", "PTH1R_46898648", "PTH1R_46899143",
                       "PTH1R_46899869", "PTH1R_46903743"],
    #: Two peaks at and just upstream of MYL3, omitted from the PTH1R panels.
    "MYL3_elements": ["PTH1R_46861590", "PTH1R_46865044"],
}

#: Receptors quantified in the Paired-Tag RNA.
RECEPTORS = ["FGFR1", "FGFR2", "FGFR3", "FGFR4", "KL", "KLB", "PTH1R", "PTH2R",
             "FGF23", "VDR", "CASR", "SLC20A1", "SLC20A2"]

#: Cell-type markers.
MARKERS = ["TNNT2", "MYL3", "NPPA", "DCN", "PDGFRA", "RGS5", "MYH11"]

#: eGFR bands as (label, lower bound, upper bound); ``None`` is an open bound.
BANDS = [("non-failing", None, None), (">=60", 60, None), ("45-59", 45, 60),
         ("<45", None, 45)]

#: ASE thresholds for left-ventricular hypertrophy, by sex.
LVH_THRESHOLD = {"Male": 115.0, "Female": 95.0}

#: Relative wall thickness above this is concentric geometry (ASE).
RWT_CONCENTRIC = 0.42


def file_url(key):
    """(URL, size in bytes, checksum) of one of ``FILES``, from the record's API."""
    import json
    name = FILES[key][0]
    with urllib.request.urlopen(API) as fh:
        record = json.load(fh)
    for f in record["files"]:
        if f["key"] == name:
            return f["links"]["self"], f["size"], f.get("checksum", "")
    raise KeyError(f"{name} is not in Zenodo record {RECORD}")


def download(key, dest=None, chunk=1 << 22):
    """Download one file into ``data/raw/``, resuming until the size matches, then verify its md5."""
    url, size, checksum = file_url(key)
    dest = dest or (RAW / FILES[key][0].replace(" ", "_"))
    dest.parent.mkdir(parents=True, exist_ok=True)
    for _ in range(30):
        have = dest.stat().st_size if dest.exists() else 0
        if have >= size:
            break
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"})
        try:
            with urllib.request.urlopen(req) as r, dest.open("ab") as out:
                shutil.copyfileobj(r, out, chunk)
        except Exception:
            continue
    if dest.stat().st_size != size:
        raise IOError(f"{dest.name}: {dest.stat().st_size} of {size} bytes")
    if checksum.startswith("md5:"):
        h = hashlib.md5()
        with dest.open("rb") as fh:
            for block in iter(lambda: fh.read(chunk), b""):
                h.update(block)
        if h.hexdigest() != checksum[4:]:
            raise IOError(f"{dest.name}: md5 mismatch")
    return dest


def gunzip(path):
    """Decompress next to the original and return the path without ``.gz``."""
    out = path.with_suffix("")
    if out.exists() and out.stat().st_size:
        return out
    with gzip.open(path, "rb") as fh, out.open("wb") as o:
        shutil.copyfileobj(fh, o, 1 << 22)
    return out


def bin_name(chrom, pos, width=HISTONE_BIN):
    """Name of the histone bin containing ``pos``, as spelled in the var index."""
    s = (pos // width) * width
    return f"{chrom}:{s}-{s + width}"


def normalise_barcodes(barcodes, reference):
    """Barcodes matched to ``reference``: CAREHF writes ``sample:BARCODE-1``, FNIH ``sample_BARCODE-1``.

    The raw form is kept where it matches; otherwise the underscore becomes a colon.
    """
    import re
    raw = np.asarray(barcodes)
    colon = np.array([re.sub(r"_([ACGT]{16}-\d+)$", r":\1", b) for b in raw])
    return np.where(pd.Index(raw).isin(reference), raw, colon)


def lv_geometry(clinical):
    """Add LV mass index, relative wall thickness and the ASE geometry class.

    LV mass is the ASE linear formula,
    ``0.8 x 1.04 x ((LVEDD + IVS + PWT)^3 - LVEDD^3) + 0.6``, indexed to
    Mosteller body surface area.
    """
    d = clinical.copy()
    bsa = np.sqrt(d.height_cm * d.weight_kg / 3600)
    L, S, P = d.LVEDD_cm, d.IVS_cm, d.PW_cm
    d["BSA_Mosteller_m2"] = bsa
    d["LV_mass_g"] = 0.8 * 1.04 * ((L + S + P) ** 3 - L ** 3) + 0.6
    d["LVMI_g_m2"] = d.LV_mass_g / bsa
    d["RWT"] = 2 * P / L
    d["LVH_threshold_g_m2"] = d.sex.map(LVH_THRESHOLD).fillna(LVH_THRESHOLD["Male"])
    lvh = d.LVMI_g_m2 > d.LVH_threshold_g_m2
    conc = d.RWT > RWT_CONCENTRIC
    d["LVH"], d["concentric"] = lvh, conc
    d["geometry"] = np.where(d.LVMI_g_m2.isna(), "no echo",
                     np.where(lvh & conc, "concentric hypertrophy",
                      np.where(lvh, "eccentric hypertrophy",
                       np.where(conc, "concentric remodelling", "normal geometry"))))
    return d


def egfr_band(condition, egfr):
    """eGFR band of one donor; ``None`` for heart failure without an eGFR."""
    if str(condition).upper() != "HF":
        return "non-failing"
    if pd.isna(egfr):
        return None
    return "<45" if egfr < 45 else "45-59" if egfr < 60 else ">=60"
