#!/usr/bin/env python3
"""
FGF23 / PTH receptor transcripts in mouse left-ventricular nuclei
===================================================================

Dataset
    Li Y, Liu X, Zhang H, ... Cong B. Single-nucleus profiling of the left
    ventricle of the mouse heart after chronic stress. Sci Data 2025
    (PMID 40651984; doi:10.1038/s41597-025-05556-x).
    figshare 28784090  Cell Ranger filtered matrices (mm10), 8 mice:
                       CON1-4 (control) and CS1-4 (chronic stress)
    figshare 28847951  the authors' results. Their cell-type labels
                       (5.Trajectories/.../sample_aggr_partial.csv) cover only
                       a 3,068-nucleus subset, so every nucleus is re-annotated
                       and the authors' labels serve as a check.

Pipeline (following Heumos et al. Nat Rev Genet 2023)
    1. Load each sample; keep raw counts.
    2. QC per sample: outliers > N MADs on log total counts, log genes and
       top-20-gene share; mitochondrial share > 3 MADs or above a hard cap.
    3. Doublets: Scrublet per sample.
    4. CP10k + log1p; batch-aware HVGs (seurat_v3 on counts), PCA, Harmony by
       mouse, kNN, Leiden, UMAP.
    5. Cluster annotation by marker scores (the authors' markers plus
       standard lineage markers); agreement with the authors' 3,068 labels.
    6. Quantification on raw counts per cell type and per mouse: detection (%
       nuclei with >= 1 UMI), mean log1p(CP10k), pseudobulk CPM. Contamination
       floor: detection in cardiomyocytes of genes they do not express. Depth
       dependence: detection by UMI-depth quintile.
    7. Cross-species comparison with the HeartMap numbers.
    8. Figures (PDF and 600-dpi PNG) and CSV tables.

Usage
    python mouse_fgf_receptors_PMID40651984.py \
        --root <folder holding the two figshare downloads> \
        --outdir <output folder> \
        [--human-donor-csv ../outputs/single_cell/tables/vcm_donor_detection.csv] [--save-h5ad]

Requirements
    scanpy>=1.10, anndata, harmonypy, igraph, leidenalg, scikit-misc (seurat_v3 HVGs),
    scikit-image (Scrublet), tabulate,
    pandas, numpy, scipy, matplotlib. Tested with scanpy 1.13.
"""
import argparse
import glob
import json
import os
import re
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
from scipy.stats import mannwhitneyu, median_abs_deviation

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import matplotlib.transforms
from matplotlib.lines import Line2D

import anndata as ad
import scanpy as sc

# --------------------------------------------------------------------------- genes
CORE = ["Fgfr1", "Fgfr2", "Fgfr3", "Fgfr4", "Kl", "Klb", "Fgf23", "Pth1r"]
# Receptors with known actions in cardiomyocytes, for scale.
REFERENCE = ["Adrb1", "Adra1a", "Chrm2", "Thra", "Nr3c2", "Igf1r", "Insr", "Glp1r"]
# Genes cardiomyocytes do not express (detection there measures ambient RNA and doublets).
CONTAMINATION = ["Pecam1", "Cdh5", "Dcn", "Col1a1", "Ptprc", "C1qa", "Rgs5", "Alb"]

MARKERS = {   # authors' markers (valid_markers.xls) first, then standard ones
    "Ventricular cardiomyocytes": ["Myh7", "Myl2", "Fhl2", "Myh6", "Tnnt2", "Ryr2", "Actc1"],
    "Fibroblasts": ["Dcn", "Gsn", "Pdgfra", "Col1a1", "Lum"],
    "Endothelial": ["Pecam1", "Cdh5", "Vwf", "Flt1", "Egfl7"],
    "Lymphatic endothelial": ["Prox1", "Mmrn1", "Reln", "Flt4"],
    "Pericytes": ["Rgs5", "Abcc9", "Kcnj8", "Pdgfrb"],
    "Smooth muscle": ["Myh11", "Acta2", "Tagln", "Cnn1"],
    "Myeloid": ["C1qa", "Cd68", "Csf1r", "Adgre1", "Mrc1"],
    "Lymphoid": ["Cd3e", "Cd79a", "Ms4a1", "Nkg7", "Skap1"],
    "Neuronal/glial": ["Plp1", "Kcna1", "Sox10", "Gfra3"],
    "Mesothelial": ["Msln", "Wt1", "Bnc1", "Upk3b"],
    "Adipocytes": ["Adipoq", "Plin1", "Cidec"],
}
AUTHOR_TO_OURS = {"Ventricular_cardiomyocytes": "Ventricular cardiomyocytes",
                  "Fibroblasts": "Fibroblasts", "Endothelial": "Endothelial",
                  "Pericytes": "Pericytes", "Myeloid": "Myeloid",
                  "Neuronal": "Neuronal/glial", "Mesothelial": "Mesothelial"}
CM = "Ventricular cardiomyocytes"
SHORT = {"Ventricular cardiomyocytes": "Cardiomyocytes", "Lymphatic endothelial": "Lymphatic EC",
         "Neuronal/glial": "Neural/glial", "Smooth muscle": "SMC"}
def short(c):
    return SHORT.get(c, c)

# HeartMap (Datar 2026) ventricular cardiomyocytes, from the outputs of
# single_cell/05_pth1r_and_donors.py (celltype_detection.csv, vcm_donor_summary.csv)
HUMAN_VCM = pd.DataFrame({
    "gene_human": ["FGFR1", "FGFR2", "FGFR3", "FGFR4", "KL", "KLB", "FGF23", "PTH1R"],
    "pooled_pct": [40.6147, 0.4715, 0.0241, 0.0610, 0.1476, 0.6077, 0.4186, 1.3607],
    "donor_median_pct": [39.893, 0.428, 0.000, 0.041, 0.077, 0.518, 0.336, 0.655],
    "donor_q1_pct": [30.367, 0.187, 0.000, 0.000, 0.000, 0.200, 0.080, 0.215],
    "donor_q3_pct": [51.887, 0.686, 0.025, 0.098, 0.165, 0.864, 0.699, 1.599],
})
HUMAN_VCM["gene"] = [g[0] + g[1:].lower() for g in HUMAN_VCM.gene_human]
HUMAN_SOURCE = ("HeartMap (Datar et al. 2026), 724,971 ventricular cardiomyocyte nuclei, "
                "209 individuals; donor statistics over 202 donors with >=100 such nuclei")

# --------------------------------------------------------------------------- style
OKABE = {"CON": "#0072B2", "CS": "#D55E00"}
SPECIES = {"Human": "#555555", "Mouse": "#0072B2"}
CT_COLORS = ["#CC6677", "#332288", "#DDCC77", "#117733", "#88CCEE", "#882255",
             "#44AA99", "#999933", "#AA4499", "#6699CC", "#AA7744"]
MM = 1 / 25.4


def set_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
        "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
        "legend.frameon": False,
    })


def save(fig, outdir, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(outdir, "figures", f"{name}.{ext}"))
    plt.close(fig)


def panel_letter(ax, letter):
    ax.text(-0.18, 1.06, letter, transform=ax.transAxes, fontsize=8,
            fontweight="bold", va="bottom", ha="left")


# --------------------------------------------------------------------------- helpers
def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def is_outlier(x, nmads):
    x = np.asarray(x, dtype=float)
    med, mad = np.median(x), median_abs_deviation(x)
    return (x < med - nmads * mad) | (x > med + nmads * mad)


def detection(X, mask=None):
    """Fraction of rows with a non-zero count, per column (X: cells x genes, raw)."""
    if mask is not None:
        X = X[mask]
    if X.shape[0] == 0:
        return np.full(X.shape[1], np.nan)
    return np.asarray((X > 0).sum(0)).ravel() / X.shape[0]


def colmean(X, mask=None):
    if mask is not None:
        X = X[mask]
    if X.shape[0] == 0:
        return np.full(X.shape[1], np.nan)
    return np.asarray(X.mean(0)).ravel()


# --------------------------------------------------------------------------- steps
def load(data_dir):
    files = sorted(glob.glob(os.path.join(data_dir, "*_filtered_feature_bc_matrix.h5")))
    if not files:
        sys.exit(f"No *_filtered_feature_bc_matrix.h5 in {data_dir}")
    out = []
    for f in files:
        s = os.path.basename(f).split("_filtered")[0]
        a = sc.read_10x_h5(f)
        a.var_names_make_unique()
        a.obs["sample"] = s
        a.obs["group"] = re.sub(r"\d+$", "", s)
        a.obs["barcode_core"] = a.obs_names.str.replace(r"-\d+$", "", regex=True)
        a.obs_names = s + "_" + a.obs_names
        out.append(a)
        log(f"  {s}: {a.n_obs:,} nuclei x {a.n_vars:,} genes")
    return out


def qc(adatas, nmads, mt_nmads, mt_max, min_genes, seed=0):
    rows, kept = [], []
    for a in adatas:
        a.var["mt"] = a.var_names.str.startswith("mt-")
        a.var["ribo"] = a.var_names.str.match(r"^Rp[sl]\d")
        sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "ribo"], percent_top=[20],
                                   log1p=True, inplace=True)
        o = (is_outlier(a.obs.log1p_total_counts, nmads)
             | is_outlier(a.obs.log1p_n_genes_by_counts, nmads)
             | is_outlier(a.obs.pct_counts_in_top_20_genes, nmads))
        m = is_outlier(a.obs.pct_counts_mt, mt_nmads) | (a.obs.pct_counts_mt.values > mt_max)
        g = a.obs.n_genes_by_counts.values < min_genes
        keep = ~(o | m | g)
        rows.append({"sample": a.obs["sample"].iat[0], "group": a.obs["group"].iat[0],
                     "nuclei_in": a.n_obs, "outlier_counts_genes_top20": int(o.sum()),
                     "outlier_mito": int(m.sum()), "below_min_genes": int(g.sum()),
                     "nuclei_after_qc": int(keep.sum())})
        a = a[keep].copy()
        # Scrublet per sample, on its 3,000 most variable genes (less memory).
        h = sc.pp.highly_variable_genes(a, flavor="seurat_v3", n_top_genes=3000, inplace=False)
        sub = a[:, h["highly_variable"].values].copy()
        sc.pp.scrublet(sub, random_state=seed)
        a.obs["doublet_score"] = sub.obs["doublet_score"].values
        a.obs["predicted_doublet"] = sub.obs["predicted_doublet"].values
        del sub
        rows[-1]["predicted_doublets"] = int(a.obs.predicted_doublet.sum())
        kept.append(a[~a.obs.predicted_doublet.astype(bool)].copy())
        del a
    return kept, pd.DataFrame(rows)


def map_author_labels(annot_csv, adata):
    """Assign each author barcode suffix (-1..-8) to the sample sharing most barcodes."""
    ann = pd.read_csv(annot_csv)
    ann["core"] = ann.Barcode.str.replace(r"-\d+$", "", regex=True)
    ann["suffix"] = ann.Barcode.str.extract(r"-(\d+)$")[0]
    samples = sorted(adata.obs["sample"].unique())
    cores = {s: set(adata.obs.loc[adata.obs["sample"] == s, "barcode_core"]) for s in samples}
    sufs = sorted(ann.suffix.unique(), key=int)
    M = pd.DataFrame({s: [ann[ann.suffix == k].core.isin(cores[s]).sum() for k in sufs]
                      for s in samples}, index=sufs)
    r, c = linear_sum_assignment(-M.values)
    mapping = {M.index[i]: M.columns[j] for i, j in zip(r, c)}
    ann["sample"] = ann.suffix.map(mapping)
    ann["obs_name"] = ann["sample"] + "_" + ann.core + "-1"
    return ann, M, mapping


def annotate(adata, resolution, seed):
    for ct, genes in MARKERS.items():
        g = [x for x in genes if x in adata.var_names]
        sc.tl.score_genes(adata, g, score_name="score::" + ct.replace("/", "_"), random_state=seed)
    cols = ["score::" + ct.replace("/", "_") for ct in MARKERS]
    S = adata.obs.groupby("leiden", observed=True)[cols].mean()
    S.columns = list(MARKERS)
    best = S.idxmax(1)
    top2 = np.sort(S.values, 1)[:, -2:]
    margin = top2[:, 1] - top2[:, 0]
    dbl = adata.obs.groupby("leiden", observed=True)["doublet_score"].median()
    label = best.copy()
    # Close top-two lineage scores and high Scrublet scores mark doublet or low-quality clusters.
    unresolved = (margin < 0.1) & (dbl > dbl.median() + 2 * median_abs_deviation(dbl))
    label[unresolved] = "Unresolved"
    adata.obs["cell_type"] = adata.obs["leiden"].map(label).astype("category")
    tab = S.copy()
    tab["label"] = label
    tab["margin"] = margin
    tab["median_doublet_score"] = dbl
    tab["n_nuclei"] = adata.obs.leiden.value_counts().reindex(tab.index)
    return tab


def quantify(adata, genes, min_nuclei):
    genes = [g for g in genes if g in adata.var_names]
    idx = [adata.var_names.get_loc(g) for g in genes]
    C = adata.layers["counts"][:, idx]
    C = C.tocsr() if sp.issparse(C) else sp.csr_matrix(C)
    L = adata.X[:, idx]
    tot = np.asarray(adata.obs.total_counts, dtype=float)
    ct = adata.obs.cell_type.astype(str).values
    smp = adata.obs["sample"].astype(str).values
    grp = adata.obs["group"].astype(str).values
    rows = []
    for c in sorted(set(ct)):
        m = ct == c
        d, e = detection(C, m), colmean(L, m)
        for g, dv, ev in zip(genes, d, e):
            rows.append({"cell_type": c, "gene": g, "n_nuclei": int(m.sum()),
                         "n_detected": int(round(dv * m.sum())),
                         "detection_pct": 100 * dv, "mean_log1p_cp10k": ev})
    by_ct = pd.DataFrame(rows)
    rows = []
    for s in sorted(set(smp)):
        for c in sorted(set(ct)):
            m = (smp == s) & (ct == c)
            n = int(m.sum())
            if n < min_nuclei:
                continue
            d = detection(C, m)
            cpm = np.asarray(C[m].sum(0)).ravel() / tot[m].sum() * 1e6
            for g, dv, cv in zip(genes, d, cpm):
                rows.append({"sample": s, "group": grp[smp == s][0], "cell_type": c,
                             "gene": g, "n_nuclei": n, "n_detected": int(round(dv * n)),
                             "detection_pct": 100 * dv, "pseudobulk_cpm": cv})
    by_mouse = pd.DataFrame(rows)
    return by_ct, by_mouse


def depth_bins(adata, genes, nbins=5):
    m = (adata.obs.cell_type == CM).values
    sub = adata[m]
    q = pd.qcut(sub.obs.total_counts, nbins, labels=False, duplicates="drop")
    rows = []
    for b in sorted(q.unique()):
        mm = (q == b).values
        for g in genes:
            if g not in sub.var_names:
                continue
            x = sub.layers["counts"][mm, sub.var_names.get_loc(g)]
            rows.append({"depth_bin": int(b) + 1, "gene": g, "n_nuclei": int(mm.sum()),
                         "median_umi": float(np.median(sub.obs.total_counts[mm])),
                         "detection_pct": 100 * float((x > 0).sum()) / mm.sum()})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- figures
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap, to_rgb

FIG_W = 183 * MM
CM_COLOR = "#882255"
CT_FIXED = {"Endothelial": "#44BB99", "Fibroblasts": "#EEDD88", "Pericytes": "#77AADD",
            "Myeloid": "#FFAABB", "Lymphatic endothelial": "#99DDFF", "Mesothelial": "#EE8866",
            "Neuronal/glial": "#BBCC33", "Adipocytes": "#AAAA00", "Smooth muscle": "#CCBB44",
            "Lymphoid": "#DDAA77"}
GROUP_STYLE = {"CON": dict(color="#0072B2", marker="o", label="Control"),
               "CS": dict(color="#D55E00", marker="^", label="Chronic stress")}
DET_COLOR = "#08306B"
UMAP_GENES = ["Fgfr1", "Fgfr4", "Pth1r", "Adrb1"]
DOT_GENES = ["Fgfr1", "Fgfr2", "Fgfr3", "Fgfr4", "Kl", "Klb", "Fgf23", "Pth1r"]
STRIP_GROUPS = [("FGF23 / PTH axis", ["Fgfr1", "Fgfr4", "Kl", "Klb", "Pth1r"]),
                ("Cardiomyocyte receptors", ["Adrb1", "Thra", "Igf1r"]),
                ("", ["Alb"])]
MATRIX_MARKERS = {"Ventricular cardiomyocytes": ["Myh6", "Tnnt2", "Ryr2"],
                  "Fibroblasts": ["Dcn", "Pdgfra"], "Endothelial": ["Pecam1", "Cdh5"],
                  "Lymphatic endothelial": ["Prox1", "Mmrn1"], "Pericytes": ["Rgs5", "Abcc9"],
                  "Smooth muscle": ["Myh11"], "Myeloid": ["C1qa", "Cd68"],
                  "Lymphoid": ["Cd3e", "Cd79a"], "Neuronal/glial": ["Plp1", "Sox10"],
                  "Mesothelial": ["Msln", "Upk3b"], "Adipocytes": ["Adipoq", "Plin1"]}
FIG_GENES = sorted(set(CORE + REFERENCE + CONTAMINATION
                       + [g for v in MATRIX_MARKERS.values() for g in v]))


def nature_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "legend.title_fontsize": 7, "figure.titlesize": 8,
        "axes.linewidth": 0.5, "lines.linewidth": 0.8,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal", "axes.titlepad": 4,
        "legend.frameon": False, "axes.grid": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
        "figure.dpi": 100,
    })


def letter(fig, ax, s, dx=-0.02, dy=0.0):
    bb = ax.get_position()
    fig.text(bb.x0 + dx, bb.y1 + dy, s, fontsize=9, fontweight="bold", ha="right", va="bottom")


def umap_arrows(ax, length=0.16):
    kw = dict(xycoords="axes fraction", textcoords="axes fraction",
              arrowprops=dict(arrowstyle="-|>", lw=0.6, color="black", mutation_scale=5))
    ax.annotate("", xy=(length, 0), xytext=(0, 0), **kw)
    ax.annotate("", xy=(0, length), xytext=(0, 0), **kw)
    ax.text(length / 2, -0.02, "UMAP 1", transform=ax.transAxes, ha="center", va="top")
    ax.text(-0.02, length / 2, "UMAP 2", transform=ax.transAxes, ha="right", va="center", rotation=90)


def celltype_palette(adata):
    cats = list(adata.obs.cell_type.cat.categories)
    pal, i = {}, 0
    for c in cats:
        if c == CM:
            pal[c] = CM_COLOR
        elif c == "Unresolved":
            pal[c] = "#E5E5E5"
        else:
            pal[c] = CT_FIXED.get(c, "#BBBBBB")
    adata.uns["cell_type_colors"] = [pal[c] for c in cats]
    return pal


def slim_for_figures(adata):
    genes = [g for g in FIG_GENES if g in adata.var_names]
    s = adata[:, genes].copy()
    s.obs = s.obs[["sample", "group", "cell_type", "total_counts", "n_genes_by_counts",
                   "pct_counts_mt"]].copy()
    s.obsm = {"X_umap": adata.obsm["X_umap"]}
    s.uns = {}
    s.layers = {"counts": adata.layers["counts"][:, [adata.var_names.get_loc(g) for g in genes]]}
    return s


def _label_umap(ax, adata, pal, min_frac=0.02, min_n=50):
    U = adata.obsm["X_umap"]
    span = U.max(0) - U.min(0)
    outline = [pe.withStroke(linewidth=2, foreground="white")]
    small = []
    for c in adata.obs.cell_type.cat.categories:
        m = (adata.obs.cell_type == c).values
        if c == "Unresolved" or m.sum() < min_n:
            continue
        xy = np.median(U[m], 0)
        if m.mean() >= min_frac:
            ax.text(*xy, short(c), ha="center", va="center", fontsize=7,
                    fontweight="bold" if c == CM else "normal", path_effects=outline, zorder=5)
        else:
            small.append([xy, short(c)])
    small.sort(key=lambda t: -t[0][1])
    placed = []
    for xy, name in small:
        tx, ty = xy[0] + 0.07 * span[0], xy[1]
        for py in placed:
            if abs(ty - py) < 0.055 * span[1]:
                ty = py - 0.055 * span[1]
        placed.append(ty)
        ax.annotate(name, xy=xy, xytext=(tx, ty), ha="left", va="center", fontsize=7,
                    arrowprops=dict(arrowstyle="-", lw=0.4, color="#555555", shrinkA=0, shrinkB=1),
                    path_effects=outline, zorder=5, annotation_clip=False)


def draw_fig1(adata, by_mouse, outdir):
    pal = celltype_palette(adata)
    U = adata.obsm["X_umap"]
    order = [CM] + [c for c in adata.obs.cell_type.value_counts().index
                    if c not in (CM, "Unresolved") and (adata.obs.cell_type == c).sum() >= 50]
    fig = plt.figure(figsize=(FIG_W, 145 * MM))
    outer = fig.add_gridspec(2, 2, width_ratios=[1, 1.05], height_ratios=[1, 0.95],
                             wspace=0.22, hspace=0.24, left=0.13, right=0.97, top=0.95, bottom=0.08)

    # a. cell types
    ax = fig.add_subplot(outer[0, 0])
    sc.pl.umap(adata, color="cell_type", ax=ax, show=False, frameon=False, legend_loc=None,
               title="", size=1.2)
    for coll in ax.collections:
        coll.set_rasterized(True)
    _label_umap(ax, adata, pal)
    umap_arrows(ax)
    ax.set_title(f"Mouse left ventricle: {adata.n_obs / 1000:.0f}k nuclei, "
                 f"{adata.obs['sample'].nunique()} mice")
    letter(fig, ax, "a")

    # b. nuclei with transcript, 2 x 2
    sub = outer[0, 1].subgridspec(2, 2, wspace=0.08, hspace=0.18)
    bg = dict(s=0.6, c="#E3E3E3", lw=0, rasterized=True)
    for k, g in enumerate(UMAP_GENES):
        axg = fig.add_subplot(sub[k // 2, k % 2])
        x = np.asarray(adata.layers["counts"][:, adata.var_names.get_loc(g)].todense()).ravel() \
            if sp.issparse(adata.layers["counts"]) else adata.layers["counts"][:, adata.var_names.get_loc(g)]
        pos = x > 0
        axg.scatter(U[:, 0], U[:, 1], **bg)
        axg.scatter(U[pos, 0], U[pos, 1], s=2.0 if pos.sum() < 500 else 0.8, c=DET_COLOR, lw=0,
                    rasterized=True)
        axg.set_axis_off()
        axg.set_title(g, fontstyle="italic", loc="left")
        n = int(pos.sum())
        axg.text(0.99, 0.02, f"{n:,} nuclei" if n >= 1000 else f"{n} nuclei", transform=axg.transAxes,
                 ha="right", va="bottom", fontsize=7)
        if k == 0:
            letter(fig, axg, "b")
    fig.text(outer[0, 1].get_position(fig).x0, outer[0, 1].get_position(fig).y1 + 0.012,
             "", fontsize=7)

    # c. dot plot across cell types
    axc = fig.add_subplot(outer[1, 0])
    sub_ = adata[adata.obs.cell_type.isin(order)].copy()
    sub_.obs["ct_plot"] = pd.Categorical(sub_.obs.cell_type.astype(str), categories=order)
    dp = sc.pl.dotplot(sub_, DOT_GENES, groupby="ct_plot",
                       ax=axc, show=False, return_fig=True, expression_cutoff=0.0,
                       mean_only_expressed=False, dot_max=1.0, dot_min=0.0, smallest_dot=0)
    dp.style(cmap="Blues", dot_edge_color="#333333", dot_edge_lw=0.3, largest_dot=120)
    dp.legend(size_title="Nuclei with\ntranscript (%)", colorbar_title="Mean expression\nlog1p(CP10k)",
              width=1.05)
    dp.make_figure()
    axes = dp.get_axes()
    main = axes["mainplot_ax"]
    main.set_xticklabels([t.get_text() for t in main.get_xticklabels()], fontstyle="italic",
                         rotation=90)
    main.set_yticklabels([short(t.get_text()) for t in main.get_yticklabels()])
    main.tick_params(labelsize=7)
    for key in ("size_legend_ax", "color_legend_ax"):
        if key in axes:
            a_ = axes[key]
            a_.tick_params(labelsize=7)
            a_.title.set_fontsize(7)
    if "size_legend_ax" in axes:
        sl = axes["size_legend_ax"]
        labs = [t.get_text() for t in sl.get_xticklabels()]
        sl.set_xticks(sl.get_xticks())
        sl.set_xticklabels([t if i % 2 == 0 else "" for i, t in enumerate(labs)])
    main.set_title("FGF23-axis transcripts by cell type", loc="left", fontsize=8, pad=4)
    letter(fig, main, "c", dx=-0.1)

    # d. cardiomyocytes: one point per mouse
    axd = fig.add_subplot(outer[1, 1])
    dm = by_mouse[by_mouse.cell_type == CM]
    floor_pt = 0.005
    xs, labels, x = [], [], 0
    bounds = []
    for gname, genes in STRIP_GROUPS:
        x0 = x
        for g in genes:
            for grp, off in (("CON", -0.17), ("CS", 0.17)):
                v = dm[(dm.gene == g) & (dm.group == grp)].detection_pct.values
                st = GROUP_STYLE[grp]
                j = np.linspace(-0.06, 0.06, len(v)) if len(v) > 1 else np.zeros(len(v))
                pos = v > 0
                axd.scatter(x + off + j[pos], v[pos], s=12, marker=st["marker"], c=st["color"],
                            lw=0, zorder=3, alpha=0.9)
                axd.scatter(x + off + j[~pos], np.full((~pos).sum(), floor_pt), s=12,
                            marker=st["marker"], facecolors="white", edgecolors=st["color"],
                            lw=0.6, zorder=3)
                if len(v):
                    med = np.median(np.where(v > 0, v, floor_pt))
                    axd.plot([x + off - 0.12, x + off + 0.12], [med, med], color="black", lw=0.9, zorder=4)
            xs.append(x); labels.append(g); x += 1
        bounds.append((x0, x - 1, gname)); x += 0.6
    alb = dm[dm.gene == "Alb"].detection_pct
    axd.axhspan(floor_pt * 0.6, alb.max(), color="#F0F0F0", zorder=0, lw=0)
    axd.set_yscale("log")
    axd.set_ylim(floor_pt * 0.6, 150)
    axd.set_yticks([floor_pt, 0.01, 0.1, 1, 10, 100])
    axd.set_yticklabels(["0", "0.01", "0.1", "1", "10", "100"])
    axd.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axd.set_xticks(xs)
    axd.set_xticklabels(labels, fontstyle="italic", rotation=90)
    axd.set_xlim(-0.6, x - 0.6 + 0.2)
    axd.set_ylabel("Cardiomyocyte nuclei with transcript (%)")
    for x0, x1, gname in bounds:
        if not gname:
            continue
        axd.annotate("", xy=(x0 - 0.3, 1.02), xytext=(x1 + 0.3, 1.02), xycoords=("data", "axes fraction"),
                     arrowprops=dict(arrowstyle="-", lw=0.5, color="black"))
        axd.text((x0 + x1) / 2, 1.04, gname, transform=matplotlib.transforms.blended_transform_factory(
            axd.transData, axd.transAxes), ha="center", va="bottom", fontsize=7)
    axd.legend(handles=[Line2D([], [], ls="", marker=s["marker"], color=s["color"], markersize=4,
                               label=s["label"] + " (4)") for s in GROUP_STYLE.values()],
               loc="center right", bbox_to_anchor=(1.0, 0.6), handletextpad=0.3)
    axd.set_title("Cardiomyocyte Fgfr4 falls within the range of albumin", loc="left", pad=16)
    letter(fig, axd, "d", dx=-0.06)
    path = os.path.join(outdir, "figures", "Fig_mouse_receptors_main")
    fig.savefig(path + ".pdf"); fig.savefig(path + ".png")
    plt.close(fig)
    return path + ".png"


def draw_fig_supp(adata, agree, depth, cross, outdir):
    celltype_palette(adata)
    fig = plt.figure(figsize=(FIG_W, 150 * MM))
    outer = fig.add_gridspec(2, 3, width_ratios=[1.15, 1, 1], height_ratios=[1, 1],
                             wspace=0.6, hspace=0.62, left=0.14, right=0.92, top=0.95, bottom=0.12)
    order = [c for c in ["Ventricular cardiomyocytes", "Fibroblasts", "Endothelial",
                         "Lymphatic endothelial", "Pericytes", "Smooth muscle", "Myeloid", "Lymphoid",
                         "Neuronal/glial", "Mesothelial", "Adipocytes"]
             if c in adata.obs.cell_type.cat.categories and (adata.obs.cell_type == c).sum() >= 50]
    markers = [g for c in order for g in MATRIX_MARKERS.get(c, []) if g in adata.var_names]

    # a. marker matrix plot
    axa = fig.add_subplot(outer[0, :2])
    sub_ = adata[adata.obs.cell_type.isin(order)].copy()
    sub_.obs["ct_plot"] = pd.Categorical(sub_.obs.cell_type.astype(str), categories=order)
    mp = sc.pl.matrixplot(sub_, markers, groupby="ct_plot",
                          standard_scale="var", ax=axa, show=False, return_fig=True, cmap="Greys")
    mp.legend(title="Scaled mean\nexpression", width=0.9)
    mp.make_figure()
    ax_ = mp.get_axes()
    m_ = ax_["mainplot_ax"]
    m_.set_xticklabels([t.get_text() for t in m_.get_xticklabels()], fontstyle="italic", rotation=90)
    m_.set_yticklabels([short(t.get_text()) for t in m_.get_yticklabels()])
    m_.tick_params(labelsize=7)
    if "color_legend_ax" in ax_:
        ax_["color_legend_ax"].tick_params(labelsize=7); ax_["color_legend_ax"].title.set_fontsize(7)
    m_.set_title("Cell types carry their canonical markers", loc="left", fontsize=8, pad=4)
    letter(fig, m_, "a", dx=-0.13)

    # b. agreement with the published labels
    axb = fig.add_subplot(outer[0, 2])
    A = agree.div(agree.sum(1), axis=0) * 100
    cols = [c for c in order if c in A.columns]
    A = A.reindex(columns=cols).fillna(0)
    rows = [r for r in order if r in A.index]
    A = A.reindex(index=rows)
    n_rows = agree.reindex(index=rows).sum(1)
    im = axb.imshow(A.values, cmap="Greys", vmin=0, vmax=100, aspect="auto")
    for i in range(A.shape[0]):
        for j in range(A.shape[1]):
            v = A.values[i, j]
            if v >= 0.5:
                axb.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=7,
                         color="white" if v > 55 else "black")
    axb.set_xticks(range(A.shape[1])); axb.set_xticklabels([short(c) for c in A.columns], rotation=90)
    axb.set_yticks(range(A.shape[0]))
    axb.set_yticklabels([f"{short(r)} ({int(n)})" for r, n in zip(A.index, n_rows)])
    axb.tick_params(length=0)
    for s_ in axb.spines.values():
        s_.set_visible(False)
    axb.set_xlabel("This annotation")
    axb.set_title("Matches the published labels (n)", loc="left")
    letter(fig, axb, "b", dx=-0.13)

    # c. genes per nucleus by mouse
    axc = fig.add_subplot(outer[1, 0])
    samples = sorted(adata.obs["sample"].unique(), key=lambda s: (s.startswith("CS"), s))
    adata.obs["sample"] = pd.Categorical(adata.obs["sample"], categories=samples)
    adata.uns["sample_colors"] = [GROUP_STYLE[re.sub(r"\d+$", "", s)]["color"] for s in samples]
    sc.pl.violin(adata, "n_genes_by_counts", groupby="sample", ax=axc, show=False, stripplot=False,
                 inner="box", log=True, rotation=90, linewidth=0.4)
    axc.set_xlabel(""); axc.set_ylabel("Genes per nucleus")
    axc.yaxis.set_major_locator(matplotlib.ticker.FixedLocator([500, 1000, 2000, 5000]))
    axc.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axc.set_yticklabels(["500", "1k", "2k", "5k"])
    axc.set_title("Depth per mouse", loc="left")
    letter(fig, axc, "c", dx=-0.07)

    # d. detection against sequencing depth
    axd = fig.add_subplot(outer[1, 1])
    ends = []
    for g, col in (("Adrb1", "#117733"), ("Fgfr1", "#333333"), ("Pth1r", "#AA4499"), ("Fgfr4", CM_COLOR)):
        dd = depth[depth.gene == g].sort_values("median_umi")
        y = dd.detection_pct.clip(lower=0.005).values
        axd.plot(dd.median_umi, y, marker="o", markersize=2.5, color=col, lw=0.9)
        ends.append((dd.median_umi.values[-1], y[-1], g, col))
    for xe, ye, g, col in ends:
        axd.text(xe * 1.08, ye, g, color=col, fontstyle="italic", va="center", fontsize=7)
    axd.set_xscale("log"); axd.set_yscale("log")
    axd.set_ylim(0.004, 100)
    axd.set_yticks([0.01, 0.1, 1, 10, 100]); axd.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
    axd.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axd.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([2000, 5000, 10000]))
    axd.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axd.set_xticklabels(["2k", "5k", "10k"])
    axd.set_xlim(1800, depth.median_umi.max() * 1.9)
    axd.set_xlabel("UMIs per nucleus (quintile median)")
    axd.set_ylabel("Cardiomyocyte nuclei with transcript (%)")
    axd.set_title("Fgfr4 stays rare at any depth", loc="left")
    letter(fig, axd, "d", dx=-0.07)

    # e. human vs mouse
    axe = fig.add_subplot(outer[1, 2])
    cr = cross.set_index("gene")
    genes = ["Fgfr1", "Fgfr4", "Kl", "Klb", "Pth1r"]
    lo = 0.005
    for i, g in enumerate(genes[::-1]):
        h = cr.loc[g, ["human_donor_median_pct", "human_donor_q1_pct", "human_donor_q3_pct"]].astype(float).values
        m = cr.loc[g, ["mouse_con_median_pct", "mouse_con_min_pct", "mouse_con_max_pct"]].astype(float).values
        for vals, dy, col, mk in ((h, 0.14, "#555555", "o"), (m, -0.14, "#0072B2", "s")):
            med, a1, a2 = np.maximum(vals, lo)
            axe.plot([a1, a2], [i + dy] * 2, color=col, lw=1.2, alpha=0.45, solid_capstyle="butt")
            axe.scatter(med, i + dy, s=14, marker=mk, color=col if vals[0] > 0 else "white",
                        edgecolors=col, lw=0.7, zorder=3)
    axe.set_xscale("log"); axe.set_xlim(lo * 0.6, 100)
    axe.set_xticks([lo, 0.1, 1, 10, 100]); axe.set_xticklabels(["0", "0.1", "1", "10", "100"])
    axe.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axe.set_yticks(range(len(genes))); axe.set_yticklabels(genes[::-1], fontstyle="italic")
    axe.set_ylim(-0.6, len(genes) + 0.5)
    axe.set_xlabel("Cardiomyocyte nuclei with transcript (%)")
    axe.legend(handles=[Line2D([], [], ls="", marker="o", color="#555555", markersize=4,
                               label="Human (202 donors)"),
                        Line2D([], [], ls="", marker="s", color="#0072B2", markersize=4,
                               label="Mouse control (4)")],
               loc="upper left", handletextpad=0.3, borderaxespad=0)
    axe.set_title("Fgfr4, Kl rare in both species", loc="left")
    letter(fig, axe, "e", dx=-0.07)
    path = os.path.join(outdir, "figures", "Fig_mouse_receptors_supplement")
    fig.savefig(path + ".pdf"); fig.savefig(path + ".png")
    plt.close(fig)
    return path + ".png"


def _width_check(fig, path, target_in=FIG_W):
    from PIL import Image
    im = Image.open(path)
    w = im.size[0] / im.info.get("dpi", (600,))[0]
    log(f"   {os.path.basename(path)}: {w:.2f} in wide (target {target_in:.2f} in)")


def figures_only(outdir):
    nature_style()
    adata = sc.read_h5ad(os.path.join(outdir, "figure_data.h5ad"))
    by_mouse = pd.read_csv(os.path.join(outdir, "tables", "detection_by_mouse_celltype.csv"))
    agree = pd.read_csv(os.path.join(outdir, "tables", "author_label_agreement.csv"), index_col=0)
    depth = pd.read_csv(os.path.join(outdir, "tables", "cm_detection_by_depth.csv"))
    cross = pd.read_csv(os.path.join(outdir, "tables", "cross_species_cardiomyocytes.csv"))
    p1 = draw_fig1(adata, by_mouse, outdir)
    p2 = draw_fig_supp(adata, agree, depth, cross, outdir)
    for p in (p1, p2):
        _width_check(None, p)
    log(f"figures: {p1}, {p2}")


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", required=True,
                    help="folder holding the figshare downloads 28784090/ and 28847951/")
    ap.add_argument("--data-dir", default=None, help="default: <root>/28784090/Processed data")
    ap.add_argument("--annot", default=None,
                    help="default: <root>/28847951/Result/5.Trajectories/sample_aggr/sample_aggr_partial.csv")
    ap.add_argument("--outdir", default=None, help="default: <root>/fgf_receptor_analysis")
    ap.add_argument("--human-donor-csv", default=None,
                    help="optional: vcm_donor_detection.csv from single_cell/05_pth1r_and_donors.py (per-donor human values)")
    ap.add_argument("--nmads", type=float, default=5)
    ap.add_argument("--mt-nmads", type=float, default=3)
    ap.add_argument("--mt-max", type=float, default=5.0, help="hard cap on mitochondrial %% (nuclei)")
    ap.add_argument("--min-genes", type=int, default=200)
    ap.add_argument("--n-hvg", type=int, default=3000)
    ap.add_argument("--n-pcs", type=int, default=30)
    ap.add_argument("--resolution", type=float, default=0.6)
    ap.add_argument("--min-nuclei-per-mouse", type=int, default=50)
    ap.add_argument("--no-harmony", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--n-jobs", type=int, default=None, help="threads (default: all available)")
    ap.add_argument("--save-h5ad", action="store_true", help="also save the full processed object")
    ap.add_argument("--figures-only", action="store_true",
                    help="redraw the figures from <outdir>/figure_data.h5ad and tables/ (no re-analysis)")
    a = ap.parse_args()

    data_dir = a.data_dir or os.path.join(a.root, "28784090", "Processed data")
    annot = a.annot or os.path.join(a.root, "28847951", "Result", "5.Trajectories",
                                    "sample_aggr", "sample_aggr_partial.csv")
    outdir = a.outdir or os.path.join(a.root, "fgf_receptor_analysis")
    for d in ("", "tables", "figures"):
        os.makedirs(os.path.join(outdir, d), exist_ok=True)
    if a.figures_only:
        figures_only(outdir)
        return
    sc.settings.verbosity = 1
    try:  # keep scanpy/pynndescent within numba's thread limit
        import numba
        sc.settings.n_jobs = max(1, min(a.n_jobs or os.cpu_count(), numba.config.NUMBA_NUM_THREADS))
    except ImportError:
        sc.settings.n_jobs = a.n_jobs or 1
    np.random.seed(a.seed)
    set_style()

    log("1. load"); adatas = load(data_dir)
    log("2-3. QC and doublets (Scrublet, per sample)")
    adatas, qc_tab = qc(adatas, a.nmads, a.mt_nmads, a.mt_max, a.min_genes, a.seed)
    adata = ad.concat(adatas, join="inner", merge="same")
    del adatas
    adata.obs_names_make_unique()
    qc_tab["nuclei_final"] = qc_tab["sample"].map(adata.obs["sample"].value_counts()).astype(int)
    qc_tab["median_umi"] = qc_tab["sample"].map(adata.obs.groupby("sample", observed=True).total_counts.median())
    qc_tab["median_genes"] = qc_tab["sample"].map(adata.obs.groupby("sample", observed=True).n_genes_by_counts.median())
    qc_tab.to_csv(os.path.join(outdir, "tables", "qc_summary.csv"), index=False)
    log(f"   after QC and doublet removal: {adata.n_obs:,} nuclei")

    log("4. normalise, HVG, PCA, integration, clustering")
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=a.n_hvg,
                                layer="counts", batch_key="sample")
    sc.pp.pca(adata, n_comps=50, mask_var="highly_variable", random_state=a.seed)
    rep = "X_pca"
    if not a.no_harmony:
        try:
            sc.external.pp.harmony_integrate(adata, "sample", random_state=a.seed)
            rep = "X_pca_harmony"
        except Exception as e:  # harmonypy missing or failed
            log(f"   Harmony unavailable ({e}); continuing without integration")
    sc.pp.neighbors(adata, use_rep=rep, n_pcs=a.n_pcs, random_state=a.seed)
    sc.tl.leiden(adata, resolution=a.resolution, flavor="igraph", n_iterations=2,
                 directed=False, random_state=a.seed)
    sc.tl.umap(adata, random_state=a.seed)

    log("5. annotate")
    ann_tab = annotate(adata, a.resolution, a.seed)
    ann_tab.to_csv(os.path.join(outdir, "tables", "cluster_annotation.csv"))
    sizes = adata.obs.cell_type.value_counts()
    order = [c for c in sizes.index if c != "Unresolved"]
    log("   " + ", ".join(f"{c} {n:,}" for c, n in sizes.items()))

    authors, overlap, mapping = map_author_labels(annot, adata)
    overlap.to_csv(os.path.join(outdir, "tables", "author_suffix_to_sample_overlap.csv"))
    authors["ours"] = authors.obs_name.map(adata.obs.cell_type.astype(str))
    found = authors.dropna(subset=["ours"])
    agree = pd.crosstab(found.Cluster.map(AUTHOR_TO_OURS).fillna(found.Cluster), found.ours)
    agree.to_csv(os.path.join(outdir, "tables", "author_label_agreement.csv"))
    exp = found.Cluster.map(AUTHOR_TO_OURS)
    pct_agree = 100 * (exp == found.ours).mean()
    cm_auth = found[found.Cluster == "Ventricular_cardiomyocytes"]
    cm_agree = 100 * (cm_auth.ours == CM).mean()
    log(f"   authors' labels: {len(found):,}/{len(authors):,} nuclei retained; "
        f"overall agreement {pct_agree:.1f}%; cardiomyocytes {cm_agree:.1f}%")

    log("6. quantify")
    genes = CORE + REFERENCE + CONTAMINATION
    missing = [g for g in genes if g not in adata.var_names]
    if missing:
        log(f"   not in the reference annotation: {missing}")
    by_ct, by_mouse = quantify(adata, genes, a.min_nuclei_per_mouse)
    by_ct.to_csv(os.path.join(outdir, "tables", "detection_by_celltype.csv"), index=False)
    by_mouse.to_csv(os.path.join(outdir, "tables", "detection_by_mouse_celltype.csv"), index=False)

    cmc = by_ct[(by_ct.cell_type == CM) & by_ct.gene.isin(CONTAMINATION)]
    other = cmc[cmc.gene != "Alb"]
    floor = {"n_genes": len(cmc), "median_pct": float(other.detection_pct.median()),
             "max_pct": float(other.detection_pct.max()),
             "absent_pct": float(cmc.loc[cmc.gene == "Alb", "detection_pct"].iloc[0]) if (cmc.gene == "Alb").any() else np.nan,
             "genes": dict(zip(cmc.gene, cmc.detection_pct.round(4))),
             "note": ("median_pct: other lineages' markers detected in cardiomyocyte nuclei (ambient RNA "
                      "and doublets; bounds what can be attributed to cardiomyocytes for genes abundant "
                      "elsewhere). absent_pct: Alb, a gene not expressed in heart.")}
    json.dump(floor, open(os.path.join(outdir, "tables", "cm_contamination_floor.json"), "w"), indent=1)

    depth = depth_bins(adata, CORE + ["Adrb1"])
    depth.to_csv(os.path.join(outdir, "tables", "cm_detection_by_depth.csv"), index=False)

    # CON vs CS in cardiomyocytes (n = 4 vs 4; exact Mann-Whitney)
    rows = []
    cmm = by_mouse[by_mouse.cell_type == CM]
    for g in CORE + REFERENCE:
        x = cmm[(cmm.gene == g) & (cmm.group == "CON")].detection_pct
        y = cmm[(cmm.gene == g) & (cmm.group == "CS")].detection_pct
        p = mannwhitneyu(x, y, alternative="two-sided", method="exact").pvalue if len(x) and len(y) else np.nan
        rows.append({"gene": g, "CON_median_pct": x.median(), "CS_median_pct": y.median(),
                     "n_CON": len(x), "n_CS": len(y), "mannwhitney_exact_p": p})
    pd.DataFrame(rows).to_csv(os.path.join(outdir, "tables", "cm_con_vs_cs.csv"), index=False)

    log("7. cross-species")
    con = cmm[cmm.group == "CON"].groupby("gene").detection_pct
    pooled_con = by_mouse
    m_con = (adata.obs.cell_type == CM).values & (adata.obs.group == "CON").values
    pc = detection(adata.layers["counts"][:, [adata.var_names.get_loc(g) for g in CORE]], m_con) * 100
    cross = HUMAN_VCM.rename(columns={"pooled_pct": "human_pooled_pct",
                                      "donor_median_pct": "human_donor_median_pct",
                                      "donor_q1_pct": "human_donor_q1_pct",
                                      "donor_q3_pct": "human_donor_q3_pct"}).copy()
    if a.human_donor_csv:
        hd = pd.read_csv(a.human_donor_csv)
        for gh in cross.gene_human:
            col = f"{gh}_pct"
            if col in hd.columns:
                q = hd[col].quantile([0.25, 0.5, 0.75]).values
                cross.loc[cross.gene_human == gh, ["human_donor_q1_pct", "human_donor_median_pct",
                                                   "human_donor_q3_pct"]] = q
    cross["mouse_con_pooled_pct"] = cross.gene.map(dict(zip(CORE, pc)))
    cross["mouse_con_median_pct"] = cross.gene.map(con.median())
    cross["mouse_con_min_pct"] = cross.gene.map(con.min())
    cross["mouse_con_max_pct"] = cross.gene.map(con.max())
    cross["mouse_to_human_pooled_ratio"] = cross.mouse_con_pooled_pct / cross.human_pooled_pct
    cross["human_source"] = HUMAN_SOURCE
    cross.to_csv(os.path.join(outdir, "tables", "cross_species_cardiomyocytes.csv"), index=False)

    log("8. figures")
    slim_for_figures(adata).write_h5ad(os.path.join(outdir, "figure_data.h5ad"), compression="gzip")
    figures_only(outdir)

    # summary.md
    cm_n = int((adata.obs.cell_type == CM).sum())
    f4 = by_ct[(by_ct.cell_type == CM) & (by_ct.gene == "Fgfr4")].iloc[0]
    f1 = by_ct[(by_ct.cell_type == CM) & (by_ct.gene == "Fgfr1")].iloc[0]
    with open(os.path.join(outdir, "summary.md"), "w") as fh:
        fh.write(f"# Mouse LV receptor analysis (PMID 40651984)\n\n")
        fh.write(f"- Nuclei after QC and doublet removal: {adata.n_obs:,} from {adata.obs['sample'].nunique()} mice.\n")
        fh.write(f"- Ventricular cardiomyocytes: {cm_n:,}.\n")
        fh.write(f"- Agreement with the authors' labels: {pct_agree:.1f}% overall, "
                 f"{cm_agree:.1f}% for cardiomyocytes ({len(found):,} of {len(authors):,} labelled nuclei retained).\n")
        fh.write(f"- Fgfr4 in cardiomyocytes (all mice pooled): {f4.detection_pct:.3f}% "
                 f"({int(f4.n_detected)}/{int(f4.n_nuclei)}); Fgfr1 {f1.detection_pct:.1f}%.\n")
        fh.write(f"- Contamination floor in cardiomyocytes: median {floor['median_pct']:.3f}%, "
                 f"max {floor['max_pct']:.3f}% over {floor['genes']}.\n\n")
        fh.write("## Cardiomyocytes, control mice vs human\n\n")
        fh.write(cross[["gene", "human_pooled_pct", "human_donor_median_pct", "mouse_con_pooled_pct",
                        "mouse_con_median_pct", "mouse_to_human_pooled_ratio"]].to_markdown(index=False, floatfmt=".4g"))
        fh.write("\n\nParameters: " + json.dumps(vars(a)) + "\n")
        fh.write(f"\nAuthor suffix to sample mapping: {mapping}\n")
        fh.write(f"\nscanpy {sc.__version__}, anndata {ad.__version__}\n")
    if a.save_h5ad:
        adata.obs.columns = [c.replace("/", "_") for c in adata.obs.columns]
        adata.write_h5ad(os.path.join(outdir, "mouse_lv_processed.h5ad"), compression="gzip")
    log(f"done -> {outdir}")


if __name__ == "__main__":
    main()
