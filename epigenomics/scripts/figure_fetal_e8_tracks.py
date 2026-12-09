"""Draw accessibility tracks across the FGFR4 locus in fetal cell groups.

Accessibility (25 bp bins, relative to each cluster's local 99th percentile) is
averaged over the clusters of five cell groups. Clusters dominated by a single
donor (top_donor_share >= 0.9) are dropped. Elements Promoter, E7, E8, E9 and
E16 are drawn under the RefSeq Select gene models; E8 is shaded.

Public resource: Human Development Multiome Atlas (Liu, Jessa et al., Nature
2026, doi 10.1038/s41586-026-10326-9).
Reads from data/derived: T1_fgfr4_locus_signal_25bp.tsv, T1_cluster_scale.tsv,
T1_genes_refseq_select.tsv, hdma_FGFR4_E8_accessibility_vs_expression.tsv.
Writes figures/fgfr4_e8_fetal_tracks.svg.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out", **{'savefig.bbox': 'standard', 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'], 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5}})

from matplotlib.patches import Rectangle
LO, HI, TSS = 177_070_000, 177_125_000, 177_086_914
kb = lambda p: (np.asarray(p, float) - TSS) / 1000
sigw = pd.read_csv(DERIVED / "T1_fgfr4_locus_signal_25bp.tsv", sep="\t"); scale = pd.read_csv(DERIVED / "T1_cluster_scale.tsv", sep="\t"); genes = pd.read_csv(DERIVED / "T1_genes_refseq_select.tsv", sep="\t")
def grp(c):
    n = c.split(": ", 1)[1]
    if "myogenic progenitor" in n: return "Myogenic progenitors"
    if "myoblast" in n or "myocyte" in n: return "Myoblasts and myocytes"
    if "CM" in n: return "Cardiomyocytes"
    if "fibroblast" in n: return "Fibroblasts"
    if "smooth muscle" in n or "pericyte" in n: return "Smooth muscle and pericytes"
    return None
scale["group"] = scale.cluster.map(grp)
acc = pd.read_csv(DERIVED / "hdma_FGFR4_E8_accessibility_vs_expression.tsv", sep="\t")
scale = scale.merge(acc[["cluster", "top_donor_share"]], on="cluster", how="left")
scale = scale[scale.top_donor_share < 0.9].copy()
GROUPS = ["Myogenic progenitors", "Myoblasts and myocytes", "Cardiomyocytes", "Fibroblasts", "Smooth muscle and pericytes"]
COL = dict(zip(GROUPS, ["#0072B2", "#D55E00", "#6A3D9A", "#009E73", "#E69F00"]))
x = kb(sigw.bin_start + 12.5)
mean = {g: np.mean([sigw[r.file_stem].values / r.bg_p99 for r in scale[scale.group == g].itertuples()], axis=0) for g in GROUPS}
nclu = scale.groupby("group").size().to_dict()
ELEM = {"Promoter": (177_085_915, 177_087_915), "E7": (177_094_178, 177_095_382), "E8": (177_098_065, 177_099_368), "E9": (177_100_625, 177_101_284), "E16": (177_116_211, 177_117_879)}
E8 = ELEM["E8"]; XL = (kb(LO), kb(HI))

fig = plt.figure(figsize=(4.72, 3.55))
gs = fig.add_gridspec(6, 1, height_ratios=[0.95, 1, 1, 1, 1, 1], hspace=0.16, left=0.105, right=0.985, top=0.985, bottom=0.115)
axG = fig.add_subplot(gs[0]); axs = [fig.add_subplot(gs[i + 1]) for i in range(5)]
for s in axG.spines.values(): s.set_visible(False)
axG.set_xticks([]); axG.set_yticks([]); axG.set_xlim(*XL); axG.set_ylim(-1.55, 2.3)
for g, d in genes.groupby("gene"):
    a, b = max(d.txStart.iloc[0], LO), min(d.txEnd.iloc[0], HI)
    axG.plot(kb([a, b]), [0, 0], color="black", lw=0.6)
    for e in d.itertuples():
        axG.add_patch(Rectangle((kb(e.exonStart), -0.38), (e.exonEnd - e.exonStart) / 1000, 0.76, color="black", lw=0))
    axG.annotate("", xy=(kb(a) + 1.6, 0.95), xytext=(kb(a), 0.95), arrowprops=dict(arrowstyle="->", lw=0.6, color="black", mutation_scale=6))
    axG.plot([kb(a), kb(a)], [0, 0.95], color="black", lw=0.6)
    axG.text(kb(a) - 0.5, 0, g, style="italic", ha="right", va="center", fontsize=7)
for name, (s, e) in ELEM.items():
    foc = name == "E8"
    axG.add_patch(Rectangle((kb(s), -1.45), (e - s) / 1000, 0.5, color="black" if foc else "#9a9a9a", lw=0))
    axG.text(kb((s + e) / 2), 1.5 if name != "Promoter" else 1.5, name, ha="center", va="bottom", fontsize=7, fontweight="bold" if foc else "normal", color="black" if foc else "#555555")
axG.plot([-14.5, -9.5], [1.2, 1.2], color="black", lw=0.8); axG.text(-12, 1.45, "5 kb", ha="center", va="bottom", fontsize=7)
ymax = 1.06 * max(m.max() for m in mean.values())
for ax, g in zip(axs, GROUPS):
    ax.fill_between(x, 0, mean[g], color=COL[g], lw=0, step="mid")
    ax.axvspan(kb(E8[0]), kb(E8[1]), color="#000000", alpha=0.09, lw=0, zorder=0)
    ax.set_xlim(*XL); ax.set_ylim(0, ymax); ax.set_yticks([0, 5]); ax.tick_params(labelbottom=False, bottom=False)
    ax.text(0.008, 0.9, f"{g} (n = {nclu[g]})", transform=ax.transAxes, ha="left", va="top", fontsize=7, color=COL[g], fontweight="bold")
axs[-1].tick_params(labelbottom=True, bottom=True); axs[-1].set_xlabel("Distance from FGFR4 transcription start site (kb)")
fig.text(0.018, (axs[0].get_position().y1 + axs[-1].get_position().y0) / 2, "Chromatin accessibility (relative to local 99th percentile)", rotation=90, ha="center", va="center", fontsize=7)

fig.savefig(FIGURES / "fgfr4_e8_fetal_tracks.svg")
