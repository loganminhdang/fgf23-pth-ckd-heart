"""Plot E8 accessibility against FGFR4 expression across fetal clusters.

Each point is one cell cluster of the fetal atlas: FGFR4 pseudobulk expression
(counts per million) against normalized ATAC signal at E8, with the Spearman
correlation over the plotted clusters. Clusters dominated by a single donor
(top_donor_share >= 0.9) are dropped. Points are coloured by cell group.

Public resource: Human Development Multiome Atlas (Liu, Jessa et al., Nature
2026, doi 10.1038/s41586-026-10326-9).
Reads from data/derived: hdma_FGFR4_E8_accessibility_vs_expression.tsv.
Writes figures/fgfr4_e8_accessibility_vs_expression.svg.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out", **{'savefig.bbox': 'standard', 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'], 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4, 'xtick.minor.size': 1.5, 'ytick.minor.size': 1.5}})

from scipy.stats import spearmanr
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import FancyArrowPatch
d = pd.read_csv(DERIVED / "hdma_FGFR4_E8_accessibility_vs_expression.tsv", sep="\t")
d["cpm"] = d.pseudobulk_cp10k * 100
def grp(c):
    n = c.split(": ", 1)[1]
    if "myogenic progenitor" in n: return "PAX3+ myogenic progenitors"
    if "myoblast" in n: return "PAX7+ myoblasts"
    if "myocyte" in n: return "Myocytes"
    if "CM" in n: return "Cardiomyocytes"
    if "fibroblast" in n: return "Fibroblasts"
    if "smooth muscle" in n or "pericyte" in n: return "Smooth muscle and pericytes"
    return "Other cell types"
d["g"] = d.cluster.map(grp)
n_all = len(d); d = d[d.top_donor_share < 0.9].copy()
GROUPS = ["PAX3+ myogenic progenitors", "PAX7+ myoblasts", "Myocytes", "Cardiomyocytes", "Fibroblasts", "Smooth muscle and pericytes", "Other cell types"]
COL = dict(zip(GROUPS, ["#0072B2", "#8C2D04", "#D55E00", "#6A3D9A", "#009E73", "#E69F00", "#9a9a9a"]))
MK = {g: "o" for g in GROUPS}
fig = plt.figure(figsize=(4.33, 2.4))
ax = fig.add_axes([0.15, 0.165, 0.43, 0.43 * 4.33 / 2.4])
for g in GROUPS[::-1]:
    s = d[d.g == g]; one = s.top_donor_share >= 0.9; z = 2 if g == GROUPS[-1] else 4; sz = 15 if MK[g] == "D" else 16
    ax.scatter(s.cpm[~one], s.E8_rel[~one], s=sz, marker=MK[g], color=COL[g], edgecolor="white", linewidth=0.3, zorder=z)
    ax.scatter(s.cpm[one], s.E8_rel[one], s=sz - 3, marker=MK[g], facecolor="white", edgecolor=COL[g], linewidth=0.9, zorder=z)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.2, 150); ax.set_ylim(0.008, 34)
fmt = FuncFormatter(lambda v, _: f"{v:g}"); ax.xaxis.set_major_formatter(fmt); ax.yaxis.set_major_formatter(fmt)
ax.set_xlabel("FGFR4 expression (counts per million)"); ax.set_ylabel("E8 accessibility\n(normalized ATAC signal)")
r, p = spearmanr(d.E8_rel, d.cpm)
ax.text(0.97, 0.04, f"Spearman r = {r:.2f}\nn = {len(d)} clusters", transform=ax.transAxes, ha="right", va="bottom", fontsize=7)
ax.text(5.0, 2.9, "PAX3+ progenitors", ha="right", va="center", fontsize=7, color=COL["PAX3+ myogenic progenitors"])
ax.text(52, 17, "PAX7+ myoblasts", ha="center", va="center", fontsize=7, color=COL["PAX7+ myoblasts"])
ax.text(0.235, 0.0125, "Cardiomyocytes", ha="left", va="center", fontsize=7, color=COL["Cardiomyocytes"])
ax.text(15.5, 9.3, "Myocytes", ha="right", va="center", fontsize=7, color=COL["Myocytes"])
h = [Line2D([], [], marker=MK[g], ls="", ms=3.6 if MK[g] == "D" else 4, color=COL[g], markeredgecolor="white", markeredgewidth=0.3, label=g) for g in GROUPS]
leg = fig.legend(handles=h, loc="center left", bbox_to_anchor=(0.615, 0.56), frameon=False, fontsize=7, handletextpad=0.3, labelspacing=0.45, borderaxespad=0,
                 title="Each point is one cell cluster", title_fontsize=7, alignment="left")

fig.savefig(FIGURES / "fgfr4_e8_accessibility_vs_expression.svg")
