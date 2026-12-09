"""Fig. 1f: cell-surface detection of FGF receptors, Klotho and PTH1R in heart cells.

Dot matrix of detected or not detected in cardiomyocytes, cardiac fibroblasts,
endothelial cells and smooth muscle cells, with the number of surface proteins
identified per cell type.

Source: CellSurfer, cell-surface proteomics of human heart cell types (Gundry
laboratory; supplementary tables of PMC10030153).
Reads from data/derived: cellsurfer_FGFR_KL_PTH1R_matrix.tsv.
Writes figures/fgf_receptors_klotho_pth1r_heart_surfaceome.svg.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, **{'savefig.bbox': 'standard', 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'], 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5}})
NAMES = {'KL': 'α-Klotho (KL)', 'KLB': 'β-Klotho (KLB)', 'SLC20A1': 'PiT-1 (SLC20A1)', 'SLC20A2': 'PiT-2 (SLC20A2)'}

from matplotlib.lines import Line2D
m = pd.read_csv(DERIVED / "cellsurfer_FGFR_KL_PTH1R_matrix.tsv", sep="\t")
CT = ["Cardiomyocytes", "Cardiac fibroblasts", "Endothelial cells", "Smooth muscle cells"]; NID = [730, 818, 489, 386]
FOC, REF, OFF = "#1f3b5c", "#8f8f8f", "#b5b5b5"
fig = plt.figure(figsize=(3.3, 4.3)); ax = fig.add_axes([0.475, 0.095, 0.36, 0.715])
y = 0.0; ys = []; prev = None
for r in m.itertuples():
    if prev is not None and r.block != prev: y += 0.75
    ys.append(y); prev = r.block; y += 1
m["y"] = ys
for r in m.itertuples():
    ref = r.block in ("Detected reference receptors", "Cell-type markers")
    for j, c in enumerate(CT):
        if getattr(m, c)[r.Index] == 1: ax.scatter(j, r.y, s=34, color=REF if ref else FOC, lw=0, zorder=3)
        else: ax.scatter(j, r.y, s=30, facecolor="white", edgecolor=OFF, lw=0.6, zorder=3)
    ax.text(-0.75, r.y, NAMES.get(r.gene, r.gene), ha="right", va="center", fontsize=7, fontweight="bold" if r.gene == "FGFR4" else "normal", color="#555555" if ref else "black")
for b, s in m.groupby("block", sort=False):
    ax.plot([-0.55, -0.55], [s.y.min() - 0.35, s.y.max() + 0.35], color="#8f8f8f" if b in ("Detected reference receptors", "Cell-type markers") else "black", lw=0.6, clip_on=False)
ax.set_xlim(-0.5, 3.5); ax.set_ylim(m.y.max() + 1.9, -0.7)
for s in ax.spines.values(): s.set_visible(False)
ax.set_xticks([]); ax.set_yticks([])
for j, c in enumerate(["Cardiomyocytes", "Fibroblasts", "Endothelial cells", "Smooth muscle cells"]):
    ax.text(j, -0.85, c, rotation=40, ha="left", va="bottom", fontsize=7, rotation_mode="anchor")
    ax.text(j, m.y.max() + 1.25, str(NID[j]), ha="center", va="center", fontsize=7, color="#555555")
ax.text(-0.75, m.y.max() + 1.25, "Surface proteins identified", ha="right", va="center", fontsize=7, color="#555555")
h = [Line2D([], [], marker="o", ls="", ms=5.2, color=FOC, markeredgewidth=0, label="Detected"), Line2D([], [], marker="o", ls="", ms=4.9, markerfacecolor="white", markeredgecolor=OFF, markeredgewidth=0.6, label="Not detected")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.62, 0.0), ncol=2, frameon=False, fontsize=7, handletextpad=0.2, columnspacing=1.2)

fig.savefig(FIGURES / "fgf_receptors_klotho_pth1r_heart_surfaceome.svg")
