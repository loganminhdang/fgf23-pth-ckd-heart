"""Supplementary Fig. 1f: whole-cell proteome detection across 27 human cell types.

Heat map of FGF receptors, Klotho, PTH1R, VDR, CASR and the phosphate
transporters, coloured by the protein's abundance percentile within the cell
type; small grey dots are proteins not measured.

Source: Human Protein Atlas Deep Visual Proteomics atlas.
Reads from data/derived: dvp_FGFR_KL_PTH1R_by_cell_type.tsv.
Writes figures/fgf_receptors_klotho_pth1r_cell_type_proteome.svg.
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

d = pd.read_csv(DERIVED / "dvp_FGFR_KL_PTH1R_by_cell_type.tsv", sep="\t")
GENES = ["FGFR1", "FGFR2", "FGFR3", "FGFR4", "FGFRL1", "KL", "KLB", "PTH1R", "VDR", "CASR", "SLC20A1", "SLC20A2"]
GR = [("Heart and vessels", ["cardiomyocytes", "capillaries", "smooth muscle cells"]), ("Kidney", ["proximal tubules", "distal tubules", "collecting ducts", "glomeruli"]),
      ("Liver", ["hepatocytes"]), ("Pancreas", ["pancreas epithelial cells", "pancreatic islets"]), ("Other epithelia", ["alveolar cells type 1", "alveolar cells type 2", "large ducts", "keratinocytes", "secretory cells", "ciliated cells", "granulosa cells"]),
      ("Germ", ["oocytes"]), ("Brain", ["neurons", "astrocytes and neuropil", "microglia and neuropil"]), ("Immune", ["neutrophils", "macrophages", "cd4 t-cells", "cd8 t-cells", "b-cells"])]
assert sorted(c for _, cs in GR for c in cs) == sorted(set(d.cell_type.unique()) - {"skeletal myofibers"})
nice = lambda c: {"cd4 t-cells": "CD4 T cells", "cd8 t-cells": "CD8 T cells", "b-cells": "B cells", "capillaries": "Heart capillaries", "smooth muscle cells": "Vascular smooth muscle"}.get(c, c[0].upper() + c[1:])
fig = plt.figure(figsize=(7.2, 3.9)); ax = fig.add_axes([0.125, 0.345, 0.745, 0.555])
cmap = mpl.colormaps["Blues"]; norm = mpl.colors.Normalize(-25, 100)
x = 0.0; xpos = {}
for gi, (g, cs) in enumerate(GR):
    x0 = x
    for c in cs: xpos[c] = x; x += 1
    ax.plot([x0 - 0.3, x - 0.7], [-1.0, -1.0], color="black", lw=0.6, clip_on=False)
    ax.text((x0 + x - 1) / 2, -1.25, g, ha="center", va="bottom", fontsize=7)
    x += 0.6
for c in ("cardiomyocytes", "capillaries", "smooth muscle cells"): ax.axvspan(xpos[c] - 0.5, xpos[c] + 0.5, color="#000000", alpha=0.07, lw=0, zorder=0)
for i, g in enumerate(GENES):
    s = d[d.gene == g].set_index("cell_type")
    for c, xx in xpos.items():
        v = s.pct.get(c, np.nan)
        if np.isnan(v): ax.scatter(xx, i, s=2.5, color="#b5b5b5", lw=0, zorder=3)
        else: ax.scatter(xx, i, s=36, color=cmap(norm(v)), edgecolor="#3a3a3a", lw=0.3, zorder=3)
    ax.text(-0.9, i, NAMES.get(g, g), ha="right", va="center", fontsize=7, fontweight="bold" if g == "FGFR4" else "normal")
ax.set_xlim(-0.6, max(xpos.values()) + 0.6); ax.set_ylim(len(GENES) - 0.4, -0.75)
for sp in ax.spines.values(): sp.set_visible(False)
ax.set_yticks([]); ax.set_xticks(list(xpos.values()))
ax.set_xticklabels([nice(c) for c in xpos], rotation=90, ha="center", va="top"); ax.tick_params(axis="x", length=0, pad=2)
for lab, c in zip(ax.get_xticklabels(), xpos):
    if c in ("cardiomyocytes", "capillaries", "smooth muscle cells"): lab.set_fontweight("bold")
cax = fig.add_axes([0.89, 0.49, 0.011, 0.27]); sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, 100), cmap=mpl.colors.ListedColormap(cmap(norm(np.linspace(0, 100, 256)))))
cb = fig.colorbar(sm, cax=cax, ticks=[0, 50, 100]); cb.set_label("Abundance percentile\nwithin cell type"); cb.outline.set_linewidth(0.4)

fig.savefig(FIGURES / "fgf_receptors_klotho_pth1r_cell_type_proteome.svg")
