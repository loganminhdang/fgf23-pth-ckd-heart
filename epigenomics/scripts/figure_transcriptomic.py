"""Dot plot of FGFR4, PTH1R, FGFR1, KL, KLB and six lineage markers by cell class in normal
human heart, from CELLxGENE Census (a subsample capped at 5,000 cells per class).

Needs ``data/derived/heart_single_cell_umap.h5ad``, built by
``fetch_10_single_cell_heart.py`` (requires ``cellxgene-census`` and ``scanpy``).
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, matplotlib, matplotlib.pyplot as plt
import scanpy as sc
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter

apply_figure_style(sizes=(8, 7, 7))

ad = sc.read_h5ad(f'{DERIVED}/heart_single_cell_umap.h5ad')
U = ad.obsm['X_umap']
import os as _os
_CF=str(DERIVED / 'sc_condition_detection.tsv')
HAVE_COND=_os.path.exists(_CF)
R = pd.read_csv(_CF, sep='\t') if HAVE_COND else pd.DataFrame(columns=['gene','cls','disease','n_cells','pct_pos'])

ORDER = ['Cardiomyocyte', 'Fibroblast', 'Mural (pericyte, SMC)', 'Endothelial',
         'Endocardial', 'Lymphatic EC', 'Mesothelial / epicardial', 'Adipocyte',
         'Neuronal / Schwann', 'Immune']
SHORT = {'Cardiomyocyte': 'Cardiomyocyte', 'Fibroblast': 'Fibroblast',
         'Mural (pericyte, SMC)': 'Mural', 'Endothelial': 'Endothelial',
         'Endocardial': 'Endocardial', 'Lymphatic EC': 'Lymphatic EC',
         'Mesothelial / epicardial': 'Mesothelial', 'Adipocyte': 'Adipocyte',
         'Neuronal / Schwann': 'Neuronal', 'Immune': 'Immune'}
PAL = ['#08519c', '#e6550d', '#31a354', '#6baed6', '#9e9ac8', '#74c476',
       '#fdae6b', '#c7e9c0', '#bcbddc', '#969696']
CMAP = plt.get_cmap('Reds')

def expr(g):
    return np.asarray(ad[:, g].X.todense()).ravel()

# Methods: fgfr4_pth1r_transcriptomic.svg
# 1. Cells: 50,000 nuclei and cells from normal human heart, CELLxGENE Census 2025-11-08,
#    primary data only, at most 5,000 per harmonised class from 1,963,037 cells; counts
#    normalised to 10,000 per cell and log1p-transformed.
# 2. Dot area is the percentage of cells with at least one count; colour is the mean
#    log-normalised expression among all cells of the class.

fig = plt.figure(figsize=(7.2, 3.6))
axD = fig.add_axes([0.200, 0.300, 0.620, 0.520])

# --- dot plot ---
DG = ['FGFR4', 'PTH1R', 'FGFR1', 'KL', 'KLB', 'TNNT2', 'DCN', 'RGS5', 'PECAM1', 'NPR3', 'MSLN', 'PTPRC']
pct = np.zeros((len(ORDER), len(DG))); mean = np.zeros_like(pct)
for i, c in enumerate(ORDER):
    m = (ad.obs.cls == c).values
    for j, g in enumerate(DG):
        v = expr(g)[m]
        pct[i, j] = 100 * (v > 0).mean(); mean[i, j] = v.mean()
mn = mean / np.maximum(mean.max(0, keepdims=True), 1e-9)
for i in range(len(ORDER)):
    for j in range(len(DG)):
        axD.scatter(j, i, s=4 + 1.5 * pct[i, j], c=[CMAP(mn[i, j])],
                    lw=0.3, edgecolors='#777777', zorder=2)
axD.set_xticks(range(len(DG))); axD.set_xticklabels(DG, fontsize=7, style='italic', rotation=40, ha='right')
axD.set_yticks(range(len(ORDER))); axD.set_yticklabels([SHORT[c] for c in ORDER], fontsize=7)
axD.tick_params(axis='both', length=0)
axD.set_xlim(-0.6, len(DG) - 0.4); axD.set_ylim(len(ORDER) - 0.5, -0.5)
axD.set_axisbelow(True); axD.grid(True, color='#eeeeee', lw=0.5)
set_frame(axD, 'none')
h = [Line2D([], [], marker='o', ls='', color='#999999', ms=np.sqrt(4 + 1.5 * p) / 1.6,
            label=f'{p:g}') for p in [1, 25, 50, 75]]
axD.legend(handles=h, loc='lower left', bbox_to_anchor=(1.01, 0.46), frameon=False,
           fontsize=6.5, title='% cells\npositive', title_fontsize=6.5, labelspacing=0.75,
           handletextpad=0.5, borderpad=0.2)
cax2 = fig.add_axes([0.848, 0.470, 0.009, 0.095])
cb2 = fig.colorbar(plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(0, 1)), cax=cax2)
cb2.set_ticks([0, 1]); cb2.set_ticklabels(['min', 'max']); cb2.ax.tick_params(labelsize=6.5, length=1.5, pad=1)
cb2.set_label('mean expr.', fontsize=6.5, labelpad=2)
panel_letter(axD, 'd', dx=-0.175, dy=1.06)

out = str(FIGURES / 'fgfr4_pth1r_transcriptomic.svg')
fig.savefig(out, dpi=400); fig.savefig(f'{DERIVED}/transc.png', dpi=200)

plt.close(fig)
