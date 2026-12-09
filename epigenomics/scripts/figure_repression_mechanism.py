"""Methylation across sorted heart cell types, and the promoter state of both genes.

a  Mean CpG methylation over each element in four sorted heart populations.
b  Cardiomyocyte minus fibroblast difference, against a grey band of the same
   difference over flanking element-free windows.
c  Promoters on H3K4me3 against H3K27me3.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, matplotlib, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FixedFormatter

apply_figure_style(sizes=(8, 7, 7))

M = pd.read_csv(str(DERIVED / 'cm_methylation_fgfr4_vs_pth1r.tsv'), sep='\t')
CT = ['Cardiomyocyte', 'Heart fibroblast', 'Smooth muscle', 'Endothelium']
CTS = ['Cardiomyocyte', 'Heart fibroblast', 'Smooth muscle', 'Endothelium']
ORD = ['promoter CpG island', 'X5  +2.5 kb', 'E7  +7.9 kb', 'E8  +11.8 kb',
       'MANE TSS ±500', 'PA1 CpG island', 'P8  −9.8 kb', 'CMU4  +36.3 kb']
RL = {'promoter CpG island': 'promoter CGI', 'X5  +2.5 kb': 'X5  +2.5 kb',
      'E7  +7.9 kb': 'E7  +7.9 kb', 'E8  +11.8 kb': 'E8  +11.8 kb',
      'MANE TSS ±500': 'MANE TSS', 'PA1 CpG island': 'PA1 CGI  +5.5 kb',
      'P8  −9.8 kb': 'P8  −9.8 kb', 'CMU4  +36.3 kb': 'CMU4  +36.3 kb'}
M = M.set_index('region').loc[ORD].reset_index()
A = M[CT].values
diff = (M['Cardiomyocyte'] - M['Heart fibroblast']).values
BG = (0.033, 0.065)          # flanking 20 kb control windows, CM − fibroblast

# Promoter state from the ENCODE tracks. H3K27me3 is enrichment over the track median across
# BACKGROUND, fixed so that the denominator does not depend on the plotted window.
BACKGROUND = {'FGFR4': (177_060_000, 177_125_000),
              'PTH1R': (46_840_000, 46_925_000)}


def hist(locus, lab, a, b, how='max'):
    """Signal over [a, b], and the same value as a multiple of the background."""
    d = np.load(f'{DERIVED}/tracks_{locus.lower()}.npz', allow_pickle=True)
    S, L = d['signal'], [str(x) for x in d['labels']]
    x = np.linspace(int(d['start']), int(d['end']), int(d['nbins']))
    i = L.index(lab)
    m = (x >= a) & (x <= b)
    v = S[i][m]; v = v[~np.isnan(v)]
    val = v.max() if how == 'max' else v.mean()
    lo, hi = BACKGROUND[locus]
    bg = S[i][(x >= lo) & (x <= hi)]
    return val, val / np.nanmedian(bg)
PRO = [('MYL3 promoter', 'PTH1R', 46862900, 46864000, '#737373'),
       ('FGFR4 promoter', 'FGFR4', 177086000, 177087500, '#08519c'),
       ('PTH1R PA1', 'PTH1R', 46880000, 46886500, '#08519c'),
       ('PTH1R MANE TSS', 'PTH1R', 46877220, 46878220, '#b2182b')]
pts = []
for nm, loc, a, b, col in PRO:
    k4, _ = hist(loc, 'H3K4me3  left ventricle', a, b)
    _, k27 = hist(loc, 'H3K27me3  left ventricle', a, b, 'mean')
    pts.append((nm, k4, k27, col))

# Methods: fgfr4_pth1r_repression_mechanism.svg
# 1. a: mean CpG methylation over each element, Loyfer 2023 sorted-cell WGBS atlas (UCSC hg38
#    humanMethylationAtlasSignals), donor-merged. CpG counts per element run from 8 to 250.
# 2. b: cardiomyocyte minus heart-fibroblast methylation for the same elements. The grey band is
#    the same difference over two flanking 20 kb windows free of called elements (+0.033 and
#    +0.065).
# 3. c: promoter chromatin state from the ENCODE left-ventricle tracks. H3K4me3 is the maximum
#    -log10 signal p-value over the promoter; H3K27me3 is the mean over the same interval divided
#    by the median over BACKGROUND (65 kb at FGFR4, 85 kb at PTH1R), so 1 is background.

fig = plt.figure(figsize=(7.2, 3.9))
axA = fig.add_axes([0.210, 0.195, 0.175, 0.580])
axB = fig.add_axes([0.470, 0.195, 0.165, 0.580])
axC = fig.add_axes([0.760, 0.195, 0.215, 0.580])

im = axA.imshow(A, cmap=plt.get_cmap('BuPu'), vmin=0, vmax=1, aspect='auto')
for i in range(A.shape[0]):
    for j in range(A.shape[1]):
        axA.text(j, i, f'{A[i, j]:.2f}', ha='center', va='center', fontsize=7,
                 color='white' if A[i, j] > 0.55 else '#252525')
axA.set_xticks(range(4))
axA.set_xticklabels(CTS, fontsize=7, rotation=30, ha='left', rotation_mode='anchor')
axA.xaxis.tick_top(); axA.tick_params(axis='x', length=0, pad=3)
axA.set_yticks(range(len(ORD))); axA.set_yticklabels([RL[r] for r in ORD], fontsize=7)
axA.tick_params(axis='y', length=0, pad=3)
for i, t in enumerate(axA.get_yticklabels()):
    t.set_color('#08519c' if i < 4 else '#e6550d')
axA.axhline(3.5, color='white', lw=1.6)
set_frame(axA, 'none'); panel_letter(axA, 'a', dx=-0.62, dy=1.12)

yb = np.arange(len(ORD))
axB.axvspan(BG[0], BG[1], color='#d9d9d9', lw=0, zorder=0)
axB.axvline(0, color='#252525', lw=0.7, zorder=1)
axB.barh(yb, diff, 0.62, color=['#08519c'] * 4 + ['#e6550d'] * 4, lw=0, zorder=2)
axB.set_ylim(len(ORD) - 0.5, -0.5)
axB.set_yticks(yb); axB.set_yticklabels([]); axB.tick_params(axis='y', length=0)
axB.set_xlim(-0.25, 0.75); axB.set_xticks([-0.2, 0, 0.2, 0.4, 0.6])
axB.set_xlabel('Methylation difference\ncardiomyocyte − fibroblast', labelpad=2)
axB.axhline(3.5, color='#ffffff', lw=1.6, zorder=3)
set_frame(axB, 'open')
axB.set_yticks([]); axB.spines['left'].set_visible(False)
panel_letter(axB, 'b', dx=-0.17, dy=1.22)
for y0, y1, nm, col in [(-0.5, 3.5, 'FGFR4', '#08519c'), (3.5, 7.5, 'PTH1R', '#e6550d')]:
    axA.text(-0.78, (y0 + y1) / 2, nm, transform=axA.get_yaxis_transform(),
             rotation=90, ha='center', va='center', fontsize=7.5, style='italic', color=col)

for nm, k4, k27, col in pts:
    axC.plot(max(k4, 0.2), k27, marker='o', ms=6, color=col, lw=0, zorder=3)
axC.axhline(1.0, color='#bbbbbb', lw=0.6, ls=(0, (3, 2)), zorder=1)
axC.set_xscale('log'); axC.set_xlim(0.15, 600); axC.set_ylim(0, 14)
axC.xaxis.set_major_locator(FixedLocator([1, 10, 100]))
axC.xaxis.set_major_formatter(FixedFormatter(['1', '10', '100']))
axC.xaxis.set_minor_locator(FixedLocator([]))
axC.set_xlabel('H3K4me3  (−log$_{10}$ $P$)', labelpad=2)
axC.set_ylabel('H3K27me3  (× window median)', labelpad=2)
lab_off = {'MYL3 promoter':  (1.0,  1.05, 'center', 'bottom'),
           'FGFR4 promoter': (0.62, 0.0,  'right',  'center'),
           'PTH1R PA1':      (1.55, 0.0,  'left',   'center'),
           'PTH1R MANE TSS': (1.9,  0.0,  'left',   'center')}
for nm, k4, k27, col in pts:
    fx, dy, ha, va = lab_off[nm]
    axC.text(max(k4, 0.2) * fx, k27 + dy, nm, ha=ha, va=va, fontsize=7, color=col)
set_frame(axC, 'open'); panel_letter(axC, 'c', dx=-0.30, dy=1.12)

cax = fig.add_axes([0.210, 0.088, 0.175, 0.024])
cb = fig.colorbar(im, cax=cax, orientation='horizontal')
cb.set_ticks([0, 0.5, 1]); cb.ax.tick_params(labelsize=7, length=2, pad=1.5)
cb.set_label('mCpG fraction', fontsize=7, labelpad=1)

out = str(FIGURES / 'fgfr4_pth1r_repression_mechanism.svg')
fig.savefig(out)

plt.close(fig)
