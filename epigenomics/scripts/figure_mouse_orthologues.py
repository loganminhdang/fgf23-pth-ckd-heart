"""Methylation and histone signal at the mouse orthologues of X5, E7 and E8.

a  E8 methylation relative to the gene desert, by stage, heart and limb.
b  Methylation relative to the gene desert at X5, E7 and E8, with alignment score over null.
c  Absolute methylation at the gene desert and the Fgfr4 promoter orthologue (placement check).
d  E8 H3K27ac and H3K4me1 signal, drawn if mouse_chromatin.tsv exists.
"""

import os
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, matplotlib, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec

apply_figure_style(sizes=(8, 7, 7))
HEART, LIMB = '#08519c', '#e6550d'

D = pd.read_csv(f'{DERIVED}/mouse_methylation.tsv', sep='\t')


def stage(b):
    s = str(b)
    age = s.split('(')[-1].rstrip(')')
    if 'embryo' in s:
        return 'e' + age.replace(' days', '')
    if 'postnatal' in s:
        return 'P0'
    return 'adult'


D['stage'] = D.biosample.map(stage)
ORDER = ['e10.5', 'e11.5', 'e12.5', 'e13.5', 'e14.5', 'e15.5', 'e16.5', 'P0', 'adult']
for el in ['X5', 'E7', 'E8', 'P', 'E3', 'E15']:
    D[f'd_{el}'] = D[el] - D['gene desert']
# Smith-Waterman local score, and the maximum over three Markov-shuffled nulls
SW = {'X5': (1458, 309), 'E7': (587, 443), 'E8': (1672, 437)}

# Methods: fgfr4_mouse_orthologues.svg
# 1. Orthologous intervals are placed from each element's offset to the mouse Fgfr4 TSS (mm10
#    refGene, chr13:55,152,817), taken from the rodent Smith-Waterman alignment; no liftover.
# 2. Methylation is ENCODE mouse WGBS bedMethyl, read from the mm10 bigBed by HTTP range request,
#    CpGs of fewer than 3 reads dropped. E8 carries 35 to 40 CpGs at median 8 to 13x in every
#    sample; X5 carries 11 to 12 and E7 22.
# 3. Values are differences from each sample's own gene-desert control, a gene-free 20 kb window
#    on chr13 (the largest gap between refGene transcripts), because global methylation differs
#    between samples (desert 0.71 to 0.88).
# 4. Limb is bulk tissue in which myogenic cells are a minority.
# 5. The promoter-orthologue panel is the placement check and uses absolute methylation.


def panel_a(ax):
    for grp, col, lab in [('heart', HEART, 'heart'), ('limb', LIMB, 'limb')]:
        s = D[D.group == grp].copy()
        s['xi'] = s.stage.map({k: i for i, k in enumerate(ORDER)})
        s = s.sort_values('xi')
        ax.plot(s.xi, s.d_E8, marker='o', ms=5.0, lw=1.3, color=col, mfc=col, mec='white',
                mew=0.6, label=lab, zorder=3)
    ax.axhline(0, color='#bdbdbd', lw=0.7, ls=(0, (2.5, 1.6)), zorder=1)
    ax.axvspan(-0.4, 5.4, color='#f4f4f4', lw=0, zorder=0)
    ax.text(2.5, -0.395, 'limb myogenesis', ha='center', va='bottom', fontsize=7, color='#8c8c8c')
    ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER, fontsize=7)
    ax.set_xlim(-0.5, len(ORDER) - 0.5); ax.set_ylim(-0.42, 0.17)
    ax.set_ylabel('E8 mCpG minus\nown gene desert', labelpad=2, linespacing=1.15)
    ax.legend(loc='lower left', bbox_to_anchor=(-0.012, -0.03), frameon=False, fontsize=7,
              handlelength=1.6, handletextpad=0.5)
    set_frame(ax, 'open')


def panel_b(ax):
    els = ['X5', 'E7', 'E8']
    for i, el in enumerate(els):
        for j, (grp, col) in enumerate([('heart', HEART), ('limb', LIMB)]):
            v = D[D.group == grp][f'd_{el}'].values
            x = i + (j - 0.5) * 0.40
            ax.plot(np.full(len(v), x) + np.linspace(-0.07, 0.07, len(v)), v, marker='o', ms=3.8,
                    ls='none', mfc=col, mec='white', mew=0.4, alpha=0.9, zorder=3)
            ax.plot([x - 0.15, x + 0.15], [v.mean()] * 2, color='#252525', lw=1.4, zorder=4)
    ax.axhline(0, color='#bdbdbd', lw=0.7, ls=(0, (2.5, 1.6)), zorder=1)
    ax.set_xticks(range(len(els)))
    ax.set_xticklabels([f'{e}\n{SW[e][0]/SW[e][1]:.1f}× null' for e in els], fontsize=7,
                       linespacing=1.2)
    ax.set_xlim(-0.55, len(els) - 0.45); ax.set_ylim(-0.42, 0.20)
    ax.set_ylabel('mCpG minus\nown gene desert', labelpad=2, linespacing=1.15)
    ax.tick_params(axis='x', length=0, pad=3)
    set_frame(ax, 'open')


def panel_c(ax):
    for j, (lab, col) in enumerate([('gene desert', '#737373'), ('P', '#2171b5')]):
        key = 'gene desert' if j == 0 else 'P'
        for i, (grp, mk) in enumerate([('heart', 'o'), ('limb', 's')]):
            v = D[D.group == grp][key].values
            x = j + (i - 0.5) * 0.36
            ax.plot(np.full(len(v), x) + np.linspace(-0.06, 0.06, len(v)), v, marker=mk, ms=3.6,
                    ls='none', mfc=HEART if i == 0 else LIMB, mec='white', mew=0.4,
                    alpha=0.9, zorder=3)
    ax.set_xticks([0, 1]); ax.set_xticklabels(['gene desert\n(control)', 'Fgfr4 promoter\northologue'],
                                              fontsize=7, linespacing=1.2)
    ax.set_xlim(-0.55, 1.55); ax.set_ylim(-0.05, 1.0); ax.set_yticks([0, 0.5, 1.0])
    ax.set_ylabel('mCpG (absolute)', labelpad=2)
    ax.tick_params(axis='x', length=0, pad=3)
    ax.legend(handles=[Line2D([], [], marker='o', ls='none', ms=4, mfc=HEART, mec='white',
                              label='heart'),
                       Line2D([], [], marker='s', ls='none', ms=4, mfc=LIMB, mec='white',
                              label='limb')],
              loc='center left', bbox_to_anchor=(0.03, 0.56), frameon=False, fontsize=7,
              handletextpad=0.4, labelspacing=0.3)
    set_frame(ax, 'open')


def panel_d(ax):
    """Mouse chromatin, if mouse_chromatin.tsv exists."""
    p = f'{DERIVED}/mouse_chromatin.tsv'
    if not os.path.exists(p):
        ax.axis('off'); return False
    C = pd.read_csv(p, sep='\t')
    if not len(C):
        ax.axis('off'); return False
    groups = [('heart', HEART), ('limb', LIMB), ('gastrocnemius', '#a63603')]
    for i, mark in enumerate(['H3K27ac', 'H3K4me1']):
        for j, (tis, col) in enumerate(groups):
            # raw signal: window-median enrichment varies four-fold between experiments
            v = C[(C.mark == mark) & (C.tissue == tis)]['E8'].dropna().values
            if not len(v):
                continue
            x = i + (j - 1) * 0.28
            ax.plot(np.full(len(v), x) + np.linspace(-0.05, 0.05, len(v)), np.clip(v, 0.05, None),
                    marker='o', ms=3.8, ls='none', mfc=col, mec='white', mew=0.4, zorder=3)
            ax.plot([x - 0.11, x + 0.11], [float(np.median(v))] * 2, color='#252525', lw=1.3, zorder=4)
    ax.annotate('gastrocnemius\nn = 1', (0.28, 89.57), textcoords='offset points', xytext=(5, -2),
                fontsize=7, color='#a63603', va='center', linespacing=1.15, zorder=5)
    ax.set_yscale('log'); ax.set_xticks([0, 1]); ax.set_xticklabels(['H3K27ac', 'H3K4me1'], fontsize=7)
    ax.set_xlim(-0.55, 1.95); ax.set_ylim(0.2, 400)
    ax.set_ylabel('E8 signal\n(raw, not normalised)', labelpad=2, linespacing=1.15)
    ax.tick_params(axis='x', length=0, pad=3)
    ax.legend(handles=[Line2D([], [], marker='o', ls='none', ms=4, mfc=c, mec='white', label=t)
                       for t, c in groups[:2]],
              loc='lower right', bbox_to_anchor=(1.03, -0.03), frameon=False, fontsize=7,
              handletextpad=0.4, labelspacing=0.3)
    set_frame(ax, 'open')
    return True


has_d = os.path.exists(f'{DERIVED}/mouse_chromatin.tsv')
fig = plt.figure(figsize=(7.2, 4.9 if has_d else 4.4))
gs = GridSpec(2, 3, figure=fig, height_ratios=[1.0, 0.92], width_ratios=[1.6, 1.0, 1.0],
              hspace=0.58, wspace=0.52, left=0.095, right=0.985, top=0.945, bottom=0.115)
axA = fig.add_subplot(gs[0, :]); panel_a(axA)
axB = fig.add_subplot(gs[1, 0]); panel_b(axB)
axC = fig.add_subplot(gs[1, 1]); panel_c(axC)
axD = fig.add_subplot(gs[1, 2]); ok = panel_d(axD)
letters = [(axA, 'a', -0.055), (axB, 'b', -0.14), (axC, 'c', -0.20)] + ([(axD, 'd', -0.22)] if ok else [])
for ax, L, dx in letters:
    panel_letter(ax, L, dx=dx, dy=1.05)

out = str(FIGURES / 'fgfr4_mouse_orthologues.svg')
fig.savefig(out)

plt.close(fig)
