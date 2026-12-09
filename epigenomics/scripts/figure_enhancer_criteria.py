"""Draw the selection of the three FGFR4 enhancers and what is measured on them.

panel_a  the selection funnel, with counts at each step
panel_b  every element in the window against the four criteria, then the outcomes
panel_c  H3K4me1 against H3K27ac
panel_d  methylation in sorted cardiomyocytes against sorted heart fibroblasts
panel_e  FGFR4 detection in cardiomyocytes against fibroblasts, one point per condition

The criteria do not use DNA methylation or H3K27ac; the outcome columns and
panels panel_c to panel_e are measured on the selected set.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, matplotlib, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrow
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec

apply_figure_style(sizes=(8, 7, 7))

C_FINAL, C_CAND, C_NONE = '#252525', '#4292c6', '#d9d9d9'
MDIFF_MIN = 0.50

K = pd.read_csv(f'{DERIVED}/element_criteria.tsv', sep='\t')
F = K[K.locus == 'FGFR4'].sort_values('start').reset_index(drop=True)
F['final'] = F.candidate & F.primed & (F.mCpG_diff >= MDIFF_MIN)


def colour_of(r):
    return C_FINAL if r.final else (C_CAND if r.candidate else C_NONE)


# Methods: fgfr4_enhancer_criteria.svg
# 1. The four criteria are: ENCODE cCRE registry class enhancer-like; adult left ventricle
#    DNase in at least 5 ENCODE biosamples; H3K4me1 at least 1.0 in adult left ventricle,
#    against a window median of 0.16; and an enhancer-gene link to FGFR4 from scE2G in at
#    least 4 of its 89 cell types or from ENCODE-rE2G in at least one heart biosample.
# 2. Primed means H3K4me1 above H3K27ac over the element, both from averaged ENCODE adult
#    left ventricle signal p-value tracks; it is an outcome, not a criterion.
# 3. Methylation is the per-CpG mean over each element from the Loyfer 2023 sorted-cell
#    WGBS atlas, donor-merged cardiomyocyte and heart-fibroblast tracks. Elements with
#    fewer than 5 CpG are drawn open in panel_d.
# 4. Conservation is not used as a criterion.
# 5. panel_e: CELLxGENE Census 2025-11-08, normal and diseased human heart; percentage of
#    nuclei with at least one FGFR4 count, one point per condition.


def panel_a(ax):
    steps = [
        ('elements in window', len(F), ''),
        ('meet all four criteria', int(F.candidate.sum()), 'cCRE, accessibility,\nH3K4me1, link'),
        ('and primed', int((F.candidate & F.primed).sum()), 'H3K4me1 > H3K27ac'),
        ('and CM-hypermethylated', int(F.final.sum()), 'mCpG CM − fibroblast ≥ 0.50'),
    ]
    n0 = steps[0][1]
    for i, (lab, n, crit) in enumerate(steps):
        y = -i
        w = 0.80 * n / n0
        col = [C_NONE, C_CAND, '#2171b5', C_FINAL][i]
        ax.add_patch(Rectangle((0.5 - w / 2, y - 0.17), w, 0.34, facecolor=col, lw=0))
        ax.text(0.5, y, str(n), ha='center', va='center', fontsize=8,
                color='white' if i >= 2 else '#252525', fontweight='bold')
        ax.text(0.5 + w / 2 + 0.035, y, lab, ha='left', va='center', fontsize=7)
        if crit:
            ax.text(0.5 - w / 2 - 0.035, y + 0.30, crit, ha='right', va='center', fontsize=7,
                    color='#636363', linespacing=1.15)
        if i < len(steps) - 1:
            ax.annotate('', xy=(0.5, y - 0.74), xytext=(0.5, y - 0.22),
                        arrowprops=dict(arrowstyle='-|>', lw=0.7, color='#969696',
                                        shrinkA=0, shrinkB=0, mutation_scale=7))
    ax.text(0.5, -3.52, 'X5, E7, E8', ha='center', va='center', fontsize=7,
            color=C_FINAL, fontweight='bold')
    ax.set_xlim(-0.52, 1.30); ax.set_ylim(-3.92, 0.45)
    ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)


def panel_b(ax):
    crit = [('c1_cCRE_enhancer', 'cCRE\nenhancer'), ('c2_accessible', 'LV DNase\n≥ 5/24'),
            ('c3_H3K4me1', 'H3K4me1\n≥ 1.0'), ('c4_linked', 'linked to\nFGFR4')]
    n = len(F)
    xs = [0, 1, 2, 3]
    xo = [4.55, 5.75]
    for j, (c, lab) in enumerate(crit):
        ax.text(xs[j], 0.92, lab, ha='center', va='bottom', fontsize=7, linespacing=1.1)
        for i, (_, r) in enumerate(F.iterrows()):
            met = bool(r[c])
            fc = C_FINAL if r.final else (C_CAND if r.candidate else '#969696')
            ax.plot([xs[j]], [-i], marker='o', ms=4.6, mew=0.7,
                    mfc=fc if met else 'white', mec=fc if met else '#c4c4c4', zorder=3)
    ax.axvline(3.9, color='#525252', lw=0.8, zorder=1)
    ax.text(1.5, 3.42, 'selection criteria', ha='center', va='bottom', fontsize=7, color='#525252')
    ax.text(5.15, 3.42, 'measured on the selected set', ha='center', va='bottom',
            fontsize=7, color='#525252')
    ax.annotate('', xy=(3.35, 3.30), xytext=(-0.35, 3.30),
                arrowprops=dict(arrowstyle='-', lw=0.6, color='#a8a8a8'))
    ax.annotate('', xy=(6.35, 3.30), xytext=(4.0, 3.30),
                arrowprops=dict(arrowstyle='-', lw=0.6, color='#a8a8a8'))
    ax.text(xo[0], 0.92, 'H3K4me1\n/ H3K27ac', ha='center', va='bottom', fontsize=7, linespacing=1.1)
    ax.text(xo[1], 0.92, 'mCpG CM\n− fibroblast', ha='center', va='bottom', fontsize=7, linespacing=1.1)
    rmax = 20.0
    for i, (_, r) in enumerate(F.iterrows()):
        v = min(r.me1_over_ac, rmax)
        sh = 0.10 + 0.72 * np.sqrt(max(v, 0) / rmax)
        ax.add_patch(Rectangle((xo[0] - 0.42, -i - 0.33), 0.84, 0.66, lw=0,
                               facecolor=plt.cm.Greys(sh if r.candidate else sh * 0.35)))
        ax.text(xo[0], -i, f'{r.me1_over_ac:.1f}', ha='center', va='center', fontsize=7,
                color='white' if sh > 0.55 and r.candidate else '#252525')
        m = r.mCpG_diff
        sh2 = np.clip((m + 0.3) / 1.0, 0, 1)
        ax.add_patch(Rectangle((xo[1] - 0.42, -i - 0.33), 0.84, 0.66, lw=0,
                               facecolor=plt.cm.Purples(0.08 + 0.80 * sh2)))
        ax.text(xo[1], -i, f'{m:+.2f}', ha='center', va='center', fontsize=7,
                color='white' if sh2 > 0.72 else '#252525')
        ax.text(-0.95, -i, r.element, ha='right', va='center', fontsize=7,
                color=C_FINAL if r.final else '#404040',
                fontweight='bold' if r.final else 'normal')
    ax.set_xlim(-2.0, 6.45); ax.set_ylim(-n + 0.35, 4.10)
    ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)


def panel_c(ax):
    xs = F.H3K27ac.clip(lower=0.03); ys = F.H3K4me1.clip(lower=0.03)
    lim = (0.025, 30)
    ax.plot(lim, lim, color='#bdbdbd', lw=0.7, ls=(0, (2.5, 1.6)), zorder=1)
    for _, r in F.iterrows():
        ax.plot([max(r.H3K27ac, 0.03)], [max(r.H3K4me1, 0.03)], marker='o', ms=5.0, mew=0.7,
                mfc=colour_of(r) if r.candidate else 'white',
                mec=colour_of(r) if r.candidate else '#a8a8a8', zorder=3)
    for nm, dx, dy, ha in [('E2', -5, 3, 'right'), ('X5', 0, 7, 'center'), ('E8', 6, -4, 'left'),
                           ('E7', 5, 4, 'left'), ('E15', -5, -7, 'right'), ('E16', 5, 3, 'left')]:
        r = F[F.element == nm].iloc[0]
        ax.annotate(nm, (max(r.H3K27ac, 0.03), max(r.H3K4me1, 0.03)),
                    textcoords='offset points', xytext=(dx, dy), fontsize=7, ha=ha,
                    color=C_FINAL if r.final else '#404040', zorder=5)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(*lim); ax.set_ylim(*lim)
    ax.set_xlabel('H3K27ac, left ventricle', labelpad=1.5)
    ax.set_ylabel('H3K4me1, left ventricle', labelpad=1.5)
    ax.text(0.045, 18, 'primed', fontsize=7, color='#636363', ha='left', va='top')
    ax.text(22, 0.05, 'active', fontsize=7, color='#636363', ha='right', va='bottom')
    set_frame(ax, 'open')


def panel_d(ax):
    ax.plot([0, 1], [0, 1], color='#bdbdbd', lw=0.7, ls=(0, (2.5, 1.6)), zorder=1)
    for _, r in F.iterrows():
        few = r.nCpG < 5
        ax.plot([r.mCpG_FB], [r.mCpG_CM], marker='o', ms=5.0, mew=0.7,
                mfc='white' if (few or not r.candidate) else colour_of(r),
                mec=colour_of(r) if r.candidate else '#a8a8a8', zorder=3)
    for nm, dx, dy in [('X5', -6, 2), ('E7', 6, -3), ('E8', 6, 2)]:
        r = F[F.element == nm].iloc[0]
        ax.annotate(nm, (r.mCpG_FB, r.mCpG_CM), textcoords='offset points', xytext=(dx, dy),
                    fontsize=7, ha='left' if dx > 0 else 'right', color=C_FINAL, zorder=5)
    ax.set_xlim(-0.04, 1.04); ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel('mCpG, heart fibroblast', labelpad=1.5)
    ax.set_ylabel('mCpG, cardiomyocyte', labelpad=1.5)
    ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1])
    set_frame(ax, 'open')


def panel_e(ax):
    S = pd.read_csv(str(DERIVED / 'sc_condition_detection.tsv'), sep='\t')
    S = S[S.gene == 'FGFR4']
    cm = S[S.cls == 'Cardiomyocyte'].set_index('disease')
    fb = S[S.cls == 'Fibroblast'].set_index('disease')
    both = cm.index.intersection(fb.index)
    lim = (0.02, 3.0)
    ax.plot(lim, lim, color='#bdbdbd', lw=0.7, ls=(0, (2.5, 1.6)), zorder=1)
    for dz in both:
        ax.plot([fb.loc[dz, 'pct_pos']], [cm.loc[dz, 'pct_pos']], marker='o', ms=4.6,
                mfc='#737373', mec='white', mew=0.5, zorder=3, alpha=0.85)
    nz = cm.loc['normal', 'pct_pos'], fb.loc['normal', 'pct_pos']
    ax.plot([nz[1]], [nz[0]], marker='o', ms=6.0, mfc=C_FINAL, mec='white', mew=0.6, zorder=4)
    ax.annotate('normal', (nz[1], nz[0]), textcoords='offset points', xytext=(6, -2),
                fontsize=7, color=C_FINAL, zorder=5)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(*lim); ax.set_ylim(*lim)
    ax.set_xlabel('FGFR4+ fibroblasts (%)', labelpad=1.5)
    ax.set_ylabel('FGFR4+ cardiomyocytes (%)', labelpad=1.5)
    ax.text(0.035, 2.4, f'{len(both)} conditions\nall below the diagonal', fontsize=7,
            color='#636363', ha='left', va='top', linespacing=1.2)
    set_frame(ax, 'open')


fig = plt.figure(figsize=(7.2, 6.35))
gs = GridSpec(2, 3, figure=fig, height_ratios=[3.55, 2.25], width_ratios=[1, 1, 1],
              hspace=0.17, wspace=0.42, left=0.075, right=0.985, top=0.955, bottom=0.085)
axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1:])
axC = fig.add_subplot(gs[1, 0])
axD = fig.add_subplot(gs[1, 1])
axE = fig.add_subplot(gs[1, 2])
panel_a(axA); panel_b(axB); panel_c(axC); panel_d(axD); panel_e(axE)
for ax, L in [(axA, 'a'), (axB, 'b'), (axC, 'c'), (axD, 'd'), (axE, 'e')]:
    panel_letter(ax, L, dx=-0.13 if ax is not axB else -0.06, dy=1.02)

out = str(FIGURES / 'fgfr4_enhancer_criteria.svg')
fig.savefig(out)

plt.close(fig)
