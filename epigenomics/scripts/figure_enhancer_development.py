"""Draw methylation and histone signal at X5, E7 and E8 across differentiation, development and lineage.

panel_a  mean CpG methylation per stage, with a gene-desert control band
panel_b  H3K27ac and H3K4me1 per stage
panel_c  per-CpG methylation at E8 in two samples
"""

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
EL = {'X5': '#6a51a3', 'E7': '#08519c', 'E8': '#238b45'}

STAGES = ['pluripotent\n(H1)', 'mesoderm', 'cardiomyocyte\nin vitro', 'heart, embryo\n(101 d)',
          'heart, child\n(3 y)', 'heart, adult\n(34–53 y)',
          'skeletal\nmyoblast', 'skeletal\nmyotube', 'smooth\nmuscle', 'mesenchymal\nstem cell']
N_CARDIAC = 6

D = pd.read_csv(f'{DERIVED}/methylation_differentiation.tsv', sep='\t')
D = D[D['gene desert__n'] > 0].copy()
D['stage'] = D.apply(lambda r:
    ('heart, child\n(3 y)' if '3 year' in str(r.biosample) else 'heart, adult\n(34–53 y)')
    if r.label in ('left ventricle', 'right ventricle') else
    {'pluripotent': 'pluripotent\n(H1)', 'mesoderm': 'mesoderm',
     'heart, embryonic': 'heart, embryo\n(101 d)', 'skeletal myoblast': 'skeletal\nmyoblast',
     'smooth muscle': 'smooth\nmuscle', 'mesenchymal stem cell': 'mesenchymal\nstem cell'}
    .get(r.label, r.label), axis=1)

C = pd.read_csv(f'{DERIVED}/chromatin_differentiation.tsv', sep='\t')
C['stage'] = C.stage.map({'pluripotent (H1)': 'pluripotent\n(H1)', 'mesoderm': 'mesoderm',
                          'cardiomyocyte, in vitro': 'cardiomyocyte\nin vitro',
                          'heart, embryonic': 'heart, embryo\n(101 d)',
                          'skeletal myoblast': 'skeletal\nmyoblast',
                          'skeletal myotube': 'skeletal\nmyotube'})
# adult left ventricle, from the averaged ENCODE tracks
d = np.load(f'{DERIVED}/tracks_fgfr4.npz', allow_pickle=True)
lab = [str(x) for x in d['labels']]; sig = d['signal']
xg = np.linspace(int(d['start']), int(d['end']), int(d['nbins']))
REG = {'X5': (177089080, 177089828), 'E7': (177094178, 177095382), 'E8': (177098065, 177099368)}
LV = {}
for mark, tr in [('H3K27ac', 'H3K27ac  left ventricle'), ('H3K4me1', 'H3K4me1  left ventricle')]:
    LV[mark] = {nm: float(np.nanmean(np.nan_to_num(sig[lab.index(tr)])[(xg >= a) & (xg <= b)]))
                for nm, (a, b) in REG.items()}

# Methods: fgfr4_enhancer_development.svg
# 1. Methylation is ENCODE WGBS in bedMethyl form, read from the bigBed by HTTP range
#    request; CpG with fewer than 3 reads are dropped rather than counted as zero. The
#    bigWig rendering is not used: it gives an adult left ventricle gene desert at 7%
#    against 0.90 from the bedMethyl.
# 2. The grey band in panel_a is the 5th-95th percentile of the same samples' gene-desert
#    control (chr5:176,500,000-176,520,000).
# 3. Histone signal is ENCODE preferred-default signal p-value bigWig, averaged over the
#    replicate files of one experiment per stage and mark, plotted as the raw element mean.
#    Embryonic heart has no H3K27ac experiment in ENCODE, so H3K9ac is plotted and marked.
# 4. panel_c shows every CpG of E8 in the two samples, at its own coverage, unsmoothed.


def stage_axis(ax, labels, n_cardiac, ytop):
    ax.axvline(n_cardiac - 0.5, color='#bdbdbd', lw=0.7, ls=(0, (2.5, 1.6)), zorder=1)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=7, linespacing=1.15)
    ax.set_xlim(-0.6, len(labels) - 0.25)
    ax.tick_params(axis='x', length=0, pad=3)


def panel_a(ax):
    desert = D['gene desert'].values
    ax.axhspan(np.percentile(desert, 5), np.percentile(desert, 95), color='#ededed', lw=0, zorder=0)
    ax.text(len(STAGES) - 0.35, np.percentile(desert, 95), 'gene-desert\ncontrol', fontsize=7,
            color='#8c8c8c', va='bottom', ha='right', linespacing=1.15)
    for el, col in EL.items():
        xs, ys = [], []
        for i, st in enumerate(STAGES):
            v = D[D.stage == st][el].dropna().values
            if not len(v):
                continue
            jit = np.linspace(-0.12, 0.12, len(v)) if len(v) > 1 else [0.0]
            ax.plot(i + np.array(jit), v, marker='o', ms=4.2, mfc=col, mec='white', mew=0.5,
                    ls='none', zorder=3)
            xs.append(i); ys.append(v.mean())
        card = [(x, y) for x, y in zip(xs, ys) if x < N_CARDIAC]
        ax.plot([p[0] for p in card], [p[1] for p in card], color=col, lw=1.0, alpha=0.5, zorder=2)
    for el, col, dy in [('X5', EL['X5'], 10), ('E7', EL['E7'], -1), ('E8', EL['E8'], -11)]:
        v = D[D.stage == 'skeletal\nmyoblast'][el].values
        ax.annotate(el, (STAGES.index('skeletal\nmyoblast'), v[0]), textcoords='offset points',
                    xytext=(9, dy), fontsize=7, color=col, va='center', fontweight='bold')
    ax.text((N_CARDIAC - 1) / 2, 1.09, 'cardiac lineage', ha='center', fontsize=7, color='#525252')
    ax.text(N_CARDIAC + 1.2, 1.09, 'other lineages', ha='center', fontsize=7, color='#525252')
    DISPLAY = {'pluripotent\n(H1)': 'H1', 'mesoderm': 'mesoderm',
               'cardiomyocyte\nin vitro': 'CM\nin vitro', 'heart, embryo\n(101 d)': 'heart\n101 d',
               'heart, child\n(3 y)': 'heart\n3 y', 'heart, adult\n(34–53 y)': 'heart\n34–53 y',
               'skeletal\nmyoblast': 'skeletal\nmyoblast', 'skeletal\nmyotube': 'skeletal\nmyotube',
               'smooth\nmuscle': 'smooth\nmuscle', 'mesenchymal\nstem cell': 'mesenchymal\nstem cell'}
    ax.set_ylim(-0.04, 1.16); ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel('mCpG over the element', labelpad=2)
    stage_axis(ax, [DISPLAY[s] for s in STAGES], N_CARDIAC, 1.16)
    set_frame(ax, 'open')


def panel_b(ax):
    labs = STAGES[:4] + [STAGES[5]] + STAGES[6:8]
    pos = {s: i for i, s in enumerate(labs)}
    for el, col in EL.items():
        for mark, filled in [('H3K27ac', True), ('H3K4me1', False)]:
            xs, ys = [], []
            for s in labs:
                if s == 'heart, adult\n(34–53 y)':
                    v = [LV[mark][el]]
                else:
                    m = 'H3K9ac' if (s == 'heart, embryo\n(101 d)' and mark == 'H3K27ac') else mark
                    v = C[(C.stage == s) & (C.mark == m)][el].dropna().values
                if not len(v):
                    continue
                xs.append(pos[s]); ys.append(float(np.mean(v)))
            ax.plot(xs, ys, marker='o', ms=4.0, lw=0.9, color=col, alpha=0.95 if filled else 0.5,
                    mfc=col if filled else 'white', mec=col, mew=0.8,
                    ls='-' if filled else (0, (2.2, 1.4)), zorder=3)
    ax.axvline(pos['skeletal\nmyoblast'] - 0.5, color='#bdbdbd', lw=0.7, ls=(0, (2.5, 1.6)), zorder=1)
    ax.set_yscale('log'); ax.set_ylim(0.04, 180)
    ax.set_ylabel('histone signal at the element', labelpad=2)
    SHORT = {'pluripotent\n(H1)': 'H1', 'mesoderm': 'mesoderm',
             'cardiomyocyte\nin vitro': 'CM\nin vitro', 'heart, embryo\n(101 d)': 'heart\nembryo',
             'heart, adult\n(34–53 y)': 'heart\nadult', 'skeletal\nmyoblast': 'myoblast',
             'skeletal\nmyotube': 'myotube'}
    ax.set_xticks(range(len(labs)))
    ax.set_xticklabels([SHORT[s] for s in labs], fontsize=7, linespacing=1.15)
    ax.set_xlim(-0.6, len(labs) - 0.35)
    ax.tick_params(axis='x', length=0, pad=3)
    ax.annotate('E8\nH3K27ac', (pos['skeletal\nmyotube'], 65.4), textcoords='offset points',
                xytext=(-3, -16), fontsize=7, color=EL['E8'], ha='right', linespacing=1.15,
                fontweight='bold')
    ax.text(pos['heart, embryo\n(101 d)'], 0.052, 'H3K9ac', fontsize=7, color='#808080', ha='center')
    ax.legend(handles=[Line2D([], [], color='#525252', lw=1.0, marker='o', ms=4, label='H3K27ac'),
                       Line2D([], [], color='#525252', lw=0.9, marker='o', ms=4, mfc='white',
                              ls=(0, (2.2, 1.4)), alpha=0.6, label='H3K4me1')],
              loc='upper left', bbox_to_anchor=(-0.015, 1.03), frameon=False, fontsize=7,
              handlelength=1.8, handletextpad=0.5, labelspacing=0.3)
    set_frame(ax, 'open')


def panel_c(ax):
    import requests
    from fgfr4lic.bigbed import RemoteBigBed, encode_bigbed_url as encode_bb_url
    S = requests.Session(); S.headers.update({'Accept': 'application/json'})
    a, b = 177098065, 177099368
    picks = [('skeletal\nmyoblast', D[D.label == 'skeletal myoblast'].iloc[0], '#e6550d'),
             ('heart, adult\n(34 y)', D[D.experiment == 'ENCSR579AXB'].iloc[0], '#08519c')]
    for i, (lab_, row, col) in enumerate(picks):
        r = RemoteBigBed(encode_bb_url(row.file), session=S)
        p_, frac, cov = r.methylation('chr5', a, b, min_cov=3)
        ax.plot(np.full(len(frac), i) + np.linspace(-0.19, 0.19, len(frac)), frac,
                marker='o', ms=3.2, ls='none', mfc=col, mec='white', mew=0.4, alpha=0.9, zorder=3)
        ax.plot([i - 0.30, i + 0.30], [frac.mean()] * 2, color='#252525', lw=1.4, zorder=4)
        ax.text(i, 1.10, f'{len(frac)} CpG, {np.median(cov):.0f}×', ha='center',
                fontsize=7, color='#636363')
    ax.set_xticks([0, 1]); ax.set_xticklabels([p[0] for p in picks], fontsize=7, linespacing=1.15)
    ax.set_xlim(-0.6, 1.6); ax.set_ylim(-0.05, 1.20); ax.set_yticks([0, 0.5, 1.0])
    ax.set_ylabel('mCpG at E8, per CpG', labelpad=2)
    ax.tick_params(axis='x', length=0, pad=3)
    set_frame(ax, 'open')


fig = plt.figure(figsize=(7.2, 6.0))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.0], width_ratios=[1.95, 1.0],
              hspace=0.40, wspace=0.40, left=0.085, right=0.975, top=0.945, bottom=0.105)
axA = fig.add_subplot(gs[0, :]); panel_a(axA)
axB = fig.add_subplot(gs[1, 0]); panel_b(axB)
axC = fig.add_subplot(gs[1, 1]); panel_c(axC)
for ax, L, dx in [(axA, 'a', -0.068), (axB, 'b', -0.105), (axC, 'c', -0.20)]:
    panel_letter(ax, L, dx=dx, dy=1.05)

out = str(FIGURES / 'fgfr4_enhancer_development.svg')
fig.savefig(out)

plt.close(fig)
