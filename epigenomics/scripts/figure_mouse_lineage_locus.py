"""The mouse Fgfr4 locus, heart against skeletal muscle, with Fgfr4 expression by stage.

Signal rows follow the conventions of fgfr4_lineage_locus.svg. Below the locus are
Fgfr4 expression across stages and its relation to E8 methylation in limb.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, requests, matplotlib, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.gridspec import GridSpec

apply_figure_style(sizes=(8, 7, 7))

HEART, LIMB, GASTRO = '#08519c', '#e6550d', '#a63603'
HL = '#fcdd8f'
MOUSE_TSS = 55_152_817
OFFSETS = {'X5': (2340, 3045), 'E7': (10528, 11663), 'E8': (16037, 17269)}
ELEMENTS = {k: (MOUSE_TSS + a, MOUSE_TSS + b) for k, (a, b) in OFFSETS.items()}
PROMOTER = (MOUSE_TSS - 765, MOUSE_TSS + 665)

BLOCKS = [
    ('H3K27ac', [('H3K27ac  heart, e14.5', 'heart, e14.5', HEART),
                 ('H3K27ac  heart, adult', 'heart, adult', HEART),
                 ('H3K27ac  limb, e15.5', 'limb, e15.5', LIMB),
                 ('H3K27ac  gastrocnemius, adult', 'gastrocnemius, adult', GASTRO)]),
    ('H3K4me1', [('H3K4me1  heart, e14.5', 'heart, e14.5', HEART),
                 ('H3K4me1  heart, adult', 'heart, adult', HEART),
                 ('H3K4me1  limb, e15.5', 'limb, e15.5', LIMB)]),
]
METH = [('heart, e14.5', HEART), ('heart, adult', HEART),
        ('limb, e11.5', LIMB), ('limb, e15.5', LIMB)]

# Methods: fgfr4_mouse_lineage_locus.svg
# 1. Signal is ENCODE mm10 preferred-default signal p-value bigWig, averaged over the replicates
#    of one representative experiment per cell type and mark, read at 2,000 equal bins by HTTP
#    range request.
# 2. Within each mark all rows share one y scale set to the maximum across those rows.
# 3. Methylation is per CpG from ENCODE mouse WGBS bedMethyl, CpGs of fewer than 3 reads dropped.
#    Dots are overlaid with a running mean over 25 consecutive CpGs.
# 4. Gene models are mm10 refGene, longest transcript per gene.
# 5. Element positions are orthologues placed from each element's offset to the mouse Fgfr4 TSS,
#    not by liftover. E7 aligns at 1.3x a shuffled null and has no mouse counterpart.


def genes(chrom, start, end):
    r = requests.get('https://api.genome.ucsc.edu/getData/track',
                     params=dict(genome='mm10', track='refGene', chrom=chrom,
                                 start=start, end=end), timeout=180).json()
    best = {}
    for g in r.get('refGene', []):
        n = g['name2']
        if n not in best or (g['txEnd'] - g['txStart']) > (best[n]['txEnd'] - best[n]['txStart']):
            best[n] = g
    rows = []
    for n, g in best.items():
        es = [int(v) for v in str(g['exonStarts']).rstrip(',').split(',')]
        ee = [int(v) for v in str(g['exonEnds']).rstrip(',').split(',')]
        rows.append(dict(gene=n, start=g['txStart'], end=g['txEnd'], strand=g['strand'],
                         thickStart=g['cdsStart'], thickEnd=g['cdsEnd'],
                         blockSizes=','.join(str(b - a) for a, b in zip(es, ee)),
                         chromStarts=','.join(str(a - g['txStart']) for a in es)))
    return pd.DataFrame(rows).sort_values('start')


d = np.load(f'{DERIVED}/tracks_mouse_lineage.npz', allow_pickle=True)
mb = np.load(f'{DERIVED}/methylation_mouse_lineage.npz', allow_pickle=True)
names = [str(x) for x in d['labels']]
sig = d['signal']
start, end, nb = int(d['start']), int(d['end']), int(d['nbins'])
chrom = str(d['chrom'])
x = np.linspace(start, end, nb) / 1e6
L, H = start / 1e6, end / 1e6
G = genes(chrom, start, end)

# ---- Fgfr4 expression across stages ----
STAGES_RNA = ['e10.5', 'e11.5', 'e12.5', 'e13.5', 'e14.5', 'e15.5', 'e16.5', 'P0', 'adult']


def rna_stage(age):
    a = str(age).strip()
    if a.endswith('days') and float(a.split()[0]) > 0 and float(a.split()[0]) < 20:
        return 'e' + a.replace(' days', '')
    if a.startswith('0 day'):
        return 'P0'
    return 'adult'


R = pd.read_csv(f'{DERIVED}/mouse_expression.tsv', sep='\t')
R['stage'] = R.age.map(rna_stage)
# Five legacy ENCSR000* experiments are dropped: three return 0.000 TPM and one is a different strain.
R = R[~R.experiment.str.startswith('ENCSR000')]
MM = pd.read_csv(f'{DERIVED}/mouse_methylation.tsv', sep='\t')
MM['stage'] = MM.biosample.map(lambda b: ('e' + str(b).split('(')[-1].rstrip(')').replace(' days', ''))
                               if 'embryo' in str(b) else ('P0' if 'postnatal' in str(b) else 'adult'))
MM['dE8'] = MM['E8'] - MM['gene desert']


def panel_expression(ax):
    for tis, col in [('limb', LIMB), ('heart', HEART)]:
        s = R[R.tissue == tis].copy()
        s['xi'] = s.stage.map({k: i for i, k in enumerate(STAGES_RNA)})
        s = s.dropna(subset=['xi']).sort_values('xi')
        ax.plot(s.xi, s.TPM, marker='o', ms=4.6, lw=1.3, color=col, mfc=col, mec='white',
                mew=0.6, label=tis, zorder=3)
    ax.set_xticks(range(len(STAGES_RNA)))
    ax.set_xticklabels(STAGES_RNA, fontsize=7, rotation=45, ha='right')
    ax.set_xlim(-0.4, len(STAGES_RNA) - 0.6); ax.set_ylim(-0.6, 13.5)
    ax.set_ylabel('Fgfr4 (TPM)', labelpad=2)
    ax.legend(loc='upper left', bbox_to_anchor=(-0.015, 1.04), frameon=False, fontsize=7,
              handlelength=1.6, handletextpad=0.5, labelspacing=0.3)
    set_frame(ax, 'open')


def panel_coupling(ax):
    from scipy import stats
    pts = []
    for st in ['e10.5', 'e11.5', 'e12.5', 'e13.5', 'e14.5', 'e15.5']:
        t = R[(R.tissue == 'limb') & (R.stage == st)].TPM
        m = MM[(MM.group == 'limb') & (MM.stage == st)].dE8
        if len(t) and len(m):
            pts.append((st, float(t.iloc[0]), float(m.iloc[0])))
    hx = [(float(R[(R.tissue == 'heart') & (R.stage == st)].TPM.iloc[0]),
           float(MM[(MM.group == 'heart') & (MM.stage == st)].dE8.iloc[0]))
          for st in ['e10.5', 'e11.5', 'e12.5', 'e13.5', 'e14.5', 'e15.5', 'e16.5', 'P0', 'adult']
          if len(R[(R.tissue == 'heart') & (R.stage == st)]) and len(MM[(MM.group == 'heart') & (MM.stage == st)])]
    ax.axhline(0, color='#e0e0e0', lw=0.6, zorder=0)
    if hx:
        ax.plot([p[0] for p in hx], [p[1] for p in hx], marker='o', ms=4.0, ls='none',
                mfc=HEART, mec='white', mew=0.5, alpha=0.85, zorder=3)
    xs = np.array([p[1] for p in pts]); ys = np.array([p[2] for p in pts])
    sl, ic = np.polyfit(xs, ys, 1)
    xx = np.linspace(xs.min(), xs.max(), 20)
    ax.plot(xx, sl * xx + ic, color='#969696', lw=0.8, ls=(0, (2.5, 1.6)), zorder=2)
    ax.plot(xs, ys, marker='o', ms=5.0, ls='none', mfc=LIMB, mec='white', mew=0.6, zorder=4)
    OFF = {'e10.5': (6, 5, 'left'), 'e11.5': (5, -8, 'left'), 'e12.5': (5, 5, 'left'),
           'e13.5': (6, 4, 'left'), 'e14.5': (-5, -8, 'right'), 'e15.5': (-5, -8, 'right')}
    for st, tx, ty in pts:
        dx, dy, ha = OFF.get(st, (5, 4, 'left'))
        ax.annotate(st, (tx, ty), textcoords='offset points', xytext=(dx, dy), fontsize=7,
                    color=LIMB, ha=ha, zorder=5)
    rs, ps = stats.spearmanr(xs, ys)
    ax.text(0.97, 0.96, f'limb\nSpearman ρ = {rs:.2f}\nn = {len(pts)} stages',
            transform=ax.transAxes, ha='right', va='top', fontsize=7, color='#404040',
            linespacing=1.25)
    ax.set_xlabel('Fgfr4 (TPM)', labelpad=2)
    ax.set_ylabel('E8 mCpG minus\nown gene desert', labelpad=2, linespacing=1.15)
    ax.set_xlim(-0.9, 14.5); ax.set_ylim(-0.42, 0.17)
    set_frame(ax, 'open')


nsig = sum(len(b[1]) for b in BLOCKS)
h = 0.32 * nsig + 0.56 * len(METH) + 1.0
HT = h + 2.95
fig = plt.figure(figsize=(7.2, HT))
gs_out = GridSpec(1, 1, figure=fig, left=0.225, right=0.985, top=0.992, bottom=2.62 / HT)
ratios = [1.0] * nsig + [1.9] * len(METH) + [1.05]
gs = gs_out[0, 0].subgridspec(len(ratios), 1, hspace=0.0, height_ratios=ratios)
row = 0
ax_first = None

for mark, rows in BLOCKS:
    stack = np.vstack([np.nan_to_num(sig[names.index(n)]) for n, _, _ in rows if n in names])
    ymax = max(float(np.nanmax(stack)), 1e-6)
    for n, lab, col in rows:
        ax = fig.add_subplot(gs[row, 0]); row += 1
        if ax_first is None:
            ax_first = ax
        for a, b in ELEMENTS.values():
            ax.axvspan(a / 1e6, b / 1e6, color=HL, lw=0, zorder=0)
        y = np.nan_to_num(sig[names.index(n)]) if n in names else np.zeros(nb)
        ax.fill_between(x, 0, np.clip(y, 0, ymax), color=col, lw=0, zorder=2)
        ax.set_xlim(L, H); ax.set_ylim(0, ymax * 1.08); ax.set_xticks([]); ax.set_yticks([])
        for s_ in ax.spines.values():
            s_.set_visible(False)
        ax.axhline(0, color='#cccccc', lw=0.35, zorder=1)
        ax.text(-0.012, 0.5, lab, transform=ax.transAxes, ha='right', va='center', fontsize=7)
        if lab == rows[0][1]:
            ax.text(0.004, 0.97, f'{mark}   all rows [0 – {ymax:.0f}]', transform=ax.transAxes,
                    ha='left', va='top', fontsize=7, color='#525252', fontweight='bold')
        ax.text(0.9985, 0.97, f'max {y.max():.1f}', transform=ax.transAxes, ha='right',
                va='top', fontsize=7, color='#969696')

for key, col in METH:
    ax = fig.add_subplot(gs[row, 0]); row += 1
    for a, b in ELEMENTS.values():
        ax.axvspan(a / 1e6, b / 1e6, color=HL, lw=0, zorder=0)
    pos, val = mb[f'{key}|pos'], mb[f'{key}|val']
    k = (pos >= start) & (pos <= end)
    ax.axhline(0.5, color='#dddddd', lw=0.4, zorder=1)
    ax.scatter(pos[k] / 1e6, val[k], s=1.3, marker='o', color=col, lw=0, alpha=0.40, zorder=3)
    o = np.argsort(pos[k]); px, py = pos[k][o] / 1e6, val[k][o]
    if len(py) >= 25:
        w = 25
        sm = np.convolve(py, np.ones(w) / w, mode='valid')
        ax.plot(px[w // 2: w // 2 + len(sm)], sm, color='#252525', lw=0.9, zorder=5)
    ax.set_xlim(L, H); ax.set_ylim(-0.30, 1.30)
    ax.set_yticks([0, 1]); ax.set_yticklabels(['0', '1'], fontsize=7)
    ax.tick_params(axis='y', length=1.8, width=0.5, pad=1.5); ax.set_xticks([])
    for s_ in ('top', 'right', 'bottom'):
        ax.spines[s_].set_visible(False)
    ax.spines['left'].set_linewidth(0.5); ax.spines['left'].set_bounds(0, 1)
    ax.text(-0.030, 0.5, f'mCpG\n{key}\n{int(k.sum())} CpG', transform=ax.transAxes,
            ha='right', va='center', fontsize=7, linespacing=1.15)

axg = fig.add_subplot(gs[row, 0])
for a, b in ELEMENTS.values():
    axg.axvspan(a / 1e6, b / 1e6, color=HL, lw=0, zorder=0)
lanes = {}
for _, g in G.iterrows():
    lvl = 0
    while any(not (g.end / 1e6 < s or g.start / 1e6 > e) for s, e in lanes.get(lvl, [])):
        lvl += 1
    lanes.setdefault(lvl, []).append((g.start / 1e6, g.end / 1e6))
    yb = -lvl * 1.0
    gs_, ge_ = max(g.start, start) / 1e6, min(g.end, end) / 1e6
    axg.plot([gs_, ge_], [yb, yb], color='#252525', lw=0.8, zorder=2, solid_capstyle='butt')
    bl = [int(v) for v in str(g.blockSizes).rstrip(',').split(',')]
    cs = [int(v) for v in str(g.chromStarts).rstrip(',').split(',')]
    for sz, st in zip(bl, cs):
        es, ee = g.start + st, g.start + st + sz
        if ee < start or es > end:
            continue
        axg.add_patch(Rectangle((max(es, start) / 1e6, yb - 0.17),
                                (min(ee, end) - max(es, start)) / 1e6, 0.34,
                                color='#252525', lw=0, zorder=3))
        cs_, ce_ = max(es, g.thickStart), min(ee, g.thickEnd)
        if ce_ > cs_:
            axg.add_patch(Rectangle((max(cs_, start) / 1e6, yb - 0.30),
                                    (min(ce_, end) - max(cs_, start)) / 1e6, 0.60,
                                    color='#252525', lw=0, zorder=3))
    span = ge_ - gs_
    for f in np.arange(0.06, 1.0, 0.13):
        xp = gs_ + f * span
        axg.annotate('', xy=(xp + (0.0022 if g.strand == '+' else -0.0022), yb), xytext=(xp, yb),
                     arrowprops=dict(arrowstyle='-|>', lw=0.5, color='#252525',
                                     shrinkA=0, shrinkB=0, mutation_scale=5), zorder=4)
    axg.text((gs_ + ge_) / 2, yb + 0.58, g.gene, ha='center', va='bottom', fontsize=7,
             style='italic', zorder=6)
nlev = max(lanes) + 1 if lanes else 1
for nm, (a, b) in ELEMENTS.items():
    axg.text((a + b) / 2e6, -(nlev - 1) - 0.52, nm, ha='center', va='top', fontsize=7,
             color='#252525')
axg.set_xlim(L, H); axg.set_ylim(-(nlev - 1) - 1.30, 1.45); axg.set_yticks([])
for s_ in axg.spines.values():
    s_.set_visible(False)
axg.spines['bottom'].set_visible(True); axg.spines['bottom'].set_linewidth(0.6)
axg.spines['bottom'].set_position(('data', -(nlev - 1) - 1.30))
axg.tick_params(axis='x', length=2.5, width=0.6, pad=2, labelsize=7)
axg.set_xlabel(f'{chrom} position, mm10 (Mb)', labelpad=2, fontsize=8)

gs_leg = fig.add_gridspec(1, 1, left=0.225, right=0.985,
                          top=2.26 / HT, bottom=2.02 / HT)
axL = fig.add_subplot(gs_leg[0, 0]); axL.axis('off')
axL.legend(handles=[Patch(facecolor=HEART, label='heart'),
                    Patch(facecolor=LIMB, label='limb'),
                    Patch(facecolor=GASTRO, label='gastrocnemius'),
                    Patch(facecolor=HL, label='X5, E7, E8 orthologues')],
           loc='upper left', bbox_to_anchor=(-0.012, 1.25), frameon=False, fontsize=7,
           ncol=4, handlelength=1.3, handleheight=0.9, handletextpad=0.45, columnspacing=1.6)

gs_bot = fig.add_gridspec(1, 2, left=0.092, right=0.985, top=1.78 / HT, bottom=0.44 / HT,
                          width_ratios=[1.20, 1.0], wspace=0.40)
axB = fig.add_subplot(gs_bot[0, 0]); panel_expression(axB)
axC = fig.add_subplot(gs_bot[0, 1]); panel_coupling(axC)
panel_letter(ax_first, 'a', dx=-0.235, dy=1.55)
panel_letter(axB, 'b', dx=-0.115, dy=1.07)
panel_letter(axC, 'c', dx=-0.170, dy=1.07)

out = str(FIGURES / 'fgfr4_mouse_lineage_locus.svg')
fig.savefig(out)

plt.close(fig)
