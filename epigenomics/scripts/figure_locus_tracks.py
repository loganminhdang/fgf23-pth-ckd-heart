"""One genome-track figure per locus (FGFR4, PTH1R).

Each stack holds nine ENCODE heart signal tracks, per-CpG methylation in sorted
cardiomyocytes and heart fibroblasts, MANE gene models, scE2G and ENCODE-rE2G
links, ENCODE heart TADs, and an element row shaded by the criteria each element
meets (see analyse_element_criteria.py).
"""

import os
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()
import numpy as np, pandas as pd, matplotlib, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.gridspec import GridSpec
from fgfr4lic.trackplot import draw_tracks

apply_figure_style(sizes=(8, 7, 7))

HL = '#fcdd8f'
EL_NONE, EL_CAND, EL_FINAL = '#d9d9d9', '#9ecae1', '#252525'
ARC_COLORS = {'FGFR4': '#08306b', 'PTH1R': '#08306b', 'NSD1': '#d94801',
              'MYL3': '#238b8b', 'NBEAL2': '#9e9ac8'}
OTHER_ARC = '#969696'
RE2G_COLOR = '#02818a'

ORDER = ['DNase  heart, embryonic', 'DNase  left ventricle', 'DNase  cardiac muscle cell',
         'ATAC   left ventricle', 'H3K4me3  left ventricle', 'H3K27ac  left ventricle',
         'H3K4me1  left ventricle', 'H3K27me3  left ventricle', 'CTCF  left ventricle']

SPEC = {
    'FGFR4': dict(npz=f'{DERIVED}/tracks_fgfr4.npz', meta=f'{DERIVED}/track_sources_human_locus.tsv',
                  focal='FGFR4', tads=f'{DERIVED}/heart_tads.tsv', landmarks=[],
                  re2g_label='ENCODE-rE2G links\nto FGFR4, adult heart'),
    'PTH1R': dict(npz=f'{DERIVED}/tracks_pth1r.npz', meta=f'{DERIVED}/track_sources_human_locus.tsv',
                  focal='PTH1R', tads=None,
                  landmarks=[(46_877_720, 'MANE TSS'), (46_883_250, 'PA1 CGI')],
                  re2g_label='ENCODE E2G heart sets\nlinking to PTH1R'),
}

# Methods: fgfr4_signal_tracks.svg, pth1r_signal_tracks.svg
# 1. Signal is ENCODE GRCh38 bigWig (preferred-default files), averaged over the replicates of
#    each assay and biosample. DNase is read-depth normalised signal; ATAC and ChIP are -log10
#    signal p-value. Each window is read at 2,000 equal bins by HTTP range request.
# 2. Each track is scaled to its own 99.8th percentile over the window.
# 3. Methylation rows are per-CpG fractions from the Loyfer 2023 sorted-cell WGBS atlas (UCSC hg38
#    humanMethylationAtlasSignals), donor-merged, for sorted cardiomyocyte nuclei and heart
#    fibroblasts; one dot per CpG.
# 4. Gene models are MANE Select transcripts from the UCSC hg38 mane track.
# 5. scE2G arcs: for each element, links called in at least 4 of the 89 scE2G cell types are
#    kept, then the best-supported target and any target supported in at least half as many
#    cell types are drawn. Width rises with supporting cell types.
# 6. ENCODE-rE2G arcs run from each element to the focal gene's TSS, width rising with the number
#    of supporting adult-heart biosamples. PTH1R has no rE2G heart files, so the ENCODE E2G
#    heart sets are shown instead.
# 7. Element shading: pale grey fails at least one of four methylation-free criteria; blue meets
#    all four; black meets all four and is primed (H3K4me1 above H3K27ac) and
#    cardiomyocyte-hypermethylated (CM minus fibroblast at least 0.50). Bands mark the black
#    elements. The criteria are ENCODE cCRE enhancer-like class, adult left ventricle DNase in
#    at least 5 biosamples, H3K4me1 at least 1.0, and an scE2G or rE2G link.


def load(locus):
    sp = SPEC[locus]
    K = pd.read_csv(f'{DERIVED}/element_criteria.tsv', sep='\t')
    K = K[K.locus == locus].copy()
    K['final'] = K.candidate & K.primed & (K.mCpG_diff >= 0.50)
    A = pd.read_csv(f'{DERIVED}/sce2g_arcs.tsv', sep='\t')
    A = A[A.locus == locus].copy()
    return sp, K, A


def arc_path(ax, x0, x1, h, L, H, color, lw, ls='-', alpha=0.8):
    t = np.linspace(0, np.pi, 240)
    xc, a = (x0 + x1) / 2, (x1 - x0) / 2
    xs, ys = xc - a * np.cos(t), h * np.sin(t)
    m = (xs >= L) & (xs <= H)
    ax.plot(xs[m], ys[m], color=color, lw=lw, alpha=alpha, zorder=3,
            solid_capstyle='round', ls=ls)


def draw_sce2g(ax, A, K, lo, hi, label):
    L, H = lo / 1e6, hi / 1e6
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.set_xlim(L, H); ax.set_ylim(-0.17, 1.12); ax.set_xticks([]); ax.set_yticks([])
    ax.axhline(0, color='#cccccc', lw=0.4, zorder=1)
    span_max = max((abs(r.tss - r.mid) for _, r in A.iterrows()), default=1.0) / 1e6
    for _, r in A.sort_values('nct').iterrows():
        x0, x1 = r.mid / 1e6, r.tss / 1e6
        arc_path(ax, x0, x1, 0.30 + 0.70 * min(abs(x1 - x0) / max(span_max, 1e-9), 1.0), L, H,
                 ARC_COLORS.get(r.target, OTHER_ARC),
                 0.35 + 1.55 * np.sqrt(min(r.nct, 89) / 89.0),
                 '-' if r['rank'] == 1 else (0, (2.2, 1.4)))
        if L <= x1 <= H:
            ax.plot([x1], [0], marker='v', ms=2.6, color=ARC_COLORS.get(r.target, OTHER_ARC),
                    mec='none', zorder=4)
    linked = set(A.element)
    for _, r in K.iterrows():
        x = (r.start + r.end) / 2e6
        if not (L <= x <= H):
            continue
        if r.element in linked:
            ax.plot([x], [0], marker='|', ms=2.6, color='#636363', mew=0.6, zorder=4)
        else:
            ax.plot([x], [0], marker='o', ms=2.3, mfc='white', mec='#636363', mew=0.5, zorder=4)
    ax.text(-0.012, 0.45, label, transform=ax.transAxes, ha='right', va='center',
            fontsize=7, linespacing=1.15)


def draw_re2g(ax, K, lo, hi, tss, label):
    L, H = lo / 1e6, hi / 1e6
    for s_ in ax.spines.values():
        s_.set_visible(False)
    ax.set_xlim(L, H); ax.set_ylim(-0.14, 1.10); ax.set_xticks([]); ax.set_yticks([])
    ax.axhline(0, color='#cccccc', lw=0.4, zorder=1)
    sub = K[K.link_other_n > 0]
    span_max = max((abs(tss - (r.start + r.end) / 2) for _, r in sub.iterrows()), default=1.0) / 1e6
    for _, r in sub.sort_values('link_other_n').iterrows():
        x0, x1 = (r.start + r.end) / 2e6, tss / 1e6
        frac = min(r.link_other_n / max(r.link_other_total, 1), 1.0)
        arc_path(ax, x0, x1, 0.28 + 0.72 * min(abs(x1 - x0) / max(span_max, 1e-9), 1.0), L, H,
                 RE2G_COLOR, 0.35 + 1.55 * np.sqrt(frac), '-', 0.45 + 0.45 * frac)
    if L <= tss / 1e6 <= H:
        ax.plot([tss / 1e6], [0], marker='v', ms=3.0, color=RE2G_COLOR, mec='none', zorder=4)
    ax.text(-0.012, 0.45, label, transform=ax.transAxes, ha='right', va='center',
            fontsize=7, linespacing=1.15)


def build(locus, outfile):
    sp, K, A = load(locus)
    d = np.load(sp['npz'], allow_pickle=True)
    lo, hi, chrom = int(d['start']), int(d['end']), str(d['chrom'])
    L, H = lo / 1e6, hi / 1e6
    highlights = [(int(r.start), int(r.end), r.element, HL) for _, r in K[K.final].iterrows()]
    ntr = len([l for l in ORDER if l in [str(x) for x in d['labels']]])
    METH = ['Cardiomyocyte', 'Heart fibroblast']
    G = pd.read_csv(f'{DERIVED}/gene_models.tsv', sep='\t')
    grow = G[(G.locus == locus) & (G.gene == sp['focal'])].iloc[0]
    focal_tss = int(grow.start if grow.strand == '+' else grow.end)
    tads = None
    if sp['tads'] and os.path.exists(sp['tads']):
        T = pd.read_csv(sp['tads'], sep='\t')
        T = T[(T.end / 1e6 > L) & (T.start / 1e6 < H)].sort_values('start')
        tads = T if len(T) else None

    h_top = 0.335 * ntr + 0.60 * len(METH)
    rows_mid = [0.50, 0.44] + ([0.40] if tads is not None else []) + [0.50]   # scE2G, rE2G, TAD, elements
    h_mid = sum(rows_mid) + 0.34
    h_leg = 0.62
    fig = plt.figure(figsize=(7.2, h_top + h_mid + h_leg + 0.52))
    gs = GridSpec(4, 1, figure=fig, height_ratios=[h_top, h_mid, 0.42, h_leg], hspace=0.0,
                  left=0.215, right=0.985, top=0.988, bottom=0.055)

    draw_tracks(fig, gs[0, 0], highlights, G[G.locus == locus], sp['npz'], sp['meta'],
                meth=METH, meth_npz=f'{DERIVED}/methylation_sorted.npz',
                locus=locus, order=ORDER, show_xaxis=False)

    sub = gs[1, 0].subgridspec(len(rows_mid), 1, hspace=0.36, height_ratios=rows_mid)
    k = 0

    axA = fig.add_subplot(sub[k, 0]); k += 1
    for (hs, he, _l, hc) in highlights:
        axA.axvspan(hs / 1e6, he / 1e6, color=hc, lw=0, zorder=0)
    draw_sce2g(axA, A, K, lo, hi, 'scE2G links\nby target gene')

    axR = fig.add_subplot(sub[k, 0]); k += 1
    for (hs, he, _l, hc) in highlights:
        axR.axvspan(hs / 1e6, he / 1e6, color=hc, lw=0, zorder=0)
    draw_re2g(axR, K, lo, hi, focal_tss, sp['re2g_label'])

    if tads is not None:
        axT = fig.add_subplot(sub[k, 0]); k += 1
        for (hs, he, _l, hc) in highlights:
            axT.axvspan(hs / 1e6, he / 1e6, color=hc, lw=0, zorder=0)
        n = len(tads)
        for j, (_, r) in enumerate(tads.iterrows()):
            a, b = max(r.start / 1e6, L), min(r.end / 1e6, H)
            axT.add_patch(Rectangle((a, j / n + 0.03 / n), b - a, 0.78 / n,
                                    color='#54278f', lw=0, alpha=0.85, zorder=2))
        axT.set_xlim(L, H); axT.set_ylim(0, 1.0); axT.set_yticks([]); axT.set_xticks([])
        for s_ in axT.spines.values():
            s_.set_visible(False)
        axT.text(-0.012, 0.5, f'ENCODE heart TADs\n{n} calls, 11 biosamples',
                 transform=axT.transAxes, ha='right', va='center', fontsize=7, linespacing=1.15)

    axE = fig.add_subplot(sub[k, 0])
    for (hs, he, _l, hc) in highlights:
        axE.axvspan(hs / 1e6, he / 1e6, color=hc, lw=0, zorder=0)
    for _, r in K.iterrows():
        a, b = max(r.start / 1e6, L), min(r.end / 1e6, H)
        w = max(b - a, 0.00035); a = min(a, H - w)
        col = EL_FINAL if r.final else (EL_CAND if r.candidate else EL_NONE)
        axE.add_patch(Rectangle((a, 0.46), w, 0.34, lw=0,
                                zorder=4 if r.final else (3 if r.candidate else 2), facecolor=col))
    for _, r in K[K.final].iterrows():
        axE.text((r.start + r.end) / 2e6, 0.88, r.element, ha='center', va='bottom',
                 fontsize=7, color='#252525')
    for i, (pos, nm) in enumerate(sp['landmarks']):
        ha = 'right' if i % 2 == 0 else 'left'
        axE.plot([pos / 1e6, pos / 1e6], [0.02, 0.40], color='#737373', lw=0.7, zorder=3)
        axE.text(pos / 1e6 + (-0.0004 if ha == 'right' else 0.0004), 0.03, nm,
                 ha=ha, va='bottom', fontsize=7, color='#525252')
    axE.text(-0.012, 0.63, 'candidate elements', transform=axE.transAxes,
             ha='right', va='center', fontsize=7)
    axE.set_xlim(L, H); axE.set_ylim(-0.08 if sp['landmarks'] else 0.0, 1.32); axE.set_yticks([])
    for s_ in axE.spines.values():
        s_.set_visible(False)
    axE.spines['bottom'].set_visible(True); axE.spines['bottom'].set_linewidth(0.6)
    axE.spines['bottom'].set_position(('data', -0.08 if sp['landmarks'] else 0.0))
    axE.tick_params(axis='x', length=2.5, width=0.6, pad=2, labelsize=7)
    axE.set_xlabel(f'{chrom} position, GRCh38 (Mb)', labelpad=2, fontsize=8)

    axL = fig.add_subplot(gs[3, 0]); axL.axis('off')
    tg = [t for t in A.target.unique()]
    order_t = [sp['focal']] + [t for t in tg if t != sp['focal']]
    h1 = [Line2D([], [], color=ARC_COLORS.get(t, OTHER_ARC), lw=1.4, label=f'scE2G link to {t}')
          for t in order_t]
    h1 += [Line2D([], [], color='#636363', lw=1.1, ls=(0, (2.2, 1.4)), label='second scE2G target'),
           Line2D([], [], color=RE2G_COLOR, lw=1.4, label=f"{'ENCODE-rE2G' if locus=='FGFR4' else 'ENCODE E2G'} link to {sp['focal']}")]
    h2 = [Patch(facecolor=EL_NONE, label='fails one or more criteria'),
          Patch(facecolor=EL_CAND, label='meets all four criteria'),
          Patch(facecolor=EL_FINAL, label='and primed and CM-hypermethylated')]
    lg1 = axL.legend(handles=h1, loc='upper left', bbox_to_anchor=(-0.012, 1.08), frameon=False,
                     fontsize=7, handlelength=1.5, handletextpad=0.5, labelspacing=0.42,
                     borderpad=0.0, ncol=2, columnspacing=1.6)
    axL.add_artist(lg1)
    axL.legend(handles=h2, loc='upper left', bbox_to_anchor=(0.615, 1.08), frameon=False,
               fontsize=7, handlelength=1.3, handleheight=0.9, handletextpad=0.5,
               labelspacing=0.42, borderpad=0.0)

    fig.savefig(outfile)
    print(f'{locus}: {len(K)} elements in window, '
          f'{int(K.candidate.sum())} meeting all four criteria, '
          f'{int(K.final.sum())} primed and cardiomyocyte-hypermethylated; '
          f'{len(A)} scE2G arcs, {int((K.link_other_n > 0).sum())} rE2G arcs')
    plt.close(fig)


if __name__ == '__main__':
    build('FGFR4', str(FIGURES / 'fgfr4_signal_tracks.svg'))
    build('PTH1R', str(FIGURES / 'pth1r_signal_tracks.svg'))
