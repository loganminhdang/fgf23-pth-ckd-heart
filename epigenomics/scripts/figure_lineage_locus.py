"""The FGFR4 locus in the cardiac and skeletal muscle lineages, with published validation.

The locus panel draws histone signal (one shared scale per mark, each row's own
maximum printed in grey), methylation, and published DMRs and reporter-validated
enhancers. The second panel shows FGFR4 expression across human fetal organs.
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
from matplotlib.gridspec import GridSpec

apply_figure_style(sizes=(8, 7, 7))

CARD, SKEL, PLURI = '#08519c', '#d94801', '#737373'
HL = '#fcdd8f'
SEN_SKM, SEN_MYOB, REPORTER = '#006d2c', '#74c476', '#6a51a3'
ELEMENTS = {'X5': (177089080, 177089828), 'E7': (177094178, 177095382),
            'E8': (177098065, 177099368)}
UNBANDED = {'E9': (177100625, 177101284), 'E12': (177105310, 177106192)}

# --- published evidence -------------------------------------------------------
# Sen et al. 2025 Epigenetics, doi:10.1080/15592294.2025.2508251.
# Myoblast-hypomethylated DMRs: hg38 column of their Supplementary Table S1.
# SkM-hypomethylated DMRs: read off their Figure 6d, calibrated on the three myoblast
#   DMR boxes (residuals +/- 7 bp). Only DMRs with a methylation difference <= -0.35 are shown.
SEN_SKM_DMR = [(177088222, 177089369), (177097912, 177099292)]
SEN_MYOB_DMR = [(177096568, 177096852), (177100636, 177101583), (177105438, 177105824)]
# Cao et al. 2010 Cancer Res, doi:10.1158/0008-5472.CAN-10-0582. FGFR4.E1 and FGFR4.E2
# lie 839 bp and 8,199 bp from the transcript end (their Table 1B), placed against the MANE
# transcript end, 177,098,144. Amplicon lengths are not stated, so each is a point.
CAO = [(177098983, 'FGFR4.E1'), (177106343, 'FGFR4.E2')]
# Lagha et al. 2008 Genes Dev, PMID 18593883: the 559-bp Pax3 enhancer (EU697430),
# human homologue of the mm10 match at chr13:55,174,321-55,174,880.
LAGHA = (177105500, 177106000)

BLOCKS = [
    ('H3K27ac', [('H3K27ac  pluripotent (H1)', 'pluripotent (H1)', PLURI),
                 ('H3K27ac  cardiomyocyte, in vitro', 'cardiomyocyte, in vitro', CARD),
                 ('H3K27ac  left ventricle, adult', 'left ventricle, adult', CARD),
                 ('H3K27ac  skeletal myoblast', 'skeletal myoblast', SKEL),
                 ('H3K27ac  skeletal myotube', 'skeletal myotube', SKEL)]),
    ('H3K4me1', [('H3K4me1  pluripotent (H1)', 'pluripotent (H1)', PLURI),
                 ('H3K4me1  cardiomyocyte, in vitro', 'cardiomyocyte, in vitro', CARD),
                 ('H3K4me1  left ventricle, adult', 'left ventricle, adult', CARD),
                 ('H3K4me1  skeletal myoblast', 'skeletal myoblast', SKEL),
                 ('H3K4me1  skeletal myotube', 'skeletal myotube', SKEL)]),
]
METH = [('bulk', 'left ventricle, adult', 'left ventricle, adult\n(bulk)', CARD),
        ('bulk', 'skeletal myoblast', 'skeletal myoblast\n(bulk)', SKEL),
        ('loyfer', 'Cardiomyocyte', 'cardiomyocyte\n(sorted nuclei)', CARD),
        ('loyfer', 'Heart fibroblast', 'heart fibroblast\n(sorted nuclei)', '#9e9ac8')]

# FGFR4 mean expression and n nuclei per fetal organ: Cao et al. 2020 atlas, as in
# Sen et al. 2025 Supplementary Figure S10a.
FETAL = [('Muscle', 0.539, 30872), ('Adrenal', 0.483, 387771), ('Lung', 0.369, 217738),
         ('Liver', 0.228, 113138), ('Pancreas', 0.226, 45653), ('Spleen', 0.144, 13180),
         ('Intestine', 0.142, 51650), ('Stomach', 0.080, 12106), ('Kidney', 0.057, 155386),
         ('Placenta', 0.031, 29876), ('Heart', 0.017, 101749), ('Eye', 0.014, 51836),
         ('Cerebellum', 0.012, 1092000), ('Thymus', 0.011, 8779), ('Cerebrum', 0.010, 1751246)]


def draw_locus(fig, gs_slice, d, meth_bulk, meth_loyfer, genes):
    sig = d['signal']; names = [str(x) for x in d['labels']]
    start, end, nb = int(d['start']), int(d['end']), int(d['nbins'])
    x = np.linspace(start, end, nb) / 1e6
    L, H = start / 1e6, end / 1e6
    nsig = sum(len(b[1]) for b in BLOCKS)
    ratios = [1.0] * nsig + [1.9] * len(METH) + [2.4] + [1.15]
    gs = gs_slice.subgridspec(len(ratios), 1, hspace=0.0, height_ratios=ratios)
    row = 0
    for mark, rows in BLOCKS:
        stack = np.vstack([np.nan_to_num(sig[names.index(n)]) for n, _, _ in rows if n in names])
        ymax = max(float(np.nanmax(stack)), 1e-6)      # no row is clipped
        for n, lab, col in rows:
            ax = fig.add_subplot(gs[row, 0]); row += 1
            for a, b in ELEMENTS.values():
                ax.axvspan(a / 1e6, b / 1e6, color=HL, lw=0, zorder=0)
            if n not in names:
                ax.text(0.5, 0.5, 'no experiment', transform=ax.transAxes, ha='center',
                        va='center', fontsize=7, color='#a8a8a8')
                y = np.zeros(nb)
            else:
                y = np.nan_to_num(sig[names.index(n)])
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
    for kind, key, lab, col in METH:
        ax = fig.add_subplot(gs[row, 0]); row += 1
        for a, b in ELEMENTS.values():
            ax.axvspan(a / 1e6, b / 1e6, color=HL, lw=0, zorder=0)
        if kind == 'bulk':
            pos, val = meth_bulk[f'{key}|pos'], meth_bulk[f'{key}|val']
        else:
            pos, val = meth_loyfer[f'FGFR4|{key}|pos'], meth_loyfer[f'FGFR4|{key}|val']
        k = (pos >= start) & (pos <= end)
        ax.axhline(0.5, color='#dddddd', lw=0.4, zorder=1)
        ax.scatter(pos[k] / 1e6, val[k], s=1.5, marker='o', color=col, lw=0, alpha=0.75, zorder=3)
        ax.set_xlim(L, H); ax.set_ylim(-0.30, 1.30)
        ax.set_yticks([0, 1]); ax.set_yticklabels(['0', '1'], fontsize=7)
        ax.tick_params(axis='y', length=1.8, width=0.5, pad=1.5); ax.set_xticks([])
        for s_ in ('top', 'right', 'bottom'):
            ax.spines[s_].set_visible(False)
        ax.spines['left'].set_linewidth(0.5); ax.spines['left'].set_bounds(0, 1)
        ax.text(-0.030, 0.5, f'mCpG\n{lab}\n{int(k.sum())} CpG', transform=ax.transAxes,
                ha='right', va='center', fontsize=7, linespacing=1.15)

    # --- published validation ------------------------------------------------
    axv = fig.add_subplot(gs[row, 0]); row += 1
    for a, b in ELEMENTS.values():
        axv.axvspan(a / 1e6, b / 1e6, color=HL, lw=0, zorder=0)
    MINW = (end - start) * 0.0040 / 1e6   # Mb; minimum bar width
    def bar(y, a, b, col, h=0.34, edge=None):
        w = max((b - a) / 1e6, MINW)
        c = (a + b) / 2e6
        axv.add_patch(Rectangle((c - w / 2, y - h / 2), w, h, facecolor=col, lw=0.5,
                                edgecolor=edge or col, zorder=3))
    LANE = dict(skm=2.10, myob=1.30, rep=0.50)
    YLO, YHI = -0.35, 2.70
    for a, b in SEN_SKM_DMR:
        bar(LANE['skm'], a, b, SEN_SKM)
    for a, b in SEN_MYOB_DMR:
        bar(LANE['myob'], a, b, SEN_MYOB, edge='#31a354')
    bar(LANE['rep'], *LAGHA, col='none', edge=REPORTER)
    for p, _ in CAO:
        axv.plot([p / 1e6], [LANE['rep']], marker='v', ms=3.8, color=REPORTER, lw=0, zorder=4)
    for lab, y in (('SkM-hypom. DMR  (Fig. 6d)', LANE['skm']),
                   ('myoblast-hypom. DMR  (Table S1)', LANE['myob']),
                   ('reporter-validated enhancer', LANE['rep'])):
        axv.text(-0.012, (y - YLO) / (YHI - YLO), lab, transform=axv.transAxes, ha='right',
                 va='center', fontsize=7)
    axv.text(0.004, 0.985, 'published validation   Sen 2025 · Cao 2010 · Lagha 2008',
             transform=axv.transAxes, ha='left', va='top', fontsize=7, color='#525252',
             fontweight='bold')
    axv.set_xlim(L, H); axv.set_ylim(YLO, YHI); axv.set_xticks([]); axv.set_yticks([])
    for s_ in axv.spines.values():
        s_.set_visible(False)

    # --- gene model ----------------------------------------------------------
    axg = fig.add_subplot(gs[row, 0])
    for a, b in ELEMENTS.values():
        axg.axvspan(a / 1e6, b / 1e6, color=HL, lw=0, zorder=0)
    for _, g in genes.iterrows():
        gs_, ge_ = max(g.start, start) / 1e6, min(g.end, end) / 1e6
        axg.plot([gs_, ge_], [0, 0], color='#252525', lw=0.8, zorder=2, solid_capstyle='butt')
        bl = [int(v) for v in str(g.blockSizes).rstrip(',').split(',')]
        cs = [int(v) for v in str(g.chromStarts).rstrip(',').split(',')]
        for sz, st in zip(bl, cs):
            es, ee = g.start + st, g.start + st + sz
            if ee < start or es > end:
                continue
            axg.add_patch(Rectangle((max(es, start) / 1e6, -0.17),
                                    (min(ee, end) - max(es, start)) / 1e6, 0.34,
                                    color='#252525', lw=0, zorder=3))
            cs_, ce_ = max(es, g.thickStart), min(ee, g.thickEnd)
            if ce_ > cs_:
                axg.add_patch(Rectangle((max(cs_, start) / 1e6, -0.30),
                                        (min(ce_, end) - max(cs_, start)) / 1e6, 0.60,
                                        color='#252525', lw=0, zorder=3))
        span = ge_ - gs_
        for f in np.arange(0.06, 1.0, 0.13):
            xp = gs_ + f * span
            axg.annotate('', xy=(xp + (0.0018 if g.strand == '+' else -0.0018), 0), xytext=(xp, 0),
                         arrowprops=dict(arrowstyle='-|>', lw=0.5, color='#252525',
                                         shrinkA=0, shrinkB=0, mutation_scale=5), zorder=4)
        axg.text((gs_ + ge_) / 2, 0.62, g.gene, ha='center', va='bottom', fontsize=7,
                 style='italic', zorder=6)
    for nm, (a, b) in ELEMENTS.items():
        axg.text((a + b) / 2e6, -0.75, nm, ha='center', va='top', fontsize=7, color='#252525')
    for nm, (a, b) in UNBANDED.items():
        axg.text((a + b) / 2e6, -0.75, nm, ha='center', va='top', fontsize=7, color='#969696')
    axg.set_xlim(L, H); axg.set_ylim(-2.25, 1.45); axg.set_yticks([])
    for s_ in axg.spines.values():
        s_.set_visible(False)
    axg.spines['bottom'].set_visible(True); axg.spines['bottom'].set_linewidth(0.6)
    axg.spines['bottom'].set_position(('data', -2.25))
    axg.tick_params(axis='x', length=2.5, width=0.6, pad=2, labelsize=7)
    axg.set_xlabel('chr5 position, GRCh38 (Mb)', labelpad=2, fontsize=8)
    return axg


def draw_fetal(ax):
    names = [n for n, _, _ in FETAL]
    vals = [v for _, v, _ in FETAL]
    cols = [SKEL if n == 'Muscle' else CARD if n == 'Heart' else '#d9d9d9' for n in names]
    xs = np.arange(len(names))
    ax.bar(xs, vals, width=0.74, color=cols, lw=0, zorder=3)
    for i, n in enumerate(('Muscle', 'Heart')):
        j = names.index(n)
        ax.text(j, vals[j] + 0.018, f'{vals[j]:.3f}', ha='center', va='bottom', fontsize=7,
                color=SKEL if n == 'Muscle' else CARD, fontweight='bold', zorder=4)
    ax.set_xticks(xs)
    ax.set_xticklabels(names, rotation=38, ha='right', fontsize=7)
    ax.tick_params(axis='x', length=0, pad=0.5)
    ax.tick_params(axis='y', length=2, width=0.5, pad=1.5, labelsize=7)
    ax.set_ylim(0, 0.655); ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.set_ylabel('mean expression per cell', fontsize=7.5, labelpad=2)
    set_frame(ax, 'open')
    ax.text(0.985, 0.98, r'$\it{FGFR4}$ in human fetal organs'
                         '\n(Cao 2020 atlas, via Sen 2025 Fig. S10)',
            transform=ax.transAxes, ha='right', va='top', fontsize=7.5, color='#252525',
            linespacing=1.3)
    ax.text(0.985, 0.70, 'muscle satellite cell is the highest of 172 fetal\n'
                         'cell types (2.28); no cardiac cell type in the top 10',
            transform=ax.transAxes, ha='right', va='top', fontsize=7, color='#525252',
            linespacing=1.3)


# Methods: fgfr4_lineage_locus.svg
# 1. Signal is ENCODE GRCh38 preferred-default bigWig, averaged over the replicate files of one
#    experiment per cell type, read at 2,000 equal bins by HTTP range request.
# 2. Within each mark all rows share one y scale, set to the largest value over that mark.
# 3. Methylation is per CpG, unsmoothed. The two bulk rows are ENCODE WGBS bedMethyl with CpGs
#    of fewer than 3 reads dropped; the two sorted rows are the Loyfer 2023 atlas, donor-merged.
# 4. Bands mark X5, E7 and E8, selected on criteria that use neither methylation nor H3K27ac
#    (see fgfr4_enhancer_criteria.svg). E9 and E12, defined but not selected, are labelled in grey.
# 5. Validation rows: skeletal-muscle DMRs (Sen 2025 Figure 6d), myoblast DMRs (Sen 2025
#    Supplementary Table S1), and reporter-validated enhancers (triangles for Cao 2010, an open
#    bar for the Lagha 2008 Pax3 enhancer). Features narrower than 320 bp are drawn at 320 bp.
# 6. The fetal-organ panel plots the mean FGFR4 expression per cell from the Cao 2020 atlas.

d = np.load(f'{DERIVED}/tracks_human_lineage.npz', allow_pickle=True)
mb = np.load(f'{DERIVED}/methylation_human_lineage.npz', allow_pickle=True)
ml = np.load(f'{DERIVED}/methylation_sorted.npz', allow_pickle=True)
G = pd.read_csv(f'{DERIVED}/gene_models.tsv', sep='\t')
G = G[G.locus == 'FGFR4']

nsig = sum(len(b[1]) for b in BLOCKS)
h = 0.30 * nsig + 0.56 * len(METH) + 0.86 + 1.00
fig = plt.figure(figsize=(7.04, h + 0.70 + 1.34))
gs = GridSpec(4, 1, figure=fig, height_ratios=[h, 0.30, 0.66, 1.34], hspace=0.0,
              left=0.248, right=0.988, top=0.992, bottom=0.046)
axg = draw_locus(fig, gs[0, 0], d, mb, ml, G)
axL = fig.add_subplot(gs[2, 0]); axL.axis('off')
axL.legend(handles=[Patch(facecolor=PLURI, label='pluripotent'),
                    Patch(facecolor=CARD, label='cardiac lineage'),
                    Patch(facecolor=SKEL, label='skeletal muscle lineage'),
                    Patch(facecolor='#9e9ac8', label='heart fibroblast'),
                    Patch(facecolor=HL, label='X5, E7, E8'),
                    Patch(facecolor=SEN_SKM, label='SkM-hypom. DMR'),
                    Patch(facecolor=SEN_MYOB, edgecolor='#31a354', label='myoblast-hypom. DMR'),
                    Line2D([], [], marker='v', ms=3.6, lw=0, color=REPORTER,
                           label='Cao 2010 enhancer'),
                    Patch(facecolor='none', edgecolor=REPORTER, label='Lagha 2008 enhancer')],
           loc='upper left', bbox_to_anchor=(-0.012, 1.02), frameon=False, fontsize=7,
           ncol=3, handlelength=1.1, handleheight=0.9, handletextpad=0.42, columnspacing=1.0,
           labelspacing=0.55)

axb = fig.add_subplot(gs[3, 0])
box = axb.get_position()
axb.set_position([box.x0, box.y0 + 0.004, box.width * 0.93, box.height * 0.86])
draw_fetal(axb)
panel_letter(axg, 'a', dx=-0.293, dy=18.4)
panel_letter(axb, 'b', dx=-0.340, dy=1.06)

out = str(FIGURES / 'fgfr4_lineage_locus.svg')
fig.savefig(out)

plt.close(fig)
