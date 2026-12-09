"""The stacked genome-browser panel for the locus figures.

``draw_tracks`` draws one row per ENCODE signal track, then per-CpG methylation
rows from the Loyfer sorted-cell atlas, then the gene models, in a GridSpec
slice. Each track is scaled to its own 99.8th percentile over the window and
labelled ``[0 - max]``.
"""
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


COLORS = {
    'DNase  heart, embryonic':    '#3182bd',
    'DNase  left ventricle':      '#6baed6',
    'DNase  cardiac muscle cell': '#08519c',
    'ATAC   left ventricle':      '#238b8b',
    'H3K4me3  left ventricle':    '#d94801',
    'H3K27ac  left ventricle':    '#f16913',
    'H3K4me1  left ventricle':    '#fdae6b',
    'H3K27me3  left ventricle':   '#6a51a3',
    'CTCF  left ventricle':       '#737373',
}
PRETTY = {
    'DNase  heart, embryonic':    'DNase\nheart, embryonic',
    'DNase  left ventricle':      'DNase\nleft ventricle',
    'DNase  cardiac muscle cell': 'DNase\ncardiac muscle cell',
    'ATAC   left ventricle':      'ATAC\nleft ventricle',
    'H3K4me3  left ventricle':    'H3K4me3',
    'H3K27ac  left ventricle':    'H3K27ac',
    'H3K4me1  left ventricle':    'H3K4me1',
    'H3K27me3  left ventricle':   'H3K27me3',
    'CTCF  left ventricle':       'CTCF',
}
METH_COLORS = {'Cardiomyocyte': '#111111', 'Heart fibroblast': '#9e9ac8',
               'Smooth muscle': '#74c476', 'Endothelium': '#9ecae1'}


def draw_tracks(fig, gs_slice, highlights, genes, npz, meta, meth=None, meth_npz=None,
                locus=None, order=None, label_fs=7, show_xaxis=True):
    """Draw the stack; returns ``(axes, (start, end, chrom))``."""
    d = np.load(npz, allow_pickle=True)
    sig, labels = d['signal'], [str(x) for x in d['labels']]
    chrom, start, end, nbins = str(d['chrom']), int(d['start']), int(d['end']), int(d['nbins'])
    if order:
        keep = [labels.index(l) for l in order if l in labels]
        sig, labels = sig[keep], [labels[i] for i in keep]
    x = np.linspace(start, end, nbins) / 1e6
    meth = meth or []
    n, nm = len(labels), len(meth)
    gs = gs_slice.subgridspec(n + nm + 1, 1, hspace=0.0,
                              height_ratios=[1] * n + [2.0] * nm + [0.85])
    axes = []
    mt = pd.read_csv(meta, sep='\t').set_index('label') if meta else None

    for i, lab in enumerate(labels):
        ax = fig.add_subplot(gs[i, 0])
        y = np.nan_to_num(sig[i], nan=0.0)
        ymax = max(np.nanpercentile(y, 99.8), 1e-6)
        for (hs, he, _hl, hc) in highlights:
            ax.axvspan(hs / 1e6, he / 1e6, color=hc, lw=0, zorder=0)
        ax.fill_between(x, 0, np.clip(y, 0, ymax), color=COLORS.get(lab, '#444444'), lw=0, zorder=2)
        ax.set_xlim(start / 1e6, end / 1e6); ax.set_ylim(0, ymax * 1.08)
        ax.set_yticks([]); ax.set_xticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.text(-0.012, 0.5, PRETTY.get(lab, lab), transform=ax.transAxes,
                ha='right', va='center', fontsize=label_fs, linespacing=1.15)
        rng = f'[0 – {ymax:.0f}]' if ymax >= 10 else f'[0 – {ymax:.1f}]'
        ax.text(0.004, 0.99, rng, transform=ax.transAxes, ha='left', va='top',
                fontsize=label_fs, color='#767676')
        if mt is not None and lab in mt.index:
            ax.text(0.9985, 0.99, f'n = {int(mt.loc[lab, "n_used"])}', transform=ax.transAxes,
                    ha='right', va='top', fontsize=label_fs, color='#767676')
        ax.axhline(0, color='#cccccc', lw=0.35, zorder=1)
        axes.append(ax)

    if nm:
        M = np.load(meth_npz, allow_pickle=True)
        for k, cell in enumerate(meth):
            ax = fig.add_subplot(gs[n + k, 0])
            for (hs, he, _hl, hc) in highlights:
                ax.axvspan(hs / 1e6, he / 1e6, color=hc, lw=0, zorder=0)
            pos = M[f'{locus}|{cell}|pos']; val = M[f'{locus}|{cell}|val']
            keep = (pos >= start) & (pos <= end)
            ax.axhline(0.5, color='#dddddd', lw=0.4, zorder=1)
            ax.scatter(pos[keep] / 1e6, val[keep], s=1.4, marker='o',
                       color=METH_COLORS.get(cell, '#111111'), lw=0, alpha=0.75, zorder=3)
            ax.set_xlim(start / 1e6, end / 1e6); ax.set_ylim(-0.30, 1.30)
            ax.set_yticks([0, 1]); ax.set_yticklabels(['0', '1'], fontsize=label_fs)
            ax.tick_params(axis='y', length=1.8, width=0.5, pad=1.5)
            ax.set_xticks([])
            for s_ in ('top', 'right', 'bottom'):
                ax.spines[s_].set_visible(False)
            ax.spines['left'].set_linewidth(0.5)
            ax.spines['left'].set_bounds(0, 1)
            ax.text(-0.030, 0.5, f'mCpG\n{cell.lower()}\n{int(keep.sum())} CpG',
                    transform=ax.transAxes, ha='right', va='center',
                    fontsize=label_fs, linespacing=1.15)
            axes.append(ax)

    axg = fig.add_subplot(gs[n + nm, 0])
    for (hs, he, _hl, hc) in highlights:
        axg.axvspan(hs / 1e6, he / 1e6, color=hc, lw=0, zorder=0)
    rows = {}
    for _, g in genes.iterrows():
        lvl = 0
        while any(not (g.end / 1e6 < s or g.start / 1e6 > e) for s, e in rows.get(lvl, [])):
            lvl += 1
        rows.setdefault(lvl, []).append((g.start / 1e6, g.end / 1e6))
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
            cds_s, cds_e = max(es, g.thickStart), min(ee, g.thickEnd)
            if cds_e > cds_s:
                axg.add_patch(Rectangle((max(cds_s, start) / 1e6, yb - 0.30),
                                        (min(cds_e, end) - max(cds_s, start)) / 1e6, 0.60,
                                        color='#252525', lw=0, zorder=3))
        span = ge_ - gs_
        for f in np.arange(0.06, 1.0, 0.13):
            xp = gs_ + f * span
            axg.annotate('', xy=(xp + (0.0018 if g.strand == '+' else -0.0018), yb), xytext=(xp, yb),
                         arrowprops=dict(arrowstyle='-|>', lw=0.5, color='#252525',
                                         shrinkA=0, shrinkB=0, mutation_scale=5), zorder=4)
        axg.text((gs_ + ge_) / 2, yb + 0.60, g.gene, ha='center', va='bottom',
                 fontsize=label_fs, style='italic', zorder=6)
    nlev = max(rows) + 1 if rows else 1
    axg.set_xlim(start / 1e6, end / 1e6)
    axg.set_ylim(-(nlev - 1) - 0.70, 1.45)
    axg.set_yticks([])
    for sp in axg.spines.values():
        sp.set_visible(False)
    if show_xaxis:
        axg.spines['bottom'].set_visible(True); axg.spines['bottom'].set_linewidth(0.6)
        axg.tick_params(axis='x', length=2.5, width=0.6, pad=2, labelsize=label_fs)
        axg.set_xlabel(f'{chrom} position, GRCh38 (Mb)', labelpad=2, fontsize=label_fs + 1)
    else:
        axg.set_xticks([])
    axes.append(axg)
    return axes, (start, end, chrom)
