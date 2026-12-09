"""Draw an element-to-gene rule benchmark and the four elements the fetal-heart scE2G map does not assign.

Left: top-1 accuracy of each rule on a congenital-heart-disease truth set of 62
intergenic elements, with exact binomial intervals.
Right: link scores for the two candidate genes at the four ambiguous elements.
"""

import re
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, matplotlib, matplotlib.pyplot as plt
from matplotlib.lines import Line2D

apply_figure_style(sizes=(8, 7, 7))
TGT, COMP, GR = '#08519c', '#e6550d', '#b8b8b8'

BENCH = [('scE2G cardiomyocyte', 52, 62, 0.728, 0.910, True),
         ('scE2G best class',    52, 62, 0.728, 0.910, False),
         ('scE2G any heart',     52, 62, 0.728, 0.910, False),
         ('ENCODE-rE2G heart',   47, 62, 0.638, 0.848, False),
         ('nearest gene',        46, 62, 0.621, 0.834, False),
         ('HDMA heart',          46, 62, 0.621, 0.834, False)]

I = pd.read_csv(str(CONFIG / 'elements_fgfr4_annotated.tsv'), sep='\t')
P = pd.read_csv(str(CONFIG / 'elements_pth1r_annotated.tsv'), sep='\t')
def pf(s):
    m = re.match(r'([\d.]+),\s*([\d.]+)', str(s)); return (float(m.group(1)), int(float(m.group(2)))) if m else (np.nan, None)
def pc(s):
    m = re.match(r'([A-Z0-9]+):([\d.]+)\((\d+)ct\)', str(s).split(';')[0].strip())
    return (m.group(1), float(m.group(2)), int(m.group(3))) if m else (None, np.nan, None)
AMB = []
for el, lab in [('E14', 'E14  +25.0 kb'), ('E15', 'E15  +27.5 kb'), ('E16', 'E16  +30.1 kb')]:
    r = I[I.element == el].iloc[0]
    ts, tn = pf(r['scE2G_fetal_FGFR4(max,n_celltypes/89)'])
    cg, cs, cn = pc(r['scE2G_other_genes'])
    AMB.append(dict(lab=lab, tgt_gene='FGFR4', tgt=ts, tgt_n=tn, comp=cg, comp_s=cs, comp_n=cn))
r = P[P.element == 'P8'].iloc[0]
AMB.append(dict(lab='P8  −9.8 kb', tgt_gene='PTH1R', tgt=float(r.sce2g_score_max),
                tgt_n=int(r.n_celltypes_of_89), comp=r.top_other_gene,
                comp_s=float(r.top_other_score), comp_n=None))
A = pd.DataFrame(AMB)

# Methods: fgfr4_pth1r_element_assignment.svg
# 1. Benchmark: top-1 accuracy of each element-to-gene rule on the 62 intergenic elements
#    of the congenital-heart-disease truth set of elements with an established target
#    gene (overlap rule), with the exact binomial 95% interval. The three scE2G variants
#    pick the same gene for every element.
# 2. Link scores: the four elements at which the fetal-heart scE2G map does not separate
#    the two candidate genes. Points are the link score for each gene; the number beside
#    each point is how many of the 89 fetal-heart cell types support that link, recorded
#    for the FGFR4 locus only.

fig = plt.figure(figsize=(7.2, 3.15))
axA = fig.add_axes([0.205, 0.230, 0.255, 0.600])
axB = fig.add_axes([0.650, 0.230, 0.265, 0.690])

y = np.arange(len(BENCH))[::-1]
acc = np.array([b[1] / b[2] for b in BENCH])
lo = np.array([b[3] for b in BENCH]); hi = np.array([b[4] for b in BENCH])
axA.barh(y, acc, 0.6, color=[TGT if b[5] else GR for b in BENCH], lw=0)
axA.errorbar(acc, y, xerr=[acc - lo, hi - acc], fmt='none', ecolor='#525252',
             elinewidth=0.8, capsize=2)
axA.set_yticks(y); axA.set_yticklabels([b[0] for b in BENCH], fontsize=7)
axA.tick_params(axis='y', length=0)
axA.set_xlim(0, 1.0); axA.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
axA.set_xticklabels(['0', '25', '50', '75', '100'])
axA.set_xlabel('Top-1 accuracy (%),  n = 62', labelpad=2)
set_frame(axA, 'open'); panel_letter(axA, 'a', dx=-0.52, dy=1.06)

yb = np.arange(len(A))[::-1]
for i, r in A.iterrows():
    yy = yb[i]
    axB.plot([min(r.tgt, r.comp_s), max(r.tgt, r.comp_s)], [yy, yy],
             color='#d9d9d9', lw=1.3, zorder=1)
    axB.scatter(r.comp_s, yy, s=30, color=COMP, lw=0, zorder=2)
    axB.scatter(r.tgt, yy, s=30, color=TGT, lw=0, zorder=3)
    cn = '' if (r.comp_n is None or r.comp_n != r.comp_n) else f'  {int(r.comp_n)}'
    axB.text(r.comp_s, yy - 0.32, f'{r.comp}{cn}', ha='center', va='top',
             fontsize=6.5, color=COMP)
    axB.text(r.tgt, yy + 0.30, f'{r.tgt_gene}  {r.tgt_n}', ha='center', va='bottom',
             fontsize=6.5, color=TGT)
axB.set_yticks(yb); axB.set_yticklabels(A.lab, fontsize=7); axB.tick_params(axis='y', length=0)
axB.set_ylim(-0.75, len(A) - 0.10); axB.set_xlim(0.15, 1.08); axB.set_xticks([0.25, 0.5, 0.75, 1.0])
axB.set_xlabel('Fetal-heart scE2G link score', labelpad=2)
set_frame(axB, 'open'); panel_letter(axB, 'b', dx=-0.52, dy=1.06)

out = str(FIGURES / 'fgfr4_pth1r_element_assignment.svg')
fig.savefig(out)

plt.close(fig)
