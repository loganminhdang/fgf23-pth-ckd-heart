"""Element selection at the FGFR4 locus: every element against the four selection criteria.

Panels, in order:
- all seventeen elements against the four criteria, then the two outcomes measured afterwards;
- H3K4me1 against H3K27ac per element;
- methylation in sorted cardiomyocytes against sorted fibroblasts;
- element-to-gene rules benchmarked on a congenital-heart-disease truth set of 62
  intergenic elements, with exact binomial intervals;
- fetal-heart scE2G score to FGFR4 against score to NSD1 for every linked element.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import FixedLocator, FixedFormatter

apply_figure_style(sizes=(7, 6, 6))
SEL, OTH, NSD = "#08519c", "#bdbdbd", "#d94801"
PASS, FAIL = "#6baed6", "#f0f0f0"

CRIT = pd.read_csv(DERIVED / "element_criteria.tsv", sep="\t")
K = CRIT[CRIT.locus == "FGFR4"].copy().sort_values("start").reset_index(drop=True)
K["final"] = K.candidate & K.primed & (K.mCpG_diff >= 0.50)
ARCS = pd.read_csv(DERIVED / "sce2g_arcs.tsv", sep="\t")
ARCS = ARCS[ARCS.locus == "FGFR4"]

#: Truth set: 62 intergenic congenital-heart-disease elements with an independently assigned
#: target. The three scE2G variants tie because they pick the same gene for every element.
BENCH = [("scE2G cardiomyocyte", 52, 62, 0.728, 0.910, True),
         ("scE2G best class", 52, 62, 0.728, 0.910, False),
         ("scE2G any heart", 52, 62, 0.728, 0.910, False),
         ("ENCODE-rE2G heart", 47, 62, 0.638, 0.848, False),
         ("nearest gene", 46, 62, 0.621, 0.834, False),
         ("HDMA heart", 46, 62, 0.621, 0.834, False)]

#: Label offsets (points) for the three selected elements.
LABOFF = {"X5": (6, 4), "E7": (6, -8), "E8": (-7, 5)}

CRITCOLS = [("c1_cCRE_enhancer", "cCRE\nenhancer"), ("c2_accessible", "heart\nDNase"),
            ("c3_H3K4me1", "H3K4me1"), ("c4_linked", "linked to\nFGFR4")]
OUTCOLS = [("primed", "primed\nme1 > ac"), ("final", "CM − fibro\n> 0.5")]

fig = plt.figure(figsize=(7.2, 8.2))
outer = GridSpec(3, 1, figure=fig, height_ratios=[1.75, 1.00, 1.00], hspace=0.52,
                 left=0.105, right=0.975, top=0.950, bottom=0.062)

# ---- a: every element against every criterion ---------------------------
axa = fig.add_subplot(outer[0])
cols = CRITCOLS + OUTCOLS
M = np.array([[bool(K.loc[i, c]) for c, _ in cols] for i in range(len(K))], float)
axa.imshow(M, cmap=plt.matplotlib.colors.ListedColormap([FAIL, PASS]), vmin=0,
           vmax=1, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if M[i, j]:
            axa.plot(j, i, marker="o", ms=2.6, color="#08306b", lw=0, zorder=4)
for gx in np.arange(0.5, len(cols) - 0.5):
    axa.axvline(gx, color="white", lw=1.0, zorder=3)
for gy in np.arange(0.5, len(K) - 0.5):
    axa.axhline(gy, color="white", lw=1.0, zorder=3)
axa.axvline(len(CRITCOLS) - 0.5, color="#252525", lw=1.4, zorder=5)
axa.text((len(CRITCOLS) - 1) / 2, -1.45, "used to select", ha="center",
         va="center", fontsize=6.2, color="#252525")
axa.text(len(CRITCOLS) + 0.5, -1.45, "measured after", ha="center", va="center",
         fontsize=6.2, color="#252525")
axa.set_xticks(range(len(cols)))
axa.set_xticklabels([lab for _, lab in cols], fontsize=5.8, linespacing=1.2)
axa.xaxis.tick_top(); axa.tick_params(axis="x", length=0, pad=2)
axa.set_yticks(range(len(K)))
axa.set_yticklabels(K.element, fontsize=5.8)
axa.tick_params(axis="y", length=0, pad=2)
for t, fin in zip(axa.get_yticklabels(), K.final):
    if fin:
        t.set_color(SEL); t.set_fontweight("bold")
axa.set_ylim(len(K) - 0.5, -2.0)
set_frame(axa, "none"); panel_letter(axa, "a", dx=-0.115, dy=1.02)

# ---- b, c: H3K4me1 against H3K27ac; methylation by cell type -----------
mid = outer[1].subgridspec(1, 2, wspace=0.34)

axb = fig.add_subplot(mid[0, 0])
for _, r in K.iterrows():
    col = SEL if r.final else OTH
    axb.plot(max(r.H3K27ac, 0.05), max(r.H3K4me1, 0.05), marker="o", ms=4,
             color=col, lw=0, zorder=4 if r.final else 3)
    if r.final:
        axb.annotate(r.element, (max(r.H3K27ac, 0.05), max(r.H3K4me1, 0.05)),
                     textcoords="offset points", xytext=LABOFF[r.element],
                     fontsize=5.8, color=SEL)
lim = [0.04, 200]
axb.plot(lim, lim, color="#d9d9d9", lw=0.6, ls=(0, (3, 2)), zorder=1)
axb.set_xscale("log"); axb.set_yscale("log")
axb.set_xlim(*lim); axb.set_ylim(*lim)
for ax_ in (axb.xaxis, axb.yaxis):
    ax_.set_major_locator(FixedLocator([0.1, 1, 10, 100]))
    ax_.set_major_formatter(FixedFormatter(["0.1", "1", "10", "100"]))
    ax_.set_minor_locator(FixedLocator([]))
axb.set_xlabel("H3K27ac (× window median)", fontsize=6.3, labelpad=2)
axb.set_ylabel("H3K4me1 (× window median)", fontsize=6.3, labelpad=2)
set_frame(axb, "open"); panel_letter(axb, "b", dx=-0.22, dy=1.06)

axc = fig.add_subplot(mid[0, 1])
axc.plot([0, 1], [0, 1], color="#d9d9d9", lw=0.6, ls=(0, (3, 2)), zorder=1)
for _, r in K.iterrows():
    col = SEL if r.final else OTH
    axc.plot(r.mCpG_FB, r.mCpG_CM, marker="o", ms=4, color=col, lw=0,
             zorder=4 if r.final else 3)
    if r.final:
        axc.annotate(r.element, (r.mCpG_FB, r.mCpG_CM), textcoords="offset points",
                     xytext=LABOFF[r.element], fontsize=5.8, color=SEL)
axc.set_xlim(0, 1); axc.set_ylim(0, 1)
axc.set_xticks([0, 0.5, 1]); axc.set_yticks([0, 0.5, 1])
axc.set_xlabel("mCpG, sorted fibroblast", fontsize=6.3, labelpad=2)
axc.set_ylabel("mCpG, sorted cardiomyocyte", fontsize=6.3, labelpad=2)
set_frame(axc, "open"); panel_letter(axc, "c", dx=-0.22, dy=1.06)

# ---- d, e: benchmark; scE2G scores to FGFR4 and NSD1 --------------------
low = outer[2].subgridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.40)

axd = fig.add_subplot(low[0, 0])
yy = np.arange(len(BENCH))[::-1]
for y_, (lab, k, n, lo_, hi_, focal) in zip(yy, BENCH):
    col = SEL if focal else OTH
    axd.plot([lo_ * 100, hi_ * 100], [y_, y_], color=col, lw=1.1, zorder=3,
             solid_capstyle="round")
    axd.plot(k / n * 100, y_, marker="o", ms=4, color=col, lw=0, zorder=4)
axd.set_yticks(yy); axd.set_yticklabels([lab for lab, *_ in BENCH], fontsize=5.8)
axd.tick_params(axis="y", length=0, pad=2)
for t, (_, _, _, _, _, focal) in zip(axd.get_yticklabels(), BENCH):
    if focal:
        t.set_color(SEL)
axd.set_xlim(50, 100); axd.set_ylim(-0.7, len(BENCH) - 0.3)
axd.set_xlabel("correct target (%), 62 CHD elements", fontsize=6.3, labelpad=2)
set_frame(axd, "open"); axd.spines["left"].set_visible(False)
panel_letter(axd, "d", dx=-0.30, dy=1.06)

axe = fig.add_subplot(low[0, 1])
piv = ARCS.pivot_table(index="element", columns="target", values="score",
                       aggfunc="max").fillna(0.0)
for g in ("FGFR4", "NSD1"):
    if g not in piv.columns:
        piv[g] = 0.0
axe.plot([0, 1], [0, 1], color="#d9d9d9", lw=0.6, ls=(0, (3, 2)), zorder=1)
for i, (el, r) in enumerate(piv.sort_values("FGFR4").iterrows()):
    sel = el in set(K.loc[K.final, "element"])
    nsd = r["NSD1"] > r["FGFR4"]
    col = SEL if sel else (NSD if nsd else OTH)
    axe.plot(r["FGFR4"], r["NSD1"], marker="o", ms=4, color=col, lw=0,
             zorder=4 if sel else 3)
    # Labels alternate between two heights.
    dy = 6 if i % 2 == 0 else 15
    axe.annotate(el, (r["FGFR4"], r["NSD1"]), textcoords="offset points",
                 xytext=(0, dy), ha="center", fontsize=5.6, color=col)
axe.set_xlim(-0.13, 1.13); axe.set_ylim(-0.05, 1.22)
axe.set_xticks([0, 0.5, 1]); axe.set_yticks([0, 0.5, 1])
axe.set_xlabel("scE2G score to $\\it{FGFR4}$", fontsize=6.3, labelpad=2)
axe.set_ylabel("scE2G score to $\\it{NSD1}$", fontsize=6.3, labelpad=2)
set_frame(axe, "open"); panel_letter(axe, "e", dx=-0.24, dy=1.06)

# Methods: fgfr4_s1_selection.svg
# 1. Criteria panel: the seventeen elements are every ENCODE cCRE and heart DNase peak in the
#    200 kb around FGFR4. The four selection criteria are an enhancer-like cCRE call, heart DNase
#    accessibility, H3K4me1 above the median of the surrounding window, and a link to FGFR4 by at
#    least one enhancer-gene method. The two columns right of the rule are measured afterwards.
#    Blue elements are X5, E7 and E8.
# 2. H3K4me1 against H3K27ac: each as a multiple of the median of the surrounding window; values
#    below 0.05 are drawn at 0.05. The dashed line is equal signal.
# 3. Methylation: mean CpG methylation over each element, Loyfer 2023 atlas, donor-merged. The
#    dashed line is equal methylation in the two cell types.
# 4. Benchmark: element-to-gene rules scored against the 62-element truth set, with exact
#    binomial 95 % intervals.
# 5. scE2G scores: each element's best score to FGFR4 against its best score to NSD1; no link to
#    a gene is drawn as zero.
out = FIGURES / "fgfr4_s1_selection.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
