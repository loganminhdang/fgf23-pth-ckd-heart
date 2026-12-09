"""Draw H3K27ac and H3K27me3 across 360 kb at FGFR4 by cell type, and per donor with MYH7.

Data are the Paired-Tag histone matrices of Zenodo 15232790, counted in fixed
15-kb bins, so the tracks resolve the locus, not individual elements.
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
from scipy import stats

from fgfr4lic import cohort

apply_figure_style(sizes=(7, 6, 6))
CM_COL, OTHER = "#08519c", "#d94801"
AC_COL, ME3_COL = "#1b7837", "#762a83"
BIN = cohort.HISTONE_BIN
LO, HI = 176_970_000, 177_330_000           # both on 15-kb bin boundaries

CT = ["Fibroblast", "Pericyte", "SM", "Epicardial", "Adipocyte", "Endocardial",
      "Endothelial", "Neuronal", "Myeloid", "Lymphoid", "aCM", "vCM"]
PRETTY = {"vCM": "ventricular CM", "aCM": "atrial CM", "SM": "smooth muscle"}
IS_CM = {"vCM", "aCM"}
GENES = [("ZNF346", 177_022_695, 177_067_985, "+"),
         ("FGFR4", 177_086_914, 177_098_144, "+"),
         ("NSD1", 177_133_772, 177_300_213, "+")]
ELEMENTS = [("E7", 177_094_178, 177_095_382), ("E8", 177_098_065, 177_099_368)]
MIN_NUCLEI = 30

_h = pd.read_csv(DERIVED / "cohort_histone_by_celltype.tsv", sep="\t")
_h["bin"] = _h.locus + "|" + _h.chrom + "|" + _h.start.astype(str)
TR = {m: g.pivot(index="cell_type", columns="bin", values="signal")
      for m, g in _h.groupby("mark")}
DONOR = pd.read_csv(DERIVED / "cohort_histone_by_donor.tsv", sep="\t")


def window(df, locus, lo, hi):
    """Columns of one locus window, in coordinate order."""
    cols = [c for c in df.columns if c.startswith(locus + "|")]
    s = np.array([int(c.split("|")[2]) for c in cols])
    keep = (s + BIN > lo) & (s < hi)
    o = np.argsort(s[keep])
    return [np.array(cols)[keep][i] for i in o], s[keep][o]

fig = plt.figure(figsize=(7.2, 6.9))
outer = GridSpec(2, 1, figure=fig, height_ratios=[2.55, 1.0], hspace=0.40,
                 left=0.145, right=0.985, top=0.945, bottom=0.075)

# ---- the two marks over the same window ---------------------------------
top = outer[0].subgridspec(len(CT) + 1, 2, hspace=0.0, wspace=0.075,
                           height_ratios=[1] * len(CT) + [1.6])
for k, mark in enumerate(("H3K27ac", "H3K27me3")):
    t = TR[mark]
    cols, starts = window(t, "FGFR4", LO, HI)
    vmax = float(np.nanmax(t.loc[CT, cols].values)) * 1.04
    col = AC_COL if mark == "H3K27ac" else ME3_COL
    for i, ct in enumerate(CT):
        ax = fig.add_subplot(top[i, k])
        for _, a, b in ELEMENTS:
            ax.axvspan(a / 1e3, b / 1e3, color="#fcdd8f", lw=0, zorder=0)
        v = t.loc[ct, cols].values.astype(float)
        edges = np.append(starts, starts[-1] + BIN) / 1e3
        ax.stairs(np.clip(v, 0, vmax), edges, fill=True, lw=0, zorder=3,
                  color=CM_COL if ct in IS_CM else col)
        ax.set_xlim(LO / 1e3, HI / 1e3); ax.set_ylim(-vmax * 0.02, vmax)
        ax.set_xticks([]); ax.set_yticks([])
        for s_ in ax.spines.values():
            s_.set_visible(False)
        ax.axhline(0, color="#e5e5e5", lw=0.35)
        if k == 0:
            ax.text(-0.012, 0.40, PRETTY.get(ct, ct), transform=ax.transAxes,
                    ha="right", va="center", fontsize=6,
                    color=CM_COL if ct in IS_CM else "#252525")
        if i == 0:
            xb = LO / 1e3 + (HI - LO) / 1e3 * 0.012
            w = (HI - LO) / 1e3 * 0.007
            ax.plot([xb, xb], [0, vmax], color="#252525", lw=0.7, zorder=5)
            for yv in (0, vmax):
                ax.plot([xb, xb + w], [yv, yv], color="#252525", lw=0.7, zorder=5)
            ax.text(xb + 2 * w, vmax / 2, f"{vmax:.2f}", ha="left", va="center",
                    fontsize=5.5, color="#252525")
            ax.text(0.5, 1.55, mark, transform=ax.transAxes, ha="center",
                    va="bottom", fontsize=7.5, color=col)
            panel_letter(ax, "ab"[k], dx=-0.155 if k == 0 else -0.055, dy=1.55)

    axg = fig.add_subplot(top[len(CT), k])
    for _, a, b in ELEMENTS:
        axg.axvspan(a / 1e3, b / 1e3, color="#fcdd8f", lw=0, zorder=0)
    for name, gs_, ge_, strand in GENES:
        axg.plot([max(gs_, LO) / 1e3, min(ge_, HI) / 1e3], [0, 0], color="#252525",
                 lw=2.2, solid_capstyle="butt", zorder=3)
        axg.text((max(gs_, LO) + min(ge_, HI)) / 2e3, 0.45, f"$\\it{{{name}}}$",
                 ha="center", va="bottom", fontsize=6.2, zorder=7,
                 bbox=dict(fc="white", ec="none", pad=0.6))
    axg.text(177_096.5, -1.05, "E7 E8", ha="center", va="top", fontsize=6,
             color="#525252")
    axg.set_xlim(LO / 1e3, HI / 1e3); axg.set_ylim(-2.6, 1.4); axg.set_yticks([])
    for s_ in axg.spines.values():
        s_.set_visible(False)
    axg.spines["bottom"].set_visible(True); axg.spines["bottom"].set_linewidth(0.6)
    axg.spines["bottom"].set_position(("data", -2.6))
    axg.tick_params(axis="x", length=2.5, width=0.6, pad=2, labelsize=6)
    axg.set_xlabel("chr5 (kb)", labelpad=1.5, fontsize=6.5)

# ---- the same marks per donor, with MYH7 --------------------------------
axc = fig.add_subplot(outer[1])
groups = [("H3K27ac", "FGFR4"), ("H3K27me3", "FGFR4"),
          ("H3K27ac", "MYH7"), ("H3K27me3", "MYH7")]
rng = np.random.default_rng(0)
for gi, (mark, gene) in enumerate(groups):
    sel = DONOR[(DONOR["mark"] == mark)
                & DONOR.cell_type.isin(["Fibroblast", "vCM"])
                & (DONOR.n_nuclei >= MIN_NUCLEI)]
    per = sel.pivot(index="donor", columns="cell_type", values=gene).dropna()
    for xi, ct in enumerate(("Fibroblast", "vCM")):
        x = gi * 2.7 + xi
        y = per[ct].values
        axc.scatter(x + rng.uniform(-0.14, 0.14, len(y)), y, s=5, lw=0,
                    color=CM_COL if ct == "vCM" else "#969696", zorder=3)
        axc.plot([x - 0.3, x + 0.3], [np.median(y)] * 2, color="#252525", lw=1.0,
                 zorder=4)
    p = stats.wilcoxon(per["vCM"], per["Fibroblast"]).pvalue
    m, e = f"{p:.0e}".split("e")
    axc.text(gi * 2.7 + 0.5, 0.985, f"$P$ = {m} × 10$^{{{int(e)}}}$",
             transform=axc.get_xaxis_transform(), ha="center", va="top",
             fontsize=5.4, color="#525252")
    axc.text(gi * 2.7 + 0.5, -0.17, f"$\\it{{{gene}}}$\n{mark}",
             transform=axc.get_xaxis_transform(), ha="center", va="top",
             fontsize=6.2, linespacing=1.3,
             color=AC_COL if mark == "H3K27ac" else ME3_COL)
axc.set_yscale("log"); axc.set_ylim(0.01, 6)
axc.set_xticks([gi * 2.7 + xi for gi in range(4) for xi in range(2)])
axc.set_xticklabels(["fibro.", "vCM"] * 4, fontsize=5.6)
axc.tick_params(axis="x", length=0, pad=2)
axc.set_xlim(-0.7, 3 * 2.7 + 1.7)
axc.set_ylabel("signal per 10$^4$ fragments\n(one point per donor)", fontsize=6.3,
               labelpad=2)
set_frame(axc, "open"); panel_letter(axc, "c", dx=-0.095, dy=1.04)

# Methods: fgfr4_polycomb.svg
# 1. Cell-type tracks: single-cell Paired-Tag histone data from Zenodo 15232790, 67,462
#    nuclei for H3K27ac and 62,138 for H3K27me3, in the deposited 15-kb bins. Each
#    nucleus' count in a bin is divided by that nucleus' fragment total and multiplied
#    by 10,000, then averaged within a cell type. Cell-type labels are the study's.
# 2. Each mark has one scale across its twelve rows, drawn as a bracket on the top row;
#    the two scales are not comparable.
# 3. The bands mark E7 and E8, which fall in one bin together with the FGFR4 gene body.
# 4. Per donor: one point per donor with at least 30 nuclei of both types; the two bins
#    spanning each gene are summed before normalising. Bars are medians; P is a
#    two-sided Wilcoxon signed-rank test on the paired donors.
out = FIGURES / "fgfr4_polycomb.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
