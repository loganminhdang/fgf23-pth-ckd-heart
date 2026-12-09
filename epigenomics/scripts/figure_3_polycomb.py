"""Draw the heart-failure multiome cohort at FGFR4: receptors, accessibility, differential expression, eGFR bands and histone marks.

Panels, in order: receptor detection by cell type; snATAC peak profiles at the
elements; heart failure against non-failing differential expression in ventricular
cardiomyocytes; FGFR4 transcript and element accessibility by eGFR band; H3K27ac and
H3K27me3 across 360 kb by cell type; the same marks per donor, with MYH7.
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
from matplotlib.colors import Normalize
from matplotlib.ticker import FixedLocator, FixedFormatter
from scipy import stats

from fgfr4lic import cohort
from fgfr4lic import locus as lc

apply_figure_style(sizes=(7, 6, 6))
VIR = plt.get_cmap("viridis")
CM_COL, OTHER = "#08519c", "#d94801"
AC_COL, ME3_COL = "#1b7837", "#762a83"
FOCUS = "#a50f15"
BIN = cohort.HISTONE_BIN

# ---- the committed tables ----------------------------------------------
_rna = pd.read_csv(DERIVED / "cohort_rna_receptors_by_celltype.tsv", sep="\t")
PCT = _rna.pivot(index="cell_type", columns="gene", values="pct_positive")
MEAN = _rna.pivot(index="cell_type", columns="gene", values="mean_log1p_cp10k")
MEANS = MEAN / MEAN.max(axis=0)
track = pd.read_csv(DERIVED / "cohort_atac_by_celltype.tsv", sep="\t",
                    index_col="cell_type")
genes = pd.read_csv(DERIVED / "gene_models.tsv", sep="\t")
DEG = pd.read_csv(DERIVED / "cohort_hf_deg_vcm.tsv", sep="\t", index_col=0)
BE = pd.read_csv(DERIVED / "cohort_rna_vcm_by_band.tsv", sep="\t")
PD_ = pd.read_csv(DERIVED / "cohort_rna_vcm_by_donor.tsv", sep="\t")
_atac = pd.read_csv(DERIVED / "cohort_atac_by_donor.tsv", sep="\t")
_h = pd.read_csv(DERIVED / "cohort_histone_by_celltype.tsv", sep="\t")
DONOR = pd.read_csv(DERIVED / "cohort_histone_by_donor.tsv", sep="\t")

#: Each element set is divided by that donor's total over all 32 peaks (library-size correction).
dn = _atac[_atac.cell_type == "vCM"].copy()
dn["band"] = [cohort.egfr_band(c, g) for c, g in zip(dn.condition, dn.eGFR)]
dn["enh"] = dn.FGFR4_E7_E8 / dn.all_32_peaks
dn = dn.dropna(subset=["band"]).copy()
dn["band3"] = np.where(dn.band == "non-failing", "non-failing",
                       np.where(dn.eGFR < 45, "<45",
                                np.where(dn.eGFR < 60, "45-59", ">=60")))

BCOL = {"non-failing": "#737373", ">=60": "#9ecae1", "45-59": "#fb6a4a",
        "<45": "#a50f15"}
BANDS = [b for b, _, _ in cohort.BANDS]
TICK = ["non-\nfailing", "≥ 60", "45–59", "< 45"]
RECEPTORS = cohort.RECEPTORS
ORDER = list(PCT["FGFR4"].sort_values(ascending=False).index)

CT = ["Fibroblast", "Pericyte", "SM", "Epicardial", "Adipocyte", "Endocardial",
      "Endothelial", "Neuronal", "Myeloid", "Lymphoid", "aCM", "vCM"]
PRETTY = {"vCM": "ventricular CM", "aCM": "atrial CM", "SM": "smooth muscle"}
IS_CM = {"vCM", "aCM"}
LO_H, HI_H = 176_970_000, 177_330_000       # both on 15-kb bin boundaries
GENES_H = [("ZNF346", 177_022_695, 177_067_985), ("FGFR4", 177_086_914, 177_098_144),
           ("NSD1", 177_133_772, 177_300_213)]
ELEMENTS_H = [("E7", 177_094_178, 177_095_382), ("E8", 177_098_065, 177_099_368)]
MIN_NUCLEI = 30

_h["bin"] = _h.locus + "|" + _h.chrom + "|" + _h.start.astype(str)
TR = {m: g.pivot(index="cell_type", columns="bin", values="signal")
      for m, g in _h.groupby("mark")}


def window(df, locus, lo, hi):
    cols = [c for c in df.columns if c.startswith(locus + "|")]
    s = np.array([int(c.split("|")[2]) for c in cols])
    keep = (s + BIN > lo) & (s < hi)
    o = np.argsort(s[keep])
    return [np.array(cols)[keep][i] for i in o], s[keep][o]


def dot_area(pct, lo=-2.3, hi=1.6, rmin=0.9, rmax=4.6):
    x = np.log10(np.clip(np.asarray(pct, float), 10 ** lo, None))
    return np.pi * (rmin + (rmax - rmin) * np.clip((x - lo) / (hi - lo), 0, 1)) ** 2


norm = Normalize(0, 1)
rng = np.random.default_rng(0)
fig = plt.figure(figsize=(7.2, 11.4))
outer = GridSpec(5, 1, figure=fig, height_ratios=[1.26, 2.12, 1.28, 2.95, 1.02],
                 hspace=0.44, left=0.138, right=0.975, top=0.970, bottom=0.046)

# ---- receptor dot plot ----------------------------------------------------
top = outer[0].subgridspec(1, 2, width_ratios=[1, 0.175], wspace=0.03)
axa = fig.add_subplot(top[0, 0])
for yi, g in enumerate(RECEPTORS):
    axa.scatter(np.arange(len(ORDER)), np.full(len(ORDER), len(RECEPTORS) - 1 - yi),
                s=dot_area(PCT.loc[ORDER, g].values), c=MEANS.loc[ORDER, g].values,
                cmap=VIR, norm=norm, edgecolors="#bdbdbd", linewidths=0.3, zorder=3)
axa.set_yticks(range(len(RECEPTORS)))
axa.set_yticklabels([f"$\\it{{{g}}}$" for g in RECEPTORS[::-1]], fontsize=6.5)
axa.set_xticks(np.arange(len(ORDER)))
axa.set_xticklabels([PRETTY.get(c, c) for c in ORDER], rotation=35, ha="right",
                    fontsize=6.5)
axa.set_xlim(-0.6, len(ORDER) - 0.4); axa.set_ylim(-0.6, len(RECEPTORS) - 0.4)
axa.set_axisbelow(True)
axa.grid(True, color="#f0f0f0", lw=0.5)
for s in axa.spines.values():
    s.set_linewidth(0.5); s.set_color("#bdbdbd"); s.set_visible(True)
axa.tick_params(length=0)
panel_letter(axa, "a", dx=-0.150, dy=1.03)

axl = fig.add_subplot(top[0, 1]); axl.axis("off"); axl.set_xlim(0, 1); axl.set_ylim(0, 1)
for i, p in enumerate([0.1, 1, 10, 40]):
    axl.scatter([0.14], [0.90 - i * 0.135], s=dot_area(p), c="#9e9e9e",
                edgecolors="#bdbdbd", linewidths=0.3, clip_on=False)
    axl.text(0.33, 0.90 - i * 0.135, f"{p:g}", va="center", fontsize=5.8)
axl.text(0.0, 0.99, "nuclei in group\npositive (%)", fontsize=5.8, va="bottom",
         linespacing=1.3)
pos = axl.get_position()
cax = fig.add_axes([pos.x0 + 0.028, pos.y0 + 0.012, 0.070, 0.0095])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=VIR), cax=cax,
                  orientation="horizontal", ticks=[0, 0.5, 1])
cb.set_label("mean expression,\nscaled within gene", fontsize=5.6, labelpad=1.5,
             linespacing=1.3)
cb.ax.tick_params(length=2, width=0.5, labelsize=5.2, pad=1)
cb.outline.set_linewidth(0.4)

# ---- snATAC peak profiles by cell type -----------------------------------
LO, HI, VMAX = 177_081_000, 177_105_000, 0.42
ELEM_B = [("X5", 177089080, 177089828), ("E7", 177094178, 177095382),
          ("E8", 177098065, 177099368)]
PEAK_BP = 300
rows = list(PCT["FGFR4"].sort_values(ascending=False).index)
cols = sorted([c for c in track.columns if c.startswith("FGFR4_")],
              key=lambda c: int(c.split("_")[1]))
starts = np.array([int(c.split("_")[1]) for c in cols])
keep = (starts + PEAK_BP > LO) & (starts < HI)
cols = [c for c, m in zip(cols, keep) if m]; starts = starts[keep]

sub = outer[1].subgridspec(len(rows) + 1, 2, hspace=0.0, wspace=0.012,
                           width_ratios=[0.058, 1],
                           height_ratios=[1] * len(rows) + [1.5])
for i, ct in enumerate(rows):
    axd_ = fig.add_subplot(sub[i, 0])
    axd_.scatter([0.5], [0.5], s=dot_area(PCT.loc[ct, "FGFR4"]),
                 c=[MEANS.loc[ct, "FGFR4"]], cmap=VIR, norm=norm,
                 edgecolors="#bdbdbd", linewidths=0.3, clip_on=False)
    axd_.set_xlim(0, 1); axd_.set_ylim(0, 1); axd_.set_xticks([]); axd_.set_yticks([])
    for s in axd_.spines.values():
        s.set_visible(False)
    axd_.text(-0.35, 0.5, PRETTY.get(ct, ct), transform=axd_.transAxes, ha="right",
              va="center", fontsize=6, color=CM_COL if ct in IS_CM else "#252525")
    if i == 0:
        axd_.text(0.5, 1.75, "RNA", transform=axd_.transAxes, ha="center",
                  va="bottom", fontsize=5.8, color="#525252")

    axt = fig.add_subplot(sub[i, 1])
    for _, a, b in ELEM_B:
        axt.axvspan(a / 1e3, b / 1e3, color=lc.HL, lw=0, zorder=0)
    xs, ys = [LO / 1e3], [0.0]
    for s_, v_ in zip(starts, track.loc[ct, cols].values.astype(float)):
        a_, b_ = s_ / 1e3, (s_ + PEAK_BP) / 1e3
        xs += [a_, a_, b_, b_]
        ys += [0.0, min(v_, VMAX), min(v_, VMAX), 0.0]
    xs.append(HI / 1e3); ys.append(0.0)
    axt.fill_between(xs, 0, ys, color=CM_COL if ct in IS_CM else OTHER, lw=0, zorder=3)
    axt.set_xlim(LO / 1e3, HI / 1e3); axt.set_ylim(0, VMAX * 1.08)
    axt.set_xticks([]); axt.set_yticks([])
    for s in axt.spines.values():
        s.set_visible(False)
    axt.axhline(0, color="#e5e5e5", lw=0.35)
    if i == 0:
        xb, w = LO / 1e3 + 0.24, 0.12
        axt.plot([xb, xb], [0, VMAX], color="#252525", lw=0.7, zorder=5)
        for yv in (0, VMAX):
            axt.plot([xb, xb + w], [yv, yv], color="#252525", lw=0.7, zorder=5)
        axt.text(xb + 2 * w, VMAX / 2, f"{VMAX:.2f}", ha="left", va="center",
                 fontsize=5.5, color="#252525")
        axt.text(0.5, 1.75, "snATAC", transform=axt.transAxes, ha="center",
                 va="bottom", fontsize=5.8, color="#525252")
        panel_letter(axt, "b", dx=-0.162, dy=1.75)

axg = fig.add_subplot(sub[len(rows), 1])
for _, a, b in ELEM_B:
    axg.axvspan(a / 1e3, b / 1e3, color=lc.HL, lw=0, zorder=0)
sel = genes[(genes.chrom == "chr5") & (genes.end > LO) & (genes.start < HI)]
for _, g in sel.iterrows():
    axg.plot([max(g.start, LO) / 1e3, min(g.end, HI) / 1e3], [0, 0],
             color="#252525", lw=0.8, solid_capstyle="butt", zorder=3)
    sizes = [int(x) for x in str(g.blockSizes).rstrip(",").split(",")]
    offs = [int(x) for x in str(g.chromStarts).rstrip(",").split(",")]
    for o_, s_ in zip(offs, sizes):
        es, ee = g.start + o_, g.start + o_ + s_
        if ee < LO or es > HI:
            continue
        axg.add_patch(plt.Rectangle((max(es, LO) / 1e3, -0.32),
                                    (min(ee, HI) - max(es, LO)) / 1e3, 0.64,
                                    facecolor="#252525", lw=0, zorder=4))
    for p in np.linspace(max(g.start, LO), min(g.end, HI), 9)[1:-1]:
        axg.plot(p / 1e3, 0, marker=">" if g.strand == "+" else "<", ms=2.2,
                 color="#969696", zorder=5)
    axg.text((max(g.start, LO) + min(g.end, HI)) / 2e3, 0.42, f"$\\it{{{g.gene}}}$",
             ha="center", va="bottom", fontsize=6.5, zorder=7,
             bbox=dict(fc="white", ec="none", pad=0.8))
for nm, a, b in ELEM_B:
    axg.text((a + b) / 2e3, -0.85, nm, ha="center", va="top", fontsize=6.5)
axg.set_xlim(LO / 1e3, HI / 1e3); axg.set_ylim(-2.6, 1.3); axg.set_yticks([])
for s in axg.spines.values():
    s.set_visible(False)
axg.spines["bottom"].set_visible(True); axg.spines["bottom"].set_linewidth(0.6)
axg.spines["bottom"].set_position(("data", -2.6))
axg.tick_params(axis="x", length=2.5, width=0.6, pad=2, labelsize=6)
axg.set_xlabel("chr5 (kb)", labelpad=1.5, fontsize=6.5)

# ---- differential expression, then eGFR bands ---------------------------
row3 = outer[2].subgridspec(1, 3, width_ratios=[1.34, 0.88, 0.80], wspace=0.54)

axc = fig.add_subplot(row3[0, 0])
d = DEG.dropna(subset=["log2FoldChange"])
axc.axvline(0, color="#969696", lw=0.6, zorder=1)
for g, r in d.iterrows():
    focal = g in ("FGFR4", "PTH1R", "KL")
    col = FOCUS if g == "FGFR4" else (CM_COL if focal else "#bdbdbd")
    axc.errorbar(r.log2FoldChange, r.baseMean, xerr=r.lfcSE, fmt="none",
                 ecolor=col, elinewidth=0.7, capsize=1.4, capthick=0.7, zorder=3)
    axc.plot(r.log2FoldChange, r.baseMean, marker="o", ms=4.4, lw=0, color=col,
             mfc=col if r.padj < 0.05 else "white", mew=0.9, zorder=4)
LABA = {"FGFR1": ("right", 1.00), "FGFR2": ("right", 1.00),
        "FGFR3": ("right", 1.00), "FGFR4": ("left", 1.00),
        "FGF23": ("above", 1.62), "KL": ("left", 1.00),
        "KLB": ("right", 1.00), "PTH1R": ("left", 1.00),
        "PTH2R": ("right", 1.00)}
for g, r in d.iterrows():
    side, fy = LABA[g]
    pad = r.lfcSE + 0.16
    dx = {"left": pad, "right": -pad, "above": 0.0}[side]
    axc.text(r.log2FoldChange + dx, r.baseMean * fy, f"$\\it{{{g}}}$",
             ha={"above": "center"}.get(side, side), va="center", fontsize=5.8,
             color=FOCUS if g == "FGFR4" else ("#252525" if r.padj < 0.05
                                               else "#737373"))
# Shaded strip: baseMean too low for a meaningful fold change.
axc.axhspan(0.4, 3.0, color="#f0f0f0", lw=0, zorder=0)
axc.set_yscale("log"); axc.set_ylim(0.4, 4000); axc.set_xlim(-1.7, 3.1)
axc.yaxis.set_major_locator(FixedLocator([1, 10, 100, 1000]))
axc.yaxis.set_major_formatter(FixedFormatter(["1", "10", "100", "1,000"]))
axc.yaxis.set_minor_locator(FixedLocator([]))
axc.set_xlabel("log$_2$ fold change, HF vs non-failing", fontsize=6.3, labelpad=2)
axc.set_ylabel("mean normalised count", fontsize=6.3, labelpad=2)
set_frame(axc, "open"); panel_letter(axc, "c", dx=-0.24, dy=1.05)

axd = fig.add_subplot(row3[0, 1])
for xi, b in enumerate(BANDS):
    row = BE[(BE.band == b) & (BE.gene == "FGFR4")].iloc[0]
    axd.bar(xi, row.pct, width=0.62, color=BCOL[b], lw=0, zorder=2)
    axd.plot([xi, xi], [row.lo, row.hi], color="#252525", lw=0.8, zorder=4)
    p = PD_[PD_.band == b]
    axd.scatter(xi + rng.uniform(-0.16, 0.16, len(p)), p["FGFR4"], s=5,
                color="#252525", lw=0, alpha=0.55, zorder=5)
    axd.text(xi, 0.985, f"{row.k:.0f}/{row.n:.0f}",
             transform=axd.get_xaxis_transform(), ha="center", va="top",
             fontsize=4.9, color=FOCUS if b == "<45" else "#525252")
axd.set_ylabel("$\\it{FGFR4}$ transcript\n(% of vCM nuclei)", fontsize=6.3,
               labelpad=2, linespacing=1.25)
axd.set_ylim(0, 0.62)
axd.set_xticks(range(4)); axd.set_xticklabels(TICK, fontsize=5.8)
axd.tick_params(axis="x", length=0, pad=2); axd.set_xlim(-0.65, 3.65)
axd.set_xlabel("eGFR", fontsize=6.3, labelpad=1)
set_frame(axd, "open"); panel_letter(axd, "d", dx=-0.30, dy=1.05)

axe = fig.add_subplot(row3[0, 2])
ref = dn.loc[dn.band3 == "non-failing", "enh"].median()
for xi, b in enumerate(BANDS):
    y = (dn.loc[dn.band3 == b, "enh"] / ref).dropna().values
    axe.scatter(xi + rng.uniform(-0.16, 0.16, len(y)), y, s=8, lw=0,
                color=BCOL[b], zorder=3)
    axe.plot([xi - 0.32, xi + 0.32], [np.median(y)] * 2, color="#252525", lw=1.0,
             zorder=4)
axe.axhline(1.0, color="#969696", lw=0.6, ls=(0, (3, 2)), zorder=1)
g3 = [dn.loc[dn.band3 == b, "enh"].dropna() for b in BANDS[1:]]
axe.text(0.02, 0.96, f"$P$ = {stats.kruskal(*g3).pvalue:.2f}",
         transform=axe.transAxes, ha="left", va="top", fontsize=5.8, color="#525252")
axe.set_ylabel("$\\it{FGFR4}$ E7 + E8\n(÷ all 32 peaks,\n÷ non-failing median)",
               fontsize=6.0, labelpad=2, linespacing=1.25)
axe.set_ylim(0.45, 2.15)
axe.set_xticks(range(4)); axe.set_xticklabels(TICK, fontsize=5.8)
axe.tick_params(axis="x", length=0, pad=2); axe.set_xlim(-0.65, 3.65)
axe.set_xlabel("eGFR", fontsize=6.3, labelpad=1)
set_frame(axe, "open"); panel_letter(axe, "e", dx=-0.34, dy=1.05)

# ---- H3K27ac and H3K27me3 over the same window --------------------------
row4 = outer[3].subgridspec(len(CT) + 1, 2, hspace=0.0, wspace=0.075,
                            height_ratios=[1] * len(CT) + [1.6])
for k, mark in enumerate(("H3K27ac", "H3K27me3")):
    t = TR[mark]
    hcols, hstarts = window(t, "FGFR4", LO_H, HI_H)
    vmax = float(np.nanmax(t.loc[CT, hcols].values)) * 1.04
    col = AC_COL if mark == "H3K27ac" else ME3_COL
    for i, ct in enumerate(CT):
        ax = fig.add_subplot(row4[i, k])
        for _, a, b in ELEMENTS_H:
            ax.axvspan(a / 1e3, b / 1e3, color=lc.HL, lw=0, zorder=0)
        v = t.loc[ct, hcols].values.astype(float)
        edges = np.append(hstarts, hstarts[-1] + BIN) / 1e3
        ax.stairs(np.clip(v, 0, vmax), edges, fill=True, lw=0, zorder=3,
                  color=CM_COL if ct in IS_CM else col)
        ax.set_xlim(LO_H / 1e3, HI_H / 1e3); ax.set_ylim(-vmax * 0.02, vmax)
        ax.set_xticks([]); ax.set_yticks([])
        for s_ in ax.spines.values():
            s_.set_visible(False)
        ax.axhline(0, color="#e5e5e5", lw=0.35)
        if k == 0:
            ax.text(-0.012, 0.40, PRETTY.get(ct, ct), transform=ax.transAxes,
                    ha="right", va="center", fontsize=6,
                    color=CM_COL if ct in IS_CM else "#252525")
        if i == 0:
            xb = LO_H / 1e3 + (HI_H - LO_H) / 1e3 * 0.012
            w = (HI_H - LO_H) / 1e3 * 0.007
            ax.plot([xb, xb], [0, vmax], color="#252525", lw=0.7, zorder=5)
            for yv in (0, vmax):
                ax.plot([xb, xb + w], [yv, yv], color="#252525", lw=0.7, zorder=5)
            ax.text(xb + 2 * w, vmax / 2, f"{vmax:.2f}", ha="left", va="center",
                    fontsize=5.5, color="#252525")
            ax.text(0.5, 1.55, mark, transform=ax.transAxes, ha="center",
                    va="bottom", fontsize=7.5, color=col)
            panel_letter(ax, "fg"[k], dx=-0.155 if k == 0 else -0.055, dy=1.55)

    axgh = fig.add_subplot(row4[len(CT), k])
    for _, a, b in ELEMENTS_H:
        axgh.axvspan(a / 1e3, b / 1e3, color=lc.HL, lw=0, zorder=0)
    for name, gs_, ge_ in GENES_H:
        axgh.plot([max(gs_, LO_H) / 1e3, min(ge_, HI_H) / 1e3], [0, 0],
                  color="#252525", lw=2.2, solid_capstyle="butt", zorder=3)
        axgh.text((max(gs_, LO_H) + min(ge_, HI_H)) / 2e3, 0.45,
                  f"$\\it{{{name}}}$", ha="center", va="bottom", fontsize=6.2,
                  zorder=7, bbox=dict(fc="white", ec="none", pad=0.6))
    axgh.text(177_096.5, -1.05, "E7 E8", ha="center", va="top", fontsize=6,
              color="#525252")
    axgh.set_xlim(LO_H / 1e3, HI_H / 1e3); axgh.set_ylim(-2.6, 1.4)
    axgh.set_yticks([])
    for s_ in axgh.spines.values():
        s_.set_visible(False)
    axgh.spines["bottom"].set_visible(True)
    axgh.spines["bottom"].set_linewidth(0.6)
    axgh.spines["bottom"].set_position(("data", -2.6))
    axgh.tick_params(axis="x", length=2.5, width=0.6, pad=2, labelsize=6)
    axgh.set_xlabel("chr5 (kb)", labelpad=1.5, fontsize=6.5)

# ---- the same marks per donor, with MYH7 ---------------------------------
axh = fig.add_subplot(outer[4])
groups = [("H3K27ac", "FGFR4"), ("H3K27me3", "FGFR4"),
          ("H3K27ac", "MYH7"), ("H3K27me3", "MYH7")]
for gi, (mark, gene) in enumerate(groups):
    sel_ = DONOR[(DONOR["mark"] == mark)
                 & DONOR.cell_type.isin(["Fibroblast", "vCM"])
                 & (DONOR.n_nuclei >= MIN_NUCLEI)]
    per = sel_.pivot(index="donor", columns="cell_type", values=gene).dropna()
    for xi, ct in enumerate(("Fibroblast", "vCM")):
        x = gi * 2.7 + xi
        yv = per[ct].values
        axh.scatter(x + rng.uniform(-0.14, 0.14, len(yv)), yv, s=5, lw=0,
                    color=CM_COL if ct == "vCM" else "#969696", zorder=3)
        axh.plot([x - 0.3, x + 0.3], [np.median(yv)] * 2, color="#252525", lw=1.0,
                 zorder=4)
    p = stats.wilcoxon(per["vCM"], per["Fibroblast"]).pvalue
    m, e = f"{p:.0e}".split("e")
    axh.text(gi * 2.7 + 0.5, 0.985, f"$P$ = {m} × 10$^{{{int(e)}}}$",
             transform=axh.get_xaxis_transform(), ha="center", va="top",
             fontsize=5.4, color="#525252")
    axh.text(gi * 2.7 + 0.5, -0.20, f"$\\it{{{gene}}}$\n{mark}",
             transform=axh.get_xaxis_transform(), ha="center", va="top",
             fontsize=6.2, linespacing=1.3,
             color=AC_COL if mark == "H3K27ac" else ME3_COL)
axh.set_yscale("log"); axh.set_ylim(0.01, 6)
axh.set_xticks([gi * 2.7 + xi for gi in range(4) for xi in range(2)])
axh.set_xticklabels(["fibro.", "vCM"] * 4, fontsize=5.6)
axh.tick_params(axis="x", length=0, pad=2)
axh.set_xlim(-0.7, 3 * 2.7 + 1.7)
axh.set_ylabel("signal per 10$^4$ fragments\n(one point per donor)", fontsize=6.3,
               labelpad=2, linespacing=1.25)
set_frame(axh, "open"); panel_letter(axh, "h", dx=-0.090, dy=1.04)

# Methods: fgfr4_fig3_polycomb.svg
# 1. Dot plot: Paired-Tag RNA of Zenodo 15232790, 131,297 nuclei, each with a histone
#    readout. Dot area is the percentage of nuclei of that cell type with at least one
#    transcript (log scale); colour is the mean of log(1 + counts per 10,000) over all
#    nuclei of the type, scaled within each gene. Cell types are ordered by FGFR4
#    detection; labels are the study's own.
# 2. snATAC: raw matrices of the same record, 527,268 nuclei, 40 donors; per-nucleus
#    counts divided by that nucleus' total fragments, multiplied by 10,000 and averaged
#    within a cell type. The record deposits a peak-by-cell count matrix over fixed
#    300-bp peaks and no fragment files, so each peak is drawn flat-topped at its
#    called width and the sequence between peaks as zero. Every row runs 0 to 0.42 per
#    10,000 fragments. X5 has no called peak in this atlas in any cardiac cell type.
# 3. Differential expression: Table S15 of the same record, DESeq2 for heart failure
#    against non-failing within ventricular cardiomyocytes. Horizontal bars are the
#    standard error of the log2 fold change; filled markers are padj below 0.05. The y
#    axis is the DESeq2 baseMean.
# 4. eGFR bands, transcript: donors banded on the eGFR in Table S1 of the record, with
#    the non-failing donors of the atlas as reference. Bars are the percentage of
#    ventricular-cardiomyocyte nuclei with a detected transcript, pooled within a band;
#    the vertical line is its 95 % Wilson interval; figures above are positive nuclei
#    over nuclei tested; small dots are individual donors.
# 5. eGFR bands, accessibility: per donor, E7 + E8 divided by that donor's signal across
#    all 32 peaks, then by the non-failing median. Bars are medians; P is a
#    Kruskal-Wallis test across the three heart-failure bands. Paired-Tag and snATAC were
#    run on separate aliquots of the same donors.
# 6. Histone marks: Paired-Tag data of the same record, 67,462 nuclei for H3K27ac and
#    62,138 for H3K27me3, in the deposited 15-kb bins. Each nucleus' count in a bin is
#    divided by that nucleus' fragment total and multiplied by 10,000, then averaged
#    within a cell type. Each mark has one scale across its twelve rows, drawn as a
#    bracket on the top row; the two scales are not comparable.
# 7. Per donor: one point per donor with at least 30 nuclei of both types; the two bins
#    spanning each gene are summed before normalising. Bars are medians; P is a
#    two-sided Wilcoxon signed-rank test on the paired donors.
out = FIGURES / "fgfr4_fig3_polycomb.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
