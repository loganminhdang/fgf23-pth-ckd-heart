"""The PTH1R locus in adult heart, and PTH1R expression and accessibility by eGFR band.

a  ENCODE tracks, methylation in four sorted cell types, heart Hi-C contact domains.
b  The same window by cell type.
c  Correlation of each peak's accessibility with gene detection.
d  PTH1R transcript across the eGFR bands.
e  PTH1R element accessibility across the same bands.

Enhancer-gene links are not drawn: both predictors anchor on the annotated start
site, which is at background on every mark in heart.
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
from scipy import stats

from fgfr4lic import cohort
from fgfr4lic import locus as lc

apply_figure_style(sizes=(7, 6, 6))
VIR = plt.get_cmap("viridis")
CM_COL, OTHER = "#08519c", "#d94801"
SM_COL, EC_COL, FB_COL = "#1b7837", "#9e9ac8", "#9e9ac8"
#: Spans MYL3 and PTH1R.
WINDOW = (46_855_000, 46_910_000)

#: The marked region: accessible, unmethylated in all sorted populations, and the top correlations with PTH1R detection.
ELEM_A = {"CRE+15": (46_892_300, 46_893_800)}

_rna = pd.read_csv(DERIVED / "cohort_rna_receptors_by_celltype.tsv", sep="\t")
PCT = _rna.pivot(index="cell_type", columns="gene", values="pct_positive")
MEAN = _rna.pivot(index="cell_type", columns="gene", values="mean_log1p_cp10k")
MEANS = MEAN / MEAN.max(axis=0)
track = pd.read_csv(DERIVED / "cohort_atac_by_celltype.tsv", sep="\t",
                    index_col="cell_type")
genes = pd.read_csv(DERIVED / "gene_models.tsv", sep="\t")
GP = genes[genes.locus == "PTH1R"]
BE = pd.read_csv(DERIVED / "cohort_rna_vcm_by_band.tsv", sep="\t")
PD_ = pd.read_csv(DERIVED / "cohort_rna_vcm_by_donor.tsv", sep="\t")
_atac = pd.read_csv(DERIVED / "cohort_atac_by_donor.tsv", sep="\t")
COR = pd.read_csv(DERIVED / "peak_expression_correlation.tsv", sep="\t")
COR = COR[COR.locus == "PTH1R"].sort_values("start")
#: Peaks inside the drawn window only.
COR = COR[COR.start.between(*WINDOW)]
DOM = pd.read_csv(DERIVED / "heart_contact_domains.tsv", sep="\t")
DOM = DOM[DOM.locus == "PTH1R"].sort_values("start")

TRP = np.load(f"{DERIVED}/tracks_pth1r.npz", allow_pickle=True)
#: Range covered by the signal arrays.
TRP_SPAN = (int(TRP["start"]), int(TRP["end"]))
ML = np.load(f"{DERIVED}/methylation_sorted.npz", allow_pickle=True)

dn = _atac[_atac.cell_type == "vCM"].copy()
dn["band"] = [cohort.egfr_band(c, g) for c, g in zip(dn.condition, dn.eGFR)]
dn["pth"] = dn.PTH1R_elements / dn.all_32_peaks
dn = dn.dropna(subset=["band"]).copy()
dn["band3"] = np.where(dn.band == "non-failing", "non-failing",
                       np.where(dn.eGFR < 45, "<45",
                                np.where(dn.eGFR < 60, "45-59", ">=60")))

BCOL = {"non-failing": "#737373", ">=60": "#9ecae1", "45-59": "#fb6a4a",
        "<45": "#a50f15"}
BANDS = [b for b, _, _ in cohort.BANDS]
TICK = ["non-\nfailing", "≥ 60", "45–59", "< 45"]
PRETTY = {"vCM": "ventricular CM", "aCM": "atrial CM", "SM": "smooth muscle"}
IS_CM = {"vCM", "aCM"}
norm = Normalize(0, 1)
rng = np.random.default_rng(0)


def dot_area(pct, lo=-2.3, hi=1.6, rmin=0.9, rmax=4.6):
    x = np.log10(np.clip(np.asarray(pct, float), 10 ** lo, None))
    return np.pi * (rmin + (rmax - rmin) * np.clip((x - lo) / (hi - lo), 0, 1)) ** 2


fig = plt.figure(figsize=(7.2, 11.0))
outer = GridSpec(4, 1, figure=fig, height_ratios=[4.05, 1.72, 1.06, 1.06],
                 hspace=0.44, left=0.148, right=0.975, top=0.974, bottom=0.048)

# ---- a: the locus in adult heart ----------------------------------------
row_a = outer[0].subgridspec(1, 2, width_ratios=[0.165, 1.0], wspace=0.0)
SIG = [("DNase  left ventricle", "DNase", "#4292c6"),
       ("ATAC   left ventricle", "ATAC", "#238b45"),
       ("H3K4me3  left ventricle", "H3K4me3", "#d94801"),
       ("H3K27ac  left ventricle", "H3K27ac", "#1b7837"),
       ("H3K4me1  left ventricle", "H3K4me1", "#fd8d3c"),
       ("H3K27me3  left ventricle", "H3K27me3", "#762a83")]
panel_a = [{"kind": "signal", "label": lab, "colour": col, "own_scale": True,
            "y": lc.load_signal(TRP, name)} for name, lab, col in SIG]
#: Smooth muscle is the second-highest PTH1R expresser in the cohort (8.3 %).
for key, lab, col in [("PTH1R|Cardiomyocyte", "cardiomyocyte", CM_COL),
                      ("PTH1R|Heart fibroblast", "heart fibroblast", FB_COL),
                      ("PTH1R|Smooth muscle", "smooth muscle", SM_COL)]:
    panel_a.append({"kind": "meth", "label": lab, "colour": col,
                    "pos": ML[f"{key}|pos"], "val": ML[f"{key}|val"]})
panel_a += [
    {"kind": "tads", "tads": DOM,
     "label": f"heart contact domains\n{len(DOM)} calls, intact Hi-C"},
    {"kind": "genes"},
]
axa = lc.draw_stack(fig, row_a[0, 1], panel_a, WINDOW, GP, elements=ELEM_A,
                    fontsize=6.0, xlabel="chr3 position, GRCh38 (Mb)",
                    signal_span=TRP_SPAN)
_pa = row_a[0, 1].get_position(fig)
fig.text(_pa.x0 - 0.058, _pa.y1 + 0.003, "a", fontsize=9, fontweight="bold",
         ha="left", va="bottom")
fig.add_subplot(row_a[0, 0]).axis("off")

# ---- b: the same window at cell-type resolution -------------------------
# PTH1R's gene, from its start site to just past its end.
LO, HI, VMAX = 46_877_000, 46_901_000, 0.42
PEAK_BP = 300
rows = list(PCT["PTH1R"].sort_values(ascending=False).index)
cols = sorted([c for c in track.columns if c.startswith("PTH1R_")],
              key=lambda c: int(c.split("_")[1]))
starts = np.array([int(c.split("_")[1]) for c in cols])
keep = (starts + PEAK_BP > LO) & (starts < HI)
cols = [c for c, m in zip(cols, keep) if m]; starts = starts[keep]

sub = outer[1].subgridspec(len(rows) + 1, 2, hspace=0.0, wspace=0.012,
                           width_ratios=[0.058, 1],
                           height_ratios=[1] * len(rows) + [1.5])
for i, ct in enumerate(rows):
    axd_ = fig.add_subplot(sub[i, 0])
    axd_.scatter([0.5], [0.5], s=dot_area(PCT.loc[ct, "PTH1R"]),
                 c=[MEANS.loc[ct, "PTH1R"]], cmap=VIR, norm=norm,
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
    for _a, _b in ELEM_A.values():
        axt.axvspan(_a / 1e3, _b / 1e3, color=lc.HL, lw=0, zorder=0)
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
for _a, _b in ELEM_A.values():
    axg.axvspan(_a / 1e3, _b / 1e3, color=lc.HL, lw=0, zorder=0)
sel = genes[(genes.chrom == "chr3") & (genes.end > LO) & (genes.start < HI)]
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
for _nm, (_a, _b) in ELEM_A.items():
    axg.text((_a + _b) / 2e3, -0.85, _nm, ha="center", va="top", fontsize=6.2)
axg.set_xlim(LO / 1e3, HI / 1e3); axg.set_ylim(-2.6, 1.3); axg.set_yticks([])
for s in axg.spines.values():
    s.set_visible(False)
axg.spines["bottom"].set_visible(True); axg.spines["bottom"].set_linewidth(0.6)
axg.spines["bottom"].set_position(("data", -2.6))
axg.tick_params(axis="x", length=2.5, width=0.6, pad=2, labelsize=6)
axg.set_xlabel("chr3 (kb)", labelpad=1.5, fontsize=6.5)

# ---- c: what each peak co-varies with -----------------------------------
axc = fig.add_subplot(outer[2])
x = COR.start.values / 1e3
sig = COR.p.values < 0.01
axc.axhline(0, color="#969696", lw=0.6, zorder=1)
for _nm, (_a, _b) in ELEM_A.items():
    axc.axvspan(_a / 1e3, _b / 1e3, color=lc.HL, lw=0, zorder=0)
axc.vlines(x, 0, COR.rho.values, color=np.where(sig, "#b2182b", "#bdbdbd"), lw=1.0,
           zorder=3)
axc.scatter(x, COR.rho.values, s=np.where(sig, 14, 7),
            c=np.where(sig, "#b2182b", "#bdbdbd"), lw=0, zorder=4)
# Labels alternate height.
for j, (_, r) in enumerate(COR[COR.p < 0.01].iterrows()):
    axc.annotate(f"{r.rho:.2f}", (r.start / 1e3, r.rho), textcoords="offset points",
                 xytext=(0, 4 if j % 2 == 0 else 12), ha="center", fontsize=5.2,
                 color="#b2182b")
axc.set_xlim(WINDOW[0] / 1e3, WINDOW[1] / 1e3); axc.set_ylim(-0.45, 1.12)
axc.set_ylabel("Spearman ρ, peak accessibility\nvs $\\it{PTH1R}$ detection"
               "\nacross 12 cell types", fontsize=6.0, labelpad=2,
               linespacing=1.25)
axc.set_xlabel("chr3 (kb)", fontsize=6.3, labelpad=2)
axc.tick_params(axis="x", length=2.5, width=0.6, pad=2, labelsize=6)
set_frame(axc, "open"); panel_letter(axc, "c", dx=-0.165, dy=1.06)

# ---- d, e: renal function -----------------------------------------------
bot = outer[3].subgridspec(1, 3, width_ratios=[0.82, 0.82, 1.1], wspace=0.46)

axd = fig.add_subplot(bot[0, 0])
for xi, b in enumerate(BANDS):
    row = BE[(BE.band == b) & (BE.gene == "PTH1R")].iloc[0]
    axd.bar(xi, row.pct, width=0.62, color=BCOL[b], lw=0, zorder=2)
    axd.plot([xi, xi], [row.lo, row.hi], color="#252525", lw=0.8, zorder=4)
    p = PD_[PD_.band == b]
    axd.scatter(xi + rng.uniform(-0.16, 0.16, len(p)), p["PTH1R"], s=5,
                color="#252525", lw=0, alpha=0.55, zorder=5)
axd.set_ylabel("$\\it{PTH1R}$ transcript\n(% of vCM nuclei)", fontsize=6.3,
               labelpad=2, linespacing=1.25)
axd.set_ylim(0, 3.6)
axd.set_xticks(range(4)); axd.set_xticklabels(TICK, fontsize=5.8)
axd.tick_params(axis="x", length=0, pad=2); axd.set_xlim(-0.65, 3.65)
axd.set_xlabel("eGFR", fontsize=6.3, labelpad=1)
set_frame(axd, "open"); panel_letter(axd, "d", dx=-0.30, dy=1.06)

axe = fig.add_subplot(bot[0, 1])
ref = dn.loc[dn.band3 == "non-failing", "pth"].median()
for xi, b in enumerate(BANDS):
    y = (dn.loc[dn.band3 == b, "pth"] / ref).dropna().values
    axe.scatter(xi + rng.uniform(-0.16, 0.16, len(y)), y, s=8, lw=0,
                color=BCOL[b], zorder=3)
    axe.plot([xi - 0.32, xi + 0.32], [np.median(y)] * 2, color="#252525", lw=1.0,
             zorder=4)
axe.axhline(1.0, color="#969696", lw=0.6, ls=(0, (3, 2)), zorder=1)
g3 = [dn.loc[dn.band3 == b, "pth"].dropna() for b in BANDS[1:]]
axe.text(0.02, 0.96, f"$P$ = {stats.kruskal(*g3).pvalue:.2f}",
         transform=axe.transAxes, ha="left", va="top", fontsize=5.8, color="#525252")
axe.set_ylabel("$\\it{PTH1R}$ elements\n(÷ all 32 peaks,\n÷ non-failing median)",
               fontsize=6.0, labelpad=2, linespacing=1.25)
axe.set_ylim(0.45, 2.15)
axe.set_xticks(range(4)); axe.set_xticklabels(TICK, fontsize=5.8)
axe.tick_params(axis="x", length=0, pad=2); axe.set_xlim(-0.65, 3.65)
axe.set_xlabel("eGFR", fontsize=6.3, labelpad=1)
set_frame(axe, "open"); panel_letter(axe, "e", dx=-0.34, dy=1.06)

axz = fig.add_subplot(bot[0, 2]); axz.axis("off")

# Methods: fgfr4_s2_pth1r.svg
# 1. a: ENCODE GRCh38 preferred-default bigWig for adult left ventricle over
#    chr3:46,855,000-46,910,000, one experiment per assay averaged over its replicates, read at
#    2,000 equal bins. Each row has its own scale, printed on the row.
# 2. a: three sorted populations from the Loyfer 2023 atlas, donor-merged, per CpG, unsmoothed.
# 3. a: contact domains are every released intact Hi-C experiment on human heart tissue in
#    ENCODE, 80 calls inside this window. Loop calls from the same experiments are in
#    data/derived/heart_loops.tsv and are not drawn.
# 4. a: no enhancer-gene link row is drawn. PTH1R's annotated start site is at background on
#    every mark (DNase 0.1, ATAC 0.6, H3K4me3 0.3), and both predictors anchor on it. The
#    contact domains hold MYL3 and PTH1R in one domain in 23 of the 80 calls.
# 5. The marked region, CRE+15 (46,892,300-46,893,800): DNase 1.5, ATAC 123, H3K4me3 65,
#    H3K27ac 7.2, unmethylated in all three sorted populations (0.057 to 0.118 against flanking
#    sequence at 0.26 to 0.65); its two snATAC peaks are the top two of twenty-one by
#    correlation with PTH1R detection.
# 6. b: accessibility from the raw snATAC matrices of Zenodo 15232790, 527,268 nuclei, 40 donors;
#    per-nucleus counts divided by that nucleus' total fragments, multiplied by 10,000 and
#    averaged within a cell type. Rows are ordered by PTH1R detection, shown by the dot at the
#    left of each row. The window is PTH1R's gene, 46,877,000 to 46,901,000.
# 7. c: Spearman correlation of each peak's accessibility across the twelve cardiac cell types
#    against PTH1R detection in the same twelve. Red marks P below 0.01.
# 8. d: donors banded on eGFR (from the deposit), non-failing donors as reference; bars are the
#    pooled percentage of vCM nuclei with a detected transcript, the line its 95 % Wilson
#    interval, dots the individual donors. PTH1R runs 0.20, 0.65, 1.95 and 1.14 %.
# 9. e: per donor, the PTH1R element set divided by that donor's signal across all 32 peaks,
#    then by the non-failing median; bars are medians, P a Kruskal-Wallis test across the three
#    heart-failure bands.
out = FIGURES / "fgfr4_s2_pth1r.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
