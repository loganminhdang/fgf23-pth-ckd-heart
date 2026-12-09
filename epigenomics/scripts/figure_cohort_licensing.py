"""Draw receptor detection, element accessibility and eGFR bands for FGFR4 and PTH1R, and per-patient geometry.

Panels, in order:
- receptor detection by cell type;
- snATAC peak profiles at the FGFR4 and PTH1R loci, rows ordered by that gene's detection;
- eGFR bands: transcript (left) and chromatin (right), FGFR4 (top) and PTH1R (bottom);
- individual patients: ASE geometry plane, then FGFR4 and PTH1R transcript per donor.

All data are from Zenodo 15232790.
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

apply_figure_style(sizes=(7, 6, 6))
REPO = pathlib.Path(__file__).resolve().parent.parent
VIR = plt.get_cmap("viridis")
CM_COL, OTHER = "#08519c", "#d94801"

# ---- the committed tables ----------------------------------------------
_rna = pd.read_csv(DERIVED / "cohort_rna_receptors_by_celltype.tsv", sep="\t")
PCT = _rna.pivot(index="cell_type", columns="gene", values="pct_positive")
MEAN = _rna.pivot(index="cell_type", columns="gene", values="mean_log1p_cp10k")
BE = pd.read_csv(DERIVED / "cohort_rna_vcm_by_band.tsv", sep="\t")
PD_ = pd.read_csv(DERIVED / "cohort_rna_vcm_by_donor.tsv", sep="\t")
track = pd.read_csv(DERIVED / "cohort_atac_by_celltype.tsv", sep="\t",
                    index_col="cell_type")
genes = pd.read_csv(DERIVED / "gene_models.tsv", sep="\t")
_atac = pd.read_csv(DERIVED / "cohort_atac_by_donor.tsv", sep="\t")
_clin = pd.read_csv(DERIVED / "cohort_clinical.tsv", sep="\t", index_col=0)

#: Ventricular cardiomyocytes per donor, with the eGFR band and two ratios: each
#: element set divided by that donor's total over all 32 peaks.
dn = _atac[_atac.cell_type == "vCM"].copy()
dn["band"] = [cohort.egfr_band(c, g) for c, g in zip(dn.condition, dn.eGFR)]
dn["enh"] = dn.FGFR4_E7_E8 / dn.all_32_peaks
dn["pth"] = dn.PTH1R_elements / dn.all_32_peaks

#: One row per patient: clinical measurements, transcript and element accessibility.
pt = _clin.join(PD_.set_index("donor")[["n_nuclei", "FGFR4_k", "PTH1R", "FGFR1"]]
                .rename(columns={"n_nuclei": "rna_n", "PTH1R": "PTH1R_pct",
                                 "FGFR1": "FGFR1_pct"}))
pt = pt.join(_atac[_atac.cell_type == "vCM"].set_index("donor")
             .eval("FGFR4_enh = FGFR4_E7_E8")[["FGFR4_enh"]])
pt["etio"] = pt.HF_etiology
pt["LVMI"] = pt.LVMI_g_m2
pt["LVEDD"] = pt.LVEDD_cm
# Four of the 21 patients with an eGFR have no nuclei in a deposited object.
pt = pt[pt.rna_n.notna() & pt.FGFR4_enh.notna()]
pt["flag"] = (pt.eGFR < 60) & pt.LVH
LVH_M, LVH_F = cohort.LVH_THRESHOLD["Male"], cohort.LVH_THRESHOLD["Female"]

BCOL = {"non-failing": "#737373", ">=60": "#9ecae1", "45-59": "#fb6a4a",
        "<45": "#a50f15"}
BANDS = [b for b, _, _ in cohort.BANDS]
TICK = ["non-\nfailing", "≥ 60", "45–59", "< 45"]
RECEPTORS = cohort.RECEPTORS

ORDER = list(PCT["FGFR4"].sort_values(ascending=False).index)
PRETTY = {"vCM": "ventricular CM", "aCM": "atrial CM", "SM": "smooth muscle"}
IS_CM = {"vCM", "aCM"}


def dot_area(pct, lo=-2.3, hi=1.6, rmin=0.9, rmax=4.6):
    """Log area, since detection spans 0.02 % to 42 %."""
    x = np.log10(np.clip(np.asarray(pct, float), 10 ** lo, None))
    return np.pi * (rmin + (rmax - rmin) * np.clip((x - lo) / (hi - lo), 0, 1)) ** 2


fig = plt.figure(figsize=(7.2, 11.6))
outer = GridSpec(5, 1, figure=fig, height_ratios=[1.30, 2.25, 2.25, 2.35, 1.95],
                 hspace=0.34, left=0.148, right=0.975, top=0.972, bottom=0.048)

# ---- receptor dot plot ---------------------------------------------------
top = outer[0].subgridspec(1, 2, width_ratios=[1, 0.175], wspace=0.03)
axa = fig.add_subplot(top[0, 0])
MEANS = MEAN / MEAN.max(axis=0)
norm = Normalize(0, 1)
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
axl.text(0.0, 0.99, "cells in group\npositive (%)", fontsize=5.8, va="bottom",
         linespacing=1.3)
pos = axl.get_position()
cax = fig.add_axes([pos.x0 + 0.028, pos.y0 + 0.012, 0.070, 0.0105])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=VIR), cax=cax,
                  orientation="horizontal", ticks=[0, 0.5, 1])
cb.set_label("mean expression,\nscaled within gene", fontsize=5.6,
             labelpad=1.5, linespacing=1.3)
cb.ax.tick_params(length=2, width=0.5, labelsize=5.2, pad=1)
cb.outline.set_linewidth(0.4)

# ---- the two loci, rows ordered by that gene's detection -----------------
LOCI = {
    "FGFR4": dict(chrom="chr5", lo=177_081_000, hi=177_105_000, vmax=0.42,
                  elements=[("X5", 177089080, 177089828), ("E7", 177094178, 177095382),
                            ("E8", 177098065, 177099368)]),
    "PTH1R": dict(chrom="chr3", lo=46_877_000, hi=46_901_000, vmax=0.42, elements=[]),
}
PEAK_BP = 300
for k, locus in enumerate(("FGFR4", "PTH1R")):
    cfg = LOCI[locus]
    lo, hi = cfg["lo"], cfg["hi"]
    rows = list(PCT[locus].sort_values(ascending=False).index)
    cols = sorted([c for c in track.columns if c.startswith(locus + "_")],
                  key=lambda c: int(c.split("_")[1]))
    starts = np.array([int(c.split("_")[1]) for c in cols])
    keep = (starts + PEAK_BP > lo) & (starts < hi)
    cols = [c for c, m in zip(cols, keep) if m]; starts = starts[keep]

    sub = outer[k + 1].subgridspec(len(rows) + 1, 2, hspace=0.0, wspace=0.012,
                                   width_ratios=[0.058, 1],
                                   height_ratios=[1] * len(rows) + [1.5])
    for i, ct in enumerate(rows):
        axd = fig.add_subplot(sub[i, 0])
        axd.scatter([0.5], [0.5], s=dot_area(PCT.loc[ct, locus]),
                    c=[MEANS.loc[ct, locus]], cmap=VIR, norm=norm,
                    edgecolors="#bdbdbd", linewidths=0.3, clip_on=False)
        axd.set_xlim(0, 1); axd.set_ylim(0, 1); axd.set_xticks([]); axd.set_yticks([])
        for s in axd.spines.values():
            s.set_visible(False)
        axd.text(-0.35, 0.5, PRETTY.get(ct, ct), transform=axd.transAxes, ha="right",
                 va="center", fontsize=6, color=CM_COL if ct in IS_CM else "#252525")
        if i == 0:
            axd.text(0.5, 1.75, "RNA", transform=axd.transAxes, ha="center",
                     va="bottom", fontsize=5.8, color="#525252")

        axt = fig.add_subplot(sub[i, 1])
        for _, a, b in cfg["elements"]:
            axt.axvspan(a / 1e3, b / 1e3, color="#fcdd8f", lw=0, zorder=0)
        xs, ys = [lo / 1e3], [0.0]
        for s_, v_ in zip(starts, track.loc[ct, cols].values.astype(float)):
            a_, b_ = s_ / 1e3, (s_ + PEAK_BP) / 1e3
            xs += [a_, a_, b_, b_]
            ys += [0.0, min(v_, cfg["vmax"]), min(v_, cfg["vmax"]), 0.0]
        xs.append(hi / 1e3); ys.append(0.0)
        axt.fill_between(xs, 0, ys, color=CM_COL if ct in IS_CM else OTHER, lw=0,
                         zorder=3)
        axt.set_xlim(lo / 1e3, hi / 1e3); axt.set_ylim(0, cfg["vmax"] * 1.08)
        axt.set_xticks([]); axt.set_yticks([])
        for s in axt.spines.values():
            s.set_visible(False)
        axt.axhline(0, color="#e5e5e5", lw=0.35)
        if i == 0:
            xb, w = lo / 1e3 + 0.24, 0.12
            axt.plot([xb, xb], [0, cfg["vmax"]], color="#252525", lw=0.7, zorder=5)
            for yv in (0, cfg["vmax"]):
                axt.plot([xb, xb + w], [yv, yv], color="#252525", lw=0.7, zorder=5)
            axt.text(xb + 2 * w, cfg["vmax"] / 2, f'{cfg["vmax"]:.2f}', ha="left",
                     va="center", fontsize=5.5, color="#252525")
            axt.text(0.5, 1.75, "ATAC", transform=axt.transAxes, ha="center",
                     va="bottom", fontsize=5.8, color="#525252")
            panel_letter(axt, "bc"[k], dx=-0.162, dy=1.75)

    axg = fig.add_subplot(sub[len(rows), 1])
    for _, a, b in cfg["elements"]:
        axg.axvspan(a / 1e3, b / 1e3, color="#fcdd8f", lw=0, zorder=0)
    sel = genes[(genes.chrom == cfg["chrom"]) & (genes.end > lo) & (genes.start < hi)]
    for _, g in sel.iterrows():
        axg.plot([max(g.start, lo) / 1e3, min(g.end, hi) / 1e3], [0, 0],
                 color="#252525", lw=0.8, solid_capstyle="butt", zorder=3)
        sizes = [int(x) for x in str(g.blockSizes).rstrip(",").split(",")]
        offs = [int(x) for x in str(g.chromStarts).rstrip(",").split(",")]
        for o_, s_ in zip(offs, sizes):
            es, ee = g.start + o_, g.start + o_ + s_
            if ee < lo or es > hi:
                continue
            axg.add_patch(plt.Rectangle((max(es, lo) / 1e3, -0.32),
                                        (min(ee, hi) - max(es, lo)) / 1e3, 0.64,
                                        facecolor="#252525", lw=0, zorder=4))
        for p in np.linspace(max(g.start, lo), min(g.end, hi), 9)[1:-1]:
            axg.plot(p / 1e3, 0, marker=">" if g.strand == "+" else "<", ms=2.2,
                     color="#969696", zorder=5)
        axg.text((max(g.start, lo) + min(g.end, hi)) / 2e3, 0.42, f"$\\it{{{g.gene}}}$",
                 ha="center", va="bottom", fontsize=6.5, zorder=7,
                 bbox=dict(fc="white", ec="none", pad=0.8))
    for nm, a, b in cfg["elements"]:
        axg.text((a + b) / 2e3, -0.85, nm, ha="center", va="top", fontsize=6.5)
    axg.set_xlim(lo / 1e3, hi / 1e3); axg.set_ylim(-2.6, 1.3); axg.set_yticks([])
    for s in axg.spines.values():
        s.set_visible(False)
    axg.spines["bottom"].set_visible(True); axg.spines["bottom"].set_linewidth(0.6)
    axg.spines["bottom"].set_position(("data", -2.6))
    axg.tick_params(axis="x", length=2.5, width=0.6, pad=2, labelsize=6)
    axg.set_xlabel(f'{cfg["chrom"]} (kb)', labelpad=1.5, fontsize=6.5)

# ---- eGFR bands ---------------------------------------------------------
dn = dn.dropna(subset=["band"]).copy()
dn["band3"] = np.where(dn.band == "non-failing", "non-failing",
                       np.where(dn.eGFR < 45, "<45",
                                np.where(dn.eGFR < 60, "45-59", ">=60")))
bot = outer[3].subgridspec(2, 2, hspace=0.72, wspace=0.38)
rng = np.random.default_rng(0)
PANELS = [("FGFR4", "RNA", 0, 0, "d"), ("FGFR4", "ATAC", 0, 1, "e"),
          ("PTH1R", "RNA", 1, 0, "f"), ("PTH1R", "ATAC", 1, 1, "g")]
for gene, kind, r, c, letter in PANELS:
    ax = fig.add_subplot(bot[r, c])
    if kind == "RNA":
        for xi, b in enumerate(BANDS):
            row = BE[(BE.band == b) & (BE.gene == gene)].iloc[0]
            ax.bar(xi, row.pct, width=0.62, color=BCOL[b], lw=0, zorder=2)
            ax.plot([xi, xi], [row.lo, row.hi], color="#252525", lw=0.8, zorder=4)
            p = PD_[PD_.band == b]
            ax.scatter(xi + rng.uniform(-0.16, 0.16, len(p)), p[gene], s=5,
                       color="#252525", lw=0, alpha=0.55, zorder=5)
            ax.text(xi, 0.97, f"{row.k:,}/{row.n:,}",
                    transform=ax.get_xaxis_transform(), ha="center", va="top",
                    fontsize=5.4, color="#525252")
        ax.set_ylabel(f"$\\it{{{gene}}}$ transcript\n(% of vCM nuclei)", fontsize=6.3,
                      labelpad=2)
        ax.set_ylim(0, 0.62 if gene == "FGFR4" else 3.6)
    else:
        key = "enh" if gene == "FGFR4" else "pth"
        ref = dn.loc[dn.band3 == "non-failing", key].median()
        for xi, b in enumerate(BANDS):
            y = (dn.loc[dn.band3 == b, key] / ref).dropna().values
            ax.scatter(xi + rng.uniform(-0.16, 0.16, len(y)), y, s=8, lw=0,
                       color=BCOL[b], zorder=3)
            ax.plot([xi - 0.32, xi + 0.32], [np.median(y)] * 2, color="#252525",
                    lw=1.0, zorder=4)
        ax.axhline(1.0, color="#969696", lw=0.6, ls=(0, (3, 2)), zorder=1)
        lab = "E7 + E8" if gene == "FGFR4" else "elements"
        ax.set_ylabel(f"$\\it{{{gene}}}$ {lab}\n(÷ all 32 peaks,\n÷ non-failing median)",
                      fontsize=6.0, labelpad=2, linespacing=1.25)
        ax.set_ylim(0.45, 2.15)
        g3 = [dn.loc[dn.band3 == b, key].dropna() for b in BANDS[1:]]
        ax.text(0.02, 0.95, f"$P$ = {stats.kruskal(*g3).pvalue:.2f}",
                transform=ax.transAxes, ha="left", va="top", fontsize=5.8,
                color="#525252")
    ax.set_xticks(range(4)); ax.set_xticklabels(TICK, fontsize=5.8)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.65, 3.65)
    set_frame(ax, "open")
    panel_letter(ax, letter, dx=-0.26, dy=1.06)

# ---- individual patients ------------------------------------------------
row5 = outer[4].subgridspec(1, 3, width_ratios=[1.30, 0.70, 0.70], wspace=0.30)

axh = fig.add_subplot(row5[0, 0])
# ASE geometry plane: LV mass index against relative wall thickness.
axh.axhline(0.42, color="#969696", lw=0.6, ls=(0, (3, 2)), zorder=1)
axh.plot([LVH_M, LVH_M], [0.14, 0.62], color="#969696", lw=0.6, ls=(0, (3, 2)),
         zorder=1)
axh.plot([LVH_F, LVH_F], [0.50, 0.615], color="#969696", lw=0.5, ls=(0, (1, 2)),
         zorder=1)
axh.text(LVH_M + 2, 0.617, "115 ♂", fontsize=5.2, color="#969696", va="bottom")
axh.text(LVH_F - 2, 0.617, "95 ♀", fontsize=5.2, color="#969696", va="bottom",
         ha="right")
for xx, yy, txt, ha, va in [(0.03, 0.04, "normal geometry", "left", "bottom"),
                            (0.03, 0.70, "concentric remodelling", "left", "top"),
                            (0.97, 0.04, "eccentric hypertrophy", "right", "bottom"),
                            (0.97, 0.74, "concentric hypertrophy\n(none in cohort)",
                             "right", "top")]:
    axh.text(xx, yy, txt, transform=axh.transAxes, ha=ha, va=va, fontsize=5.4,
             color="#969696", linespacing=1.3)
sub = pt.dropna(subset=["LVMI", "RWT"])
cnorm = Normalize(20, 125)
for nonisch, mk in [(True, "o"), (False, "s")]:
    m = sub.etio.str.startswith("Non") == nonisch
    axh.scatter(sub.loc[m, "LVMI"], sub.loc[m, "RWT"], marker=mk,
                s=4 + 1.05 * sub.loc[m, "LVEDD"] ** 2,
                c=sub.loc[m, "eGFR"], cmap="Reds_r", norm=cnorm,
                edgecolors=np.where(sub.loc[m, "flag"], "#252525", "#969696"),
                linewidths=np.where(sub.loc[m, "flag"], 1.1, 0.5), zorder=3)
for pid in sub.index[sub.sex.eq("Female")]:
    axh.annotate("♀", (sub.loc[pid, "LVMI"], sub.loc[pid, "RWT"]),
                 textcoords="offset points", xytext=(0, 0), ha="center",
                 va="center", fontsize=5.2, color="#252525", zorder=5)
OFFS = {"DTX093": (-2, 16), "DTX060": (-20, -4), "DTX087": (-16, 12),
        "DTX091": (15, 7), "DTX081": (2, -16), "DTX037": (6, 14),
        "DTX065": (15, -8)}
for pid, (dx, dy) in OFFS.items():
    if pid not in sub.index:
        continue
    r = sub.loc[pid]
    axh.annotate(pid, (r.LVMI, r.RWT), textcoords="offset points", xytext=(dx, dy),
                 ha="center", fontsize=5.6,
                 color="#a50f15" if r.flag else "#525252",
                 arrowprops=dict(arrowstyle="-", lw=0.4, color="#bdbdbd",
                                 shrinkA=0, shrinkB=3))
axh.set_xlim(45, 235); axh.set_ylim(0.14, 0.62)
axh.set_xlabel("LV mass index (g m$^{-2}$), from linear dimensions", fontsize=6.3,
               labelpad=2)
axh.set_ylabel("relative wall thickness", fontsize=6.3, labelpad=2)
hs = [plt.Line2D([], [], ls="", marker=m, mfc="#f0f0f0", mec="#969696", mew=0.5, ms=4)
      for m in ("o", "s")]
axh.legend(hs, ["non-ischaemic", "ischaemic"], loc="upper right",
           bbox_to_anchor=(1.0, 1.0), fontsize=5.6, handletextpad=0.3,
           borderpad=0.2, labelspacing=0.35, framealpha=0)
hpos = axh.get_position()
hcax = fig.add_axes([hpos.x0 + hpos.width * 0.07, hpos.y0 + hpos.height * 0.885,
                     hpos.width * 0.26, 0.0070])
hcb = fig.colorbar(plt.cm.ScalarMappable(norm=cnorm, cmap="Reds_r"), cax=hcax,
                   orientation="horizontal", ticks=[25, 60, 120])
hcb.ax.set_title("eGFR", fontsize=5.4, pad=1.5)
hcb.ax.tick_params(length=2, width=0.5, labelsize=5.0, pad=1)
hcb.outline.set_linewidth(0.4)
set_frame(axh, "open"); panel_letter(axh, "h", dx=-0.22, dy=1.05)

ordp = pt.sort_values("eGFR").index
for j, (col, lab, xmax, letter) in enumerate(
        [("FGFR4_k", "$\\it{FGFR4}$", None, "i"),
         ("PTH1R_pct", "$\\it{PTH1R}$", 3.4, "j")]):
    ax = fig.add_subplot(row5[0, j + 1])
    y = np.arange(len(ordp))[::-1]
    val = (pt.loc[ordp, "FGFR4_k"] / pt.loc[ordp, "rna_n"] * 100 if col == "FGFR4_k"
           else pt.loc[ordp, col])
    ax.barh(y, val.values, height=0.68, lw=0,
            color=[("#a50f15" if pt.loc[p, "flag"] else "#bdbdbd") for p in ordp],
            zorder=3)
    if col == "FGFR4_k":
        for yy, p, vv in zip(y, ordp, val.values):
            ax.text(vv + 0.012, yy,
                    f"{int(pt.loc[p,'FGFR4_k'])}/{int(pt.loc[p,'rna_n'])}",
                    va="center", ha="left", fontsize=5.0, color="#525252", zorder=4)
        ax.set_xlim(0, 0.52)
    else:
        ax.set_xlim(0, xmax)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{p}  {pt.loc[p,'eGFR']:.0f}" for p in ordp], fontsize=5.2)
    for t, p in zip(ax.get_yticklabels(), ordp):
        if pt.loc[p, "flag"]:
            t.set_color("#a50f15")
    if j == 1:
        ax.set_yticklabels([])
    ax.set_ylim(-0.7, len(ordp) - 0.3)
    ax.tick_params(axis="y", length=0, pad=1)
    ax.set_xlabel(f"{lab} transcript\n(% of vCM nuclei)", fontsize=6.0, labelpad=2)
    set_frame(ax, "open"); ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=1)
    panel_letter(ax, letter, dx=-0.30 if j == 0 else -0.10, dy=1.05)

# Methods: fgfr4_licensing_final.svg
# 1. Dot plot: Paired-Tag RNA of Zenodo 15232790, 131,297 nuclei, each with a histone
#    readout. Dot area is the percentage of nuclei of that cell type with at least one
#    transcript (log scale); colour is the mean of log(1 + counts per 10,000) over all
#    nuclei of the type. Cell types are ordered by FGFR4 detection; labels are the
#    study's own.
# 2. Loci: accessibility from the raw snATAC matrices of the same record, 527,268 nuclei,
#    40 donors; per-nucleus counts divided by that nucleus' total fragments, multiplied
#    by 10,000 and averaged within a cell type. Rows are ordered by that locus's gene
#    detection, highest at the top; the dot at the left of each row is that detection.
# 3. The record deposits a peak-by-cell count matrix over fixed 300-bp peaks and no
#    fragment files, so each peak is drawn flat-topped at its called width and the
#    sequence between peaks as zero. Each window is 24 kb starting upstream of its gene's
#    start site; every row runs 0 to 0.42 per 10,000 fragments (bracket, top row). X5 has
#    no called peak in this atlas in any cardiac cell type.
# 4. eGFR bands: donors banded on the eGFR in Table S1 of the record, with the non-failing
#    donors of the atlas as reference. Transcript panels show the percentage of
#    ventricular-cardiomyocyte nuclei with a detected transcript, pooled within a band;
#    the vertical line is its 95 % Wilson interval, counts above are positive nuclei over
#    nuclei tested, small dots are donors. Chromatin panels show accessibility per donor,
#    each element set divided by that donor's signal across all 32 peaks and then by the
#    non-failing median; bars are medians and P is a Kruskal-Wallis test across the three
#    heart-failure bands.
# 5. Paired-Tag and snATAC were run on separate aliquots of the same donors.
# 6. Geometry plane: LV mass is 0.8 x 1.04 x ((LVEDD + IVS + PWT)^3 - LVEDD^3) + 0.6,
#    indexed to Mosteller body surface area; relative wall thickness is 2 x PWT / LVEDD.
#    All three measurements are in Table S1 for fifteen of the seventeen donors; DTX027
#    and DTX105 record no wall thickness and cannot be placed. Dashed lines are RWT 0.42
#    and the ASE thresholds for LV hypertrophy, 115 g/m2 in men and 95 g/m2 in women.
#    Marked donors have eGFR below 60 and a mass index above their own threshold. Marker
#    area scales with LVEDD.
# 7. Per donor: ordered by eGFR, lowest at the top, with the eGFR beside each label. Bars
#    are the percentage of that donor's ventricular-cardiomyocyte nuclei with a detected
#    transcript; the FGFR4 figures are positive nuclei over nuclei tested. Marked donors
#    are coloured as in the geometry plane.
out = FIGURES / "fgfr4_licensing_final.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
