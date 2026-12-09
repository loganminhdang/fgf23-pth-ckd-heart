"""The individual donors with an eGFR below 60 and increased LV mass (DTX087, DTX093, DTX060).

Top row: the ASE geometry plane, and each donor's FGFR4 and PTH1R transcript detection ordered by eGFR.
c  FGFR4 promoter and E7+E8 accessibility, each normalised within the donor, the three against the rest.
d  FGFR4 histone state, the three against the rest.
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
FOCUS, REST = "#a50f15", "#bdbdbd"
CM_COL = "#08519c"
AC_COL, ME3_COL = "#1b7837", "#762a83"

PD_ = pd.read_csv(DERIVED / "cohort_rna_vcm_by_donor.tsv", sep="\t")
_atac = pd.read_csv(DERIVED / "cohort_atac_by_donor.tsv", sep="\t")
_clin = pd.read_csv(DERIVED / "cohort_clinical.tsv", sep="\t", index_col=0)
DONOR = pd.read_csv(DERIVED / "cohort_histone_by_donor.tsv", sep="\t")

pt = _clin.join(PD_.set_index("donor")[["n_nuclei", "FGFR4_k", "PTH1R"]]
                .rename(columns={"n_nuclei": "rna_n", "PTH1R": "PTH1R_pct"}))
pt = pt.join(_atac[_atac.cell_type == "vCM"].set_index("donor")
             .eval("FGFR4_enh = FGFR4_E7_E8")[["FGFR4_enh"]])
pt["etio"] = pt.HF_etiology
pt["LVMI"] = pt.LVMI_g_m2
pt["LVEDD"] = pt.LVEDD_cm
pt = pt[pt.rna_n.notna() & pt.FGFR4_enh.notna()]
pt["flag"] = (pt.eGFR < 60) & pt.LVH
LVH_M, LVH_F = cohort.LVH_THRESHOLD["Male"], cohort.LVH_THRESHOLD["Female"]
FLAGGED = sorted(pt.index[pt.flag])

#: Each element set is normalised within the donor.
dn = _atac[_atac.cell_type == "vCM"].set_index("donor").copy()
dn["prom"] = dn.FGFR4_promoter / dn.all_32_peaks
dn["enh"] = dn.FGFR4_E7_E8 / dn.all_32_peaks
dn = dn.loc[[d for d in dn.index if d in pt.index]]
dn["flag"] = [bool(pt.loc[d, "flag"]) for d in dn.index]

rng = np.random.default_rng(0)
fig = plt.figure(figsize=(7.2, 7.3))
outer = GridSpec(2, 1, figure=fig, height_ratios=[1.62, 1.00], hspace=0.46,
                 left=0.108, right=0.975, top=0.962, bottom=0.070)

# ---- geometry plane; transcript detection --------------------------------
top = outer[0].subgridspec(1, 2, width_ratios=[1.28, 0.86], wspace=0.36)

axa = fig.add_subplot(top[0, 0])
axa.axhline(0.42, color="#969696", lw=0.6, ls=(0, (3, 2)), zorder=1)
axa.plot([LVH_M, LVH_M], [0.14, 0.62], color="#969696", lw=0.6, ls=(0, (3, 2)),
         zorder=1)
axa.plot([LVH_F, LVH_F], [0.50, 0.615], color="#969696", lw=0.5, ls=(0, (1, 2)),
         zorder=1)
axa.text(LVH_M + 2, 0.617, "115 ♂", fontsize=5.2, color="#969696", va="bottom")
axa.text(LVH_F - 2, 0.617, "95 ♀", fontsize=5.2, color="#969696", va="bottom",
         ha="right")
for xx, yy, txt, ha, va in [(0.03, 0.04, "normal geometry", "left", "bottom"),
                            (0.03, 0.70, "concentric remodelling", "left", "top"),
                            (0.97, 0.04, "eccentric hypertrophy", "right", "bottom"),
                            (0.97, 0.74, "concentric hypertrophy\n(none in cohort)",
                             "right", "top")]:
    axa.text(xx, yy, txt, transform=axa.transAxes, ha=ha, va=va, fontsize=5.4,
             color="#969696", linespacing=1.3)
sub = pt.dropna(subset=["LVMI", "RWT"])
cnorm = Normalize(20, 125)
for nonisch, mk in [(True, "o"), (False, "s")]:
    m = sub.etio.str.startswith("Non") == nonisch
    axa.scatter(sub.loc[m, "LVMI"], sub.loc[m, "RWT"], marker=mk,
                s=4 + 1.05 * sub.loc[m, "LVEDD"] ** 2,
                c=sub.loc[m, "eGFR"], cmap="Reds_r", norm=cnorm,
                edgecolors=np.where(sub.loc[m, "flag"], "#252525", "#969696"),
                linewidths=np.where(sub.loc[m, "flag"], 1.1, 0.5), zorder=3)
for pid in sub.index[sub.sex.eq("Female")]:
    axa.annotate("♀", (sub.loc[pid, "LVMI"], sub.loc[pid, "RWT"]),
                 textcoords="offset points", xytext=(0, 0), ha="center",
                 va="center", fontsize=5.2, color="#252525", zorder=5)
OFFS = {"DTX093": (-4, 17), "DTX060": (-21, -5), "DTX087": (-20, 13)}
for pid, (dx_, dy_) in OFFS.items():
    if pid not in sub.index:
        continue
    r = sub.loc[pid]
    axa.annotate(pid, (r.LVMI, r.RWT), textcoords="offset points",
                 xytext=(dx_, dy_), ha="center", fontsize=5.8, color=FOCUS,
                 arrowprops=dict(arrowstyle="-", lw=0.4, color="#bdbdbd",
                                 shrinkA=0, shrinkB=3))
axa.set_xlim(45, 235); axa.set_ylim(0.14, 0.62)
axa.set_xlabel("LV mass index (g m$^{-2}$), from linear dimensions", fontsize=6.3,
               labelpad=2)
axa.set_ylabel("relative wall thickness", fontsize=6.3, labelpad=2)
hs = [plt.Line2D([], [], ls="", marker=m, mfc="#f0f0f0", mec="#969696", mew=0.5,
                 ms=4) for m in ("o", "s")]
axa.legend(hs, ["non-ischaemic", "ischaemic"], loc="upper right",
           bbox_to_anchor=(1.0, 1.0), fontsize=5.6, handletextpad=0.3,
           borderpad=0.2, labelspacing=0.35, framealpha=0)
apos = axa.get_position()
acax = fig.add_axes([apos.x0 + apos.width * 0.07, apos.y0 + apos.height * 0.885,
                     apos.width * 0.26, 0.0068])
acb = fig.colorbar(plt.cm.ScalarMappable(norm=cnorm, cmap="Reds_r"), cax=acax,
                   orientation="horizontal", ticks=[25, 60, 120])
acb.ax.set_title("eGFR", fontsize=5.4, pad=1.5)
acb.ax.tick_params(length=2, width=0.5, labelsize=5.0, pad=1)
acb.outline.set_linewidth(0.4)
set_frame(axa, "open"); panel_letter(axa, "a", dx=-0.165, dy=1.05)

axb = fig.add_subplot(top[0, 1])
ordp = pt.sort_values("eGFR").index
y = np.arange(len(ordp))[::-1]
fg = (pt.loc[ordp, "FGFR4_k"] / pt.loc[ordp, "rna_n"] * 100).values
ph = pt.loc[ordp, "PTH1R_pct"].values
axb.barh(y + 0.19, ph, height=0.34, lw=0, color="#9ecae1", zorder=3)
axb.barh(y - 0.19, fg, height=0.34, lw=0,
         color=[(FOCUS if pt.loc[p, "flag"] else "#525252") for p in ordp],
         zorder=3)
axb.set_xlim(0, 3.6)
axb.set_yticks(y)
axb.set_yticklabels([f"{p}  {pt.loc[p,'eGFR']:.0f}" for p in ordp], fontsize=5.2)
for t, p in zip(axb.get_yticklabels(), ordp):
    if pt.loc[p, "flag"]:
        t.set_color(FOCUS)
axb.set_ylim(-0.7, len(ordp) - 0.3)
axb.tick_params(axis="y", length=0, pad=1)
axb.set_xlabel("transcript (% of vCM nuclei)", fontsize=6.0, labelpad=2)
hs2 = [plt.Rectangle((0, 0), 1, 1, fc=c, lw=0) for c in ("#525252", "#9ecae1")]
axb.legend(hs2, ["$\\it{FGFR4}$", "$\\it{PTH1R}$"], loc="lower right",
           bbox_to_anchor=(1.02, 0.045), fontsize=5.6, handlelength=0.9,
           handletextpad=0.35, borderpad=0.2, labelspacing=0.3, framealpha=0)
set_frame(axb, "open"); axb.spines["left"].set_visible(False)
panel_letter(axb, "b", dx=-0.42, dy=1.05)

# ---- c, d: the three against the rest ------------------------------------
bot = outer[1].subgridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.40)


def pair(ax, pos, vals_f, vals_r, colour):
    """One pair of columns: the three flagged donors, then everyone else."""
    for off, v, col in ((0, vals_r, REST), (1, vals_f, colour)):
        x = pos + off
        ax.scatter(x + rng.uniform(-0.13, 0.13, len(v)), v, s=7, lw=0, color=col,
                   zorder=3)
        ax.plot([x - 0.28, x + 0.28], [np.median(v)] * 2, color="#252525", lw=1.0,
                zorder=4)
    u = stats.mannwhitneyu(vals_f, vals_r).pvalue
    ax.text(pos + 0.5, 0.97, f"$P$ = {u:.2f}", transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=5.6, color="#525252")


axc = fig.add_subplot(bot[0, 0])
for i, (key, lab) in enumerate((("prom", "promoter"), ("enh", "E7 + E8"))):
    f_ = dn.loc[dn.flag, key].dropna().values
    r_ = dn.loc[~dn.flag, key].dropna().values
    pair(axc, i * 2.4, f_, r_, FOCUS)
    axc.text(i * 2.4 + 0.5, -0.19, lab, transform=axc.get_xaxis_transform(),
             ha="center", va="top", fontsize=6.2, color="#252525")
axc.set_xticks([i * 2.4 + j for i in range(2) for j in range(2)])
axc.set_xticklabels(["others", "the three"] * 2, fontsize=5.6)
axc.tick_params(axis="x", length=0, pad=2)
axc.set_xlim(-0.7, 2.4 + 1.7)
axc.set_ylabel("$\\it{FGFR4}$ accessibility\n(÷ all 32 peaks)", fontsize=6.3,
               labelpad=2, linespacing=1.25)
set_frame(axc, "open"); panel_letter(axc, "c", dx=-0.24, dy=1.06)

axd = fig.add_subplot(bot[0, 1])
for i, mark in enumerate(("H3K27ac", "H3K27me3")):
    sel = DONOR[(DONOR["mark"] == mark) & (DONOR.cell_type == "vCM")
                & (DONOR.n_nuclei >= 30)].set_index("donor")
    sel = sel.loc[[d for d in sel.index if d in pt.index]]
    f_ = sel.loc[[d for d in sel.index if d in FLAGGED], "FGFR4"].dropna().values
    r_ = sel.loc[[d for d in sel.index if d not in FLAGGED], "FGFR4"].dropna().values
    pair(axd, i * 2.4, f_, r_, AC_COL if mark == "H3K27ac" else ME3_COL)
    axd.text(i * 2.4 + 0.5, -0.19, mark, transform=axd.get_xaxis_transform(),
             ha="center", va="top", fontsize=6.2,
             color=AC_COL if mark == "H3K27ac" else ME3_COL)
axd.set_yscale("log")
axd.set_xticks([i * 2.4 + j for i in range(2) for j in range(2)])
axd.set_xticklabels(["others", "the three"] * 2, fontsize=5.6)
axd.tick_params(axis="x", length=0, pad=2)
axd.set_xlim(-0.7, 2.4 + 1.7)
axd.set_ylabel("$\\it{FGFR4}$ histone signal\nin vCM (per 10$^4$ fragments)",
               fontsize=6.3, labelpad=2, linespacing=1.25)
set_frame(axd, "open"); panel_letter(axd, "d", dx=-0.26, dy=1.06)

# Methods: fgfr4_s4_patients.svg
# 1. Geometry plane: LV mass is 0.8 x 1.04 x ((LVEDD + IVS + PWT)^3 - LVEDD^3) + 0.6, indexed to
#    Mosteller body surface area; relative wall thickness is 2 x PWT / LVEDD. The three
#    measurements are in the clinical table of Zenodo 15232790 for fifteen of the seventeen
#    donors; DTX027 and DTX105 record no wall thickness and are not plotted. Dashed lines are
#    RWT 0.42 and the ASE hypertrophy thresholds, 115 g/m2 in men and 95 g/m2 in women. Marker
#    area runs with LVEDD.
# 2. Transcript panel: the same donors ordered by eGFR, with the eGFR beside each label. The
#    three marked donors are DTX087 (eGFR 49, LVMI 216) 1 of 415 nuclei, DTX093 (38) 0 of 113
#    and DTX060 (42) 0 of 230, against PTH1R at 3.13, 1.77 and 2.17 % in the same nuclei.
# 3. c: snATAC per donor, each element set divided by that donor's signal across all 32 peaks.
#    Bars are medians; P is a two-sided Mann-Whitney test of the three against the rest.
# 4. d: Paired-Tag histone signal at FGFR4 in ventricular cardiomyocytes, per donor, summed over
#    the two 15-kb bins spanning the gene and divided by that donor's fragment total; donors
#    with at least 30 nuclei. Bars are medians; P as in c.
out = FIGURES / "fgfr4_s4_patients.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
