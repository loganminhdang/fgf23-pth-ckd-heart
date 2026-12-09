"""Draw FGFR4 enhancer accessibility by eGFR band and per donor.

Top row: E7 + E8 accessibility, the total over all 32 peaks, E7 + E8 divided by
that total, and PTH1R elements divided by that total, by eGFR band, with the
non-failing hearts of the same atlas as reference.
Bottom: per-donor E7 + E8 accessibility against eGFR, with bootstrap intervals.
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

BOOTSTRAP = 2000
RNG_SEED = 0

_atac = pd.read_csv(DERIVED / "cohort_atac_by_donor.tsv", sep="\t")
v = _atac[_atac.cell_type == "vCM"].copy()
v["band"] = [cohort.egfr_band(c, g) for c, g in zip(v.condition, v.eGFR)]
v = v.dropna(subset=["band"])
v["enh"] = v.FGFR4_E7_E8 * 1e3          # per 10^7 fragments
v["scale"] = v.all_32_peaks * 1e3
v["enh_rel"] = v.FGFR4_E7_E8 / v.all_32_peaks
v["pth_rel"] = v.PTH1R_elements / v.all_32_peaks

#: Per-donor interval from the committed table: 2,000 bootstrap resamples of
#: that donor's own nuclei, computed by fetch_20.
v["est"] = v.enh
v["lo"] = v.FGFR4_E7_E8_ci_lo * 1e3
v["hi"] = v.FGFR4_E7_E8_ci_hi * 1e3

ORD = [b for b, _, _ in cohort.BANDS]
TICK = ["non-\nfailing", "≥ 60", "45–59", "< 45"]
COL = {"non-failing": "#737373", ">=60": "#9ecae1",
       "45-59": "#fb6a4a", "<45": "#a50f15"}
#: Donors labelled in the per-donor panel.
NAMED = ["DTX060", "DTX093", "DTX081", "DTX091", "DTX088", "DTX037"]
v = v.rename(columns={"donor": "ID", "n_nuclei": "n"})

fig = plt.figure(figsize=(7.2, 4.9))
gs = GridSpec(2, 4, figure=fig, height_ratios=[1.0, 1.30], hspace=0.38,
              wspace=0.62, left=0.085, right=0.985, top=0.935, bottom=0.105)

PANELS = [("enh", "$\\it{FGFR4}$ E7 + E8\n(per 10$^7$ fragments)", None),
          ("scale", "all 32 peaks measured\n(per 10$^7$ fragments)", None),
          ("enh_rel", "$\\it{FGFR4}$ E7 + E8\n÷ all 32 peaks", None),
          ("pth_rel", "$\\it{PTH1R}$ elements\n÷ all 32 peaks", None)]

rng = np.random.default_rng(0)
for i, (key, ylab, _) in enumerate(PANELS):
    ax = fig.add_subplot(gs[0, i])
    for xi, b in enumerate(ORD):
        y = v.loc[v.band == b, key].dropna().values
        ax.scatter(xi + rng.uniform(-0.17, 0.17, len(y)), y, s=8, lw=0,
                   color=COL[b], zorder=3)
        ax.plot([xi - 0.33, xi + 0.33], [np.median(y)] * 2, color="#252525",
                lw=1.0, zorder=4)
    groups = [v.loc[v.band == b, key].dropna() for b in ORD]
    p_all = stats.kruskal(*groups).pvalue
    p_hf = stats.kruskal(*groups[1:]).pvalue
    fmt = lambda q: ("< 0.001" if q < 0.001 else
                 f"{q:.3f}" if q < 0.01 else f"{q:.2f}")
    ax.text(0.5, 1.03, f"$P$ = {fmt(p_all)} / {fmt(p_hf)}", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=5.8, color="#525252")
    ax.set_xticks(range(4)); ax.set_xticklabels(TICK, fontsize=5.5)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_ylabel(ylab, fontsize=6, labelpad=2)
    ax.set_xlim(-0.6, 3.6)
    set_frame(ax, "open")
    panel_letter(ax, "abcd"[i], dx=-0.40, dy=1.10)

# ---- per donor ---------------------------------------------------------
ax = fig.add_subplot(gs[1, :])
nf = v[v.band == "non-failing"]
ax.axhspan(nf.est.min(), nf.est.max(), color="#efefef", lw=0, zorder=0)
ax.axhline(nf.est.median(), color="#969696", lw=0.7, ls=(0, (3, 2)), zorder=1)
hf = v[v.band != "non-failing"].sort_values("eGFR")
ax.errorbar(hf.eGFR, hf.est, yerr=[hf.est - hf.lo, hf.hi - hf.est], fmt="none",
            ecolor="#bdbdbd", elinewidth=0.7, capsize=0, zorder=2)
ax.scatter(hf.eGFR, hf.est, s=6 + 46 * np.sqrt(hf.n / hf.n.max()), lw=0.4,
           color=[COL[b] for b in hf.band], edgecolors="#404040", zorder=4)
ax.scatter(hf[hf.ID.isin(NAMED)].eGFR, hf[hf.ID.isin(NAMED)].est,
           s=26 + 46 * np.sqrt(hf[hf.ID.isin(NAMED)].n / hf.n.max()),
           facecolors="none", edgecolors="#252525", linewidths=0.7, zorder=5)
OFF = {"DTX060": (0, 15), "DTX093": (-7, 24), "DTX081": (3, -26),
       "DTX091": (6, -22), "DTX088": (9, 15), "DTX037": (-4, 16)}
for pid in NAMED:
    r = hf[hf.ID == pid].iloc[0]
    dx, dy = OFF[pid]
    ax.annotate(pid, (r.eGFR, r.est), textcoords="offset points", xytext=(dx, dy),
                ha="center", fontsize=5.8, color="#252525",
                arrowprops=dict(arrowstyle="-", lw=0.4, color="#969696",
                                shrinkA=0, shrinkB=3))
ax.set_xlim(18, 127); ax.set_ylim(0, 165)
ax.set_xlabel("eGFR (mL min$^{-1}$ 1.73 m$^{-2}$)", labelpad=2)
ax.set_ylabel("$\\it{FGFR4}$ E7 + E8 in ventricular CM\n(per 10$^7$ fragments)",
              fontsize=6.5, labelpad=2)
rho, p = stats.spearmanr(hf.eGFR, hf.est)
ax.text(0.985, 0.95, f"Spearman $\\rho$ = {rho:+.2f}, $P$ = {p:.2f}, n = {len(hf)}",
        transform=ax.transAxes, ha="right", va="top", fontsize=6, color="#525252")
h = [plt.Line2D([], [], ls="", marker="o", ms=np.sqrt(6 + 46 * np.sqrt(k / hf.n.max())),
                color="#969696") for k in (250, 1000, 2200)]
ax.legend(h, ["250", "1,000", "2,200"], title="nuclei", loc="lower right",
          bbox_to_anchor=(1.005, -0.025), fontsize=5.8, title_fontsize=5.8,
          handletextpad=0.3, borderpad=0.2, labelspacing=0.40, framealpha=0)
set_frame(ax, "open")
panel_letter(ax, "e", dx=-0.088, dy=1.03)

# Methods: fgfr4_egfr_bands.svg
# 1. Donors are the 40 of the snATAC atlas of Zenodo 15232790. eGFR is from that record's
#    Table S1, which carries one value for 21 of its 33 heart-failure patients and none
#    for the non-failing subjects. Seventeen of those 21 have nuclei in a deposited ATAC
#    object; DTX023, DTX026, DTX054 and DTX078 do not.
# 2. Each point is one donor: that donor's ventricular-cardiomyocyte nuclei, each
#    nucleus' counts divided by its total fragments, summed over the peaks of the element
#    set, averaged over nuclei and scaled to 10^7 fragments. Donors with fewer than 100
#    nuclei of the type are dropped. Bars are group medians.
# 3. E7 + E8 is the four called peaks inside those two elements; the PTH1R set is the
#    eight peaks inside the PTH1R gene body. "All 32 peaks" is every peak the cached
#    matrix covers at both loci, and serves as a per-donor scale factor.
# 4. The two P values in each top-row panel are Kruskal-Wallis tests: across all four
#    groups, then across the three heart-failure bands alone.
# 5. Per donor: bars are 95% intervals from 2,000 bootstrap resamples of that donor's
#    nuclei. Point area scales with the number of nuclei. The grey band is the range of
#    the fifteen non-failing donors and the dashed line their median.
out = FIGURES / "fgfr4_egfr_bands.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
