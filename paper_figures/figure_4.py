#!/usr/bin/env python3
"""Draw panels a to f on one canvas, reusing the drawing code of epigenomics/scripts.

    a  figure_3_polycomb axh   per-donor histone signal, with MYH7
    b  figure_3_polycomb axc   heart failure against non-failing in ventricular cardiomyocytes
    c  figure_3_polycomb axd   FGFR4 transcript by eGFR band
    d  figure_3_polycomb axe   E7 + E8 accessibility by eGFR band
    e  figure_s4_patients axa  identification and cardiac geometry
    f  figure_s4_patients axb  FGFR4 and PTH1R per donor

Usage:  python3 figure_4.py [OUTDIR]

Writes Figure_4.svg and Figure_4.png to OUTDIR (default: Main/ above this folder if it
exists, otherwise this folder).
"""
from __future__ import annotations

import sys
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
#: Find the fgfr4lic package.
for _cand in (HERE.parent / "epigenomics", HERE.parent, HERE,
              HERE.parent / "fgfr4-enhancer-licensing"):
    if (_cand / "fgfr4lic").is_dir():
        sys.path.insert(0, str(_cand))
        break
else:
    raise SystemExit("fgfr4lic package not found beside or above this script")

from fgfr4lic.figstyle import apply_figure_style, set_frame  # noqa: E402
from fgfr4lic.paths import DERIVED, bootstrap  # noqa: E402

bootstrap()

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.ticker import FixedFormatter, FixedLocator  # noqa: E402
from scipy import stats  # noqa: E402

from fgfr4lic import cohort  # noqa: E402

_MAIN = HERE.parent / "Main"
OUT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else (_MAIN if _MAIN.is_dir() else HERE)

apply_figure_style(sizes=(7, 6, 6))
# Keep labels as live text.
plt.rcParams["svg.fonttype"] = "none"

CM_COL, OTHER = "#08519c", "#d94801"
AC_COL, ME3_COL = "#1b7837", "#762a83"
FOCUS, REST = "#a50f15", "#bdbdbd"
MIN_NUCLEI = 30


def italic(ax_text):
    """Mark a Text italic instead of using mathtext, which italicises digits differently in matplotlib 3.10 and 3.11."""
    ax_text.set_fontstyle("italic")
    return ax_text


# ---------------------------------------------------------------- data ----
DEG = pd.read_csv(DERIVED / "cohort_hf_deg_vcm.tsv", sep="\t", index_col=0)
BE = pd.read_csv(DERIVED / "cohort_rna_vcm_by_band.tsv", sep="\t")
PD_ = pd.read_csv(DERIVED / "cohort_rna_vcm_by_donor.tsv", sep="\t")
DONOR = pd.read_csv(DERIVED / "cohort_histone_by_donor.tsv", sep="\t")
_atac = pd.read_csv(DERIVED / "cohort_atac_by_donor.tsv", sep="\t")
_clin = pd.read_csv(DERIVED / "cohort_clinical.tsv", sep="\t", index_col=0)

dn3 = _atac[_atac.cell_type == "vCM"].copy()
dn3["band"] = [cohort.egfr_band(c, g) for c, g in zip(dn3.condition, dn3.eGFR)]
dn3["enh"] = dn3.FGFR4_E7_E8 / dn3.all_32_peaks
dn3 = dn3.dropna(subset=["band"]).copy()
dn3["band3"] = np.where(dn3.band == "non-failing", "non-failing",
                        np.where(dn3.eGFR < 45, "<45",
                                 np.where(dn3.eGFR < 60, "45-59", ">=60")))

BCOL = {"non-failing": "#737373", ">=60": "#9ecae1", "45-59": "#fb6a4a",
        "<45": "#a50f15"}
BANDS = [b for b, _, _ in cohort.BANDS]
TICK = ["non-\nfailing", "≥ 60", "45–59", "< 45"]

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

rng = np.random.default_rng(0)


# --------------------------------------------------------------- panels ---
def draw_a(ax):
    """Per-donor histone signal at FGFR4 and MYH7 in three cell types.

    One point per donor with at least MIN_NUCLEI nuclei of that cell type; bars are medians.
    """
    groups = [("H3K27ac", "FGFR4"), ("H3K27me3", "FGFR4"),
              ("H3K27ac", "MYH7"), ("H3K27me3", "MYH7")]
    cells = (("Fibroblast", "#969696"), ("SM", "#bf812d"), ("vCM", CM_COL))
    step = 3.7
    for gi, (mark, gene) in enumerate(groups):
        for xi, (ct, col) in enumerate(cells):
            sel_ = DONOR[(DONOR["mark"] == mark) & (DONOR.cell_type == ct)
                         & (DONOR.n_nuclei >= MIN_NUCLEI)]
            # Zeros cannot be placed on a log axis.
            yv = sel_[gene].values
            yv = yv[yv > 0]
            x = gi * step + xi
            ax.scatter(x + rng.uniform(-0.14, 0.14, len(yv)), yv, s=5, lw=0,
                       color=col, zorder=3)
            ax.plot([x - 0.3, x + 0.3], [np.median(yv)] * 2, color="#252525",
                    lw=1.0, zorder=4)
        colour = AC_COL if mark == "H3K27ac" else ME3_COL
        italic(ax.text(gi * step + 1.0, -0.20, gene,
                       transform=ax.get_xaxis_transform(), ha="center", va="top",
                       fontsize=6.2, color=colour))
        ax.text(gi * step + 1.0, -0.20, f"\n{mark}",
                transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=6.2, linespacing=1.3, color=colour)
    ax.set_yscale("log")
    ax.set_ylim(0.02, 9)
    ax.set_xticks([gi * step + xi for gi in range(4) for xi in range(3)])
    ax.set_xticklabels(["fibro.", "SMC", "vCM"] * 4, fontsize=5.0)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.7, 3 * step + 2.7)
    ax.set_ylabel("signal per 10$^4$ fragments\n(one point per donor)",
                  fontsize=6.3, labelpad=2, linespacing=1.25)
    set_frame(ax, "open")


def draw_b(ax):
    """Heart failure against non-failing in ventricular cardiomyocytes."""
    d = DEG.dropna(subset=["log2FoldChange"])
    ax.axvline(0, color="#969696", lw=0.6, zorder=1)
    for g, r in d.iterrows():
        focal = g in ("FGFR4", "PTH1R", "KL")
        col = FOCUS if g == "FGFR4" else (CM_COL if focal else "#bdbdbd")
        ax.errorbar(r.log2FoldChange, r.baseMean, xerr=r.lfcSE, fmt="none",
                    ecolor=col, elinewidth=0.7, capsize=1.4, capthick=0.7, zorder=3)
        ax.plot(r.log2FoldChange, r.baseMean, marker="o", ms=4.4, lw=0, color=col,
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
        italic(ax.text(r.log2FoldChange + dx, r.baseMean * fy, g,
                       ha={"above": "center"}.get(side, side), va="center",
                       fontsize=5.8,
                       color=FOCUS if g == "FGFR4" else
                       ("#252525" if r.padj < 0.05 else "#737373")))
    ax.axhspan(0.4, 3.0, color="#f0f0f0", lw=0, zorder=0)
    ax.set_yscale("log")
    ax.set_ylim(0.4, 4000)
    ax.set_xlim(-1.7, 3.1)
    ax.yaxis.set_major_locator(FixedLocator([1, 10, 100, 1000]))
    ax.yaxis.set_major_formatter(FixedFormatter(["1", "10", "100", "1,000"]))
    ax.yaxis.set_minor_locator(FixedLocator([]))
    ax.set_xlabel("log$_2$ fold change, HF vs non-failing", fontsize=6.3, labelpad=2)
    ax.set_ylabel("mean normalised count", fontsize=6.3, labelpad=2)
    set_frame(ax, "open")


def draw_c(ax):
    """FGFR4 transcript by eGFR band."""
    for xi, b in enumerate(BANDS):
        row = BE[(BE.band == b) & (BE.gene == "FGFR4")].iloc[0]
        ax.bar(xi, row.pct, width=0.62, color=BCOL[b], lw=0, zorder=2)
        ax.plot([xi, xi], [row.lo, row.hi], color="#252525", lw=0.8, zorder=4)
        p = PD_[PD_.band == b]
        ax.scatter(xi + rng.uniform(-0.16, 0.16, len(p)), p["FGFR4"], s=5,
                   color="#252525", lw=0, alpha=0.55, zorder=5)
        ax.text(xi, 0.985, f"{row.k:.0f}/{row.n:.0f}",
                transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=4.9, color=FOCUS if b == "<45" else "#525252")
    ax.set_ylabel("$\\it{FGFR4}$ transcript\n(% of vCM nuclei)", fontsize=6.3,
                  labelpad=2, linespacing=1.25)
    ax.set_ylim(0, 0.62)
    ax.set_xticks(range(4))
    ax.set_xticklabels(TICK, fontsize=5.8)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.65, 3.65)
    ax.set_xlabel("eGFR", fontsize=6.3, labelpad=1)
    set_frame(ax, "open")


def draw_d(ax):
    """E7 + E8 accessibility by eGFR band."""
    ref = dn3.loc[dn3.band3 == "non-failing", "enh"].median()
    for xi, b in enumerate(BANDS):
        y = (dn3.loc[dn3.band3 == b, "enh"] / ref).dropna().values
        ax.scatter(xi + rng.uniform(-0.16, 0.16, len(y)), y, s=8, lw=0,
                   color=BCOL[b], zorder=3)
        ax.plot([xi - 0.32, xi + 0.32], [np.median(y)] * 2, color="#252525",
                lw=1.0, zorder=4)
    ax.axhline(1.0, color="#969696", lw=0.6, ls=(0, (3, 2)), zorder=1)
    g3 = [dn3.loc[dn3.band3 == b, "enh"].dropna() for b in BANDS[1:]]
    ax.text(0.02, 0.96, f"$P$ = {stats.kruskal(*g3).pvalue:.2f}",
            transform=ax.transAxes, ha="left", va="top", fontsize=5.8,
            color="#525252")
    ax.set_ylabel("$\\it{FGFR4}$ E7 + E8\n(÷ all 32 peaks,\n÷ non-failing median)",
                  fontsize=6.0, labelpad=2, linespacing=1.25)
    ax.set_ylim(0.45, 2.15)
    ax.set_xticks(range(4))
    ax.set_xticklabels(TICK, fontsize=5.8)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.65, 3.65)
    ax.set_xlabel("eGFR", fontsize=6.3, labelpad=1)
    set_frame(ax, "open")


def draw_e(fig, ax):
    """Identification and cardiac geometry."""
    ax.axhline(0.42, color="#969696", lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.plot([LVH_M, LVH_M], [0.14, 0.62], color="#969696", lw=0.6,
            ls=(0, (3, 2)), zorder=1)
    ax.plot([LVH_F, LVH_F], [0.50, 0.615], color="#969696", lw=0.5,
            ls=(0, (1, 2)), zorder=1)
    ax.text(LVH_M + 2, 0.617, "115 ♂", fontsize=5.2, color="#969696", va="bottom")
    ax.text(LVH_F - 2, 0.617, "95 ♀", fontsize=5.2, color="#969696", va="bottom",
            ha="right")
    for xx, yy, txt, ha, va in [(0.03, 0.04, "normal geometry", "left", "bottom"),
                                (0.03, 0.70, "concentric remodelling", "left", "top"),
                                (0.97, 0.04, "eccentric hypertrophy", "right", "bottom"),
                                (0.97, 0.74, "concentric hypertrophy\n(none in cohort)",
                                 "right", "top")]:
        ax.text(xx, yy, txt, transform=ax.transAxes, ha=ha, va=va, fontsize=5.4,
                color="#969696", linespacing=1.3)
    sub = pt.dropna(subset=["LVMI", "RWT"])
    cnorm = Normalize(20, 125)
    for nonisch, mk in [(True, "o"), (False, "s")]:
        m = sub.etio.str.startswith("Non") == nonisch
        ax.scatter(sub.loc[m, "LVMI"], sub.loc[m, "RWT"], marker=mk,
                   s=4 + 1.05 * sub.loc[m, "LVEDD"] ** 2,
                   c=sub.loc[m, "eGFR"], cmap="Reds_r", norm=cnorm,
                   edgecolors=np.where(sub.loc[m, "flag"], "#252525", "#969696"),
                   linewidths=np.where(sub.loc[m, "flag"], 1.1, 0.5), zorder=3)
    for pid in sub.index[sub.sex.eq("Female")]:
        ax.annotate("♀", (sub.loc[pid, "LVMI"], sub.loc[pid, "RWT"]),
                    textcoords="offset points", xytext=(0, 0), ha="center",
                    va="center", fontsize=5.2, color="#252525", zorder=5)
    OFFS = {"DTX093": (-4, 17), "DTX060": (-21, -5), "DTX087": (-20, 13)}
    for pid, (dx_, dy_) in OFFS.items():
        if pid not in sub.index:
            continue
        r = sub.loc[pid]
        ax.annotate(pid, (r.LVMI, r.RWT), textcoords="offset points",
                    xytext=(dx_, dy_), ha="center", fontsize=5.8, color=FOCUS,
                    arrowprops=dict(arrowstyle="-", lw=0.4, color="#bdbdbd",
                                    shrinkA=0, shrinkB=3))
    ax.set_xlim(45, 235)
    ax.set_ylim(0.14, 0.62)
    ax.set_xlabel("LV mass index (g m$^{-2}$), from linear dimensions", fontsize=6.3,
                  labelpad=2)
    ax.set_ylabel("relative wall thickness", fontsize=6.3, labelpad=2)
    hs = [plt.Line2D([], [], ls="", marker=m, mfc="#f0f0f0", mec="#969696",
                     mew=0.5, ms=4) for m in ("o", "s")]
    ax.legend(hs, ["non-ischaemic", "ischaemic"], loc="upper right",
              bbox_to_anchor=(1.0, 1.0), fontsize=5.6, handletextpad=0.3,
              borderpad=0.2, labelspacing=0.35, framealpha=0)
    apos = ax.get_position()
    cax = fig.add_axes([apos.x0 + apos.width * 0.07,
                        apos.y0 + apos.height * 0.885, apos.width * 0.26, 0.0068])
    cax.set_gid("panel_e_colourbar")
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=cnorm, cmap="Reds_r"), cax=cax,
                      orientation="horizontal", ticks=[25, 60, 120])
    cb.ax.set_title("eGFR", fontsize=5.4, pad=1.5)
    cb.ax.tick_params(length=2, width=0.5, labelsize=5.0, pad=1)
    cb.outline.set_linewidth(0.4)
    set_frame(ax, "open")


def draw_f(ax):
    """FGFR4 and PTH1R per donor."""
    ordp = pt.sort_values("eGFR").index
    y = np.arange(len(ordp))[::-1]
    fg = (pt.loc[ordp, "FGFR4_k"] / pt.loc[ordp, "rna_n"] * 100).values
    ph = pt.loc[ordp, "PTH1R_pct"].values
    ax.barh(y + 0.19, ph, height=0.34, lw=0, color="#9ecae1", zorder=3)
    ax.barh(y - 0.19, fg, height=0.34, lw=0,
            color=[(FOCUS if pt.loc[p, "flag"] else "#525252") for p in ordp],
            zorder=3)
    ax.set_xlim(0, 3.6)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{p}  {pt.loc[p, 'eGFR']:.0f}" for p in ordp], fontsize=5.2)
    for t, p in zip(ax.get_yticklabels(), ordp):
        if pt.loc[p, "flag"]:
            t.set_color(FOCUS)
    ax.set_ylim(-0.7, len(ordp) - 0.3)
    ax.tick_params(axis="y", length=0, pad=1)
    ax.set_xlabel("transcript (% of vCM nuclei)", fontsize=6.0, labelpad=2)
    hs2 = [plt.Rectangle((0, 0), 1, 1, fc=c, lw=0) for c in ("#525252", "#9ecae1")]
    leg = ax.legend(hs2, ["FGFR4", "PTH1R"], loc="lower right",
                    bbox_to_anchor=(1.02, 0.045), fontsize=5.6, handlelength=0.9,
                    handletextpad=0.35, borderpad=0.2, labelspacing=0.3,
                    framealpha=0)
    for t in leg.get_texts():
        italic(t)
    set_frame(ax, "open")
    ax.spines["left"].set_visible(False)


def letter(fig, ax, ch, dx, dy):
    """Draw a bold panel letter."""
    t = ax.text(dx, dy, ch, transform=ax.transAxes, ha="left", va="baseline",
                fontsize=8, fontweight="bold", color="#252525")
    t.set_gid(f"letter_{ch}")
    return t


def main():
    fig = plt.figure(figsize=(7.087, 7.95))
    outer = GridSpec(3, 1, figure=fig, height_ratios=[0.405, 0.470, 1.045],
                     hspace=0.40, left=0.088, right=0.980, top=0.972,
                     bottom=0.050)
    row_bcd = outer[1].subgridspec(1, 3, width_ratios=[1.34, 0.88, 0.80],
                                   wspace=0.56)
    row_ef = outer[2].subgridspec(1, 2, width_ratios=[1.28, 0.86], wspace=0.38)

    ax_a = fig.add_subplot(outer[0])
    ax_b = fig.add_subplot(row_bcd[0, 0])
    ax_c = fig.add_subplot(row_bcd[0, 1])
    ax_d = fig.add_subplot(row_bcd[0, 2])
    ax_e = fig.add_subplot(row_ef[0, 0])
    ax_f = fig.add_subplot(row_ef[0, 1])

    for ch, ax in zip("abcdef", (ax_a, ax_b, ax_c, ax_d, ax_e, ax_f)):
        ax.set_gid(f"panel_{ch}")

    draw_a(ax_a)
    draw_b(ax_b)
    draw_c(ax_c)
    draw_d(ax_d)
    draw_e(fig, ax_e)
    draw_f(ax_f)

    for ch, ax, dx, dy in [("a", ax_a, -0.090, 1.04), ("b", ax_b, -0.240, 1.05),
                           ("c", ax_c, -0.300, 1.05), ("d", ax_d, -0.340, 1.05),
                           ("e", ax_e, -0.165, 1.03), ("f", ax_f, -0.420, 1.03)]:
        letter(fig, ax, ch, dx, dy)

    # Methods: the tables are those the two source scripts read, from data/derived.
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / "Figure_4"
    fig.savefig(stem.with_suffix(".svg"))
    fig.savefig(stem.with_suffix(".png"), dpi=400)
    plt.close(fig)
    print(f"wrote {stem}.svg (180 x {7.95 * 25.4:.1f} mm)")


if __name__ == "__main__":
    main()
