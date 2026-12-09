#!/usr/bin/env python3
"""Draw Supplementary Figures 4 (cohort characteristics) and 5 (mineral-marker sensitivity analyses), each as one flat figure.

Reads data/visits.csv and data/lab_linked_v2.csv, which are not in the public repository.

Pictures saved by figure1.py and figureS1.py are pasted, then swapped for their
standalone SVGs by vector_svg.replace_pasted_panels. The other panels are drawn
onto the canvas.

    Supplementary Figure 4  a, b, c  <- figure1.py panel_b, panel_c, panel_d
    Supplementary Figure 5  a, b     <- figureS1.py panel_a, panel_b
                            c        <- figure2.panel_c
                            d, e, f  <- drawn in supp_fgf23_and_pth

Usage:  python3 supplementary_figures_clinical.py [OUTDIR] [4] [5]

Writes Supplementary_Figure_4 and Supplementary_Figure_5 (.svg and .png) to
OUTDIR, by default this folder.
"""
from __future__ import annotations

import sys
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import submission_figures as SF  # noqa: E402
from kipanel import mm_figure  # noqa: E402
from vector_svg import replace_pasted_panels  # noqa: E402

OUT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
PANELS = SF.OUT          # outputs/figures, where the per-panel SVGs are written


def write(fig, size, name, pasted):
    """Save, then swap each pasted picture for the panel's own vector SVG."""
    plt.rcParams["svg.fonttype"] = "none"
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / name
    fig.savefig(stem.with_suffix(".svg"))
    fig.savefig(stem.with_suffix(".png"), dpi=400)
    plt.close(fig)
    if pasted:
        replace_pasted_panels(stem.with_suffix(".svg"), pasted)
    print(f"wrote {stem}.svg ({size[0]:.0f} x {size[1]:.0f} mm)")


def supp_cohort_characteristics():
    """Cohort characteristics: figure1.py panel_b, panel_c and panel_d.

    The canvas height is set before pasting, as paste() places pictures in figure fractions.
    """
    W, gap, top, pad = 180.0, 4.0, 7.0, 8.0
    wa = (W - 6.0 - gap) / 2
    ASPECT = {"Figure1b": 0.714, "Figure1c": 0.893, "Figure1d": 0.714}
    row1 = top + wa * max(ASPECT["Figure1b"], ASPECT["Figure1c"])
    y2 = row1 + pad
    size = (W, y2 + wa * ASPECT["Figure1d"] + 6.0)

    fig = mm_figure(*size)
    SF.PASTED.clear()
    SF.paste(fig, size, PANELS / "Figure1b.png", 3.0, top, wa)
    SF.paste(fig, size, PANELS / "Figure1c.png", 3.0 + wa + gap, top, wa)
    SF.paste(fig, size, PANELS / "Figure1d.png", (W - wa) / 2, y2, wa)
    for ch, (x, yy) in zip("abc", [(1.0, 3.0), (1.0 + wa + gap, 3.0),
                                   ((W - wa) / 2 - 2.0, y2 - 4.0)]):
        SF.letter(fig, size, ch, x, yy)
    write(fig, size, "Supplementary_Figure_4", list(SF.PASTED))
    SF.PASTED.clear()


def supp_fgf23_and_pth():
    """Sensitivity analyses of the mineral-marker associations.

        a, b  <- figureS1.py panels, pasted then swapped for their vector SVGs
        c     <- figure2.panel_c
        d     <- PTH and LV mass index across analyses
        e     <- PTH ranges
        f     <- diastolic function
    """
    import numpy as np
    import pandas as pd
    import figure2 as F2
    import prep

    W, wa = 180.0, 86.0
    size = (W, 172.0)
    qc = prep.echo_qc(prep.load_visits())[1]

    fig = mm_figure(*size)
    SF.PASTED.clear()
    SF.paste(fig, size, PANELS / "FigureS1a.png", 3.0, 6.0, wa)
    SF.paste(fig, size, PANELS / "FigureS1b.png", 93.0, 6.0, wa)

    # ---- c ----
    ax = SF.axes_mm(fig, size, 26.0, 84.3, 66.0, 89.9)
    ax.set_gid("panel_c")
    F2.panel_c(ax, qc)
    SF.title(ax, "Across visits and patient comparison", size=7.1)
    SF.ytick_marks(ax)
    SF.restyle(ax, ytick=5.6, xtick=5.2, xlabel=5.9)
    ax.set_xticks(range(-4, 5))
    ax.set_xticklabels([f"{v}".replace("-", "−") for v in range(-4, 5)])

    # ---- d ----
    spec = pd.read_csv(SF.TABLES / "09_table_s4d.csv").set_index("Specification")
    ax = SF.axes_mm(fig, size, 128.0, 171.0, 66.0, 113.5)
    ax.set_gid("panel_d")
    ys = np.arange(len(SF.S2A_ROWS))[::-1]
    ax.axvline(0, ls=(0, (2, 2)), lw=0.5, color=SF.DASH, zorder=1)
    for y, (key, _) in zip(ys, SF.S2A_ROWS):
        r = spec.loc[key]
        colour = SF.PRIMARY if key in ("Primary model", "Normal LV geometry") else "#6E6E6E"
        ax.errorbar(r.estimate, y, xerr=[[r.estimate - r.ci_low], [r.ci_high - r.estimate]],
                    fmt="o", ms=2.6, mew=0.4, mec="white", elinewidth=0.9, capsize=1.6,
                    capthick=0.9, color=colour, zorder=3)
    ax.set_yticks(ys)
    ax.set_yticklabels([label for _, label in SF.S2A_ROWS])
    ax.set_ylim(-0.6, len(SF.S2A_ROWS) - 0.4)
    ax.set_xlim(min(-1.0, spec["ci_low"].min() - 0.8),
                max(27.0, spec["ci_high"].max() + 0.8))
    ax.set_xticks([0, 5, 10, 15, 20, 25])
    ax.set_xlabel("Change in LV mass index (g/m²) per 10-fold PTH", color=SF.TEXT)
    SF.forest_frame(ax)
    SF.restyle(ax, ytick=5.6, xtick=5.2, xlabel=5.6)
    ax.set_title("PTH and LVMI across analyses", fontsize=6.6, fontweight="bold",
                 color=SF.TITLE_COLOUR, pad=5)

    # ---- e ----
    curve = pd.read_csv(SF.TABLES / "05_spline_curve.csv")
    contrasts = pd.read_csv(SF.TABLES / "05_spline_contrasts.csv")
    histogram = pd.read_csv(SF.TABLES / "05_pth_histogram.csv")
    xs = curve["log10_pth"].to_numpy()
    ax = SF.axes_mm(fig, size, 30.0, 62.0, 124.0, 157.0)
    ax.set_gid("panel_e")
    ax.xaxis.grid(True, color=SF.GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.axhline(0, ls=(0, (3, 3)), lw=0.6, color=SF.DASH, zorder=1)
    ax.fill_between(xs, curve["ci_low"], curve["ci_high"], color=SF.PRIMARY,
                    alpha=0.14, lw=0, zorder=2)
    ax.plot(xs, curve["difference"], color=SF.PRIMARY, lw=1.2, zorder=3)
    for _, r in contrasts.iterrows():
        ax.errorbar(np.log10(r.pth_pg_ml), r.estimate,
                    yerr=[[r.estimate - r.ci_low], [r.ci_high - r.estimate]],
                    fmt="o", ms=2.8, mew=0, elinewidth=0.9, color=SF.PRIMARY, zorder=4)
    ax.plot(np.log10(65), 0, "o", ms=2.8, mfc="white", mec=SF.PRIMARY, mew=0.8, zorder=4)
    xlim = (xs[0], np.log10(SF.S2B_TICKS[-1]) + 0.01)
    ax.set_xticks(np.log10(SF.S2B_TICKS))
    ax.set_xlim(*xlim)
    ax.set_ylabel("Difference in LV mass index (g/m²)\nvs PTH 65 pg/ml",
                  fontsize=5.6, color=SF.TEXT)
    ax.tick_params(axis="both", labelsize=5.4, colors=SF.TEXT, width=0.6,
                   length=2.2, color=SF.GREY)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.6)
        ax.spines[side].set_color(SF.GREY)
    plt.setp(ax.get_xticklabels(), visible=False)
    ax.set_title("LV mass index across PTH value ranges", fontsize=6.3,
                 fontweight="bold", color=SF.TITLE_COLOUR, pad=7)
    below = SF.axes_mm(fig, size, 30.0, 62.0, 158.5, 163.0)
    below.set_gid("panel_e_strip")
    below.bar(histogram["log10_pth_left"], histogram["count"],
              width=histogram["log10_pth_right"] - histogram["log10_pth_left"],
              align="edge", color=SF.LIGHT_GREY, alpha=0.55)
    below.set_yticks([])
    below.set_xticks(np.log10(SF.S2B_TICKS))
    below.set_xlim(*xlim)
    below.set_xticklabels([str(v) for v in SF.S2B_TICKS], fontsize=5.4, color=SF.TEXT)
    below.set_xlabel("PTH (pg/ml, log scale)", fontsize=5.8, color=SF.TEXT)
    below.tick_params(axis="x", width=0.6, length=2.2, color=SF.GREY)
    for spine in below.spines.values():
        spine.set_visible(False)

    # ---- f ----
    diastolic = pd.read_csv(SF.TABLES / "06_table_s4c.csv")
    diastolic = diastolic[(diastolic["Exposure"] == "PTH")
                          & (diastolic["Covariates"] == "primary")].set_index("Outcome")
    ax = SF.axes_mm(fig, size, 115.0, 163.2, 124.0, 156.7)
    ax.set_gid("panel_f")
    ax.axvline(0, ls=(0, (3, 3)), lw=0.9, color=SF.DASH, zorder=1)
    for outcome, _, y in SF.ROWS_4D:
        r = diastolic.loc[outcome]
        ax.errorbar(r.estimate, y, xerr=[[r.estimate - r.ci_low], [r.ci_high - r.estimate]],
                    fmt="o", ms=3.8, mew=0, elinewidth=1.4, capsize=2.0, capthick=1.4,
                    color=SF.GREY, zorder=3)
    ax.set_yticks([y for _, _, y in SF.ROWS_4D])
    ax.set_yticklabels([label for _, label, _ in SF.ROWS_4D])
    ax.set_ylim(1.3, 5.5)
    ax.set_xticks([-1.0, -0.5, 0.0, 0.5])
    ax.set_xticklabels(["−1.0", "−0.5", "0.0", "0.5"])
    ax.set_xlabel("Standardized change per 10-fold PTH", color=SF.TEXT)
    SF.forest_frame(ax)
    SF.restyle(ax, ytick=6.2, xtick=5.8, xlabel=6.0)
    SF.title(ax, "Diastolic function", size=7.1)

    for ch, (lx, ly) in zip("abcdef",
                            [(1.0, 2.0), (91.0, 2.0), (1.0, 60.0),
                             (91.0, 60.0), (1.0, 118.0), (91.0, 118.0)]):
        SF.letter(fig, size, ch, lx, ly)
    write(fig, size, "Supplementary_Figure_5", list(SF.PASTED))
    SF.PASTED.clear()


BUILDERS = {"4": supp_cohort_characteristics, "5": supp_fgf23_and_pth}


def main():
    for key in (sys.argv[2:] or list(BUILDERS)):
        BUILDERS[key]()


if __name__ == "__main__":
    main()
