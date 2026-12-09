#!/usr/bin/env python3
"""Controls for panel_pth1r_induction.py: ambient RNA and library depth in the same nuclei and donors.

a   percentage of cardiomyocyte nuclei carrying each transcript
      DCN      stromal ambient load
      RGS5     mural ambient load
      NOTCH3   mural; at PTH1R's detection level in non-failing hearts
      PTH1R    the gene
      ALB      not expressed in heart (floor)
b   median library size per donor

RYR2 was measured and is not drawn: it is saturated (99.7% against 99.0%).
The tests are printed to the console, not drawn on the axes.

Source: data/sc_cm_ambient_panel.tsv, written by
epigenomics/scripts/fetch_13_cm_ambient_panel.py.

    python3 panel_pth1r_controls.py [data_dir] [work_dir]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from house import (DOT_EC, FS_AB, FS_TINY, FS_TITLE, HAIR, INK, SUBTLE,  # noqa: E402
                   axes_mm, frame, mm_figure, plt)


def _beside(name):
    here = Path(__file__).resolve().parent
    for cand in (here, here.parent):
        if (cand / name).is_dir():
            return cand / name
    return here.parent / name


DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else _beside("data")
WORK = Path(sys.argv[2]) if len(sys.argv) > 2 else _beside("work")
TITLE_COLOUR = "#2E3192"
HL_BAND = "#fcdd8f"
plt.rcParams["svg.fonttype"] = "none"

STUDY = "65badd7a-9262-4fd1-9ce2-eb5dc0ca8039"
COL_NF, COL_CM, FOCUS = "#969696", "#08519c", "#a50f15"
#: Ordered by abundance.
GENES = ["DCN", "RGS5", "NOTCH3", "PTH1R", "ALB"]
ROLE = {"DCN": "stromal\nambient", "RGS5": "mural\nambient",
        "NOTCH3": "mural, matched\nto PTH1R", "PTH1R": "the gene",
        "ALB": "floor\n(not in heart)"}
MIN_CELLS = 50
FL = 0.004                      # the zero row


def main():
    # Methods
    # 1. DCN, RGS5, NOTCH3, PTH1R and ALB counted in the same cardiomyocyte
    #    nuclei of primary human heart cells in CELLxGENE Census
    #    (data/sc_cm_ambient_panel.tsv).
    # 2. One dataset, the only one with a non-failing and a non-ischaemic
    #    cardiomyopathy arm on the same chemistry; cardiomyopathy is dilated,
    #    arrhythmogenic right ventricular and non-compaction.
    # 3. One point per donor, its area the cardiomyocytes counted; donors with
    #    fewer than 50 cardiomyocytes are left out. Bars are arm medians.
    # 4. Panel b is each donor's median raw library size over the same nuclei.
    # 5. Tests are two-sided donor-level Mann-Whitney on the per-donor values.
    a = pd.read_csv(DATA / "sc_cm_ambient_panel.tsv", sep="\t")
    a = a[(a.n_cells >= MIN_CELLS) & (a.dataset == STUDY)].copy()
    a["grp"] = np.where(a.disease == "normal", "nf", "cm")

    rng = np.random.default_rng(0)
    size = (132.0, 72.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 18.0, 90.0, 18.0, 46.0)
    axd = axes_mm(fig, size, 108.0, 126.0, 18.0, 46.0)
    ax.set_gid("panel_a_detection")
    axd.set_gid("panel_b_depth")

    n_nf = a[a.grp == "nf"].donor.nunique()
    n_cm = a[a.grp == "cm"].donor.nunique()

    for gi, gene in enumerate(GENES):
        if gene == "PTH1R":
            ax.axvspan(gi - 0.46, gi + 0.46, color=HL_BAND, alpha=0.5, lw=0,
                       zorder=0)
        u = a[a.gene == gene]
        for side, arm in ((-0.17, "nf"), (0.17, "cm")):
            g = u[u.grp == arm]
            y = np.where(g.pct_pos.to_numpy(float) <= 0, FL,
                         g.pct_pos.to_numpy(float))
            ax.scatter(gi + side + rng.uniform(-0.075, 0.075, len(y)), y,
                       s=np.clip(g.n_cells.to_numpy(float) / 110.0, 3.5, 26),
                       marker="o",
                       facecolor=(COL_NF if arm == "nf"
                                  else (FOCUS if gene == "PTH1R" else COL_CM)),
                       edgecolors=DOT_EC, linewidths=0.2, alpha=0.9, zorder=3)
            ax.plot([gi + side - 0.14, gi + side + 0.14],
                    [float(np.median(y))] * 2, color=INK, lw=1.0, zorder=5)
        ax.text(gi, -0.085, ROLE[gene], transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=FS_TINY - 0.5, color=SUBTLE,
                linespacing=1.25)

    ax.set_yscale("log")
    ax.set_ylim(FL * 0.55, 160)
    ax.set_yticks([FL, 0.1, 1, 10, 100])
    ax.set_yticklabels(["0", "0.1", "1", "10", "100"], fontsize=FS_TINY)
    ax.set_ylabel("cardiomyocyte nuclei with transcript (%)", fontsize=FS_AB,
                  color=INK)
    ax.set_xticks(range(len(GENES)))
    ax.set_xticklabels(GENES, fontsize=FS_AB, color=INK, fontstyle="italic")
    ax.set_xlim(-0.6, len(GENES) - 0.4)
    ax.grid(axis="y", color=HAIR, lw=0.3, alpha=0.85, zorder=0)
    frame(ax)
    ax.tick_params(labelsize=FS_TINY)

    # One depth value per donor.
    dep = a.groupby(["donor", "grp"], as_index=False).median_raw_sum.first()
    for xi, arm in enumerate(("nf", "cm")):
        g = dep[dep.grp == arm]
        axd.scatter(xi + rng.uniform(-0.16, 0.16, len(g)), g.median_raw_sum,
                    s=9, marker="o", facecolor=COL_NF if arm == "nf" else COL_CM,
                    edgecolors=DOT_EC, linewidths=0.2, alpha=0.9, zorder=3)
        axd.plot([xi - 0.30, xi + 0.30], [g.median_raw_sum.median()] * 2,
                 color=INK, lw=1.0, zorder=5)
    axd.set_xticks([0, 1])
    axd.set_xticklabels(["non-\nfailing", "cardio-\nmyopathy"],
                        fontsize=FS_TINY, color=INK, linespacing=1.3)
    axd.set_xlim(-0.72, 1.72)
    axd.set_yscale("log")
    axd.yaxis.set_major_locator(plt.FixedLocator([2000, 5000, 10000]))
    axd.yaxis.set_minor_locator(plt.NullLocator())
    axd.set_yticklabels(["2 000", "5 000", "10 000"], fontsize=FS_TINY)
    axd.set_ylabel("median library size\n(counts per nucleus)", fontsize=FS_AB,
                   color=INK, linespacing=1.3)
    axd.grid(axis="y", color=HAIR, lw=0.3, alpha=0.85, zorder=0)
    frame(axd)
    axd.tick_params(labelsize=FS_TINY)

    handles = [plt.Line2D([], [], ls="", marker="o", mfc=COL_NF, mec=DOT_EC,
                          mew=0.2, ms=3.4),
               plt.Line2D([], [], ls="", marker="o", mfc=COL_CM, mec=DOT_EC,
                          mew=0.2, ms=3.4)]
    leg = fig.legend(handles, [f"non-failing ({n_nf} donors)",
                               f"non-ischaemic cardiomyopathy ({n_cm} donors)"],
                     loc="lower left", ncol=2, frameon=False, fontsize=FS_TINY,
                     handlelength=1.0, handletextpad=0.35, columnspacing=1.6,
                     borderpad=0.0,
                     bbox_to_anchor=(18.0 / size[0], 1 - 63.5 / size[1]))
    for t in leg.get_texts():
        t.set_color(SUBTLE)

    fig.text(0.5, 1 - 6.0 / size[1],
             "Neither ambient RNA nor library depth accounts for the PTH1R "
             "difference",
             fontsize=FS_TITLE, color=TITLE_COLOUR, ha="center", va="baseline")
    for x_mm, ch in ((4.0, "a"), (94.0, "b")):
        fig.text(x_mm / size[0], 1 - 17.0 / size[1], ch, ha="left",
                 va="baseline", fontsize=8, fontweight="bold", color=INK)

    WORK.mkdir(parents=True, exist_ok=True)
    stem = "panel_pth1r_controls"
    fig.savefig(WORK / f"{stem}.svg")
    fig.savefig(WORK / f"{stem}.png", dpi=600)
    plt.close(fig)

    print(f"{'quantity':10s} {'nf n':>5s} {'cm n':>5s} {'nf med':>10s} "
          f"{'cm med':>10s} {'fold':>6s} {'P':>10s}")
    for gene in GENES:
        u = a[a.gene == gene]
        nf, cm = u[u.grp == "nf"].pct_pos, u[u.grp == "cm"].pct_pos
        print(f"{gene:10s} {nf.size:5d} {cm.size:5d} {nf.median():10.3f} "
              f"{cm.median():10.3f} {cm.median() / nf.median():6.2f} "
              f"{stats.mannwhitneyu(cm, nf).pvalue:10.4g}")
    dn, dc = (dep[dep.grp == "nf"].median_raw_sum,
              dep[dep.grp == "cm"].median_raw_sum)
    print(f"{'depth':10s} {dn.size:5d} {dc.size:5d} {dn.median():10.0f} "
          f"{dc.median():10.0f} {dc.median() / dn.median():6.2f} "
          f"{stats.mannwhitneyu(dc, dn).pvalue:10.4g}")
    print(f"wrote {WORK / stem}.svg")


if __name__ == "__main__":
    main()
