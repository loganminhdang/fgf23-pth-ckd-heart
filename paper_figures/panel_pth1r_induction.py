#!/usr/bin/env python3
"""PTH1R detection in cardiomyocytes, non-failing against non-ischaemic cardiomyopathy.

Drawn within one CELLxGENE Census dataset, 65badd7a, the only one with both arms
on the same chemistry at the same depth; a pooled contrast would confound
condition with study. Controls are drawn by panel_pth1r_controls.py.

Source: data/sc_cm_ambient_panel.tsv, written by
epigenomics/scripts/fetch_13_cm_ambient_panel.py.

    python3 panel_pth1r_induction.py [data_dir] [work_dir]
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
    """Find data/ or work/ beside this script or one level up."""
    here = Path(__file__).resolve().parent
    for cand in (here, here.parent):
        if (cand / name).is_dir():
            return cand / name
    return here.parent / name


DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else _beside("data")
WORK = Path(sys.argv[2]) if len(sys.argv) > 2 else _beside("work")
TITLE_COLOUR = "#2E3192"
plt.rcParams["svg.fonttype"] = "none"

#: The one dataset carrying both arms on one chemistry.
STUDY = "65badd7a-9262-4fd1-9ce2-eb5dc0ca8039"
COL_NF, COL_CM = "#969696", "#a50f15"
#: Donors with fewer cardiomyocytes give unstable rates.
MIN_CELLS = 50


def main():
    # Methods
    # 1. PTH1R counts in cardiomyocyte nuclei of primary human heart cells in
    #    CELLxGENE Census (data/sc_cm_ambient_panel.tsv).
    # 2. One dataset, as above.
    # 3. Cardiomyopathy is dilated, arrhythmogenic right ventricular and
    #    non-compaction together.
    # 4. One point per donor, its area the cardiomyocytes counted; donors with
    #    fewer than 50 cardiomyocytes are left out. Bars are arm medians.
    # 5. Fold change is of arm medians; the test is a two-sided donor-level
    #    Mann-Whitney.
    a = pd.read_csv(DATA / "sc_cm_ambient_panel.tsv", sep="\t")
    a = a[(a.gene == "PTH1R") & (a.n_cells >= MIN_CELLS)
          & (a.dataset == STUDY)].copy()
    a["grp"] = np.where(a.disease == "normal", "nf", "cm")

    rng = np.random.default_rng(0)
    size = (62.0, 64.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 16.0, 57.0, 16.0, 46.0)
    ax.set_gid("panel_pth1r_induction")

    meds, counts = {}, {}
    for xi, arm in enumerate(("nf", "cm")):
        g = a[a.grp == arm]
        y = g.pct_pos.to_numpy(float)
        ax.scatter(xi + rng.uniform(-0.16, 0.16, len(y)), y,
                   s=np.clip(g.n_cells.to_numpy(float) / 90.0, 5, 34),
                   marker="o", facecolor=COL_NF if arm == "nf" else COL_CM,
                   edgecolors=DOT_EC, linewidths=0.25, alpha=0.9, zorder=3)
        meds[arm] = float(np.median(y))
        counts[arm] = g.donor.nunique()
        ax.plot([xi - 0.30, xi + 0.30], [meds[arm]] * 2, color=INK, lw=1.2,
                zorder=5)

    nf, cm = a[a.grp == "nf"].pct_pos, a[a.grp == "cm"].pct_pos
    p = stats.mannwhitneyu(cm, nf).pvalue
    fold = meds["cm"] / meds["nf"]

    top = float(a.pct_pos.max())
    y1, y2 = top * 1.45, top * 1.95
    ax.plot([0, 0, 1, 1], [y1, y2, y2, y1], color=INK, lw=0.5, zorder=4)
    ax.text(0.5, y2 * 1.12, f"{fold:.1f}×   P = {p:.3f}", ha="center",
            va="bottom", fontsize=FS_AB, color=INK)

    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"non-failing\nn = {counts['nf']}",
                        f"non-ischaemic\ncardiomyopathy\nn = {counts['cm']}"],
                       fontsize=FS_AB, color=INK, linespacing=1.4)
    ax.set_xlim(-0.62, 1.62)
    ax.set_yscale("log")
    ax.set_ylim(0.22, top * 2.9)
    ax.yaxis.set_major_locator(plt.FixedLocator([0.3, 1, 3, 10]))
    ax.yaxis.set_minor_locator(plt.NullLocator())
    ax.set_yticklabels(["0.3", "1", "3", "10"], fontsize=FS_TINY)
    ax.set_ylabel("cardiomyocyte nuclei with PTH1R (%)", fontsize=FS_AB,
                  color=INK)
    ax.grid(axis="y", color=HAIR, lw=0.3, alpha=0.85, zorder=0)
    frame(ax)
    ax.tick_params(labelsize=FS_TINY)

    fig.text(0.5, 1 - 6.0 / size[1], "PTH1R is induced in cardiomyocytes",
             fontsize=FS_TITLE, color=TITLE_COLOUR, ha="center", va="baseline")

    WORK.mkdir(parents=True, exist_ok=True)
    stem = "panel_pth1r_induction"
    fig.savefig(WORK / f"{stem}.svg")
    fig.savefig(WORK / f"{stem}.png", dpi=600)
    plt.close(fig)
    print(f"non-failing median {meds['nf']:.3f}% (n={counts['nf']}), "
          f"cardiomyopathy {meds['cm']:.3f}% (n={counts['cm']}), "
          f"{fold:.2f}x, P = {p:.4g}")
    print(f"wrote {WORK / stem}.svg")


if __name__ == "__main__":
    main()
