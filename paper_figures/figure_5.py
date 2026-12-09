#!/usr/bin/env python3
"""Draw six panels on one canvas from the clinical figure modules and new_panels.py.

    a  submission_figures.flow_panel   participant flow
    b  figure2.panel_d                 assay sensitivity
    c  markers against LV mass index (04_table_s3a.csv)
    d  PTH minus FGF23 (04_figure3b.csv)
    e  new_panels.fig_5e               PTH and phosphate mutually adjusted
    f  new_panels.fig_5f               PTH1R by cell type

Panels a to d use the clinical style (kipanel), e and f use house.py. rcParams are
read when an artist is created, so a to d are drawn before house.py is imported.

Usage:  python3 figure_5.py [OUTDIR]

Writes Figure_5_panels_a_to_e.svg and .png to OUTDIR (default: this folder).
"""
from __future__ import annotations

import sys
import pathlib

HERE = pathlib.Path(__file__).resolve().parent


def _find(name, *rel):
    """Find the folder holding `name`, walking up from this script."""
    bases = [HERE, *HERE.parents[:4]]
    for base in bases:
        for r in ("",) + rel:
            cand = base / r if r else base
            if (cand / name).is_file():
                return cand
    raise SystemExit(f"could not find {name}; looked in {rel} from {HERE}")


CLIN = _find("submission_figures.py", "figures", "fgf23-pth-ckd-heart/figures")
NC = _find("new_panels.py", "paper_figures", "scripts")
sys.path.insert(0, str(CLIN))
sys.path.insert(0, str(NC))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402

import submission_figures as SF  # noqa: E402
import figure2 as F2  # noqa: E402
import kipanel as KP  # noqa: E402

OUT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
SIZE = (180.0, 196.0)


def axes_mm(fig, x0, x1, top, bottom):
    """Axes spanning x0-x1 mm from the left and top-bottom mm from the top."""
    w, h = SIZE
    return fig.add_axes([x0 / w, 1 - bottom / h, (x1 - x0) / w, (bottom - top) / h])


def block(ox, oy):
    """Return an axes_mm bound to a panel origin."""
    def place(fig, x0, x1, top, bottom):
        return axes_mm(fig, ox + x0, ox + x1, oy + top, oy + bottom)
    return place


def ftext(fig, ox, oy, x, y, s, **kw):
    """fig.text in mm against this canvas, offset to a panel origin."""
    return fig.text((ox + x) / SIZE[0], 1 - (oy + y) / SIZE[1], s, **kw)


def letter(fig, ch, x, y):
    t = fig.text(x / SIZE[0], 1 - y / SIZE[1], ch, fontsize=8, fontweight="bold",
                 va="top", ha="left", color="#252525")
    t.set_gid(f"letter_{ch}")
    return t


# Panel origins, mm from the top-left of the canvas.
ORIGIN = {"a": (2.0, 6.0), "b": (90.0, 6.0), "c": (90.0, 44.0),
          "d": (2.0, 96.0), "e": (88.0, 94.0), "f": (46.0, 148.0)}


# ------------------------------------------------- a to d: clinical repo ---
def draw_clinical(fig):
    """Panels a to d, in the clinical repo's own style."""
    # a: the participant flow chart.
    ox, oy = ORIGIN["a"]
    ax = block(ox, oy)(fig, 2.0, 78.0, 2.0, 86.0)
    ax.set_gid("panel_a")
    SF.flow_panel(ax, pd.read_csv(SF.TABLES / "figure1a_flow.csv"))

    # b: assay sensitivity; panel_d reads its own table.
    ox, oy = ORIGIN["b"]
    ax = block(ox, oy)(fig, 26.0, 82.0, 5.0, 29.8)
    ax.set_gid("panel_b")
    F2.panel_d(ax)
    SF.title(ax, "Sensitivity to assay", size=7.1)
    SF.ytick_marks(ax)
    SF.restyle(ax, ytick=5.6, xtick=5.2, xlabel=5.9)

    # c: markers against LV mass index.
    ox, oy = ORIGIN["c"]
    a = pd.read_csv(SF.TABLES / "04_table_s3a.csv")
    a = a[a["Marker"] != "eGFR"].sort_values("estimate", ascending=False)
    rows = [(r.Marker, r.estimate, r.ci_low, r.ci_high,
             KP.ACCENT if r.Marker == "FGF23" else
             KP.PRIMARY if r.Marker == "PTH" else KP.NEUTRAL)
            for r in a.itertuples()][::-1]
    ax = block(ox, oy)(fig, 32.0, 66.0, 4.0, 35.5)
    ax.set_gid("panel_c")
    KP.forest(ax, rows, "Change in LV mass index (g/m²) per SD", "")
    ax.set_xticks([-5.0, -2.5, 0.0, 2.5, 5.0])
    ax.set_xticklabels(["−5.0", "−2.5", "0.0", "2.5", "5.0"])
    SF.ytick_marks(ax)
    SF.restyle(ax, ytick=6.0, xtick=6.0, xlabel=6.2)

    # d: PTH minus FGF23.
    ox, oy = ORIGIN["d"]
    b = pd.read_csv(SF.TABLES / "04_figure3b.csv")
    rows = [(r.Observations, r.difference, r.ci_low, r.ci_high, KP.PRIMARY)
            for r in b.itertuples()]
    ax = block(ox, oy)(fig, 36.0, 70.0, 4.0, 41.3)
    ax.set_gid("panel_d")
    KP.forest(ax, rows,
              "Difference in effect, PTH minus FGF23 (g/m² per SD)", "")
    SF.ytick_marks(ax)
    SF.restyle(ax, ytick=6.0, xtick=6.0, xlabel=6.2)


# -------------------------------------------------- e, f: house.py style ---
def draw_house(fig):
    """Panels e and f, in house.py's style (imported here because it writes rcParams)."""
    import new_panels as NP
    # new_panels reads sys.argv at import; pin DATA to the tables beside it.
    if (NC / "data").is_dir():
        NP.DATA = NC / "data"
    from house import (DOT_EC, FS_AB, FS_TINY, FS_TITLE, HAIR, INK, LW_REF,
                       NEUTRAL, PRIMARY, SUBTLE, ci_row, frame, restyle,
                       ytick_marks)
    TITLE_COLOUR = NP.TITLE_COLOUR   # defined in new_panels, not house

    # e: mutual adjustment, one sub-axis per marker.
    ox, oy = ORIGIN["e"]
    place = block(ox, oy)
    c = pd.read_csv(NP.DATA / "Fig5e_supp_table9.tsv", sep="\t")
    c = c[c["Outcome"].isin(NP.ROWS_5E)]
    limit = max(0.8, 1.05 * float(c[["ci_low", "ci_high"]].abs().max().max()))
    for j, marker in enumerate(NP.MARKERS_5E):
        x0 = 30.0 + j * 27.0
        ax = place(fig, x0, x0 + 24.0, 8.0, 32.0)
        ax.set_gid(f"panel_e_{marker.lower()}")
        colour = PRIMARY if marker == "PTH" else NEUTRAL
        for x in (-0.5, 0.5):
            ax.axvline(x, color=HAIR, lw=0.35, zorder=0)
        ax.axvline(0, ls=(0, (2.5, 2)), lw=LW_REF, color=SUBTLE, zorder=1)
        for r in c[c["Marker"] == marker].itertuples():
            ci_row(ax, NP.ROWS_5E[r.Outcome], r.estimate, r.ci_low, r.ci_high, colour)
        ax.set_xlim(-limit, limit)
        ax.set_xticks([-0.5, 0, 0.5])
        ax.set_xticklabels(["−0.5", "0", "0.5"])
        ax.set_ylim(1.0, 5.9)
        ax.set_yticks(list(NP.ROWS_5E.values()))
        ax.set_yticklabels(list(NP.ROWS_5E) if j == 0 else [])
        ax.set_title(marker, loc="center", fontsize=5.3, color=INK, pad=3)
        ax.spines["left"].set_visible(False)
        ax.grid(axis="x", color=HAIR, lw=0.35, alpha=0.9)
        frame(ax)
        ytick_marks(ax)
        restyle(ax, ytick=4.6, xtick=5.4)
    ftext(fig, ox, oy, (30.0 + 81.0) / 2, 37.2, "Change (mm) per SD of marker",
          ha="center", va="center", fontsize=6.2, color=INK)
    ftext(fig, ox, oy, 30.0, 40.6,
          "PTH and phosphate in one model; 523 echocardiograms, 200 patients",
          fontsize=FS_TINY, color=SUBTLE, ha="left", va="baseline")

    # f: PTH1R across cell types.
    ox, oy = ORIGIN["f"]
    place = block(ox, oy)
    t = pd.read_csv(NP.DATA / "celltype_detection.csv")
    t = t[t["cell_type__ontology_label"] != "cell"]
    t = t.sort_values("PTH1R_pct", ascending=True).reset_index(drop=True)
    labels = [NP.SHORT.get(c, c) for c in t["cell_type__ontology_label"]]
    pct = t["PTH1R_pct"].to_numpy(float)
    mean = t["PTH1R_mean"].to_numpy(float)
    yy = np.arange(len(t))

    ax = place(fig, 34.0, 48.0, 9.6, 42.0)
    ax.set_gid("panel_f")
    for i, cell in enumerate(t["cell_type__ontology_label"]):
        if cell in NP.MURAL:
            ax.axhspan(i - 0.46, i + 0.46, color=NP.HL_BAND, alpha=0.55, lw=0, zorder=0)
    norm, cmap = Normalize(0, float(np.nanmax(mean))), plt.get_cmap("Blues")
    ax.scatter(np.zeros(len(t)), yy, s=pct / 100.0 * 56.0,
               c=[cmap(norm(v)) for v in mean], edgecolors=DOT_EC,
               linewidths=0.25, zorder=3)
    ax.set_xticks([0])
    ax.set_xticklabels(["PTH1R"], fontsize=FS_AB, color=INK, fontstyle="italic")
    ax.set_yticks(yy)
    ax.set_yticklabels(labels, fontsize=FS_AB, color=INK)
    ax.set_xlim(-0.8, 0.8)
    ax.set_ylim(-0.7, len(t) - 0.3)
    ax.grid(color=HAIR, lw=0.3, alpha=0.85, zorder=0)
    frame(ax)
    for i, n in enumerate(t["n_nuclei"]):
        ax.text(1.10, i, f"{int(n):,}".replace(",", " "),
                transform=ax.get_yaxis_transform(), fontsize=FS_TINY,
                color=SUBTLE, ha="left", va="center")
    ax.text(1.10, len(t) - 0.25, "nuclei", transform=ax.get_yaxis_transform(),
            fontsize=FS_TINY, color=SUBTLE, ha="left", va="center")

    cax = place(fig, 68.0, 69.6, 9.6, 24.0)
    cax.set_gid("panel_f_colourbar")
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    bar.set_label("Mean expression", fontsize=FS_TINY, labelpad=2.5)
    bar.outline.set_linewidth(0.35)
    bar.outline.set_edgecolor("#8A8A8A")
    bar.ax.tick_params(width=0.35, length=1.4, pad=1.8, labelsize=FS_TINY - 0.6)

    handles = [ax.scatter([], [], s=v / 100.0 * 56.0, c="white", edgecolors=DOT_EC,
                          linewidths=0.25) for v in (1, 10, 20, 35)]
    legend = fig.legend(handles, ["1", "10", "20", "35"],
                        title="Nuclei detected (%)", loc="upper left",
                        bbox_to_anchor=((ox + 63.0) / SIZE[0],
                                        1 - (oy + 26.0) / SIZE[1]),
                        ncol=1, frameon=False, fontsize=FS_TINY, handlelength=1.0,
                        handletextpad=0.4, labelspacing=0.55, borderpad=0.0)
    legend.get_title().set_fontsize(FS_TINY)
    legend.get_title().set_color(SUBTLE)
    ftext(fig, ox, oy, 44.0, 6.2,
          "PTH1R is concentrated in pericytes and vascular smooth muscle",
          fontsize=FS_TITLE, color=TITLE_COLOUR, ha="center", va="baseline")


def main():
    fig = plt.figure(figsize=(SIZE[0] / 25.4, SIZE[1] / 25.4))
    plt.rcParams["svg.fonttype"] = "none"      # live text
    draw_clinical(fig)
    draw_house(fig)

    for ch, (x, y) in [("a", (2.0, 2.0)), ("b", (88.0, 2.0)), ("c", (88.0, 40.0)),
                       ("d", (2.0, 92.0)), ("e", (88.0, 90.0)), ("f", (44.0, 144.0))]:
        letter(fig, ch, x, y)

    # Methods: c and d are redrawn from outputs/04_table_s3a.csv and
    # outputs/04_figure3b.csv; e and f use the tables committed beside new_panels.py.
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / "Figure_5_panels_a_to_e"
    fig.savefig(stem.with_suffix(".svg"))
    fig.savefig(stem.with_suffix(".png"), dpi=400)
    plt.close(fig)
    print(f"wrote {stem}.svg ({SIZE[0]:.0f} x {SIZE[1]:.0f} mm)")


if __name__ == "__main__":
    main()
