#!/usr/bin/env python3
"""Draw epigenomic supplementary figures, each on one canvas with live text.

    Supplementary_Figure_3                 <- figure_3_polycomb axf, axg
                                              + figure_s4_patients axc, axd
    Supplementary_Figure_2a_mouse_locus    <- figure_s3_mouse, whole
    not_in_final_set_element_selection     <- figure_s1_selection (a to e)
                                              + figure_2_licensing axc (f)
    not_in_final_set_PTH1R_locus           <- figure_s2_pth1r, whole

The whole-figure sources run with the figure captured instead of saved, so their
drawing code is not duplicated.

Usage:  python3 supplementary_figures_epigenomics.py [OUTDIR] [KEY ...]

KEY is one of 3, 2a, element_selection, pth1r_locus; with none, all four are
written. OUTDIR defaults to this folder.
"""
from __future__ import annotations

import runpy
import sys
import pathlib

HERE = pathlib.Path(__file__).resolve().parent


def _find(name, *rel):
    """Find the folder holding `name`, walking up from this script."""
    for base in (HERE, *HERE.parents[:4]):
        for r in ("",) + rel:
            cand = base / r if r else base
            if (cand / name).is_file():
                return cand
    raise SystemExit(f"could not find {name}; looked in {rel} from {HERE}")


LIC = _find("fgfr4lic/paths.py", "", "fgfr4-enhancer-licensing",
            "2_Editable_figures", "epigenomics")
SCRIPTS = LIC / "scripts"
if not SCRIPTS.is_dir():
    SCRIPTS = _find("figure_s3_mouse.py", "scripts", "fgfr4-enhancer-licensing/scripts")
sys.path.insert(0, str(LIC))

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

OUT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE


def run_capturing(script, want_globals=False):
    """Run a source script with Figure.savefig replaced, and return its figure.

    With want_globals, the module namespace is returned too.
    """
    held = {}
    original = Figure.savefig

    def capture(self, *args, **kwargs):
        held.setdefault("fig", self)      # first save only

    Figure.savefig = capture
    try:
        # The scripts read sys.argv for their output path.
        argv = sys.argv
        sys.argv = [str(script)]
        try:
            held["globals"] = runpy.run_path(str(script), run_name="__main__")
        finally:
            sys.argv = argv
    finally:
        Figure.savefig = original
    if "fig" not in held:
        raise SystemExit(f"{script.name} saved no figure")
    plt.close(held["fig"])
    return (held["fig"], held.get("globals", {})) if want_globals else held["fig"]


def rescale_svg(path, target_mm):
    """Set the SVG's width and height to target_mm (sources save at 183 mm), keeping the viewBox."""
    import re
    s = path.read_text()
    m = re.search(r'width="([\d.]+)pt" height="([\d.]+)pt"', s)
    if not m:
        return None
    w, h = float(m.group(1)), float(m.group(2))
    new_h = target_mm * h / w
    s = s.replace(m.group(0), f'width="{target_mm}mm" height="{new_h:.2f}mm"', 1)
    if "viewBox" not in s[:800]:
        s = s.replace(f'width="{target_mm}mm" height="{new_h:.2f}mm"',
                      f'width="{target_mm}mm" height="{new_h:.2f}mm" '
                      f'viewBox="0 0 {w} {h}"', 1)
    path.write_text(s)
    return new_h


def write(fig, name, target_mm=180.0):
    """Save with live text (svg.fonttype "none")."""
    plt.rcParams["svg.fonttype"] = "none"
    OUT.mkdir(parents=True, exist_ok=True)
    stem = OUT / name
    fig.savefig(stem.with_suffix(".svg"))
    fig.savefig(stem.with_suffix(".png"), dpi=300)
    plt.close(fig)
    new_h = rescale_svg(stem.with_suffix(".svg"), target_mm)
    print(f"wrote {stem}.svg ({target_mm:.0f} x {new_h:.0f} mm)")


def supp_mouse_locus():
    """Whole source: full mouse genome tracks and developmental evidence."""
    write(run_capturing(SCRIPTS / "figure_s3_mouse.py"),
          "Supplementary_Figure_2a_mouse_locus")


def supp_pth1r_locus():
    """Whole source: PTH1R locus and cell-type-specific regulation."""
    write(run_capturing(SCRIPTS / "figure_s2_pth1r.py"),
          "not_in_final_set_PTH1R_locus", target_mm=160.0)


def supp_polycomb_and_patients():
    """Histone tracks by cell type (a, b) and the reduced-eGFR donors with hypertrophy (c, d).

    Both source scripts are run first to reuse their tables and the pair() helper.
    """
    import numpy as np
    from matplotlib.gridspec import GridSpec
    from fgfr4lic import locus as lc
    from fgfr4lic.figstyle import apply_figure_style, set_frame

    _, G3 = run_capturing(SCRIPTS / "figure_3_polycomb.py", want_globals=True)
    _, G4 = run_capturing(SCRIPTS / "figure_s4_patients.py", want_globals=True)
    apply_figure_style()
    plt.rcParams["svg.fonttype"] = "none"

    CT, TR, BIN = G3["CT"], G3["TR"], G3["BIN"]
    LO_H, HI_H = G3["LO_H"], G3["HI_H"]
    ELEMENTS_H, GENES_H = G3["ELEMENTS_H"], G3["GENES_H"]
    PRETTY, IS_CM = G3["PRETTY"], G3["IS_CM"]
    AC_COL, ME3_COL, CM_COL = G3["AC_COL"], G3["ME3_COL"], G3["CM_COL"]
    window = G3["window"]

    fig = plt.figure(figsize=(7.09, 6.30))
    outer = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 0.70],
                     hspace=0.34, wspace=0.26, left=0.085, right=0.985,
                     top=0.935, bottom=0.075)

    # ---- a, b: the two marks ----
    for k, mark in enumerate(("H3K27ac", "H3K27me3")):
        col_gs = outer[0, k].subgridspec(len(CT) + 1, 1, hspace=0.0,
                                         height_ratios=[1] * len(CT) + [1.6])
        tt = TR[mark]
        hcols, hstarts = window(tt, "FGFR4", LO_H, HI_H)
        vmax = float(np.nanmax(tt.loc[CT, hcols].values)) * 1.04
        col = AC_COL if mark == "H3K27ac" else ME3_COL
        for i, ct in enumerate(CT):
            ax = fig.add_subplot(col_gs[i, 0])
            ax.set_gid(f"panel_{'ab'[k]}_{ct}")
            for _, a_, b_ in ELEMENTS_H:
                ax.axvspan(a_ / 1e3, b_ / 1e3, color=lc.HL, lw=0, zorder=0)
            v = tt.loc[ct, hcols].values.astype(float)
            edges = np.append(hstarts, hstarts[-1] + BIN) / 1e3
            ax.stairs(np.clip(v, 0, vmax), edges, fill=True, lw=0, zorder=3,
                      color=CM_COL if ct in IS_CM else col)
            ax.set_xlim(LO_H / 1e3, HI_H / 1e3)
            ax.set_ylim(-vmax * 0.02, vmax)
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
                ax.text(xb + 2 * w, vmax / 2, f"{vmax:.2f}", ha="left",
                        va="center", fontsize=5.5, color="#252525")
                ax.text(0.5, 1.55, mark, transform=ax.transAxes, ha="center",
                        va="bottom", fontsize=7.5, color=col)
        axg = fig.add_subplot(col_gs[len(CT), 0])
        axg.set_gid(f"panel_{'ab'[k]}_genes")
        for _, a_, b_ in ELEMENTS_H:
            axg.axvspan(a_ / 1e3, b_ / 1e3, color=lc.HL, lw=0, zorder=0)
        for name, gs_, ge_ in GENES_H:
            axg.plot([max(gs_, LO_H) / 1e3, min(ge_, HI_H) / 1e3], [0, 0],
                     color="#252525", lw=2.2, solid_capstyle="butt", zorder=3)
            # Plain italic text, not mathtext.
            axg.text((max(gs_, LO_H) + min(ge_, HI_H)) / 2e3, 0.45, name,
                     ha="center", va="bottom", fontsize=6.2, zorder=7,
                     fontstyle="italic",
                     bbox=dict(fc="white", ec="none", pad=0.6))
        axg.text(177_096.5, -1.05, "E7 E8", ha="center", va="top", fontsize=6,
                 color="#525252")
        axg.set_xlim(LO_H / 1e3, HI_H / 1e3); axg.set_ylim(-2.6, 1.4)
        axg.set_yticks([])
        for s_ in axg.spines.values():
            s_.set_visible(False)
        axg.spines["bottom"].set_visible(True)
        axg.spines["bottom"].set_linewidth(0.6)
        axg.spines["bottom"].set_position(("data", -2.6))
        axg.tick_params(axis="x", length=2.5, width=0.6, pad=2, labelsize=6)
        axg.set_xlabel("chr5 (kb)", labelpad=1.5, fontsize=6.5)

    # ---- c, d: the three donors against the rest ----
    pair, dn, DONOR, pt = G4["pair"], G4["dn"], G4["DONOR"], G4["pt"]
    FLAGGED, FOCUS = G4["FLAGGED"], G4["FOCUS"]
    A_COL, M_COL = G4["AC_COL"], G4["ME3_COL"]

    axc = fig.add_subplot(outer[1, 0]); axc.set_gid("panel_c")
    for i, (key, lab) in enumerate((("prom", "promoter"), ("enh", "E7 + E8"))):
        pair(axc, i * 2.4, dn.loc[dn.flag, key].dropna().values,
             dn.loc[~dn.flag, key].dropna().values, FOCUS)
        axc.text(i * 2.4 + 0.5, -0.19, lab, transform=axc.get_xaxis_transform(),
                 ha="center", va="top", fontsize=6.2, color="#252525")
    axc.set_xticks([i * 2.4 + j for i in range(2) for j in range(2)])
    axc.set_xticklabels(["others", "the three"] * 2, fontsize=5.6)
    axc.tick_params(axis="x", length=0, pad=2)
    axc.set_xlim(-0.7, 2.4 + 1.7)
    axc.set_ylabel("$\\it{FGFR4}$ accessibility\n(\u00f7 all 32 peaks)",
                   fontsize=6.3, labelpad=2, linespacing=1.25)
    set_frame(axc, "open")

    axd = fig.add_subplot(outer[1, 1]); axd.set_gid("panel_d")
    for i, mark in enumerate(("H3K27ac", "H3K27me3")):
        sel = DONOR[(DONOR["mark"] == mark) & (DONOR.cell_type == "vCM")
                    & (DONOR.n_nuclei >= 30)].set_index("donor")
        sel = sel.loc[[d for d in sel.index if d in pt.index]]
        f_ = sel.loc[[d for d in sel.index if d in FLAGGED], "FGFR4"].dropna().values
        r_ = sel.loc[[d for d in sel.index if d not in FLAGGED], "FGFR4"].dropna().values
        pair(axd, i * 2.4, f_, r_, A_COL if mark == "H3K27ac" else M_COL)
        axd.text(i * 2.4 + 0.5, -0.19, mark, transform=axd.get_xaxis_transform(),
                 ha="center", va="top", fontsize=6.2,
                 color=A_COL if mark == "H3K27ac" else M_COL)
    axd.set_yscale("log")
    axd.set_xticks([i * 2.4 + j for i in range(2) for j in range(2)])
    axd.set_xticklabels(["others", "the three"] * 2, fontsize=5.6)
    axd.tick_params(axis="x", length=0, pad=2)
    axd.set_xlim(-0.7, 2.4 + 1.7)
    axd.set_ylabel("$\\it{FGFR4}$ histone signal\nin vCM (per 10$^4$ fragments)",
                   fontsize=6.3, labelpad=2, linespacing=1.25)
    set_frame(axd, "open")

    for ch, x, y in (("a", 0.012, 0.975), ("b", 0.512, 0.975),
                     ("c", 0.012, 0.405), ("d", 0.512, 0.405)):
        tt_ = fig.text(x, y, ch, fontsize=8, fontweight="bold", va="top",
                       ha="left", color="#252525")
        tt_.set_gid(f"letter_{ch}")
    write(fig, "Supplementary_Figure_3")


def grow_canvas(fig, extra_mm):
    """Make the canvas taller, rescaling positions so existing artwork keeps its size at the top."""
    w, h = fig.get_size_inches()
    new_h = h + extra_mm / 25.4
    fig.set_size_inches(w, new_h)
    scale = h / new_h
    for ax in fig.axes:
        p_ = ax.get_position()
        y1 = 1 - (1 - (p_.y0 + p_.height)) * scale
        hh = p_.height * scale
        ax.set_position([p_.x0, y1 - hh, p_.width, hh])
    for txt in fig.texts:
        x, y = txt.get_position()
        txt.set_position((x, 1 - (1 - y) * scale))
    return scale


def supp_element_selection():
    """Enhancer selection (a to e, figure_s1_selection) with figure_2_licensing's axc redrawn beneath as f."""
    import numpy as np
    from fgfr4lic.figstyle import set_frame

    fig, _ = run_capturing(SCRIPTS / "figure_s1_selection.py", want_globals=True)
    _, G2 = run_capturing(SCRIPTS / "figure_2_licensing.py", want_globals=True)
    plt.rcParams["svg.fonttype"] = "none"

    PANEL_MM = 46.0
    grow_canvas(fig, PANEL_MM)
    w_in, h_in = fig.get_size_inches()
    h_mm = h_in * 25.4

    ORD, diff, BG = G2["ORD"], G2["diff"], G2["BG"]
    RL, FG_COL, PT_COL = G2["RL"], G2["FG_COL"], G2["PT_COL"]

    # Panel f, in the strip added at the bottom.
    wf, lead = 0.34, 0.33
    ax = fig.add_axes([lead, (PANEL_MM - 34.0) / 2 / h_mm, wf, 25.0 / h_mm])
    ax.set_gid("panel_f")
    yb = np.arange(len(ORD))
    ax.axvspan(BG[0], BG[1], color="#d9d9d9", lw=0, zorder=0)
    ax.axvline(0, color="#252525", lw=0.7, zorder=1)
    ax.barh(yb, diff, 0.62, color=[FG_COL] * 4 + [PT_COL] * 4, lw=0, zorder=2)
    ax.set_ylim(len(ORD) - 0.5, -0.5)
    ax.set_yticks(yb)
    ax.set_yticklabels([RL[r] for r in ORD], fontsize=5.6)
    for i, lab in enumerate(ax.get_yticklabels()):
        lab.set_color(FG_COL if i < 4 else PT_COL)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.set_xlim(-0.25, 0.78)
    ax.set_xticks([-0.2, 0, 0.2, 0.4, 0.6])
    ax.set_xlabel("mCpG difference\ncardiomyocyte \u2212 fibroblast",
                  fontsize=6.3, labelpad=2, linespacing=1.25)
    ax.axhline(3.5, color="#ffffff", lw=1.6, zorder=3)
    set_frame(ax, "open")
    ax.spines["left"].set_visible(False)
    lt = fig.text(lead - 0.135, (PANEL_MM - 2.0) / h_mm, "f", fontsize=8,
                  fontweight="bold", va="top", ha="left", color="#252525")
    lt.set_gid("letter_f")
    write(fig, "not_in_final_set_element_selection")


BUILDERS = {"3": supp_polycomb_and_patients, "2a": supp_mouse_locus,
            "element_selection": supp_element_selection,
            "pth1r_locus": supp_pth1r_locus}


def main():
    wanted = [a for a in sys.argv[2:]] or list(BUILDERS)
    for key in wanted:
        BUILDERS[key]()


if __name__ == "__main__":
    main()
