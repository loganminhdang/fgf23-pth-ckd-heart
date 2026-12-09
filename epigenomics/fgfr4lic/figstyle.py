"""Matplotlib settings for the figures: 7 pt minimum text, outward ticks, open frames, Type 42 fonts.

Call ``apply_figure_style()`` once before plotting.
"""
import glob
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt

#: Font preference order.
FONT_PREFERENCE = ("Arial", "Helvetica", "Nimbus Sans", "Liberation Sans", "DejaVu Sans")

#: (base, secondary, tick) in points: axis labels and titles, legend and
#: annotations, tick labels.
DEFAULT_SIZES = (8, 7, 7)

#: Greys for metadata.
META_GREY = "#525252"
FAINT_GREY = "#969696"


def available_font(preference=FONT_PREFERENCE):
    """First font of ``preference`` installed on this machine, or None."""
    installed = {f.name for f in mpl.font_manager.fontManager.ttflist}
    return next((name for name in preference if name in installed), None)


def apply_figure_style(frame="open", font="auto", sizes=DEFAULT_SIZES, grid=False):
    """Set the rcParams the figures are drawn with and return the font chosen.

    Parameters
    ----------
    frame : {"open", "boxed", "none"}
        ``open`` draws the left and bottom spines only.
    font : str or None or "auto"
        ``"auto"`` picks the best available from ``FONT_PREFERENCE``. Pass a
        name to force one, or None to leave the system default alone.
    sizes : tuple
        ``(base, secondary, tick)`` in points.
    grid : bool
        Whether to draw axis grids.
    """
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open', 'boxed' or 'none', got {frame!r}")

    _register_bundled_fonts()
    if font == "auto":
        font = available_font()

    base, secondary, tick = sizes
    boxed = frame == "boxed"
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "axes.spines.top": boxed,
        "axes.spines.right": boxed,
        "axes.spines.left": frame != "none",
        "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 400,
        "savefig.bbox": "tight",
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.5,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    if font:
        mpl.rcParams["font.sans-serif"] = [font, "DejaVu Sans"]
        # Mathtext italics (gene names) use the figure font.
        mpl.rcParams.update({
            "mathtext.fontset": "custom",
            "mathtext.rm": font,
            "mathtext.it": f"{font}:italic",
            "mathtext.bf": f"{font}:bold",
            "mathtext.sf": font,
            "mathtext.tt": font,
            "mathtext.cal": f"{font}:italic",
        })
    return font


def _register_bundled_fonts():
    """Register fonts installed in a conda prefix."""
    font_dir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
    if not os.path.isdir(font_dir):
        return
    known = {f.fname for f in mpl.font_manager.fontManager.ttflist}
    for path in glob.glob(os.path.join(font_dir, "*.ttf")):
        if path not in known:
            try:
                mpl.font_manager.fontManager.addfont(path)
            except Exception:
                pass


def set_frame(ax, style="open"):
    """Set spine visibility on an axes that already exists."""
    sides = {
        "open": (False, False, True, True),
        "boxed": (True, True, True, True),
        "none": (False, False, False, False),
    }[style]
    for side, visible in zip(("top", "right", "bottom", "left"), sides):
        if side not in ax.spines:
            continue
        ax.spines[side].set_visible(visible)
        if visible:
            ax.spines[side].set_linewidth(mpl.rcParams["axes.linewidth"])
    for axis in ("x", "y"):
        ax.tick_params(
            axis=axis,
            direction=mpl.rcParams[f"{axis}tick.direction"],
            width=mpl.rcParams[f"{axis}tick.major.width"],
            length=0 if style == "none" else mpl.rcParams[f"{axis}tick.major.size"],
        )


def panel_letter(ax, letter, dx=-0.18, dy=1.02, fontsize=None):
    """Bold panel letter outside the top-left corner of an axes; ``dx`` and ``dy`` are axes fractions."""
    if fontsize is None:
        fontsize = plt.rcParams.get("font.size", 8) + 1
    ax.text(dx, dy, letter.lower(), transform=ax.transAxes,
            fontweight="bold", fontsize=fontsize, va="bottom", ha="left")
