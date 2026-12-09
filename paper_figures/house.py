"""Shared style for the panels: type and line weights, mm-based axes placement, colours."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# --- kipanel.py -----------------------------------------------------------
FS_TICK, FS_LAB, FS_TITLE, FS_ANNOT, FS_TINY = 6.0, 6.8, 7.2, 5.6, 5.0
LW_AXIS, LW_DATA, LW_REF = 0.45, 1.15, 0.55
INK, SUBTLE, HAIR = "#1A1A1A", "#7A7A7A", "#D4D4D4"
ACCENT, PRIMARY, NEUTRAL = "#A8322D", "#2C5F8A", "#5A5A5A"

RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "font.size": FS_TICK, "axes.labelsize": FS_LAB, "axes.titlesize": FS_TITLE,
    "xtick.labelsize": FS_TICK, "ytick.labelsize": FS_TICK, "legend.fontsize": FS_ANNOT,
    "axes.linewidth": LW_AXIS, "xtick.major.width": LW_AXIS, "ytick.major.width": LW_AXIS,
    "xtick.major.size": 2.0, "ytick.major.size": 2.0,
    "xtick.major.pad": 1.8, "ytick.major.pad": 1.8, "axes.labelpad": 2.2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none",
    "figure.facecolor": "white", "savefig.facecolor": "white",
    "savefig.bbox": None, "savefig.pad_inches": 0.0,
}
matplotlib.rcParams.update(RC)

# --- figure5.py (dot plots) ----------------------------------------------
DOT_EC, SPINE = "#6A6A6A", "#4A4A4A"
FS_AB = 5.4

# --- epigenomics/fgfr4lic/locus.py (lineage and cell-type colours) -------
CARD, SKEL, PLURI, FIBRO = "#08519c", "#d94801", "#737373", "#9e9ac8"
HL = "#fcdd8f"


def mm_figure(width, height):
    """A figure of width x height mm."""
    return plt.figure(figsize=(width / 25.4, height / 25.4))


def axes_mm(fig, size, x0, x1, top, bottom):
    """Axes spanning x0-x1 mm from the left and top-bottom mm from the top."""
    w, h = size
    return fig.add_axes([x0 / w, 1 - bottom / h, (x1 - x0) / w, (bottom - top) / h])


def frame(ax, xlabel=None, title=None, ylabel=None, grid=None):
    """Axis labels, title, ticks and axis lines (kipanel.frame)."""
    if xlabel is not None:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, loc="left", fontsize=FS_TITLE, color=INK, pad=4)
    if grid:
        ax.grid(axis=grid, color=HAIR, lw=0.35, alpha=0.9)
    ax.tick_params(length=2.0, width=LW_AXIS, pad=1.8, colors=INK)
    for spine in ax.spines.values():
        spine.set_linewidth(LW_AXIS)
        spine.set_color("#4A4A4A")


def restyle(ax, ytick=None, xtick=None, xlabel=None, ylabel=None):
    """Set font sizes after a panel function has drawn into ax."""
    if ytick:
        ax.tick_params(axis="y", labelsize=ytick)
    if xtick:
        ax.tick_params(axis="x", labelsize=xtick)
    if xlabel:
        ax.xaxis.label.set_size(xlabel)
    if ylabel:
        ax.yaxis.label.set_size(ylabel)


def ytick_marks(ax):
    ax.tick_params(axis="y", length=2.0, width=LW_AXIS, color=INK)


def ci_row(ax, y, est, lo, hi, colour, ms=2.6):
    """One horizontal estimate-and-interval row."""
    ax.plot([lo, hi], [y, y], color=colour, lw=LW_DATA, solid_capstyle="butt", zorder=2)
    for x in (lo, hi):
        ax.plot([x, x], [y - 0.13, y + 0.13], color=colour, lw=LW_AXIS + 0.15, zorder=2)
    ax.plot([est], [y], "o", color=colour, ms=ms, mec="white", mew=0.45, zorder=3)
