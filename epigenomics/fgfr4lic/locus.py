"""Draw a locus as a stack of genome-track rows.

A stack is a list of row specifications drawn top to bottom:

``{"kind": "signal", "group": g, "y": array, "label": str, "colour": str,
   "title": str or None}``
    One signal row. Rows sharing ``group`` share one y maximum; each row also
    prints its own maximum.
``{"kind": "meth", "pos": array, "val": array, "label": str, "colour": str}``
    Per-CpG methylation as points between 0 and 1.
``{"kind": "validation"}``
    The published-evidence lanes (see ``draw_validation``).
``{"kind": "sce2g", "arcs": df, "elements_df": df, "label": str}``
    scE2G enhancer-gene links as arcs, coloured by target gene. Line width rises
    with the number of cell types calling the link.
``{"kind": "re2g", "elements_df": df, "tss": int, "label": str}``
    ENCODE-rE2G links from each element to the focal gene's TSS. Width and
    opacity rise with the fraction of heart files calling the link.
``{"kind": "tads", "tads": df, "label": str}``
    One stacked bar per TAD call.
``{"kind": "genes"}``
    Gene models, element names and the coordinate axis. Always last.
"""
import numpy as np
from matplotlib.patches import Rectangle

#: Default highlight for the three selected elements.
HL = "#fcdd8f"

#: Relative row heights.
HEIGHT = {"signal": 1.0, "meth": 1.9, "validation": 2.4, "genes": 1.15,
          "sce2g": 1.55, "re2g": 1.35, "tads": 1.25, "loops": 1.55}

#: Arc colours by target gene.
ARC_COLORS = {"FGFR4": "#08306b", "NSD1": "#d94801", "PTH1R": "#08306b",
              "MYL3": "#d94801"}
OTHER_ARC = "#969696"
RE2G_COLOR = "#00808a"
TAD_COLOR = "#54278f"

CARD, SKEL, PLURI, FIBRO = "#08519c", "#d94801", "#737373", "#9e9ac8"
SEN_SKM, SEN_MYOB, REPORTER = "#006d2c", "#74c476", "#6a51a3"

ELEMENTS = {"X5": (177_089_080, 177_089_828), "E7": (177_094_178, 177_095_382),
            "E8": (177_098_065, 177_099_368)}
UNBANDED = {"E9": (177_100_625, 177_101_284), "E12": (177_105_310, 177_106_192)}

# --- published evidence ------------------------------------------------------
# Sen et al. 2025 Epigenetics, doi:10.1080/15592294.2025.2508251.
# Myoblast-hypomethylated DMRs: hg38 column of their Supplementary Table S1.
# SkM-hypomethylated DMRs: read off their Figure 6d, calibrated on the three
#   myoblast DMR boxes (residuals +/- 7 bp, edges within ~170 bp of the stated
#   window); they show only SkM DMRs with a methylation difference <= -0.35.
SEN_SKM_DMR = [(177_088_222, 177_089_369), (177_097_912, 177_099_292)]
SEN_MYOB_DMR = [(177_096_568, 177_096_852), (177_100_636, 177_101_583),
                (177_105_438, 177_105_824)]
# Cao et al. 2010 Cancer Res, doi:10.1158/0008-5472.CAN-10-0582. FGFR4.E1 and
# FGFR4.E2 lie 839 bp and 8,199 bp from the transcript end (MANE end 177,098,144);
# amplicon lengths are not stated, so each is a point.
CAO = [177_098_983, 177_106_343]
# Lagha et al. 2008 Genes Dev, PMID 18593883: the 559-bp Pax3 enhancer
# (EU697430), human homologue of the mm10 match at chr13:55,174,321-55,174,880.
LAGHA = (177_105_500, 177_106_000)


def load_signal(npz, label):
    """Values of one track with NaN set to zero, or None if the label is absent."""
    names = [str(x) for x in npz["labels"]]
    if label not in names:
        return None
    return np.nan_to_num(npz["signal"][names.index(label)])


def _band(ax, elements, lo, hi, hl):
    for a, b in elements.values():
        ax.axvspan(a / 1e6, b / 1e6, color=hl, lw=0, zorder=0)


def draw_validation(ax, lo, hi, elements, hl=HL, fontsize=6.0, labels=True):
    """Two lanes of published evidence: Sen 2025 methylation DMRs (skeletal muscle dark, myoblast light); Cao 2010 and Lagha 2008 reporter fragments (marks and an open bar)."""
    _band(ax, elements, lo, hi, hl)
    minw = (hi - lo) * 0.0040 / 1e6          # minimum bar width

    def bar(y, a, b, col, h=0.34, edge=None):
        w = max((b - a) / 1e6, minw)
        c = (a + b) / 2e6
        ax.add_patch(Rectangle((c - w / 2, y - h / 2), w, h, facecolor=col, lw=0.5,
                               edgecolor=edge or col, zorder=3))

    lane = dict(sen=1.70, rep=0.60)
    ylo, yhi = -0.30, 2.40
    for a, b in SEN_SKM_DMR:
        bar(lane["sen"], a, b, SEN_SKM)
    for a, b in SEN_MYOB_DMR:
        bar(lane["sen"], a, b, SEN_MYOB, h=0.22, edge="#31a354")
    bar(lane["rep"], *LAGHA, col="none", edge=REPORTER)
    for p in CAO:
        ax.plot([p / 1e6], [lane["rep"]], marker="v", ms=3.2, color=REPORTER, lw=0,
                zorder=4)
    if labels:
        for lab, y in (("Sen 2025", lane["sen"]),
                       ("Cao 2010 · Lagha 2008", lane["rep"])):
            ax.text(-0.012, (y - ylo) / (yhi - ylo), lab, transform=ax.transAxes,
                    ha="right", va="center", fontsize=fontsize)
        ax.text(0.004, 0.985, "experimental validation", transform=ax.transAxes,
                ha="left", va="top", fontsize=fontsize, color="#525252",
                fontweight="bold")
    ax.set_xlim(lo / 1e6, hi / 1e6); ax.set_ylim(ylo, yhi)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def _arc(ax, x0, x1, h, lo_mb, hi_mb, colour, lw, ls="-", alpha=0.8):
    """Half-ellipse from x0 to x1, clipped to the window."""
    t = np.linspace(0, np.pi, 240)
    xc, a = (x0 + x1) / 2, (x1 - x0) / 2
    xs, ys = xc - a * np.cos(t), h * np.sin(t)
    m = (xs >= lo_mb) & (xs <= hi_mb)
    ax.plot(xs[m], ys[m], color=colour, lw=lw, alpha=alpha, zorder=3,
            solid_capstyle="round", ls=ls)


def draw_sce2g(ax, arcs, elements_df, lo, hi, label, fontsize=6.0):
    """scE2G links as arcs, coloured by target gene.

    Arc height rises with span and width with the number of the 89 scE2G cell
    types calling the link. A dashed arc is the element's second-ranked target.
    Baseline ticks mark elements with a link (bar) or none (open circle).
    """
    L, H = lo / 1e6, hi / 1e6
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlim(L, H); ax.set_ylim(-0.17, 1.12)
    ax.set_xticks([]); ax.set_yticks([])
    ax.axhline(0, color="#cccccc", lw=0.4, zorder=1)
    span_max = max((abs(r.tss - r.mid) for _, r in arcs.iterrows()), default=1.0) / 1e6
    for _, r in arcs.sort_values("nct").iterrows():
        x0, x1 = r.mid / 1e6, r.tss / 1e6
        _arc(ax, x0, x1,
             0.30 + 0.70 * min(abs(x1 - x0) / max(span_max, 1e-9), 1.0), L, H,
             ARC_COLORS.get(r.target, OTHER_ARC),
             0.35 + 1.55 * np.sqrt(min(r.nct, 89) / 89.0),
             "-" if r["rank"] == 1 else (0, (2.2, 1.4)))
        if L <= x1 <= H:
            ax.plot([x1], [0], marker="v", ms=2.4,
                    color=ARC_COLORS.get(r.target, OTHER_ARC), mec="none", zorder=4)
    linked = set(arcs.element)
    for _, r in elements_df.iterrows():
        x = (r.start + r.end) / 2e6
        if not (L <= x <= H):
            continue
        if r.element in linked:
            ax.plot([x], [0], marker="|", ms=2.6, color="#636363", mew=0.6, zorder=4)
        else:
            ax.plot([x], [0], marker="o", ms=2.1, mfc="white", mec="#636363",
                    mew=0.5, zorder=4)
    ax.text(-0.012, 0.45, label, transform=ax.transAxes, ha="right", va="center",
            fontsize=fontsize, linespacing=1.15)


def draw_re2g(ax, elements_df, lo, hi, tss, label, fontsize=6.0):
    """ENCODE-rE2G links from each element to one gene's TSS."""
    L, H = lo / 1e6, hi / 1e6
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlim(L, H); ax.set_ylim(-0.14, 1.10)
    ax.set_xticks([]); ax.set_yticks([])
    ax.axhline(0, color="#cccccc", lw=0.4, zorder=1)
    sub = elements_df[elements_df.link_other_n > 0]
    span_max = max((abs(tss - (r.start + r.end) / 2) for _, r in sub.iterrows()),
                   default=1.0) / 1e6
    for _, r in sub.sort_values("link_other_n").iterrows():
        x0, x1 = (r.start + r.end) / 2e6, tss / 1e6
        frac = min(r.link_other_n / max(r.link_other_total, 1), 1.0)
        _arc(ax, x0, x1,
             0.28 + 0.72 * min(abs(x1 - x0) / max(span_max, 1e-9), 1.0), L, H,
             RE2G_COLOR, 0.35 + 1.55 * np.sqrt(frac), "-", 0.45 + 0.45 * frac)
    if L <= tss / 1e6 <= H:
        ax.plot([tss / 1e6], [0], marker="v", ms=2.8, color=RE2G_COLOR, mec="none",
                zorder=4)
    ax.text(-0.012, 0.45, label, transform=ax.transAxes, ha="right", va="center",
            fontsize=fontsize, linespacing=1.15)


LOOP_COLOR = "#b2182b"


def draw_loops(ax, loops, lo, hi, label, fontsize=6.0):
    """Hi-C loop calls as arcs between their two anchors.

    Identical anchor pairs from different experiments are collapsed; arc width
    rises with the number of experiments calling the loop.
    """
    L, H = lo / 1e6, hi / 1e6
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlim(L, H); ax.set_ylim(-0.14, 1.12)
    ax.set_xticks([]); ax.set_yticks([])
    ax.axhline(0, color="#cccccc", lw=0.4, zorder=1)
    if len(loops):
        g = (loops.assign(m1=(loops.a1_start + loops.a1_end) / 2,
                          m2=(loops.a2_start + loops.a2_end) / 2)
             .round({"m1": -3, "m2": -3})
             .groupby(["m1", "m2"]).acc.nunique().reset_index(name="n"))
        span_max = (g.m2 - g.m1).abs().max() / 1e6 or 1.0
        nmax = max(int(g.n.max()), 1)
        for _, r in g.sort_values("n").iterrows():
            x0, x1 = r.m1 / 1e6, r.m2 / 1e6
            frac = r.n / nmax
            _arc(ax, x0, x1,
                 0.26 + 0.74 * min(abs(x1 - x0) / span_max, 1.0), L, H,
                 LOOP_COLOR, 0.35 + 1.70 * np.sqrt(frac), "-", 0.35 + 0.55 * frac)
            for xa in (x0, x1):
                if L <= xa <= H:
                    ax.plot([xa], [0], marker="|", ms=2.8, color=LOOP_COLOR,
                            mew=0.7, zorder=4)
    ax.text(-0.012, 0.45, label, transform=ax.transAxes, ha="right", va="center",
            fontsize=fontsize, linespacing=1.15)


def draw_tads(ax, tads, lo, hi, label, fontsize=6.0):
    """One bar per TAD call. Where the calls stop agreeing is a boundary."""
    L, H = lo / 1e6, hi / 1e6
    # Drop calls outside the window.
    keep = tads[(tads.end > lo) & (tads.start < hi)]
    n = max(len(keep), 1)
    for j, (_, r) in enumerate(keep.iterrows()):
        a, b = max(r.start / 1e6, L), min(r.end / 1e6, H)
        ax.add_patch(Rectangle((a, j / n + 0.03 / n), b - a, 0.78 / n,
                               color=TAD_COLOR, lw=0, alpha=0.85, zorder=2))
    ax.set_xlim(L, H); ax.set_ylim(0, 1.0)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.text(-0.012, 0.5, label, transform=ax.transAxes, ha="right", va="center",
            fontsize=fontsize, linespacing=1.15)


def draw_genes(ax, lo, hi, genes, elements, unbanded=None, hl=HL, fontsize=6.0,
               xlabel="chr5 position, GRCh38 (Mb)", element_labels=True):
    """Gene models with exons and strand arrows, element names, coordinate axis."""
    _band(ax, elements, lo, hi, hl)
    for _, g in genes.iterrows():
        # Skip genes outside the window.
        if g.end <= lo or g.start >= hi:
            continue
        gs_, ge_ = max(g.start, lo) / 1e6, min(g.end, hi) / 1e6
        ax.plot([gs_, ge_], [0, 0], color="#252525", lw=0.8, zorder=2,
                solid_capstyle="butt")
        bl = [int(v) for v in str(g.blockSizes).rstrip(",").split(",")]
        cs = [int(v) for v in str(g.chromStarts).rstrip(",").split(",")]
        for sz, st in zip(bl, cs):
            es, ee = g.start + st, g.start + st + sz
            if ee < lo or es > hi:
                continue
            ax.add_patch(Rectangle((max(es, lo) / 1e6, -0.17),
                                   (min(ee, hi) - max(es, lo)) / 1e6, 0.34,
                                   color="#252525", lw=0, zorder=3))
            cs_, ce_ = max(es, g.thickStart), min(ee, g.thickEnd)
            if ce_ > cs_:
                ax.add_patch(Rectangle((max(cs_, lo) / 1e6, -0.30),
                                       (min(ce_, hi) - max(cs_, lo)) / 1e6, 0.60,
                                       color="#252525", lw=0, zorder=3))
        span = ge_ - gs_
        for f in np.arange(0.06, 1.0, 0.13):
            xp = gs_ + f * span
            ax.annotate("", xy=(xp + (0.0018 if g.strand == "+" else -0.0018), 0),
                        xytext=(xp, 0),
                        arrowprops=dict(arrowstyle="-|>", lw=0.5, color="#252525",
                                        shrinkA=0, shrinkB=0, mutation_scale=4),
                        zorder=4)
        ax.text((gs_ + ge_) / 2, 0.62, g.gene, ha="center", va="bottom",
                fontsize=fontsize + 0.5, style="italic", zorder=6)
    if element_labels:
        for nm, (a, b) in elements.items():
            ax.text((a + b) / 2e6, -0.75, nm, ha="center", va="top",
                    fontsize=fontsize, color="#252525")
        for nm, (a, b) in (unbanded or {}).items():
            ax.text((a + b) / 2e6, -0.75, nm, ha="center", va="top",
                    fontsize=fontsize, color="#969696")
    ax.set_xlim(lo / 1e6, hi / 1e6); ax.set_ylim(-2.25, 1.45); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.spines["bottom"].set_visible(True); ax.spines["bottom"].set_linewidth(0.6)
    ax.spines["bottom"].set_position(("data", -2.25))
    ax.tick_params(axis="x", length=2.5, width=0.6, pad=2, labelsize=fontsize)
    ax.set_xlabel(xlabel, labelpad=2, fontsize=fontsize + 0.5)


def draw_stack(fig, gs_slice, panel, window, genes, elements=None, unbanded=None,
               hl=HL, fontsize=6.0, xlabel="chr5 position, GRCh38 (Mb)",
               validation_labels=True, element_labels=True, signal_span=None):
    """Draw a list of row specs as one locus stack. Returns the gene-row axes.

    ``signal_span`` is the coordinate range the signal arrays cover. Give it
    whenever the drawn window is narrower, or the arrays are stretched across it.
    """
    elements = ELEMENTS if elements is None else elements
    lo, hi = window
    x = np.linspace(lo, hi, 2000) / 1e6

    # Slice signal rows to the window so maxima cover only what is shown.
    panel = [dict(s) for s in panel]
    if signal_span is not None and tuple(signal_span) != (lo, hi):
        slo, shi = signal_span
        for spec in panel:
            y = spec.get("y")
            if spec["kind"] != "signal" or y is None:
                continue
            xf = np.linspace(slo, shi, len(y))
            m = (xf >= lo) & (xf <= hi)
            spec["y"] = y[m]
            spec["x"] = xf[m] / 1e6

    # Rows in a group share the true maximum.
    gmax = {}
    for spec in panel:
        if spec["kind"] == "signal" and spec.get("y") is not None:
            g = spec.get("group", id(spec))
            gmax[g] = max(gmax.get(g, 1e-6), float(np.nanmax(spec["y"])))

    ratios = [HEIGHT[s["kind"]] for s in panel]
    gs = gs_slice.subgridspec(len(ratios), 1, hspace=0.0, height_ratios=ratios)
    gene_ax = None

    for i, spec in enumerate(panel):
        ax = fig.add_subplot(gs[i, 0])
        kind = spec["kind"]

        if kind == "signal":
            _band(ax, elements, lo, hi, hl)
            ymax = gmax.get(spec.get("group", id(spec)), 1.0)
            y = spec.get("y")
            if y is None:
                ax.text(0.5, 0.5, "no experiment", transform=ax.transAxes,
                        ha="center", va="center", fontsize=fontsize, color="#a8a8a8")
                y = np.zeros(len(x))
            else:
                ax.fill_between(spec.get("x", x), 0, np.clip(y, 0, ymax),
                                color=spec["colour"], lw=0, zorder=2)
            ax.set_xlim(lo / 1e6, hi / 1e6); ax.set_ylim(0, ymax * 1.08)
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            ax.axhline(0, color="#cccccc", lw=0.35, zorder=1)
            ax.text(-0.012, 0.5, spec["label"], transform=ax.transAxes, ha="right",
                    va="center", fontsize=fontsize)
            # Group rows print the shared scale once and their own maximum at right.
            if spec.get("title"):
                ax.text(0.004, 0.97, f'{spec["title"]}   all rows [0 – {ymax:.0f}]',
                        transform=ax.transAxes, ha="left", va="top",
                        fontsize=fontsize, color="#525252", fontweight="bold")
            if spec.get("own_scale"):
                ax.text(0.004, 0.97, f"[0 – {ymax:.3g}]", transform=ax.transAxes,
                        ha="left", va="top", fontsize=fontsize - 0.4,
                        color="#969696")
            else:
                ax.text(0.9985, 0.97, f"max {float(np.nanmax(y)):.1f}",
                        transform=ax.transAxes, ha="right", va="top",
                        fontsize=fontsize, color="#969696")
            if spec.get("n"):
                ax.text(0.9985, 0.97, spec["n"], transform=ax.transAxes,
                        ha="right", va="top", fontsize=fontsize - 0.4,
                        color="#969696")

        elif kind == "meth":
            _band(ax, elements, lo, hi, hl)
            pos, val = spec["pos"], spec["val"]
            k = (pos >= lo) & (pos <= hi)
            ax.axhline(0.5, color="#dddddd", lw=0.4, zorder=1)
            ax.scatter(pos[k] / 1e6, val[k], s=1.2, marker="o", color=spec["colour"],
                       lw=0, alpha=0.75, zorder=3)
            ax.set_xlim(lo / 1e6, hi / 1e6); ax.set_ylim(-0.30, 1.30)
            ax.set_yticks([0, 1]); ax.set_yticklabels(["0", "1"], fontsize=fontsize)
            ax.tick_params(axis="y", length=1.8, width=0.5, pad=1.5)
            ax.set_xticks([])
            for s in ("top", "right", "bottom"):
                ax.spines[s].set_visible(False)
            ax.spines["left"].set_linewidth(0.5); ax.spines["left"].set_bounds(0, 1)
            ax.text(-0.030, 0.5, f'mCpG\n{spec["label"]}\n{int(k.sum())} CpG',
                    transform=ax.transAxes, ha="right", va="center",
                    fontsize=fontsize, linespacing=1.15)

        elif kind == "validation":
            draw_validation(ax, lo, hi, elements, hl, fontsize, validation_labels)

        elif kind == "sce2g":
            _band(ax, elements, lo, hi, hl)
            draw_sce2g(ax, spec["arcs"], spec["elements_df"], lo, hi, spec["label"],
                       fontsize)

        elif kind == "re2g":
            _band(ax, elements, lo, hi, hl)
            draw_re2g(ax, spec["elements_df"], lo, hi, spec["tss"], spec["label"],
                      fontsize)

        elif kind == "tads":
            _band(ax, elements, lo, hi, hl)
            draw_tads(ax, spec["tads"], lo, hi, spec["label"], fontsize)

        elif kind == "loops":
            _band(ax, elements, lo, hi, hl)
            draw_loops(ax, spec["loops"], lo, hi, spec["label"], fontsize)

        elif kind == "genes":
            draw_genes(ax, lo, hi, genes, elements, unbanded, hl, fontsize, xlabel,
                       element_labels)
            gene_ax = ax

    return gene_ax
