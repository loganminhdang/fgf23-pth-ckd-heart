#!/usr/bin/env python3
"""Draw Figure 2 panels 2a, 2b and 2c.

2a  the FGFR4 locus in adult heart over 80 kb, six candidate elements banded.
2b  mean CpG methylation at the promoter CpG island and the six candidates, in three sorted populations.
2c  the same assays over the 14.5 kb that holds the three elements.

    python3 scripts/panels_fgfr4_locus.py [outdir]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from fgfr4lic import locus as lc  # noqa: E402
from fgfr4lic.figstyle import apply_figure_style, set_frame  # noqa: E402
from fgfr4lic.paths import DERIVED  # noqa: E402

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures")
OUT.mkdir(parents=True, exist_ok=True)
apply_figure_style(sizes=(7, 6, 6))

CM_COL, FB_COL, MU_COL = "#08519c", "#9e9ac8", "#1b7837"
WINDOW = (177_060_000, 177_140_000)

#: The six elements that clear the initial screen. X5, E7 and E8 pass the histone and methylation filters.
CANDIDATES = {
    "E2":  (177_071_498, 177_072_269),
    "X5":  (177_089_080, 177_089_828),
    "E7":  (177_094_178, 177_095_382),
    "E8":  (177_098_065, 177_099_368),
    "E15": (177_113_566, 177_115_240),
    "E16": (177_116_211, 177_117_879),
}

genes = pd.read_csv(DERIVED / "gene_models.tsv", sep="\t")
GF = genes[genes.locus == "FGFR4"]
CRIT = pd.read_csv(DERIVED / "element_criteria.tsv", sep="\t")
CRIT = CRIT[CRIT.locus == "FGFR4"]
TADS = pd.read_csv(DERIVED / "heart_contact_domains.tsv", sep="\t")
TADS = TADS[TADS.locus == "FGFR4"].sort_values("start")
LOOPS = pd.read_csv(DERIVED / "heart_loops.tsv", sep="\t")
LOOPS = LOOPS[LOOPS.locus == "FGFR4"]
_g = GF[GF.gene == "FGFR4"].iloc[0]
FGFR4_TSS = int(_g.start if _g.strand == "+" else _g.end)
TRF = np.load(f"{DERIVED}/tracks_fgfr4.npz", allow_pickle=True)
TRF_SPAN = (int(TRF["start"]), int(TRF["end"]))
ML = np.load(f"{DERIVED}/methylation_sorted.npz", allow_pickle=True)

POPS = [("FGFR4|Cardiomyocyte", "cardiomyocyte", CM_COL),
        ("FGFR4|Heart fibroblast", "heart fibroblast", FB_COL),
        ("FGFR4|Smooth muscle", "smooth muscle", MU_COL)]


def fig_2a():
    SIG = [("DNase  left ventricle", "DNase", "#4292c6"),
           ("ATAC   left ventricle", "ATAC", "#238b45"),
           ("H3K4me3  left ventricle", "H3K4me3", "#d94801"),
           ("H3K27ac  left ventricle", "H3K27ac", "#1b7837"),
           ("H3K4me1  left ventricle", "H3K4me1", "#fd8d3c"),
           ("H3K27me3  left ventricle", "H3K27me3", "#762a83"),
           ("CTCF  left ventricle", "CTCF", "#525252")]
    panel = [{"kind": "signal", "label": lab, "colour": col, "own_scale": True,
              "y": lc.load_signal(TRF, name)} for name, lab, col in SIG]
    panel += [
        {"kind": "re2g", "elements_df": CRIT, "tss": FGFR4_TSS,
         "label": "ENCODE-rE2G links\nto FGFR4, adult heart"},
        {"kind": "loops", "loops": LOOPS,
         "label": "heart Hi-C loops"},
        {"kind": "genes"},
    ]
    # Without the three methylation rows the stack is 9.75 height units, not 15.45.
    fig = plt.figure(figsize=(7.09, 2.74))
    gs = GridSpec(1, 2, figure=fig, width_ratios=[0.165, 1.0], wspace=0.0,
                  left=0.004, right=0.998, top=0.978, bottom=0.127)
    lc.draw_stack(fig, gs[0, 1], panel, WINDOW, GF, elements=CANDIDATES,
                  unbanded=lc.UNBANDED, fontsize=6.0, signal_span=TRF_SPAN,
                  xlabel="chr5 position, GRCh38 (Mb)")
    fig.add_subplot(gs[0, 0]).axis("off")
    # Methods: 2a
    # 1. ENCODE left-ventricle tracks over 80 kb, one scale per row.
    # 2. ENCODE-rE2G links to FGFR4 and the heart Hi-C loops with both anchors in the window
    #    (57 calls, 28 experiments), grouped by anchor position; arc width rises with the
    #    number of experiments calling it.
    # 3. The six candidate elements are banded; E9 and E12, defined but never candidates, are grey.
    # 4. No methylation rows.
    fig.savefig(OUT / "panel_fig2a_full_locus.svg")
    fig.savefig(OUT / "panel_fig2a_full_locus.png", dpi=400)
    plt.close(fig)
    print("wrote", OUT / "panel_fig2a_full_locus.svg")


def fig_2c():
    """The same assays over the 14.5 kb that holds the three elements."""
    ZOOM = (177_086_000, 177_100_500)
    SIG = [("DNase  left ventricle", "DNase", "#4292c6"),
           ("ATAC   left ventricle", "ATAC", "#238b45"),
           ("H3K4me3  left ventricle", "H3K4me3", "#d94801"),
           ("H3K27ac  left ventricle", "H3K27ac", "#1b7837"),
           ("H3K4me1  left ventricle", "H3K4me1", "#fd8d3c"),
           ("H3K27me3  left ventricle", "H3K27me3", "#762a83")]
    panel = [{"kind": "signal", "label": lab, "colour": col, "own_scale": True,
              "y": lc.load_signal(TRF, name)} for name, lab, col in SIG]
    for key, lab, col in POPS:
        panel.append({"kind": "meth", "label": lab, "colour": col,
                      "pos": ML[f"{key}|pos"], "val": ML[f"{key}|val"]})
    panel.append({"kind": "genes"})
    fig = plt.figure(figsize=(4.57, 2.30))
    gs = GridSpec(1, 2, figure=fig, width_ratios=[0.235, 1.0], wspace=0.0,
                  left=0.006, right=0.996, top=0.975, bottom=0.135)
    ax = lc.draw_stack(fig, gs[0, 1], panel, ZOOM, GF, fontsize=5.6,
                       signal_span=TRF_SPAN, xlabel="chr5 position, GRCh38 (Mb)")
    ax.ticklabel_format(axis="x", useOffset=False, style="plain")
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.3f}"))
    fig.add_subplot(gs[0, 0]).axis("off")
    # Methods: 2c
    # 1. The tracks and sorted-cell methylation of 2a over the 14.5 kb from the promoter through E8.
    # 2. Each signal row has its own scale, printed on the row.
    fig.savefig(OUT / "panel_fig2c_zoom.svg")
    fig.savefig(OUT / "panel_fig2c_zoom.png", dpi=400)
    plt.close(fig)
    print("wrote", OUT / "panel_fig2c_zoom.svg")


def meth_table():
    """Mean methylation per region, computed the same way for every row."""
    M = pd.read_csv(DERIVED / "cm_methylation_fgfr4_vs_pth1r.tsv", sep="\t")
    cgi = M[(M.locus == "FGFR4") & (M.region == "promoter CpG island")].iloc[0]
    rows = [dict(region="promoter CGI", nCpG=int(cgi.nCpG),
                 **{c: float(cgi[c]) for c in ("Cardiomyocyte", "Heart fibroblast",
                                               "Smooth muscle")})]
    offs = {"E2": "−14.4 kb", "X5": "+2.5 kb", "E7": "+7.9 kb",
            "E8": "+11.8 kb", "E15": "+27.7 kb", "E16": "+30.3 kb"}
    for el, (s, e) in CANDIDATES.items():
        rec = dict(region=f"{el}  {offs[el]}")
        for key, lab, _ in POPS:
            pos, val = ML[f"{key}|pos"], ML[f"{key}|val"]
            m = (pos >= s) & (pos <= e)
            rec[key.split("|")[1]] = float(np.nanmean(val[m]))
            rec["nCpG"] = int(m.sum())
        rows.append(rec)
    return pd.DataFrame(rows)


def fig_2b():
    T = meth_table()
    CT = ["Cardiomyocyte", "Heart fibroblast", "Smooth muscle"]
    A = T[CT].to_numpy(float)
    fig = plt.figure(figsize=(2.95, 2.30))
    ax = fig.add_axes([0.335, 0.055, 0.46, 0.76])
    ax.imshow(A, cmap=plt.get_cmap("BuPu"), vmin=0, vmax=1, aspect="auto")
    for i in range(A.shape[0]):
        for j in range(A.shape[1]):
            ax.text(j, i, f"{A[i, j]:.2f}", ha="center", va="center", fontsize=5.8,
                    color="white" if A[i, j] > 0.55 else "#252525")
    ax.set_xticks(range(len(CT)))
    ax.set_xticklabels(["cardiomyocyte", "fibroblast", "smooth muscle"],
                       fontsize=6.0, rotation=30, ha="left", rotation_mode="anchor")
    ax.xaxis.tick_top(); ax.tick_params(axis="x", length=0, pad=3)
    ax.set_yticks(range(len(T)))
    ax.set_yticklabels(T.region, fontsize=6.0)
    ax.tick_params(axis="y", length=0, pad=3)
    for i, t in enumerate(ax.get_yticklabels()):
        t.set_color("#252525" if T.region.iloc[i].split()[0] in ("X5", "E7", "E8")
                    else "#6A6A6A")
    for sp in ax.spines.values():
        sp.set_visible(False)
    for i in range(len(T)):
        ax.text(len(CT) - 0.42, i, str(int(T.nCpG.iloc[i])), ha="left", va="center",
                fontsize=5.4, color="#6A6A6A")
    ax.text(len(CT) - 0.42, -0.72, "CpGs", ha="left", va="center",
            fontsize=5.4, color="#6A6A6A")
    cax = fig.add_axes([0.335, 0.025, 0.46, 0.028])
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=plt.get_cmap("BuPu")),
                      cax=cax, orientation="horizontal")
    cb.set_ticks([0, 0.5, 1.0]); cb.ax.tick_params(labelsize=5.4, length=1.6, pad=1.2)
    cb.outline.set_linewidth(0.35); cb.outline.set_edgecolor("#8A8A8A")
    cb.set_label("mCpG fraction", fontsize=5.8, labelpad=1.6)
    # Methods: 2b
    # 1. Mean fraction of methylated CpGs over each region, from the sorted-cell WGBS tracks
    #    of the locus panels.
    # 2. Rows are the promoter CpG island and the six candidate elements; X5, E7 and E8 are black.
    # 3. Endothelium is omitted.
    fig.savefig(OUT / "panel_fig2b_meth_heatmap.svg")
    fig.savefig(OUT / "panel_fig2b_meth_heatmap.png", dpi=400)
    plt.close(fig)
    print("wrote", OUT / "panel_fig2b_meth_heatmap.svg")
    print(T.to_string(index=False))


if __name__ == "__main__":
    fig_2a()
    fig_2b()
    fig_2c()
