#!/usr/bin/env python3
"""Draw standalone panels (SVG and PNG) in work/, one function per panel; style is in house.py.

fig_1b, fig_1c   receptor dot plots by cell type (panels 1a and 1c)
fig_1d           multiome per-donor detection (panel 1d)
fig_1e           mouse cardiomyocyte detection per mouse (panel 1g)
fig_2b           methylation of six candidate elements in sorted cells
fig_3b           methylation of X5, E7 and E8 across human lineage stages
fig_3e           FGFR4 expression in the same five stages (panel 3c)
fig_3c, fig_3d   mouse E8 methylation and Fgfr4 expression (panels S2b and S2c)
fig_5e           PTH and phosphate mutually adjusted (panel 5e)
fig_5f           PTH1R dot plot by cell type
fig_s2d          author-label agreement matrix

    python3 new_panels.py [data_dir] [work_dir]
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

sys.path.insert(0, str(Path(__file__).resolve().parent))
from house import (ACCENT, CARD, DOT_EC, FIBRO, FS_AB, FS_ANNOT, FS_LAB, FS_TICK,  # noqa: E402
                   FS_TINY,
                   FS_TITLE, HAIR, INK, LW_AXIS, LW_DATA, LW_REF, NEUTRAL, PLURI,
                   PRIMARY, SKEL, SUBTLE, axes_mm, ci_row, frame, mm_figure, plt,
                   restyle, ytick_marks)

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


def save(fig, name):
    WORK.mkdir(parents=True, exist_ok=True)
    fig.savefig(WORK / f"{name}.svg")
    fig.savefig(WORK / f"{name}.png", dpi=600)
    print(f"wrote {WORK / name}.svg")
    return fig


# ---------------------------------------------------------------- fig_1b
GENES_1B = ["FGFR1", "FGFR2", "FGFR3", "KLB", "KL", "FGFR4", "PTH1R", "FGF23"]
#: One vocabulary for the atlas (Cell Ontology labels) and the multiome cohort.
SHORT = {# the HeartMap atlas
         "regular ventricular cardiac myocyte": "ventricular cardiomyocyte",
         "regular atrial cardiac myocyte": "atrial cardiomyocyte",
         "vascular associated smooth muscle cell": "smooth muscle",
         "fibroblast of cardiac tissue": "fibroblast",
         "endothelial cell of lymphatic vessel": "lymphatic endothelium",
         "cardiac endothelial cell": "endothelium",
         "endocardial cell": "endocardium",
         "mesothelial cell of epicardium": "epicardium",
         "cardiac neuron": "neuron",
         # the multiome cohort
         "vCM": "ventricular cardiomyocyte", "aCM": "atrial cardiomyocyte",
         "Pericyte": "pericyte", "SM": "smooth muscle",
         "Fibroblast": "fibroblast", "Endothelial": "endothelium",
         "Endocardial": "endocardium", "Epicardial": "epicardium",
         "Adipocyte": "adipocyte", "Neuronal": "neuron",
         "Myeloid": "myeloid", "Lymphoid": "lymphocyte"}

#: Cell-type order for fig_1b and fig_1c, ranked on the display name after SHORT.
#: The first keyword that matches wins, so specific ones come first.
CELL_ORDER = ["ventricular cardiomyocyte", "atrial cardiomyocyte", "pericyte",
              "smooth muscle", "fibroblast", "lymphatic", "endocardi",
              "endotheli", "epicard", "adipocyte", "neuron", "macrophage",
              "myeloid", "lymphocyte", "mast"]


def cell_rank(label):
    """Position of a cell type in CELL_ORDER, by the first keyword it carries."""
    low = label.lower()
    for i, key in enumerate(CELL_ORDER):
        if key in low:
            return i
    return len(CELL_ORDER)


def ordered_cells(labels):
    """Bottom-to-top order, cardiomyocytes lowest."""
    return sorted(labels, key=lambda c: (-cell_rank(SHORT.get(c, c)), c))


#: Shortened mouse annotation names.
SHORT_MOUSE = {"Ventricular cardiomyocytes": "Cardiomyocytes",
               "Lymphatic endothelial": "Lymphatic EC",
               "Neuronal/glial": "Neural/glial"}


# The CKD-MBD receptor set, shared by fig_1b and fig_1c; a panel draws only the genes its table holds.
GENES_MBD = ["FGFR1", "FGFR2", "FGFR3", "FGFR4", "KL", "KLB", "FGF23",
             "PTH1R", "PTH2R", "VDR", "CASR", "SLC20A1", "SLC20A2"]
MBD_GROUPS = [(7, "FGF23-Klotho"), (9, "PTH"), (11, "Vit D / Ca"),
              (13, "Phosphate")]


def mbd_axis(ax, genes, y_top):
    """Gene tick labels, then a rule and label over each axis group."""
    ax.set_xticks(range(len(genes)))
    # Plain italic text: mathtext italicises digits differently in matplotlib 3.10 and 3.11.
    ax.set_xticklabels([g for g in genes], rotation=45, ha="right",
                       fontsize=FS_AB, color=INK, fontstyle="italic")
    mbd_axis_rules(ax, genes, y_top)


def mbd_axis_rules(ax, genes, y_top):
    """A rule and label over each axis group, at the full set's x positions."""
    start = 0
    for end, name in MBD_GROUPS:
        members = [GENES_MBD.index(g) for g in genes if g in GENES_MBD[start:end]]
        start = end
        if not members:
            continue
        lo, hi = min(members) - 0.34, max(members) + 0.34
        ax.plot([lo, hi], [y_top, y_top], color=SUBTLE, lw=0.5,
                clip_on=False, zorder=4)
        ax.text((lo + hi) / 2, y_top + 0.26, name, fontsize=FS_TINY - 0.4,
                color=SUBTLE, ha="center", va="bottom", clip_on=False)


def fig_1b():
    t = pd.read_csv(DATA / "by_celltype.csv")
    t = t[t["cell_type__ontology_label"] != "cell"]          # unassigned nuclei
    genes = [g for g in GENES_MBD if g in set(t["gene"])]
    det = t.pivot(index="cell_type__ontology_label", columns="gene",
                  values="detection_pct")[genes]
    expr = t.pivot(index="cell_type__ontology_label", columns="gene",
                   values="mean_expr")[genes]
    order = ordered_cells(det.index)
    det, expr = det.loc[order], expr.loc[order]
    # n_cells repeats per gene, so count the nuclei of one gene only
    n_nuclei = int(t[t["gene"] == genes[0]]["n_cells"].sum())

    size = (120.0, 60.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 30.0, 106.0, 11.0, 43.0)
    norm, cmap = Normalize(0, float(np.nanmax(expr.values))), plt.get_cmap("Blues")
    for j, g in enumerate(genes):
        ax.scatter(np.full(len(order), j), np.arange(len(order)),
                   s=np.clip(det[g].to_numpy(float), 0, None) / 100.0 * 42.0,
                   c=[cmap(norm(v)) for v in expr[g].to_numpy(float)],
                   edgecolors=DOT_EC, linewidths=0.25, zorder=3)
    mbd_axis(ax, genes, len(order) - 0.25)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([SHORT.get(c, c) for c in order], fontsize=FS_AB, color=INK)
    ax.set_xlim(-0.7, len(genes) - 0.3)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.grid(color=HAIR, lw=0.3, alpha=0.85, zorder=0)
    frame(ax)

    cax = axes_mm(fig, size, 109.0, 110.6, 14.0, 32.0)
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    bar.set_label("Mean expression", fontsize=FS_TINY, labelpad=2.5)
    bar.outline.set_linewidth(0.35)
    bar.outline.set_edgecolor("#8A8A8A")
    bar.ax.tick_params(width=0.35, length=1.4, pad=1.8, labelsize=FS_TINY - 0.6)

    handles = [ax.scatter([], [], s=v / 100.0 * 42.0, c="white", edgecolors=DOT_EC, linewidths=0.25)
               for v in (1, 10, 25, 50)]
    legend = fig.legend(handles, ["1", "10", "25", "50"], title="Nuclei detected (%)",
                        loc="upper left", bbox_to_anchor=(30.0 / size[0], 1 - 49.4 / size[1]),
                        ncol=4, frameon=False, fontsize=FS_TINY, handlelength=1.0,
                        handletextpad=0.4, columnspacing=1.2, labelspacing=0.3, borderpad=0.0)
    legend.get_title().set_fontsize(FS_TINY)
    legend.get_title().set_color(SUBTLE)
    fig.text(68.0 / size[0], 1 - 4.0 / size[1],
             "CKD-MBD receptor detection across cardiac cell types",
             fontsize=FS_TITLE, color=TITLE_COLOUR, ha="center", va="baseline")
    fig.text(30.0 / size[0], 1 - 58.2 / size[1],
             f"{n_nuclei:,}".replace(",", " ") + f" nuclei, {len(order)} cell types",
             fontsize=FS_TINY, color=SUBTLE, ha="left", va="baseline")
    # Methods
    # 1. HeartMap atlas per-cell-type detection table (by_celltype.csv).
    # 2. Nuclei without an assigned cell type (atlas label "cell") are left out.
    # 3. Dot area is the percentage of nuclei with >= 1 count; colour is mean
    #    expression on one Blues scale across all genes.
    # 4. Genes are grouped by arm of the CKD-MBD axis.
    return save(fig, "panel_fig1b_heartmap")


# ---------------------------------------------------------------- fig_2b
# Mean CpG methylation in sorted ventricular cardiomyocytes and cardiac
# fibroblasts for the six elements that passed the initial screen.
ELEMENTS_2B = ["E2", "X5", "E7", "E8", "E15", "E16"]
FOCAL_2B = {"X5", "E7", "E8"}


def fig_2b():
    t = pd.read_csv(DATA / "Table_S19_element_criteria.tsv", sep="\t")
    t = t[(t["Locus"] == "FGFR4") & t["Element"].isin(ELEMENTS_2B)].set_index("Element")
    t = t.loc[ELEMENTS_2B]
    cm, fb, n = t["mCpG cardiomyocyte"], t["mCpG heart fibroblast"], t["CpGs (n)"]

    size = (86.0, 42.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 13.0, 78.0, 9.0, 30.0)
    x = np.arange(len(ELEMENTS_2B))
    wd = 0.34
    for i, el in enumerate(ELEMENTS_2B):
        focal = el in FOCAL_2B
        a = 1.0 if focal else 0.42
        ax.bar(i - wd / 2, cm.iloc[i], width=wd, color=CARD, alpha=a, lw=0, zorder=3)
        ax.bar(i + wd / 2, fb.iloc[i], width=wd, color=FIBRO, alpha=a, lw=0, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(ELEMENTS_2B, fontsize=FS_LAB, color=INK)
    for lab, el in zip(ax.get_xticklabels(), ELEMENTS_2B):
        if el in FOCAL_2B:
            lab.set_fontweight("bold")
    ax.set_xlim(-0.62, len(ELEMENTS_2B) - 0.38)
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("Mean CpG methylation")
    ax.grid(axis="y", color=HAIR, lw=0.35, alpha=0.9)
    frame(ax)
    for i in range(len(ELEMENTS_2B)):
        ax.text(i, -0.28, f"{int(n.iloc[i])}", ha="center", va="top",
                fontsize=FS_TINY, color=SUBTLE, transform=ax.get_xaxis_transform())
    ax.text(-0.62, -0.28, "CpGs", ha="right", va="top", fontsize=FS_TINY, color=SUBTLE,
            transform=ax.get_xaxis_transform())
    handles = [plt.Rectangle((0, 0), 1, 1, color=CARD, lw=0),
               plt.Rectangle((0, 0), 1, 1, color=FIBRO, lw=0)]
    ax.legend(handles, ["Ventricular cardiomyocyte", "Cardiac fibroblast"],
              loc="upper left", bbox_to_anchor=(0.0, 1.20), ncol=2, frameon=False,
              fontsize=FS_ANNOT, handlelength=0.9, handletextpad=0.45, columnspacing=1.4)
    fig.text(13.0 / size[0], 1 - 40.4 / size[1],
             "Bold: carried forward (cardiomyocyte − fibroblast ≥ 0.5)",
             fontsize=FS_TINY, color=SUBTLE, ha="left", va="baseline")
    # Methods
    # 1. Sorted-cell WGBS methylation per element at the FGFR4 locus
    #    (Table_S19_element_criteria.tsv).
    # 2. X5, E7 and E8 are carried forward and drawn at full saturation.
    # 3. Bars are the mean fraction of methylated CpGs over the element; the CpG
    #    count is printed under each pair.
    return save(fig, "panel_fig2b_sorted_mcpg")


# ---------------------------------------------------------------- fig_3b
# Methylation of X5, E7 and E8 through the human lineage, every sample drawn.
STAGES_3B = [("pluripotent", "Pluripotent", PLURI),
             ("mesoderm", "Mesoderm", PLURI),
             ("heart, embryonic", "Embryonic heart", CARD),
             ("left ventricle", "Left ventricle", CARD),
             ("skeletal myoblast", "Skeletal myoblast", SKEL)]


def fig_3b():
    t = pd.read_csv(DATA / "Table_S20_methylation_differentiation.tsv", sep="\t")
    keys = [k for k, _, _ in STAGES_3B]
    t = t[t["Stage"].isin(keys)]

    size = (86.0, 46.0)
    fig = mm_figure(*size)
    rng = np.random.default_rng(3)
    elements = ["X5", "E7", "E8"]
    axes = []
    for j, el in enumerate(elements):
        x0 = 12.0 + j * 24.6
        ax = axes_mm(fig, size, x0, x0 + 21.0, 8.0, 29.0)
        axes.append(ax)
        for i, (key, _, colour) in enumerate(STAGES_3B):
            v = t.loc[t["Stage"] == key, f"{el} mCpG"].to_numpy(float)
            v = v[~np.isnan(v)]
            if not len(v):
                ax.text(i, 0.5, "n.d.", ha="center", va="center", fontsize=FS_TINY, color=SUBTLE)
                continue
            jit = rng.uniform(-0.17, 0.17, size=len(v)) if len(v) > 1 else np.zeros(1)
            ax.scatter(i + jit, v, s=5.5, facecolors="white", edgecolors=colour,
                       linewidths=0.55, zorder=3)
            if len(v) > 1:
                ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=colour,
                        lw=1.2, solid_capstyle="butt", zorder=4)
        ax.set_xlim(-0.6, len(STAGES_3B) - 0.4)
        ax.set_ylim(0, 1.0)
        ax.set_xticks(range(len(STAGES_3B)))
        ax.set_xticklabels([lab for _, lab, _ in STAGES_3B], rotation=45, ha="right",
                           fontsize=FS_TINY, color=INK)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_yticklabels(["0.00", "0.25", "0.50", "0.75", "1.00"] if j == 0 else [])
        ax.grid(axis="y", color=HAIR, lw=0.35, alpha=0.9)
        ax.set_title(el, loc="center", fontsize=FS_LAB, color=INK, pad=3)
        frame(ax)
        ytick_marks(ax)
        restyle(ax, xtick=FS_TINY, ytick=FS_TINY)
    axes[0].set_ylabel("Mean CpG methylation", fontsize=FS_ANNOT)
    fig.text(12.0 / size[0], 1 - 43.6 / size[1],
             "One marker per experiment; bar = median where a stage has more than one",
             fontsize=FS_TINY, color=SUBTLE, ha="left", va="baseline")
    # Methods
    # 1. Whole-genome bisulphite methylation per element and biosample
    #    (Table_S20_methylation_differentiation.tsv).
    # 2. Five stages; the other biosamples (mesenchymal stem cell, right
    #    ventricle, smooth muscle) are left out.
    # 3. One marker per experiment; the bar is the stage median, drawn where n > 1.
    return save(fig, "panel_fig3b_lineage_mcpg")


# ---------------------------------------------------------------- fig_3c, fig_3d
DAYS = [10.5, 11.5, 12.5, 13.5, 14.5, 15.5]
TISSUE = {"heart": CARD, "limb": SKEL}


def _day(s):
    return float(str(s).split()[0])


def fig_3c():
    t = pd.read_csv(DATA / "Table_S22A_mouse_methylation.tsv", sep="\t")
    col = [c for c in t.columns if c.startswith("E8") and "desert" in c][0]
    t = t.assign(day=t["Stage"].map(_day))
    t = t[t["day"].isin(DAYS) & t["Tissue"].isin(TISSUE)]

    size = (57.0, 38.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 13.0, 54.0, 6.0, 25.0)
    ax.axhline(0.0, color=SUBTLE, lw=LW_REF, ls=(0, (2.5, 2)), zorder=1)
    for tissue, colour in TISSUE.items():
        d = t[t["Tissue"] == tissue].sort_values("day")
        ax.plot(d["day"], d[col], "-o", color=colour, lw=LW_DATA, ms=3.0,
                mec="white", mew=0.5, zorder=3, label=tissue.capitalize())
    ax.set_xlim(10.1, 15.9)
    ax.set_xticks(DAYS)
    ax.set_xticklabels([f"{d:g}" for d in DAYS])
    ax.set_xlabel("Embryonic day (E)")
    ax.set_ylabel("E8 − gene desert\n(CpG methylation)")
    ax.grid(axis="y", color=HAIR, lw=0.35, alpha=0.9)
    frame(ax)
    ax.legend(loc="lower left", frameon=False, fontsize=FS_ANNOT, handlelength=1.4,
              handletextpad=0.5, borderpad=0.0)
    restyle(ax, xtick=FS_TINY, ytick=FS_TINY, xlabel=FS_ANNOT, ylabel=FS_ANNOT)
    # Methods
    # 1. Mouse WGBS methylation at the candidate syntenic interval and at a
    #    matched gene desert (Table_S22A_mouse_methylation.tsv).
    # 2. The plotted value is the element minus the desert, per experiment.
    # 3. E10.5-E15.5, the stages with both tissues.
    return save(fig, "panel_fig3c_mouse_mcpg")


def fig_3d():
    t = pd.read_csv(DATA / "Table_S22C_mouse_expression.tsv", sep="\t")
    t = t.assign(day=t["Stage"].map(_day))
    t = t[t["day"].isin(DAYS) & t["Tissue"].isin(TISSUE)
          & (t["Series"] == "ENCODE fetal time course")]

    size = (57.0, 38.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 13.0, 54.0, 6.0, 25.0)
    for tissue, colour in TISSUE.items():
        d = t[t["Tissue"] == tissue].sort_values("day")
        ax.plot(d["day"], d["Fgfr4 TPM"], "-o", color=colour, lw=LW_DATA, ms=3.0,
                mec="white", mew=0.5, zorder=3, label=tissue.capitalize())
    ax.set_xlim(10.1, 15.9)
    ax.set_xticks(DAYS)
    ax.set_xticklabels([f"{d:g}" for d in DAYS])
    ax.set_ylim(0, None)
    ax.set_xlabel("Embryonic day (E)")
    ax.set_ylabel("$\\it{Fgfr4}$ (TPM)")
    ax.grid(axis="y", color=HAIR, lw=0.35, alpha=0.9)
    frame(ax)
    ax.legend(loc="upper left", frameon=False, fontsize=FS_ANNOT, handlelength=1.4,
              handletextpad=0.5, borderpad=0.0)
    restyle(ax, xtick=FS_TINY, ytick=FS_TINY, xlabel=FS_ANNOT, ylabel=FS_ANNOT)
    # Methods
    # 1. Mouse Fgfr4 expression in TPM (Table_S22C_mouse_expression.tsv).
    # 2. The ENCODE fetal time course only, with the stages and tissues of fig_3c.
    return save(fig, "panel_fig3d_mouse_tpm")


# ---------------------------------------------------------------- fig_5e
# One sub-axis per marker; the five wall and chamber dimensions are rows.
ROWS_5E = {"Septum, diastole": 5.2, "Septum, systole": 4.4, "Posterior wall, diastole": 3.6,
           "LV diameter, diastole": 2.4, "LV diameter, systole": 1.6}
MARKERS_5E = ["PTH", "Phosphate"]


def fig_5e():
    c = pd.read_csv(DATA / "Fig5e_supp_table9.tsv", sep="\t")
    c = c[c["Outcome"].isin(ROWS_5E)]
    limit = max(0.8, 1.05 * float(c[["ci_low", "ci_high"]].abs().max().max()))

    size = (88.0, 42.0)
    fig = mm_figure(*size)
    for j, marker in enumerate(MARKERS_5E):
        x0 = 30.0 + j * 27.0
        ax = axes_mm(fig, size, x0, x0 + 24.0, 8.0, 32.0)
        colour = PRIMARY if marker == "PTH" else NEUTRAL
        for x in (-0.5, 0.5):
            ax.axvline(x, color=HAIR, lw=0.35, zorder=0)
        ax.axvline(0, ls=(0, (2.5, 2)), lw=LW_REF, color=SUBTLE, zorder=1)
        for r in c[c["Marker"] == marker].itertuples():
            ci_row(ax, ROWS_5E[r.Outcome], r.estimate, r.ci_low, r.ci_high, colour)
        ax.set_xlim(-limit, limit)
        ax.set_xticks([-0.5, 0, 0.5])
        ax.set_xticklabels(["−0.5", "0", "0.5"])
        ax.set_ylim(1.0, 5.9)
        ax.set_yticks(list(ROWS_5E.values()))
        ax.set_yticklabels(list(ROWS_5E) if j == 0 else [])
        ax.set_title(marker, loc="center", fontsize=5.3, color=INK, pad=3)
        ax.spines["left"].set_visible(False)
        ax.grid(axis="x", color=HAIR, lw=0.35, alpha=0.9)
        frame(ax)
        ytick_marks(ax)
        restyle(ax, ytick=4.6, xtick=5.4)
    fig.text((30.0 + 81.0) / 2 / size[0], 1 - 37.2 / size[1],
             "Change (mm) per SD of marker", ha="center", va="center",
             fontsize=6.2, color=INK)
    fig.text(30.0 / size[0], 1 - 40.6 / size[1],
             "PTH and phosphate in one model; 523 echocardiograms, 200 patients",
             fontsize=FS_TINY, color=SUBTLE, ha="left", va="baseline")
    # Methods
    # 1. Estimates per SD of each marker from the model holding PTH and
    #    phosphate together (Fig5e_supp_table9.tsv).
    # 2. Dot is the estimate, bar the 95% interval.
    return save(fig, "panel_fig5e_mutual")


# ---------------------------------------------------------------- fig_3e
# FGFR4 expression in the populations of fig_3b.
def fig_3e():
    t = pd.read_csv(DATA / "human_developmental_expression.tsv", sep="\t")
    stages = [(k, lab, col) for k, lab, col in STAGES_3B]

    size = (62.0, 48.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 13.0, 58.0, 6.0, 27.0)
    rng = np.random.default_rng(5)
    for i, (key, lab, colour) in enumerate(stages):
        v = t.loc[t["label"] == key, "FGFR4"].to_numpy(float)
        v = v[np.isfinite(v)]
        if not len(v):
            ax.text(i, 1.0, "n.d.", ha="center", va="center", fontsize=FS_TINY, color=SUBTLE)
            continue
        jit = rng.uniform(-0.17, 0.17, size=len(v)) if len(v) > 1 else np.zeros(1)
        ax.scatter(i + jit, v, s=6.0, facecolors="white", edgecolors=colour,
                   linewidths=0.55, zorder=3)
        if len(v) > 1:
            ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=colour,
                    lw=1.2, solid_capstyle="butt", zorder=4)
    ax.set_yscale("log")
    ax.set_ylim(0.1, 100)
    ax.set_yticks([0.1, 1, 10, 100])
    ax.set_yticklabels(["0.1", "1", "10", "100"])
    ax.set_xlim(-0.6, len(stages) - 0.4)
    ax.set_xticks(range(len(stages)))
    ax.set_xticklabels([lab for _, lab, _ in stages], rotation=45, ha="right",
                       fontsize=FS_TINY, color=INK)
    ax.set_ylabel("$\\it{FGFR4}$ (TPM)", fontsize=FS_ANNOT)
    ax.grid(axis="y", color=HAIR, lw=0.35, alpha=0.9)
    frame(ax)
    ytick_marks(ax)
    restyle(ax, xtick=FS_TINY, ytick=FS_TINY)
    fig.text(13.0 / size[0], 1 - 46.0 / size[1],
             "One marker per experiment; bar = median",
             fontsize=FS_TINY, color=SUBTLE, ha="left", va="baseline")
    # Methods
    # 1. ENCODE RNA-seq gene quantifications, GRCh38, for the biosample terms of
    #    fig_3b (scripts/fetch_12_human_developmental_expression.py).
    # 2. Embryonic heart is limited to embryo and fetal biosamples; the ENCODE
    #    term "heart" also returns adult hearts.
    # 3. One marker per experiment; the bar is the median where n > 1.
    return save(fig, "panel_fig3e_human_expression")


# ---------------------------------------------------------------- fig_5f
# Dot plot of PTH1R across cardiac cell types; the two mural populations are banded.
MURAL = {"pericyte", "vascular associated smooth muscle cell"}
HL_BAND = "#fcdd8f"


def fig_5f():
    t = pd.read_csv(DATA / "celltype_detection.csv")
    t = t[t["cell_type__ontology_label"] != "cell"]          # unassigned nuclei
    t = t.sort_values("PTH1R_pct", ascending=True).reset_index(drop=True)
    labels = [SHORT.get(c, c) for c in t["cell_type__ontology_label"]]
    pct = t["PTH1R_pct"].to_numpy(float)
    mean = t["PTH1R_mean"].to_numpy(float)
    yy = np.arange(len(t))

    size = (88.0, 48.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 34.0, 48.0, 9.6, 42.0)

    for i, c in enumerate(t["cell_type__ontology_label"]):
        if c in MURAL:
            ax.axhspan(i - 0.46, i + 0.46, color=HL_BAND, alpha=0.55, lw=0, zorder=0)

    norm, cmap = Normalize(0, float(np.nanmax(mean))), plt.get_cmap("Blues")
    ax.scatter(np.zeros(len(t)), yy, s=pct / 100.0 * 56.0,
               c=[cmap(norm(v)) for v in mean], edgecolors=DOT_EC, linewidths=0.25, zorder=3)
    ax.set_xticks([0])
    ax.set_xticklabels(["PTH1R"], fontsize=FS_AB, color=INK, fontstyle="italic")
    ax.set_yticks(yy)
    ax.set_yticklabels(labels, fontsize=FS_AB, color=INK)
    ax.set_xlim(-0.8, 0.8)
    ax.set_ylim(-0.7, len(t) - 0.3)
    ax.grid(color=HAIR, lw=0.3, alpha=0.85, zorder=0)
    frame(ax)

    # Nuclei per row.
    for i, n in enumerate(t["n_nuclei"]):
        ax.text(1.10, i, f"{int(n):,}".replace(",", " "), transform=ax.get_yaxis_transform(),
                fontsize=FS_TINY, color=SUBTLE, ha="left", va="center")
    ax.text(1.10, len(t) - 0.25, "nuclei", transform=ax.get_yaxis_transform(),
            fontsize=FS_TINY, color=SUBTLE, ha="left", va="center")

    cax = axes_mm(fig, size, 68.0, 69.6, 9.6, 24.0)
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    bar.set_label("Mean expression", fontsize=FS_TINY, labelpad=2.5)
    bar.outline.set_linewidth(0.35)
    bar.outline.set_edgecolor("#8A8A8A")
    bar.ax.tick_params(width=0.35, length=1.4, pad=1.8, labelsize=FS_TINY - 0.6)

    handles = [ax.scatter([], [], s=v / 100.0 * 56.0, c="white", edgecolors=DOT_EC,
                          linewidths=0.25) for v in (1, 10, 20, 35)]
    legend = fig.legend(handles, ["1", "10", "20", "35"], title="Nuclei detected (%)",
                        loc="upper left", bbox_to_anchor=(63.0 / size[0], 1 - 26.0 / size[1]),
                        ncol=1, frameon=False, fontsize=FS_TINY, handlelength=1.0,
                        handletextpad=0.4, labelspacing=0.55, borderpad=0.0)
    legend.get_title().set_fontsize(FS_TINY)
    legend.get_title().set_color(SUBTLE)

    fig.text(0.5, 1 - 6.2 / size[1],
             "PTH1R is concentrated in pericytes and vascular smooth muscle",
             fontsize=FS_TITLE, color=TITLE_COLOUR, ha="center", va="baseline")
    # Methods
    # 1. HeartMap atlas per-cell-type detection table (celltype_detection.csv).
    # 2. Nuclei without an assigned cell type (atlas label "cell") are left out.
    # 3. Dot area is the percentage of nuclei with >= 1 count; colour is mean
    #    expression, as in fig_1b.
    # 4. Rows are ordered by PTH1R detection; pericytes and vascular smooth
    #    muscle are banded.
    return save(fig, "panel_fig5f_celltype_receptors")


# ---------------------------------------------------------------- fig_1c
# The fig_1b plot for the multiome cohort: same gene order, dot-size breaks and palette.
def fig_1c():
    t = pd.read_csv(DATA / "cohort_rna_receptors_by_celltype.tsv", sep="\t")
    genes = [g for g in GENES_MBD if g in set(t["gene"])]
    det = t.pivot(index="cell_type", columns="gene", values="pct_positive")[genes]
    expr = t.pivot(index="cell_type", columns="gene", values="mean_log1p_cp10k")[genes]
    order = ordered_cells(det.index)
    det, expr = det.loc[order], expr.loc[order]
    n_nuclei = int(t[t["gene"] == genes[0]]["n_nuclei"].sum())

    size = (120.0, 56.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 30.0, 106.0, 11.0, 39.0)
    norm, cmap = Normalize(0, float(np.nanmax(expr.values))), plt.get_cmap("Blues")
    # x positions come from the full gene set, as in fig_1b.
    xpos = [GENES_MBD.index(g) for g in genes]
    for j, g in zip(xpos, genes):
        ax.scatter(np.full(len(order), j), np.arange(len(order)),
                   s=np.clip(det[g].to_numpy(float), 0, None) / 100.0 * 42.0,
                   c=[cmap(norm(v)) for v in expr[g].to_numpy(float)],
                   edgecolors=DOT_EC, linewidths=0.25, zorder=3)
    ax.set_xticks(xpos)
    ax.set_xticklabels([g for g in genes], rotation=45, ha="right",
                       fontsize=FS_AB, color=INK, fontstyle="italic")
    mbd_axis_rules(ax, genes, len(order) - 0.25)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([SHORT.get(c, c) for c in order], fontsize=FS_AB, color=INK)
    ax.set_xlim(-0.7, len(GENES_MBD) - 0.3)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.grid(color=HAIR, lw=0.3, alpha=0.85, zorder=0)
    frame(ax)

    cax = axes_mm(fig, size, 109.0, 110.6, 13.0, 30.0)
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    bar.set_label("Mean expression", fontsize=FS_TINY, labelpad=2.5)
    bar.outline.set_linewidth(0.35)
    bar.outline.set_edgecolor("#8A8A8A")
    bar.ax.tick_params(width=0.35, length=1.4, pad=1.8, labelsize=FS_TINY - 0.6)

    handles = [ax.scatter([], [], s=v / 100.0 * 42.0, c="white", edgecolors=DOT_EC,
                          linewidths=0.25) for v in (1, 10, 25, 50)]
    legend = fig.legend(handles, ["1", "10", "25", "50"], title="Nuclei detected (%)",
                        loc="upper left", bbox_to_anchor=(30.0 / size[0], 1 - 45.4 / size[1]),
                        ncol=4, frameon=False, fontsize=FS_TINY, handlelength=1.0,
                        handletextpad=0.4, columnspacing=1.2, labelspacing=0.3, borderpad=0.0)
    legend.get_title().set_fontsize(FS_TINY)
    legend.get_title().set_color(SUBTLE)
    fig.text(68.0 / size[0], 1 - 4.0 / size[1],
             "The same receptors in an independent multiome cohort",
             fontsize=FS_TITLE, color=TITLE_COLOUR, ha="center", va="baseline")
    fig.text(30.0 / size[0], 1 - 54.2 / size[1],
             f"{n_nuclei:,}".replace(",", " ") + f" nuclei, {len(order)} cell types"
             + (f"; {', '.join(g for g in GENES_MBD if g not in genes)} not in this cohort's table"
                if len(genes) < len(GENES_MBD) else ""),
             fontsize=FS_TINY, color=SUBTLE, ha="left", va="baseline")
    # Methods
    # 1. Paired-Tag RNA of the multiome cohort, per cell type
    #    (cohort_rna_receptors_by_celltype.tsv).
    # 2. Dot area is the percentage of nuclei with >= 1 count; colour is mean
    #    log(1 + counts per 10,000) on this panel's own scale.
    return save(fig, "panel_fig1c_multiome")


# ---------------------------------------------------------------- fig_1e
# Mouse cardiomyocyte detection, one point per mouse, over the CKD-MBD set.
# Albumin is not expressed in heart, so its detection marks the ambient-RNA floor.
MOUSE_MBD = ["Fgfr1", "Fgfr2", "Fgfr3", "Fgfr4", "Kl", "Klb", "Fgf23",
             "Pth1r", "Pth2r", "Vdr", "Casr", "Slc20a1", "Slc20a2"]
# Receptors the cardiomyocyte expresses, as the upper reference.
MOUSE_REF = ["Adrb1", "Thra", "Igf1r"]
FLOOR_GENE = "Alb"
MOUSE_GROUPS = [("CKD-MBD", 0, 13), ("Cardiomyocyte receptors", 13, 16),
                ("floor", 16, 17)]


def fig_1e():
    m = pd.read_csv(DATA / "detection_by_mouse_celltype.csv")
    m = m[m["cell_type"] == "Ventricular cardiomyocytes"]
    genes = [g for g in MOUSE_MBD + MOUSE_REF + [FLOOR_GENE] if g in set(m["gene"])]
    floor = json.loads((DATA / "cm_contamination_floor.json").read_text())

    size = (176.0, 64.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 16.0, 172.0, 13.0, 46.0)
    FL = 0.004                                   # the zero row, below the axis break
    rng = np.random.default_rng(0)

    alb = m[m["gene"] == FLOOR_GENE]["detection_pct"].max()
    ax.axhspan(FL * 0.5, max(alb, FL), color="#f0f0f0", lw=0, zorder=0)
    ax.text(-0.5, max(alb, FL) * 0.78, "ambient RNA", fontsize=FS_TINY,
            color=SUBTLE, ha="left", va="top")

    for j, g in enumerate(genes):
        sub = m[m["gene"] == g]
        for grp, col, mark, dx in (("CON", CARD, "o", -0.16), ("CS", SKEL, "^", 0.16)):
            v = sub[sub["group"] == grp]["detection_pct"].to_numpy(float)
            y = np.where(v <= 0, FL, v)
            ax.scatter(j + dx + rng.uniform(-0.05, 0.05, len(y)), y, s=7, c=col,
                       marker=mark, edgecolors="none", alpha=0.85, zorder=3)
            if len(v):
                ax.plot([j + dx - 0.11, j + dx + 0.11],
                        [max(np.median(v), FL)] * 2, color="black", lw=1.1, zorder=4)

    ax.set_yscale("log")
    ax.set_ylim(FL * 0.5, 200)
    ax.set_yticks([FL, 0.01, 0.1, 1, 10, 100])
    ax.set_yticklabels(["0", "0.01", "0.1", "1", "10", "100"], fontsize=FS_TICK, color=INK)
    ax.set_ylabel("Cardiomyocyte nuclei\nwith transcript (%)", fontsize=FS_LAB, color=INK)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels([g for g in genes], rotation=45, ha="right",
                       fontsize=FS_AB, color=INK, fontstyle="italic")
    ax.set_xlim(-0.6, len(genes) - 0.4)
    ax.grid(axis="y", color=HAIR, lw=0.3, alpha=0.8, zorder=0)
    frame(ax)
    for name, lo, hi in MOUSE_GROUPS[:2]:
        members = [i for i, g in enumerate(genes)
                   if g in (MOUSE_MBD + MOUSE_REF)[lo:hi]]
        if not members:
            continue
        a_, b_ = min(members) - 0.34, max(members) + 0.34
        ax.plot([a_, b_], [330, 330], color=SUBTLE, lw=0.5, clip_on=False, zorder=4)
        ax.text((a_ + b_) / 2, 390, name, fontsize=FS_TINY - 0.4, color=SUBTLE,
                ha="center", va="bottom", clip_on=False)

    handles = [ax.scatter([], [], s=9, c=CARD, marker="o", edgecolors="none"),
               ax.scatter([], [], s=9, c=SKEL, marker="^", edgecolors="none")]
    legend = ax.legend(handles, ["Control (4)", "Chronic stress (4)"], loc="lower left",
                       frameon=False, fontsize=FS_ANNOT, handlelength=0.9,
                       handletextpad=0.4, labelspacing=0.3, borderpad=0.0)
    for tx in legend.get_texts():
        tx.set_color(INK)
    fig.text(0.5, 1 - 4.0 / size[1],
             "Mouse cardiomyocytes: the same receptors, one point per mouse",
             fontsize=FS_TITLE, color=TITLE_COLOUR, ha="center", va="baseline")
    fig.text(16.0 / size[0], 1 - 61.6 / size[1],
             f"{int(m[m['gene'] == genes[0]]['n_nuclei'].sum()):,}".replace(",", " ")
             + f" cardiomyocyte nuclei, 8 mice; other lineages' markers reach "
               f"{floor['median_pct']:.1f}% in these nuclei",
             fontsize=FS_TINY, color=SUBTLE, ha="left", va="baseline")
    # Methods
    # 1. Mouse left ventricle, PMID 40651984, per mouse and cell type
    #    (detection_by_mouse_celltype.csv); ventricular cardiomyocytes only.
    # 2. One point per mouse, four control and four chronic stress; the bar is
    #    the group median.
    # 3. A mouse with no detection is drawn on the "0" row below the axis break.
    # 4. The shaded band runs to the highest albumin detection.
    return save(fig, "panel_fig1e_mouse")


# ---------------------------------------------------------------- fig_s2d
def fig_s2d():
    t = pd.read_csv(DATA / "author_label_agreement.csv", index_col=0)
    rows, cols = list(t.index), list(t.columns)
    n = t.to_numpy(float)
    pct = n / n.sum(axis=1, keepdims=True) * 100.0        # row-wise

    size = (82.0, 54.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 38.0, 77.0, 6.4, 30.0)
    ax.imshow(pct, cmap="Blues", vmin=0, vmax=100, aspect="auto",
              interpolation="nearest")
    for i in range(len(rows)):
        for j in range(len(cols)):
            if n[i, j]:
                ax.text(j, i, f"{int(n[i, j])}", ha="center", va="center",
                        fontsize=FS_TINY - 0.6,
                        color="white" if pct[i, j] > 55 else INK)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([SHORT_MOUSE.get(c, c) for c in cols], rotation=90,
                       fontsize=FS_TINY, color=INK)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{SHORT_MOUSE.get(r, r)} ({int(n[i].sum())})"
                        for i, r in enumerate(rows)], fontsize=FS_TINY, color=INK)
    ax.tick_params(length=0, pad=1.6)
    for s in ax.spines.values():
        s.set_linewidth(0.4)
        s.set_edgecolor("#8A8A8A")
    ax.set_xlabel("This annotation", fontsize=FS_LAB, color=INK, labelpad=2.0)
    # Match by name, not position: the columns carry one cell type the rows lack.
    hit = sum(t.loc[r, r] for r in rows if r in t.columns)
    agree = hit / n.sum() * 100.0
    fig.text(0.5, 1 - 3.4 / size[1],
             f"Matches the published labels: {agree:.1f}% of "
             f"{int(n.sum()):,}".replace(",", " ") + " labelled nuclei",
             fontsize=FS_TITLE, color=TITLE_COLOUR, ha="center", va="baseline")
    # Methods
    # 1. Nuclei labelled in the published annotation, cross-tabulated against
    #    this pipeline's clusters (author_label_agreement.csv).
    # 2. Cell counts are printed; shading is the row percentage.
    return save(fig, "panel_s2d_agreement")


# ---------------------------------------------------------------- fig_1d
# Multiome per-donor detection in ventricular cardiomyocytes. The source table
# holds the genes that fetch_21_cohort_rna.py writes (a hardcoded trio); the
# panel draws whatever it holds.
def fig_1d():
    d = pd.read_csv(DATA / "cohort_rna_vcm_by_donor.tsv", sep="\t")
    genes = [g for g in ("FGFR1", "FGFR4", "PTH1R", "FGFR2", "FGFR3")
             if g in d.columns]
    genes = sorted(genes, key=lambda g: GENES_MBD.index(g))
    FL = 0.004
    rng = np.random.default_rng(0)

    size = (56.0, 60.0)
    fig = mm_figure(*size)
    ax = axes_mm(fig, size, 16.0, 53.0, 10.0, 44.0)
    for j, g in enumerate(genes):
        v = d[g].to_numpy(float)
        y = np.where(v <= 0, FL, v)
        col = "#b2182b" if g == "FGFR4" else NEUTRAL   # red for FGFR4
        ax.scatter(np.full(len(y), j) + rng.uniform(-0.17, 0.17, len(y)), y,
                   s=6, c=col, edgecolors="none", alpha=0.75, zorder=3)
        ax.plot([j - 0.28, j + 0.28], [max(np.median(v), FL)] * 2,
                color="black", lw=1.2, zorder=4)

    ax.set_yscale("log")
    ax.set_ylim(FL * 0.5, 300)
    ax.set_yticks([FL, 0.01, 0.1, 1, 10, 100])
    ax.set_yticklabels(["0", "0.01", "0.1", "1", "10", "100"], fontsize=FS_TICK, color=INK)
    ax.set_ylabel("Ventricular cardiomyocyte\nnuclei with transcript (%)",
                  fontsize=FS_LAB, color=INK)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels([g for g in genes], fontsize=FS_AB, color=INK,
                       fontstyle="italic")
    ax.set_xlim(-0.6, len(genes) - 0.4)
    ax.grid(axis="y", color=HAIR, lw=0.3, alpha=0.8, zorder=0)
    frame(ax)
    fig.text(0.5, 1 - 4.0 / size[1], f"Each of {len(d)} multiome donors",
             fontsize=FS_TITLE, color=TITLE_COLOUR, ha="center", va="baseline")
    k = genes.index("FGFR4")
    ax.text(len(genes) - 0.45, 1.2, f"median\n{np.median(d['FGFR4']):.3f}%",
            ha="right", va="bottom", fontsize=FS_ANNOT, color="#b2182b")
    # Methods
    # 1. Multiome cohort, ventricular cardiomyocytes, per donor
    #    (cohort_rna_vcm_by_donor.tsv); the bar is the median over donors.
    # 2. A donor with no detection is drawn on the "0" row below the axis break.
    return save(fig, "panel_fig1d_multiome")


PANELS = {"1b": fig_1b, "2b": fig_2b, "3b": fig_3b, "3c": fig_3c, "3d": fig_3d,
          "3e": fig_3e, "5e": fig_5e, "5f": fig_5f, "1c": fig_1c, "1d": fig_1d, "1e": fig_1e, "s2d": fig_s2d}


def main():
    names = [a for a in sys.argv[3:]] or list(PANELS)
    for n in names:
        fig = PANELS[n]()
        plt.close(fig)


if __name__ == "__main__":
    main()
