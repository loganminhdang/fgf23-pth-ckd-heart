"""Draw element selection, methylation and the FGFR4 locus through the lineage, human and mouse.

Element selection: counts through the selection criteria.
Sorted-cell methylation: each element in four sorted heart populations, and the
    cardiomyocyte-minus-fibroblast difference against flanking element-free windows.
d  H3K27ac and methylation in pluripotent cells, in vitro cardiomyocytes, adult
   left ventricle, and skeletal myoblast and myotube, with published calls.
Mouse: orthologous elements, H3K27ac and methylation, and Fgfr4 expression over development.

Related: ``fgfr4_enhancer_development.svg`` (stage medians) and
``fgfr4_lineage_locus.svg`` (full locus with H3K4me1 and fetal organs).
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FixedFormatter

from fgfr4lic import locus as lc

apply_figure_style(sizes=(7, 6, 6))
FG_COL, PT_COL = "#08519c", "#e6550d"
MYO_COL, CARD_COL, OTH_COL = "#c2185b", "#08519c", "#969696"
WINDOW = (177_060_000, 177_140_000)

# ---- the committed tables ----------------------------------------------
M = pd.read_csv(DERIVED / "cm_methylation_fgfr4_vs_pth1r.tsv", sep="\t")
CRIT = pd.read_csv(DERIVED / "element_criteria.tsv", sep="\t")
GENES = pd.read_csv(DERIVED / "gene_models.tsv", sep="\t")
GENES = GENES[GENES.locus == "FGFR4"]
MGENES = pd.read_csv(DERIVED / "gene_models_mouse.tsv", sep="\t")
MEXP = pd.read_csv(DERIVED / "mouse_expression.tsv", sep="\t")


#: ENCODE ages are free text; everything from ten weeks on is one adult group.
def mouse_stage(age):
    a = str(age).strip()
    if a.endswith("days") and float(a.split()[0]) > 5:
        return float(a.split()[0])
    if a == "0 days":
        return 19.5
    return 22.0


TR = np.load(f"{DERIVED}/tracks_human_lineage.npz", allow_pickle=True)
MB = np.load(f"{DERIVED}/methylation_human_lineage.npz", allow_pickle=True)
ML = np.load(f"{DERIVED}/methylation_sorted.npz", allow_pickle=True)
MTR = np.load(f"{DERIVED}/tracks_mouse_lineage.npz", allow_pickle=True)
MMB = np.load(f"{DERIVED}/methylation_mouse_lineage.npz", allow_pickle=True)

#: Mouse orthologues are placed by offset from the mouse Fgfr4 TSS, not by liftover.
MOUSE_TSS = 55_152_817
MOFF = {"X5": (2340, 3045), "E7": (10528, 11663), "E8": (16037, 17269)}
MELEM = {k: (MOUSE_TSS + a, MOUSE_TSS + b) for k, (a, b) in MOFF.items()}
MWINDOW = (55_125_000, 55_220_000)
MHEART, MLIMB, MGASTRO = "#08519c", "#e6550d", "#a63603"

ELEM = ["X5", "E7", "E8"]
ECOL = {"X5": "#6baed6", "E7": "#2171b5", "E8": "#08306b"}
BG = (0.033, 0.065)          # flanking 20 kb control windows, CM - fibroblast

fig = plt.figure(figsize=(7.2, 11.4))
outer = GridSpec(4, 1, figure=fig, height_ratios=[0.92, 3.18, 1.94, 1.00],
                 hspace=0.30, left=0.085, right=0.980, top=0.958, bottom=0.040)

# ---- element selection --------------------------------------------------
row1 = outer[0].subgridspec(1, 3, width_ratios=[0.80, 1.00, 0.74], wspace=0.78)
axa = fig.add_subplot(row1[0, 0])
f = CRIT[CRIT.locus == "FGFR4"]
STEPS = [("elements at the locus", len(f)),
         ("all four criteria", int(f.candidate.sum())),
         ("primed (H3K4me1 > H3K27ac)", int(f.primed.sum())),
         ("CM − fibro > 0.5", int((f.mCpG_diff > 0.5).sum()))]
yy = np.arange(len(STEPS))[::-1]
axa.barh(yy, [n for _, n in STEPS], height=0.62, lw=0,
         color=["#d9d9d9", "#bdbdbd", "#6baed6", "#08519c"], zorder=3)
for y_, (lab, n) in zip(yy, STEPS):
    axa.text(n + 0.45, y_, str(n), va="center", ha="left", fontsize=6.4,
             color="#252525", zorder=4)
axa.set_yticks(yy); axa.set_yticklabels([lab for lab, _ in STEPS], fontsize=6.0)
axa.tick_params(axis="y", length=0, pad=2)
axa.set_xlim(0, 20); axa.set_xticks([0, 5, 10, 15])
axa.set_ylim(-0.65, len(STEPS) - 0.35)
axa.set_xlabel("elements", fontsize=6.3, labelpad=2)
set_frame(axa, "open"); axa.spines["left"].set_visible(False)
panel_letter(axa, "a", dx=-0.52, dy=1.10)

# ---- methylation across sorted heart cell types --------------------------
axb = fig.add_subplot(row1[0, 1])
CT = ["Cardiomyocyte", "Heart fibroblast", "Smooth muscle", "Endothelium"]
ORD = ["promoter CpG island", "X5  +2.5 kb", "E7  +7.9 kb", "E8  +11.8 kb",
       "MANE TSS ±500", "PA1 CpG island", "P8  −9.8 kb", "CMU4  +36.3 kb"]
RL = {"promoter CpG island": "promoter CGI", "X5  +2.5 kb": "X5  +2.5 kb",
      "E7  +7.9 kb": "E7  +7.9 kb", "E8  +11.8 kb": "E8  +11.8 kb",
      "MANE TSS ±500": "MANE TSS", "PA1 CpG island": "PA1 CGI  +5.5 kb",
      "P8  −9.8 kb": "P8  −9.8 kb", "CMU4  +36.3 kb": "CMU4  +36.3 kb"}
Mi = M.set_index("region").loc[ORD].reset_index()
A = Mi[CT].values
diff = (Mi["Cardiomyocyte"] - Mi["Heart fibroblast"]).values

im = axb.imshow(A, cmap=plt.get_cmap("BuPu"), vmin=0, vmax=1, aspect="auto")
for i in range(A.shape[0]):
    for j in range(A.shape[1]):
        axb.text(j, i, f"{A[i, j]:.2f}", ha="center", va="center", fontsize=5.8,
                 color="white" if A[i, j] > 0.55 else "#252525")
axb.set_xticks(range(4))
axb.set_xticklabels(["cardiomyocyte", "fibroblast", "smooth muscle", "endothelium"],
                    fontsize=6.0, rotation=30, ha="left", rotation_mode="anchor")
axb.xaxis.tick_top(); axb.tick_params(axis="x", length=0, pad=3)
axb.set_yticks(range(len(ORD)))
axb.set_yticklabels([RL[r] for r in ORD], fontsize=6.0)
axb.tick_params(axis="y", length=0, pad=3)
for i, t in enumerate(axb.get_yticklabels()):
    t.set_color(FG_COL if i < 4 else PT_COL)
axb.axhline(3.5, color="white", lw=1.6)
set_frame(axb, "none"); panel_letter(axb, "b", dx=-0.47, dy=1.22)
for y0, y1, nm, col in [(-0.5, 3.5, "FGFR4", FG_COL), (3.5, 7.5, "PTH1R", PT_COL)]:
    axb.text(-0.60, (y0 + y1) / 2, nm, transform=axb.get_yaxis_transform(),
             rotation=90, ha="center", va="center", fontsize=7, style="italic",
             color=col)
bpos = axb.get_position()
cax = fig.add_axes([bpos.x0, bpos.y0 - 0.040, bpos.width * 0.62, 0.0085])
cb = fig.colorbar(im, cax=cax, orientation="horizontal")
cb.set_ticks([0, 0.5, 1]); cb.ax.tick_params(labelsize=5.4, length=2, pad=1)
cb.set_label("mCpG fraction", fontsize=5.8, labelpad=1)
cb.outline.set_linewidth(0.4)

# ---- cardiomyocyte minus fibroblast, against flanking windows ------------
axc = fig.add_subplot(row1[0, 2])
yb = np.arange(len(ORD))
axc.axvspan(BG[0], BG[1], color="#d9d9d9", lw=0, zorder=0)
axc.axvline(0, color="#252525", lw=0.7, zorder=1)
axc.barh(yb, diff, 0.62, color=[FG_COL] * 4 + [PT_COL] * 4, lw=0, zorder=2)
axc.set_ylim(len(ORD) - 0.5, -0.5)
axc.set_yticks(yb)
axc.set_yticklabels([RL[r] for r in ORD], fontsize=5.6)
for i, t in enumerate(axc.get_yticklabels()):
    t.set_color(FG_COL if i < 4 else PT_COL)
axc.tick_params(axis="y", length=0, pad=2)
axc.spines["left"].set_visible(False)
axc.set_xlim(-0.25, 0.78); axc.set_xticks([-0.2, 0, 0.2, 0.4, 0.6])
axc.set_xlabel("mCpG difference\ncardiomyocyte − fibroblast", fontsize=6.3,
               labelpad=2, linespacing=1.25)
axc.axhline(3.5, color="#ffffff", lw=1.6, zorder=3)
set_frame(axc, "open"); axc.spines["left"].set_visible(False)
panel_letter(axc, "c", dx=-0.42, dy=1.22)

# ---- d: the locus through the lineage ------------------------------------
row2 = outer[1].subgridspec(1, 2, width_ratios=[0.205, 1.0], wspace=0.0)

AC = [("pluripotent (H1)", "pluripotent (H1)", lc.PLURI),
      ("cardiomyocyte, in vitro", "cardiomyocyte, in vitro", lc.CARD),
      ("left ventricle, adult", "left ventricle, adult", lc.CARD),
      ("skeletal myoblast", "skeletal myoblast", lc.SKEL),
      ("skeletal myotube", "skeletal myotube", lc.SKEL)]
panel = []
for i, (track, lab, col) in enumerate(AC):
    panel.append({"kind": "signal", "group": "ac", "label": lab, "colour": col,
                  "y": lc.load_signal(TR, f"H3K27ac  {track}"),
                  "title": "H3K27ac" if i == 0 else None})
for src, key, lab, col in [(MB, "left ventricle, adult", "left ventricle, adult\n(bulk)", lc.CARD),
                           (MB, "skeletal myoblast", "skeletal myoblast\n(bulk)", lc.SKEL),
                           (ML, "FGFR4|Cardiomyocyte", "cardiomyocyte\n(sorted nuclei)", lc.CARD)]:
    panel.append({"kind": "meth", "label": lab, "colour": col,
                  "pos": src[f"{key}|pos"], "val": src[f"{key}|val"]})
panel.append({"kind": "validation"})
panel.append({"kind": "genes"})

axd = lc.draw_stack(fig, row2[0, 1], panel, WINDOW, GENES, unbanded=lc.UNBANDED,
                    fontsize=6.0)
_p = row2[0, 1].get_position(fig)
fig.text(_p.x0 - 0.072, _p.y1 + 0.004, "d", fontsize=9, fontweight="bold",
         ha="left", va="bottom")

# ---- the same locus in mouse ---------------------------------------------
row3 = outer[2].subgridspec(1, 2, width_ratios=[0.205, 1.0], wspace=0.0)
mpanel = [
    {"kind": "signal", "group": "mac", "label": "heart, adult", "colour": MHEART,
     "y": lc.load_signal(MTR, "H3K27ac  heart, adult"), "title": "H3K27ac"},
    {"kind": "signal", "group": "mac", "label": "gastrocnemius, adult",
     "colour": MGASTRO, "y": lc.load_signal(MTR, "H3K27ac  gastrocnemius, adult")},
]
for key, lab, col in [("limb, e11.5", "limb, E11.5", MLIMB),
                      ("limb, e15.5", "limb, E15.5", MLIMB),
                      ("heart, adult", "heart, adult", MHEART)]:
    mpanel.append({"kind": "meth", "label": lab, "colour": col,
                   "pos": MMB[f"{key}|pos"], "val": MMB[f"{key}|val"]})
mpanel.append({"kind": "genes"})
axe = lc.draw_stack(fig, row3[0, 1], mpanel, MWINDOW, MGENES, elements=MELEM,
                    fontsize=6.0, xlabel="chr13 position, mm10 (Mb)")
_pe = row3[0, 1].get_position(fig)
fig.text(_pe.x0 - 0.072, _pe.y1 + 0.004, "e", fontsize=9, fontweight="bold",
         ha="left", va="bottom")
fig.add_subplot(row3[0, 0]).axis("off")

# ---- mouse Fgfr4 expression (limb is whole limb bud) ---------------------
row4 = outer[3].subgridspec(1, 2, width_ratios=[0.40, 1.0], wspace=0.08)
axf = fig.add_subplot(row4[0, 0])
mex = MEXP.assign(stage=[mouse_stage(a) for a in MEXP.age])
STG = [10.5, 11.5, 12.5, 13.5, 14.5, 15.5, 16.5, 19.5, 22.0]
FLOOR = 0.04
for tis, col in (("limb", MLIMB), ("heart", MHEART)):
    t = mex[mex.tissue == tis]
    zero = t.TPM <= 0
    axf.scatter(t.loc[~zero, "stage"], t.loc[~zero, "TPM"], s=8, lw=0, color=col,
                alpha=0.85, zorder=3)
    axf.scatter(t.loc[zero, "stage"], np.full(zero.sum(), FLOOR), s=8,
                facecolors="none", edgecolors=col, linewidths=0.6, zorder=3)
    med = (t.assign(v=t.TPM.clip(lower=FLOOR)).groupby("stage").v.median()
           .reindex(STG).dropna())
    axf.plot(med.index, med.values, color=col, lw=1.1, zorder=4)
axf.axvspan(11.5, 15.5, color="#f0f0f0", lw=0, zorder=0)
axf.set_yscale("log"); axf.set_ylim(FLOOR * 0.75, 70); axf.set_xlim(9.9, 22.8)
axf.set_xticks([10.5, 12.5, 14.5, 16.5, 19.5, 22.0])
axf.set_xticklabels(["E10.5", "E12.5", "E14.5", "E16.5", "P0", "adult"],
                    fontsize=5.4, rotation=42, ha="right", rotation_mode="anchor")
axf.tick_params(axis="x", length=2, width=0.5, pad=1)
axf.yaxis.set_major_locator(FixedLocator([0.1, 1, 10]))
axf.yaxis.set_major_formatter(FixedFormatter(["0.1", "1", "10"]))
axf.yaxis.set_minor_locator(FixedLocator([]))
axf.set_ylabel("mouse $\\it{Fgfr4}$ (TPM)", fontsize=6.0, labelpad=2)
axf.text(13.5, 26, "limb", color=MLIMB, fontsize=6.2, ha="center", va="center")
axf.text(19.0, 0.30, "heart", color=MHEART, fontsize=6.2, ha="center", va="center")
set_frame(axf, "open"); panel_letter(axf, "f", dx=-0.30, dy=1.10)

# ---- legend --------------------------------------------------------------
axz = fig.add_subplot(row4[0, 1]); axz.axis("off")
axz.legend(handles=[Patch(facecolor=lc.PLURI, label="pluripotent"),
                    Patch(facecolor=lc.CARD, label="cardiac lineage"),
                    Patch(facecolor=lc.SKEL, label="skeletal muscle lineage"),
                    Patch(facecolor=MLIMB, label="mouse limb"),
                    Patch(facecolor=MGASTRO, label="mouse gastrocnemius"),
                    Patch(facecolor=lc.HL, label="X5, E7, E8"),
                    Patch(facecolor=lc.SEN_SKM,
                          label="Sen 2025, skeletal muscle"),
                    Patch(facecolor=lc.SEN_MYOB, edgecolor="#31a354",
                          label="Sen 2025, myoblast"),
                    Line2D([], [], marker="v", ms=3.2, lw=0, color=lc.REPORTER,
                           label="Cao 2010 reporter assay"),
                    Patch(facecolor="none", edgecolor=lc.REPORTER,
                          label="Lagha 2008 reporter assay")],
           loc="center left", bbox_to_anchor=(-0.02, 0.62), frameon=False,
           fontsize=5.8, handlelength=1.0, handleheight=0.85, ncol=3,
           handletextpad=0.40, labelspacing=0.45, columnspacing=1.4)

# Methods: fgfr4_fig2_licensing.svg
# 1. Selection: the seventeen elements are every ENCODE cCRE and heart DNase peak in the
#    200 kb around FGFR4. The four criteria are: called a cCRE with enhancer-like
#    signature; accessible in heart DNase; H3K4me1 above the window median; and linked to
#    FGFR4 by at least one enhancer-gene method. None is methylation or H3K27ac.
# 2. Methylation: mean CpG methylation over each element, Loyfer 2023 sorted-cell WGBS
#    atlas, donor-merged tracks; CpG counts per element run from 8 to 250.
# 3. Difference: cardiomyocyte minus heart-fibroblast methylation. The grey band is the
#    same difference over two flanking 20 kb windows free of called elements, +0.033 and
#    +0.065.
# 4. d: signal is ENCODE GRCh38 preferred-default bigWig, averaged over the replicate
#    files of one experiment per cell type and read at 2,000 equal bins. The five H3K27ac
#    rows share one y scale (the largest value over those rows); each row prints its own
#    maximum in grey.
# 5. d: methylation is per CpG, unsmoothed. The two bulk rows are ENCODE WGBS read from the
#    bedMethyl with CpG under 3 reads dropped; the sorted row is the Loyfer 2023 atlas,
#    donor-merged.
# 6. d: the published row carries skeletal-muscle-hypomethylated DMRs from Sen 2025
#    Figure 6d; myoblast-hypomethylated DMRs from Sen 2025 Supplementary Table S1; and
#    reporter-validated enhancers, as triangles for Cao 2010 FGFR4.E1 and FGFR4.E2 and an
#    open bar for the Lagha 2008 Pax3 enhancer. The Sen SkM DMR coordinates were read off
#    the published figure, calibrated on the three myoblast DMR boxes with exact
#    coordinates in the table. Features narrower than 320 bp are drawn at 320 bp.
# 7. d: bands mark X5, E7 and E8; E9 and E12 are labelled in grey as defined but unselected.
# 8. Mouse: the orthologues of the same three elements, placed by offset from the Fgfr4
#    start site, in ENCODE mouse H3K27ac. Bars are medians with the individual experiments
#    over them: heart eleven experiments, limb bud six, gastrocnemius one.
out = FIGURES / "fgfr4_fig2_licensing.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
