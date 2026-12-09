"""The mouse Fgfr4 locus, heart against skeletal muscle, with quantification and expression.

a   The orthologous interval: H3K27ac and H3K4me1 (one scale per mark) and methylation at four stages.
b   H3K27ac at the three elements as a multiple of the surrounding window median.
c   Mouse Fgfr4 expression across development in bulk heart and limb.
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
from matplotlib.ticker import FixedLocator, FixedFormatter

from fgfr4lic import locus as lc

apply_figure_style(sizes=(7, 6, 6))
HEART, LIMB, GASTRO = "#08519c", "#e6550d", "#a63603"
MOUSE_TSS = 55_152_817
MOFF = {"X5": (2340, 3045), "E7": (10528, 11663), "E8": (16037, 17269)}
MELEM = {k: (MOUSE_TSS + a, MOUSE_TSS + b) for k, (a, b) in MOFF.items()}
WINDOW = (55_125_000, 55_220_000)
ELEM = ["X5", "E7", "E8"]
ECOL = {"X5": "#6baed6", "E7": "#2171b5", "E8": "#08306b"}

MGENES = pd.read_csv(DERIVED / "gene_models_mouse.tsv", sep="\t")
MM = pd.read_csv(DERIVED / "mouse_chromatin.tsv", sep="\t")
MEXP = pd.read_csv(DERIVED / "mouse_expression.tsv", sep="\t")
MTR = np.load(f"{DERIVED}/tracks_mouse_lineage.npz", allow_pickle=True)
MMB = np.load(f"{DERIVED}/methylation_mouse_lineage.npz", allow_pickle=True)


#: ENCODE records age as free text; everything from ten weeks on is one adult group.
def mouse_stage(age):
    a = str(age).strip()
    if a.endswith("days") and float(a.split()[0]) > 5:
        return float(a.split()[0])
    if a == "0 days":
        return 19.5
    return 22.0


MEXP = MEXP.assign(stage=[mouse_stage(a) for a in MEXP.age])
MSTAGE = [10.5, 11.5, 12.5, 13.5, 14.5, 15.5, 16.5, 19.5, 22.0]
MTICK = ["E10.5", "", "E12.5", "", "E14.5", "", "E16.5", "P0", "adult"]
MFLOOR = 0.04        # floor for zero TPM on a log axis

fig = plt.figure(figsize=(7.2, 8.4))
outer = GridSpec(2, 1, figure=fig, height_ratios=[3.55, 1.05], hspace=0.40,
                 left=0.085, right=0.978, top=0.970, bottom=0.062)

# ---- a: the orthologous interval ----------------------------------------
row_a = outer[0].subgridspec(1, 2, width_ratios=[0.205, 1.0], wspace=0.0)
AC = [("heart, e14.5", "heart, E14.5", HEART),
      ("heart, adult", "heart, adult", HEART),
      ("limb, e15.5", "limb, E15.5", LIMB),
      ("gastrocnemius, adult", "gastrocnemius, adult", GASTRO)]
ME1 = [("heart, e14.5", "heart, E14.5", HEART),
       ("heart, adult", "heart, adult", HEART),
       ("limb, e15.5", "limb, E15.5", LIMB)]
panel = []
for i, (track, lab, col) in enumerate(AC):
    panel.append({"kind": "signal", "group": "ac", "label": lab, "colour": col,
                  "y": lc.load_signal(MTR, f"H3K27ac  {track}"),
                  "title": "H3K27ac" if i == 0 else None})
for i, (track, lab, col) in enumerate(ME1):
    panel.append({"kind": "signal", "group": "me1", "label": lab, "colour": col,
                  "y": lc.load_signal(MTR, f"H3K4me1  {track}"),
                  "title": "H3K4me1" if i == 0 else None})
for key, lab, col in [("heart, e14.5", "heart, E14.5", HEART),
                      ("heart, adult", "heart, adult", HEART),
                      ("limb, e11.5", "limb, E11.5", LIMB),
                      ("limb, e15.5", "limb, E15.5", LIMB)]:
    panel.append({"kind": "meth", "label": lab, "colour": col,
                  "pos": MMB[f"{key}|pos"], "val": MMB[f"{key}|val"]})
panel.append({"kind": "genes"})
axa = lc.draw_stack(fig, row_a[0, 1], panel, WINDOW, MGENES, elements=MELEM,
                    fontsize=6.0, xlabel="chr13 position, mm10 (Mb)")
_pa = row_a[0, 1].get_position(fig)
fig.text(_pa.x0 - 0.072, _pa.y1 + 0.004, "a", fontsize=9, fontweight="bold",
         ha="left", va="bottom")
fig.add_subplot(row_a[0, 0]).axis("off")

# ---- b, c: H3K27ac quantification; expression ---------------------------
bot = outer[1].subgridspec(1, 2, width_ratios=[1.0, 1.12], wspace=0.34)

axb = fig.add_subplot(bot[0, 0])
MTIS = [("heart", "heart", HEART), ("limb", "limb bud", LIMB),
        ("gastrocnemius", "gastrocnemius", GASTRO)]
mac = MM[MM["mark"] == "H3K27ac"]
w = 0.26
for ei, e in enumerate(ELEM):
    col = e + "__enr"
    for ti, (tis, _, tcol) in enumerate(MTIS):
        v = mac.loc[mac.tissue == tis, col].dropna().values
        if not len(v):
            continue
        x = ti + (ei - 1) * w
        axb.bar(x, np.median(np.clip(v, 0.5, None)), width=w * 0.86, lw=0,
                color=ECOL[e], zorder=3)
        if len(v) > 1:
            axb.scatter(np.full(len(v), x), np.clip(v, 0.5, None), s=4, lw=0,
                        color="#252525", alpha=0.55, zorder=4)
axb.axhline(1.0, color="#969696", lw=0.6, ls=(0, (3, 2)), zorder=1)
axb.set_yscale("log"); axb.set_ylim(0.5, 4000)
axb.yaxis.set_major_locator(FixedLocator([1, 10, 100, 1000]))
axb.yaxis.set_major_formatter(FixedFormatter(["1", "10", "100", "1,000"]))
axb.yaxis.set_minor_locator(FixedLocator([]))
axb.set_xticks(range(len(MTIS)))
axb.set_xticklabels([t for _, t, _ in MTIS], fontsize=6.0)
for t, (_, _, tcol) in zip(axb.get_xticklabels(), MTIS):
    t.set_color(tcol)
axb.tick_params(axis="x", length=0, pad=2)
axb.set_xlim(-0.55, len(MTIS) - 0.45)
axb.set_ylabel("mouse H3K27ac\n(× window median)", fontsize=6.3, labelpad=2,
               linespacing=1.25)
hs = [plt.Rectangle((0, 0), 1, 1, fc=ECOL[e], lw=0) for e in ELEM]
axb.legend(hs, ELEM, loc="upper left", fontsize=5.8, handlelength=0.9,
           handletextpad=0.35, borderpad=0.2, labelspacing=0.3, framealpha=0,
           ncol=3, columnspacing=0.8)
set_frame(axb, "open"); panel_letter(axb, "b", dx=-0.21, dy=1.06)

axc = fig.add_subplot(bot[0, 1])
for tis, col in (("limb", LIMB), ("heart", HEART)):
    t = MEXP[MEXP.tissue == tis]
    zero = t.TPM <= 0
    axc.scatter(t.loc[~zero, "stage"], t.loc[~zero, "TPM"], s=9, lw=0, color=col,
                alpha=0.85, zorder=3)
    axc.scatter(t.loc[zero, "stage"], np.full(zero.sum(), MFLOOR), s=9,
                facecolors="none", edgecolors=col, linewidths=0.6, zorder=3)
    med = (t.assign(v=t.TPM.clip(lower=MFLOOR)).groupby("stage").v.median()
           .reindex(MSTAGE).dropna())
    axc.plot(med.index, med.values, color=col, lw=1.1, zorder=4)
axc.set_yscale("log"); axc.set_ylim(MFLOOR * 0.75, 70)
axc.set_xlim(9.9, 22.8)
axc.set_xticks(MSTAGE); axc.set_xticklabels(MTICK, fontsize=5.8)
axc.tick_params(axis="x", length=2, width=0.5, pad=2)
axc.yaxis.set_major_locator(FixedLocator([0.1, 1, 10]))
axc.yaxis.set_major_formatter(FixedFormatter(["0.1", "1", "10"]))
axc.yaxis.set_minor_locator(FixedLocator([]))
axc.set_ylabel("mouse $\\it{Fgfr4}$ (TPM)", fontsize=6.3, labelpad=2)
axc.text(15.9, 15.5, "limb", color=LIMB, fontsize=6.5, ha="left", va="center")
axc.text(18.1, 0.95, "heart", color=HEART, fontsize=6.5, ha="left", va="center")
set_frame(axc, "open"); panel_letter(axc, "c", dx=-0.19, dy=1.06)

# Methods: fgfr4_s3_mouse.svg
# 1. a: ENCODE mm10 preferred-default signal p-value bigWig, averaged over the replicates of one
#    representative experiment per tissue and mark, read at 2,000 equal bins. Within each mark
#    all rows share one y scale set to the maximum across those rows; each row prints its own
#    maximum in grey.
# 2. a: methylation is per CpG from ENCODE mouse WGBS bedMethyl, CpGs of fewer than 3 reads
#    dropped, unsmoothed.
# 3. a: gene models are mm10 refGene, longest transcript per gene.
# 4. a: element positions are orthologues placed from each element's offset to the mouse Fgfr4
#    start site, 55,152,817, not by liftover. E7 aligns at 1.3x a shuffled null and has no
#    mouse counterpart.
# 5. b: the same three intervals as a multiple of the median of the surrounding window, one
#    point per experiment, bars at the median. Heart is eleven experiments, limb bud six and
#    gastrocnemius one.
# 6. c: ENCODE bulk polyA RNA-seq, one point per experiment, line through the median at each
#    stage. Three libraries of the ENCSR000C series report zero TPM; they are drawn as open
#    symbols at the axis floor and enter the medians at the floor value.
out = FIGURES / "fgfr4_s3_mouse.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
