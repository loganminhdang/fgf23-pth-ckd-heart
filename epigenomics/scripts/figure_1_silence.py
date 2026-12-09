"""Draw FGFR4, PTH1R and FGFR1 detection by Census condition, the FGFR4 locus and promoter chromatin.

Transcripts are from CELLxGENE Census; chromatin is from ENCODE adult left ventricle.

a          Detection in cardiomyocytes, fibroblasts and mural cells by condition.
locus      Signal tracks, ENCODE-rE2G links and heart contact domains, with a zoom.
promoters  H3K4me3 against H3K27me3 at four promoters.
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
from matplotlib.ticker import FixedLocator, FixedFormatter, FuncFormatter

from fgfr4lic import locus as lc

apply_figure_style(sizes=(7, 6, 6))
CM_COL, FB_COL, MU_COL = "#08519c", "#d94801", "#1b7837"
WINDOW = (177_060_000, 177_140_000)

# ---- the committed tables ----------------------------------------------
SC = pd.read_csv(DERIVED / "sc_condition_detection.tsv", sep="\t")
genes = pd.read_csv(DERIVED / "gene_models.tsv", sep="\t")
GF = genes[genes.locus == "FGFR4"]
CRIT = pd.read_csv(DERIVED / "element_criteria.tsv", sep="\t")
CRIT = CRIT[CRIT.locus == "FGFR4"]
#: Contact domains from every released intact Hi-C experiment on human heart in
#: ENCODE (scripts/fetch_23_heart_domains_loops.py).
TADS = pd.read_csv(DERIVED / "heart_contact_domains.tsv", sep="\t")
TADS = TADS[TADS.locus == "FGFR4"].sort_values("start")
_g = GF[GF.gene == "FGFR4"].iloc[0]
FGFR4_TSS = int(_g.start if _g.strand == "+" else _g.end)

TRF = np.load(f"{DERIVED}/tracks_fgfr4.npz", allow_pickle=True)
#: Coordinate range of the signal arrays.
TRF_SPAN = (int(TRF["start"]), int(TRF["end"]))
ML = np.load(f"{DERIVED}/methylation_sorted.npz", allow_pickle=True)

#: Census cell classes shown, with display names.
CLASSES = [("Cardiomyocyte", "cardiomyocyte", CM_COL),
           ("Fibroblast", "fibroblast", FB_COL),
           ("Mural (pericyte, SMC)", "mural", MU_COL)]
#: Display names for the Census conditions.
SHORT = {"normal": "normal", "dilated cardiomyopathy": "DCM",
         "myocardial infarction": "MI", "heart valve disorder": "valve",
         "arrhythmogenic right ventricular cardiomyopathy": "ARVC",
         "myocarditis": "myocarditis", "coronary artery disorder": "coronary",
         "non-compaction cardiomyopathy": "non-compact.",
         "myocardial ischemia": "ischaemia", "heart failure": "HF",
         "hypertrophic cardiomyopathy": "HCM"}
ORDER = (SC[SC.cls == "Cardiomyocyte"][["disease", "n_cells"]].drop_duplicates()
         .sort_values("n_cells", ascending=False).disease.tolist())
#: Floor for the log axis; zero groups are drawn as open markers on it.
FLOOR = 0.03

fig = plt.figure(figsize=(7.2, 12.6))
outer = GridSpec(4, 1, figure=fig, height_ratios=[1.42, 4.28, 3.30, 1.20], hspace=0.46,
                 left=0.112, right=0.978, top=0.962, bottom=0.050)

# ---- a: Census detection ------------------------------------------------
top = outer[0].subgridspec(1, 3, wspace=0.22)
for gi, gene in enumerate(("FGFR4", "PTH1R", "FGFR1")):
    ax = fig.add_subplot(top[0, gi])
    for cls, lab, col in CLASSES:
        sub = SC[(SC.gene == gene) & (SC.cls == cls)].set_index("disease")
        raw = np.array([sub.pct_pos.get(d, np.nan) for d in ORDER], float)
        y = np.clip(raw, FLOOR, None)
        ax.plot(range(len(ORDER)), y, color=col, lw=1.0, zorder=3)
        pos = raw > 0
        ax.plot(np.flatnonzero(pos), y[pos], color=col, lw=0, marker="o",
                ms=2.6, mew=0, zorder=4)
        zer = raw == 0
        if zer.any():
            ax.plot(np.flatnonzero(zer), y[zer], lw=0, marker="o", ms=2.6,
                    mfc="white", mec=col, mew=0.6, zorder=4)
    ax.set_yscale("log"); ax.set_ylim(0.022, 150)
    ax.yaxis.set_major_locator(FixedLocator([0.1, 1, 10, 100]))
    ax.yaxis.set_major_formatter(FixedFormatter(["0.1", "1", "10", "100"]))
    ax.yaxis.set_minor_locator(FixedLocator([]))
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([SHORT[d] for d in ORDER], rotation=90, ha="center",
                       va="top", fontsize=5.2)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.6, len(ORDER) - 0.4)
    ax.set_title(f"$\\it{{{gene}}}$", fontsize=7, pad=3, loc="center")
    if gi == 0:
        ax.set_ylabel("cells with ≥ 1 count (%)", fontsize=6.3, labelpad=2)
        panel_letter(ax, "a", dx=-0.26, dy=1.14)
    else:
        ax.set_yticklabels([])
    set_frame(ax, "open")
    if gi == 2:
        hs = [plt.Line2D([], [], color=c, lw=1.0, marker="o", ms=2.6, mew=0)
              for _, _, c in CLASSES]
        ax.legend(hs, [l for _, l, _ in CLASSES], loc="lower left",
                  bbox_to_anchor=(0.0, -0.02), fontsize=5.6, handlelength=1.3,
                  handletextpad=0.4, borderpad=0.2, labelspacing=0.3,
                  framealpha=0)

# ---- the locus in adult heart (each row has its own scale) --------------
row_b = outer[1].subgridspec(1, 2, width_ratios=[0.165, 1.0], wspace=0.0)
SIG = [("DNase  left ventricle", "DNase", "#4292c6"),
       ("ATAC   left ventricle", "ATAC", "#238b45"),
       ("H3K4me3  left ventricle", "H3K4me3", "#d94801"),
       ("H3K27ac  left ventricle", "H3K27ac", "#1b7837"),
       ("H3K4me1  left ventricle", "H3K4me1", "#fd8d3c"),
       ("H3K27me3  left ventricle", "H3K27me3", "#762a83")]
panel_b = [{"kind": "signal", "label": lab, "colour": col, "own_scale": True,
            "y": lc.load_signal(TRF, name)} for name, lab, col in SIG]
for key, lab, col in [("FGFR4|Cardiomyocyte", "cardiomyocyte", CM_COL),
                      ("FGFR4|Heart fibroblast", "heart fibroblast", "#9e9ac8"),
                      ("FGFR4|Smooth muscle", "smooth muscle", "#1b7837")]:
    panel_b.append({"kind": "meth", "label": lab, "colour": col,
                    "pos": ML[f"{key}|pos"], "val": ML[f"{key}|val"]})
panel_b += [
    {"kind": "re2g", "elements_df": CRIT, "tss": FGFR4_TSS,
     "label": "ENCODE-rE2G links\nto FGFR4, adult heart"},
    {"kind": "tads", "tads": TADS,
     "label": f"heart contact domains\n{len(TADS)} calls, intact Hi-C"},
    {"kind": "genes"},
]
axb = lc.draw_stack(fig, row_b[0, 1], panel_b, WINDOW, GF, unbanded=lc.UNBANDED,
                    fontsize=6.0, signal_span=TRF_SPAN)
_pb = row_b[0, 1].get_position(fig)
fig.text(_pb.x0 - 0.058, _pb.y1 + 0.003, "b", fontsize=9, fontweight="bold",
         ha="left", va="bottom")
fig.add_subplot(row_b[0, 0]).axis("off")

# ---- the same tracks over 14.5 kb ----------------------------------------
ZOOM = (177_086_000, 177_100_500)
row_z = outer[2].subgridspec(1, 2, width_ratios=[0.165, 1.0], wspace=0.0)
panel_z = [{"kind": "signal", "label": lab, "colour": col, "own_scale": True,
            "y": lc.load_signal(TRF, name)} for name, lab, col in SIG]
for key, lab, col in [("FGFR4|Cardiomyocyte", "cardiomyocyte", CM_COL),
                      ("FGFR4|Heart fibroblast", "heart fibroblast", "#9e9ac8"),
                      ("FGFR4|Smooth muscle", "smooth muscle", "#1b7837")]:
    panel_z.append({"kind": "meth", "label": lab, "colour": col,
                    "pos": ML[f"{key}|pos"], "val": ML[f"{key}|val"]})
panel_z.append({"kind": "genes"})
axz = lc.draw_stack(fig, row_z[0, 1], panel_z, ZOOM, GF, fontsize=6.0,
                    xlabel="chr5 position, GRCh38 (Mb)", signal_span=TRF_SPAN)
axz.ticklabel_format(axis="x", useOffset=False, style="plain")
axz.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.3f}"))
fig.add_subplot(row_z[0, 0]).axis("off")

# Mark the zoom extent on the context panel.
axb.add_patch(plt.Rectangle((ZOOM[0] / 1e6, -2.10),
                            (ZOOM[1] - ZOOM[0]) / 1e6, 0.30,
                            facecolor="#d9d9d9", lw=0, zorder=2))
axb.plot([ZOOM[0] / 1e6, ZOOM[1] / 1e6], [-1.80, -1.80], color="#969696",
         lw=0.5, zorder=3)

# ---- promoters ----------------------------------------------------------
bot = outer[3].subgridspec(1, 2, width_ratios=[1.0, 0.92], wspace=0.34)

# H3K27me3 enrichment is over a fixed background interval, independent of the plotted window.
BACKGROUND = {"FGFR4": (177_060_000, 177_125_000),
              "PTH1R": (46_840_000, 46_925_000)}


def hist(locus_, lab, a, b, how="max"):
    d = np.load(f"{DERIVED}/tracks_{locus_.lower()}.npz", allow_pickle=True)
    S, L = d["signal"], [str(x) for x in d["labels"]]
    x = np.linspace(int(d["start"]), int(d["end"]), int(d["nbins"]))
    i = L.index(lab)
    m = (x >= a) & (x <= b)
    v = S[i][m]; v = v[~np.isnan(v)]
    val = v.max() if how == "max" else v.mean()
    lo_, hi_ = BACKGROUND[locus_]
    bg = S[i][(x >= lo_) & (x <= hi_)]
    return val, val / np.nanmedian(bg)


PRO = [("MYL3 promoter", "PTH1R", 46862900, 46864000, "#737373"),
       ("FGFR4 promoter", "FGFR4", 177086000, 177087500, "#08519c"),
       ("PTH1R PA1", "PTH1R", 46880000, 46886500, "#08519c"),
       ("PTH1R MANE TSS", "PTH1R", 46877220, 46878220, "#b2182b")]
pts = []
for nm, loc_, a, b, col in PRO:
    k4, _ = hist(loc_, "H3K4me3  left ventricle", a, b)
    _, k27 = hist(loc_, "H3K27me3  left ventricle", a, b, "mean")
    pts.append((nm, k4, k27, col))

axc = fig.add_subplot(bot[0, 1])
for nm, k4, k27, col in pts:
    axc.plot(max(k4, 0.2), k27, marker="o", ms=5.5, color=col, lw=0, zorder=3)
axc.axhline(1.0, color="#bbbbbb", lw=0.6, ls=(0, (3, 2)), zorder=1)
axc.set_xscale("log"); axc.set_xlim(0.15, 900); axc.set_ylim(0, 15.5)
axc.xaxis.set_major_locator(FixedLocator([1, 10, 100]))
axc.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
axc.xaxis.set_minor_locator(FixedLocator([]))
axc.set_xlabel("H3K4me3  (−log$_{10}$ $P$)", fontsize=6.3, labelpad=2)
axc.set_ylabel("H3K27me3  (× window median)", fontsize=6.3, labelpad=2)
LAB = {"MYL3 promoter": (1.0, 1.35, "center", "bottom"),
       "FGFR4 promoter": (0.60, 0.0, "right", "center"),
       "PTH1R PA1": (1.60, 0.0, "left", "center"),
       "PTH1R MANE TSS": (1.6, 0.95, "left", "center")}
for nm, k4, k27, col in pts:
    fx, dy, ha, va = LAB[nm]
    axc.text(max(k4, 0.2) * fx, k27 + dy, nm, ha=ha, va=va, fontsize=6, color=col)
set_frame(axc, "open"); panel_letter(axc, "c", dx=-0.21, dy=1.05)

# Methods: fgfr4_fig1_silence.svg
# 1. a: CZ CELLxGENE Census, every primary human heart cell (3.1 million), counted one
#    condition at a time. A cell is positive with at least one count of the gene; the
#    percentage is positives over cells of that class and condition. Census cell classes
#    are collapsed to three; mural is pericytes and smooth muscle together. Conditions
#    run in descending cardiomyocyte count.
# 2. Locus: ENCODE GRCh38 preferred-default bigWig for adult left ventricle, averaged over
#    the replicate files of one experiment per assay and read at 2,000 equal bins over
#    80 kb. The two methylation rows are the Loyfer 2023 sorted-cell atlas, donor-merged,
#    per CpG, unsmoothed.
# 3. Locus: the link row is ENCODE-rE2G, from each element to the FGFR4 start site, with
#    width and opacity rising with the fraction of heart files calling the link. The contact
#    domain row has one bar per ENCODE heart call in the window. Bands mark X5, E7 and E8;
#    E9 and E12 are labelled in grey as defined but unselected.
# 4. Promoters: H3K4me3 is the maximum -log10 signal p-value over the promoter interval;
#    H3K27me3 is the mean over the same interval divided by the median of a fixed
#    65-85 kb window around the gene. MYL3 is the active-promoter control.
out = FIGURES / "fgfr4_fig1_silence.svg"
fig.savefig(out)
print("wrote", out)
plt.close(fig)
