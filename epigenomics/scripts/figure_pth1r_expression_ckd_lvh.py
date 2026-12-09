"""PTH1R and FGFR1 transcript detection in ventricular cardiomyocytes, per donor.

a   PTH1R: non-failing hearts, failing hearts with an eGFR of 60 or more, failing hearts below 60.
b   PTH1R in the failing hearts with an echocardiogram, split by eGFR and LVH.
c   FGFR1 in the same nuclei and columns as a.

Non-failing donors have no eGFR recorded, so renal function is compared within heart failure.
Each point carries a Wilson interval from the donor's own nuclei.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.figstyle import apply_figure_style, panel_letter, set_frame
from fgfr4lic.paths import DERIVED, FIGURES, bootstrap

bootstrap()

import logging

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy import stats

apply_figure_style(sizes=(7, 7, 7))
plt.rcParams["svg.fonttype"] = "none"
# Text stays as text in the SVG.
plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica",
                                   *plt.rcParams["font.sans-serif"]]
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

FOCUS, REST, WHISKER = "#a50f15", "#969696", "#d9d9d9"
THREE = ["DTX060", "DTX087", "DTX093"]

RNA = pd.read_csv(DERIVED / "cohort_rna_vcm_by_donor.tsv", sep="\t").set_index("donor")
missing = {"PTH1R", "FGFR1"} - set(RNA.columns)
if missing:
    raise SystemExit(f"cohort_rna_vcm_by_donor.tsv lacks {sorted(missing)}: this is the "
                     "other version of the table; do not sync it over this one")
CLIN = pd.read_csv(DERIVED / "cohort_clinical.tsv", sep="\t").set_index("donor")

d = RNA.join(CLIN[["LVH", "geometry"]])
d["failing"] = d.band != "non-failing"
d["low"] = d.eGFR < 60
d["echo"] = d.failing & d.geometry.notna() & (d.geometry != "no echo")
d["LVH"] = d.LVH.eq(True)
for gene in ("PTH1R", "FGFR1"):
    # The table stores the percentage; recover the count.
    d[gene + "_k"] = (d[gene] * d.n_nuclei / 100).round().astype(int)


def wilson(k, n):
    ci = stats.binomtest(int(k), int(n)).proportion_ci(method="wilson")
    return 100 * ci.low, 100 * ci.high


def p_label(ax, x, y, p, size=7, colour="#525252"):
    """P centred on x (data) at y (axes fraction), as chained text objects rather than mathtext."""
    if p >= 0.001:
        pieces = [("P", "italic", size, 0.0), (f" = {p:.2g}", "normal", size, 0.0)]
    else:
        m, e = f"{p:.0e}".split("e")
        pieces = [("P", "italic", size, 0.0), (f" = {m} × 10", "normal", size, 0.0),
                  (f"−{abs(int(e))}", "normal", size * 0.74, 0.42)]
    made, ref = [], None
    for text, style, fs, rise in pieces:
        if ref is None:
            t = ax.annotate(text, xy=(x, y), xycoords=ax.get_xaxis_transform(),
                            xytext=(0, 0), textcoords="offset points", ha="left",
                            va="bottom", fontsize=fs, fontstyle=style, color=colour)
        else:
            t = ax.annotate(text, xy=(1, rise), xycoords=ref, ha="left", va="bottom",
                            fontsize=fs, fontstyle=style, color=colour)
        made.append(t)
        ref = t
    r = ax.figure.canvas.get_renderer()
    width = sum(t.get_window_extent(r).width for t in made) * 72 / ax.figure.dpi
    made[0].xyann = (-width / 2, 0)


def bracket(ax, x1, x2, y, p):
    """A comparison bar above the axes, with its P."""
    tr = ax.get_xaxis_transform()
    ax.plot([x1, x1, x2, x2], [y - 0.02, y, y, y - 0.02], transform=tr, lw=0.6,
            color="#525252", clip_on=False)
    p_label(ax, (x1 + x2) / 2, y + 0.012, p)


def columns(ax, gene, groups, labels):
    """Donors of each group, sorted, each with the interval its nuclei support."""
    for gi, idx in enumerate(groups):
        s = d.loc[idx].sort_values(gene)
        xs = gi + (np.linspace(-0.30, 0.30, len(s)) if len(s) > 1 else np.zeros(1))
        for x, (donor, row) in zip(xs, s.iterrows()):
            lo, hi = wilson(row[gene + "_k"], row.n_nuclei)
            red = donor in THREE
            ax.plot([x, x], [lo, hi], lw=0.6, zorder=2, solid_capstyle="butt",
                    color="#e8b4b6" if red else WHISKER)
            ax.scatter([x], [row[gene]], s=13 if red else 10, zorder=4,
                       lw=0.8 if red else 0, edgecolor=FOCUS if red else "none",
                       facecolor=("white" if donor == "DTX093" else FOCUS) if red
                       else REST)
        ax.plot([gi - 0.38, gi + 0.38], [s[gene].median()] * 2, color="#252525",
                lw=1.0, zorder=5)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"{lab}\n({len(g)})" for lab, g in zip(labels, groups)],
                       linespacing=1.15)
    ax.tick_params(axis="x", length=0, pad=3)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    set_frame(ax, "open")


def head(ax, gene, rest, letter, dx):
    t = ax.text(0.0, 1.17, gene, transform=ax.transAxes, fontstyle="italic",
                ha="left", va="bottom", fontsize=7.5, color="#252525")
    ax.annotate(rest, xy=(1, 0), xycoords=t, ha="left", va="bottom", fontsize=7.5,
                color="#252525")
    panel_letter(ax, letter, dx=dx, dy=1.155)


def mwu(a, b, gene):
    return stats.mannwhitneyu(d.loc[a, gene], d.loc[b, gene]).pvalue


NF = list(d.index[~d.failing])
HI = list(d.index[d.failing & ~d.low])
LO = list(d.index[d.failing & d.low])
e = d[d.echo]
NEITHER = list(e.index[~e.low & ~e.LVH]); LVH_ONLY = list(e.index[~e.low & e.LVH])
LOW_ONLY = list(e.index[e.low & ~e.LVH]); BOTH = list(e.index[e.low & e.LVH])
assert sorted(BOTH) == THREE, BOTH

fig = plt.figure(figsize=(7.2, 2.95))
gs = GridSpec(1, 3, figure=fig, width_ratios=[1.0, 1.28, 1.0], wspace=0.42,
              left=0.07, right=0.99, top=0.79, bottom=0.17)
three = ["non-failing", "failing,\neGFR ≥60", "failing,\neGFR <60"]

axa = fig.add_subplot(gs[0, 0])
columns(axa, "PTH1R", [NF, HI, LO], three)
axa.set_ylim(0, 6.6)
axa.set_ylabel("% of vCM nuclei with a transcript", labelpad=2)
bracket(axa, 0.04, 0.96, 1.035, mwu(NF, HI, "PTH1R"))
bracket(axa, 1.04, 1.96, 1.035, mwu(HI, LO, "PTH1R"))
hs = [plt.Line2D([], [], ls="", marker="o", mfc=FOCUS, mec=FOCUS, ms=3.6),
      plt.Line2D([], [], ls="", marker="o", mfc="white", mec=FOCUS, mew=0.8, ms=3.6)]
axa.legend(hs, ["DTX060, DTX087", "DTX093"], loc="upper left",
           bbox_to_anchor=(-0.02, 1.0), fontsize=7, handletextpad=0.2, borderpad=0.2,
           labelspacing=0.3, title="eGFR <60 and LVH", title_fontsize=7,
           alignment="left")
head(axa, "PTH1R", ", renal function", "a", -0.26)

axb = fig.add_subplot(gs[0, 1])
columns(axb, "PTH1R", [NEITHER, LVH_ONLY, LOW_ONLY, BOTH],
        ["neither", "LVH\nonly", "eGFR <60\nonly", "eGFR <60\nand LVH"])
axb.set_ylim(0, 6.6)
axb.set_ylabel("% of vCM nuclei with a transcript", labelpad=2)
bracket(axb, 0.04, 2.96, 1.035, mwu(NEITHER, BOTH, "PTH1R"))
head(axb, "PTH1R", ", renal function and hypertrophy", "b", -0.20)

axc = fig.add_subplot(gs[0, 2])
columns(axc, "FGFR1", [NF, HI, LO], three)
axc.set_ylim(0, 62)
axc.set_ylabel("% of vCM nuclei with a transcript", labelpad=2)
bracket(axc, 0.04, 0.96, 1.035, mwu(NF, HI, "FGFR1"))
bracket(axc, 1.04, 1.96, 1.035, mwu(HI, LO, "FGFR1"))
head(axc, "FGFR1", ", same nuclei (control)", "c", -0.26)

# ---- the numbers behind the panels --------------------------------------
def pooled(idx, gene="PTH1R"):
    k, n = d.loc[idx, gene + "_k"].sum(), d.loc[idx, "n_nuclei"].sum()
    return f"{len(idx)} donors, {k} of {n} nuclei = {100 * k / n:.2f}%, median {d.loc[idx, gene].median():.2f}%"


def quasi_binomial(frame, terms, gene="PTH1R"):
    """Odds ratios per donor-level term from a binomial fit on positive and negative nuclei.

    Standard errors are widened by the Pearson dispersion and tested on the residual degrees of freedom.
    """
    import statsmodels.api as sm
    X = sm.add_constant(frame[terms].astype(float))
    k, n = frame[gene + "_k"].values, frame.n_nuclei.values
    m = sm.GLM(np.column_stack([k, n - k]), X, family=sm.families.Binomial()).fit()
    mu, dfr = m.predict(X).values, len(frame) - X.shape[1]
    phi = max(1.0, float((((k - n * mu) ** 2) / (n * mu * (1 - mu))).sum() / dfr))
    q, out = stats.t.ppf(0.975, dfr), []
    for t in terms:
        b, se = m.params[t], m.bse[t] * np.sqrt(phi)
        out.append(f"{t} OR {np.exp(b):.2f} ({np.exp(b - q * se):.2f}-"
                   f"{np.exp(b + q * se):.2f}), P = {2 * stats.t.sf(abs(b / se), dfr):.2g}")
    return f"{len(frame)} donors, dispersion {phi:.2f}: " + "; ".join(out)


for name, idx in (("non-failing", NF), ("failing, eGFR >=60", HI), ("failing, eGFR <60", LO),
                  ("neither", NEITHER), ("LVH only", LVH_ONLY), ("eGFR <60 only", LOW_ONLY),
                  ("eGFR <60 and LVH", BOTH)):
    print(f"PTH1R {name}: {pooled(idx)}")
for gene in ("PTH1R", "FGFR1"):
    print(f"{gene} Mann-Whitney: non-failing vs failing eGFR>=60 P = {mwu(NF, HI, gene):.2g}; "
          f"eGFR>=60 vs <60 P = {mwu(HI, LO, gene):.2g}")
print(f"PTH1R neither vs both, Mann-Whitney P = {mwu(NEITHER, BOTH, 'PTH1R'):.2g}; LVH vs no "
      f"LVH among the {len(e)} with an echocardiogram P = "
      f"{mwu(list(e.index[e.LVH]), list(e.index[~e.LVH]), 'PTH1R'):.2g}")
rho = stats.spearmanr(e.low.astype(int) + e.LVH.astype(int), e.PTH1R)
print(f"PTH1R against the number of factors (0, 1, 2): Spearman rho = {rho[0]:.2f}, P = {rho[1]:.2g}")
try:
    f = d[d.failing].assign(eGFR_below_60=lambda x: x.low.astype(int),
                            LVH_=lambda x: x.LVH.astype(int),
                            depth=lambda x: np.log2(x.median_umi / x.median_umi.median()))
    print("quasi-binomial, PTH1R:", quasi_binomial(f, ["eGFR_below_60"]))
    print("  with depth:", quasi_binomial(f, ["eGFR_below_60", "depth"]))
    print("  both factors:", quasi_binomial(f[f.echo], ["eGFR_below_60", "LVH_"]))
    print("  both, with depth:", quasi_binomial(f[f.echo], ["eGFR_below_60", "LVH_", "depth"]))
    print("quasi-binomial, FGFR1:", quasi_binomial(f[f.echo], ["eGFR_below_60", "LVH_"], "FGFR1"))
except ImportError:
    print("statsmodels is not installed; the odds ratios are skipped")

# Methods: pth1r_expression_ckd_lvh.svg
# 1. Paired-Tag transcriptomes of Zenodo 15232790, ventricular cardiomyocytes, 27 donors: 10
#    non-failing and 17 failing hearts with a recorded eGFR. A nucleus is positive if it holds at
#    least one transcript of the gene; each point is a donor's percentage of positive nuclei.
# 2. Whiskers are the 95 % Wilson interval from the donor's own nuclei. Bars are column medians;
#    numbers in brackets are donors.
# 3. a, c: failing hearts split at an eGFR of 60 (from the deposit). Non-failing donors form a
#    reference column.
# 4. b: the 15 failing hearts with an echocardiogram. LVH is a left-ventricular mass index above
#    115 g/m2 in men or 95 g/m2 in women, from linear dimensions (ASE). Two failing hearts with
#    no echo are in a but not in b.
# 5. P above a bar is a two-sided Mann-Whitney test on donors between the two columns it spans.
#    The script also prints a quasi-binomial fit on the nuclei (odds ratio per factor, with and
#    without sequencing depth as a covariate) and the rank correlation of the percentage with
#    the number of factors present.
# 6. c tests FGFR1, transcribed in about 40 % of the same nuclei, in the same columns as a.
# 7. Red: the three donors with both an eGFR below 60 and LVH; DTX093 (open) has the fewest
#    nuclei (113).
out = FIGURES / "pth1r_expression_ckd_lvh.svg"
fig.savefig(out)
print("wrote", out)
if "--png" in sys.argv:
    fig.savefig(out.with_suffix(".png"), dpi=200)
plt.close(fig)
