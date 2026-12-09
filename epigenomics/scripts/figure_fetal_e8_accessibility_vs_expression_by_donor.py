"""Plot E8 accessibility against FGFR4 expression per cluster and donor.

Each point is one cluster in one donor: E8 fragments per 1,000 in the locus
against FGFR4 counts per million. Units are kept when the cluster has
top_donor_share < 0.9, at least 100 cells and at least 1,000 fragments in the
window. Within-donor Spearman correlations (donors with at least 5 units) are
summarised as their median and the number of donors with a positive value.

Public resource: Human Development Multiome Atlas (Liu, Jessa et al., Nature
2026, doi 10.1038/s41586-026-10326-9).
Reads from data/derived: hdma_FGFR4_E8_by_cluster_donor.tsv,
hdma_FGFR4_E8_accessibility_vs_expression.tsv.
Writes figures/fgfr4_e8_accessibility_vs_expression_by_donor.svg.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out", **{'savefig.bbox': 'standard', 'svg.fonttype': 'none', 'pdf.fonttype': 42, 'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'], 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4, 'xtick.minor.size': 1.5, 'ytick.minor.size': 1.5}})

from scipy.stats import spearmanr, wilcoxon
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
u = pd.read_csv(DERIVED / "hdma_FGFR4_E8_by_cluster_donor.tsv", sep="\t")
cl = pd.read_csv(DERIVED / "hdma_FGFR4_E8_accessibility_vs_expression.tsv", sep="\t")[["cid", "cluster", "top_donor_share"]].rename(columns={"cluster": "label", "cid": "cluster"})
u = u.merge(cl, on="cluster"); u["donor"] = u["sample"].str.split("_").str[0]
n0 = len(u); u = u[(u.top_donor_share < 0.9) & (u.n_cells >= 100) & (u.win_frags >= 1000)].copy()
def grp(c):
    n = c.split(": ", 1)[1]
    if "myogenic progenitor" in n: return "PAX3+ myogenic progenitors"
    if "myoblast" in n: return "PAX7+ myoblasts"
    if "myocyte" in n: return "Myocytes"
    if "CM" in n: return "Cardiomyocytes"
    if "fibroblast" in n: return "Fibroblasts"
    if "smooth muscle" in n or "pericyte" in n: return "Smooth muscle and pericytes"
    return "Other cell types"
u["g"] = u.label.map(grp)
GROUPS = ["PAX3+ myogenic progenitors", "PAX7+ myoblasts", "Myocytes", "Cardiomyocytes", "Fibroblasts", "Smooth muscle and pericytes", "Other cell types"]
COL = dict(zip(GROUPS, ["#0072B2", "#8C2D04", "#D55E00", "#6A3D9A", "#009E73", "#E69F00", "#9a9a9a"]))
per = []
for dn, s in u.groupby("donor"):
    if len(s) >= 5: per.append((dn, len(s), spearmanr(s.E8_frac, s.cpm)[0], spearmanr(s.E16_frac, s.cpm)[0]))
per = pd.DataFrame(per, columns=["donor", "n_units", "rho_E8", "rho_E16"])
fig = plt.figure(figsize=(4.33, 2.4))
ax = fig.add_axes([0.15, 0.165, 0.43, 0.43 * 4.33 / 2.4])
for g in GROUPS[::-1]:
    s = u[u.g == g]
    ax.scatter(s.cpm, s.E8_frac, s=11, color=COL[g], edgecolor="white", linewidth=0.25, zorder=2 if g == GROUPS[-1] else 3)
lx = 10.0 ** np.floor(np.log10(u.cpm[u.cpm > 0].min())); ly = 10.0 ** np.round(np.log10(u.E8_frac[u.E8_frac > 0].min()))
ax.set_xscale("symlog", linthresh=lx, linscale=0.35); ax.set_yscale("symlog", linthresh=ly, linscale=0.35)
ax.set_xlim(-lx * 0.45, u.cpm.max() * 2.2); ax.set_ylim(-ly * 0.45, u.E8_frac.max() * 2.6)
xt = [0] + [t for t in (0.1, 1, 10, 100) if lx <= t <= u.cpm.max() * 2]; yt = [0] + [t for t in (0.1, 1, 10, 100) if ly <= t <= u.E8_frac.max() * 2.5]
ax.set_xticks(xt); ax.set_yticks(yt); ax.minorticks_off()
fmt = FuncFormatter(lambda v, _: f"{v:g}"); ax.xaxis.set_major_formatter(fmt); ax.yaxis.set_major_formatter(fmt)
ax.set_xlabel("FGFR4 expression (counts per million)"); ax.set_ylabel("E8 accessibility\n(fragments per 1,000 in locus)")
npos = int((per.rho_E8 > 0).sum())
ax.text(0.035, 0.99, f"Within-donor Spearman r:\nmedian {per.rho_E8.median():.2f}; positive in\n{npos} of {len(per)} donors", transform=ax.transAxes, ha="left", va="top", fontsize=7)
h = [Line2D([], [], marker="o", ls="", ms=3.6, color=COL[g], markeredgecolor="white", markeredgewidth=0.25, label=g) for g in GROUPS]
leg = fig.legend(handles=h, loc="center left", bbox_to_anchor=(0.615, 0.56), frameon=False, fontsize=7, handletextpad=0.3, labelspacing=0.45, borderaxespad=0,
                 title="Each point is one cell cluster\nin one donor", title_fontsize=7, alignment="left")

fig.savefig(FIGURES / "fgfr4_e8_accessibility_vs_expression_by_donor.svg")
