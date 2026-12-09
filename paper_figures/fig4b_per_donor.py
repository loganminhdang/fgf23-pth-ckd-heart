#!/usr/bin/env python3
"""Panel 1b: receptor detection in the ventricular cardiomyocytes of each donor.

Input: vcm_donor_detection.csv (HeartMap atlas, Datar et al. 2026; one row per
donor with >= 100 ventricular cardiomyocyte nuclei, 202 donors; columns
<GENE>_pct = % of that donor's nuclei with >= 1 count). Output: work/fig4b_per_donor.svg
and a 600-dpi PNG.

    python3 fig4b_per_donor.py [path/to/vcm_donor_detection.csv]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
def _beside(name):
    """Find data/ or work/ beside this script or one level up."""
    here = Path(__file__).resolve().parent
    for cand in (here, here.parent):
        if (cand / name).is_dir():
            return cand / name
    return here.parent / name


CSV = Path(sys.argv[1]) if len(sys.argv) > 1 else _beside("data") / "vcm_donor_detection.csv"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "axes.titlelocation": "left",
    "svg.fonttype": "none", "pdf.fonttype": 42, "savefig.bbox": "tight",
})

d = pd.read_csv(CSV)
genes = ["FGFR1", "FGFR2", "FGFR3", "FGFR4"]
labels = list(genes)   # italic via fontstyle, not mathtext
cols = {"FGFR1": "#4d4d4d", "FGFR2": "#808080", "FGFR3": "#a6a6a6", "FGFR4": "#b2182b"}
FLOOR = 0.004  # where donors with no positive nucleus are drawn (open markers, labelled 0)

fig, ax = plt.subplots(figsize=(3.4, 2.15))
rng = np.random.default_rng(1)
for i, g in enumerate(genes):
    v = d[f"{g}_pct"].to_numpy()
    nz = v > 0
    x = i + rng.uniform(-0.18, 0.18, size=len(v))
    ax.scatter(x[nz], v[nz], s=5, color=cols[g], alpha=0.55, lw=0, zorder=3)
    ax.scatter(x[~nz], np.full((~nz).sum(), FLOOR), s=5, facecolors="none",
               edgecolors=cols[g], lw=0.4, alpha=0.7, zorder=3)
    ax.plot([i - 0.28, i + 0.28], [max(np.median(v), FLOOR)] * 2, color="black", lw=1.4, zorder=4)
ax.set_yscale("log")
ax.set_ylim(0.0028, 150)
ax.axhline(0.006, color="#bdbdbd", lw=0.5, ls=(0, (2, 2)), zorder=1)
ax.set_yticks([FLOOR, 0.01, 0.1, 1, 10, 100])
ax.set_yticklabels(["0", "0.01", "0.1", "1", "10", "100"])
ax.minorticks_off()
ax.set_xticks(range(len(genes)))
ax.set_xticklabels(labels, fontstyle="italic")
ax.set_xlim(-0.55, len(genes) - 0.45)
ax.set_ylabel("Ventricular cardiomyocyte\nnuclei with transcript (%)")
ax.set_title("Detection in each of 202 donors")
ax.text(genes.index("FGFR4"), 0.6, f"median\n{np.median(d['FGFR4_pct']):.3f}%", ha="center", va="bottom",
        fontsize=6, color=cols["FGFR4"])
OUT_DIR = Path(sys.argv[2]) if len(sys.argv) > 2 else _beside("work")
OUT_DIR.mkdir(parents=True, exist_ok=True)
out = OUT_DIR / "fig4b_per_donor"
out.parent.mkdir(exist_ok=True)
fig.savefig(out.with_suffix(".svg"))
fig.savefig(out.with_suffix(".png"), dpi=600)
print("wrote", out.with_suffix(".svg"))
