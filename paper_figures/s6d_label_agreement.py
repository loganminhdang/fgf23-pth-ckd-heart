#!/usr/bin/env python3
"""Agreement between this annotation and the authors' labels.

Input: author_label_agreement.csv from the mouse pipeline (rows: the authors'
labels; columns: this annotation; values: nuclei). Cells are coloured by row
percentage and print the nucleus count. Output: work/s6d_label_agreement.svg.

    python3 s6d_label_agreement.py [path/to/author_label_agreement.csv]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CSV = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "data" / "author_label_agreement.csv"
OUT = HERE / "work" / "s6d_label_agreement.svg"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 6, "axes.labelsize": 6.5, "xtick.labelsize": 6, "ytick.labelsize": 6,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "svg.fonttype": "none", "pdf.fonttype": 42,
})

NAME = {"Ventricular cardiomyocytes": "Cardiomyocytes", "Lymphatic endothelial": "Lymphatic EC",
        "Neuronal/glial": "Neural/glial"}
ORDER = ["Cardiomyocytes", "Fibroblasts", "Endothelial", "Lymphatic EC", "Pericytes",
         "Myeloid", "Neural/glial", "Mesothelial"]

d = pd.read_csv(CSV, index_col=0).rename(index=NAME, columns=NAME)
rows = [r for r in ORDER if r in d.index]
d = d.reindex(index=rows, columns=ORDER, fill_value=0)
n = d.sum(axis=1)
pct = d.div(n, axis=0) * 100

W_MM, H_MM = 68.8, 75.6
fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4))
ax = fig.add_axes([0.37, 0.30, 0.60, 0.62])
ax.imshow(pct.to_numpy(), cmap="Blues", vmin=0, vmax=100, aspect="auto")
for i in range(len(rows)):
    for j in range(len(ORDER)):
        v = int(d.iat[i, j])
        if v:
            ax.text(j, i, f"{v:,}", ha="center", va="center", fontsize=5,
                    color="white" if pct.iat[i, j] > 55 else "#222222")
ax.set_xticks(range(len(ORDER)), ORDER, rotation=90)
ax.set_yticks(range(len(rows)), [f"{r} ({n[r]:,})" for r in rows])
ax.set_xticks(np.arange(-0.5, len(ORDER)), minor=True)
ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
ax.grid(which="minor", color="white", linewidth=0.6)
ax.tick_params(which="minor", length=0)
ax.tick_params(which="major", length=2)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_xlabel("This annotation", labelpad=3)
# Rows are the authors' labels, with nuclei per label.
diag = sum(d.at[r, r] for r in rows if r in d.columns)
ax.set_title(f"Agreement {100 * diag / n.sum():.1f}% ({diag:,} of {n.sum():,})",
             fontsize=6.5, loc="left", pad=4)
OUT.parent.mkdir(exist_ok=True)
fig.savefig(OUT, transparent=True)
fig.savefig(OUT.with_suffix(".pdf"), transparent=True)
print(f"wrote {OUT}; agreement {diag}/{n.sum()}")
