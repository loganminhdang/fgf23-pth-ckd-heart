"""CTCF motif orientation at the two anchors of the FGFR4 heart Hi-C loop.

Reads `ctcf_motifs_fgfr4_locus.tsv` (UniBind Robust CTCF motifs, written by
`fetch_14_ctcf_anchor_motifs.py`) and `heart_loops.tsv`. The anchors are taken at
the finest resolution any heart experiment called them (1 kb here), and the
best-supported motif in each anchor gives its strand. At 5 kb the right anchor
(chr5:177,110,000-177,115,000) also holds a plus-strand motif at 177,114,051, so
the call depends on the resolution; the script prints that motif as a note.
No network access is needed.

    python3 analyse_ctcf_anchor_orientation.py
"""

import sys
import pathlib
from collections import Counter

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, bootstrap

bootstrap()

import pandas as pd

CHROM = "chr5"
#: Minimum ChIP-seq datasets for a motif to count as an anchor motif.
MIN_DATASETS = 50


def anchors():
    """The FGFR4 loop anchors, at the finest resolution any heart call used."""
    L = pd.read_csv(DERIVED / "heart_loops.tsv", sep="\t")
    L = L[(L.locus == "FGFR4") & (L.chrom == CHROM)].copy()
    if L.empty:
        raise SystemExit("no FGFR4 loop calls in heart_loops.tsv")
    L["w"] = (L.a1_end - L.a1_start) + (L.a2_end - L.a2_start)
    best = L.sort_values("w").iloc[0]
    return best, sorted(L.w.unique().tolist())


def main():
    src = DERIVED / "ctcf_motifs_fgfr4_locus.tsv"
    if not src.is_file():
        raise SystemExit(f"{src.name} is missing; "
                         "run fetch_14_ctcf_anchor_motifs.py to write it")
    M = pd.read_csv(src, sep="\t")
    best, widths = anchors()
    a1s, a1e = int(best.a1_start), int(best.a1_end)
    a2s, a2e = int(best.a2_start), int(best.a2_end)

    print(f"finest heart loop call: {best.acc} ({best.tissue})")
    print(f"  left anchor  {CHROM}:{a1s:,}-{a1e:,}")
    print(f"  right anchor {CHROM}:{a2s:,}-{a2e:,}")
    print(f"  anchor-width sums across experiments: {widths}\n")
    print(f"{len(M)} distinct CTCF motif positions; strands "
          f"{dict(Counter(M.strand))}\n")

    called = {}
    for name, lo, hi in (("left", a1s, a1e), ("right", a2s, a2e)):
        inside = M[(M.start >= lo) & (M.start < hi)].sort_values(
            "n_datasets", ascending=False)
        print(f"{name} anchor {CHROM}:{lo:,}-{hi:,}")
        if inside.empty:
            print("  no CTCF motif\n")
            continue
        for _, m in inside.iterrows():
            mark = "  <- anchor motif" if m.n_datasets >= MIN_DATASETS else ""
            print(f"  {CHROM}:{m.start:,}-{m.end:,}  strand {m.strand}  "
                  f"{m.n_datasets:4d} datasets, {m.n_cell_lines:3d} cell "
                  f"lines, {m.jaspar_matrix}{mark}")
            if m.n_datasets >= MIN_DATASETS and name not in called:
                called[name] = m.strand
        print()

    if len(called) == 2:
        verdict = ("convergent" if called["left"] == "+" and called["right"] == "-"
                   else "divergent" if called["left"] == "-" and called["right"] == "+"
                   else "tandem")
        print(f"left {called['left']}, right {called['right']} -> {verdict}")
    else:
        print("an anchor has no well-supported motif; orientation not called")

    # Motifs a coarser right anchor would include.
    near = M[(M.start >= a2e) & (M.start < a2e + 3000)
             & (M.n_datasets >= MIN_DATASETS)]
    for _, m in near.iterrows():
        print(f"\nnote: {CHROM}:{m.start:,}-{m.end:,} strand {m.strand} "
              f"({m.n_datasets} datasets) lies {m.start - a2e:,} bp beyond the "
              f"right anchor. A 5 kb anchor includes it, and it points the "
              f"other way.")


if __name__ == "__main__":
    main()
