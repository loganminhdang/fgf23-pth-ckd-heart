#!/usr/bin/env python3
"""Select the scE2G enhancer-gene links to draw as arcs.

Reads ``config/sce2g_links.tsv`` (every scE2G link called for an element in
either window, with its score and the number of the 89 fetal-heart cell types
supporting it) and writes ``data/derived/sce2g_arcs.tsv`` with the target gene's
TSS.

A link is kept if supported in at least ``MIN_CELL_TYPES`` of the 89 cell types.
Each element keeps its best-supported target plus any other target supported in
at least half as many cell types; the second arc is dashed.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

import pandas as pd

from fgfr4lic.paths import CONFIG, DERIVED, bootstrap

bootstrap()

#: Minimum number of the 89 cell types calling a link.
MIN_CELL_TYPES = 4

#: Minimum support for a further target, as a fraction of the best target's.
SECOND_TARGET_FRACTION = 0.5

#: Transcription start sites (GRCh38, UCSC MANE track); the higher coordinate for
#: minus-strand genes.
TSS = {
    "FGFR4": 177_086_914,
    "NSD1": 177_133_772,
    "ZNF346": 177_022_695,
    "UIMC1": 176_937_344,
    "PTH1R": 46_877_720,
    "MYL3": 46_863_444,         # minus strand
    "CCDC12": 46_976_745,       # minus strand
    "NBEAL2": 46_979_665,
    "SETD2": 47_164_113,        # minus strand
}

WINDOWS = {"FGFR4": (177_060_000, 177_140_000),
           "PTH1R": (46_840_000, 46_925_000)}


def main():
    links = pd.read_csv(CONFIG / "sce2g_links.tsv", sep="\t")
    links = links[links.nct >= MIN_CELL_TYPES].copy()

    # Drop elements outside the plotted window.
    in_window = links.apply(
        lambda r: WINDOWS[r.locus][0] <= r.mid <= WINDOWS[r.locus][1], axis=1)
    links = links[in_window].copy()

    drawn = []
    for (locus, element), group in links.groupby(["locus", "element"], sort=False):
        group = group.sort_values("nct", ascending=False)
        best = group.iloc[0]
        keep = group[group.nct >= best.nct * SECOND_TARGET_FRACTION].copy()
        # Dense rank on supporting cell types; ties share rank 1.
        keep["rank"] = keep.nct.rank(method="dense", ascending=False).astype(int)
        for _, row in keep.iterrows():
            tss = TSS.get(row.target)
            low, high = WINDOWS[locus]
            drawn.append(dict(
                locus=locus, element=element, mid=row.mid, target=row.target,
                score=row.score, nct=int(row.nct), rank=int(row["rank"]),
                tss=tss,
                # Off-panel start sites are drawn as stubs.
                onpanel=bool(tss is not None and low <= tss <= high),
            ))

    arcs = pd.DataFrame(drawn)
    arcs.to_csv(DERIVED / "sce2g_arcs.tsv", sep="\t", index=False)
    print(f"wrote sce2g_arcs.tsv  {len(arcs)} arcs over "
          f"{arcs.element.nunique()} elements")
    for locus, group in arcs.groupby("locus"):
        print(f"  {locus}: {len(group)} arcs, targets "
              f"{sorted(group.target.unique())}")


if __name__ == "__main__":
    main()
