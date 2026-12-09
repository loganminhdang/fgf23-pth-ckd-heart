"""CTCF motif positions and strands across the FGFR4 locus.

Writes ``ctcf_motifs_fgfr4_locus.tsv``, which ``analyse_ctcf_anchor_orientation.py``
reads.

Source: UniBind's Robust collection (CTCF sites called from ChIP-seq, scored
against JASPAR matrix MA0139.1, with the strand of the matched motif), read
through UniBind's public track hub at the UCSC Genome Browser API. Every CTCF
site in chr5:177,060,000-177,125,000 (hg38) is collapsed onto distinct motif
positions, keeping the number of contributing datasets and cell lines.

The table is checked in, so the analysis runs without network access.
"""

import json
import sys
import pathlib
import urllib.parse
import urllib.request

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, bootstrap

bootstrap()

import pandas as pd

CHROM, LO, HI = "chr5", 177_060_000, 177_125_000
OUT = DERIVED / "ctcf_motifs_fgfr4_locus.tsv"

HUB = "https://unibind.uio.no/static/data/latest/UniBind_hubs_Robust/UCSC/hub.txt"
API = "https://api.genome.ucsc.edu/getData/track"
MAX_ITEMS = 20000


def unibind_sites(tf_name):
    """Sites of one factor in the window, from the UniBind track hub.

    Track items are named ``<dataset>_<cell line>_<factor>_<JASPAR matrix>``.
    """
    query = urllib.parse.urlencode({
        "hubUrl": HUB, "genome": "hg38", "track": "UniBind", "chrom": CHROM,
        "start": LO, "end": HI, "maxItemsOutput": MAX_ITEMS})
    with urllib.request.urlopen(f"{API}?{query}", timeout=120) as response:
        payload = json.load(response)
    if payload.get("maxItemsLimit"):
        raise SystemExit("the UniBind scan hit the item cap; narrow the window")
    items = payload["UniBind"]
    if isinstance(items, dict):  # keyed by chromosome for some queries
        items = [row for rows in items.values() for row in rows]

    sites = []
    for it in items:
        parts = it.get("name", "").split("_")
        if len(parts) < 4 or parts[-2].casefold() != tf_name.casefold():
            continue
        sites.append(dict(start=it["chromStart"], end=it["chromEnd"],
                          strand=it["strand"], cell_line="_".join(parts[1:-2]),
                          jaspar_matrix=parts[-1]))
    return sites, len(items)


def main():
    sites, n_items = unibind_sites("CTCF")

    pos = {}
    for s in sites:
        k = (s["start"], s["end"], s["strand"])
        d = pos.setdefault(k, {"datasets": 0, "cells": set(),
                               "matrix": s["jaspar_matrix"]})
        d["datasets"] += 1
        if s["cell_line"]:
            d["cells"].add(s["cell_line"])

    T = pd.DataFrame([
        dict(chrom=CHROM, start=st, end=en, strand=strand,
             n_datasets=d["datasets"], n_cell_lines=len(d["cells"]),
             jaspar_matrix=d["matrix"])
        for (st, en, strand), d in sorted(pos.items())])
    T.to_csv(str(OUT), sep="\t", index=False)
    print(f"{len(T)} distinct motif positions from {len(sites)} CTCF site calls "
          f"({n_items} track items); wrote {OUT}")
    print(T[T.n_datasets >= 50].to_string(index=False))


if __name__ == "__main__":
    main()
