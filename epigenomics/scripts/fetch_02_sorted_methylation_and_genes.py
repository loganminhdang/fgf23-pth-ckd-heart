#!/usr/bin/env python3
"""Per-CpG methylation in sorted heart cells, and the gene models to draw under it.

Writes ``data/derived/methylation_sorted.npz``, with per-CpG positions and
methylation fractions for four sorted cell types at both loci, keyed
``"<locus>|<cell type>|pos"`` and ``"<locus>|<cell type>|val"``. Also writes
``data/derived/gene_models.tsv``, the MANE Select transcript of every gene in
either window, in BED-12 form.

Methylation is from the Loyfer 2023 atlas of sorted populations, read through UCSC.
Loyfer N et al., *Nature* 613:355-364 (2023), doi:10.1038/s41586-022-05580-6.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd
import requests

from fgfr4lic import ucsc
from fgfr4lic.loci import FGFR4_WINDOW, PTH1R_WINDOW
from fgfr4lic.paths import DERIVED, bootstrap

bootstrap()

WINDOWS = {"FGFR4": FGFR4_WINDOW, "PTH1R": PTH1R_WINDOW}

CELL_TYPES = ("Cardiomyocyte", "Heart fibroblast", "Smooth muscle", "Endothelium")


def fetch_methylation(sess):
    """Per-CpG methylation for every cell type at every locus."""
    arrays = {}
    for locus, (chrom, start, end) in WINDOWS.items():
        for cell_type in CELL_TYPES:
            positions, values = ucsc.methylation_atlas(
                cell_type, chrom, start, end, session=sess)
            arrays[f"{locus}|{cell_type}|pos"] = positions
            arrays[f"{locus}|{cell_type}|val"] = values
            print(f"  {locus:<6} {cell_type:<18} {len(positions):>5} CpG, "
                  f"mean {values.mean():.3f}" if len(positions) else
                  f"  {locus:<6} {cell_type:<18} no CpG returned", flush=True)
    return arrays


def fetch_gene_models(sess):
    """MANE Select transcripts overlapping either window, in BED-12 form."""
    rows = []
    for locus, (chrom, start, end) in WINDOWS.items():
        for record in ucsc.get_track("mane", chrom, start, end,
                                     genome="hg38", session=sess):
            rows.append(dict(
                locus=locus,
                chrom=record["chrom"],
                start=int(record["chromStart"]),
                end=int(record["chromEnd"]),
                gene=record.get("geneName2") or record.get("name2"),
                tx=record.get("name"),
                strand=record["strand"],
                thickStart=int(record["thickStart"]),
                thickEnd=int(record["thickEnd"]),
                blockSizes=record["blockSizes"],
                chromStarts=record["chromStarts"],
                blockCount=int(record["blockCount"]),
            ))
            print(f"  {locus:<6} {rows[-1]['gene']:<8} {rows[-1]['tx']}", flush=True)
    return pd.DataFrame(rows)


def main():
    sess = requests.Session()

    print("sorted-cell methylation (Loyfer 2023 via UCSC):", flush=True)
    arrays = fetch_methylation(sess)
    np.savez_compressed(DERIVED / "methylation_sorted.npz", **arrays)
    print("wrote methylation_sorted.npz", flush=True)

    print("\nMANE Select gene models:", flush=True)
    models = fetch_gene_models(sess)
    models.to_csv(DERIVED / "gene_models.tsv", sep="\t", index=False)
    print(f"wrote gene_models.tsv  ({len(models)} transcripts)", flush=True)


if __name__ == "__main__":
    main()
