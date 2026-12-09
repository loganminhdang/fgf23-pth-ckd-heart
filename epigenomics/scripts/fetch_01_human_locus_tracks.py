#!/usr/bin/env python3
"""ENCODE heart signal over the FGFR4 and PTH1R windows.

Writes ``data/derived/tracks_fgfr4.npz`` and ``tracks_pth1r.npz`` (one row per
track, binned to 2,000 points across each window) and
``data/derived/track_sources_human_locus.tsv`` (accessions behind each row).

Each track is an ENCODE search for released, preferred-default GRCh38 bigWig
files matching the assay and biosample. Up to five files are averaged per track.
"""
import sys
import pathlib
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from fgfr4lic import encode
from fgfr4lic.bigwig import RemoteBigWig, encode_bigwig_url
from fgfr4lic.loci import FGFR4_WINDOW, PTH1R_WINDOW, NBINS
from fgfr4lic.paths import DERIVED, bootstrap

bootstrap()

ASSEMBLY = "GRCh38"

#: At most this many preferred-default files are averaged per track.
MAX_FILES_PER_TRACK = 5

_NOT_ADULT = ("embryo", "fetal", "fetus", "child", "newborn", "infant")


def adult_only(sess, records):
    """Keep files whose experiment's biosample_summary says adult (order kept)."""
    keep = []
    for r in records:
        dataset = sess.get(f"{encode.PORTAL}/files/{r['accession']}/?format=json",
                           timeout=90).json()["dataset"]
        summary = (sess.get(f"{encode.PORTAL}{dataset}?format=json", timeout=120)
                   .json().get("biosample_summary") or "").lower()
        if "adult" in summary and not any(w in summary for w in _NOT_ADULT):
            keep.append(r)
    return keep


WINDOWS = {"fgfr4": FGFR4_WINDOW, "pth1r": PTH1R_WINDOW}


def track_definitions():
    """(row label, signal unit, ENCODE facets) for every track, in plotting order."""
    definitions = [
        ("DNase  cardiac muscle cell", "RDN signal", dict(
            assay_term_name="DNase-seq",
            **{"biosample_ontology.term_name": "cardiac muscle cell",
               "biosample_ontology.classification": "primary cell",
               "output_type": "read-depth normalized signal"})),
        ("DNase  heart, embryonic", "RDN signal", dict(
            assay_term_name="DNase-seq",
            **{"biosample_ontology.term_name": "heart",
               "replicates.library.biosample.life_stage": "embryonic",
               "output_type": "read-depth normalized signal"})),
        ("DNase  left ventricle", "RDN signal", dict(
            assay_term_name="DNase-seq",
            **{"biosample_ontology.term_name": "heart left ventricle",
               "output_type": "read-depth normalized signal"})),
        ("ATAC   left ventricle", "-log10 P", dict(
            assay_term_name="ATAC-seq",
            **{"biosample_ontology.term_name": "heart left ventricle",
               "output_type": "signal p-value"})),
    ]
    for mark in ("H3K4me3", "H3K27ac", "H3K4me1", "H3K27me3", "CTCF"):
        definitions.append((f"{mark}  left ventricle", "-log10 P", dict(
            assay_term_name="ChIP-seq",
            **{"target.label": mark,
               "biosample_ontology.term_name": "heart left ventricle",
               "output_type": "signal p-value"})))
    return definitions


def main():
    sess = encode.session()
    started = time.time()

    plan = []
    for label, unit, facets in track_definitions():
        records = encode.search_files(sess, ASSEMBLY, **facets)
        if "left ventricle" in label:
            records = adult_only(sess, records)
        accessions = [r["accession"] for r in records][:MAX_FILES_PER_TRACK]
        if accessions:
            plan.append(dict(label=label, unit=unit, accessions=accessions,
                             n_available=len(records)))
        print(f"{label:34s} {len(records):3d} found, using {len(accessions)}",
              flush=True)

    # Read each file once and bin it into both windows.
    signal = {locus: {} for locus in WINDOWS}
    sources = []
    for track in plan:
        per_locus = {locus: [] for locus in WINDOWS}
        used = []
        for accession in track["accessions"]:
            try:
                bigwig = RemoteBigWig(encode_bigwig_url(accession), session=sess)
                for locus, (chrom, start, end) in WINDOWS.items():
                    per_locus[locus].append(
                        bigwig.values(chrom, start, end, nbins=NBINS))
                used.append(accession)
            except Exception as error:                       # noqa: BLE001
                print(f"  {track['label']:34s} {accession} failed: "
                      f"{type(error).__name__}: {error}", flush=True)
        if not used:
            print(f"  {track['label']}: no readable files, row omitted", flush=True)
            continue
        for locus in WINDOWS:
            signal[locus][track["label"]] = np.nanmean(
                np.vstack(per_locus[locus]), axis=0)
        sources.append(dict(label=track["label"], unit=track["unit"],
                            n_used=len(used), n_available=track["n_available"],
                            accessions=",".join(used)))
        print(f"  {track['label']:34s} averaged {len(used)} files "
              f"[{time.time() - started:.0f}s]", flush=True)

    for locus, (chrom, start, end) in WINDOWS.items():
        labels = list(signal[locus])
        array = np.vstack([signal[locus][label] for label in labels])
        np.savez_compressed(DERIVED / f"tracks_{locus}.npz",
                            signal=array, labels=np.array(labels),
                            chrom=chrom, start=start, end=end, nbins=NBINS)
        print(f"wrote tracks_{locus.lower()}.npz  {array.shape}", flush=True)

    pd.DataFrame(sources).to_csv(
        DERIVED / "track_sources_human_locus.tsv", sep="\t", index=False)
    print(f"wrote track_sources_human_locus.tsv  "
          f"({time.time() - started:.0f}s total)", flush=True)


if __name__ == "__main__":
    main()
