"""Tracks from the UCSC Genome Browser REST API (https://genome.ucsc.edu/goldenPath/help/api.html; no key).

Sorted-cell methylation comes from the Loyfer 2023 atlas, the hg38 track
``humanMethylationAtlasSignals``: Loyfer N et al., *Nature* 613:355-364 (2023),
doi:10.1038/s41586-022-05580-6. Gene models come from the ``mane`` track for
human and ``refGene`` for mouse.
"""
import time

import requests

API = "https://api.genome.ucsc.edu/getData/track"

REQUEST_PAUSE_S = 0.1

#: Donor-merged Loyfer subtracks. The container track returns no data, so the
#: subtracks are named.
LOYFER_SUBTRACKS = {
    "Cardiomyocyte": "heartCardioMerged",
    "Heart fibroblast": "heartFibroMerged",
    "Smooth muscle": "smoothMuscMerged",
    "Endothelium": "endothelMerged",
}


def get_track(track, chrom, start, end, genome="hg38", session=None, timeout=180):
    """Rows of a UCSC track over an interval, as a list of dicts (empty if none)."""
    sess = session or requests
    response = sess.get(
        API,
        params={"genome": genome, "track": track, "chrom": chrom,
                "start": start, "end": end},
        timeout=timeout,
    )
    time.sleep(REQUEST_PAUSE_S)
    response.raise_for_status()
    payload = response.json()

    rows = payload.get(track)
    if rows is None:
        # Container tracks nest {track: {subtrack: [...]}}; some answer under another key.
        for value in payload.values():
            if isinstance(value, list):
                rows = value
                break
    if isinstance(rows, dict):
        flattened = []
        for value in rows.values():
            if isinstance(value, list):
                flattened.extend(value)
        rows = flattened
    return rows or []


def methylation_atlas(cell_type, chrom, start, end, session=None):
    """Per-CpG methylation for one Loyfer sorted-cell population.

    Returns ``(positions, fractions)``: 0-based starts and 0-1 fractions (served
    as percentages), as for the ENCODE bedMethyl.
    """
    import numpy as np

    subtrack = LOYFER_SUBTRACKS[cell_type]
    rows = get_track(subtrack, chrom, start, end, genome="hg38", session=session)
    positions, values = [], []
    for row in rows:
        try:
            positions.append(int(row["start"]))
            values.append(float(row["value"]))
        except (KeyError, TypeError, ValueError):
            continue
    positions = np.array(positions)
    values = np.array(values)
    if values.size and values.max() > 1.5:        # percentage
        values = values / 100.0
    order = np.argsort(positions)
    return positions[order], values[order]
