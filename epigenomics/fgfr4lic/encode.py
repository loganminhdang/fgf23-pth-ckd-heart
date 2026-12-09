"""Wrappers over the public ENCODE portal API (anonymous GET, no key).

File choice: assembly GRCh38 for human and mm10 for mouse; status ``released``;
for signal, the ``preferred_default`` files, averaged across them; for WGBS, the
``preferred_default`` bigBed whose output type mentions CpG (the bedMethyl).
Fetch scripts write the accessions they used to a manifest in ``data/derived/``.
"""
import time

import requests

PORTAL = "https://www.encodeproject.org"
SEARCH = f"{PORTAL}/search/"

#: Pause between metadata calls, in seconds.
REQUEST_PAUSE_S = 0.1


def session():
    """A requests session that asks for JSON."""
    s = requests.Session()
    s.headers.update({"Accept": "application/json"})
    return s


def search_experiments(sess, assay_title, assembly, term_name=None,
                       organism=None, extra_fields=(), limit=100, timeout=180):
    """Released experiments matching an assay and biosample term.

    Parameters
    ----------
    assay_title : str
        ENCODE's own assay label, e.g. ``"WGBS"``, ``"Histone ChIP-seq"``.
    assembly : str
        ``"GRCh38"`` or ``"mm10"``.
    term_name : str, optional
        ``biosample_ontology.term_name``, e.g. ``"heart left ventricle"``.
    organism : str, optional
        Scientific name, e.g. ``"Homo sapiens"``. Set for mouse, which shares
        some term names with human.

    Returns a list of dicts with at least ``accession`` and ``biosample_summary``
    (empty on a failed request).
    """
    params = [
        ("type", "Experiment"),
        ("status", "released"),
        ("assembly", assembly),
        ("assay_title", assay_title),
        ("limit", str(limit)),
        ("format", "json"),
        ("field", "accession"),
        ("field", "biosample_summary"),
        ("field", "target.label"),
    ]
    if term_name:
        params.append(("biosample_ontology.term_name", term_name))
    if organism:
        params.append(("replicates.library.biosample.donor.organism.scientific_name",
                       organism))
    for field in extra_fields:
        params.append(("field", field))

    response = sess.get(SEARCH, params=params, timeout=timeout)
    time.sleep(REQUEST_PAUSE_S)
    if response.status_code != 200:
        return []
    return response.json().get("@graph", [])


#: Fields returned by a file search.
FILE_FIELDS = (
    "accession",
    "output_type",
    "assay_term_name",
    "target.label",
    "biosample_ontology.term_name",
    "biosample_ontology.classification",
    "file_size",
)


def search_files(sess, assembly, file_format="bigWig", preferred_default=True,
                 limit=300, fields=FILE_FIELDS, timeout=90, **filters):
    """Released files matching ENCODE facets, as a list of dicts (empty on a failed request).

    Any keyword argument becomes a facet; pass dotted names as a dict::

        search_files(sess, "GRCh38", assay_term_name="ChIP-seq",
                     **{"target.label": "H3K27ac",
                        "biosample_ontology.term_name": "heart left ventricle",
                        "output_type": "signal p-value"})
    """
    params = {
        "type": "File",
        "file_format": file_format,
        "assembly": assembly,
        "status": "released",
        "limit": str(limit),
        "format": "json",
    }
    if preferred_default:
        params["preferred_default"] = "true"
    params.update(filters)

    response = sess.get(
        SEARCH,
        params=[*params.items(), *[("field", f) for f in fields]],
        timeout=timeout,
    )
    time.sleep(REQUEST_PAUSE_S)
    if response.status_code != 200:
        return []
    return response.json().get("@graph", [])


def experiment_files(sess, accession, timeout=180):
    """Every file record of an experiment (empty on a failed request)."""
    response = sess.get(f"{PORTAL}/experiments/{accession}/?format=json",
                        timeout=timeout)
    time.sleep(REQUEST_PAUSE_S)
    if response.status_code != 200:
        return []
    return response.json().get("files", [])


def preferred_signal_files(sess, accession, assembly, max_files=3, timeout=180):
    """Accessions of an experiment's preferred-default signal bigWigs.

    Returns up to ``max_files``; the caller averages across them.
    """
    chosen = []
    for record in experiment_files(sess, accession, timeout=timeout):
        if (record.get("status") == "released"
                and record.get("file_format") == "bigWig"
                and record.get("assembly") == assembly
                and record.get("preferred_default")):
            chosen.append(record["accession"])
    return chosen[:max_files]


def preferred_bedmethyl_file(sess, accession, assembly, timeout=180):
    """Accession of an experiment's preferred-default bedMethyl bigBed, or None.

    The file every methylation value comes from.
    """
    for record in experiment_files(sess, accession, timeout=timeout):
        if (record.get("status") == "released"
                and record.get("file_format") == "bigBed"
                and record.get("assembly") == assembly
                and record.get("preferred_default")
                and "CpG" in str(record.get("output_type"))):
            return record["accession"]
    return None
