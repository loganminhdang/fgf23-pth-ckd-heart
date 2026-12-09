#!/usr/bin/env python3
"""FGFR4 expression across the human developmental populations.

Fetches ENCODE RNA-seq gene quantifications (GRCh38, TPM) for the biosample terms
of fetch_03 and writes data/derived/human_developmental_expression.tsv. The
lineage markers POU5F1, MYOD1 and TNNT2 are fetched with FGFR4 to check each
biosample's identity.

    python3 scripts/fetch_12_human_developmental_expression.py [--max-per-term N]
"""
import argparse
import sys
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "derived" / "human_developmental_expression.tsv"
BASE = "https://www.encodeproject.org"

# Same terms and labels as fetch_03.
TERMS = [
    ("H1", "pluripotent", 0),
    ("H9", "pluripotent", 0),
    ("mesodermal cell", "mesoderm", 2),
    ("heart", "heart, embryonic", 4),
    ("heart left ventricle", "left ventricle", 6),
    ("skeletal muscle myoblast", "skeletal myoblast", 9),
]

GENES = {
    "ENSG00000160867": "FGFR4",
    "ENSG00000204531": "POU5F1",    # pluripotency
    "ENSG00000129152": "MYOD1",     # myogenic
    "ENSG00000118194": "TNNT2",     # cardiac
}

ASSAYS = ["total RNA-seq", "polyA plus RNA-seq"]

# The "heart" term also includes adult hearts; require an embryo or fetal biosample.
REQUIRE = {"heart": ("embryo", "fetal")}

S = requests.Session()
S.headers.update({"Accept": "application/json", "User-Agent": "fgfr4-licensing/1.0"})


def get(url, **params):
    for attempt in range(4):
        try:
            r = S.get(url, params=params, timeout=120)
            if r.status_code == 200:
                return r.json()
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2 * (attempt + 1)); continue
            return None
        except requests.RequestException:
            time.sleep(2 * (attempt + 1))
    return None


def experiments(term, assay, limit):
    j = get(f"{BASE}/search/", type="Experiment", status="released",
            **{"biosample_ontology.term_name": term, "assay_title": assay,
               "replicates.library.biosample.donor.organism.scientific_name": "Homo sapiens",
               "limit": str(limit), "format": "json"})
    return [g["accession"] for g in (j or {}).get("@graph", [])]


def quantification(acc):
    """The GRCh38 gene-quantification TSV of a released experiment, if it has one."""
    j = get(f"{BASE}/experiments/{acc}/", format="json")
    if not j:
        return None, None
    best = None
    for f in j.get("files", []):
        if (f.get("output_type") == "gene quantifications"
                and f.get("file_format") == "tsv"
                and f.get("assembly") == "GRCh38"
                and f.get("status") == "released"):
            rank = 0 if f.get("preferred_default") else 1
            if best is None or rank < best[0]:
                best = (rank, f["accession"])
    bs = (j.get("biosample_summary") or "").strip()
    return (best[1] if best else None), bs


def tpms(file_acc):
    """TPM for each gene of interest in one quantification file."""
    url = f"{BASE}/files/{file_acc}/@@download/{file_acc}.tsv"
    try:
        d = pd.read_csv(url, sep="\t", low_memory=False)
    except Exception as ex:
        print(f"      download failed: {type(ex).__name__}", flush=True)
        return None
    gcol = next((c for c in d.columns if c.lower() in ("gene_id", "gene")), None)
    tcol = next((c for c in d.columns if c.upper() == "TPM"), None)
    if gcol is None or tcol is None:
        print(f"      unexpected columns: {list(d.columns)[:6]}", flush=True)
        return None
    base = d[gcol].astype(str).str.split(".", n=1).str[0]
    out = {}
    for ens, name in GENES.items():
        hit = d.loc[base == ens, tcol]
        out[name] = float(hit.iloc[0]) if len(hit) else float("nan")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-per-term", type=int, default=3)
    args = ap.parse_args()

    rows, seen = [], set()
    for term, label, order in TERMS:
        print(f"{term} ({label})", flush=True)
        accs = []
        for assay in ASSAYS:
            accs += [a for a in experiments(term, assay, args.max_per_term) if a not in accs]
        if not accs:
            print("    no released human RNA-seq experiment found", flush=True)
            continue
        kept = 0
        for acc in accs:
            if kept >= args.max_per_term:
                break
            fa, bs = quantification(acc)
            if not fa:
                continue
            need = REQUIRE.get(term)
            if need and not any(w in bs.lower() for w in need):
                print(f"    {acc} skipped, not {' or '.join(need)}: {bs[:52]}", flush=True)
                continue
            if fa in seen:
                continue
            seen.add(fa)
            vals = tpms(fa)
            if vals is None:
                continue
            kept += 1
            rows.append(dict(term=term, label=label, order=order, experiment=acc,
                             file=fa, biosample=bs, **vals))
            print(f"    {acc} {fa} {bs[:44]:44s} FGFR4 {vals['FGFR4']:8.3f}", flush=True)
        if not kept:
            print("    no usable GRCh38 gene quantification", flush=True)

    if not rows:
        print("nothing fetched", file=sys.stderr)
        return 1
    d = pd.DataFrame(rows).sort_values(["order", "label", "experiment"])
    OUT.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT, sep="\t", index=False)
    print(f"\nwrote {OUT}  ({len(d)} quantifications, {d.label.nunique()} populations)")
    print(d[["label", "biosample", "FGFR4", "POU5F1", "MYOD1", "TNNT2"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
