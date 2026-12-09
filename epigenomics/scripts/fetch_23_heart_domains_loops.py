"""Heart Hi-C contact domains and chromatin loops at both loci.

Fetches every released ENCODE intact Hi-C experiment on human heart (GRCh38
bedpe) and keeps the calls that touch the FGFR4 or PTH1R window.

``heart_contact_domains.tsv``  one row per domain call overlapping a window
``heart_loops.tsv``            one row per loop with both anchors in a window

Downloaded bedpe files go to ``data/raw/encode_hic`` and are parsed by column position.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, RAW, bootstrap

bootstrap()

import json
import urllib.request

import pandas as pd

from fgfr4lic.loci import FGFR4_WINDOW, PTH1R_WINDOW

BASE = "https://www.encodeproject.org"
WINDOWS = {"FGFR4": FGFR4_WINDOW, "PTH1R": PTH1R_WINDOW}
WANTED = {"contact domains", "loops"}
#: Substrings matched against ENCODE tissue names.
HEART = ("heart", "cardiac", "ventric", "atri")
DEST = RAW / "encode_hic"


def api(path):
    req = urllib.request.Request(BASE + path,
                                 headers={"Accept": "application/json",
                                          "User-Agent": "fgfr4-licensing/1.0"})
    with urllib.request.urlopen(req, timeout=120) as fh:
        return json.load(fh)


def heart_experiments():
    """Released intact Hi-C experiments on any part of the heart."""
    d = api("/search/?type=Experiment&assay_title=intact+Hi-C"
            "&biosample_ontology.classification=tissue&status=released"
            "&limit=300&format=json"
            "&field=accession&field=biosample_ontology.term_name")
    out = []
    for g in d["@graph"]:
        term = g["biosample_ontology"]["term_name"]
        if any(k in term.lower() for k in HEART):
            out.append((g["accession"], term))
    return sorted(out)


def download(accession):
    """Fetch one bedpe into its own directory, resuming if already there."""
    DEST.mkdir(parents=True, exist_ok=True)
    dest = DEST / f"{accession}.bedpe.gz"
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    url = f"{BASE}/files/{accession}/@@download/{accession}.bedpe.gz"
    req = urllib.request.Request(url, headers={"User-Agent": "fgfr4-licensing/1.0"})
    with urllib.request.urlopen(req, timeout=300) as fh, open(dest, "wb") as out:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
    return dest


def overlaps(chrom, start, end, window):
    c, lo, hi = window
    return chrom == c and end > lo and start < hi


def main():
    exps = heart_experiments()
    print(f"{len(exps)} heart intact Hi-C experiments")

    domains, loops = [], []
    for acc, tissue in exps:
        try:
            e = api(f"/experiments/{acc}/?format=json")
        except Exception as exc:                     # noqa: BLE001
            print(f"  {acc} metadata failed: {exc}")
            continue
        for f in e.get("files", []):
            if not isinstance(f, dict):
                continue
            ot = f.get("output_type")
            if (ot not in WANTED or f.get("file_format") != "bedpe"
                    or f.get("assembly") != "GRCh38"
                    or f.get("status") != "released"):
                continue
            try:
                path = download(f["accession"])
            except Exception as exc:                 # noqa: BLE001
                print(f"  {acc} {f['accession']} download failed: {exc}")
                continue
            # bedpe: chrom1 start1 end1 chrom2 start2 end2 [...]
            try:
                df = pd.read_csv(path, sep="\t", header=None, comment="#",
                                 usecols=[0, 1, 2, 3, 4, 5],
                                 names=["c1", "s1", "e1", "c2", "s2", "e2"],
                                 dtype={"c1": str, "c2": str},
                                 on_bad_lines="skip")
            except Exception as exc:                 # noqa: BLE001
                print(f"  {acc} {f['accession']} parse failed: {exc}")
                continue
            df = df[pd.to_numeric(df.s1, errors="coerce").notna()]
            for col in ("s1", "e1", "s2", "e2"):
                df[col] = df[col].astype(int)

            for locus, win in WINDOWS.items():
                if ot == "contact domains":
                    # One interval, from anchor 1 start to anchor 2 end.
                    m = df.apply(lambda r: overlaps(r.c1, r.s1, r.e2, win), axis=1)
                    for _, r in df[m].iterrows():
                        domains.append(dict(locus=locus, acc=acc, file=f["accession"],
                                            tissue=tissue, chrom=r.c1,
                                            start=int(r.s1), end=int(r.e2)))
                else:
                    # Both anchors must fall in the window.
                    m = df.apply(lambda r: overlaps(r.c1, r.s1, r.e1, win)
                                 and overlaps(r.c2, r.s2, r.e2, win), axis=1)
                    for _, r in df[m].iterrows():
                        loops.append(dict(locus=locus, acc=acc, file=f["accession"],
                                          tissue=tissue, chrom=r.c1,
                                          a1_start=int(r.s1), a1_end=int(r.e1),
                                          a2_start=int(r.s2), a2_end=int(r.e2)))
            print(f"  {acc:<12} {tissue:<34} {ot:<16} ok")

    dd = pd.DataFrame(domains).drop_duplicates()
    ll = pd.DataFrame(loops).drop_duplicates()
    dd.to_csv(DERIVED / "heart_contact_domains.tsv", sep="\t", index=False)
    ll.to_csv(DERIVED / "heart_loops.tsv", sep="\t", index=False)
    print(f"\nwrote {len(dd)} domain calls, {len(ll)} loop calls")
    for locus in WINDOWS:
        print(f"  {locus}: {int((dd.locus == locus).sum()) if len(dd) else 0} domains, "
              f"{int((ll.locus == locus).sum()) if len(ll) else 0} loops")


if __name__ == "__main__":
    main()
