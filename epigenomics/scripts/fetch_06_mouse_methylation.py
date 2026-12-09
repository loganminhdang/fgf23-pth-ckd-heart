"""Mouse methylation at the orthologues of the FGFR4 intragenic elements.

Orthologues are placed by their offset from the mouse Fgfr4 TSS in the rodent
alignment (GRCm39), not by lifting coordinates to the ENCODE mm10 data; the
offset is the same in both. X5 and E8 align well above a shuffled null
(Smith-Waterman 4.7x and 3.8x); E7 does not (1.3x) but is still read.

Writes ``mouse_methylation.tsv`` to ``DERIVED``, one row per experiment.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import sys, time
import numpy as np, pandas as pd, requests
from fgfr4lic.bigbed import RemoteBigBed, encode_bigbed_url as encode_bb_url

S = requests.Session(); S.headers.update({'Accept': 'application/json'})
CHROM = 'chr13'
MOUSE_TSS = 55_152_817          # mm10 Fgfr4, + strand, refGene NM_008011
MOUSE_END = 55_168_759

# Element -> (start, end) offset from the mouse Fgfr4 TSS.
OFFSETS = {'P': (-765, 665), 'E3': (-3942, -3177), 'X5': (2340, 3045),
           'E7': (10528, 11663), 'E8': (16037, 17269), 'E15': (29889, 31440)}
REGIONS = {k: (CHROM, MOUSE_TSS + a, MOUSE_TSS + b) for k, (a, b) in OFFSETS.items()}


def gene_desert():
    """A gene-free 20 kb window on chr13, as the scale control."""
    r = S.get('https://api.genome.ucsc.edu/getData/track',
              params=dict(genome='mm10', track='refGene', chrom=CHROM,
                          start=40_000_000, end=70_000_000), timeout=180).json()
    iv = sorted((g['txStart'], g['txEnd']) for g in r.get('refGene', []))
    merged = []
    for s, e in iv:
        if merged and s <= merged[-1][1] + 1000:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    gaps = [(merged[i + 1][0] - merged[i][1], merged[i][1], merged[i + 1][0])
            for i in range(len(merged) - 1)]
    gaps.sort(reverse=True)
    _w, a, b = gaps[0]
    mid = (a + b) // 2
    return (CHROM, mid - 10_000, mid + 10_000)


BASE = 'https://www.encodeproject.org/search/'


def experiments(term):
    r = S.get(BASE, params=[('type', 'Experiment'), ('status', 'released'),
                            ('assay_title', 'WGBS'),
                            ('biosample_ontology.term_name', term),
                            ('replicates.library.biosample.donor.organism.scientific_name',
                             'Mus musculus'),
                            ('limit', '50'), ('format', 'json'),
                            ('field', 'accession'), ('field', 'biosample_summary')], timeout=180)
    return r.json().get('@graph', []) if r.status_code == 200 else []


def pref_bigbed(acc):
    j = S.get(f'https://www.encodeproject.org/experiments/{acc}/?format=json', timeout=180).json()
    for f in j.get('files', []):
        if (f.get('status') == 'released' and f.get('file_format') == 'bigBed'
                and f.get('assembly') == 'mm10' and f.get('preferred_default')
                and 'CpG' in str(f.get('output_type'))):
            return f['accession']
    return None


if __name__ == '__main__':
    print(f"mouse Fgfr4 mm10 {CHROM}:{MOUSE_TSS}-{MOUSE_END}  ({MOUSE_END-MOUSE_TSS} bp)")
    for k, (c, a, b) in REGIONS.items():
        where = 'intragenic' if b <= MOUSE_END else ('straddles 3′ end' if a < MOUSE_END else "3' of gene")
        print(f"   {k:3s} {c}:{a}-{b}  {where}")
    DESERT = gene_desert()
    print(f"gene-desert control: {DESERT[0]}:{DESERT[1]}-{DESERT[2]}")
    REGIONS['gene desert'] = DESERT

    rows, t0 = [], time.time()
    for term, group in [('heart', 'heart'), ('limb', 'limb')]:
        for x in experiments(term):
            bs = x.get('biosample_summary', '')
            bb = pref_bigbed(x['accession'])
            if not bb:
                print(f"  {x['accession']} {bs[:52]} -> no mm10 preferred bigBed", flush=True)
                continue
            try:
                r = RemoteBigBed(encode_bb_url(bb), session=S)
            except Exception as ex:
                print(f"  {x['accession']} OPEN FAILED {type(ex).__name__}: {ex}", flush=True)
                continue
            rec = dict(group=group, experiment=x['accession'], file=bb, biosample=bs)
            for nm, (c, a, b) in REGIONS.items():
                try:
                    p, f, cov = r.methylation(c, a, b, min_cov=3)
                except Exception:
                    p, f, cov = np.array([]), np.array([]), np.array([])
                rec[nm] = float(f.mean()) if len(f) else np.nan
                rec[f'{nm}__n'] = int(len(f))
                rec[f'{nm}__cov'] = float(np.median(cov)) if len(cov) else np.nan
            rows.append(rec)
            print(f"  {x['accession']} {bs[:46]:46s} desert {rec['gene desert']:.3f} "
                  f"(n={rec['gene desert__n']})  X5 {rec['X5']:.3f} E8 {rec['E8']:.3f} "
                  f"E7 {rec['E7']:.3f}  [{time.time()-t0:.0f}s]", flush=True)

    D = pd.DataFrame(rows)
    D.to_csv(f'{DERIVED}/mouse_methylation.tsv', sep='\t', index=False)
    print(f"\nsaved mouse_methylation.tsv  {D.shape}  in {time.time()-t0:.0f}s", flush=True)
