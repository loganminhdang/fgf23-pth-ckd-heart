"""Methylation at the FGFR4 enhancers across a differentiation and age series.

Reads ENCODE WGBS bedMethyl (bigBed) files by HTTP range request and writes
``methylation_differentiation.tsv``, one row per experiment, including a
gene-desert control region. CpGs with coverage below 3 are dropped.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import sys, time, json
import numpy as np, pandas as pd, requests
from fgfr4lic.bigbed import RemoteBigBed, encode_bigbed_url as encode_bb_url

S = requests.Session(); S.headers.update({'Accept': 'application/json'})
BASE = 'https://www.encodeproject.org/search/'

# Biosample term and its position on the differentiation / age axis.
TERMS = [
    ('H1', 'pluripotent', 0),
    ('H9', 'pluripotent', 0),
    ('induced pluripotent stem cell', 'pluripotent', 0),
    ('mesendoderm', 'mesendoderm', 1),
    ('mesodermal cell', 'mesoderm', 2),
    ('cardiac muscle cell', 'cardiomyocyte, in vitro', 3),
    ('heart', 'heart, embryonic', 4),
    ('heart left ventricle', 'left ventricle', 6),
    ('heart right ventricle', 'right ventricle', 6),
    ('skeletal muscle myoblast', 'skeletal myoblast', 9),
    ('myotube', 'skeletal myotube', 9),
    ('smooth muscle cell', 'smooth muscle', 9),
    ('mesenchymal stem cell', 'mesenchymal stem cell', 9),
]

REGIONS = {
    'X5':            ('chr5', 177089080, 177089828),
    'E7':            ('chr5', 177094178, 177095382),
    'E8':            ('chr5', 177098065, 177099368),
    'E2':            ('chr5', 177071498, 177072269),
    'E15':           ('chr5', 177113566, 177115240),
    'E16':           ('chr5', 177116211, 177117879),
    'FGFR4 promoter': ('chr5', 177085915, 177087915),
    'PTH1R PA1 CGI': ('chr3', 46880000, 46886500),
    'PTH1R P8':      ('chr3', 46866110, 46869671),
    'PTH1R P9':      ('chr3', 46870000, 46873128),
    'gene desert':   ('chr5', 176500000, 176520000),
}


def experiments(term):
    r = S.get(BASE, params=[('type', 'Experiment'), ('status', 'released'),
                            ('assembly', 'GRCh38'), ('assay_title', 'WGBS'),
                            ('biosample_ontology.term_name', term),
                            ('limit', '50'), ('format', 'json'),
                            ('field', 'accession'), ('field', 'biosample_summary')], timeout=180)
    return r.json().get('@graph', []) if r.status_code == 200 else []


def pref_bigbed(acc):
    j = S.get(f'https://www.encodeproject.org/experiments/{acc}/?format=json', timeout=180).json()
    for f in j.get('files', []):
        if (f.get('status') == 'released' and f.get('file_format') == 'bigBed'
                and f.get('assembly') == 'GRCh38' and f.get('preferred_default')
                and 'CpG' in str(f.get('output_type'))):
            return f['accession']
    return None


rows = []
t0 = time.time()
for term, label, order in TERMS:
    for x in experiments(term):
        bs = x.get('biosample_summary', '')
        if 'Homo sapiens' not in bs:
            continue
        bb = pref_bigbed(x['accession'])
        if not bb:
            print(f"  {x['accession']} {bs[:46]} -> no preferred bigBed", flush=True)
            continue
        try:
            r = RemoteBigBed(encode_bb_url(bb), session=S)
        except Exception as ex:
            print(f"  {x['accession']} OPEN FAILED {type(ex).__name__}: {ex}", flush=True)
            continue
        rec = dict(term=term, label=label, order=order, experiment=x['accession'],
                   file=bb, biosample=bs)
        for nm, (c, a, b) in REGIONS.items():
            try:
                p, f, cov = r.methylation(c, a, b, min_cov=3)
            except Exception:
                p, f, cov = np.array([]), np.array([]), np.array([])
            rec[nm] = float(f.mean()) if len(f) else np.nan
            rec[f'{nm}__n'] = int(len(f))
            rec[f'{nm}__cov'] = float(np.median(cov)) if len(cov) else np.nan
        rows.append(rec)
        print(f"  {x['accession']} {label:24s} desert {rec['gene desert']:.3f} "
              f"(n={rec['gene desert__n']}, cov {rec['gene desert__cov']:.0f})  "
              f"X5 {rec['X5']:.3f} E7 {rec['E7']:.3f} E8 {rec['E8']:.3f}  "
              f"[{time.time()-t0:.0f}s]", flush=True)

D = pd.DataFrame(rows)
D.to_csv(f'{DERIVED}/methylation_differentiation.tsv', sep='\t', index=False)
print(f"\nsaved methylation_differentiation.tsv  {D.shape}  in {time.time()-t0:.0f}s", flush=True)
