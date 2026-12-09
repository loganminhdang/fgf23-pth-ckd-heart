"""Mouse H3K27ac and H3K4me1 at the Fgfr4 element orthologues.

Each element is reported as its raw mean signal p-value and as that mean over the
median of the same 60 kb window in the same experiment.

Writes ``mouse_chromatin.tsv`` to ``DERIVED``, one row per experiment.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import sys, time
import numpy as np, pandas as pd, requests
from fgfr4lic.bigwig import RemoteBigWig, encode_bigwig_url as encode_url

S = requests.Session(); S.headers.update({'Accept': 'application/json'})
CHROM, MOUSE_TSS = 'chr13', 55_152_817
OFFSETS = {'P': (-765, 665), 'E3': (-3942, -3177), 'X5': (2340, 3045),
           'E7': (10528, 11663), 'E8': (16037, 17269), 'E15': (29889, 31440)}
REGIONS = {k: (MOUSE_TSS + a, MOUSE_TSS + b) for k, (a, b) in OFFSETS.items()}
WIN = (CHROM, MOUSE_TSS - 15_000, MOUSE_TSS + 45_000)
BASE = 'https://www.encodeproject.org/search/'


def experiments(term, target):
    r = S.get(BASE, params=[('type', 'Experiment'), ('status', 'released'),
                            ('assembly', 'mm10'), ('assay_term_name', 'ChIP-seq'),
                            ('target.label', target),
                            ('biosample_ontology.term_name', term),
                            ('replicates.library.biosample.donor.organism.scientific_name',
                             'Mus musculus'),
                            ('limit', '60'), ('format', 'json'),
                            ('field', 'accession'), ('field', 'biosample_summary')], timeout=180)
    return r.json().get('@graph', []) if r.status_code == 200 else []


def pref_bw(acc):
    j = S.get(f'https://www.encodeproject.org/experiments/{acc}/?format=json', timeout=180).json()
    return [f['accession'] for f in j.get('files', [])
            if f.get('status') == 'released' and f.get('file_format') == 'bigWig'
            and f.get('assembly') == 'mm10' and f.get('preferred_default')
            and f.get('output_type') == 'signal p-value']


rows, t0 = [], time.time()
for term in ['heart', 'limb', 'gastrocnemius']:
    for target in ['H3K27ac', 'H3K4me1']:
        for x in experiments(term, target):
            bs = x.get('biosample_summary', '')
            fs = pref_bw(x['accession'])[:2]
            if not fs:
                continue
            vals = {k: [] for k in REGIONS}
            meds = []
            used = []
            for a in fs:
                try:
                    bw = RemoteBigWig(encode_url(a), session=S)
                    w = bw.values(*WIN, nbins=1500)
                    meds.append(max(np.nanmedian(np.nan_to_num(w)), 1e-4))
                    for nm, (s_, e_) in REGIONS.items():
                        y = bw.values(CHROM, s_, e_, nbins=max((e_ - s_) // 20, 10))
                        vals[nm].append(float(np.nanmean(np.nan_to_num(y))))
                    used.append(a)
                except Exception as ex:
                    print(f"   {a} FAILED {type(ex).__name__}: {ex}", flush=True)
            if not used:
                continue
            med = float(np.mean(meds))
            rec = dict(tissue=term, mark=target, experiment=x['accession'],
                       n_files=len(used), window_median=med, biosample=bs)
            for nm in REGIONS:
                m = float(np.mean(vals[nm]))
                rec[nm] = m
                rec[f'{nm}__enr'] = m / med
            rows.append(rec)
            print(f"  {term:14s} {target:8s} {x['accession']} {bs[:40]:40s} "
                  f"X5 {rec['X5']:7.2f} E8 {rec['E8']:7.2f} E7 {rec['E7']:7.2f} "
                  f"(med {med:.3f})  [{time.time()-t0:.0f}s]", flush=True)

T = pd.DataFrame(rows)
T.to_csv(f'{DERIVED}/mouse_chromatin.tsv', sep='\t', index=False)
print(f"\nsaved mouse_chromatin.tsv  {T.shape}  in {time.time()-t0:.0f}s", flush=True)
