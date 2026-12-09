"""Mouse Fgfr4 locus tracks, heart against skeletal muscle.

Writes ``tracks_mouse_lineage.npz``, ``track_sources_mouse_lineage.tsv`` and
``methylation_mouse_lineage.npz`` to ``DERIVED``. Each cell type and mark uses
one experiment. Adult heart H3K27ac uses the B6NCrl sample, not B6CASTF1/J,
whose low window median (0.030 against 0.047-0.150) inflates its enrichment.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import sys, time
import numpy as np, pandas as pd, requests
from fgfr4lic.bigwig import RemoteBigWig, encode_bigwig_url as encode_url
from fgfr4lic.bigbed import RemoteBigBed, encode_bigbed_url as encode_bb_url

S = requests.Session(); S.headers.update({'Accept': 'application/json'})
CHROM, START, END, NBINS = 'chr13', 55_125_000, 55_220_000, 2000

PLAN = [
    ('H3K27ac  heart, e14.5',        'ENCSR360ANE'),
    ('H3K27ac  heart, adult',        'ENCSR000CDF'),
    ('H3K27ac  limb, e15.5',         'ENCSR988BRP'),
    ('H3K27ac  gastrocnemius, adult', 'ENCSR714ZJT'),
    ('H3K4me1  heart, e14.5',        'ENCSR080GQM'),
    ('H3K4me1  heart, adult',        'ENCSR000CAE'),
    ('H3K4me1  limb, e15.5',         'ENCSR810EOA'),
]


def pref_bw(acc):
    j = S.get(f'https://www.encodeproject.org/experiments/{acc}/?format=json', timeout=180).json()
    return [f['accession'] for f in j.get('files', [])
            if f.get('status') == 'released' and f.get('file_format') == 'bigWig'
            and f.get('assembly') == 'mm10' and f.get('preferred_default')
            and f.get('output_type') == 'signal p-value']


out, meta = {}, []
t0 = time.time()
for label, exp in PLAN:
    vals, used = [], []
    for a in pref_bw(exp)[:2]:
        try:
            vals.append(RemoteBigWig(encode_url(a), session=S).values(CHROM, START, END, nbins=NBINS))
            used.append(a)
        except Exception as ex:
            print(f"  {label} {a} FAILED {type(ex).__name__}: {ex}", flush=True)
    if not used:
        print(f"  {label}: NO FILES", flush=True); continue
    out[label] = np.nanmean(np.vstack(vals), axis=0)
    meta.append(dict(label=label, experiment=exp, n_used=len(used), accessions=','.join(used)))
    print(f"  {label:32s} n={len(used)}  max {np.nanmax(out[label]):8.2f}  [{time.time()-t0:.0f}s]",
          flush=True)

labels = list(out)
np.savez_compressed(f'{DERIVED}/tracks_mouse_lineage.npz',
                    signal=np.vstack([out[l] for l in labels]), labels=np.array(labels),
                    chrom=CHROM, start=START, end=END, nbins=NBINS)
pd.DataFrame(meta).to_csv(f'{DERIVED}/track_sources_mouse_lineage.tsv',
                          sep='\t', index=False)
print(f"\nsaved tracks_mouse_lineage.npz with {len(labels)} rows", flush=True)

# Per-CpG methylation across the window.
M = pd.read_csv(f'{DERIVED}/mouse_methylation.tsv', sep='\t')
M['stage'] = M.biosample.map(lambda b: ('e' + str(b).split('(')[-1].rstrip(')').replace(' days', ''))
                             if 'embryo' in str(b) else ('P0' if 'postnatal' in str(b) else 'adult'))
PICKS = [('heart, e14.5', M[(M.group == 'heart') & (M.stage == 'e14.5')].iloc[0]),
         ('heart, adult', M[(M.group == 'heart') & (M.stage == 'adult')].iloc[0]),
         ('limb, e11.5', M[(M.group == 'limb') & (M.stage == 'e11.5')].iloc[0]),
         ('limb, e15.5', M[(M.group == 'limb') & (M.stage == 'e15.5')].iloc[0])]
mout = {}
for name, row in PICKS:
    r = RemoteBigBed(encode_bb_url(row.file), session=S)
    pos, frac, cov = r.methylation(CHROM, START, END, min_cov=3)
    mout[f'{name}|pos'] = pos; mout[f'{name}|val'] = frac; mout[f'{name}|cov'] = cov
    print(f"  mCpG {name:16s} {len(pos)} CpG, median cov {np.median(cov):.0f}  "
          f"[{time.time()-t0:.0f}s]", flush=True)
np.savez_compressed(f'{DERIVED}/methylation_mouse_lineage.npz', **mout)
print(f"saved methylation_mouse_lineage.npz   total {time.time()-t0:.0f}s", flush=True)
