"""Signal and per-CpG methylation at the FGFR4 locus, cardiac against skeletal muscle.

Fetches H3K27ac and H3K4me1 for pluripotent cells, in vitro cardiomyocytes,
skeletal myoblast and myotube, and reuses adult left ventricle from
``tracks_fgfr4.npz``. Also fetches per-CpG methylation across the window for the
skeletal myoblast, adult left ventricle and mesoderm samples.

Writes ``tracks_human_lineage.npz``, ``track_sources_human_lineage.tsv`` and
``methylation_human_lineage.npz`` to ``DERIVED``.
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
CHROM, START, END, NBINS = 'chr5', 177_060_000, 177_140_000, 2000

# Preferred-default bigWig accessions per experiment.
F = pd.read_csv(f'{DERIVED}/chromatin_differentiation_sources.tsv', sep='\t')


def files_for(exp):
    r = F[F.exp == exp]
    return str(r.iloc[0].files).split(',')[:3] if len(r) else []


PLAN = [
    ('H3K27ac  pluripotent (H1)',        'ENCSR880SUY'),
    ('H3K27ac  cardiomyocyte, in vitro', 'ENCSR000NPF'),
    ('H3K27ac  skeletal myoblast',       'ENCSR000ANF'),
    ('H3K27ac  skeletal myotube',        'ENCSR000ANV'),
    ('H3K4me1  pluripotent (H1)',        'ENCSR271TFS'),
    ('H3K4me1  cardiomyocyte, in vitro', 'ENCSR276OLB'),
    ('H3K4me1  skeletal myoblast',       'ENCSR000ANI'),
    ('H3K4me1  skeletal myotube',        'ENCSR000ANX'),
]

out, meta = {}, []
t0 = time.time()
for label, exp in PLAN:
    accs = files_for(exp)
    vals, used = [], []
    for a in accs:
        try:
            vals.append(RemoteBigWig(encode_url(a), session=S).values(CHROM, START, END, nbins=NBINS))
            used.append(a)
        except Exception as ex:
            print(f"  {label} {a} FAILED {type(ex).__name__}: {ex}", flush=True)
    if not used:
        print(f"  {label}: NO FILES", flush=True); continue
    out[label] = np.nanmean(np.vstack(vals), axis=0)
    meta.append(dict(label=label, experiment=exp, n_used=len(used), accessions=','.join(used)))
    print(f"  {label:36s} n={len(used)}  max {np.nanmax(out[label]):8.2f}  [{time.time()-t0:.0f}s]",
          flush=True)

# Adult left ventricle is taken from tracks_fgfr4.npz.
d = np.load(f'{DERIVED}/tracks_fgfr4.npz', allow_pickle=True)
lab = [str(x) for x in d['labels']]
for mark, tr in [('H3K27ac', 'H3K27ac  left ventricle'), ('H3K4me1', 'H3K4me1  left ventricle')]:
    out[f'{mark}  left ventricle, adult'] = d['signal'][lab.index(tr)]
    meta.append(dict(label=f'{mark}  left ventricle, adult', experiment='see track_sources_human_locus.tsv',
                     n_used=5, accessions='as plotted in fgfr4_signal_tracks.svg'))

labels = list(out)
np.savez_compressed(f'{DERIVED}/tracks_human_lineage.npz',
                    signal=np.vstack([out[l] for l in labels]), labels=np.array(labels),
                    chrom=CHROM, start=START, end=END, nbins=NBINS)
pd.DataFrame(meta).to_csv(f'{DERIVED}/track_sources_human_lineage.tsv', sep='\t', index=False)
print(f"\nsaved tracks_human_lineage.npz with {len(labels)} rows", flush=True)

# Per-CpG methylation across the window.
M = pd.read_csv(f'{DERIVED}/methylation_differentiation.tsv', sep='\t')
PICKS = [('skeletal myoblast', M[M.label == 'skeletal myoblast'].iloc[0]),
         ('left ventricle, adult', M[M.experiment == 'ENCSR579AXB'].iloc[0]),
         ('mesoderm', M[M.label == 'mesoderm'].iloc[0])]
mout = {}
for name, row in PICKS:
    r = RemoteBigBed(encode_bb_url(row.file), session=S)
    pos, frac, cov = r.methylation(CHROM, START, END, min_cov=3)
    mout[f'{name}|pos'] = pos; mout[f'{name}|val'] = frac; mout[f'{name}|cov'] = cov
    print(f"  mCpG {name:26s} {len(pos)} CpG, median cov {np.median(cov):.0f}  "
          f"[{time.time()-t0:.0f}s]", flush=True)
np.savez_compressed(f'{DERIVED}/methylation_human_lineage.npz', **mout)
print(f"saved methylation_human_lineage.npz   total {time.time()-t0:.0f}s", flush=True)
