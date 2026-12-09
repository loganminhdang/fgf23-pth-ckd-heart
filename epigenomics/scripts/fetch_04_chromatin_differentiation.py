"""H3K4me1 and H3K27ac at the FGFR4 enhancers across the differentiation axis.

Signal p-values are not comparable between experiments, so each element is
reported as its mean divided by the median over the 80 kb window in the same
experiment (column ``<element>__enr``). The raw element mean is kept alongside.
Writes ``chromatin_differentiation.tsv``.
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
WIN = ('chr5', 177_060_000, 177_140_000)
REGIONS = {
    'X5':  ('chr5', 177089080, 177089828),
    'E7':  ('chr5', 177094178, 177095382),
    'E8':  ('chr5', 177098065, 177099368),
    'E2':  ('chr5', 177071498, 177072269),
    'E15': ('chr5', 177113566, 177115240),
    'E16': ('chr5', 177116211, 177117879),
    'FGFR4 promoter': ('chr5', 177085915, 177087915),
    'NSD1 promoter':  ('chr5', 177133300, 177134300),
}

D = pd.read_csv(f'{DERIVED}/chromatin_differentiation_sources.tsv', sep='\t')
# The first listed experiment per stage and mark.
STAGE = {'H1': ('pluripotent (H1)', 0), 'mesodermal cell': ('mesoderm', 1),
         'cardiac muscle cell': ('cardiomyocyte, in vitro', 2),
         'heart': ('heart, embryonic', 3),
         'skeletal muscle myoblast': ('skeletal myoblast', 8),
         'myotube': ('skeletal myotube', 9)}

rows = []
t0 = time.time()
for _, r in D.iterrows():
    if r.term not in STAGE:
        continue
    label, order = STAGE[r.term]
    accs = str(r.files).split(',')[:3]
    vals = {k: [] for k in REGIONS}
    meds = []
    used = []
    for a in accs:
        try:
            bw = RemoteBigWig(encode_url(a), session=S)
            w = bw.values(*WIN, nbins=2000)
            meds.append(max(np.nanmedian(np.nan_to_num(w)), 1e-4))
            for nm, (c, s_, e_) in REGIONS.items():
                y = bw.values(c, s_, e_, nbins=max((e_ - s_) // 20, 10))
                vals[nm].append(float(np.nanmean(np.nan_to_num(y))))
            used.append(a)
        except Exception as ex:
            print(f"   {a} FAILED {type(ex).__name__}: {ex}", flush=True)
    if not used:
        continue
    med = float(np.mean(meds))
    rec = dict(stage=label, order=order, mark=r.target, term=r.term,
               experiment=r.exp, n_files=len(used), window_median=med,
               biosample=r.summary)
    for nm in REGIONS:
        m = float(np.mean(vals[nm]))
        rec[nm] = m
        rec[f'{nm}__enr'] = m / med
    rows.append(rec)
    print(f"  {label:24s} {str(r.target):9s} {r.exp}  n={len(used)}  "
          f"X5 {rec['X5']:7.2f}  E7 {rec['E7']:7.2f}  E8 {rec['E8']:7.2f}  "
          f"(window median {med:.3f})  [{time.time()-t0:.0f}s]", flush=True)

T = pd.DataFrame(rows).sort_values(['mark', 'order'])
T.to_csv(f'{DERIVED}/chromatin_differentiation.tsv', sep='\t', index=False)
print(f"\nsaved chromatin_differentiation.tsv  {T.shape}  in {time.time()-t0:.0f}s", flush=True)
