"""Detection rates of FGFR4, PTH1R and FGFR1 per cell class and disease, from CELLxGENE Census.

Uses Census 2025-11-08 heart primary data and conditions with at least MINCELLS
cells. Writes ``sc_condition_detection.tsv`` to ``DERIVED``.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, cellxgene_census, re, time, gc

VER = "2025-11-08"
GENES = ['FGFR4', 'PTH1R', 'FGFR1']
MINCELLS = 800
t0 = time.time()
census = cellxgene_census.open_soma(census_version=VER)
obs = census["census_data"]["homo_sapiens"].obs

tot = obs.read(value_filter="tissue_general=='heart' and is_primary_data==True",
               column_names=["disease"]).concat().to_pandas()
counts = tot.disease.value_counts()
DIS = [d for d, n in counts.items() if n >= MINCELLS]
print(f"total heart primary cells: {len(tot):,}; conditions with >= {MINCELLS}: {len(DIS)}", flush=True)
del tot; gc.collect()

CM = r'cardiac muscle|cardiomyocyte|cardiac myocyte'
MAP = [(r'^unknown$', None), (CM, 'Cardiomyocyte'), (r'fibroblast', 'Fibroblast'),
       (r'pericyte|smooth muscle|mural', 'Mural (pericyte, SMC)'),
       (r'endocardial', 'Endocardial'), (r'lymphatic', 'Lymphatic EC'),
       (r'endothelial', 'Endothelial'), (r'mesothelial|epicardial', 'Mesothelial / epicardial'),
       (r'adipocyte', 'Adipocyte'), (r'neuron|glial|schwann|neural', 'Neuronal / Schwann'),
       (r'myeloid|macrophage|monocyte|dendrit|mast|neutrophil|lymphocyte|^(t|b) cell|'
        r'natural killer|leukocyte|immune', 'Immune')]
def harm(ct):
    s = str(ct).lower()
    for pat, lab in MAP:
        if re.search(pat, s):
            return lab
    return None

rows = []
for d in DIS:
    safe = d.replace("'", "\\'")
    try:
        ad = cellxgene_census.get_anndata(
            census, "Homo sapiens", measurement_name="RNA",
            obs_value_filter=f"tissue_general=='heart' and is_primary_data==True and disease=='{safe}'",
            var_value_filter=f"feature_name in {GENES}",
            obs_column_names=["cell_type", "disease", "donor_id"])
    except Exception as e:
        print(f"  {d[:38]:40s} FAILED {type(e).__name__}", flush=True)
        continue
    ad.var_names = ad.var.feature_name.astype(str).values
    cls = ad.obs.cell_type.map(harm).values
    X = ad.X.tocsc() if hasattr(ad.X, 'tocsc') else ad.X
    for g in GENES:
        if g not in list(ad.var_names):
            continue
        j = list(ad.var_names).index(g)
        col = np.asarray(X[:, j].todense()).ravel() if hasattr(X, 'todense') else np.asarray(X[:, j]).ravel()
        tmp = pd.DataFrame({'cls': cls, 'v': col, 'donor': ad.obs.donor_id.values}).dropna(subset=['cls'])
        for c, grp in tmp.groupby('cls', observed=True):
            rows.append(dict(gene=g, cls=c, disease=d, n_cells=len(grp),
                             n_pos=int((grp.v > 0).sum()),
                             pct_pos=100 * (grp.v > 0).mean(),
                             mean_counts=float(grp.v.mean()),
                             n_donors=grp.donor.nunique()))
    print(f"  {d[:38]:40s} {ad.n_obs:>9,} cells  ({time.time()-t0:.0f}s)", flush=True)
    del ad, X; gc.collect()

R = pd.DataFrame(rows)
R.to_csv(str(DERIVED / 'sc_condition_detection.tsv'), sep='\t', index=False)
print(f"\nsaved sc_condition_detection.tsv {R.shape} ({time.time()-t0:.0f}s)", flush=True)
K = R[(R.gene.isin(['FGFR4', 'PTH1R'])) & (R.cls.isin(['Cardiomyocyte', 'Fibroblast'])) & (R.n_cells >= 1000)]
print(K.pivot_table(index='disease', columns=['gene', 'cls'], values='pct_pos').round(3).to_string())
print('DONE')
