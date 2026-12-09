"""Subsample normal human heart cells from CELLxGENE Census, with the scVI embedding.

Uses Census 2025-11-08, primary data with disease "normal", at most 5,000 cells
per harmonised class (seed 0). Writes ``heart_single_cell.h5ad`` to ``DERIVED``.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import CONFIG, DERIVED, FIGURES, bootstrap

bootstrap()

import numpy as np, pandas as pd, cellxgene_census, time, re

VER = "2025-11-08"
GENES = ['FGFR4', 'PTH1R', 'FGFR1', 'KL', 'KLB',
         'TNNT2', 'MYH7', 'NPPA', 'DCN', 'PDGFRA', 'PECAM1', 'VWF',
         'RGS5', 'MYH11', 'PTPRC', 'MSLN', 'PLIN1', 'NRXN1', 'NPR3', 'PROX1']
CAP = 5000          # cells per harmonised class
t0 = time.time()

census = cellxgene_census.open_soma(census_version=VER)
obs = census["census_data"]["homo_sapiens"].obs
df = obs.read(value_filter=("tissue_general=='heart' and is_primary_data==True and "
                            "disease=='normal'"),
              column_names=["soma_joinid", "cell_type", "assay", "donor_id",
                            "suspension_type", "development_stage"]).concat().to_pandas()
print(f"heart normal primary cells: {len(df):,}  ({time.time()-t0:.0f}s)", flush=True)

CM = r'cardiac muscle|cardiomyocyte|cardiac myocyte'
MAP = [
    (r'^unknown$',                         None),
    (CM,                                   'Cardiomyocyte'),
    (r'fibroblast',                        'Fibroblast'),
    (r'pericyte|smooth muscle|mural',      'Mural (pericyte, SMC)'),
    (r'endocardial',                       'Endocardial'),
    (r'lymphatic',                         'Lymphatic EC'),
    (r'endothelial',                       'Endothelial'),
    (r'mesothelial|epicardial',            'Mesothelial / epicardial'),
    (r'adipocyte',                         'Adipocyte'),
    (r'neuron|glial|schwann|neural',       'Neuronal / Schwann'),
    (r'myeloid|macrophage|monocyte|dendrit|mast|neutrophil|lymphocyte|'
     r'^(t|b) cell|natural killer|leukocyte|immune',  'Immune'),
]
def harm(ct):
    s = str(ct).lower()
    for pat, lab in MAP:
        if re.search(pat, s):
            return lab
    return None
df['cls'] = df.cell_type.map(harm)
df = df[df.cls.notna()].copy()
print("\nharmonised classes:"); print(df.cls.value_counts().to_string(), flush=True)

rng = np.random.default_rng(0)
keep = []
for c, g in df.groupby('cls'):
    keep.append(g.sample(min(len(g), CAP), random_state=0))
S = pd.concat(keep).sort_values('soma_joinid')
print(f"\nsubsample: {len(S):,} cells across {S.cls.nunique()} classes  ({time.time()-t0:.0f}s)", flush=True)

ad = cellxgene_census.get_anndata(
    census, "Homo sapiens", measurement_name="RNA",
    obs_coords=S.soma_joinid.values.tolist(),
    var_value_filter=f"feature_name in {GENES}",
    obs_embeddings=["scvi"])
print(f"anndata: {ad.shape}  embedding {ad.obsm['scvi'].shape}  ({time.time()-t0:.0f}s)", flush=True)

ad.obs = ad.obs.merge(S[['soma_joinid', 'cls']], on='soma_joinid', how='left')
ad.var_names = ad.var.feature_name.astype(str).values
ad.obs_names = ad.obs.soma_joinid.astype(str).values
ad.write_h5ad(f'{DERIVED}/heart_single_cell.h5ad')
print("saved heart_single_cell.h5ad", flush=True)
print(ad.obs.cls.value_counts().to_string())
print(f"genes retrieved: {list(ad.var_names)}")
print(f"DONE {time.time()-t0:.0f}s")
