"""PTH1R and its ambient-RNA control genes in cardiomyocytes, per donor and condition.

Counts, per donor and dataset, the cardiomyocyte nuclei detecting each gene,
with the donor's median raw library size. The donor is the unit, so contrasts
can be made within a study. Control genes: RGS5, NOTCH3 (mural), DCN (stromal),
ALB (floor), RYR2 (ceiling).

Writes ``sc_cm_ambient_panel.tsv``. Appends to a ``.partial.tsv`` after each
condition and resumes from it. Uses the Census version and cardiomyocyte
pattern of fetch_11.
"""

import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, bootstrap

bootstrap()

import numpy as np, pandas as pd, cellxgene_census, time, gc

VER = "2025-11-08"
GENES = ["PTH1R", "RGS5", "NOTCH3", "DCN", "ALB", "RYR2"]
#: Four non-ischaemic cardiomyopathies and the non-failing reference, smallest first.
DIS = ["hypertrophic cardiomyopathy", "non-compaction cardiomyopathy",
       "arrhythmogenic right ventricular cardiomyopathy",
       "dilated cardiomyopathy", "normal"]
CMRE = r"cardiac muscle|cardiomyocyte|cardiac myocyte"

PART = DERIVED / "sc_cm_ambient_panel.partial.tsv"
OUT = DERIVED / "sc_cm_ambient_panel.tsv"

done = set()
if PART.is_file() and PART.stat().st_size:
    done = set(pd.read_csv(PART, sep="\t").disease.astype(str))
    print("resuming; already done:", sorted(done), flush=True)

t0 = time.time()
census = cellxgene_census.open_soma(census_version=VER)

for d in DIS:
    if d in done:
        continue
    safe = d.replace("'", "\\'")
    try:
        ad = cellxgene_census.get_anndata(
            census, "Homo sapiens", measurement_name="RNA",
            obs_value_filter=(f"tissue_general=='heart' and is_primary_data==True "
                              f"and disease=='{safe}'"),
            var_value_filter=f"feature_name in {GENES}",
            obs_column_names=["cell_type", "donor_id", "dataset_id", "raw_sum"])
    except Exception as e:
        print(f"  {d[:38]:40s} FAILED {type(e).__name__}: {str(e)[:120]}",
              flush=True)
        continue
    ad.var_names = ad.var.feature_name.astype(str).values
    keep = ad.obs.cell_type.astype(str).str.lower().str.contains(
        CMRE, regex=True, na=False).values
    X = ad.X.tocsc() if hasattr(ad.X, "tocsc") else ad.X
    base = pd.DataFrame({"donor": ad.obs.donor_id.astype(str).values[keep],
                         "dataset": ad.obs.dataset_id.astype(str).values[keep],
                         "raw_sum": np.asarray(ad.obs.raw_sum.values,
                                               float)[keep]})
    rows = []
    for g in GENES:
        if g not in list(ad.var_names):
            print(f"  {d[:38]:40s} {g} absent from var", flush=True)
            continue
        j = list(ad.var_names).index(g)
        col = (np.asarray(X[:, j].todense()).ravel() if hasattr(X, "todense")
               else np.asarray(X)[:, j].ravel())[keep]
        tmp = base.assign(v=col)
        for (dn, ds), gg in tmp.groupby(["donor", "dataset"], observed=True):
            rows.append(dict(disease=d, gene=g, donor=dn, dataset=ds,
                             n_cells=len(gg), n_pos=int((gg.v > 0).sum()),
                             pct_pos=100 * float((gg.v > 0).mean()),
                             median_raw_sum=float(np.median(gg.raw_sum))))
    pd.DataFrame(rows).to_csv(str(PART), sep="\t", index=False, mode="a",
                              header=not (PART.is_file() and PART.stat().st_size))
    print(f"  {d[:38]:40s} {int(keep.sum()):>8,} cardiomyocytes "
          f"({time.time() - t0:.0f}s)", flush=True)
    del ad, X, base; gc.collect()

A = pd.read_csv(PART, sep="\t")
A.to_csv(str(OUT), sep="\t", index=False)
print(f"\nsaved {OUT.name} {A.shape} ({time.time() - t0:.0f}s)", flush=True)

sel = A[A.n_cells >= 50]
print("\nmedian % of cardiomyocyte nuclei detecting each gene, per condition:")
print(sel.pivot_table(index="disease", columns="gene", values="pct_pos",
                      aggfunc="median")[GENES].round(3).to_string())
print("DONE")
