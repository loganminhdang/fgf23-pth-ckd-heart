# Mouse left-ventricular single-nucleus analysis

`mouse_fgf_receptors_PMID40651984.py` quantifies FGF-receptor, Klotho-family
and PTH-receptor transcripts in mouse ventricular cardiomyocytes and compares
them with an empirical contamination floor (Fig. 1g and Supplementary Fig. 1h).

## Data

Li Y. et al. Single-nucleus profiling of the left ventricle of the mouse heart
after chronic stress. *Sci. Data* (2025), PMID 40651984,
doi:10.1038/s41597-025-05556-x. Eight mice: four controls and four after chronic
stress, about 75,000 left-ventricular nuclei.

Download both figshare records into one folder:

| Record | Contents | Used for |
|---|---|---|
| figshare 28784090 | Cell Ranger filtered matrices (mm10), one per mouse | all analyses |
| figshare 28847951 | the authors' results, including their cell-type labels for a 3,068-nucleus subset | annotation check |

```
<root>/
  28784090/Processed data/*_filtered_feature_bc_matrix.h5
  28847951/Result/5.Trajectories/sample_aggr/sample_aggr_partial.csv
```

## Running it

```bash
pip install -r requirements.txt
python mouse_fgf_receptors_PMID40651984.py --root <root> --outdir <outdir> \
    --human-donor-csv ../outputs/single_cell/tables/vcm_donor_detection.csv
```

`--figures-only` redraws the figures from `<outdir>/figure_data.h5ad` and
`<outdir>/tables/` without re-running the analysis.

## Pipeline

1. Quality control per mouse: outliers beyond five median absolute deviations
   in log total counts, log genes and top-20-gene share; mitochondrial share
   above three MADs or above 5%; fewer than 200 genes.
2. Doublets removed per mouse with Scrublet.
3. Normalisation (CP10k, log1p), batch-aware highly variable genes, PCA,
   Harmony by mouse, neighbours, Leiden clustering and UMAP.
4. Clusters annotated by marker scores and checked against the authors' labels.
5. Detection (percentage of nuclei with at least one UMI) computed on raw counts
   per cell type and per mouse. Transcripts that cardiomyocytes do not express
   (other lineages' markers and *Alb*) define the contamination floor.
6. Control against chronic stress: exact two-sided Mann–Whitney test, four
   mice per group.

## Outputs (`<outdir>/tables/`)

| File | Content |
|---|---|
| `qc_summary.csv` | nuclei kept and removed per mouse at each step |
| `cluster_annotation.csv` | marker scores and labels per cluster |
| `author_label_agreement.csv` | agreement with the published labels |
| `detection_by_celltype.csv`, `detection_by_mouse_celltype.csv` | detection by cell type, pooled and per mouse |
| `cm_detection_by_depth.csv` | cardiomyocyte detection by UMI-depth quintile |
| `cm_con_vs_cs.csv` | control against chronic stress |
| `cross_species_cardiomyocytes.csv` | mouse against human (HeartMap) detection |

Figures are written to `<outdir>/figures/` as PDF and PNG.
