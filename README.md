# FGF23, FGFR4 and parathyroid hormone in the heart in chronic kidney disease

Analysis code for the manuscript "Epigenomic restriction of the drug target
FGFR4 in human heart muscle". It produces every table and figure panel of the
manuscript and its Supplementary Information from:

- a prospective cohort of 200 adults with non-dialysis chronic kidney disease
  (523 echocardiograms);
- an integrated single-nucleus atlas of 209 human hearts;
- a multiomic study of 36 human hearts;
- single-nucleus RNA-seq of mouse left ventricle;
- chromatin, DNA methylation and expression data for the *FGFR4* locus across
  cardiac and skeletal-muscle lineages in human and mouse.

## Repository map

| Folder | What it contains | Paper |
|---|---|---|
| `code/` | Statistical analyses of the clinical cohort, one script per group of results | Table 1; Fig. 5a–e; Supplementary Figs 4, 5; Supplementary Tables 7–10 |
| `figures/` | Clinical-cohort and atlas figure panels, and their source data | Fig. 5a–d; Supplementary Figs 1a–e, 4, 5 |
| `single_cell/` | The human heart single-nucleus atlas (HeartMap, SCP3689) | Fig. 1a,b; Supplementary Fig. 1a–e; Supplementary Table 1 |
| `epigenomics/` | Regulatory genomics of the *FGFR4* and *PTH1R* loci, the multiomic cohort, the fetal atlas and the proteomic resources | Figs 1c–f, 2, 3, 4, 5g; Supplementary Figs 1f,g, 2a, 3, 6c,d; Supplementary Tables 2–6 and 11 |
| `mouse_snrnaseq/` | Mouse left-ventricular single-nucleus analysis | Fig. 1g; Supplementary Fig. 1h |
| `paper_figures/` | Panels drawn outside the folders above, and Figures 4 and 5 drawn whole | Figs 1a–d,g, 3b,c, 4, 5; Supplementary Figs 2, 3, 6a,b |
| `paper_tables/` | Assembly of the Supplementary Tables workbook from the result tables | Supplementary Tables 2–6 and 11 (the workbook) |
| `outputs/` | Summary results of the cohort and atlas analyses (estimates, intervals, counts); `outputs/tables/` holds each table as printed | |
| `figure_source_data/` | Values plotted in the clinical figures | |
| `data/` | Data dictionary of the clinical dataset (`data/README.md`); the data themselves are not public | |

`epigenomics/`, `mouse_snrnaseq/` and `paper_figures/` each have a README.
`FIGURE_MAP.md` lists the script that draws each figure panel.

## How to run

Python 3.13 (3.12 or later works). Each part has its own requirements file.

**Clinical cohort.** Needs the study data in `data/` (available on request; see
below).

```bash
pip install -r requirements.txt
bash run_all.sh            # all analyses, printed tables, clinical figures; about a minute
```

Each script stops with an error if a key result differs from the value in the
manuscript (the `REPORTED_` constants at its top).

**Human heart atlas.**

```bash
pip install -r requirements-single-cell.txt
bash single_cell/run_single_cell.sh data/HeartMap_V1.0.h5ad
```

The first run reads the atlas (about 44 GB) and caches the analysed genes in
`data/heartmap_cache/`; later runs use the cache.

**Regulatory genomics and the multiomic cohort.** Public data only.

```bash
cd epigenomics
pip install -r requirements.txt
python run_all.py --figures        # every figure from the committed tables, offline, about a minute
python run_all.py --fetch --figures    # re-derive the tables from ENCODE and UCSC
```

**Mouse single-nucleus analysis.** See `mouse_snrnaseq/README.md`.

**Figure assembly.** See `paper_figures/README.md`.

## Where each result comes from

| Result | Script | Output |
|---|---|---|
| Table 1 | `code/08_descriptives.py` | `outputs/tables/table_1.csv` |
| Every figure panel | see `FIGURE_MAP.md` | |
| Supplementary Table 7A | data preparation (lists individual participants; not public) | |
| Supplementary Table 7B | `code/08_descriptives.py` (lists individual participants; not included) | |
| Supplementary Table 7C | `code/03_make_table_s1c.py` | `outputs/tables/table_s1c.csv` |
| Supplementary Table 8A | `code/12_fgf23_assay_validity.py` | `outputs/tables/table_s4_fgf23_assay_validity.csv` |
| Supplementary Table 8B | `code/07_assay_batches_and_quantification.py`, `code/13_fgf23_measurement_error.py` | `outputs/tables/table_s2.csv`, `outputs/13_fgf23_measurement_error.csv` |
| Supplementary Table 9A–D | `code/04_marker_comparison.py` | `outputs/tables/table_s3a.csv` to `table_s3d.csv` |
| Supplementary Table 10A | `code/09_pth_anatomy_and_robustness.py` | `outputs/tables/table_s4d.csv`, `outputs/09_kidney_function.csv` |
| Supplementary Table 10B | `code/06_diastolic_analyses.py` | `outputs/tables/table_s4c.csv` |
| Supplementary Table 10C | `code/05_spline_and_contrasts.py` | `outputs/tables/table_s4e.csv` |
| PTH and LV dimensions per tenfold PTH (not tabulated in the paper) | `code/09_pth_anatomy_and_robustness.py` | `outputs/tables/table_s4a.csv`, `table_s4b.csv` |
| Supplementary Table 1A | `single_cell/03_analyse.py` | `outputs/single_cell/tables/` |
| Supplementary Tables 1B, 1C | `single_cell/05_pth1r_and_donors.py` | `outputs/single_cell/tables/vcm_donor_summary.csv`, `celltype_detection.csv`, `vcm_chaffin_by_disease.csv` |
| Supplementary Tables 2–6 and 11 | `epigenomics/scripts/`, assembled by `paper_tables/` | `epigenomics/data/derived/`, `paper_tables/si_tables/` |

Files in `outputs/tables/` and the tables they hold:

| File | Table |
|---|---|
| `table_1.csv` | Table 1 |
| `table_s1b.csv` | Supplementary Table 7B (lists participants; not included) |
| `table_s1c.csv` | Supplementary Table 7C |
| `table_s2.csv` | Supplementary Table 8B |
| `table_s3a.csv` to `table_s3d.csv` | Supplementary Table 9A to 9D |
| `table_s4_fgf23_assay_validity.csv` | Supplementary Table 8A |
| `table_s4d.csv` | Supplementary Table 10A |
| `table_s4c.csv` | Supplementary Table 10B |
| `table_s4e.csv` | Supplementary Table 10C |
| `table_s4a.csv`, `table_s4b.csv` | not tabulated in the paper |

## Clinical analysis scripts (`code/`)

| Script | What it does |
|---|---|
| `prep.py` | Reads the dataset, applies echocardiographic quality control, derives LVH and LV geometry |
| `01_primary_models.py` | Primary PTH and FGF23 models; associations at each visit; within- and between-patient components |
| `03_make_table_s1c.py` | Characteristics at each study visit |
| `04_marker_comparison.py` | Each mineral-metabolism marker against LV mass and LV dimensions; PTH against FGF23 |
| `05_spline_and_contrasts.py` | Shape of the PTH–LV mass association; PTH relative to the upper reference limit |
| `06_diastolic_analyses.py` | Diastolic function |
| `07_assay_batches_and_quantification.py` | FGF23 assay batches and limits of quantification |
| `08_descriptives.py` | Baseline characteristics; LVH at baseline; LV mass index over follow-up |
| `09_pth_anatomy_and_robustness.py` | PTH and LV dimensions; robustness of the PTH association; effect modification by kidney function |
| `10_lv_mass_decomposition.py` | Contributions of wall thickness and cavity size to the LV mass associations |
| `11_publication_tables.py` | Every table as printed, rounded from the unrounded results in `outputs/unrounded/` |
| `12_fgf23_assay_validity.py` | Relation of measured FGF23 to eGFR, phosphate and PTH across all visits |
| `13_fgf23_measurement_error.py` | Reliability of a single FGF23 measurement and the FGF23–LV mass estimate corrected for random measurement error (cluster bootstrap, 2,000 resamples) |

Each echocardiogram is one observation. LV measures are related to each marker
by linear regression adjusted for age, sex, body-mass index, systolic and
diastolic blood pressure, heart rate and eGFR, with standard errors clustered
by participant. PTH and FGF23 are analysed on the log10 scale.

## Atlas scripts (`single_cell/`)

| Script | What it does |
|---|---|
| `run_single_cell.sh` | Runs the steps below in order |
| `01_inspect.py` | Lists the structure of the atlas file |
| `02_extract.py` | Saves the analysed genes and the nucleus annotations in a small cache |
| `03_analyse.py` | Detection and mean expression by cell type, study, chemistry, region and disease state |
| `04_check_table_s5.py` | Checks the detection table and the values in the text against `reference/` |
| `05_pth1r_and_donors.py` | PTH1R beside the FGF-receptor genes, and detection in each donor |
| `atlas_io.py` | Reading the atlas and the cache |

## Data availability

Participant-level clinical data are not public, under the terms of the ethics
approval and participant consent. The pseudonymised analysis dataset is
available from the corresponding author on reasonable request, subject to
approval by the Institutional Review Board of Vinmec Times City International
Hospital and a data use agreement. `data/README.md` describes every file and
column the code expects.

All other data are public:

| Dataset | Accession |
|---|---|
| Integrated human heart single-nucleus atlas (Datar et al., *Nat. Cardiovasc. Res.* 2026) | Single Cell Portal SCP3689 |
| Multiomic study of 36 human hearts (Xie et al., *Science* 2026) | Zenodo 15232790 |
| Mouse left-ventricular single-nucleus RNA-seq (Li et al., *Sci. Data* 2025) | figshare 28784090 and 28847951 |
| Chromatin, DNase, WGBS and RNA-seq | ENCODE portal (accessions in `epigenomics/data/derived/track_sources_*.tsv`) |
| Sorted-cell methylation atlas (Loyfer et al., *Nature* 2023) | UCSC Genome Browser |
| Single-cell expression across cardiac conditions | CZ CELLxGENE Census, release 2025-11-08 |

## Software

Package versions are pinned in the requirements files. Results were produced
with Python 3.13.

## Citation

[To be added on publication.]

## Licence

MIT (see `LICENSE`).
