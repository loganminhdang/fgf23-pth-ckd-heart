# FGFR4 enhancer licensing in the heart

Regulatory-genomics analyses of the *FGFR4* and *PTH1R* loci: public chromatin,
methylation and expression data, and the scripts that draw the corresponding
figure panels. All inputs are public; no API key is needed.

## Requirements and running

Python with `requirements.txt`; optional extras are named below.

```bash
cd epigenomics
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

python run_all.py --figures        # rebuild every figure from committed tables
```

`--figures` uses the tables in `data/derived/`, needs no network and takes about
a minute. To re-derive the tables:

```bash
python run_all.py --fetch --figures                 # ENCODE and UCSC, ~20 min
python run_all.py --fetch --cohort --figures        # also the multiome cohort, ~14 GB
python run_all.py --fetch --single-cell --figures   # also CELLxGENE Census
```

`--cohort` needs `requirements-cohort.txt` and R with the `qs` package (for the
Paired-Tag RNA objects); `--single-cell` needs `requirements-singlecell.txt`.
Every accession a fetch step uses is written to `data/derived/track_sources_*.tsv`.
Figures are written to `figures/`.

## Figures and the paper

| Script | Paper figure |
|---|---|
| `figure_1_silence.py` | Fig. 1e; Supplementary Fig. 1g (Census detection across cardiac conditions) |
| `panels_fgfr4_locus.py` | Fig. 2a–c (the locus, methylation of the candidate elements, the zoom) |
| `figure_3_polycomb.py` | Fig. 2d (snATAC profiles); Fig. 4a–d (with `../paper_figures/figure_4.py`); Supplementary Fig. 3a,b (Polycomb domain) |
| `figure_2_licensing.py` | Fig. 3a (human developmental tracks) |
| `figure_fetal_e8_accessibility_vs_expression.py` | Fig. 3e, left (E8 accessibility against expression, fetal clusters) |
| `figure_fetal_e8_tracks.py` | Fig. 3d (fetal accessibility tracks) |
| `figure_fetal_e8_accessibility_vs_expression_by_donor.py` | Fig. 3e, right (the same relation within donors) |
| `figure_s4_patients.py` | Fig. 4e,f (with `../paper_figures/figure_4.py`); Supplementary Fig. 3c,d |
| `figure_proteomics_heart_surfaceome.py` | Fig. 1f (surface proteins of four heart cell types) |
| `figure_proteomics_cell_type_proteome.py` | Supplementary Fig. 1f (cell-type proteome) |
| `figure_pth1r_expression_ckd_lvh.py` | Fig. 5g; Supplementary Fig. 6c,d (PTH1R by renal function and hypertrophy) |
| `figure_s3_mouse.py` | Supplementary Fig. 2a (mouse locus) |

`../FIGURE_MAP.md` gives the full panel-by-panel map of the paper.

The remaining `figure_*.py` scripts draw full-size versions of individual
panels. `figure_transcriptomic.py` draws the Census dot plot and needs the
single-cell fetch first.

`docs/FIGURES.md` describes each panel. Each script carries a `# Methods:` block
above the code that saves its figure.

## What is where

| | |
|---|---|
| `fgfr4lic/` | shared library |
| `scripts/fetch_*.py` | pull data from ENCODE, UCSC, CELLxGENE Census and Zenodo |
| `scripts/analyse_*.py` | analyses that feed several figures |
| `scripts/figure_*.py` | one script per figure |
| `config/` | element coordinates and annotations, and the enhancer–gene link table (see `config/README.md`) |
| `data/derived/` | tables written by the fetch scripts, committed |
| `data/raw/` | bulk downloads (not committed) |
| `figures/` | output (not committed) |

### The fetal-atlas and proteomics tables

Seven tables in `data/derived/` come from other resources. Two scripts write
them; they are run directly, not through `run_all.py --fetch`:

```bash
pip install -r requirements-fetal.txt
python scripts/fetch_30_fetal_atlas.py     # about 26 GB of downloads, 16 GB kept in data/raw/hdma
python scripts/fetch_31_proteomics.py      # a few MB
```

| Script | Tables | Source |
|---|---|---|
| `fetch_30_fetal_atlas.py` | `hdma_FGFR4_E8_accessibility_vs_expression.tsv`, `hdma_FGFR4_E8_by_cluster_donor.tsv`, `T1_cluster_scale.tsv`, `T1_fgfr4_locus_signal_25bp.tsv`, `T1_genes_refseq_select.tsv` | Human Development Multiome Atlas (Liu, Jessa et al., *Nature* 2026, doi 10.1038/s41586-026-10326-9): track hub and Zenodo records 15014659, 15014535 and 17427146; RefSeq Select gene models from UCSC |
| `fetch_31_proteomics.py` | `cellsurfer_FGFR_KL_PTH1R_matrix.tsv`, `dvp_FGFR_KL_PTH1R_by_cell_type.tsv` | CellSurfer surfaceome of primary human heart cell types (supplementary tables of PMC10030153); Human Protein Atlas Deep Visual Proteomics cell-type atlas |

`docs/DERIVED_TABLES_fetal_atlas_proteomics.md` gives every source URL and each
processing step.

### The library

| module | purpose |
|---|---|
| `bigwig.py` | reads an interval from a remote bigWig by HTTP range requests (ENCODE serves bigWigs behind S3 redirects) |
| `bigbed.py` | the same for bigBed, including the bedMethyl reader for methylation values |
| `encode.py` | ENCODE portal search and the rules for choosing a file within an experiment |
| `ucsc.py` | UCSC REST API: the Loyfer sorted-cell methylation atlas and gene models |
| `loci.py` | windows, gene anchors, element definitions and controls |
| `locus.py`, `trackplot.py` | shared drawing of signal, methylation, link, domain and gene-model rows |
| `figstyle.py` | figure style |
| `cohort.py` | the multiomic cohort (Xie et al., Zenodo 15232790): files used, fetching and verification, and the LV-geometry derivation |
| `paths.py` | repository-relative paths; nothing is written outside `epigenomics/` |

## Two design choices

**Element selection.** Four criteria — ENCODE candidate cis-regulatory element
with an enhancer-like signature, left-ventricle DNase accessibility in at least
five biosamples, H3K4me1 at or above 1.0, and an scE2G or ENCODE-rE2G link to the
gene — use neither methylation nor H3K27ac, which are measured afterwards on the
selected set (`scripts/analyse_element_criteria.py`).

**Methylation.** Every value comes from a bedMethyl record with an explicit read
count; CpGs below three reads are dropped rather than counted as zero; every
methylome is checked against a gene-desert control (`fgfr4lic/bigbed.py`).
ENCODE's rendered WGBS bigWigs are not used.

## The multiomic cohort

Three figures use the single-cell multiomic study of 36 adult human hearts by
Xie et al. (Science 2026; Zenodo 15232790):

- accessibility comes from the deposited snATAC peak-by-cell matrices (300-bp
  peaks);
- histone marks come from the Paired-Tag objects, counted in the deposited
  15-kb bins;
- transcripts come from the Paired-Tag RNA (131,297 nuclei);
- eGFR comes from the study's clinical table, for the heart-failure patients in
  whom it was recorded.

Per-donor accessibility is divided by that donor's signal across all 32
measured peaks, to remove sequencing depth. Per-donor bootstrap intervals are in
`data/derived/cohort_atac_by_donor.tsv`.

## Data sources

| source | used for |
|---|---|
| ENCODE (GRCh38, mm10) | signal tracks, WGBS bedMethyl, mouse RNA-seq quantifications |
| UCSC Genome Browser REST API | Loyfer et al. 2023 sorted-cell methylation atlas; MANE and RefSeq gene models |
| CZ CELLxGENE Census 2025-11-08 | single-cell detection across cardiac conditions |
| Zenodo 15232790 | the multiomic cohort: snATAC, Paired-Tag RNA and histone, clinical metadata |
| ENCODE cCRE registry, scE2G, ENCODE-rE2G | element classes and enhancer–gene links, in `config/` |

Published features drawn on the figures, with their coordinates:

- Loyfer N et al., *Nature* 613:355–364 (2023), doi:10.1038/s41586-022-05580-6
- Sen S et al., *Epigenetics* (2025), doi:10.1080/15592294.2025.2508251
- Cao L et al., *Cancer Res* 70:6497–6508 (2010), doi:10.1158/0008-5472.CAN-10-0582
- Lagha M et al., *Genes Dev* 22:1828–1837 (2008), PMID 18593883

## Reproducibility notes

- Coordinates are GRCh38 (human) and mm10 (mouse); conversion from a published
  hg19 coordinate is stated where it is used.
- Mouse orthologues are placed by offset from the gene's own transcription start site.
- The skeletal-muscle DMR extents of Sen et al. are taken from their Figure 6d
  (accurate to about ±50 bp) and are marked as such in `figure_lineage_locus.py`.
- The derived tables in `data/derived/` are committed because ENCODE accessions
  and Census versions change; with `track_sources_*.tsv` they allow any figure
  to be rebuilt and any re-fetch compared.

## Licence

MIT (see `LICENSE` at the repository root). Retrieved data remain under the
terms of their sources.
