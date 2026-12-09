# How the fetal-atlas and proteomics tables are derived

Scripts: `fetch_30_fetal_atlas.py` (tables 1-5), `fetch_31_proteomics.py` (tables 6-7).
Third-party packages: see `requirements-fetal.txt` (pyBigWig, scipy, openpyxl, beyond numpy and pandas).

## Sources

Human Development Multiome Atlas (Liu, Jessa et al., Nature 2026, doi 10.1038/s41586-026-10326-9)
- Track hub: https://human-dev-multiome-atlas.s3.amazonaws.com/tracks/HDMA_trackhub.json (per-cluster files; entries with organ "global" dropped). Used: `signal_pval` bigWigs of the Muscle (22) and Heart (16) clusters, `peaks` (narrowPeak) and `abc_loops` (ABC threshold 0.013 longrange) of all 189 clusters.
- Zenodo records, queried at https://zenodo.org/api/records/<id>, file URLs taken from the record's `links.self`: 15014659 (fetal muscle: per-sample features, barcodes, matrix.mtx, fragments + .tbi), 15014535 (fetal heart, same), 17427146 (file `per_cell_meta.csv`, https://zenodo.org/api/records/17427146/files/per_cell_meta.csv/content: columns cb, Cluster, organ_code).
- UCSC genome browser API (RefSeq Select, hg38): https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqSelect;chrom=chr5;start=177070000;end=177125000
CellSurfer (Berg Luecke et al., Nat Cardiovasc Res 2023, PMC10030153)
- https://pmc-oa-opendata.s3.amazonaws.com/PMC10030153.1/NIHMS1874059-supplement-Supplemental_Tables.xlsx
Human Protein Atlas Deep Visual Proteomics
- https://www.proteinatlas.org/download/tsv/dvp_cell_type.tsv.zip (contains dvp_cell_type.tsv)

## Layout under `data/raw/` made by the scripts

`hdma/HDMA_trackhub.json`, `hdma/ucsc_ncbiRefSeqSelect_chr5_177070000_177125000.json`, `hdma/tracks/` (bigWigs, peaks, ABC), `hdma/rna/` (Zenodo record JSON `muscle.json`, `heart.json`, `per_cell_meta.csv`, and per sample `.features.tsv.gz`, `.barcodes.tsv.gz`, `.targets.tsv`, `.totals.tsv`, `.info.json`), `hdma/fragwin/` (per sample `.tbi` and `.chr5win.tsv`), `cellsurfer/`, `dvp/cell_type.zip` and `dvp/cell_type/`.

## Table 1. `hdma_FGFR4_E8_accessibility_vs_expression.tsv` (38 rows x 32 columns)
1. Hub entries for `signal_pval` of Muscle/Heart clusters (hub order); for each bigWig, max and mean over chr5 promoter 177,086,414-177,087,414, E7 177,094,178-177,095,382, E8 177,098,065-177,099,368, E16 177,116,211-177,117,879 (missing = 0.0).
2. Local background: 2000 1-kb mean bins over chr5:176,100,000-178,100,000; median (`bg_median_1kb`), 99th percentile (`bg_p99_1kb`); `E8_mean_pctile_in_2Mb` = share of bins below E8 mean x 100.
3. narrowPeak files of all clusters: number of peaks overlapping E7 and E8 (`E7_peak`, `E8_peak`). ABC files of all clusters: loops with an anchor overlapping E8; `ABC_E8_FGFR4` = best score of loops whose first anchor starts at the FGFR4 TSS (177,086,871), empty if none.
4. Ratios `E8_over_p99` = E8_max/bg_p99, `E8_over_prom`, `E7_over_prom`, `E16_over_prom` (element max / promoter max); `group` from the cluster name (myogenic progenitor, myoblast, myocyte, CM, fibroblast, smooth muscle or pericyte, else Other).
5. RNA: each sample's matrix.mtx is streamed once; rows of 20 genes (first feature of each name) and per-cell total UMI are kept; cells joined to `per_cell_meta.csv` by sample and barcode (organ_code MU or HT). Per cluster: `n_cells`, `frac_detected` and `pseudobulk_cp10k` = sum counts / sum totals x 1e4, for FGFR4 and FGFR1.
6. Donor shares: per cluster x sample cell counts; `top_donor_share` = largest sample's cells / all cells; `n_donors_50cells` = samples with >= 50 cells. Joined on cluster id (HT_c0 -> HT_0). `<element>_rel` = element max / bg_p99_1kb.

## Table 2. `hdma_FGFR4_E8_by_cluster_donor.tsv` (249 rows x 14 columns)
1. For each of the 16 fragment files (records 15014659, 15014535), read the `.tbi`, fetch the byte range that covers chr5:176.1-178.1 Mb by HTTP range request, decompress the BGZF blocks, keep fragments overlapping the window (`.chr5win.tsv`).
2. Assign fragments to clusters by barcode via `per_cell_meta.csv`; count fragments in the window and overlapping E8, promoter (177,085,915-177,087,915), E7, E16 per sample x cluster.
3. FGFR4 UMIs and total UMIs per sample x cluster from the reduced RNA files of table 1 step 5; `cpm` = FGFR4 UMI / total UMI x 1e6; `<element>_frac` = element fragments / window fragments x 1000.

## Tables 3-5
3. `T1_cluster_scale.tsv` (38 rows): for each of Muscle_c0-21, Heart_c0-15 bigWig, 99th percentile of 2000 1-kb mean bins over chr5:176.1-178.1 Mb, written with 6 decimals; cluster label from the hub.
4. `T1_fgfr4_locus_signal_25bp.tsv` (2,200 bins x 38 clusters): mean signal in 25-bp bins over chr5:177,070,000-177,125,000 (missing = 0), rounded to 4 decimals.
5. `T1_genes_refseq_select.tsv` (18 rows): one row per exon of each RefSeq Select transcript returned by the UCSC API for the same window (gene, transcript, strand, tx/cds start and end, exon start and end).

## Table 6. `cellsurfer_FGFR_KL_PTH1R_matrix.tsv` (18 rows)
1. Sheet 1 (Supplementary Table 1) of the CellSurfer workbook, header row 3, first six columns: accession, four 0/1 cell-type columns (cardiomyocytes, cardiac fibroblasts, endothelial cells, smooth muscle cells), gene.
2. Left-join of the 18 chosen (block, gene) rows; `in_table` = gene found; missing = 0.

## Table 7. `dvp_FGFR_KL_PTH1R_by_cell_type.tsv` (324 rows)
1. Unzip `dvp_cell_type.tsv`; columns renamed ens, gene, cell_type, intensity.
2. `pct` per cell type = (average rank of the intensity, NaN counted as 0 and ranked below all) minus number of NaN, divided by the number of quantified proteins, x 100 (scipy rankdata).
3. Keep rows of FGFR1-4, FGFRL1, KL, KLB, PTH1R, VDR, CASR, SLC20A1, SLC20A2 (12 genes x 27 cell types).

## Reproducibility

Intermediate tables are written to TSV and read back before they are joined
(`via_tsv()` in `fetch_30_fetal_atlas.py`), which fixes the decimal
representation; without it twelve columns of the first table differ from the
committed values in the fifteenth significant digit.

## Size and time from scratch (estimate)

Downloads: signal bigWigs 15.1 GB, peaks and ABC 0.5 GB, RNA matrices 10.1 GB (streamed, not stored), features and barcodes 0.04 GB, cell metadata 0.04 GB, fragment tabix indexes 0.02 GB, fragment-window range requests about 0.1 GB, proteomics 0.03 GB: about 26 GB in total, of which about 16 GB is kept on disk. Time is network-bound: streaming the 16 RNA matrices took 27 min; expect 30-45 min for the matrices plus the bigWig downloads.
