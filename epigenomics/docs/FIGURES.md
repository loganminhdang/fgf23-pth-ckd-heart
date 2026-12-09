# Panels

Figure numbers are those of the manuscript. `../../FIGURE_MAP.md` lists the script behind every panel.

Each panel is drawn by the named script from the tables in `data/derived/`.

## Fig. 1

Panels 1a, 1b, 1d and 1g are drawn outside this sub-project; see `../../FIGURE_MAP.md`.

- **1c** `../paper_figures/new_panels.py` (`fig_1c`). Receptor detection by cell type in the Paired-Tag transcriptome of the multiomic cohort (Xie et al.; 131,297 nuclei, 12 cardiac cell types).
- **1e** `figure_1_silence.py` (a); also Supplementary Fig. 1g. Census detection of FGFR4, PTH1R and FGFR1 in cardiomyocytes, fibroblasts and mural cells across 11 conditions (2.94 million cells).
- **1f** `figure_proteomics_heart_surfaceome.py` (the cell-type proteome, `figure_proteomics_cell_type_proteome.py`, is Supplementary Fig. 1f): receptor proteins (FGFR1-4, FGFRL1, KL, KLB, PTH1R, VDR, CASR, SLC20A1, SLC20A2) in the CellSurfer surfaceome of four primary heart cell types and in the Human Protein Atlas Deep Visual Proteomics cell-type atlas.

## Fig. 2

- **2a, 2c** `panels_fgfr4_locus.py` (`fig_2a`, `fig_2c`). The *FGFR4* locus in adult left ventricle (chr5:177,060,000–177,140,000; 2a) and its gene body (2c): ENCODE signal tracks; per-CpG methylation in sorted cardiomyocytes, heart fibroblasts and smooth muscle; ENCODE-rE2G links and heart Hi-C loops (2a). Bands mark X5, E7, E8.
- **2b** `panels_fgfr4_locus.py` (`fig_2b`). Mean methylation of X5, E7, E8 and the *FGFR4* promoter island in four sorted cell types.
- **2d** `figure_3_polycomb.py` (a). snATAC peak profiles across the *FGFR4* gene body in 12 cell types, with transcript detection beside each row.

## Fig. 3

Panel 3b is drawn outside this sub-project; see `../../FIGURE_MAP.md`.

- **3a** `figure_2_licensing.py` (d). H3K27ac on one shared scale in pluripotent cells, in vitro cardiomyocytes, adult LV, skeletal myoblasts and myotubes, with per-CpG methylation in bulk LV, bulk myoblast and sorted cardiomyocytes, and published validation lanes (Sen 2025; Cao 2010; Lagha 2008).
- **3c** `../paper_figures/new_panels.py` (`fig_3e`): *FGFR4* expression (TPM) in the five human populations of Fig. 3b, from `human_developmental_expression.tsv`.
- **3d** `figure_fetal_e8_tracks.py`: accessibility tracks across *FGFR4* in the same clusters, each scaled to its own local background.
- **3e, left** `figure_fetal_e8_accessibility_vs_expression.py`: E8 accessibility against FGFR4 expression across 28 fetal cell clusters of the Human Development Multiome Atlas (clusters with one donor contributing 90% or more of the cells excluded); Spearman correlation.
- **3e, right** `figure_fetal_e8_accessibility_vs_expression_by_donor.py`: the same relation within each of 14 donors; Wilcoxon signed-rank test of the per-donor correlations.

## Fig. 4

Drawn by `../paper_figures/figure_4.py`, using the drawing code of `figure_3_polycomb.py` and `figure_s4_patients.py`.

- **4a** `figure_3_polycomb.py`. Per-donor H3K27ac and H3K27me3 at *FGFR4* and *MYH7* in fibroblasts, smooth muscle cells and ventricular cardiomyocytes.
- **4b** `figure_3_polycomb.py`. Heart failure against non-failing in ventricular cardiomyocytes: log fold change and adjusted P for KL, PTH1R and FGFR4.
- **4c** `figure_3_polycomb.py`. FGFR4 transcript-positive nuclei by eGFR band (non-failing, ≥ 60, 45–59, < 45), with a 95% Wilson upper bound for the lowest band.
- **4d** `figure_3_polycomb.py`. E7 + E8 accessibility by band, normalised to each donor's 32 peaks and the non-failing median; Kruskal–Wallis test.
- **4e, 4f** `figure_s4_patients.py`. The three donors with eGFR < 60 ml/min/1.73 m² and LV mass index above the sex-specific threshold (DTX087, DTX093, DTX060; all eccentric): cardiomyocyte FGFR4 and PTH1R detection.

## Fig. 5

Panels 5a–5f are drawn outside this sub-project; see `../../FIGURE_MAP.md`.

- **5g** `figure_pth1r_expression_ckd_lvh.py` (panel a; panels b and c are Supplementary Fig. 6c, d): percentage of ventricular-cardiomyocyte nuclei with a *PTH1R* transcript, per donor, for non-failing hearts and failing hearts with eGFR >= 60 or < 60. Tests: Mann-Whitney on donors; among the 15 failing hearts with an echocardiogram, groups by eGFR < 60 and LVH, a quasi-binomial model with both factors, and a rank correlation with the number of factors. FGFR1 in the same nuclei is tested the same way.

## Supplementary figures

### Supplementary Fig. 1

Panels 1a–1e are drawn outside this sub-project; see `../../FIGURE_MAP.md`.

- **S1f** `figure_proteomics_cell_type_proteome.py`: receptor proteins in the cell-type proteome.
- **S1g** `figure_1_silence.py` (a): *FGFR4* detection across cardiac conditions, Census (the *FGFR4* half of Fig. 1e).
- **S1h** `../mouse_snrnaseq/mouse_fgf_receptors_PMID40651984.py` (`draw_fig1`, panel c): receptor detection by cell type in the mouse left ventricle.

### Supplementary Fig. 2

- **S2a** `figure_s3_mouse.py` (a). The mouse locus (mm10) with H3K27ac in four tissues, H3K4me1 in three and methylation at four stages; orthologue quantification; *Fgfr4* across development.
- **S2b, c** `../paper_figures/new_panels.py` (`fig_3c`, `fig_3d`). Mouse *Fgfr4* expression (TPM) in limb and heart across development; limb expression against E8 methylation over the six matched stages (Spearman).

### Supplementary Fig. 3

- **S3a, b** `figure_3_polycomb.py` (e, f). H3K27ac and H3K27me3 across 360 kb in 12 cell types (15-kb bins).
- **S3c, d** `figure_s4_patients.py` (c, d). Accessibility and histone state in the three donors with eGFR < 60 and raised LV mass index, against the other donors.

### Supplementary Figs 4 and 5

Drawn outside this sub-project; see `../../FIGURE_MAP.md`.

### Supplementary Fig. 6

Panels 6a, 6b are drawn outside this sub-project; see `../../FIGURE_MAP.md`.

- **S6c, d** `figure_pth1r_expression_ckd_lvh.py` (b, c): see Fig. 5g.

## Analyses not shown in a figure

- **Promoter state** `figure_1_silence.py` (b, c) and `figure_2_licensing.py` (a–c). H3K4me3 against H3K27me3 (× window median) at the *FGFR4* promoter, the *PTH1R* CpG-island promoter PA1, the annotated *PTH1R* start site and *MYL3* (active control).
- **Element selection** `figure_1_silence.py` (b, c) and `figure_2_licensing.py` (a–c). 17 elements, filtered by the four criteria, then H3K4me1 > H3K27ac, then cardiomyocyte − fibroblast methylation > 0.5.
- **Cardiomyocyte − fibroblast methylation** `figure_1_silence.py` (b, c) and `figure_2_licensing.py` (a–c). Difference at X5/E7/E8 and over flanking element-free windows.
- **PTH1R locus** `figure_s2_pth1r.py`: H3K4me3 at the annotated start site and at PA1; the distal enhancer CRE+15 (chr3:46,892,300–46,893,800); correlation of the 21 snATAC peaks' accessibility with PTH1R detection across cell types.
- **Element selection in full** `figure_s1_selection.py`: all 17 elements against the four criteria and the two outcomes measured afterwards; H3K4me1 against H3K27ac; cardiomyocyte against fibroblast methylation; the 62-element congenital-heart-disease benchmark of enhancer–gene assignment; scE2G score to *FGFR4* against *NSD1*.
