# Which script draws each panel

The manuscript has five main and six supplementary figures. The scripts below
draw the panels. The composed figures were arranged, and in places relabelled,
by hand in a vector editor, and are not built by code.

Paths are relative to the repository root. `epi/` stands for
`epigenomics/scripts/`. A name in brackets is the function or panel letter
inside that script.

## Main figures

| Panel | Shows | Script |
|---|---|---|
| **1a** | Receptor detection by cell type, human heart atlas | `paper_figures/new_panels.py` (`fig_1b`) |
| 1b | Detection per donor in ventricular cardiomyocytes, atlas | `paper_figures/fig4b_per_donor.py` |
| 1c | Receptor detection by cell type, multiomic cohort | `paper_figures/new_panels.py` (`fig_1c`) |
| 1d | Detection per donor in ventricular cardiomyocytes, multiomic cohort | `paper_figures/new_panels.py` (`fig_1d`) |
| 1e | Detection across cardiac conditions, CELLxGENE Census | `epi/figure_1_silence.py` (a) |
| 1f | Receptor proteins in the heart surfaceome | `epi/figure_proteomics_heart_surfaceome.py` |
| 1g | Mouse cardiomyocytes, control against chronic stress | `paper_figures/new_panels.py` (`fig_1e`); tables from `mouse_snrnaseq/` |
| **2a** | The *FGFR4* locus, 80 kb | `epi/panels_fgfr4_locus.py` (`fig_2a`); see the note on panel 2a below |
| 2b | Methylation of the candidate elements in sorted populations | `epi/panels_fgfr4_locus.py` (`fig_2b`) |
| 2c | The 14.5 kb zoom | `epi/panels_fgfr4_locus.py` (`fig_2c`) |
| 2d | snATAC peak profiles with transcript detection, 12 cell types | `epi/figure_3_polycomb.py` (a) |
| **3a** | Human developmental tracks | `epi/figure_2_licensing.py` (d) |
| 3b | Methylation of X5, E7 and E8 through five lineage stages | `paper_figures/new_panels.py` (`fig_3b`) |
| 3c | *FGFR4* expression in the same five human populations | `paper_figures/new_panels.py` (`fig_3e`) |
| 3d | Fetal accessibility tracks across *FGFR4* | `epi/figure_fetal_e8_tracks.py` |
| 3e | E8 accessibility against *FGFR4* expression: fetal clusters (left) and clusters within each donor (right) | `epi/figure_fetal_e8_accessibility_vs_expression.py` (left), `epi/figure_fetal_e8_accessibility_vs_expression_by_donor.py` (right) |
| **4a–f** | Histone state per donor; heart failure; eGFR bands; the reduced-eGFR donors with hypertrophy | `paper_figures/figure_4.py`, which draws the six panels on one canvas with the drawing code of `epi/figure_3_polycomb.py` and `epi/figure_s4_patients.py` |
| **5a–d** | Participant flow; FGF23 and LV mass index; mineral markers; PTH minus FGF23 | `paper_figures/figure_5.py`, from `figures/submission_figures.py`, `figures/figure2.py` and the results of `code/01`, `04`, `07` |
| 5e | PTH and phosphate mutually adjusted | `paper_figures/new_panels.py` (`fig_5e`) |
| 5f | *PTH1R* in cardiomyocytes, non-failing against non-ischaemic cardiomyopathy | `paper_figures/panel_pth1r_induction.py` |
| 5g | *PTH1R* in ventricular cardiomyocytes by renal function | `epi/figure_pth1r_expression_ckd_lvh.py` (a) |

## Supplementary figures

| Panel | Shows | Script |
|---|---|---|
| **S1a–d** | *FGFR4* and *FGF23* detection by study, chemistry, region and disease state | `figures/figureS3.py`; its tables are written by `single_cell/03_analyse.py` and need the atlas |
| S1e | Receptor detection in a single study | `figures/figure5.py` (`panel_c`) |
| S1f | Receptor proteins in the cell-type proteome | `epi/figure_proteomics_cell_type_proteome.py` |
| S1g | *FGFR4* detection across cardiac conditions, Census (the *FGFR4* half of panel 1e) | `epi/figure_1_silence.py` (a) |
| S1h | Receptor detection by cell type, mouse left ventricle | `mouse_snrnaseq/mouse_fgf_receptors_PMID40651984.py` (`draw_fig1`, panel c), drawn for the thirteen genes of panel 1a |
| **S2a** | The mouse locus | `epi/figure_s3_mouse.py` (a) |
| S2b | Mouse E8 methylation minus a matched gene desert | `paper_figures/new_panels.py` (`fig_3c`) |
| S2c | Mouse *Fgfr4* expression across the same stages | `paper_figures/new_panels.py` (`fig_3d`) |
| **S3a, b** | H3K27ac and H3K27me3 across 360 kb in 12 cell types | `epi/figure_3_polycomb.py` (e, f) |
| S3c, d | Accessibility and histone state in the reduced-eGFR donors with hypertrophy | `epi/figure_s4_patients.py` (c, d) |
| **S4a–c** | eGFR, LV mass index and LV geometry of the cohort | `figures/figure1.py` (`panel_b`, `panel_c`, `panel_d`), assembled by `figures/supplementary_figures_clinical.py` (`supp_cohort_characteristics`) |
| **S5a, b** | FGF23 assay batches | `figures/figureS1.py`, assembled by `figures/supplementary_figures_clinical.py` (`supp_fgf23_and_pth`) |
| S5c | FGF23 and LV mass index between and within patients | `figures/figure2.py` (`panel_c`) |
| S5d–f | PTH and LV mass index across analyses, PTH ranges, diastolic function | `figures/supplementary_figures_clinical.py` (`supp_fgf23_and_pth`) |
| **S6a, b** | Ambient-RNA and depth controls for panel 5f | `paper_figures/panel_pth1r_controls.py` |
| S6c | *PTH1R* by renal function and hypertrophy | `epi/figure_pth1r_expression_ckd_lvh.py` (b) |
| S6d | *FGFR1* in the same nuclei | `epi/figure_pth1r_expression_ckd_lvh.py` (c) |

`paper_figures/supplementary_figures_epigenomics.py` redraws Supplementary
Figures 2a and 3 each on one canvas and writes them as
`Supplementary_Figure_2a_mouse_locus` and `Supplementary_Figure_3`.

## Panel 2a

`fig_2a` draws the signal tracks, including CTCF, the ENCODE-rE2G links and the
heart Hi-C loops of `epigenomics/data/derived/heart_loops.tsv`. The arrows for
CTCF motif orientation in the composed panel were added by hand. They follow
`epi/analyse_ctcf_anchor_orientation.py`, which compares the loop anchors with
`epigenomics/data/derived/ctcf_motifs_fgfr4_locus.tsv` (CTCF motifs and strands
from UniBind's Robust collection, JASPAR MA0139.1, written by
`epi/fetch_14_ctcf_anchor_motifs.py`).

The anchors are taken at 1 kb, the finest resolution at which any heart
experiment called them (ENCSR210LEF, left ventricle): left
chr5:177,072,000-177,073,000 with a plus-strand motif at 177,072,009, right
chr5:177,112,000-177,113,000 with a minus-strand motif at 177,112,029, so the
motifs are convergent. At 5 kb the right anchor runs to 177,115,000 and also
contains a strongly supported plus-strand motif at 177,114,051, which would make
the pair tandem. The convergence therefore holds only at 1 kb resolution.

## Labels changed by hand

The composed figures carry labels that the scripts do not print: panel 5f is
headed "PTH1R (HeartMap)"; S1e reads "Non-failing" where the script writes
"Normal"; S3c, d read "LVH patients" where the script writes "the three".
