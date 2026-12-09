# paper_figures

Draws every data-driven panel of the manuscript's figures at 180 mm width. The
figures themselves are assembled by hand; nothing here writes them.

## Run

```
pip install -r requirements.txt
python3 run_figures.py       # draws every panel into work/
```

## Layout

```
run_figures.py              draws every panel into work/
new_panels.py               panels 1a, 1c, 1d, 1g, 3b, 3c, 5e and Supplementary 2b, 2c
                            (function names keep an earlier numbering; see ../FIGURE_MAP.md)
panel_pth1r_induction.py    PTH1R in cardiomyocytes, non-failing vs disease (main)
panel_pth1r_controls.py     its ambient and depth controls (supplementary)
fig4b_per_donor.py          panel 1b
s6d_label_agreement.py      mouse author-label agreement matrix (not in a final figure)
figure_4.py, figure_5.py    Figure 4, and Figure 5 panels a-e, drawn whole on one canvas
supplementary_figures_epigenomics.py  Supplementary Figures 3 and 2a drawn whole
house.py                    shared style: sizes, colours, axis helpers
data/                       tables the drawn panels read
prebuilt/                   fallback copy of the agreement matrix
work/                       drawn panels (generated)
```

`../FIGURE_MAP.md` lists the script behind every panel. Figure 2a's track panel
is drawn by `../epigenomics/scripts/panels_fgfr4_locus.py`, which `run_figures.py`
finds there.

Supplementary tables among the files in `data/`:
`Table_S19_element_criteria.tsv` is Supplementary Table 3,
`Table_S20_methylation_differentiation.tsv` is 4A,
`Table_S22A_mouse_methylation.tsv` is 5A, `Table_S22C_mouse_expression.tsv` is
5C, and `Fig5e_supp_table9.tsv` is 9D.

## Inputs

The tables that the human atlas panels read are in `outputs/single_cell/tables/`
(`by_study.csv`, `by_chemistry.csv`, `by_region.csv`, `by_disease.csv`). The mouse
`detection_by_celltype.csv` and `qc_summary.csv` are in `data/`. The mouse
tables `data/detection_by_mouse_celltype.csv`, `data/author_label_agreement.csv`
and `data/cm_contamination_floor.json` are the outputs of
`../mouse_snrnaseq/mouse_fgf_receptors_PMID40651984.py`. The 13 CKD-MBD genes
drawn by `new_panels.fig_1e` (`MOUSE_MBD`) are a subset of that table's 29, which
also holds the three reference receptors and the albumin floor.

`figure_4.py` reads the cohort tables in `../epigenomics/data/derived/`.
`figure_5.py` reads the cohort results in `../outputs/` and needs the clinical
figure modules in `../figures/`. The clinical Supplementary Figures 4 and 5 are
drawn by `../figures/supplementary_figures_clinical.py`.

## Outputs

Panels are written to `work/`. `figure_4.py` and `figure_5.py` write `Figure_4`
and `Figure_5_panels_a_to_e`. `supplementary_figures_epigenomics.py` writes
Supplementary Figure 3 and Supplementary Figure 2a
(`Supplementary_Figure_2a_mouse_locus`), and two figures that are not in the
final set (`not_in_final_set_*`).

## The two PTH1R panels

`panel_pth1r_induction.py` and `panel_pth1r_controls.py` read
`data/sc_cm_ambient_panel.tsv`, written from CELLxGENE Census by
`../epigenomics/scripts/fetch_13_cm_ambient_panel.py`. Both draw only dataset
`65badd7a`, the one Census study with both a non-failing and a non-ischaemic
cardiomyopathy arm on the same chemistry at the same depth, so that studies are
not pooled. Neither panel prints a fold change or a *P* value.

## Author-label agreement matrix

`s6d_label_agreement.py` draws the agreement between this annotation of the
mouse nuclei and the authors' labels from `data/author_label_agreement.csv`
(2,409 of 2,474 nuclei agree). If the table is absent, `run_figures.py` falls
back to `prebuilt/s6d_label_agreement.svg`.
