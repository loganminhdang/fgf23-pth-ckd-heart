# `config/` — hand-maintained inputs

Hand-maintained inputs, committed so that the analysis runs without
multi-gigabyte annotation archives.

## `elements_fgfr4.tsv`, `elements_pth1r.tsv`

Element name and coordinates, GRCh38: nineteen elements at *FGFR4*, forty-five
at *PTH1R*. `fgfr4lic.loci.elements` reads them.

Elements are candidate regulatory regions, numbered along the chromosome.
`P_FGFR4` is the *FGFR4* promoter region; `X5` is outside the main numbered
series.

## `elements_fgfr4_annotated.tsv`, `elements_pth1r_annotated.tsv`

The same elements with the annotation columns the selection criteria use.

| column | source |
|---|---|
| `cCRE_combined`, `cCRE4_classes` | ENCODE cCRE registry (SCREEN), classes of every cCRE overlapping the element |
| `ventricle_adult_DNase`, `ventricle_DNase` | number of adult left-ventricle DNase biosamples with a peak at the element, over the number examined |
| `scE2G_fetal_FGFR4(max,n_celltypes/89)`, `n_celltypes_of_89`, `sce2g_score_max` | scE2G fetal-heart enhancer-gene links: best score, and how many of the 89 cell types support the link |
| `scE2G_other_genes`, `top_other_gene`, `top_other_score` | the best-supported link to a gene other than the focal one |
| `rE2G_fetal_heart`, `rE2G_adult_heart` | ENCODE-rE2G links, as supporting biosamples over biosamples examined |
| `e1_n_sets_support` | ENCODE E2G heart sets supporting the link, used at *PTH1R* where rE2G heart files were not available |
| `TF_ChIP_heart_relevant_cells`, `n_TF_factors` | transcription factors with a ChIP-seq peak at the element in a heart-relevant cell type |

`scripts/analyse_element_criteria.py` builds the four selection criteria from
these columns and states the thresholds.

## `sce2g_links.tsv`

Every scE2G link called for an element in either window: element, element
midpoint, target gene, link score, and the number of the 89 fetal-heart cell
types supporting it. `scripts/analyse_sce2g_arcs.py` turns this into the arcs
the locus figures draw. The table covers a wider region than the figures plot;
the window filter is applied in the analysis script.
