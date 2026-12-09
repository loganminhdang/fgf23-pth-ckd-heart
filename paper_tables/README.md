# paper_tables

The manuscript's 11 supplementary tables, several with lettered parts (1A-1C,
2A-2B, ...), and the scripts that build the supplementary workbook and the
Source Data workbook.

| Table | Content | Where it is printed |
|---|---|---|
| 1A-1C | Human heart atlas: detection by cell type; per-donor detection; detection by disease state in a single study | Supplementary Information document |
| 2A-2B | Multiome cohort: detection by cell type; heart failure vs non-failing | workbook |
| 3 | Candidate regulatory elements: criteria and outcomes | workbook |
| 4A-4B | Human differentiation series: methylation; chromatin | workbook |
| 5A-5C | Mouse Fgfr4 locus: methylation; chromatin; expression | workbook |
| 6A-6D | Multiome cohort by kidney function: transcripts by eGFR band; per donor; accessibility per donor; histone per donor | workbook |
| 7A-7C | Clinical cohort: screening exclusions; LVH at baseline; characteristics at each visit | Supplementary Information document |
| 8A-8B | FGF23: assay validity; FGF23 and LV mass index | Supplementary Information document |
| 9A-9D | Mineral markers and LV mass index; PTH vs FGF23; anatomical associations; PTH and phosphate mutually adjusted | Supplementary Information document |
| 10A-10C | PTH: model specifications; diastolic measures; spline contrasts | Supplementary Information document |
| 11 | Data sources | workbook |

The workbook `Supplementary_Tables_2-6_and_11.xlsx` has one sheet per part,
named `Table 2A` ... `Table 11`.

## Contents

- `si_tables/` — one TSV per table part, named
  `Table_<number><part>_<description>.tsv` (for example `Table_2A_multiome_detection_by_celltype.tsv`,
  `Table_3_element_criteria.tsv`). These are the 13 sheets of the workbook. The
  clinical tables (1, 7-10) are not here.
- `build_xlsx.py` — writes the workbook from `si_tables/`.

```
python3 build_xlsx.py [si_tables_dir] [out_dir]    # defaults: si_tables/, out/
```

Each sheet is named from its file name (`Table_2A_...` -> `Table 2A`), in table
order. `build_xlsx.py` writes only the header and data of each TSV, without the
caption row. Values are written as read, never recomputed.

## Source Data

`build_source_data.py OLD.xlsx OUT.xlsx [Supplementary_Figure_1.svg]` writes the
Source Data workbook, one sheet per figure panel, from the tables the plotting
scripts read. Sheets for the clinical-cohort panels and a few track panels are
carried over from `OLD.xlsx`. The sheets for
Supplementary Fig. 1A-D come from `outputs/single_cell/tables/by_study.csv`,
`by_chemistry.csv`, `by_region.csv` and `by_disease.csv`. Only if those are
absent are the values read from the composed figure (third argument), and the
sheet then says so.
