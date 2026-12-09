# Prebuilt panels

Fallback panels for a checkout that lacks the data they are drawn from.
`run_figures.py` copies anything here into `work/` before the panel scripts run,
and a script that finds its input overwrites the copy.

- **`s6d_label_agreement.svg`** — the mouse author-label agreement matrix
  (not in a final figure). Used only if
  `../data/author_label_agreement.csv` (2409/2474 labels agreeing; output of
  `mouse_snrnaseq/mouse_fgf_receptors_PMID40651984.py`) is missing.
