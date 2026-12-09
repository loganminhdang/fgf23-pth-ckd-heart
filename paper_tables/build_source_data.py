#!/usr/bin/env python3
"""Write the Source Data workbook of the figures, one sheet (or group of sheets) per panel.

A sheet is either rebuilt from the tables its plotting function reads, with the
same selection, or copied cell by cell from the earlier workbook
(`Source_Data_old.xlsx`) with only the panel name in row 1 updated. Plotting
modules are imported for their constants where that is safe
(`paper_figures/new_panels.py`, `fgfr4lic.cohort`); otherwise their selection
lines are repeated and named in the sheet's source line.

Every sheet has row 1 for what is plotted, row 2 for the source, a blank row,
then the values in blocks. Clinical panels hold summary values only. The first
sheet, README, lists every sheet.

    python3 build_source_data.py [old_workbook] [output.xlsx] [Supplementary_Figure_1.svg]

Defaults are `Source_Data_old.xlsx`, `Source_Data.xlsx` and
`Supplementary_Figure_1.svg` in the current folder; the SVG is read only when the
atlas tables in `outputs/single_cell/tables` are absent (see build_s1_atlas_dots).
"""
import ast
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
DERIVED = ROOT / "epigenomics" / "data" / "derived"
PFDATA = ROOT / "paper_figures" / "data"
SCTAB = ROOT / "outputs" / "single_cell" / "tables"
EPI_SCRIPTS = ROOT / "epigenomics" / "scripts"

OLD = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("Source_Data_old.xlsx")
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("Source_Data.xlsx")
S1_SVG = Path(sys.argv[3]) if len(sys.argv) > 3 else Path("Supplementary_Figure_1.svg")

# The plotting modules are imported for their constants only.
sys.path.insert(0, str(ROOT / "paper_figures"))
sys.path.insert(0, str(ROOT / "epigenomics"))
_argv, sys.argv = sys.argv, ["build_source_data"]
import new_panels as NP  # noqa: E402  (paper_figures/new_panels.py)
from fgfr4lic import cohort  # noqa: E402
sys.argv = _argv

SHEETS = []


class Sheet:
    def __init__(self, name, panel, desc, source, title=None, blocks=None, reuse=None):
        self.name, self.panel, self.desc, self.source = name, panel, desc, source
        self.title = title or f"{panel}. {desc}"
        self.blocks = blocks or []           # (block title or None, DataFrame)
        self.reuse = reuse                   # sheet name in the old workbook, or None
        SHEETS.append(self)


def _py(v):
    if v is None:
        return None
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        return None if np.isnan(v) else float(v)
    if isinstance(v, (np.bool_,)):
        return bool(v)
    if v is pd.NA or v is pd.NaT:
        return None
    return v


BOLD = Font(bold=True)
_OLD_WB = None


def old_wb():
    global _OLD_WB
    if _OLD_WB is None:
        _OLD_WB = load_workbook(OLD, data_only=True)
    return _OLD_WB


PREFIX = re.compile(r"^(?:Supplementary Fig\.|Fig\.) \d+[a-z](?:-[a-z])?\.")


def write_sheet(wb, s):
    ws = wb.create_sheet(s.name)
    if s.reuse:
        old = old_wb()[s.reuse]
        rows = list(old.iter_rows(values_only=True))
        for r in rows:
            ws.append([_py(c) for c in r])
        first = ws["A1"].value
        if not PREFIX.match(first):
            raise SystemExit(f"{s.reuse}: unexpected first row {first[:40]!r}")
        ws["A1"].value = PREFIX.sub(s.panel + ".", first)
        # Header row of the first block: row 4, or row 5 when row 4 is a block title.
        hdr = 5 if sum(c is not None for c in rows[3]) == 1 else 4
        for c in ws[hdr]:
            c.font = BOLD
        for r in range(4, ws.max_row + 1):          # block titles and later headers
            cells = ws[r]
            if r > hdr and sum(c.value is not None for c in cells) == 1 and \
                    (r == ws.max_row or True) and isinstance(cells[0].value, str) \
                    and (ws[r - 1][0].value is None):
                cells[0].font = BOLD
                for c in ws[r + 1]:
                    c.font = BOLD
        ws.cell(1, 1).font = Font(bold=False)
        ws.freeze_panes = ws.cell(hdr + 1, 1)
        return
    ws.append([s.title])
    ws.append([f"Source: {s.source}"])
    ws.append([])
    hdr_first = None
    for bi, (btitle, df) in enumerate(s.blocks):
        if bi:
            ws.append([])
        if btitle:
            ws.append([btitle])
            ws.cell(ws.max_row, 1).font = BOLD
        ws.append([str(c) for c in df.columns])
        for c in ws[ws.max_row]:
            c.font = BOLD
        if hdr_first is None:
            hdr_first = ws.max_row
        for row in df.itertuples(index=False, name=None):
            ws.append([_py(v) for v in row])
    ws.freeze_panes = ws.cell(hdr_first + 1, 1)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
GENE_GROUP = {}
_start = 0
for _end, _name in NP.MBD_GROUPS:
    for _g in NP.GENES_MBD[_start:_end]:
        GENE_GROUP[_g] = {"Vit D / Ca": "Vitamin D / Calcium"}.get(_name, _name)
    _start = _end


def wilson(k, n):
    ci = stats.binomtest(int(k), int(n)).proportion_ci(method="wilson")
    return 100 * ci.low, 100 * ci.high


def literal_from_script(path, name):
    """The value of a module-level `NAME = <literal>` in a script, read without running it."""
    tree = ast.parse(Path(path).read_text())
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == name for t in node.targets):
            return ast.literal_eval(node.value)
    raise KeyError(name)


# ---------------------------------------------------------------------------
# Figure 1
# ---------------------------------------------------------------------------
def build_fig1():
    # Fig1A: new_panels.fig_1b
    t = pd.read_csv(PFDATA / "by_celltype.csv")
    t = t[t["cell_type__ontology_label"] != "cell"]
    genes = [g for g in NP.GENES_MBD if g in set(t["gene"])]
    order = sorted(t["cell_type__ontology_label"].unique(),
                   key=lambda c: (NP.cell_rank(NP.SHORT.get(c, c)), c))
    t = t[t.gene.isin(genes)].copy()
    t["cell_type"] = t.cell_type__ontology_label.map(lambda c: NP.SHORT.get(c, c))
    t["gene_group"] = t.gene.map(GENE_GROUP)
    t["ci"] = t.cell_type__ontology_label.map({c: i for i, c in enumerate(order)})
    t["gi"] = t.gene.map({g: i for i, g in enumerate(genes)})
    t = t.sort_values(["ci", "gi"])
    df = t[["cell_type", "cell_type__ontology_label", "gene", "gene_group", "n_cells",
            "n_detected", "detection_pct", "mean_expr"]].rename(
        columns={"cell_type__ontology_label": "atlas_label", "n_cells": "n_nuclei",
                 "detection_pct": "detection_pct (dot size)", "mean_expr": "mean_expression (colour)"})
    tot = int(t[t.gene == genes[0]].n_cells.sum())
    Sheet("Fig1A", "Fig. 1A",
          f"HeartMap atlas ({tot:,} nuclei with an assigned cell type): for each of {len(order)} cardiac cell types and "
          f"{len(genes)} CKD-MBD genes, the nuclei with at least one count (%, dot size) and the mean normalised "
          "expression (colour). One row per cell type and gene, rows in the order drawn from the top.",
          "paper_figures/data/by_celltype.csv (new_panels.py fig_1b: nuclei labelled 'cell' left out)",
          blocks=[(None, df)])

    # Fig1B: fig4b_per_donor.py
    d = pd.read_csv(PFDATA / "vcm_donor_detection.csv")
    g4 = ["FGFR1", "FGFR2", "FGFR3", "FGFR4"]
    df = d[["donor_id", "n_nuclei"] + [f"{g}_pct" for g in g4]].copy()
    summ = pd.DataFrame({"gene": g4,
                         "median_pct (bar)": [float(np.median(d[f"{g}_pct"])) for g in g4],
                         "donors_with_no_positive_nucleus (drawn open at the zero row)":
                             [int((d[f"{g}_pct"] <= 0).sum()) for g in g4],
                         "n_donors": len(d)})
    Sheet("Fig1B", "Fig. 1B",
          f"HeartMap atlas, ventricular cardiomyocytes: percentage of each donor's nuclei with at least one transcript "
          f"of FGFR1-4 ({len(d)} donors with at least 100 ventricular cardiomyocyte nuclei); bars are medians.",
          "paper_figures/data/vcm_donor_detection.csv (fig4b_per_donor.py)",
          blocks=[("Per donor", df), ("Medians", summ)])

    # Fig1C: new_panels.fig_1c
    t = pd.read_csv(PFDATA / "cohort_rna_receptors_by_celltype.tsv", sep="\t")
    genes = [g for g in NP.GENES_MBD if g in set(t["gene"])]
    order = sorted(t.cell_type.unique(), key=lambda c: (NP.cell_rank(NP.SHORT.get(c, c)), c))
    t["ci"] = t.cell_type.map({c: i for i, c in enumerate(order)})
    t["gi"] = t.gene.map({g: i for i, g in enumerate(genes)})
    t = t.sort_values(["ci", "gi"])
    t["cell_type_plot"] = t.cell_type.map(lambda c: NP.SHORT.get(c, c))
    t["gene_group"] = t.gene.map(GENE_GROUP)
    df = t[["cell_type_plot", "cell_type", "gene", "gene_group", "n_nuclei", "pct_positive",
            "mean_log1p_cp10k"]].rename(columns={"cell_type": "cohort_label",
                                                 "pct_positive": "pct_positive (dot size)",
                                                 "mean_log1p_cp10k": "mean_log1p_cp10k (colour)"})
    tot = int(t[t.gene == genes[0]].n_nuclei.sum())
    Sheet("Fig1C", "Fig. 1C",
          f"Xie et al. multiome cohort, Paired-Tag RNA ({tot:,} nuclei): for each of {len(order)} cell types and "
          f"{len(genes)} genes, nuclei positive (%, dot size) and mean log(1 + counts per 10,000) (colour). "
          "One row per cell type and gene.",
          "paper_figures/data/cohort_rna_receptors_by_celltype.tsv (new_panels.py fig_1c)",
          blocks=[(None, df)])

    # Fig1D: new_panels.fig_1d
    d = pd.read_csv(PFDATA / "cohort_rna_vcm_by_donor.tsv", sep="\t")
    genes = sorted([g for g in ("FGFR1", "FGFR4", "PTH1R", "FGFR2", "FGFR3") if g in d.columns],
                   key=lambda g: NP.GENES_MBD.index(g))
    df = d[["donor", "band", "n_nuclei"] + genes].rename(columns={g: f"{g}_pct" for g in genes})
    summ = pd.DataFrame({"gene": genes, "median_pct (bar)": [float(np.median(d[g])) for g in genes],
                         "donors_with_no_positive_nucleus (drawn open at the zero row)":
                             [int((d[g] <= 0).sum()) for g in genes], "n_donors": len(d)})
    Sheet("Fig1D", "Fig. 1D",
          f"Xie et al. multiome cohort, ventricular cardiomyocytes: percentage of each donor's nuclei with a transcript "
          f"of {', '.join(genes)} ({len(d)} donors); bars are medians.",
          "paper_figures/data/cohort_rna_vcm_by_donor.tsv (new_panels.py fig_1d)",
          blocks=[("Per donor", df), ("Medians", summ)])

    # Fig1E: figure_1_silence.py
    sc = pd.read_csv(DERIVED / "sc_condition_detection.tsv", sep="\t")
    classes = [("Cardiomyocyte", "cardiomyocyte"), ("Fibroblast", "fibroblast"),
               ("Mural (pericyte, SMC)", "mural")]
    short = literal_from_script(EPI_SCRIPTS / "figure_1_silence.py", "SHORT")
    order = (sc[sc.cls == "Cardiomyocyte"][["disease", "n_cells"]].drop_duplicates()
             .sort_values("n_cells", ascending=False).disease.tolist())

    def census(genes_):
        x = sc[sc.gene.isin(genes_) & sc.cls.isin([c for c, _ in classes]) & sc.disease.isin(order)].copy()
        x["gi"] = x.gene.map({g: i for i, g in enumerate(genes_)})
        x["ci"] = x.cls.map({c: i for i, (c, _) in enumerate(classes)})
        x["di"] = x.disease.map({d_: i for i, d_ in enumerate(order)})
        x = x.sort_values(["gi", "ci", "di"])
        x["class_plot"] = x.cls.map(dict(classes))
        x["condition_plot"] = x.disease.map(short)
        return x[["gene", "class_plot", "cls", "condition_plot", "disease", "n_cells", "n_pos", "pct_pos",
                  "mean_counts", "n_donors"]].rename(columns={"cls": "census_cell_class", "disease": "census_disease",
                                                             "n_cells": "n_cells", "pct_pos": "pct_pos (y, log axis)"})
    Sheet("Fig1E", "Fig. 1E",
          "CZ CELLxGENE Census: cells with at least one count (%) for FGFR4 and FGFR1 in cardiomyocytes, fibroblasts "
          "and mural cells across the 11 cardiac conditions (a true zero is drawn as an open marker on the axis floor, 0.03).",
          "epigenomics/data/derived/sc_condition_detection.tsv (figure_1_silence.py panel a)",
          blocks=[(None, census(["FGFR4", "FGFR1"]))])

    # Fig1F: figure_proteomics_heart_surfaceome.py
    m = pd.read_csv(DERIVED / "cellsurfer_FGFR_KL_PTH1R_matrix.tsv", sep="\t")
    names = literal_from_script(EPI_SCRIPTS / "figure_proteomics_heart_surfaceome.py", "NAMES")
    nid = literal_from_script(EPI_SCRIPTS / "figure_proteomics_heart_surfaceome.py", "NID")
    plot_cols = {"Cardiomyocytes": "Cardiomyocytes", "Cardiac fibroblasts": "Fibroblasts",
                 "Endothelial cells": "Endothelial cells", "Smooth muscle cells": "SMCs"}
    df = pd.DataFrame({"row_label": [names.get(g, g) for g in m.gene], "gene": m.gene, "block": m.block,
                       "uniprot_accession": m.accession})
    for src, lab in plot_cols.items():
        df[f"{lab} (1 = detected, 0 = not detected)"] = m[src]
    df["in_CellSurfer_table"] = m.in_table
    cnt = pd.DataFrame({"cell_type": list(plot_cols.values()), "surface_proteins_identified": nid})
    Sheet("Fig1F", "Fig. 1F",
          "CellSurfer surface proteome of four primary human heart cell types: detection (1) or not (0) of each "
          "receptor row, and the number of surface proteins identified per cell type.",
          "epigenomics/data/derived/cellsurfer_FGFR_KL_PTH1R_matrix.tsv; protein counts = NID in "
          "epigenomics/scripts/figure_proteomics_heart_surfaceome.py (figure_proteomics_heart_surfaceome.py)",
          blocks=[("Detection matrix", df), ("Surface proteins identified", cnt)])

    # Fig1G: new_panels.fig_1e
    mo = pd.read_csv(PFDATA / "detection_by_mouse_celltype.csv")
    mo = mo[mo.cell_type == "Ventricular cardiomyocytes"]
    genes = [g for g in NP.MOUSE_MBD + NP.MOUSE_REF + [NP.FLOOR_GENE] if g in set(mo.gene)]
    mo = mo[mo.gene.isin(genes)].copy()
    mo["gi"] = mo.gene.map({g: i for i, g in enumerate(genes)})
    mo["grp"] = mo.group.map({"CON": 0, "CS": 1})
    mo = mo.sort_values(["gi", "grp", "sample"])
    mo["group_label"] = mo.group.map({"CON": "Control", "CS": "Chronic stress"})
    df = mo[["gene", "group_label", "sample", "n_nuclei", "n_detected", "detection_pct"]].rename(
        columns={"detection_pct": "detection_pct (y, log axis; zero drawn at 0.004)"})
    med = (mo.groupby(["gene", "group_label"]).detection_pct.median().reset_index()
           .assign(gi=lambda x: x.gene.map({g: i for i, g in enumerate(genes)}))
           .sort_values(["gi", "group_label"]).drop(columns="gi")
           .rename(columns={"detection_pct": "median_detection_pct (bar)"}))
    FL = 0.004
    alb = float(mo[mo.gene == NP.FLOOR_GENE].detection_pct.max())
    band = pd.DataFrame({"quantity": ["lower edge of the ambient RNA band as drawn (half the zero-row height)",
                                      "upper edge of the ambient RNA band (highest Alb detection of the 8 mice)"],
                         "value_pct": [FL * 0.5, max(alb, FL)]})
    Sheet("Fig1G", "Fig. 1G",
          f"Li et al. mouse left ventricle ({int(mo[mo.gene == genes[0]].n_nuclei.sum()):,} cardiomyocyte nuclei, 8 mice): "
          "cardiomyocyte nuclei with a transcript (%) per mouse, control (4) and chronic stress (4), for the 13 CKD-MBD genes, "
          "three cardiomyocyte receptors and Alb; bars are group medians; the grey band is the ambient RNA range.",
          "paper_figures/data/detection_by_mouse_celltype.csv (new_panels.py fig_1e)",
          blocks=[("Per mouse", df), ("Medians", med), ("Ambient RNA band", band)])


# ---------------------------------------------------------------------------
# Figures 2 and 3
# ---------------------------------------------------------------------------
def locus_tracks(npz, names, lo=None, hi=None, ndp=4):
    d = np.load(npz, allow_pickle=True)
    lab = [str(x) for x in d["labels"]]
    x = np.linspace(int(d["start"]), int(d["end"]), int(d["nbins"]))
    keep = np.ones(len(x), bool) if lo is None else (x >= lo) & (x <= hi)
    out = {"chrom": [str(d["chrom"])] * int(keep.sum()), "position_bp": np.round(x[keep]).astype(int)}
    for n in names:
        out[n] = np.round(np.nan_to_num(d["signal"][lab.index(n)])[keep], ndp)
    return pd.DataFrame(out)


FGFR4_TRACKS = ["DNase  left ventricle", "ATAC   left ventricle", "H3K4me3  left ventricle",
                "H3K27ac  left ventricle", "H3K4me1  left ventricle", "H3K27me3  left ventricle"]


def build_fig2():
    # Fig2A: panels_fgfr4_locus.fig_2a signal rows
    tr = locus_tracks(DERIVED / "tracks_fgfr4.npz", FGFR4_TRACKS + ["CTCF  left ventricle"])
    Sheet("Fig2A", "Fig. 2A",
          "FGFR4 locus, adult left ventricle (chr5:177,060,000-177,140,000, GRCh38): ENCODE DNase, ATAC, H3K4me3, "
          "H3K27ac, H3K4me1, H3K27me3 and CTCF signal, each track on its own scale, values as drawn at 40-bp bins.",
          "epigenomics/data/derived/tracks_fgfr4.npz (panels_fgfr4_locus.py fig_2a; CTCF row as in figure_locus_tracks.py)",
          blocks=[(None, tr)])

    # Fig2A_links_loops
    crit = pd.read_csv(DERIVED / "element_criteria.tsv", sep="\t")
    crit = crit[crit.locus == "FGFR4"]
    el = crit[["element", "start", "end", "link_other_label", "link_other_n", "link_other_total", "scE2G_nct"]].sort_values("start")
    genes = pd.read_csv(DERIVED / "gene_models.tsv", sep="\t")
    g = genes[(genes.locus == "FGFR4") & (genes.gene == "FGFR4")].iloc[0]
    tss = int(g.start if g.strand == "+" else g.end)
    lp = pd.read_csv(DERIVED / "heart_loops.tsv", sep="\t")
    lp = lp[lp.locus == "FGFR4"]
    # As locus.draw_loops: identical anchor pairs from different experiments collapse into one arc.
    lp = lp.assign(anchor1_mid=(lp.a1_start + lp.a1_end) / 2, anchor2_mid=(lp.a2_start + lp.a2_end) / 2)
    arcs = (lp.assign(m1=lp.anchor1_mid.round(-3), m2=lp.anchor2_mid.round(-3))
            .groupby(["m1", "m2"]).acc.nunique().reset_index(name="n_experiments")
            .rename(columns={"m1": "anchor1_midpoint_bp (rounded to 1 kb)", "m2": "anchor2_midpoint_bp (rounded to 1 kb)"}))
    arcs = arcs.sort_values("n_experiments").reset_index(drop=True)
    calls = lp[["acc", "file", "tissue", "chrom", "a1_start", "a1_end", "a2_start", "a2_end"]]
    Sheet("Fig2A_links_loops", "Fig. 2A",
          "(link and loop rows). ENCODE-rE2G link support to FGFR4 for each element (heart biosamples supporting / "
          f"examined; arcs run from the element to the FGFR4 TSS, chr5:{tss:,}), and the heart Hi-C loops drawn as arcs "
          "(identical anchor pairs from different experiments collapsed; arc weight is the number of experiments), "
          "with the underlying loop calls.",
          "epigenomics/data/derived/element_criteria.tsv, gene_models.tsv, heart_loops.tsv (locus.py draw_re2g, draw_loops)",
          blocks=[("Elements and rE2G link support", el), ("Heart Hi-C loops as drawn (collapsed)", arcs),
                  ("Loop calls (one row per experiment and loop)", calls)])

    # Fig2B: panels_fgfr4_locus.meth_table
    ML = np.load(DERIVED / "methylation_sorted.npz", allow_pickle=True)
    M = pd.read_csv(DERIVED / "cm_methylation_fgfr4_vs_pth1r.tsv", sep="\t")
    cgi = M[(M.locus == "FGFR4") & (M.region == "promoter CpG island")].iloc[0]
    pops = ["Cardiomyocyte", "Heart fibroblast", "Smooth muscle"]
    rows = [dict(region="promoter CGI", start=None, end=None, nCpG=int(cgi.nCpG),
                 **{c: float(cgi[c]) for c in pops})]
    cand = literal_dict_candidates()
    offs = {"E2": "−14.4 kb", "X5": "+2.5 kb", "E7": "+7.9 kb", "E8": "+11.8 kb", "E15": "+27.7 kb",
            "E16": "+30.3 kb"}
    for e, (s_, e_) in cand.items():
        rec = dict(region=f"{e}  {offs[e]}", start=s_, end=e_)
        for p in pops:
            pos, val = ML[f"FGFR4|{p}|pos"], ML[f"FGFR4|{p}|val"]
            m = (pos >= s_) & (pos <= e_)
            rec[p] = float(np.nanmean(val[m]))
            rec["nCpG"] = int(m.sum())
        rows.append(rec)
    df = pd.DataFrame(rows)[["region", "start", "end", "nCpG"] + pops]
    Sheet("Fig2B", "Fig. 2B",
          "Mean CpG methylation fraction at the FGFR4 promoter CpG island and the six candidate elements in sorted "
          "cardiomyocytes, heart fibroblasts and smooth muscle (GRCh38, start and end as used to select CpGs; "
          "nCpG as printed beside the heat map).",
          "epigenomics/data/derived/methylation_sorted.npz, cm_methylation_fgfr4_vs_pth1r.tsv (panels_fgfr4_locus.py meth_table)",
          blocks=[(None, df)])

    # Fig2C: copied from the old workbook
    Sheet("Fig2C", "Fig. 2C", "", "", reuse="Fig2c")
    Sheet("Fig2C_mCpG", "Fig. 2C", "", "", reuse="Fig2c_mCpG")

    # Fig2D: figure_3_polycomb.py
    rna = pd.read_csv(DERIVED / "cohort_rna_receptors_by_celltype.tsv", sep="\t")
    pct = rna.pivot(index="cell_type", columns="gene", values="pct_positive")
    mean = rna.pivot(index="cell_type", columns="gene", values="mean_log1p_cp10k")
    scaled = mean / mean.max(axis=0)
    nn = rna[rna.gene == "FGFR4"].set_index("cell_type").n_nuclei
    track = pd.read_csv(DERIVED / "cohort_atac_by_celltype.tsv", sep="\t", index_col="cell_type")
    rows_ = list(pct["FGFR4"].sort_values(ascending=False).index)
    LO, HI, PEAK = 177_081_000, 177_105_000, 300
    cols = sorted([c for c in track.columns if c.startswith("FGFR4_")], key=lambda c: int(c.split("_")[1]))
    starts = np.array([int(c.split("_")[1]) for c in cols])
    keep = (starts + PEAK > LO) & (starts < HI)
    cols = [c for c, k in zip(cols, keep) if k]
    pretty = {"vCM": "ventricular CM", "aCM": "atrial CM", "SM": "smooth muscle"}
    df = pd.DataFrame({"cell_type": [pretty.get(c, c) for c in rows_], "cohort_label": rows_,
                       "n_nuclei": [int(nn[c]) for c in rows_],
                       "FGFR4_pct_positive (snRNA dot size)": [pct.loc[c, "FGFR4"] for c in rows_],
                       "FGFR4_mean_log1p_cp10k": [mean.loc[c, "FGFR4"] for c in rows_],
                       "FGFR4_mean_scaled_within_gene (snRNA dot colour)": [scaled.loc[c, "FGFR4"] for c in rows_]})
    for c in cols:
        df[f"peak_start_{c.split('_')[1]} (snATAC per 10^4 fragments)"] = [track.loc[r, c] for r in rows_]
    peaks = pd.DataFrame({"peak_start_bp": starts[keep], "peak_end_bp": starts[keep] + PEAK})
    Sheet("Fig2D", "Fig. 2D",
          "Multiome cohort: FGFR4 transcript detection (snRNA dot) and snATAC accessibility (counts per 10^4 fragments, "
          "cell-type mean) at each called 300-bp peak in the plotted window chr5:177,081,000-177,105,000, for 12 cell types "
          "in the order drawn from the top; the scale bar is 0.42 per 10^4 fragments (higher values are clipped).",
          "epigenomics/data/derived/cohort_rna_receptors_by_celltype.tsv, cohort_atac_by_celltype.tsv (figure_3_polycomb.py panels a, b)",
          blocks=[("Cell types", df), ("Peaks drawn", peaks)])


def literal_dict_candidates():
    return literal_from_script(EPI_SCRIPTS / "panels_fgfr4_locus.py", "CANDIDATES")


def build_fig3():
    Sheet("Fig3A", "Fig. 3A", "", "", reuse="Fig3a")
    Sheet("Fig3A_mCpG", "Fig. 3A", "", "", reuse="Fig3a_mCpG")

    # Fig3B: new_panels.fig_3b
    t = pd.read_csv(PFDATA / "Table_S20_methylation_differentiation.tsv", sep="\t")
    keys = [k for k, _, _ in NP.STAGES_3B]
    t = t[t["Stage"].isin(keys)].copy()
    t["si"] = t.Stage.map({k: i for i, k in enumerate(keys)})
    t = t.sort_values("si", kind="stable").drop(columns="si")
    lab = {k: l for k, l, _ in NP.STAGES_3B}
    t.insert(0, "Stage (plot label)", t.Stage.map(lab))
    cols = ["Stage (plot label)", "Stage", "Biosample", "Experiment", "bedMethyl file"] + \
           [f"{e} {s}" for e in ("X5", "E7", "E8") for s in ("mCpG", "CpGs", "median coverage")]
    Sheet("Fig3B", "Fig. 3B",
          "Mean CpG methylation at X5, E7 and E8 in five stages of the human differentiation series (ENCODE WGBS; one row "
          "per experiment; the plotted value is the mCpG column, bars are stage medians).",
          "paper_figures/data/Table_S20_methylation_differentiation.tsv = Supplementary Table 4A (new_panels.py fig_3b: five stages)",
          blocks=[(None, t[cols])])

    # Fig3C: new_panels.fig_3e
    h = pd.read_csv(PFDATA / "human_developmental_expression.tsv", sep="\t")
    h = h[h.label.isin(keys)].copy()
    h["si"] = h.label.map({k: i for i, k in enumerate(keys)})
    h = h.sort_values("si", kind="stable")
    h.insert(0, "Stage (plot label)", h.label.map(lab))
    Sheet("Fig3C", "Fig. 3C",
          "FGFR4 expression (TPM, log axis) in ENCODE RNA-seq of the same five human populations as panel B, one row per "
          "experiment (bars are stage medians); POU5F1, MYOD1 and TNNT2 are the lineage checks.",
          "paper_figures/data/human_developmental_expression.tsv (new_panels.py fig_3e)",
          blocks=[(None, h[["Stage (plot label)", "label", "term", "experiment", "file", "biosample",
                            "FGFR4", "POU5F1", "MYOD1", "TNNT2"]].rename(columns={"label": "stage",
                                                                                 "FGFR4": "FGFR4_TPM"}))])

    # Fig3D: figure_fetal_e8_tracks.py
    LO, HI, TSS = 177_070_000, 177_125_000, 177_086_914
    sigw = pd.read_csv(DERIVED / "T1_fgfr4_locus_signal_25bp.tsv", sep="\t")
    scale = pd.read_csv(DERIVED / "T1_cluster_scale.tsv", sep="\t")

    def grp(c):
        n = c.split(": ", 1)[1]
        if "myogenic progenitor" in n:
            return "Myogenic progenitors"
        if "myoblast" in n or "myocyte" in n:
            return "Myoblasts and myocytes"
        if "CM" in n:
            return "Cardiomyocytes"
        if "fibroblast" in n:
            return "Fibroblasts"
        if "smooth muscle" in n or "pericyte" in n:
            return "Smooth muscle and pericytes"
        return None
    scale["group"] = scale.cluster.map(grp)
    acc = pd.read_csv(DERIVED / "hdma_FGFR4_E8_accessibility_vs_expression.tsv", sep="\t")
    scale = scale.merge(acc[["cluster", "top_donor_share"]], on="cluster", how="left")
    scale = scale[scale.top_donor_share < 0.9].copy()
    GROUPS = ["Myogenic progenitors", "Myoblasts and myocytes", "Cardiomyocytes", "Fibroblasts",
              "Smooth muscle and pericytes"]
    out = {"chrom": "chr5", "bin_start_bp": sigw.bin_start.to_numpy(),
           "distance_from_FGFR4_TSS_kb (x)": (sigw.bin_start.to_numpy() + 12.5 - TSS) / 1000}
    for g_ in GROUPS:
        out[g_] = np.mean([sigw[r.file_stem].values / r.bg_p99 for r in scale[scale.group == g_].itertuples()], axis=0)
    tr = pd.DataFrame(out)
    nclu = scale.groupby("group").size()
    info = pd.DataFrame({"row": GROUPS, "n_clusters_averaged": [int(nclu[g_]) for g_ in GROUPS]})
    elem = literal_from_script(EPI_SCRIPTS / "figure_fetal_e8_tracks.py", "ELEM") if _has(EPI_SCRIPTS / "figure_fetal_e8_tracks.py", "ELEM") else None
    el = pd.DataFrame([(k, v[0], v[1]) for k, v in elem.items()], columns=["element", "start", "end"])
    Sheet("Fig3D", "Fig. 3D",
          "Human Development Multiome Atlas, chromatin accessibility over the FGFR4 locus (chr5:177,070,000-177,125,000), "
          "25-bp bins, each cluster divided by its local 99th percentile and averaged over the clusters of each of five groups "
          "(clusters with one donor contributing 90% or more of the cells excluded); x is the distance from the FGFR4 TSS "
          "(chr5:177,086,914).",
          "epigenomics/data/derived/T1_fgfr4_locus_signal_25bp.tsv, T1_cluster_scale.tsv, hdma_FGFR4_E8_accessibility_vs_expression.tsv (figure_fetal_e8_tracks.py)",
          blocks=[("Tracks", tr), ("Clusters averaged per row", info), ("Elements drawn (E8 shaded)", el)])

    # Fig3E: figure_fetal_e8_accessibility_vs_expression.py and ..._by_donor.py
    d = pd.read_csv(DERIVED / "hdma_FGFR4_E8_accessibility_vs_expression.tsv", sep="\t")
    d["cpm"] = d.pseudobulk_cp10k * 100

    def grp2(c):
        n = c.split(": ", 1)[1]
        for key, name in (("myogenic progenitor", "PAX3+ myogenic progenitors"), ("myoblast", "PAX7+ myoblasts"),
                          ("myocyte", "Myocytes"), ("CM", "Cardiomyocytes"), ("fibroblast", "Fibroblasts")):
            if key in n:
                return name
        if "smooth muscle" in n or "pericyte" in n:
            return "Smooth muscle and pericytes"
        return "Other cell types"
    d["cell_group"] = d.cluster.map(grp2)
    n_all = len(d)
    d = d[d.top_donor_share < 0.9].copy()
    r, p = stats.spearmanr(d.E8_rel, d.cpm)
    df = d[["cluster", "cell_group", "n_cells", "top_donor_share", "cpm", "E8_rel"]].rename(
        columns={"cpm": "FGFR4_expression_cpm (x)", "E8_rel": "E8_accessibility_normalized_ATAC (y)"})
    s1 = pd.DataFrame({"quantity": ["clusters plotted", "clusters excluded (top_donor_share >= 0.9)",
                                    "Spearman r (E8 accessibility vs FGFR4 cpm)", "Spearman P"],
                       "value": [len(d), n_all - len(d), r, p]})
    Sheet("Fig3E_clusters", "Fig. 3E",
          "(left) Human Development Multiome Atlas: E8 accessibility (normalized ATAC signal) against FGFR4 expression (counts "
          "per million) for each cell cluster; clusters dominated by one donor excluded; Spearman correlation across the "
          "plotted clusters.",
          "epigenomics/data/derived/hdma_FGFR4_E8_accessibility_vs_expression.tsv (figure_fetal_e8_accessibility_vs_expression.py)",
          blocks=[("Clusters", df), ("Summary", s1)])

    u = pd.read_csv(DERIVED / "hdma_FGFR4_E8_by_cluster_donor.tsv", sep="\t")
    cl = pd.read_csv(DERIVED / "hdma_FGFR4_E8_accessibility_vs_expression.tsv", sep="\t")[
        ["cid", "cluster", "top_donor_share"]].rename(columns={"cluster": "label", "cid": "cluster"})
    u = u.merge(cl, on="cluster")
    u["donor"] = u["sample"].str.split("_").str[0]
    n0 = len(u)
    u = u[(u.top_donor_share < 0.9) & (u.n_cells >= 100) & (u.win_frags >= 1000)].copy()
    u["cell_group"] = u.label.map(grp2)
    per = []
    for dn, s in u.groupby("donor"):
        if len(s) >= 5:
            per.append((dn, len(s), stats.spearmanr(s.E8_frac, s.cpm)[0], stats.spearmanr(s.E16_frac, s.cpm)[0]))
    per = pd.DataFrame(per, columns=["donor", "n_cluster_donor_points", "spearman_rho_E8", "spearman_rho_E16"])
    npos = int((per.spearman_rho_E8 > 0).sum())
    df = u[["donor", "sample", "label", "cell_group", "n_cells", "win_frags", "cpm", "E8_frac"]].rename(
        columns={"label": "cluster", "cpm": "FGFR4_expression_cpm (x)",
                 "E8_frac": "E8_accessibility_fragments_per_1000_in_locus (y)"})
    s2 = pd.DataFrame({"quantity": ["points plotted", "points excluded", "donors with >= 5 points",
                                    "median within-donor Spearman rho (E8)", "donors with rho > 0"],
                       "value": [len(u), n0 - len(u), len(per), float(per.spearman_rho_E8.median()), npos]})
    Sheet("Fig3E_donors", "Fig. 3E",
          "(right) Each point is one cell cluster in one donor: E8 accessibility (fragments per 1,000 in the locus) against "
          "FGFR4 expression (counts per million); clusters dominated by one donor, with fewer than 100 cells or fewer than 1,000 "
          "locus fragments in that donor are excluded; within-donor Spearman correlations.",
          "epigenomics/data/derived/hdma_FGFR4_E8_by_cluster_donor.tsv, hdma_FGFR4_E8_accessibility_vs_expression.tsv (figure_fetal_e8_accessibility_vs_expression_by_donor.py)",
          blocks=[("Points", df), ("Within-donor Spearman correlations", per), ("Summary", s2)])


def _has(path, name):
    try:
        literal_from_script(path, name)
        return True
    except KeyError:
        return False


# ---------------------------------------------------------------------------
# Figure 4
# ---------------------------------------------------------------------------
def build_fig4():
    DONOR = pd.read_csv(DERIVED / "cohort_histone_by_donor.tsv", sep="\t")
    MIN_N = 30
    rows = []
    for mark, gene in [("H3K27ac", "FGFR4"), ("H3K27me3", "FGFR4"), ("H3K27ac", "MYH7"), ("H3K27me3", "MYH7")]:
        for ct, lab in (("Fibroblast", "fibroblast"), ("SM", "SMC"), ("vCM", "vCM")):
            s = DONOR[(DONOR["mark"] == mark) & (DONOR.cell_type == ct) & (DONOR.n_nuclei >= MIN_N)]
            for r in s.itertuples():
                rows.append((gene, mark, lab, r.donor, r.condition, r.n_nuclei, getattr(r, gene)))
    df = pd.DataFrame(rows, columns=["gene", "mark", "cell_type", "donor", "condition", "n_nuclei",
                                     "signal_per_10^4_fragments (y, log axis)"])
    med = (df.groupby(["gene", "mark", "cell_type"], sort=False)["signal_per_10^4_fragments (y, log axis)"]
           .agg(["count", "median"]).reset_index()
           .rename(columns={"count": "n_donors", "median": "median (bar)"}))
    Sheet("Fig4A", "Fig. 4A",
          "Histone signal per donor (counts per 10^4 fragments over the two 15-kb bins spanning each gene) in fibroblasts, "
          "smooth muscle cells (SMC) and ventricular cardiomyocytes (vCM) for FGFR4 and MYH7, H3K27ac and H3K27me3; one row "
          "per donor and cell type with at least 30 nuclei; bars are medians.",
          "epigenomics/data/derived/cohort_histone_by_donor.tsv (paper_figures/figure_4.py draw_a; SMC added as plotted in the final panel)",
          blocks=[("Per donor", df), ("Medians", med)])

    Sheet("Fig4B", "Fig. 4B", "", "", reuse="Fig4b")
    Sheet("Fig4C", "Fig. 4C", "", "", reuse="Fig4c")
    Sheet("Fig4D", "Fig. 4D", "", "", reuse="Fig4d")
    # Fig4E: figure_4.py draw_e; multiome donors with RNA and snATAC data that have an echocardiogram
    clin = pd.read_csv(DERIVED / "cohort_clinical.tsv", sep="\t", index_col=0)
    rna = pd.read_csv(DERIVED / "cohort_rna_vcm_by_donor.tsv", sep="\t").set_index("donor")
    atac = pd.read_csv(DERIVED / "cohort_atac_by_donor.tsv", sep="\t")
    pt = clin.join(rna[["n_nuclei", "FGFR4_k", "PTH1R"]].rename(columns={"n_nuclei": "rna_n", "PTH1R": "PTH1R_pct"}))
    pt = pt.join(atac[atac.cell_type == "vCM"].set_index("donor")[["FGFR4_E7_E8"]].rename(columns={"FGFR4_E7_E8": "FGFR4_enh"}))
    pt = pt[pt.rna_n.notna() & pt.FGFR4_enh.notna()]
    pt["flag"] = (pt.eGFR < 60) & pt.LVH
    sub = pt.dropna(subset=["LVMI_g_m2", "RWT"])
    df = pd.DataFrame({"donor": sub.index, "sex": sub.sex.values, "HF_etiology": sub.HF_etiology.values,
                       "marker (circle = non-ischaemic, square = ischaemic)":
                           np.where(sub.HF_etiology.str.startswith("Non"), "circle", "square"),
                       "eGFR (colour)": sub.eGFR.values, "LVEDD_cm (marker size)": sub.LVEDD_cm.values,
                       "LVMI_g_m2 (x)": sub.LVMI_g_m2.values, "RWT (y)": sub.RWT.values,
                       "LVH_threshold_g_m2": sub.LVH_threshold_g_m2.values, "LVH": sub.LVH.values,
                       "geometry": sub.geometry.values, "eGFR_below_60_and_LVH (dark outline, labelled)": sub.flag.values})
    thr = pd.DataFrame({"quantity": ["LVH threshold, men (g/m2)", "LVH threshold, women (g/m2)",
                                     "relative wall thickness above which geometry is concentric"],
                        "value": [cohort.LVH_THRESHOLD["Male"], cohort.LVH_THRESHOLD["Female"], cohort.RWT_CONCENTRIC]})
    Sheet("Fig4E", "Fig. 4E",
          "Heart-failure donors of the multiome cohort with an echocardiogram (15 of the 17 donors of panel F) in the geometry "
          "plane: relative wall thickness against LV mass index calculated from linear dimensions; circles non-ischaemic, "
          "squares ischaemic, colour eGFR, size LV end-diastolic diameter; DTX093, DTX060 and DTX087 (eGFR < 60 and LVH) "
          "are labelled and the two women (DTX065, DTX089) are marked.",
          "epigenomics/data/derived/cohort_clinical.tsv, cohort_rna_vcm_by_donor.tsv, cohort_atac_by_donor.tsv (paper_figures/figure_4.py draw_e)",
          blocks=[("Per donor", df), ("Thresholds", thr)])
    Sheet("Fig4F", "Fig. 4F", "", "", reuse="Fig4f")


# ---------------------------------------------------------------------------
# Figure 5
# ---------------------------------------------------------------------------
STUDY = "65badd7a-9262-4fd1-9ce2-eb5dc0ca8039"


def build_fig5():
    for n, o in zip("ABCDE", ["Fig5a", "Fig5b", "Fig5c", "Fig5d", "Fig5e"]):
        Sheet(f"Fig5{n}", f"Fig. 5{n}", "", "", reuse=o)

    # Fig5F: panel_pth1r_induction.py
    a = pd.read_csv(PFDATA / "sc_cm_ambient_panel.tsv", sep="\t")
    b = a[(a.gene == "PTH1R") & (a.n_cells >= 50) & (a.dataset == STUDY)].copy()
    b["group"] = np.where(b.disease == "normal", "non-failing", "non-ischaemic cardiomyopathy")
    b["g_i"] = (b.group != "non-failing").astype(int)   # non-failing first
    b = b.sort_values(["g_i", "pct_pos"]).drop(columns="g_i")
    nf, cm = b[b.group == "non-failing"].pct_pos, b[b.group != "non-failing"].pct_pos
    p = stats.mannwhitneyu(cm, nf).pvalue
    df = b[["group", "disease", "donor", "n_cells", "n_pos", "pct_pos"]].rename(
        columns={"n_cells": "cardiomyocytes_counted (point size)", "pct_pos": "pct_nuclei_with_PTH1R (y, log axis)"})
    summ = pd.DataFrame({"quantity": ["donors, non-failing", "donors, non-ischaemic cardiomyopathy",
                                      "median %, non-failing", "median %, non-ischaemic cardiomyopathy",
                                      "fold change of medians", "two-sided Mann-Whitney P (donor level)"],
                         "value": [len(nf), len(cm), float(nf.median()), float(cm.median()),
                                   float(cm.median() / nf.median()), float(p)]})
    Sheet("Fig5F", "Fig. 5F",
          "PTH1R (CELLxGENE Census dataset 65badd7a, Reichart et al. 2022): percentage of cardiomyocyte nuclei with a PTH1R "
          "transcript per donor, non-failing (6 donors) against non-ischaemic cardiomyopathy (60 donors), donors with at least "
          "50 cardiomyocytes; point size is the number of cardiomyocytes; bars are medians.",
          "paper_figures/data/sc_cm_ambient_panel.tsv (panel_pth1r_induction.py)",
          blocks=[("Per donor", df), ("Summary", summ)])

    # Fig5G, SuppFig6C, SuppFig6D: figure_pth1r_expression_ckd_lvh.py
    RNA = pd.read_csv(DERIVED / "cohort_rna_vcm_by_donor.tsv", sep="\t").set_index("donor")
    CLIN = pd.read_csv(DERIVED / "cohort_clinical.tsv", sep="\t").set_index("donor")
    d = RNA.join(CLIN[["LVH", "geometry"]])
    d["failing"] = d.band != "non-failing"
    d["low"] = d.eGFR < 60
    d["echo"] = d.failing & d.geometry.notna() & (d.geometry != "no echo")
    d["LVH"] = d.LVH.eq(True)
    for gene in ("PTH1R", "FGFR1"):
        d[gene + "_k"] = (d[gene] * d.n_nuclei / 100).round().astype(int)
    THREE = ["DTX060", "DTX087", "DTX093"]
    NF = list(d.index[~d.failing]); HI = list(d.index[d.failing & ~d.low]); LO = list(d.index[d.failing & d.low])
    e = d[d.echo]
    NEITHER = list(e.index[~e.low & ~e.LVH]); LVH_ONLY = list(e.index[~e.low & e.LVH])
    LOW_ONLY = list(e.index[e.low & ~e.LVH]); BOTH = list(e.index[e.low & e.LVH])
    assert sorted(BOTH) == THREE

    def mwu(x, y, gene):
        return stats.mannwhitneyu(d.loc[x, gene], d.loc[y, gene]).pvalue

    def per_donor(groups, names, gene):
        rows = []
        for gi, (idx, nm) in enumerate(zip(groups, names)):
            for donor in d.loc[idx].sort_values(gene).index:
                r = d.loc[donor]
                lo, hi = wilson(r[gene + "_k"], r.n_nuclei)
                rows.append((nm, donor, r.band, r.eGFR, bool(r.LVH), int(r.n_nuclei), int(r[gene + "_k"]),
                             r[gene], lo, hi, "filled red" if donor in ("DTX060", "DTX087") else
                             ("open red" if donor == "DTX093" else "grey")))
        return pd.DataFrame(rows, columns=["group", "donor", "eGFR_band", "eGFR", "LVH", "vCM_nuclei",
                                           f"{gene}_positive_nuclei", f"{gene}_pct_positive (point)",
                                           "wilson_95_low_pct (whisker)", "wilson_95_high_pct (whisker)",
                                           "marker"])

    def group_summary(groups, names, gene):
        return pd.DataFrame({"group": names, "n_donors": [len(i) for i in groups],
                             f"median_{gene}_pct (bar)": [float(d.loc[i, gene].median()) for i in groups],
                             "pooled_positive_nuclei": [int(d.loc[i, gene + "_k"].sum()) for i in groups],
                             "pooled_nuclei": [int(d.loc[i, "n_nuclei"].sum()) for i in groups],
                             "pooled_pct": [100 * d.loc[i, gene + "_k"].sum() / d.loc[i, "n_nuclei"].sum() for i in groups]})
    names3 = ["non-failing", "failing, eGFR >= 60", "failing, eGFR < 60"]
    g3 = [NF, HI, LO]
    pv = lambda gene: pd.DataFrame({"comparison": ["non-failing vs failing eGFR >= 60", "failing eGFR >= 60 vs < 60"],
                                    "two-sided Mann-Whitney P (donor level)": [mwu(NF, HI, gene), mwu(HI, LO, gene)]})
    Sheet("Fig5G", "Fig. 5G",
          "PTH1R, Xie et al. multiome cohort: percentage of ventricular cardiomyocyte nuclei with a transcript per donor with its "
          "95% Wilson interval, non-failing (10), failing eGFR >= 60 (7) and failing eGFR < 60 (10); DTX060 and DTX087 (filled) "
          "and DTX093 (open) are eGFR < 60 with left ventricular hypertrophy; bars are medians.",
          "epigenomics/data/derived/cohort_rna_vcm_by_donor.tsv, cohort_clinical.tsv (figure_pth1r_expression_ckd_lvh.py panel a)",
          blocks=[("Per donor", per_donor(g3, names3, "PTH1R")), ("Groups", group_summary(g3, names3, "PTH1R")),
                  ("Tests", pv("PTH1R"))])

    # SuppFig6C, SuppFig6D
    g4 = [NEITHER, LVH_ONLY, LOW_ONLY, BOTH]
    names4 = ["neither", "LVH only", "eGFR < 60 only", "eGFR < 60 and LVH"]
    Sheet("SuppFig6C", "Supplementary Fig. 6C",
          "PTH1R, failing hearts of the multiome cohort with an echocardiogram (15 donors): percentage of ventricular "
          "cardiomyocyte nuclei with a transcript per donor with its 95% Wilson interval, by presence of eGFR < 60 and of left "
          "ventricular hypertrophy (LVH); bars are medians.",
          "epigenomics/data/derived/cohort_rna_vcm_by_donor.tsv, cohort_clinical.tsv (figure_pth1r_expression_ckd_lvh.py panel b)",
          blocks=[("Per donor", per_donor(g4, names4, "PTH1R")), ("Groups", group_summary(g4, names4, "PTH1R")),
                  ("Test", pd.DataFrame({"comparison": ["neither vs eGFR < 60 and LVH"],
                                         "two-sided Mann-Whitney P (donor level)": [mwu(NEITHER, BOTH, "PTH1R")]}))])
    Sheet("SuppFig6D", "Supplementary Fig. 6D",
          "FGFR1 in the same nuclei and groups as Fig. 5G: percentage of ventricular cardiomyocyte nuclei with a transcript per "
          "donor with its 95% Wilson interval; bars are medians.",
          "epigenomics/data/derived/cohort_rna_vcm_by_donor.tsv, cohort_clinical.tsv (figure_pth1r_expression_ckd_lvh.py panel c)",
          blocks=[("Per donor", per_donor(g3, names3, "FGFR1")), ("Groups", group_summary(g3, names3, "FGFR1")),
                  ("Tests", pv("FGFR1"))])


def build_supp_pth1r_controls():
    # SuppFig6A, SuppFig6B: panel_pth1r_controls.py
    a = pd.read_csv(PFDATA / "sc_cm_ambient_panel.tsv", sep="\t")
    a = a[(a.n_cells >= 50) & (a.dataset == STUDY)].copy()
    a["group"] = np.where(a.disease == "normal", "non-failing", "non-ischaemic cardiomyopathy")
    GENES = ["DCN", "RGS5", "NOTCH3", "PTH1R", "ALB"]
    x = a[a.gene.isin(GENES)].copy()
    x["gi"] = x.gene.map({g: i for i, g in enumerate(GENES)})
    x["g_i"] = (x.group != "non-failing").astype(int)   # non-failing first
    x = x.sort_values(["gi", "g_i", "donor"]).drop(columns="g_i")
    df = x[["gene", "group", "disease", "donor", "n_cells", "n_pos", "pct_pos"]].rename(
        columns={"n_cells": "cardiomyocytes_counted (point size)",
                 "pct_pos": "pct_nuclei_with_transcript (y, log axis; zero drawn at 0.004)"})
    med = (x.groupby(["gene", "group"]).pct_pos.agg(["count", "median"]).reset_index()
           .assign(gi=lambda t: t.gene.map({g: i for i, g in enumerate(GENES)}))
           .sort_values(["gi", "group"]).drop(columns="gi")   # alphabetical = non-failing first
           .rename(columns={"count": "n_donors", "median": "median_pct (bar)"}))
    Sheet("SuppFig6A", "Supplementary Fig. 6A",
          "Cardiomyocyte nuclei with a transcript (%) per donor for DCN, RGS5, NOTCH3, PTH1R (highlighted) and ALB, "
          "non-failing (6 donors) against non-ischaemic cardiomyopathy (60 donors), same dataset and donors as Fig. 5F.",
          "paper_figures/data/sc_cm_ambient_panel.tsv (panel_pth1r_controls.py panel a)",
          blocks=[("Per donor", df), ("Medians", med)])
    dep = a.groupby(["donor", "group"], as_index=False).median_raw_sum.first()
    dep = dep.sort_values(["group", "donor"]).rename(   # non-failing first
       
        columns={"median_raw_sum": "median_library_size_counts_per_nucleus (y, log axis)"})
    dm = (dep.groupby("group", sort=False)["median_library_size_counts_per_nucleus (y, log axis)"]
          .agg(["count", "median"]).reset_index().rename(columns={"count": "n_donors", "median": "median (bar)"}))
    Sheet("SuppFig6B", "Supplementary Fig. 6B",
          "Median library size (counts per nucleus) per donor, non-failing (6 donors) against non-ischaemic cardiomyopathy "
          "(60 donors); bars are medians.",
          "paper_figures/data/sc_cm_ambient_panel.tsv (panel_pth1r_controls.py panel b)",
          blocks=[("Per donor", dep), ("Medians", dm)])


# ---------------------------------------------------------------------------
# Supplementary figures
# ---------------------------------------------------------------------------
def build_supp():
    # SuppFig1E: figure5.py panel_c; Chaffin by disease, seven genes
    c = pd.read_csv(SCTAB / "vcm_chaffin_by_disease.csv")
    genes = ["FGFR1", "FGFR2", "FGFR3", "KLB", "KL", "FGFR4", "FGF23"]
    lab = {"non-failing": "Non-failing", "normal": "Non-failing", "hypertrophic cardiomyopathy": "HCM",
           "dilated cardiomyopathy": "DCM"}
    order = ["dilated cardiomyopathy", "hypertrophic cardiomyopathy", "normal"]
    c = c.set_index("disease__ontology_label").loc[order].reset_index()
    cols = ["disease__ontology_label", "n_nuclei"]
    for g in genes:
        cols += [f"{g}_pct", f"{g}_mean"]
    df = c[cols].copy()
    df.insert(0, "row_label", df.disease__ontology_label.map(lab))
    df = df.rename(columns={"disease__ontology_label": "disease_state"})
    Sheet("SuppFig1E", "Supplementary Fig. 1E",
          "Single study (Chaffin et al. 2022), ventricular cardiomyocytes by disease state: percentage of nuclei with a "
          "transcript (dot size) and mean normalized expression (colour) for FGFR1, FGFR2, FGFR3, KLB, KL, FGFR4 and FGF23.",
          "outputs/single_cell/tables/vcm_chaffin_by_disease.csv (figures/figure5.py panel_c; 'normal' is labelled Non-failing)",
          blocks=[(None, df)])

    # SuppFig1F: figure_proteomics_cell_type_proteome.py
    d = pd.read_csv(DERIVED / "dvp_FGFR_KL_PTH1R_by_cell_type.tsv", sep="\t")
    src = (EPI_SCRIPTS / "figure_proteomics_cell_type_proteome.py").read_text()
    GENES = literal_from_script(EPI_SCRIPTS / "figure_proteomics_cell_type_proteome.py", "GENES")
    GR = literal_from_script(EPI_SCRIPTS / "figure_proteomics_cell_type_proteome.py", "GR")
    NAMES = literal_from_script(EPI_SCRIPTS / "figure_proteomics_cell_type_proteome.py", "NAMES")
    nice = {"cd4 t-cells": "CD4 T cells", "cd8 t-cells": "CD8 T cells", "b-cells": "B cells",
            "capillaries": "Heart capillaries", "smooth muscle cells": "Vascular smooth muscle"}
    rows = []
    for gi, g in enumerate(GENES):
        s = d[d.gene == g].set_index("cell_type")
        for grp_name, cs in GR:
            for c_ in cs:
                v = s.pct.get(c_, np.nan)
                rows.append((NAMES.get(g, g), g, grp_name, nice.get(c_, c_[0].upper() + c_[1:]), c_,
                             s.intensity.get(c_, np.nan), v))
    df = pd.DataFrame(rows, columns=["row_label", "gene", "cell_type_group", "cell_type", "cell_type_dvp_label",
                                     "intensity", "abundance_percentile_within_cell_type (colour)"])
    Sheet("SuppFig1F", "Supplementary Fig. 1F",
          "Human Protein Atlas Deep Visual Proteomics: abundance of the receptor proteins in 26 cell types grouped by tissue "
          "(colour is the percentile of the protein among those quantified in that cell type; an empty value is a protein "
          "not measured, drawn as a small grey dot). One row per protein and cell type.",
          "epigenomics/data/derived/dvp_FGFR_KL_PTH1R_by_cell_type.tsv (figure_proteomics_cell_type_proteome.py; skeletal myofibers not drawn)",
          blocks=[(None, df)])

    # SuppFig1G
    sc = pd.read_csv(DERIVED / "sc_condition_detection.tsv", sep="\t")
    classes = [("Cardiomyocyte", "cardiomyocyte"), ("Fibroblast", "fibroblast"), ("Mural (pericyte, SMC)", "mural")]
    short = literal_from_script(EPI_SCRIPTS / "figure_1_silence.py", "SHORT")
    order = (sc[sc.cls == "Cardiomyocyte"][["disease", "n_cells"]].drop_duplicates()
             .sort_values("n_cells", ascending=False).disease.tolist())
    x = sc[(sc.gene == "FGFR4") & sc.cls.isin([c for c, _ in classes]) & sc.disease.isin(order)].copy()
    x["ci"] = x.cls.map({c: i for i, (c, _) in enumerate(classes)})
    x["di"] = x.disease.map({d_: i for i, d_ in enumerate(order)})
    x = x.sort_values(["ci", "di"])
    x["class_plot"] = x.cls.map(dict(classes))
    x["condition_plot"] = x.disease.map(short)
    df = x[["gene", "class_plot", "cls", "condition_plot", "disease", "n_cells", "n_pos", "pct_pos", "mean_counts",
            "n_donors"]].rename(columns={"cls": "census_cell_class", "disease": "census_disease",
                                         "pct_pos": "pct_pos (y, log axis)"})
    Sheet("SuppFig1G", "Supplementary Fig. 1G",
          "CZ CELLxGENE Census, FGFR4 only (the FGFR4 panel of Fig. 1E): cells with at least one count (%) in cardiomyocytes, "
          "fibroblasts and mural cells across the 11 cardiac conditions.",
          "epigenomics/data/derived/sc_condition_detection.tsv (figure_1_silence.py panel a)", blocks=[(None, df)])

    # SuppFig2
    Sheet("SuppFig2A", "Supplementary Fig. 2A", "", "", reuse="SuppFig4a")
    Sheet("SuppFig2A_mCpG", "Supplementary Fig. 2A", "", "", reuse="SuppFig4a_mCpG")
    t = pd.read_csv(PFDATA / "Table_S22A_mouse_methylation.tsv", sep="\t")
    col = [c for c in t.columns if c.startswith("E8") and "desert" in c][0]
    t = t.assign(day=t["Stage"].map(NP._day))
    t = t[t["day"].isin(NP.DAYS) & t["Tissue"].isin(NP.TISSUE)].sort_values(["Tissue", "day"])
    df = t[["Part", "Tissue", "Stage", "Experiment", "File", "E8 mCpG", "E8 CpGs", "gene desert mCpG",
            "gene desert CpGs", col]].rename(columns={col: "E8 minus gene desert (y)"})
    Sheet("SuppFig2B", "Supplementary Fig. 2B",
          "Mouse WGBS: E8 candidate interval methylation minus matched gene-desert methylation in heart and limb at embryonic "
          "days 10.5-15.5 (one experiment per tissue and stage).",
          "paper_figures/data/Table_S22A_mouse_methylation.tsv = Supplementary Table 5A (new_panels.py fig_3c)",
          blocks=[(None, df)])
    t = pd.read_csv(PFDATA / "Table_S22C_mouse_expression.tsv", sep="\t")
    t = t.assign(day=t["Stage"].map(NP._day))
    t = t[t["day"].isin(NP.DAYS) & t["Tissue"].isin(NP.TISSUE) & (t["Series"] == "ENCODE fetal time course")]
    t = t.sort_values(["Tissue", "day"])
    Sheet("SuppFig2C", "Supplementary Fig. 2C",
          "Mouse Fgfr4 expression (TPM) in heart and limb at embryonic days 10.5-15.5, ENCODE poly(A) RNA-seq fetal time course.",
          "paper_figures/data/Table_S22C_mouse_expression.tsv = Supplementary Table 5C (new_panels.py fig_3d)",
          blocks=[(None, t[["Part", "Tissue", "Stage", "Biosample", "Experiment", "File", "Fgfr4 TPM", "Series"]])])

    # SuppFig3
    for n, o in zip("ABCD", ["SuppFig5a", "SuppFig5b", "SuppFig5c", "SuppFig5d"]):
        Sheet(f"SuppFig3{n}", f"Supplementary Fig. 3{n}", "", "", reuse=o)
    # SuppFig4, SuppFig5
    for n, o in zip("ABC", ["SuppFig6a", "SuppFig6b", "SuppFig6c"]):
        Sheet(f"SuppFig4{n}", f"Supplementary Fig. 4{n}", "", "", reuse=o)
    for n, o in zip("ABCDEF", ["SuppFig7a", "SuppFig7b", "SuppFig7c", "SuppFig7d", "SuppFig7e", "SuppFig7f"]):
        Sheet(f"SuppFig5{n}", f"Supplementary Fig. 5{n}", "", "", reuse=o)


# ---------------------------------------------------------------------------
# SuppFig1A-D and SuppFig1H
# ---------------------------------------------------------------------------
S1_PANELS = {   # panel: (title, tick values left to right, groups bottom to top, sorted alphabetically)
    "A": ("by constituent study", [0.05 * i for i in range(1, 9)],
          ["Chaffin", "Kanemaru", "Koenig", "Kuppe", "Litvinukova", "Reichart", "Simonson.ARVC", "Simonson.ICM", "Tucker"]),
    "B": ("by library chemistry", [0.05 * i for i in range(1, 9)],
          ["10x 3' v2", "10x 3' v3", "10x 5' v1", "10x multiome"]),
    "C": ("by cardiac region", [0.1 * i for i in range(1, 10)],
          ["apex of heart", "atrioventricular node", "heart left ventricle", "heart right ventricle",
           "interventricular septum", "left cardiac atrium", "right cardiac atrium", "sinoatrial node"]),
    "D": ("by disease state", [0.05 * i for i in range(0, 8)],
          ["acute myocardial infarction", "arrhythmogenic right ventricular cardiomyopathy", "coronary artery disorder",
           "dilated cardiomyopathy", "hypertrophic cardiomyopathy", "myocardial ischemia", "normal"]),
}


def build_s1_atlas_dots():
    """SuppFig1A-D: FGFR4 and FGF23 detection (% of all nuclei) by study, chemistry, region and disease.

    Read from by_study/by_chemistry/by_region/by_disease.csv in outputs/single_cell/tables (all 2,479,674
    nuclei of the atlas). If they are absent, values are read from the marker positions in the figure SVG
    and the sheet says so.
    """
    files = {"A": "by_study.csv", "B": "by_chemistry.csv", "C": "by_region.csv", "D": "by_disease.csv"}
    if all((SCTAB / f).exists() for f in files.values()):
        for letter, (ttl, tvals, groups) in S1_PANELS.items():
            t = pd.read_csv(SCTAB / files[letter])
            key = t.columns[0]
            t = t[t.gene.isin(["FGFR4", "FGF23"])]
            assert sorted(t[key].unique()) == sorted(groups), (letter, sorted(t[key].unique()))
            w = t.pivot(index=key, columns="gene", values=["n_detected", "detection_pct"])
            n = t.drop_duplicates(key).set_index(key).n_cells
            df = pd.DataFrame({"group (bottom to top as drawn)": groups,
                               "n_nuclei": [int(n[g]) for g in groups],
                               "FGFR4_n_detected": [int(w[("n_detected", "FGFR4")][g]) for g in groups],
                               "FGFR4_nuclei_detected_pct (red circle)": [w[("detection_pct", "FGFR4")][g] for g in groups],
                               "FGF23_n_detected": [int(w[("n_detected", "FGF23")][g]) for g in groups],
                               "FGF23_nuclei_detected_pct (grey square)": [w[("detection_pct", "FGF23")][g] for g in groups]})
            Sheet(f"SuppFig1{letter}", f"Supplementary Fig. 1{letter}",
                  f"HeartMap atlas, all nuclei, {ttl}: percentage of nuclei with an FGFR4 transcript (red circles) and with an "
                  "FGF23 transcript (grey squares, negative reference).",
                  f"outputs/single_cell/tables/{files[letter]} (figures/figureS3.py)",
                  blocks=[(None, df)])
        return
    if not S1_SVG.exists():
        print(f"WARNING: {S1_SVG} not found; SuppFig1A-D not written", file=sys.stderr)
        return
    svg = S1_SVG.read_text()
    circles = [(float(a), float(b) - 1.46) for a, b in re.findall(r'<path class="st482" d="M([-\d.]+),([-\d.]+)c', svg)]
    squares = [(float(a) + 1.46, float(b) + 1.46) for a, b in re.findall(
        r'<rect class="st606" x="([-\d.]+)" y="([-\d.]+)" width="2.92" height="2.92"', svg)]
    ticks = [(float(x1), float(y1)) for x1, y1, x2, y2 in re.findall(
        r'<line class="st161" x1="([-\d.]+)" y1="([-\d.]+)" x2="([-\d.]+)" y2="([-\d.]+)"', svg)]
    # Tick marks come in runs of 8 or 9 on one baseline y; panels run A, B, C, D in the file.
    runs = {}
    for x, y in ticks:
        runs.setdefault(y, []).append(x)
    boxes = {"A": (0, 260, 0, 115), "B": (300, 520, 0, 115), "C": (0, 260, 115, 245), "D": (300, 520, 115, 260)}
    for letter, (ttl, tvals, groups) in S1_PANELS.items():
        x0, x1, y0, y1 = boxes[letter]
        base = [(y, sorted(xs)) for y, xs in runs.items() if all(x0 < x < x1 for x in xs) and y0 < y < y1]
        assert len(base) == 1, (letter, base)
        by, txs = base[0]
        assert len(txs) == len(tvals), (letter, txs)
        slope, icpt = np.polyfit(txs, tvals, 1)
        assert np.allclose(np.polyval([slope, icpt], txs), tvals, atol=1e-3)
        val = lambda x: slope * x + icpt
        pick = lambda pts: sorted([p for p in pts if x0 < p[0] < x1 and y0 < p[1] < by], key=lambda p: -p[1])
        c, q = pick(circles), pick(squares)
        assert len(c) == len(q) == len(groups), (letter, len(c), len(q), len(groups))
        rows = []
        for g, (cx, cy), (qx, qy) in zip(groups, c, q):
            assert abs(cy - qy) < 0.3, (letter, g, cy, qy)
            rows.append((g, round(val(cx), 4), round(val(qx), 4)))
        df = pd.DataFrame(rows, columns=["group (bottom to top as drawn)", "FGFR4_nuclei_detected_pct (red circle)",
                                         "FGF23_nuclei_detected_pct (grey square)"])
        Sheet(f"SuppFig1{letter}", f"Supplementary Fig. 1{letter}",
              f"HeartMap atlas, all nuclei, {ttl}: percentage of nuclei with an FGFR4 transcript (red circles) and with an "
              "FGF23 transcript (grey squares, negative reference). VALUES READ FROM THE FIGURE, not from the table.",
              "Supplementary_Figure_1.svg: marker centres converted with the x-axis tick marks (figures/figureS3.py draws these "
              "from single_cell/03_analyse.py tables by_study/by_chemistry/by_region/by_disease.csv, which need the atlas and are "
              "not in the repository snapshot); replace with the table values when available",
              blocks=[(None, df)])


def build_s1h_mouse():
    """SuppFig1H: mouse dot plot, 8 cell types x 13 genes, from the mouse pipeline's detection_by_celltype.csv."""
    ct = {"Ventricular cardiomyocytes": "Cardiomyocytes", "Endothelial": "Endothelial", "Fibroblasts": "Fibroblasts",
          "Myeloid": "Myeloid", "Pericytes": "Pericytes", "Lymphatic endothelial": "Lymphatic EC",
          "Mesothelial": "Mesothelial", "Neuronal/glial": "Neural/glial"}
    genes = ["Fgfr1", "Fgfr2", "Fgfr3", "Fgfr4", "Kl", "Klb", "Fgf23", "Pth1r", "Pth2r", "Vdr", "Casr", "Slc20a1", "Slc20a2"]
    d = pd.read_csv(PFDATA / "detection_by_celltype.csv")
    d = d[d.cell_type.isin(ct) & d.gene.isin(genes)].copy()
    assert len(d) == len(ct) * len(genes), len(d)
    d["ci"] = d.cell_type.map({k: i for i, k in enumerate(ct)}); d["gi"] = d.gene.map({k: i for i, k in enumerate(genes)})
    d = d.sort_values(["ci", "gi"]).drop(columns=["ci", "gi"])
    d["cell_type"] = d.cell_type.map(ct)
    d = d[["cell_type", "gene", "n_nuclei", "n_detected", "detection_pct", "mean_log1p_cp10k"]]
    d = d.rename(columns={"detection_pct": "nuclei_with_transcript_pct (dot size)",
                          "mean_log1p_cp10k": "mean_log1p_CP10k (colour)"})
    Sheet("SuppFig1H", "Supplementary Fig. 1H",
          "Mouse left ventricle (eight mice pooled): percentage of nuclei with a transcript (dot size) and mean log1p(CP10k) "
          "(colour) by cell type, for the cell types with at least 50 nuclei.",
          "paper_figures/data/detection_by_celltype.csv (mouse_snrnaseq/mouse_fgf_receptors_PMID40651984.py)",
          blocks=[(None, d)])


def main():
    build_fig1()
    build_fig2()
    build_fig3()
    build_fig4()
    build_fig5()
    build_supp_pth1r_controls()
    build_supp()
    build_s1_atlas_dots()
    build_s1h_mouse()
    # Main figures, then supplementary, in panel order.
    def key(s):
        m = re.match(r"(Fig|SuppFig)(\d)([A-H])(.*)", s.name)
        return (m.group(1) == "SuppFig", int(m.group(2)), m.group(3), m.group(4) != "", m.group(4))
    SHEETS.sort(key=key)
    wb = Workbook()
    wb.remove(wb.active)
    ws = wb.create_sheet("README")
    ws.append(["Source Data: Epigenomic restriction of the drug target FGFR4 in human heart muscle"])
    ws.append([])
    ws.append(["One sheet (or one named group of sheets) per figure panel. Row 1 of a sheet says what is "
               "plotted, row 2 gives the source, then the values."])
    ws.append(["Panels of the clinical cohort (Fig. 5A-E, Supplementary Fig. 5) hold summary values only (counts, histogram bins, "
               "estimates with confidence intervals); no sheet holds values for individual participants of that cohort."])
    ws.append(["Genome-track panels give binned signal; ENCODE accessions are in Supplementary Table 11."])
    ws.append([])
    ws.append(["Sheet", "Panel", "Panel description", "Source"])
    for c in ws[ws.max_row]:
        c.font = BOLD
    for s in SHEETS:
        if s.reuse:
            first = old_wb()[s.reuse]["A1"].value
            desc = PREFIX.sub("", first).strip()
            src = old_wb()[s.reuse]["A2"].value.replace("Source: ", "")
        else:
            desc, src = s.desc, s.source
        ws.append([s.name, s.panel, desc, src])
    ws.freeze_panes = "A8"
    for s in SHEETS:
        write_sheet(wb, s)
    wb.save(OUT)
    print(f"wrote {OUT} with {len(wb.sheetnames)} sheets")
    for s in SHEETS:
        pass


if __name__ == "__main__":
    main()
