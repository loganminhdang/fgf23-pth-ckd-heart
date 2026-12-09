#!/usr/bin/env python3
"""Run the analysis end to end, or just rebuild the figures.

    python run_all.py --figures                     rebuild from committed data
    python run_all.py --fetch --figures             re-derive from ENCODE and UCSC
    python run_all.py --fetch --cohort --figures    and the Zenodo cohort too
    python run_all.py --list                        show the order, run nothing

``--figures`` alone needs no network. ``--fetch`` re-queries ENCODE, UCSC and
CELLxGENE Census and takes about twenty minutes; results can differ as ENCODE
adds experiments. The files found are written to
``data/derived/track_sources_*.tsv``.
"""
import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = ROOT / "scripts"

#: Fetch steps, in dependency order.
FETCH = [
    "fetch_01_human_locus_tracks.py",
    "fetch_02_sorted_methylation_and_genes.py",
    "fetch_03_methylation_differentiation.py",
    "fetch_04_chromatin_differentiation.py",
    "fetch_05_lineage_tracks.py",
    "fetch_06_mouse_methylation.py",
    "fetch_07_mouse_chromatin.py",
    "fetch_08_mouse_lineage_tracks.py",
    "fetch_09_mouse_expression.py",
]

#: Heart-failure cohort steps (Zenodo 15232790): about fourteen gigabytes, and
#: fetch_21 needs R.
FETCH_HIC = [
    "fetch_23_heart_domains_loops.py",
]

FETCH_COHORT = [
    "fetch_20_cohort_atac.py",
    "fetch_21_cohort_rna.py",
    "fetch_22_cohort_histone.py",
]

#: Needs cellxgene-census and scanpy; see requirements-singlecell.txt.
FETCH_SINGLE_CELL = [
    "fetch_10_single_cell_heart.py",
    "fetch_11_single_cell_conditions.py",
]

#: Analyses that run after the fetch steps and before the figures.
ANALYSE = [
    "analyse_element_criteria.py",
    "analyse_sce2g_arcs.py",
    "analyse_cohort_clinical.py",
    "analyse_cohort_hf_deg.py",
    "analyse_peak_expression_correlation.py",
]

#: These read the Zenodo record, so they run only under --cohort. The clinical
#: table runs before the cohort fetches.
ANALYSE_COHORT = ["analyse_cohort_clinical.py", "analyse_cohort_hf_deg.py"]

#: The three main figures, built first.
FIGURES_MAIN = [
    "figure_1_silence.py",
    "figure_2_licensing.py",
    "figure_3_polycomb.py",
]

#: Supplementary figures.
FIGURES_SUPP = [
    "figure_s1_selection.py",
    "figure_s2_pth1r.py",
    "figure_s3_mouse.py",
    "figure_s4_patients.py",
    "figure_fetal_e8_accessibility_vs_expression.py",
    "figure_fetal_e8_tracks.py",
    "figure_fetal_e8_accessibility_vs_expression_by_donor.py",
    "figure_proteomics_heart_surfaceome.py",
    "figure_proteomics_cell_type_proteome.py",
    "figure_pth1r_expression_ckd_lvh.py",
]

FIGURES = FIGURES_MAIN + FIGURES_SUPP + [
    "figure_locus_tracks.py",
    "figure_enhancer_criteria.py",
    "figure_repression_mechanism.py",
    "figure_enhancer_development.py",
    "figure_lineage_locus.py",
    "figure_mouse_orthologues.py",
    "figure_mouse_lineage_locus.py",
    "figure_element_assignment.py",
    "figure_cohort_licensing.py",
    "figure_cohort_polycomb.py",
    "figure_egfr_bands.py",
]

#: Needs the single-cell fetch.
FIGURES_SINGLE_CELL = [
    "figure_transcriptomic.py",
]


def run(name):
    """Run one script, returning True if it succeeded."""
    started = time.time()
    print(f"\n=== {name} " + "=" * max(0, 60 - len(name)), flush=True)
    result = subprocess.run([sys.executable, str(SCRIPTS / name)], cwd=ROOT)
    elapsed = time.time() - started
    status = "ok" if result.returncode == 0 else f"FAILED (exit {result.returncode})"
    print(f"--- {name}: {status} in {elapsed:.0f}s", flush=True)
    return result.returncode == 0


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fetch", action="store_true",
                        help="re-derive the data from ENCODE and UCSC")
    parser.add_argument("--single-cell", action="store_true",
                        help="include the CELLxGENE Census steps")
    parser.add_argument("--cohort", action="store_true",
                        help="re-derive the heart-failure cohort tables "
                             "(~14 GB of downloads, and fetch_21 needs R)")
    parser.add_argument("--figures", action="store_true", help="build the figures")
    parser.add_argument("--list", action="store_true",
                        help="print the order and exit")
    args = parser.parse_args()

    plan = []
    if args.fetch:
        plan += FETCH + FETCH_HIC
        if args.single_cell:
            plan += FETCH_SINGLE_CELL
        plan += ["analyse_cohort_clinical.py"] if args.cohort else []
        if args.cohort:
            plan += FETCH_COHORT
        plan += [a for a in ANALYSE
                 if a not in ANALYSE_COHORT or (args.cohort and a != "analyse_cohort_clinical.py")]
    if args.figures:
        plan += FIGURES
        if args.single_cell:
            plan += FIGURES_SINGLE_CELL

    if args.list or not plan:
        print(__doc__)
        print("fetch:        " + "\n              ".join(FETCH))
        print("single cell:  " + "\n              ".join(FETCH_SINGLE_CELL))
        print("cohort:       " + "\n              ".join(FETCH_COHORT))
        print("analyse:      " + "\n              ".join(ANALYSE))
        print("figures:      " + "\n              ".join(FIGURES))
        print("              " + "\n              ".join(FIGURES_SINGLE_CELL))
        return 0

    failed = [name for name in plan if not run(name)]
    print("\n" + "=" * 68)
    print(f"{len(plan) - len(failed)} of {len(plan)} steps succeeded")
    if failed:
        print("failed: " + ", ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
