#!/usr/bin/env python3
"""Draw every panel from the data in this folder, each as standalone SVG and PNG in work/.

    python3 run_figures.py
"""
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = HERE / "scripts" if (HERE / "scripts").is_dir() else HERE
DATA, WORK = HERE / "data", HERE / "work"
# panels_fgfr4_locus.py is in epigenomics/scripts/, beside the fgfr4lic package it imports.
EXTRA_SCRIPT_DIRS = [HERE.parent / "epigenomics" / "scripts"]
PREBUILT = HERE / "prebuilt"


def find(script):
    for d in (SCRIPTS, *EXTRA_SCRIPT_DIRS):
        if (d / script).exists():
            return d / script
    return None


#: script -> arguments.
STEPS = [
    ("new_panels.py", [str(DATA), str(WORK)]),
    ("panels_fgfr4_locus.py", [str(WORK)]),
    ("fig4b_per_donor.py", [str(DATA / "vcm_donor_detection.csv"), str(WORK)]),
    ("s6d_label_agreement.py", [str(DATA / "author_label_agreement.csv"), str(WORK)]),
    ("panel_pth1r_induction.py", [str(DATA), str(WORK)]),
    ("panel_pth1r_controls.py", [str(DATA), str(WORK)]),
]

#: A step whose input is missing is skipped if prebuilt/ holds its output.
OPTIONAL = {"s6d_label_agreement.py": "s6d_label_agreement.svg"}


def run(script, args):
    print(f"--- {script} " + "-" * (58 - len(script)))
    # No -I: isolated mode drops user site-packages, where scipy may be installed.
    r = subprocess.run([sys.executable, str(find(script)), *args],
                       cwd=HERE, capture_output=True, text=True)
    out = (r.stdout or "").strip()
    if out:
        print("\n".join(out.splitlines()[-12:]))
    if r.returncode:
        print((r.stderr or "").strip()[-2000:], file=sys.stderr)
        raise SystemExit(f"{script} failed with code {r.returncode}")


def main():
    WORK.mkdir(exist_ok=True)
    missing = [s for s, _ in STEPS if find(s) is None]
    if missing:
        raise SystemExit("missing scripts: " + ", ".join(missing))
    for f in sorted(PREBUILT.glob("*.svg")):
        shutil.copy2(f, WORK / f.name)
    for s, a in STEPS:
        panel = OPTIONAL.get(s)
        if panel and a and not Path(a[0]).exists():
            if (WORK / panel).exists():
                print(f"--- {s} " + "-" * (58 - len(s)))
                print(f"skipped: {Path(a[0]).name} is not in data/; "
                      f"using prebuilt/{panel}")
                continue
            raise SystemExit(f"{s} needs {a[0]}, and prebuilt/{panel} is absent")
        run(s, a)
    n = len(list(WORK.glob("*.svg")))
    print(f"\n{n} panels in {WORK}")
    print("The finished figures are assembled by hand from these panels.")


if __name__ == "__main__":
    main()
