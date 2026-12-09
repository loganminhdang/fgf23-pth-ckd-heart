"""Clinical table for the heart-failure donors with a recorded eGFR.

Reads the clinical metadata sheet of Zenodo 15232790 and writes
``cohort_clinical.tsv``: one row per heart-failure patient with an eGFR, with the
echocardiographic measurements as deposited plus LV mass index, relative wall
thickness and ASE geometry class. Patients lacking the three wall measurements
are classed ``no echo``.
"""
import sys
import pathlib

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from fgfr4lic.paths import DERIVED, bootstrap

bootstrap()

import numpy as np
import pandas as pd

from fgfr4lic import cohort

COLUMNS = {"Sex": "sex", "Age range": "age_range", "HF etiology": "HF_etiology",
           "eGFR": "eGFR", "LVEF %": "LVEF_pct", "LVEDD": "LVEDD_cm",
           "IVS (cm)": "IVS_cm", "PW thickness (cm)": "PW_cm",
           "Height (cm)": "height_cm", "Weight (Kg)": "weight_kg",
           "History of hypertension": "hypertension", "Diabetes": "diabetes"}
NUMERIC = ["eGFR", "LVEF_pct", "LVEDD_cm", "IVS_cm", "PW_cm", "height_cm",
           "weight_kg"]


def main():
    src = cohort.download("clinical")
    raw = pd.read_excel(src, sheet_name="Patients").rename(
        columns={"Unnamed: 0": "donor"})
    # Drop repeated header rows.
    raw = raw[raw.donor.astype(str).str.startswith("DTX")]
    raw = raw.drop_duplicates("donor").set_index("donor")

    d = raw[list(COLUMNS)].rename(columns=COLUMNS)
    for c in NUMERIC:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    for c in ("sex", "HF_etiology", "hypertension", "diabetes"):
        d[c] = d[c].astype(str).str.strip()

    d = cohort.lv_geometry(d)
    d = d[d.eGFR.notna()]
    out = DERIVED / "cohort_clinical.tsv"
    d.to_csv(out, sep="\t", float_format="%.6g")

    print(f"{out.name}: {len(d)} patients with a recorded eGFR")
    print(f"  with the three wall measurements: {int(d.LVMI_g_m2.notna().sum())}")
    print("  geometry:", d.geometry.value_counts().to_dict())
    print("  eGFR bands:",
          {b: int(((d.eGFR >= (lo or -np.inf)) & (d.eGFR < (hi or np.inf))).sum())
           for b, lo, hi in cohort.BANDS if b != "non-failing"})


if __name__ == "__main__":
    main()
