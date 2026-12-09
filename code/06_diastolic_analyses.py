"""Diastolic function and mineral metabolism (Supplementary Table 10B).

Baseline (visit 1) echocardiograms with normal LV geometry. Outcomes: average
E/e', septal e', lateral e', left atrial volume index and E/A (from the E and A
velocities), in SD units; exposures: log10 PTH and log10 FGF23, so estimates are
SD change per 10-fold higher exposure. Age is a positive control, in native
units per year. Each model uses the primary covariates and the prespecified set
(age, sex, BMI, systolic blood pressure, eGFR).

Writes outputs/06_table_s4c.csv (rounded) and outputs/unrounded/06_table_s4c.csv.
"""

from pathlib import Path

import pandas as pd
import statsmodels.formula.api as smf

import prep

OUT = Path(__file__).resolve().parents[1] / "outputs"

OUTCOMES = {"E/e' (average)": "E_e_avg", "e' septal": "e_septal",
            "e' lateral": "e_lateral", "LA volume index": "LAVI",
            "E/A (derived)": "EA"}
EXPOSURES = {"PTH": "logPTH", "FGF23": "logFGF23", "Age (positive control)": "Age"}
COVARIATE_SETS = {"primary": prep.PRIMARY_COVS,
                  "prespecified": prep.PRESPECIFIED_COVS}


def main():
    df = prep.load_visits()
    _, qc = prep.echo_qc(df)
    baseline = qc[(qc["visit"] == 1) & (qc["geometry"] == "Normal geometry")].copy()

    rows, raw = [], []
    for exposure_label, exposure in EXPOSURES.items():
        for set_label, covariates in COVARIATE_SETS.items():
            covs = [c for c in covariates if c != exposure]
            for outcome_label, outcome in OUTCOMES.items():
                data = baseline.dropna(subset=[outcome, exposure] + covs).copy()
                if exposure == "Age":
                    target = outcome          # positive control: native units
                else:
                    target = f"z_{outcome}"   # outcome in SD units
                    data[target] = (data[outcome] - data[outcome].mean()) / data[outcome].std()
                formula = f"{target} ~ {exposure}" + "".join(f" + {c}" for c in covs)
                model = smf.ols(formula, data=data).fit(
                    cov_type="cluster", cov_kwds={"groups": data["Patient_ID"]})
                lo, hi = model.conf_int().loc[exposure]
                decimals = 3 if exposure == "Age" else 2
                rows.append({"Exposure": exposure_label, "Outcome": outcome_label,
                             "Covariates": set_label, "n": int(model.nobs),
                             "estimate": round(model.params[exposure], decimals),
                             "ci_low": round(lo, decimals), "ci_high": round(hi, decimals),
                             "p": float(f"{model.pvalues[exposure]:.3g}")})
                raw.append({**rows[-1], "estimate": model.params[exposure],
                            "ci_low": lo, "ci_high": hi, "p": model.pvalues[exposure]})

    def reported(table):
        # Age is kept under the primary covariate set only.
        return table[~((table["Exposure"].str.startswith("Age"))
                       & (table["Covariates"] == "prespecified"))]

    table = reported(pd.DataFrame(rows))

    OUT.mkdir(exist_ok=True)
    table.to_csv(OUT / "06_table_s4c.csv", index=False)
    (OUT / "unrounded").mkdir(exist_ok=True)
    reported(pd.DataFrame(raw)).to_csv(OUT / "unrounded" / "06_table_s4c.csv", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
