# T4 — Steps and MVPA and incident diabetic peripheral neuropathy among people with type 2 diabetes. No BigQuery.
# E11.4x codes are labelled "dpn" in F02 (first CASE match), so "has diabetes" = t2d OR dpn, and prevalent dpn is
# excluded by the outcome rule.
import landmark as L

CFG = {
    "version": "FITNEURO-T4-2026.12.24",
    "outcome_label": "diabetic peripheral neuropathy",
    "outcome_dx": ["dpn"], "outcome_rx": [], "tier1_includes_rx": False,
    "require_before": [["t2d", "dpn"]],
    "k_days": 180, "min_nights": 0, "min_age": 18,
    "lags": [365, 0, 730],
    "exposures": {
        "steps_k": (1.0, "daily steps, per 1,000"),
        "mvpa": (30.0, "MVPA, per 30 min/day"),
        "sed": (60.0, "sedentary time, per hour/day"),
    },
    "primary": "steps_k",
    "covs": ["age", "sex", "race", "ethnicity", "bmi_cat", "depression", "htn", "ckd", "lipid", "af",
             "log_visits", "index_year"],
}
S = L.run("T4", "Steps/MVPA and incident diabetic neuropathy (T2D)", CFG)
