# T3 — Sleep, lowest daily heart rate and steps and incident MCI/dementia (age >= 50). No BigQuery.
# Main lag 730 d: sleep and activity change in preclinical dementia (reverse causation).
import landmark as L

CFG = {
    "version": "FITNEURO-T3-2026.12.24",
    "outcome_label": "MCI or dementia",
    "outcome_dx": ["dementia", "mci"], "outcome_rx": ["dementia_rx"], "tier1_includes_rx": True,
    "k_days": 180, "min_nights": 90, "min_age": 50,
    "lags": [730, 365, 1095],
    "exposures": {
        "onset_sd": (30.0, "sleep-onset SD, per 30 min"),
        "sleep_h": (1.0, "sleep duration, per hour"),
        "deep_pct": (0.05, "deep sleep share, per 5 points"),
        "hr_min": (5.0, "lowest daily heart rate, per 5 bpm"),
        "steps_k": (1.0, "daily steps, per 1,000"),
    },
    "primary": "onset_sd",
    "covs": ["age", "sex", "race", "ethnicity", "bmi_cat", "depression", "anxiety", "osa", "insomnia", "htn",
             "t2d", "af", "lipid", "steps_k", "log_visits", "index_year"],
}
S = L.run("T3", "Sleep, heart rate, steps and incident MCI/dementia", CFG)
