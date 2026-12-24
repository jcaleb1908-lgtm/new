# T1 — Sleep timing and regularity and incident migraine. Reads F01/F02 state; no BigQuery.
import landmark as L

CFG = {
    "version": "FITNEURO-T1-2026.12.24",
    "outcome_label": "migraine",
    "outcome_dx": ["migraine"], "outcome_rx": ["migraine_rx"], "tier1_includes_rx": False,
    "k_days": 180, "min_nights": 90, "min_age": 18,
    "lags": [182, 0, 365],                     # first = main analysis
    "exposures": {                             # column: (divisor, label)
        "onset_sd": (30.0, "sleep-onset SD, per 30 min"),
        "trad_onset_share": (-0.10, "share of nights with onset 21:00-01:00, per 10-point decrease"),
        "sleep_h": (1.0, "sleep duration, per hour"),
        "deep_pct": (0.05, "deep sleep share, per 5 points"),
    },
    "primary": "onset_sd",
}
S = L.run("T1", "Sleep timing/regularity and incident migraine", CFG)
