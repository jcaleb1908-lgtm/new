# Verdict: topic 11 - inflammatory skin disease and neurologic comorbidity

**Verdict: RESHAPE to the neuropathy half only.** The migraine half is done: a Danish nationwide cohort of 5.38 million,
a US multicentre HS cohort, and a propensity-matched All of Us psoriasis-migraine study (all per ChatGPT's novelty
search, citations unopened).
**Binding constraint:** confounding by metabolic disease. Non-diabetic peripheral neuropathy is the only open question,
so the design must exclude diabetic neuropathy and adjust for neurotoxic drugs.
**Analytic N [estimate]:** 8,000-15,000 psoriasis and 2,000-4,000 hidradenitis [ChatGPT's guess]; the biologic-exposed
subset is what decides it, and `P02_counts.py` prints that number.
**Worth publishing:** medium. Check his own 6-PSORIASIS repo before starting: this overlaps work he has already done.

CODE: `V11_derm_neuropathy.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "11"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran. About 10,900 new users (2,486 biologic, 8,412 non-biologic) and 1,570 incident neuropathy events. The
prevalence ratio is 0.83 for the biologic arm, but the arms' median follow-up differs by about 250 days and the
hazard-ratio table did not fit at all, so the cell now also reports an incidence-rate ratio per person-year (table
5b) and carries the index year in its models. Weighting balanced everything that varies. **Re-run and read table
5b**; the covariates that the cohort excludes (diabetes) now say so instead of reading as unbalanced.

## Second run, 2026-12-24 (fixed code, CDR v9 `C2025Q4R6`, UTI workspace)

Ran clean, and the answer is a null: 10,898 new users (2,486 biologic, 8,412 non-biologic), 1,570 incident
neuropathy events, **PR 0.915 (0.809-1.035)** and **IRR 0.904 (0.790-1.034)**, both `estimated`, cumulative
incidence 2.1% against 2.4% at one year and 5.6% against 6.6% at three. Diabetes is excluded, so this is
non-diabetic peripheral neuropathy, which is the only open half of the topic. `hx_dm` is constant in both arms
for that reason and the balance table now says so instead of calling it unbalanced. Table 6 was missing from this
run because the proportional-hazards fit raised and the cell only printed it; a failed Cox now prints a table of
its own, so the next run shows either the hazard ratio or the reason there is none.

## Third run, 2026-12-24 (after the pooling and adjustment fixes)

Unchanged and `estimated`: PR 0.915, IRR 0.904. Table 6 now says why it is empty - `not_fitted:LinAlgError
Singular matrix` - instead of vanishing. The hazard ratio is the one thing this topic cannot produce; the
incidence-rate ratio and the cumulative incidence carry it.
