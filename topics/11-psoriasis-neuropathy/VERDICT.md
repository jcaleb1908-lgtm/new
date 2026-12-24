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
