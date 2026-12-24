# VERDICT — GLP-1 RA vs SGLT2 inhibitor for incident dementia or stroke

Source: my own read of the topic file against the kit's data facts, 2026-12-24. No model verdict and no novelty
search behind it. NOT verified against the CDR.

CAN WE DO IT: the strongest pure-EHR causal design on the list. New-user active-comparator with IPTW.
IS IT WORTH IT: Unknown. No model wrote a verdict for this one, so there is no novelty search behind it. Check that before building.
WHY: The binding constraint is immortal-time bias and washout, not sample size. Both drug classes are well captured in prescriptions.
NEXT: `P02_counts.py` prints its counts for free in the morning run. Nothing else is written for it.

CODE: `V21_glp1_vs_sglt2.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "21"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and the two measures disagreed. About 26,300 new users (17,470 GLP-1, 8,841 SGLT2) and 1,194 incident
dementia or stroke events. The prevalence ratio is 1.06 (null) and the hazard ratio 0.83 (protective), and
cumulative incidence favours GLP-1 at both one and three years. Unequal follow-up is what does that, so the cell now
reports an incidence-rate ratio per person-year (table 5b) and carries the index year, since GLP-1 initiation is
concentrated later in calendar time. `hx_dm` remains imbalanced after weighting, and the outcome models are still
unweighted. **Re-run, read tables 5b and 6, and treat table 5 as the protocol's formality.** No novelty search has
been done for this topic.
