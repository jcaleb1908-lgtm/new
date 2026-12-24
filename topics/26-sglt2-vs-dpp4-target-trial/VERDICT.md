# VERDICT — SGLT2 inhibitor vs DPP-4 inhibitor and heart-failure hospitalisation

Source: my own read of the topic file against the kit's data facts, 2026-12-24. No model verdict and no novelty
search behind it. NOT verified against the CDR.

CAN WE DO IT: Yes, same design family as topic 21.
IS IT WORTH IT: Unknown. No model wrote a verdict for this one, so there is no novelty search behind it. This design family is crowded: check it before building.
WHY: The binding constraint is hospitalisation capture, which is partial in open EHR. Needs a sensitivity analysis restricted to well-observed people.
NEXT: `P02_counts.py` prints its counts for free in the morning run. Nothing else is written for it.

CODE: `V26_sglt2_vs_dpp4.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "26"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and the two measures contradicted each other outright. About 12,900 new users (7,162 SGLT2, 5,695
DPP-4) and 1,588 incident heart-failure events. The prevalence ratio says 0.61 (SGLT2 better) and the hazard ratio
says 1.20 (SGLT2 worse), and the cumulative-incidence curves agree with the hazard ratio. The cause is follow-up:
the DPP-4 arm's median is about 2,200 days against about 970 for SGLT2, so counting people rather than person-time
turns a higher rate into a lower proportion. The cell now reports an incidence-rate ratio per person-year (table 5b)
and carries the index year. **Re-run; read 5b and 6.** A trial-contradicting result from an unweighted,
calendar-confounded model is the one thing this topic must not publish. No novelty search has been done for it.
