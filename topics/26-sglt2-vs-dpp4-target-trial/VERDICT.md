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

## Second run, 2026-12-24 (fixed code, CDR v9 `C2025Q4R6`, UTI workspace)

Everything fits now (`estimated` throughout), and the three measures still point three ways: **PR 0.973
(0.875-1.083)**, **IRR 1.000 (0.895-1.116)**, **HR 1.197 (1.078-1.329)**, with cumulative incidence 5.2% against
2.5% at one year and 15.9% against 7.1% at three, on 12,857 new users and 1,588 events.

Two faults behind that spread are now fixed, and both were mine:

1. **Table 6 adjusted for less than table 5b.** The Cox model was given `numeric=["age"]`, so the index year was
   in no hazard model at all - in a topic where the arms' index year differs by SMD 1.169 before weighting,
   because SGLT2 inhibitors arrived years later. It now uses the same adjustment set as tables 5 and 5b.
2. **The well-observed sensitivity (table 9) used a different model again**, without `hx_obesity` and without the
   index year, and returned 0.587 against the primary 0.973. Its own note invited that gap to be read as
   incomplete capture when nearly all of it was the missing calendar-year term. It now runs the primary model on
   the denser-record subset and reports both the PR and the IRR.

**Do not write this up from this run.** Re-run it: if the hazard ratio comes back near 1.00 beside the IRR, the
trial-contradicting signal was calendar time; if it stays above 1, the next question is whether heart-failure
capture differs between the arms, which table 9 is there to answer. No novelty search has been run for this topic.

## Third run, 2026-12-24 (after the pooling and adjustment fixes)

**Resolved, and the answer is a null.** With the index year in the hazard model, the three measures agree:
**PR 0.973 (0.874-1.083)**, **IRR 0.999 (0.895-1.116)**, **HR 0.973 (0.868-1.089)**. The well-observed subset
agrees too (PR 0.966, IRR 1.000 on 10,675 people and 1,373 events), so incomplete capture is not driving it.

The HR of 1.197 that looked like harm in the second run **was calendar time**: SGLT2 inhibitors enter the data
years after DPP-4 inhibitors (index-year SMD 1.169 before weighting), and the Cox model had been given no index
year at all. The cumulative-incidence curves still show the raw difference (5.2% against 2.5% at one year) and are
confounded the same way, so they must not be read as the result.

A null against a drug class with randomised heart-failure benefit is a statement about **this design in this
CDR**, not about the drug: first recorded record is not a first fill, there is no days supply, nobody is censored
at switching, and heart-failure capture is partial. Write it as a methods-and-limits result, or not at all. No
novelty search has been run.
