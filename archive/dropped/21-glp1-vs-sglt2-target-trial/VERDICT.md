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

## Second run, 2026-12-24 (fixed code, CDR v9 `C2025Q4R6`, UTI workspace)

The three estimates now agree: **PR 0.833 (0.738-0.941)**, **IRR 0.869 (0.768-0.982)**, **HR 0.827
(0.730-0.936)**, on 26,311 new users (17,470 GLP-1, 8,841 SGLT2) and 1,194 events, with cumulative incidence
1.0% against 2.4% at one year and 5.0% against 9.8% at three. Adding the index year to the propensity score
balanced calendar time (SMD 0.094 after weighting).

**All three fits still read `not_estimable`**, and this run finally named why: `sex[Gender Identity: Non Binary]`
diverged. That level holds more than 50 people, so pooling by size left it alone, and it holds almost no events,
so it separated anyway. Pooling is now decided on the smaller of a level's two outcome cells, and a pooled level
that is still thin joins the reference level instead of carrying a dummy. Re-run for a fit that reports itself
estimable; the point estimates should not move much, because the diverged term was a nuisance dummy.

`hx_dm` is still imbalanced after weighting (SMD 0.162), which is the honest limit of this propensity score: both
classes are diabetes drugs and the arms differ in recorded diabetes history. No novelty search has ever been run
for this topic.

## Third run, 2026-12-24 (after the pooling and adjustment fixes)

**All three fits are `estimated` now**, and they agree: **PR 0.834 (0.738-0.941)**, **IRR 0.869 (0.769-0.983)**,
**HR 0.865 (0.763-0.979)**, on 26,311 new users and 1,194 events, with cumulative incidence 1.0% against 2.4% at
one year and 5.0% against 9.8% at three. The thin gender-identity level is pooled and no term diverges.

Open, and not fixable here: `hx_dm` is still imbalanced after weighting (SMD 0.162), the outcome model is not
weighted (the propensity score balances, the fit adjusts), and **no novelty search has ever been run** for this
question. Those three are what stand between this and a protocol.
