# VERDICT — MS, cardiometabolic burden, Fitbit and cognition
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Only reshaped. MS x Fitbit x cognition x ethnicity collapses to ~50-200 people.
IS IT WORTH IT: Yes if it becomes incident cardiovascular outcomes on EHR alone.
WHY: ~2,500-5,000 EHR-defined MS. The multimodal version is not viable.
NEXT: Parked.

CODE: `V05_ms_cardiometabolic.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "05"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran. 4,878 people have an MS code, 3,883 are followed beyond 30 days, and 781 have a first cardiovascular
event. Hypertension before the MS code carries a prevalence ratio around 1.5 inside the cohort and diabetes around
1.4; both now report as estimated (rare gender-identity levels used to make every such fit `not_estimable`).
Cumulative incidence is about 2 percent at one year and 6 percent at three. **Still a go** as a within-cohort
description: there is no non-MS comparison group in this cell, so nothing in it says MS raises the risk.
