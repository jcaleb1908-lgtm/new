# VERDICT — MS, cardiometabolic burden, Fitbit and cognition
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Only reshaped. MS x Fitbit x cognition x ethnicity collapses to ~50-200 people.
IS IT WORTH IT: Yes if it becomes incident cardiovascular outcomes on EHR alone.
WHY: ~2,500-5,000 EHR-defined MS. The multimodal version is not viable.
NEXT: Parked.

CODE: `V05_ms_cardiometabolic.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "05"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.
