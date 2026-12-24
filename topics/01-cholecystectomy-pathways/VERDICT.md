# VERDICT — Elective vs emergent cholecystectomy and biliary complications
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Only reshaped. Surgical urgency is not in structured OMOP; the proxy is inpatient-emergency vs scheduled-outpatient.
IS IT WORTH IT: Probably. Disparities in preventable biliary complications still read as clinically useful.
WHY: Binding constraint is the urgency proxy, not sample size. ~1,000-3,000 Hispanic cholecystectomy patients, a guess.
NEXT: Not scheduled for tonight. Revisit only if the leading studies die.

CODE: `V01_cholecystectomy.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "01"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.
