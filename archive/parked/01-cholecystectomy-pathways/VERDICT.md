# VERDICT — Elective vs emergent cholecystectomy and biliary complications
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Only reshaped. Surgical urgency is not in structured OMOP; the proxy is inpatient-emergency vs scheduled-outpatient.
IS IT WORTH IT: Probably. Disparities in preventable biliary complications still read as clinically useful.
WHY: Binding constraint is the urgency proxy, not sample size. ~1,000-3,000 Hispanic cholecystectomy patients, a guess.
NEXT: Not scheduled for tonight. Revisit only if the leading studies die.

CODE: `V01_cholecystectomy.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "01"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran. 28,651 people carry a gallstone code; about 8,100 of them have a recorded cholecystectomy and the median
wait to it is 26 days, with a quarter waiting past four months. Roughly 10,200 have a biliary complication coded
before any operation. The adjusted prevalence ratios for a complication-first course sit at or below 1 for most
non-White groups, which is the direction an operation performed outside a contributing health system would produce
on its own, so table 1's unoperated count is the number to read beside them. **Still a go**, with that caveat as the
first limitation. The last two rows of the cohort flow count flags, not exclusions, and no longer print a negative
difference.
