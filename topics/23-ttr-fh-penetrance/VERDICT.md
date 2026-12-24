# VERDICT — Genotype-first TTR V122I and familial hypercholesterolaemia
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Only reshaped.
IS IT WORTH IT: Partly. FH penetrance in All of Us is already published.
WHY: Amyloid cardiomyopathy cannot be separated from non-specific heart failure without imaging. The TTR half may survive alone.
NEXT: Parked.

CODE: `V23_penetrance_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "23"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.
