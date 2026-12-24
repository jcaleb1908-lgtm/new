# VERDICT — Persistent post-operative opioid use
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Only reshaped. Prescribing is recorded, consumption is not, so the pharmacogenomic arm goes.
IS IT WORTH IT: Only if clearly differentiated from existing All of Us opioid work.
WHY: ~5,000-15,000 with follow-up and SDOH, a guess.
NEXT: Parked.

CODE: `V02_postop_opioid_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "02"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.
