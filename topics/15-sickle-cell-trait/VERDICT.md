# VERDICT — Sickle cell trait, cerebrovascular events and cognition
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Only reshaped, dropping stroke.
IS IT WORTH IT: Yes for the cognition-only version.
WHY: Fewer than 50 carriers with stroke. Genotype-first SCT and stroke is already investigated in All of Us; cognition is the novel part.
NEXT: Parked behind 26 and 27, which are the same kind of study done better.

CODE: `V15_sickle_trait_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "15"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.
