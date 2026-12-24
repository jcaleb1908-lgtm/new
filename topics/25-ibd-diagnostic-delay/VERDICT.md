# VERDICT — Inflammatory bowel disease: diagnostic delay and emergency presentation

Source: my own read of the topic file against the kit's data facts, 2026-12-24. No model verdict and no novelty
search behind it. NOT verified against the CDR.

CAN WE DO IT: Yes, on EHR alone, no scarce modality.
IS IT WORTH IT: Unknown. No model wrote a verdict for this one, so there is no novelty search behind it. Check that before building.
WHY: The binding constraint is the look-back window. Symptom-to-diagnosis needs a defined look-back and a care-engagement restriction.
NEXT: `P02_counts.py` prints its counts for free in the morning run. Nothing else is written for it.

CODE: `V25_ibd_delay.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "25"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.
