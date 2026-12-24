# VERDICT — Inflammatory bowel disease: diagnostic delay and emergency presentation

Source: my own read of the topic file against the kit's data facts, 2026-12-24. No model verdict and no novelty
search behind it. NOT verified against the CDR.

CAN WE DO IT: Yes, on EHR alone, no scarce modality.
IS IT WORTH IT: Unknown. No model wrote a verdict for this one, so there is no novelty search behind it. Check that before building.
WHY: The binding constraint is the look-back window. Symptom-to-diagnosis needs a defined look-back and a care-engagement restriction.
NEXT: `P02_counts.py` prints its counts for free in the morning run. Nothing else is written for it.

CODE: `V25_ibd_delay.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "25"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran. 10,395 people have an IBD code, 3,444 of them have a symptom marker first and within five years, and
the median delay is 191 days; the 180-day cut splits them roughly in half. A tenth have a delay of zero days and a
quarter under eleven, which is same-visit coding rather than a short wait, so the short arm is diluted by people
whose odyssey the record simply does not hold. Black participants wait longer (adjusted ratio about 1.16). **Still
a go**, with the zero-day group stated as a limitation and ideally a sensitivity analysis that drops it. No novelty
search has been done for this topic.
