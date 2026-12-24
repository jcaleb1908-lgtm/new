# VERDICT — SGLT2 inhibitor vs DPP-4 inhibitor and heart-failure hospitalisation

Source: my own read of the topic file against the kit's data facts, 2026-12-24. No model verdict and no novelty
search behind it. NOT verified against the CDR.

CAN WE DO IT: Yes, same design family as topic 21.
IS IT WORTH IT: Unknown. No model wrote a verdict for this one, so there is no novelty search behind it. This design family is crowded: check it before building.
WHY: The binding constraint is hospitalisation capture, which is partial in open EHR. Needs a sensitivity analysis restricted to well-observed people.
NEXT: `P02_counts.py` prints its counts for free in the morning run. Nothing else is written for it.

CODE: `V26_sglt2_vs_dpp4.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "26"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.
