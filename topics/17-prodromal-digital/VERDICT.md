# Verdict: topic 17 - digital phenotyping of prodromal Parkinson's and Alzheimer's

**Verdict: RUN THE COUNTS FIRST, and there is no code left for it.** The Fitbit cells it leaned on
(`T2_parkinson.py`, `T3_dementia.py`, `F00_feasibility.py`) were removed on 2026-12-24 at Jonathan's request, with the
rest of that study. A sibling topic (Fitbit around GLP-1 initiation) was dropped as already published, so the
literature has to be checked before any of it is rebuilt.
**Binding constraint:** the intersection of Fitbit wear, a later diagnosis and enough pre-diagnostic months.
**Analytic N [estimate]:** unknown, and the cell that would have answered it is gone. A fresh wear-and-diagnosis
count has to be written first.
**Worth publishing:** medium, and only with a genetic or cognitive layer the published work lacks.

CODE: `V17_prodromal_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "17"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.
