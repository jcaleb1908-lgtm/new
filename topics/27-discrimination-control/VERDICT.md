# Verdict: topic 27 - discrimination and uncontrolled hypertension or diabetes

**Verdict: RESHAPE.** Close prior work exists in All of Us on perceived discrimination and health outcomes
(J Gen Intern Med 2025, 10.1007/s11606-025-09627-y) and on healthcare and everyday discrimination in cancer survivors.
**Binding constraint:** survey timing. The SDOH answers come once, after enrolment (AL4), so they cannot be treated as
baseline confounders of a clinical state measured earlier; they get labelled, or the design becomes cross-sectional.
**Analytic N [estimate]:** tens of thousands with both a hypertension or diabetes code and SDOH answers.
**Worth publishing:** only with a clinical outcome nobody has used yet, and the timing stated as a limitation.

CODE: `V27_discrimination.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "27"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.
