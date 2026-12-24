# Verdict: topic 29 - normal-weight central obesity

**Verdict: RESHAPE, close to taken.** A November 2026 All of Us preprint, "Waist-to-Height Ratio Identifies
Cardiometabolic Risk Not Captured by Body Mass Index", covers most of this ground. I found it myself; I have not read
it in full.
**Binding constraint:** novelty again. Waist and hip are measured at enrolment and rarely in EHRs, so the data is there.
**Analytic N [estimate]:** large for prevalence; the incident-outcome half is limited by follow-up after enrolment,
which is short against the January 2025 cutoff.
**Worth publishing:** only if the angle is waist-to-hip specifically, in people whose BMI is normal, with incident
disease rather than cross-sectional risk, and only after that preprint is read.

CODE: `V29_central_obesity.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "29"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.
