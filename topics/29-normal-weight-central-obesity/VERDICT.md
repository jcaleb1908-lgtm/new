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

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and the comparator decided the answer. 455,522 people have waist, hip and BMI at enrolment, 367,110
are free of diabetes and cardiovascular disease at the measurement, and 26,488 develop one afterwards. Against
everyone else measured, normal-weight central obesity looked protective (0.88) - because everyone else is mostly
people who are obese by BMI. The three-group table says the opposite: 3.9 percent of people with normal BMI and
normal waist-to-hip have an event, against 7.3 percent of the normal-BMI high-waist group and 9.4 percent of the
obese group. The primary contrast is now inside normal BMI only (table 4b). **Re-run.** The November 2026
waist-to-height preprint still has to be read before writing this up.
