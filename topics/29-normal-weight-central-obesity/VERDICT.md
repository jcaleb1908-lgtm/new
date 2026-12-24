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

## Second run, 2026-12-24 (fixed code, CDR v9 `C2025Q4R6`, UTI workspace)

Table 4b arrived and reversed the reading, as expected. Within normal BMI only, high waist-to-hip against normal
waist-to-hip: **PR 1.186 (1.122-1.253)** on 107,610 people and 5,305 events. The old contrast against everyone
else measured (PR 0.875) was comparing normal-weight people with a group that is mostly obese by BMI, and is kept
only to show that it answers a different question.

The three groups side by side: normal BMI and normal waist-to-hip 3.9% with an event, normal BMI and high
waist-to-hip 7.3%, obese by BMI 9.4% - the middle row sits far closer to the bottom one, which is this topic's
whole claim.

**Table 4b reads `not_estimable`** for the same reason topic 21 did, a thin gender-identity level, now fixed in
`design()`. Re-run before quoting the 1.186. The November 2026 All of Us waist-to-height preprint overlaps the
framing and has to be read first.

## Third run, 2026-12-24 (after the pooling and adjustment fixes)

Table 4b is `estimated` now: **PR 1.186 (1.122-1.253)** within normal BMI, on 107,610 people and 5,305 events.
The number did not move when the thin level was pooled, which is what should happen when the diverged term was a
nuisance dummy. The three body-shape groups are unchanged: 3.9%, 7.3%, 9.4%.
