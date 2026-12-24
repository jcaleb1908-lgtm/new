# Verdict: topic 9 - silent fibrosis by FIB-4

**Verdict: RESHAPE, and drop the genetic half.** The Million Veteran Program has already shown PNPLA3 rs738409 drives
longitudinal FIB-4 progression, and a 2026 Lancet Regional Health Americas paper covers FIB-4 risk and outcomes.
Changing the outcome from slope to category transitions is not novelty.
**Binding constraint:** FIB-4 is a surrogate for fibrosis, not histology, and the diagnostic-gap framing depends on the
absence of a liver code, which is not proof of absence.
**Analytic N [estimate]:** 10,000-40,000 with serial AST, ALT and platelets [guess]; `P02_counts.py` counts the people
with all three on one day and a FIB-4 above 2.67 and no liver diagnosis.
**Worth publishing:** low as a genetic study; possible as a care-gap audit if the counts are large.

CODE: `V09_fib4_gap.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "09"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.
