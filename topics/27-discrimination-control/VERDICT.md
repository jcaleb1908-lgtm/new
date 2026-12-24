# Verdict: topic 27 - discrimination and uncontrolled hypertension or diabetes

**Verdict: RESHAPE.** Close prior work exists in All of Us on perceived discrimination and health outcomes
(J Gen Intern Med 2025, 10.1007/s11606-025-09627-y) and on healthcare and everyday discrimination in cancer survivors.
**Binding constraint:** survey timing. The SDOH answers come once, after enrolment (AL4), so they cannot be treated as
baseline confounders of a clinical state measured earlier; they get labelled, or the design becomes cross-sectional.
**Analytic N [estimate]:** tens of thousands with both a hypertension or diabetes code and SDOH answers.
**Worth publishing:** only with a clinical outcome nobody has used yet, and the timing stated as a limitation.

CODE: `V27_discrimination.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "27"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and the result was an artefact. 311,401 people answered a healthcare-discrimination item and 114,240
reported discrimination; 95,316 have hypertension or diabetes. The prevalence ratio for being uncontrolled came back
at 1.00, and the reason is in table 3: not one person was excluded for lacking a blood pressure or an HbA1c, because
a comparison against a missing value is False and every unmeasured person was counted as controlled. Fixed: an
unmeasured person now leaves the analysis. **The topic is undecided until it is re-run**, and it is the first thing
to re-run.

## Second run, 2026-12-24 (fixed code, CDR v9 `C2025Q4R6`, UTI workspace)

The fix changed the table and left the answer standing. Missing measurements no longer count as controlled:
table 3 now excludes 3,691 people for having neither a blood pressure nor an HbA1c (it excluded nobody before),
and 36,642 of 91,625 are uncontrolled - 40%, where the artefact had put it near zero.

**PR 1.008 (0.991-1.025), p = 0.356**, on 91,625 people with hypertension or diabetes and a usable measure,
31,007 of whom reported discrimination in care. 311,401 answered the item, 114,240 reported it at least sometimes.

So: a real, well-powered null. Reported healthcare discrimination does not track uncontrolled blood pressure or
HbA1c in this CDR. Worth writing as a null, with the measurement caveat stated plainly - the survey is answered
once, after enrolment, and can post-date the measurement it sits beside. Close prior work exists
(*J Gen Intern Med* 2025, 10.1007/s11606-025-09627-y), so the framing has to be the null itself.
