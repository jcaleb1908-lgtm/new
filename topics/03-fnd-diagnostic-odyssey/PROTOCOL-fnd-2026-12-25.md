# PROTOCOL — recorded care before a first repeated FND code

Written before any outcome was queried. The signing commit is the prespecification stamp; later changes go in section 14.
No counts and no participant data are in this file. `code/fnd_config.py` holds every definition; if the two disagree, that is a bug.

## 1. Header
- Repo: `jcaleb1908-lgtm/new`, topic 03. Version: `FND03-2026.12.25-v1.1`
- Tier: Controlled. CDR: v9 `C2025Q4R6` (any other release is refused). Records before 2025-01-01.
- Code lists: `CODELISTS.md`. Literature: `literature/LITERATURE.md`. Analyses: `ANALYSIS-MAP.csv`. Table and figure shells: `outputs/SHELLS.md`
- `literature/EXPECTED_RESULTS.md` is an interpretation brief. Nothing here was chosen to match it, and a null or reversed result is reported the same way.

**Question.** Among adults in All of Us with linked EHR data, do people who go on to receive a repeated FND code have more recorded
encounter-days in the 365 days before the first code than similar people who receive a repeated neurologic-symptom code?

**What it is not.** The index date is the first *recorded* code. The study does not estimate symptom onset, diagnostic delay,
misdiagnosis, avoidable care, or a psychiatric cause.

## 2. Design table
| Element | Specification |
|---|---|
| Target population | All of Us participants with EHR data who were in contact with care two to three years before the index date. Not the US population. |
| Case | First-ever conversion code is F44.4, F44.5, F44.6 or F44.7, **and** one of these four is recorded again 30–365 days later. Reason: a single FND code has uneven predictive value (see Literature). |
| Not FND | ICD-9 300.13 (dissociative fugue), 300.12 (amnesia), F44.0, F44.1 and the other F44 codes. ICD-9 300.11 (conversion disorder) enters sensitivity S4 only. |
| Comparator | Never any F44 / 300.1x code. A neurologic-symptom code (seizure-like, motor or sensory) with the **same family** recorded again 30–365 days later. |
| Index date (day 0) | Case: first conversion code. Comparator: first symptom code of that family in a half-year, so one person can be a candidate at several dates but is used once. |
| Index period | 2015-10-01 (start of ICD-10-CM) to 2024-01-01, so the repeat interval is fully inside the CDR for everyone. |
| Eligibility, both arms | Age 18+ at index; at least 1 EHR encounter in the **anchor year**, days 731–1095 before index. |
| Exposure | Arm: repeated FND code or matched symptom comparator |
| Primary outcome | Distinct days with an EHR encounter, days 1–365 before index. Day 0 is excluded in both arms. Laboratory-only and pharmacy-only visits are excluded. |
| Estimand | Adjusted ratio of mean encounter-days, FND over comparator, in people like the matched cases (ATT weighting). |
| Follow-up | None after index, except the repeat rule, which is applied alike in both arms. |

**Equivalent observation.** Both arms have the same look-back, the same anchor-year requirement, the same repeat rule and the same
latest index date. The anchor year ends before the outcome window opens, so eligibility cannot depend on the outcome.

**Matching.** Up to 4 comparators per case, without replacement. Exact on presentation, sex, coding era, recording site and
anchor-year intensity (1–2, 3–5, 6–11, 12–23, 24+ encounter-days); within 5 years of age and 180 days of index date.
F44.7 or two presentations on one day may match any symptom family. If under 80% of cases match, site is dropped from matching and
added to the model. That is the only fallback, and it is decided before outcomes are queried.

## 3. Code validation inside the CDR
No concept ID is typed. Each code is looked up in the CDR vocabulary and kept only if its **name** matches its family. The run stops if
any of the four FND codes is missing or renamed, or if a required family is empty. Dropped codes are listed in Table 1b.
Codes identify a recorded diagnosis, not a confirmed one: there is no chart review in All of Us.

## 4. Causal diagram
```mermaid
graph LR
  A[Age, sex, race, ethnicity] --> F[Repeated FND code]
  A --> U[Encounter-days before index]
  I[Habitual care intensity: anchor year] --> F
  I --> U
  S[Site and calendar year] --> F
  S --> U
  N[Symptom severity: not measured] --> F
  N --> U
  U -. more visits, more chances to be coded .-> F
```
Adjustment set: age, sex, race, ethnicity, index year, log anchor-year encounter-days, years since first visit (and site in the fallback).
The dashed arrow is why this is an association: more contact with care can itself lead to the code. Diagnoses inside the 730-day
window are not adjusted for, because they are part of the pathway being described.

## 5. Timeline
```
 -1095 ........ -731 | -730 ........ -366 | -365 ......... -1 | 0 | +30 ........ +365
   anchor year       |  sensitivity window begins              |   |   code again (both arms)
   (eligibility,     |                    |  PRIMARY WINDOW   | index: not counted
    matching)        |
```

## 6. Cohort flow (Table 3; sizes rounded to 50)
First conversion code F44.4–F44.7 by 2024-01-01 → recorded again in 30–365 days → anchor-year encounter → aged 18+ → matched.

## 7. Analysis plan
**Primary (one test, two-sided 5%).** Weighted log-link Poisson for the ratio of means; comparator weight 1/m; variance clustered on
the matched set, so overdispersion does not invalidate it. Also reported: excess encounter-days per person, with a matched-set bootstrap interval.

**Secondary (Holm over five), days 1–365.** Emergency encounter-days; inpatient encounter-days; any brain or spine imaging; any EEG; any
antiseizure prescription. Yes/no outcomes give a ratio of proportions.

**Trajectory.** Encounter-days in eight periods over 730 days, with **one** joint test that the ratio is constant. Period intervals are descriptive.

**Pathways (descriptive, no tests).** Share with each step in 365 and 730 days, days from earliest record to index, and common orders of first records.

**Negative controls.** Refractive error and benign skin lesion codes. A ratio away from 1 signals unequal recording and limits how the primary result is read.

**Subgroups.** Presentation, sex, age under 45 / 45+, index before / from 2020. One model and one interaction test each, Holm over four.

**Sensitivity analyses (all printed, whatever they show).**

| ID | Question it answers |
|---|---|
| S1 | **730-day window** instead of 365 |
| S2 | **Neurologic-diagnosis comparator**: first epilepsy, MS or movement-disorder code, repeated in the same interval |
| S3 | One code is enough, in both arms |
| S4 | ICD-9 300.11 also counts |
| S5 | Nobody with any earlier epilepsy code |
| S6, S7 | Last 30 / 90 days left out, for the work-up that leads directly to the code |
| S8 | No matching on, or adjustment for, anchor-year intensity |
| S9 | At least 3 anchor-year encounter-days |
| S10 | Adjusted for time since first symptom code |
| S11 | Adjusted for diagnoses recorded before day −730 |
| S12 | Index on or after enrolment |
| S13 | Outcome capped at its 99th percentile |
| S14 | Laboratory and pharmacy visits counted |
| S15 | Largest site left out |
| S16 | Variance clustered on site |
| S17 | Matched, no covariates |

**Diagnostics.** Standardized differences, observed against predicted by fifth of prediction, dispersion, every coefficient, rank and convergence checks, E-value.

**Missing data.** Race or ethnicity not reported is its own level; nobody is dropped for it. No encounter means *none recorded*, not none received. No outcome is imputed.

## 8. Gates (the run stops, and later steps are not queried)
| Gate | Rule |
|---|---|
| Vocabulary, columns, EHR source | All required codes and columns resolve; EHR rows can be told from programme rows |
| Cases | At least 300 eligible, and at least 300 matched |
| Matching | At least 80% of cases matched, after the one fallback |
| Balance | No standardized difference above 0.25; above 0.10 is flagged |
| Recording | At least 80% of matched people have an encounter in the 730 days, arms pooled |
| Each outcome | At least 21 people with the outcome per arm (and without it for binary outcomes), and 10 per model parameter; otherwise "not feasible" |
| Cost | At most 200 GiB per query and 600 GiB per run |

No outcome is queried until the vocabulary, case, matching and balance gates pass. The recording gate is checked next, with arms pooled, before any comparison.

## 9. Version rule
A definition may change only for a reason that does not depend on an estimate: a code that resolves wrongly, a CDR field that is absent, or a
documented error. A failed gate ends this version; the thresholds are not lowered to rescue it.

## 10. Disclosure
Complete tables are calculated and kept in `<run>/INTERNAL` in the Workbench. After analysis, the internal tables are frozen (hashed), and one
joint gate checks every masked table, title, caption, summary sentence and figure together: direct counts of 1–20, remainders, differences
between nested groups across tables, combinations of groups, dates, identifiers, paths. If anything fails, **nothing** is written.
Exact counts appear in Table 1 only; other cohort sizes are rounded to 50, except subgroup and sensitivity counts are withheld from the release. Rounding alone is not a mathematical guarantee against cross-table or past-release differencing: the PI must check those relationships before handoff. Figures are drawn from masked tables.
Passing the gate is not approval: the PI reads `release/ALL_TABLES.txt` and authorizes any export.
- OPEN (PI): confirm the 1–20 threshold against the current Data and Statistics Dissemination Policy, and record the date.

## 11. Conduct
- No participant-level linkage. No genomic data. No free text.
- Race and ethnicity are self-reported and stand for social exposure and access, not biology. Groups of 1–20 people, including American Indian and Alaska Native participants if so, are shown as `<=20`.
- FND is a real and disabling condition. Results must not be worded as overuse, malingering or psychiatric causation.
- OPEN (PI): IRB determination, and whether Resource Access Board review of the workspace description is needed.

## 12. Limitations fixed in advance
1. Codes are not adjudicated diagnoses; F44.6 and F44.7 have no predictive value we could find.
2. The repeat rule selects people who stayed in care after index, in both arms. S3 tests this.
3. Care outside contributing sites is invisible.
4. Symptom severity is not measured. The E-value says how strong such a confounder would need to be.
5. More visits create more chances to receive any code. S6, S7 and the anchor-year matching reduce this but cannot remove it.
6. Comparator index codes are the first in a half-year, not always the first ever; S2 uses first-ever diagnoses.

## 13. Sign-off
PI: ____________ · Signed: ____________ · Commit SHA: ____________

**Not signed. Do not run `MODE = "full"` before signing.**

## 14. Amendments
v1.1 (before CDR outcome run): enforce ICD-10 start for strict index, match outcome labels to distinct visit days, gate binary complements and trajectory/subgroup fit, skip absolute estimate if primary fails, withhold subgroup/sensitivity sizes and small pooled/site shares from release.
