# Protocol: recorded antiviral treatment near a first zoster code, by race and ethnicity

Version **Z10-2026.12.26-v1.3**. Frozen by `code/PROTOCOL_LOCK.json`: the runner stops if this file or the code differs
from it. Every definition below is written as code in `code/z10_config.py`.

Investigator approval: **not given in this file.** Record the name, date and version in a separate private note; writing here
breaks the lock and stops the runner. The run cell also asks for the version string.

## 1. What is already known, and what was already seen

- **This study is not blind.** A first cell ran on 2026-12-24 and its estimates for both co-primary contrasts were seen before
  this protocol was written. They are not repeated here and must not be cited. That cell took each person's first antiviral
  *ever*, so anyone treated for herpes simplex years earlier counted as untreated. The definitions here were chosen to
  fix that error and from clinical guidance and prior studies, not from the size or direction of that result.
- Prior studies point in different directions, so all tests are two-sided. See `literature/EXPECTED_RESULTS.md` and
  `literature/NOVELTY.md`. A null or opposite result will be reported the same way.

## 2. Question and estimand

Among adults with a first recorded episode of acute zoster in an All of Us EHR, does the share with a recorded systemic
antiviral start from 1 day before to 3 days after the first zoster code differ by self-reported race and ethnicity?

**Estimand:** the difference, in percentage points, between the average predicted probability if everyone in the cohort
had the covariate-adjusted probability of one group and of non-Hispanic White participants, over the cohort's own mix of
covariates. It describes a gap in care records. Race and ethnicity are social categories, not biological causes, and the
estimate is not "the effect of race".

**It is not:** treatment within 72 hours of rash onset (onset is not recorded and is never inferred), filling or taking
the drug, or evidence that treatment prevents postherpetic neuralgia (PHN).

**Target population:** All of Us participants who share EHR data and have a year of record; not the US population.

## 3. Cohort

Data: Controlled Tier `C2025Q4R6`, cutoff 1 January 2025. In this order:

| Step | Rule |
|---|---|
| Source | an ICD-9-CM 053.x or ICD-10-CM B02.x source code on the list in `z10_config.py`, from an EHR site |
| **Incident episode** | the person's first recorded EHR zoster-family code ever, and it must be a listed acute code. An earlier unlisted family code, or an unlisted/postherpetic code on the same day, prevents first-ever classification |
| Index date | the date of that code; not if it comes only from a problem list or history entry |
| Age, dates | 18 or older; not dated after a recorded death; the window ends by the cutoff |
| Observed before | the record starts 365 or more days before index, with a visit in days -365 to -1 |
| Observed after | a visit or dated drug record on or after day 3, or death by day 3 (people who died are kept) |
| Not already treated | no dated systemic antiviral start in days -90 to -2 (suppression or an earlier course); historical medication-list records are not dated starts |
| Site records drugs | at least half of the site's cohort has another drug record in the prior year; sites under 20 people are judged together |

## 4. Outcome

**Any** start of oral or injected acyclovir, valacyclovir or famciclovir in calendar days **-1 to +3** around the index
date. Every record in the window is examined, never the first one ever. A start dated after a recorded death is excluded.

- Creams, ointments, eye, ear and buccal forms never count (product name or route). A documented systemic form
  or route is required; unknown forms are not assumed systemic. If more than 5% of potential systemic dated
  starts near index have an unknown formulation, the gate stops the analysis.
- Medication-list and self-reported entries never count: their dates are not order dates.
- Orders, prescriptions, dispensing and administration count, and so do dated EHR records whose type is unstated. Table 20
  gives the share that names an order; a planned sensitivity analysis uses only those.
- An antiviral 91 or more days earlier neither counts as treatment nor excludes the person.
- "Untreated" means no such record. Care outside the contributing sites is invisible.

## 5. Exposure and covariates

Exposure: one variable from `race_concept_id` and `ethnicity_concept_id` by exact names; Hispanic is read first. Reference:
non-Hispanic White. American Indian or Alaska Native, Native Hawaiian or other Pacific Islander, Middle Eastern or North
African, and multiracial participants are one group, only a prespecified reporting category; this is not a claim that these populations are alike.
"Not reported" is its own level. Group and covariate definitions do not change according to observed outcome cells;
a sparse or unstable model is reported as not estimable.

| Model | Covariates |
|---|---|
| 0 | none |
| 1 | age and calendar date (restricted cubic splines), sex |
| **2, primary** | + immunosuppression (code in days -365 to 0, or drug in days -180 to -2), systemic steroid (days -90 to -2), eye or neurologic/disseminated complication on the index date, diabetes, chronic kidney disease, prior herpes simplex code, days with a visit in the prior year |
| 3 | + insurance, income, education (survey at enrolment) and area deprivation |
| 4 | 2 + care setting on the index date |
| 5 | 2 + site |

Models 3 to 5 add things that may lie *between* race and treatment (access, where care happens). They show where a gap
sits; they are not better-adjusted versions of the primary. Model 2 adjusts for clinical need and contact with care.

```
dag { race_ethnicity [exposure] recorded_treatment [outcome] onset_to_visit [unobserved] outside_care [unobserved]
 age -> need; age -> recorded_treatment; race_ethnicity -> access; race_ethnicity -> site; race_ethnicity -> need
 access -> onset_to_visit; access -> visits; access -> outside_care; need -> visits; need -> recorded_treatment
 onset_to_visit -> recorded_treatment; site -> recorded_treatment; calendar -> recorded_treatment
 visits -> recorded_treatment; outside_care -> recorded_treatment }
```

Time from rash to visit and care elsewhere are unmeasured and can produce a gap by themselves.

**Missing data.** Survey non-response is a level, never a deletion. Unlinked deprivation has its own indicator. The primary
model has no other missing covariate; absence of a code is read as absence of the condition, a stated limit.

## 6. Analysis

- **Primary:** logistic regression, model 2, standardised over the cohort. Errors from the influence function, allowing
  correlation within sites (t distribution, sites minus 1); with under 30 sites the larger of the site-level and
  person-level error is used. A modified Poisson ratio is printed beside it as a check.
- **Two co-primary contrasts:** non-Hispanic Black vs White and Hispanic vs White, Holm-corrected at 0.05.
- **Secondary:** Asian vs White, uncorrected and labelled so. Effect modification by age 50 or older and by
  immunosuppression, one joint test each, Benjamini-Hochberg.
- **Sensitivity, 17, all printed, none tested:** the `SENS` list in `z10_config.py` (window 0 only, 0 to 3, -1 to 7;
  orders only; all record types; no herpes simplex code; encounter on the index date; person-level and site-level drug
  capture; no later contact required; recent users kept; problem lists allowed; two-year look-back; first episode after
  365 clean days; ICD-10 era; index after enrolment; age 50 or older).
- **Record-keeping check:** the same comparison for *any other* drug record. A similar gap there means the primary gap may
  be record-keeping, and it will be written that way.
- **PHN, descriptive only.** Codes B02.22, B02.23, B02.29, 053.12, 053.13, 053.19 on days **90 to 365** after index, by
  group, in two denominators: (a) the whole window lies before the cutoff; (b) observable: also alive at day 365, a visit
  within days 90 to 365, and a record that goes on to day 365. Codes after a recorded death do not count. It is **not** compared between treated and untreated people:
  those who are sicker, or come sooner, are treated more, rash onset is unknown, and the assumptions for a causal claim
  cannot be defended here.
- **Not estimable:** a fit that does not converge, has a coefficient over 10 on the log scale, or a group with 20 or fewer
  treated or untreated people, is reported as not estimated with its reason. Every fitted model also requires
  at least ten observed sites and ten people in the smaller outcome group per parameter. For a joint interaction,
  both co-primary groups and the White reference must meet the 21-people-per-outcome-cell floor in both modifier strata.

## 7. Gates

All are checked before any comparison between groups. One failure stops the run with its reason.

| Gate | Pass |
|---|---|
| CDR | `C2025Q4R6` |
| Code names, covariate anchors, antiviral ingredients | as expected in the CDR's own vocabulary |
| Only unlisted zoster codes; impossible dates; unmapped race names | 1% or less each |
| Zoster code from an EHR site | 80% or more |
| Unknown systemic formulation (among potential systemic dated starts in window) or unknown record type (among systemic dated starts) | 5% or less each |
| Cohort kept after the site drug-capture rule | 70% or more |
| Sites | 10 or more |
| Antiviral starts per day (distinct person-days) in the window vs days -90 to -31 | 5 times or more |
| Recorded treatment, whole cohort | 5% to 95% |
| Cohort; each primary group | 1,000; 200 people with 50 treated and 50 untreated |
| Smaller outcome group per model parameter | 10 or more |
| Cost | under the cap in the run cell |

**Precision, by arithmetic, not from data:** with 1,500 people in a group, 8,000 White participants and 45% treated, the
95% interval is about ±2.7 points before clustering.

## 8. One run, then one release step

1. `MODE="plan"` checks and prices. Nothing is extracted.
2. `MODE="run"` is the single analysis. Exact tables stay in the workspace bucket under `internal_unmasked/`, and are hashed
   when it ends. A second run is refused unless a reason is given, which is retained in the internal table 1; the export only indicates that a reason was recorded. A gate stop does not use
   up the run.
3. `MODE="release"` runs no query and no model. Before masking, the investigator must independently verify earlier
   egress and create a complete, private Workbench-local JSON ledger with literal Boolean `reviewed` and `complete` set
   only after review, and integer `counts` containing every prior released count relevant to this topic (exact or displayed).
   Earlier releases are known; the numeric candidate is refused on missing, malformed or incomplete ledger. There is no
   never-released override. The ledger and its values never leave the Workbench. It masks and checks **all** tables, the text and the figures together, then
   writes `RELEASE_FOR_REVIEW/`. It refuses if a count of 1 to 20 shows, a hidden cell can be recovered, two counts
   subtract to 1 to 20 (each new count against every other new count and every count in the ledger; two ledger counts are
   not compared with each other, because both are already out), a sentence has a number no masked table holds, a
   date, identifier or path appears, or anything changed since the run. Counts are rounded up to the next 20.
4. Jonathan reads that folder and decides whether anything leaves. Program rules on notice before publication apply.

## 9. How the result will be read

| Result | What will be written |
|---|---|
| Primary gap, no gap in the record-keeping check, sensitivities agree | A gap in recorded early treatment; cause unknown |
| Primary gap and a similar gap in other drug records | Cannot be told apart from record-keeping |
| Gap shrinks in model 3, 4 or 5 | The gap is concentrated in access, setting or site; still not proof of mechanism |
| No clear difference | Reported as such, with the interval |

**Limits:** code date is not onset; codes can be wrong (recurrent herpes simplex is a known false positive); community
pharmacies and outside clinics are missing; participants are volunteers with EHR data; survey answers may postdate the
episode; no chart review.

## 10. Amendment log

| Date | Change | Was an estimate already visible? |
|---|---|---|
| 2026-12-25 | v1.0 written; replaces `V10_zoster_phn.py` | Yes, the 2026-12-24 estimate from the misclassified outcome (section 1). None from this protocol |
| 2026-12-25 | v1.1 independent offline audit: incidence barrier for earlier unlisted source codes; exclude historical list dates from recent-use eligibility and post-death events; verify systemic form and consistent coverage-gate denominators; fixed groups and inference checks; separate release diagnostics and dependent suppression | No real analysis under v1.0 or v1.1; synthetic tests only |
| 2026-12-25 | v1.2 integration/disclosure-only amendment: remove embedded earlier-release counts from code and fixtures; require a complete personally reviewed private prior-release ledger, retain cross-release comparisons and withholding, and refreeze with the integrated shared core | No real analysis under this version; no numeric release authorized |
| 2026-12-26 | v1.3 release-gate and wording amendment. (1) Two earlier counts are no longer compared with each other, which had refused every release whose complete ledger held such a pair; new counts are still checked against all new and earlier ones, and withholding is unchanged. (2) A cohort emptied by the site rule now stops at its gate under pandas 3 instead of ending in an error. (3) The 5% to 95% treatment gate, already in the code since v1.0, is added to the table in section 7. (4) Outdated references, the earlier percentage and the approval line corrected. Question, cohort, outcome, models, analyses and thresholds unchanged | No real analysis under any version of this protocol; synthetic tests only |

To amend: edit, add a line here, raise `VERSION`, run `python topics/10-zoster-phn/code/lock.py --write`, run the tests.
