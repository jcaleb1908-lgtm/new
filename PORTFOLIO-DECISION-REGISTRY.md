# Portfolio decision registry — 2026-12-25

One row per topic that had no dedicated analysis-build session, resolving the nine dispositions the
coordination file left pending. Documentation only: nothing here runs, nothing here was run, and no count of
participants appears in this file or is to be added to it.

## How a disposition was reached

Three judgements are kept apart, because in this portfolio they disagree, and a topic can pass all of the
first and still be closed by either of the others:

1. **Feasibility** — are there enough people, exposures and events? Settled in the Workbench screen for every
   topic below. Every one of them cleared its floor. *Feasibility is not, and never was, a reason to proceed.*
2. **Scientific novelty** — does a primary record already answer this estimand, in this cohort or a stronger
   one? Settled against the primary records cited in each row.
3. **Code validity** — does the code implement the estimand the verdict claims? Settled by reading the code,
   not by reading its output.

A dropped topic keeps its code, its folder, its verdict file and its Workbench workspace. Dropping is a
decision not to spend further compute or write a manuscript; it is not a deletion and not a retraction of a
run that already happened. Reopening requires a distinct, defensible question stated in advance — never an
inspection of which result came out significant.

**Citations.** The identifiers in this registry come from the independent primary-record audit of
2026-12-25. Where a row calls a source an abstract or a preprint, it is recorded that way deliberately and
must not be upgraded in a manuscript without reading the full record. The two publisher hosts that would
confirm them (`pubmed.ncbi.nlm.nih.gov`, `doi.org`) are outside this session's network allowlist, so no
citation below was re-opened here.

## The registry

| # | Topic | Disposition | Source of record | Condition to reopen |
|---|---|---|---|---|
| 01 | Cholecystectomy care pathways | **PARK — original formulation only** | Sibia, PMID 38657729 (social vulnerability, recurrent ED use, immediate vs elective pathways); PMID 36102546 (race and insurance, repeat ED use, time to surgery, restricted to surgery within one year) | A *new* question, not the parked one: see "The one conditional question" below. Conditional, not a GO |
| 02 | Persistent post-operative opioid use | **DROP — same cohort, same estimand** | PMID 42574953: All of Us, opioid-naive surgical adults, recurrence in post-operative days 31–180 — the exact definition this topic was built to measure | None identified. The remaining gap (days supply, dispensing) is a data limitation of the CDR, not a question |
| 05 | MS cardiometabolic burden | **DROP — original framing superseded** | PMID 42697105 (MS vs rheumatoid arthritis MACE); PMID 32062442 (diabetes and hypertension management in MS); PMID 39420581 and PMID 37029503 (vascular risk factor trajectories); PMID 35005438 (US claims comorbidity) | A comparator-based design that the cited trajectory and claims work does not already cover. The within-cohort description this repo built is not that design |
| 09 | FIB-4 silent fibrosis care gap | **DROP — direct All of Us comparator** | PMID 42920888, doi:10.1016/j.lana.2026.101676: All of Us, FIB-4 fibrosis risk, missed guideline follow-up and inequitable specialist referral — this topic's care-gap framing, in this cohort, already published | None identified |
| 11 | Dermatologic biologics and neuropathy | **DROP — invalid phenotype, plus overlap** | Code-validity finding below; overlap in BADBIR 2025 (**conference abstract, not a full paper**), PMID 38570894 and PMID 38940240 | Rebuild the cohort so that the dermatologic diagnosis is required at index, then re-establish novelty. Both, in that order, before any compute |
| 21 | GLP-1 RA vs SGLT2 inhibitor, dementia or stroke | **DROP — both arms of the outcome covered** | Dementia: same All of Us v8 cohort, preprint doi:10.64898/2026.08.21.26361012, and published All of Us PheWAS doi:10.1038/s41467-026-72947-y. Stroke: doi:10.1016/j.jacc.2026.02.5123 and PMID 41578841 | None identified. Both outcomes are taken; there is no third outcome this design was powered for |
| 26 | SGLT2 inhibitor vs DPP-4 inhibitor, heart failure | **DROP — direct active comparison published** | doi:10.1001/jamainternmed.2026.6432: the same two classes, the same outcome, in a dispensing-based cohort | None identified. **Explicitly not dropped because our run was null** — see the note below |
| 27 | Discrimination and measured disease control | **DROP — same cohort, both measures** | PMID 42821354 (All of Us, medical discrimination, blood pressure, including treatment and control among people with hypertension); PMID 40421552 (All of Us, perceived discrimination in medical settings, A1c) | None identified. The published work covers both halves of the outcome in the same cohort |
| 29 | Normal-weight central obesity | **DROP — same release, plus pooled cohorts** | Same v9 data: All of Us WHtR preprint doi:10.64898/2026.11.04.26367325. Pooled waist circumference and waist-to-hip: JACC doi:10.1016/j.jacc.2026.05.050 | None identified. The waist-to-hip-specific, normal-BMI, incident-outcome angle this topic reserved for itself is what the JACC pooled analysis reports |

### Why 26 is not a null-driven drop

Topic 26 is dropped because a direct active comparison of the same two drug classes on the same outcome
exists in a cohort with real dispensing data. That is a novelty decision and it would stand unchanged if our
own run had produced a large effect in either direction.

This distinction has to be written down, because the run also exposed a design limit — first recorded
prescription is not a first fill, there is no days supply, nobody is censored at switching, and heart-failure
capture is partial. Those are reasons this design could not adjudicate the question *either way*. Dropping a
topic because its result was unwelcome would be outcome-dependent reporting; dropping it because the question
is answered elsewhere, and because the design could not have answered it, is neither.

### The code-validity finding, read from the code

Topic 11's arms are defined by drug class alone. `V11_derm_neuropathy.py` passes `arm_a="biologic_derm"` and
`arm_b="nonbiologic_derm"` into `designs.run_target_trial`, which takes no parameter that could require a
dermatologic diagnosis at index; its extraction requests diagnosis families only for the outcome, the
exclusions and the shared covariates. The arm definitions in `pmcore.RX` are TNF, IL-17 and IL-23 agents
against methotrexate, acitretin, cyclosporine, apremilast and deucravacitinib — drug classes prescribed
across rheumatology, gastroenterology and transplant medicine, not only in skin disease.

So the cohort the verdict file describes as "people who already have the skin disease" is, in code, people who
started one of two drug classes for any indication. The estimand is therefore not the one reported, and the
comparison it produced cannot be interpreted as written, whatever its confidence interval. This was found by
reading the source, not by inspecting results, and it is the reason topic 11's drop does not rest on the
BADBIR abstract alone.

Nothing in this registry edits that code. The finding is recorded so that the next person to open the file
reads it before the file's own comment header.

## The one conditional question

Topic 01 is parked, and one question near it may be distinct. It is recorded here so it is not reinvented,
and it is **conditional, not approved**:

- **Intervention / exposure:** a fixed, pre-index individual access barrier, taken from survey response —
  fixed before the index date, not measured after it.
- **Cohort:** people with gallstone disease, **including those who never undergo an operation**. Including
  non-surgical patients is the whole point: the cited prior work conditions on surgery, one of them on surgery
  within a year, which removes the pathway this question is about.
- **Primary outcome:** a mutually exclusive competing care-pathway model — each person enters exactly one
  pathway, with the non-surgical pathway as a state rather than as censoring.
- **One-run requirements:** survey-timing validity (the barrier item must be answerable before the index date
  for the people counted) and observation validity (enough recorded follow-up to assign a pathway without
  reading absence of a code as absence of an event). If either fails, the question fails with it.

Both conditions are **unverified**. Until they are checked, this is not a GO, no cell is to be written for it,
and no compute is to be spent. No other replacement estimand is proposed for any topic in this registry; where
a row says "None identified", that is the finding, not an invitation to invent one.

## What this registry does not do

- It does not delete code, folders, verdict files, run folders or workspaces.
- It does not edit any topic's analysis code.
- It does not change the disposition of 15, 17, 20, 23 (closed or dropped elsewhere), of 20B (unapproved), or
  of the topics with their own sessions: 19, 36, 37, 24, 34, 03, 10, 25.
- It records no participant counts, and none are to be added to it.
