# All of Us portfolio coordination — 2026-12-25

This is a code-and-literature-only work tracker. No Workbench results are stored here. A feasibility pass is not a scientific novelty or code-validity pass. A conditional project proceeds only after its protocol, provenance, feasibility and disclosure gates are satisfied. All expected-results notes are literature-based interpretation briefs and must not steer the analysis toward significance.

## Active and conditional analysis workstreams

| Topic | Idea | GitHub PR/status | Next code work |
|---|---|---|---|
| 19 | CYP2D6 prescribing opportunity × local ancestry | [#31](https://github.com/jcaleb1908-lgtm/new/pull/31) open | Codex fixed all six prespecified sensitivities and reused gate inputs; joint release review added. 34 synthetic unit tests plus reader suite passed (commit `0b5a7682`). Confirm distinct estimand from 2026 pharmacogenomics paper and sign protocol before run. |
| 36 | APOE ε4 × local ancestry, continuous cognition | [#29](https://github.com/jcaleb1908-lgtm/new/pull/29) preliminary, superseded by full association work | Recover interrupted protocol and tests into fresh clean checkout; complete end-to-end conditional association. |
| 37 | SLC16A11 × PNPLA3, liver disease proxy | [#28](https://github.com/jcaleb1908-lgtm/new/pull/28) open | Codex moved case and QC gates before fitting, fixed local dosage alignment and independent global ADMIX reference, and tested adequately powered GO and undersized STOP paths. Four offline suites passed (commit `a2e82a6`); investigator sign-off before run. |
| 24 | NOTCH3/CADASIL recorded recognition | Incomplete, separate code session | Final novelty check; canonical variant/domain definition, observation and code-validity gate, one-run analysis or close. |
| 34 | Biospecimen equity and prediagnostic availability | Incomplete, separate code session | Exact inventory source/availability schema, unique-person prediagnostic window, cascade and equivalence analysis. |
| 03 | Functional neurological disorder diagnostic odyssey | Incomplete, separate code session | Build time-aligned pre-code utilization compared with symptom controls; no legacy counts-only substitute. |
| 10 | Zoster antiviral timing and PHN | Incomplete, separate code session | Episode-linked treatment timing rather than first-ever antiviral; observation and descriptive PHN checks. |
| 25 | IBD recorded diagnostic pathway | Incomplete, separate code session | Fixed symptom-to-code window, pre-index observation and utilization, no data-driven cut-point substitution; conditional novelty. |

Each topic has `literature/EXPECTED_RESULTS.md`. These are contextual expectations, not targets or observed results.

## Closed / stop-run candidates

| Topic | Idea | Disposition |
|---|---|---|
| 15 | Sickle cell trait | Closed; closely overlapping prior publication, [#15](https://github.com/jcaleb1908-lgtm/new/pull/15) merged. |
| 17 | Prodromal digital phenotyping | Drop on longitudinal power/measurement requirements; guard in [#32](https://github.com/jcaleb1908-lgtm/new/pull/32). |
| 20 | mtDNA and microvascular disease | Original framing closed; unapproved replacement also on hold, [#30](https://github.com/jcaleb1908-lgtm/new/pull/30) merged. |
| 23 | TTR/FH recorded recognition gap | Drop for prior publication and nonidentifiable comparison; guard in [#33](https://github.com/jcaleb1908-lgtm/new/pull/33). |

Do not run closed projects even if a legacy runner still accepts them. The unmerged closure guards are to be incorporated in the next reviewed release.

## Portfolio-level disposition check — resolved 2026-12-25

These earlier feasibility-screened projects had no dedicated analysis-build session because the independent novelty audit recommended dropping their original formulations, or identified an invalid design. That audit is complete against primary records and the dispositions are now settled in **[`PORTFOLIO-DECISION-REGISTRY.md`](PORTFOLIO-DECISION-REGISTRY.md)**, which carries the source of record and the condition to reopen for each. Reopen only for a distinct defensible question stated in advance, never after inspecting significance.

| Topic | Earlier idea | Disposition |
|---|---|---|
| 01 | Cholecystectomy pathways | PARK, original formulation only. One conditional new question recorded in the registry; not a GO. |
| 02 | Persistent postoperative opioids | DROP; same All of Us cohort and definition. |
| 05 | MS cardiometabolic burden | DROP; original framing superseded. |
| 09 | FIB-4 fibrosis care gap | DROP; direct All of Us comparator. |
| 11 | Derm biologics/neuropathy | DROP; invalid phenotype (arms are drug-class only, no required dermatologic diagnosis) plus overlap. |
| 21 | GLP-1 vs SGLT2 dementia/stroke | DROP; both outcome arms covered, dementia in the same cohort. |
| 26 | SGLT2 vs DPP-4 heart failure | DROP; direct active comparison published. Not dropped for being null. |
| 27 | Discrimination and measured control | DROP; same All of Us cohort, both BP and A1c. |
| 29 | Normal-weight central obesity | DROP; same v9 release plus pooled waist cohorts. |

Code, folders, verdict files, run folders and workspaces are preserved for every row above. A drop stops further compute and manuscript work; it deletes nothing.

The portfolio-level gates these dispositions were made under, and the one-run build rules, are in **[`PROTOCOL-CHECKLIST.md`](PROTOCOL-CHECKLIST.md)**.

## Integration and release order

- Refresh or re-clone the clean repository before any edits or pushes. Do not merge historical stale checkouts back. Preserve uncommitted code via reviewed code-only patches, not a merge of old history.
- The shared local-ancestry reader is consumed by related topic packages; coordinate the interface fixes in #28, #31 and topic 36 before integration. PR #29 is not a complete phased APOE analysis.
- No branch merge or real Workbench run is implied by this status tracker. Validate each approved package with synthetic fixtures and a single guarded entrypoint. Keep real internal analysis unmasked inside the Workbench; run the final multi-table/figure release review before any approved external export.
