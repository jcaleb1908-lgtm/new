# All of Us portfolio coordination — 2026-12-25 (current)

This tracker supersedes earlier feasibility status lists. It is code-and-literature only; no observed estimates or participant data. Independent coding audit and integration finished for the seven topic packages. The [dated run queue](RUN-QUEUE-DEC25.md) is the operational source of truth. All seven are conditional, not proven findings.

| Topic | Current question / analysis | Latest audited package | Next decision |
|---|---|---|---|
| [03](topics/03-fnd-diagnostic-odyssey/) | Recorded pre-code care before repeated FND versus symptom controls | [PR #39](https://github.com/jcaleb1908-lgtm/new/pull/39), synthetic-tested | Approve protocol, verify matching/observation/balance and release gates in the matching workspace. No true onset claim. |
| [10](topics/10-zoster-phn/) | Episode-linked systemic antiviral timing and recorded PHN | [PR #37](https://github.com/jcaleb1908-lgtm/new/pull/37), locked protocol and tests | Approve protocol, plan extraction and validate exposure routes/types and follow-up before analysis. |
| [19](topics/19-cpic-local-ancestry/) | CYP2D6 prescribing opportunity by local ancestry | [PR #31](https://github.com/jcaleb1908-lgtm/new/pull/31), synthetic-tested sensitivities | Confirm current CPIC source, study question, phase/phenotype/alleles and EHR capture; run only if gate passes. |
| [24](topics/24-notch3-cadasil/) | Recorded recognition among curated NOTCH3 EGFr cysteine-altering variant carriers | [PR #36](https://github.com/jcaleb1908-lgtm/new/pull/36), synthetic-tested | Require investigator sign-off, exact transcript/linkage and observation/release verification. No penetrance claim. |
| [34](topics/34-biospecimen-equity/) | Prediagnostic specimen representation | [PR #38](https://github.com/jcaleb1908-lgtm/new/pull/38), synthetic-tested | Verify dedicated v9 specimen resource/dictionary, collection/status dates, prior release and protocol. |
| [36](topics/36-apoe-local-ancestry/) | APOE ε4 by local ancestry and continuous Flanker performance | [PR #40](https://github.com/jcaleb1908-lgtm/new/pull/40), complete synthetic-tested protocol code; PR #29 superseded | Approve protocol; verify phased alleles, ancestry/PCs, relatedness, cognitive linkage and precision gate. |
| [37](topics/37-slc16a11-pnpla3/) | SLC16A11/PNPLA3 association with recorded liver disease | [PR #28](https://github.com/jcaleb1908-lgtm/new/pull/28), gated exploratory package | Draft remains unapproved. Investigator draft review required before exploratory fitting; final protocol/precision/release approval needed separately. No numeric egress yet. |

These are independent topic packages integrated into main. Source PRs preserve provenance; the scientific gate for each still requires Jonathan's actual workspace and review. Current integration tests use invented fixtures only. Literature-based `EXPECTED_RESULTS.md` notes are context, not desired answers. Keep questions and analysis frozen before observing data.

**Parked (01):** [cholecystectomy pathways](archive/parked/01-cholecystectomy-pathways/). Original framing superseded; no code or compute on proposed replacement until survey-timing/observation requirements and protocol are approved.

**Closed/dropped (13 latest):** 02, 05, 09, 11, 15, 17, 20, 21, 23, 25, 26, 27, 29. See [archive with reasons](archive/dropped/) and [decision registry](PORTFOLIO-DECISION-REGISTRY.md). Topic 20B replacement unapproved. The 16 [earlier exclusions](archive/dropped/EARLIER-EXCLUSIONS.md) are also not proceeding. No scientific inference follows from a drop or a null.

## Integration and release

- The archive preserves the seven active topic paths and the closed record directories. Main integrates current code packages without importing old intermediate numerical content; closure PRs remain archived by reference. Neither merging code nor tests authorizes Workbench activity.
- Run each current topic from main in a separate fresh clone using the exact entrypoint in the queue. Do not combine prior outputs, use shared workspace defaults, or substitute earlier scientific questions.
- Shared ancestry interfaces and offline tests were reconciled before integration. Closure PRs #32/#33/#35 are handled by categorical archival decisions rather than resurrecting obsolete paths. PR #29 is superseded by #40.
- Follow [protocol checklist](PROTOCOL-CHECKLIST.md) and the two-phase rule in [CLAUDE.md](CLAUDE.md). Jonathan alone approves protocols, resource identity, and reviewer-checked final aggregate egress. Nothing internal goes to Git.
