# Topic 19 — preregistered analysis protocol

**Title.** Among recorded codeine or tramadol prescribing opportunities in All of Us, the proportion of
participants carrying a CYP2D6 poor- or ultrarapid-metaboliser phenotype, described across locus-level African
ancestry dosage at *CYP2D6*.

**Version** 1.0 · **Written** 2026-12-25 · **Status: PREREGISTRATION. Not yet run. No result exists.**
Written before any look at the data, against a feasibility gate whose thresholds were fixed before this document
(`V19_cyp2d6_gate.py`, branch `codex/parked-feasibility-gates`, 2026-12-25).

**Analysis code.** `V19A_cyp2d6_opportunity.py`, which refuses to compute anything unless the gate returns
`CONTINUE_TO_PROTOCOL`.

---

## 1. What this study is, in one sentence

A **descriptive** comparison of how often a CPIC "avoid" CYP2D6 phenotype co-occurs with a recorded opportunity to
prescribe codeine or tramadol, across groups defined by how many of a participant's two chromosomes carry African
ancestry at the *CYP2D6* locus.

## 2. What this study is not, and will not claim

These are commitments, not caveats. Each names a claim the design cannot support, and the analysis code is written
so that the claim cannot be read out of its output.

| Will not claim | Why the design cannot support it |
|---|---|
| That a star allele sits on a chromosome of a given ancestry | A star diplotype has no phase: `*1/*2` does not say which chromosome carries `*2`, and CYP2D6 star alleles include structural and copy-number events that are not phased SNPs. Ancestry enters only as a **count over both chromosomes at the locus** |
| That genotyping or star-allele calling is more or less accurate in any ancestry group | The release's high/low concordance split is gene-level QC and carries no per-participant, ancestry-specific accuracy information. Only `high_concordance` CYP2D6 is used, and the split is never a variable |
| That any participant took, was dispensed, or filled a drug | `drug_exposure` records a prescription. This CDR has no dispensing data and `days_supply` is mostly missing |
| That any prescription was wrong, inappropriate, or a medical error | Nothing in the CDR records what the prescriber knew, considered, monitored, or discussed. No CYP2D6 result was available to most prescribers at the time |
| That ancestry causes, or is caused by, any difference observed | Ancestry at a locus tracks global ancestry, which tracks site, insurance, referral and prescriber. No adjustment here separates them |
| That any difference generalises beyond All of Us participants with EHR data | Per M41 the target population is exactly that, and it is a volunteer cohort with differential EHR capture |
| A mismatch rate, an actionability rate, or any comparison to the published audit | The published *Sci Transl Med* All of Us audit used a different, properly actionability-specific definition across 16 genes. This study's single narrow pair is not comparable to it and will not be presented beside it |

## 3. Objective and estimand

**Target population.** All of Us participants in CDR v9 `C2025Q4R6` with (a) short-read WGS with an eligible
`high_concordance` CYP2D6 call, (b) a usable FLARE local-ancestry call spanning *CYP2D6*, and (c) at least one
recorded codeine or tramadol prescribing opportunity on or before the CDR cutoff (2025-01-01).

**Unit of analysis.** The participant. A participant with several opportunities contributes once.

**Stratifier (not an exposure).** `afr_copy` ∈ {0, 1, 2}: the number of a participant's two chromosomes called
African ancestry at the *CYP2D6* locus. Called a stratifier throughout, deliberately: it is not manipulable, not
assigned, and not interpreted as a cause.

**Outcome.** `avoid` ∈ {0, 1}: the CYP2D6 phenotype is poor metaboliser (PM) or ultrarapid metaboliser (UM) — the
two CPIC CYP2D6 phenotypes carrying a strong "avoid" recommendation for codeine and tramadol. Intermediate and
normal metabolisers are `avoid = 0`. An unrecognised or incoherent phenotype is **ineligible**, not `avoid = 0`.

**Primary estimand.** The difference in the proportion `avoid = 1` between `afr_copy ≥ 1` and `afr_copy = 0`, among
the target population. A **prevalence difference in a defined cohort**, not a risk, rate, hazard or effect.

**Secondary estimand.** The same proportion within each of `afr_copy` = 0, 1, 2 separately, reported when and only
when every cell clears the disclosure floor.

**Direction of interest is not specified** because none is hypothesised. The study is descriptive; a difference in
either direction, or none, is a complete answer.

## 4. Data sources, fixed

| Source | Exact object |
|---|---|
| CDR | BigQuery dataset ending `.C2025Q4R6` (asserted at run time; any other value aborts) |
| Star alleles | `<release>/wgs/short_read/snpindel/aux/pgx/high_concordance/cyp2d6_cohort_foxtrot_results.tsv` — exactly one matching file required |
| Local ancestry | `<release>/wgs/short_read/snpindel/aux/local_ancestry_inference/v9/local/chr22.anc.vcf.gz` + `.tbi`, read through its tabix index |
| Ancestry code map | `local_ancestry_inference/v9/ancestry_groups.tsv`, required to agree with the VCF's own `##ANCESTRY` header |
| Drug concepts | `concept` and `concept_ancestor` in the same CDR |
| Gene bounds check | `variant_annotation_table_CDRv9` (`contig`, `position`, `gene_symbol`) |

`v9` is verified from the release root; a root that cannot be verified as v9 aborts.

## 5. Eligibility, in the order applied

1. `gene` is `CYP2D6`, from the single `high_concordance` file.
2. `cyrius_filter` is `PASS`.
3. `phenotype` normalises to exactly one of PM, IM, NM, UM (case, separators and a `CYP2D6 ` prefix normalised;
   **no substring matching**).
4. `activity_score` is finite, ≥ 0, and its CPIC band (`0` → PM, `< 1.25` → IM, `≤ 2.25` → NM, `> 2.25` → UM)
   **agrees with** the called phenotype. A call that disagrees with itself is dropped.
5. `copy_number` is a finite non-negative integer. Zero is permitted — a whole-gene deletion is a real call.
6. `genotype` is non-empty and not a null-like token.
7. `person_id` is non-empty and appears exactly once in the file.
8. A FLARE call exists with two valid ancestry labels at every marker in the gene body **and** at the nearest
   bracketing marker on each side within 10 kb, and the sorted ancestry pair is identical at all of them.
9. At least one recorded codeine or tramadol prescribing opportunity (§7).

Every exclusion is counted and reported as a flow table, suppressed per §12.

## 6. CPIC pair validation, fixed in advance

The only drug–gene pairs in this study are **CYP2D6 × codeine** and **CYP2D6 × tramadol**.

**Source.** Crews et al., *Clinical Pharmacogenetics Implementation Consortium Guideline for CYP2D6, OPRM1, and
COMT Genotypes and Select Opioid Therapy*, **PMID 33387367**, **doi:10.1002/cpt.2149**, tables 2–3. Open copies:
`https://pmc.ncbi.nlm.nih.gov/articles/PMC8249478/` and the official PDF
`https://files.cpicpgx.org/data/guideline/publication/opioids/2020/33387367.pdf`. (CPIC files this under its 2020
opioid guideline series; *Clin Pharmacol Ther* published it in 2021. Both refer to the same PMID.)

**The guideline content this study relies on**, as reported to the authoring session on 2026-12-25 from the
primary sources above:

| Phenotype | Activity score | Codeine | Tramadol |
|---|---|---|---|
| Poor metaboliser (PM) | 0 | **Avoid** — insufficient efficacy | **Avoid** — insufficient efficacy |
| Intermediate metaboliser (IM) | — | Standard starting dose | Standard starting dose |
| Normal metaboliser (NM) | — | Standard starting dose | Standard starting dose |
| Ultrarapid metaboliser (UM) | > 2.25 | **Avoid** — toxicity | **Avoid** — toxicity |

On that content, `avoid = {PM, UM}` is the right set and **IM is explicitly not avoidance** — which is what §3 and
the gate already implement — and the activity-score boundaries (`0` → PM, `> 2.25` → UM) agree with the bands the
gate uses for its coherence check (§5.4).

**What the authoring session did and did not establish.** It checked that the reported content matches what the
code implements, and it does. It did **not** read the guideline: `cpicpgx.org`, `files.cpicpgx.org` and
`pmc.ncbi.nlm.nih.gov` are all refused by this session's network policy and a request to allow them was declined.
So the table above is **reported content, not an attested verification**, and nothing in this file should be read
as a record that anyone has signed off on it.

**To close before signature**, by the investigator, against the primary sources:

1. confirm the table above, in particular that IM is not an avoidance phenotype;
2. confirm the guideline has not been **superseded** — unknowable from this session, whose agent's training data
   ends May 2026 — by checking CPIC's guideline index;
3. record the confirmation in §15 with a date.

**Investigator sign-off is outstanding and this protocol is not signed.** If a later guideline version changes the
avoidance set or the activity-score boundaries, the protocol is amended before any run, not after.

No other gene, no other drug, and no `pmcore.RX` ingredient-name family is used. Name matching is not used at all.

## 7. Drug concept definition and validation

1. Resolve the two RxNorm **ingredients** in the live CDR: `vocabulary_id = 'RxNorm'`,
   `concept_class_id = 'Ingredient'`, `standard_concept = 'S'`, `invalid_reason IS NULL`,
   `LOWER(concept_name) IN ('codeine','tramadol')`.
2. **Validation, aborting**: exactly two concepts, one per ingredient, no duplicate ingredient and no duplicate
   `concept_id`. A CDR that returns anything else aborts rather than guessing.
3. Expand to the ingredients' descendants through `concept_ancestor`, union the two roots. This deliberately
   includes combination products (for example acetaminophen–codeine), which an ingredient-name list would miss.
4. A **prescribing opportunity** is one `drug_exposure` row whose `drug_concept_id` is in that set and whose
   `drug_exposure_start_date` is not null.

Reported, as a count of concepts (not of people, so not subject to the person floor): how many descendant concepts
each ingredient contributed, and how many of those appear in any `drug_exposure` row.

## 8. Index date, observation window, and timing

- **Index date**: the participant's **earliest** qualifying `drug_exposure_start_date`. Earliest, not latest, so
  the index cannot be chosen by anything measured later.
- **Observation window**: all CDR data to the cutoff **2025-01-01**. Nothing after the cutoff exists.
- **Genotype timing**: the CYP2D6 call and the ancestry call are **time-invariant germline attributes** and are
  not windowed. They were produced after most prescriptions were written; this is stated as a limitation (§11),
  not modelled.
- **No washout, no look-back requirement, no censoring.** There is no follow-up: the outcome is a germline
  phenotype, so no person-time is accrued and no survival or rate model is appropriate. Any such model would be a
  protocol deviation.
- **Minimum EHR presence**: none required for the primary analysis, because a recorded prescription is itself
  evidence of EHR presence. A sensitivity analysis (§10, S3) adds one.

## 9. Denominator

The denominator of every proportion is **participants who satisfy §5 in full**, that is: eligible CYP2D6 call,
usable spanning ancestry call, and at least one recorded opportunity. It is reported once, as a single number, and
every proportion in the study uses it or a stratum of it. No proportion is reported against a denominator that is
not printed beside it.

Participants excluded at any step of §5 are **not** in the denominator and are not imputed into it.

## 10. Analysis

### Primary

1. The eligibility flow table (§5), suppressed.
2. The denominator, and `avoid` counts and proportions by `afr_copy ≥ 1` versus `afr_copy = 0`.
3. The **prevalence difference** between those two groups, with a 95% **Wilson score interval for each
   proportion** and a **Newcombe hybrid-score interval for their difference**. Newcombe is chosen in advance
   because it behaves at the small and extreme proportions this study may produce, where a Wald interval does not.
4. The prevalence ratio with a 95% interval, reported as secondary to the difference, because a ratio at a small
   baseline proportion exaggerates.

No p-value is reported and no hypothesis is tested. The study is descriptive and a null is not a finding here.

### Pre-specified sensitivity analyses

Fixed now so that none can be chosen after seeing the primary result. Each is reported whether or not it agrees
with the primary analysis, and none replaces it.

| | Analysis | Why fixed in advance |
|---|---|---|
| S1 | Three-level `afr_copy` (0, 1, 2) instead of collapsed | Collapsing is a sparsity concession; if the data support three levels, the dose pattern is the more informative description |
| S2 | PM and UM reported separately | They are opposite metabolic phenotypes that share a recommendation. If their ancestry patterns differ, collapsing them hides it |
| S3 | Restricted to participants with ≥ 2 distinct non-null EHR visit start dates within the observation window | Tests whether the pattern is driven by participants with minimal records |
| S4 | Codeine-only and tramadol-only opportunities, separately (exclusive of participants with both ingredients recorded during the observation window) | The two drugs have different prescribing contexts |
| S5 | Index year on or after 2015 | Tests sensitivity to the era of record capture |
| S6 | Ancestry homogeneity relaxed to the gene body only, dropping the flank requirement (uses the same indexed marker read; retains participants only if all body markers agree) | Quantifies how much the §5.8 filter, which preferentially excludes recently admixed participants, shapes the result |

### Sparse strata, missingness and selection

- **Sparse strata.** Any stratum whose denominator is below 100 participants is reported as "not estimated" and no
  proportion is computed for it. Any cell of 1–20 is suppressed per §12. The collapsed primary analysis exists
  precisely so the study has a reportable answer when three levels are too thin.
- **Missingness is not imputed, anywhere.** Each exclusion in §5 is a count in the flow table. A participant
  missing a CYP2D6 call, an ancestry call or an opportunity is excluded, never imputed to a reference level. There
  is no multiple imputation in this protocol.
- **Selection is acknowledged, not corrected.** The denominator is a triple intersection — genotyped, ancestry-
  callable, and prescribed — and each is non-random with respect to ancestry and healthcare access. No weighting
  or selection model is applied, because none can be validated here. The flow table is the honest statement of it,
  and §11 carries the consequence.

## 11. Limitations, stated in the report

1. **Ancestry labels are coarse.** All of Us's reference panel does not separate sub-Saharan from other African
   ancestry, so "African ancestry at this locus" is a broad label. CYP2D6 star alleles including `*17`, `*29` and
   `*41` differ in frequency between African populations, so a single African label averages over real variation.
2. **Local ancestry at one locus is not individual ancestry**, and is strongly correlated with global ancestry,
   which is correlated with site, insurance, referral pattern and prescriber. A difference may be any of those.
3. **The homogeneity filter (§5.8) preferentially excludes recently admixed participants** — precisely the people
   the dosage contrast is about. S6 quantifies it; it cannot be removed without admitting ancestry-switch
   artefacts.
4. **EHR ascertainment is differential.** All of Us participants contribute records from participating providers
   only; a prescription written elsewhere is invisible. Capture differs by site and by participant engagement,
   both of which correlate with ancestry.
5. **A prescription is not a dispensing and not an ingestion.**
6. **Prescribers were almost all blind to CYP2D6 status**, so the co-occurrence describes the prescribing
   environment rather than any decision made with genetic information in hand.
7. **Volunteer cohort.** Not a probability sample of any population.
8. **Guideline currency** (§6). The drug–gene content the study rests on was reported from the primary CPIC
   sources and matches what the code implements, but the authoring session could not read those sources itself
   and cannot establish that the guideline is current. Both are confirmed by the investigator at sign-off.
9. **The CYP2D6 gene bounds** used by the gate are verified in-run against the CDR's own annotation (§13), not
   against NCBI, which the authoring session could not reach.

## 12. Disclosure safeguards

- Complete the primary and all sensitivity estimates internally first. V19A then performs one joint
  membership-based disclosure pass over the eligibility flow and every contrast, using aou_core.leak_hidden
  to detect small counts derivable through overlapping groups. Each table also passes aou_core.suppress;
  hidden source counts blank dependent estimates. The investigator reviews the complete proposed release,
  figures and prose together before any export. A failed/incomplete analysis is not a release.
  No real raw result, data or identifiers may leave the Workbench.
- Proportions and intervals are **blanked whenever either of their source counts is suppressed**, because an
  interval reveals its numerator.
- No `person_id` is printed, written or returned. No genotype, diplotype, or per-participant row leaves the run
  folder. No star-allele frequency table is produced.
- The strata are only `afr_copy` and `avoid`; no further cross-tabulation by site, age, sex or any other variable
  is in this protocol, because finer strata make 1–20 cells unavoidable.
- Exceptions are reported as a named stage, never as a traceback, so no identifier can reach the log.
- Only the suppressed aggregate tables are eligible for export, and the export affirmation is Jonathan's alone.

## 13. Feasibility gate, preserved prospectively

The analysis does not compute an estimate unless `V19_cyp2d6_gate.py` returns `CONTINUE_TO_PROTOCOL`. The gate's
thresholds were fixed before this protocol and are **not** re-tuned by it:

| Threshold | Value |
|---|---|
| `MIN_AVOID_TOTAL` — participants with `avoid = 1` overall | 500 |
| `MIN_AVOID_GROUP` — `avoid = 1` in each ancestry group | 200 |
| `MIN_OTHER_GROUP` — `avoid = 0` in each ancestry group | 200 |

These are **feasibility floors, not a power calculation**, and the report says so. No power calculation is offered,
because a descriptive prevalence difference with pre-specified intervals does not need one and quoting one would
imply a hypothesis test this study does not perform.

**Gate outcomes and the response to each, fixed now:**

| Gate returns | Action |
|---|---|
| `CONTINUE_TO_PROTOCOL` | Run this protocol, once, as written |
| `HOLD_PRELIMINARY_GATE` | **HOLD.** Report that eligible opportunities are too few. Do not widen the drug set, the gene set, the phenotype definition or the ancestry grouping to reach a threshold. If a hold is final, **DROP** topic 19 |
| `INCONCLUSIVE_<STAGE>` | Debug only the named stage. No analysis, no partial result, no substitute question |

**Coordinate check, in the same run.** The gate's *CYP2D6* window (`chr22:42,126,499–42,130,810`) is compared
in-run against `MIN(position)`/`MAX(position)` for `gene_symbol = 'CYP2D6'`, `contig = 'chr22'` in
`variant_annotation_table_CDRv9`, and the relationship is reported categorically. No separate Workbench visit is
required. A window that does not contain the annotated span is reported as a coordinate finding and **the analysis
does not proceed on it**.

## 14. Deviations

Any departure from this document is recorded in `topics/19-cpic-local-ancestry/DEVIATIONS.md` before the changed
analysis is run, with the date, what changed, and why. Three deviations are **not permitted at all**: widening the
drug or gene set after seeing a gate or a count; adding a stratifier not listed in §3; and converting the
descriptive estimand into a causal, predictive or clinical-decision claim.

## 15. Authorship, roles and status

Jonathan Barreto-Nieves runs every secure notebook and is the only person who affirms an export. PI: Yaritza
Inostroza-Nieves. This protocol was drafted before data access, by an agent with no access to the Workbench, from
public code and synthetic fixtures.

**Sign-off record.** Empty. To be completed by the investigator, with a date, covering §6 items 1–3.

| Date | Who | Confirmed | Signature |
|---|---|---|---|
| — | — | *Not yet confirmed* | — |

**This protocol is not signed. No result from it exists. STUDY-LIFECYCLE stage 4 is not complete.**
