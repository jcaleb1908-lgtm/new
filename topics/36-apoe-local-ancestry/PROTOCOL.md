# Topic 36 — prospective analysis protocol

**Ancestry-specific APOE ε4 effects on executive function in admixed All of Us participants.**

Written 2026-12-25, before any association was fitted and before the analytic sample was assembled. Every
threshold below is a constant in `code/apoe36.py`, so a diff shows any change to it. Nothing here may be changed in
response to a result. A gate that fails means HOLD or DROP, never a looser gate.

Protocol version **`V36-PROTOCOL-2026.12.25-v1.0`**. The runner refuses to start topic 36 until Jonathan supplies this exact string and
affirms his own review of it (section 9), so no query is billed against an unsigned protocol.

CDR v9 `C2025Q4R6`, Controlled Tier. Code-only until Jonathan runs it; no estimate in this file comes from data.

---

## 1. The question

Does one APOE ε4 allele carry a different effect on executive function depending on the **local ancestry of the
haplotype it sits on**? The hypothesis of interest is that the ε4 effect reported in European-ancestry cohorts is
attenuated on African-ancestry haplotypes, which would make a single ε4 risk estimate wrong for admixed people.

This is one question with one primary contrast. It is not a scan.

## 2. Design

Cross-sectional. One observation per person: their first valid Flanker sitting at age 50 or over.

**Population.** Participants in the v9 FLARE local-ancestry release (the putatively admixed subset, autosomes only,
samples with available FLARE calls) who have a Flanker score, are aged 50+ at that sitting, are not flagged as related, and have
education and principal components recorded. The release is a ceiling on the study, not a sample of it: the
non-admixed are absent by design, and the cognitive battery covers the release at a lower rate than it covers the
sequenced cohort as a whole. Both are limitations to state, not to correct.

**Exposure.** ε4 dose per local-ancestry background, read from phased genotypes at rs429358 and rs7412 with the
ancestry of each haplotype at that locus. Positions, alleles and haplotype definitions are declared in
`apoe36.PROVENANCE` with their sources and verified against the release's own records at run time; a file that
names a different variant at those coordinates stops the run.

**Outcome.** Age and score come from the same first finite Flanker sitting at age 50 or over; a score from one sitting is never paired with age from another. The Flanker score, standardised inside the analytic sample, so every estimate is in SD units and is
directly comparable to the published effect and to the gate's detectable difference.

## 3. The primary contrast

**One**, fixed in advance: the ε4 dose effect on an **AFR** background minus the ε4 dose effect on a **EUR**
background. It is a single test and is not adjusted for multiplicity.

Three secondary contrasts (AMR, EAS, SAS against EUR) are reported beside it, Holm-adjusted among themselves. They
cannot be promoted to primary, whatever they show, and a secondary result is not a finding on its own.

## 4. The model

One linear model, in `apoe36.design`. The gate and the fit call the same function, so the power the gate reports is
the power of the model that is actually fitted.

| term | why |
|---|---|
| ε4 dose per background (5) | the exposure; the contrast is between two of them |
| ε2 dose | ε2 is protective and correlated with ε4 status through the haplotype coding |
| local-ancestry dose at APOE (4, EUR reference) | confounding by ancestry at the locus itself |
| age, age² | the strongest predictor of executive function in this range |
| sex | reported sex at birth, as the CDR records it |
| education (categorical, skips kept as a level) | resolved by question name at run time, never a hard-coded concept id; a skip is a level, never a deletion |
| genome-wide principal components 1–10 | population structure beyond the locus |

HC3 robust standard errors — the leverage-corrected sandwich, the conservative choice at this size.

## 5. Gates, in order. Each one can only stop the run

The cell has **no path from a failed gate to an estimate**. A failure prints one allowlisted category and the
association is skipped automatically.

1. **Variant provenance.** Both variants found at their exact position with their exact REF and ALT, and the file's
   own ID agreeing where it carries one. Optionally cross-checked against the release's variant annotation.
2. **Phase and orientation.** Phased calls only; `0/1` is missing. Where genotype and ancestry come from different
   files, haplotype orientation must be corroborated by heterozygous markers on **both** sides and contradicted by
   none.
3. **Relatedness.** The release's flag list must be readable, and must speak the same ID language as the cohort. A
   list that is present and verifiably empty is a fact about the release and the run continues saying so. A list
   that cannot be found, that cannot be parsed, or that names nobody in this cohort, stops the run: excluding
   nobody and calling it relatedness QC would be a false claim. The manifest's delimiter is taken from its own
   first line - tab, comma, whitespace, or a single column - and never sniffed, because a sniffer on a one-column
   list returns a column name as a sample ID. Bytes that are not a readable text table fail closed as unresolved
   rather than reading as an empty list, so no run can exclude nobody by accident.
4. **Endpoint quality.** Every analysed score finite; at least 2,000 people; non-degenerate spread; fewer than half
   the scores on one value; interquartile range between 0.5 and 3 SD.
5. **Covariates.** Education and all ten components present for at least 90% of the analytic sample; age and sex
   complete.
6. **Design and power.** At least 2,000 analytic rows; more than 20 ε4 carriers on **each** of the two contrast
   backgrounds; the contrast estimable in the row space of the adjusted design; smallest detectable difference at
   or below 0.10 SD; and **power at least 0.80 at the plausible effect of 0.075 SD**.

### What the power gate implies, before any data is seen

The published ancestry-specific difference is 0.05 to 0.10 SD, so 0.075 is its midpoint. On balanced synthetic
designs this adjusted model needs **roughly 31,000 analytic rows to reach 0.10 SD and roughly 55,000 to be powered
at 0.075 SD**.

The preliminary feasibility run suggests limited cognitive coverage. The gate is expected to be challenging, and it must not be relaxed after observing results. The run replaces an estimate of feasibility with an auditable design check.

If gate 6 fails, the options are HOLD (await a CDR with more cognitive coverage) or DROP (the prior test of this
interaction in another cohort was already null, and a wide null here adds nothing). Pooling the four cognitive
tasks to enlarge the sample is **not** an option within this protocol: it is a different endpoint and would need
its own protocol written before its own data is seen.

## 6. Prespecified sensitivity analyses

The V36A entrypoint evaluates each sensitivity only if the primary model is fitted, with its own endpoint, covariate, contrast, power and disclosure gates. A sensitivity with a small difference in membership from the primary sample is suppressed; missing twenty-PC coverage does not alter the ten-PC primary sample. Effects are standardized within each analytic sample; the retained-relatedness result is descriptive (HC3, not adjusted for kinship). None can change the primary result; each is a check on its
robustness, and a disagreement is reported as such rather than resolved in favour of the more attractive number.

1. Related samples retained rather than excluded.
2. ε2 carriers excluded rather than adjusted for.
3. Age 60+ rather than 50+.
4. Without education adjustment, to show how much of the estimate it carries.
5. Twenty principal components rather than ten.

## 7. Stopping and reporting rules

- No threshold, contrast, endpoint or covariate set changes after a result is seen.
- A null primary result is reported as a null, with its confidence interval, and the interval is interpreted
  against the published range rather than against zero alone.
- An estimate is never reported without the gate table that licensed it.
- No participant counts or coverages leave V36A gate tables; only categorical gate verdicts and coarse non-count design quantities. Each reported contrast independently clears the carrier floor and estimability check, including the secondary contrasts.
- Estimates, standard errors and p-values are not counts, but they are only reported once the carrier floors have
  been cleared, so no cell behind them is small.
- Scan size and its list-price cost are printed in the run's own table. The bill belongs in the output, not in a
  log line a notebook restart discards.

## 8. Investigator attestation

The run does not start until Jonathan sets both of these in the notebook cell, and the runner stops before any
query if either is missing or does not match:

    V36_PROTOCOL_VERSION = "V36-PROTOCOL-2026.12.25-v1.0"
    V36_INVESTIGATOR_REVIEWED = True

They are deliberately absent from the run guide's cell. Setting them is Jonathan's statement that he has read this
exact version and approves its question, estimand, thresholds and cost limit. They are not a release affirmation:
egress is reviewed separately, after the run, under section 7 and the repository's release rule. Amending the
protocol means a new version string here, which invalidates the old attestation by construction.

## 9. What is still outside this protocol

- **`aux/phasing/` has not been read.** The protocol requires orientation to be corroborated across flanking
  markers, which is a check on the two files agreeing, not a proof that the phasing itself is correct.
- **No replication.** A single cohort, one CDR version.
- **Local ancestry is FLARE's call**, with its own error rate, which this design treats as fixed and known. A
  misassigned haplotype attenuates the contrast toward zero.
