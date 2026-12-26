# Topic 37 — draft protocol for SLC16A11 conditional on PNPLA3

**DRAFT, UNAPPROVED — V37-DRAFT-2026.12.26-v1.2.** This records the implemented analysis plan and its unresolved specifications after earlier feasibility and technical work, before a proposed subsequent analysis. It is not preregistration, approval, or evidence that outcomes have never been seen. No actual results are reproduced here. Earlier feasibility/exploratory exposure is a limitation; a later signature cannot retroactively make those analyses confirmatory. Record prior access to outcomes and deviations in the eventual approved protocol.

**Revision V37-DRAFT-2026.12.26-v1.2, superseding V37-DRAFT-2026.12.25-v1.1 (26 December 2026).** Two changes, both confined to §5 and §6, and
both about precision rather than about what is being asked:

1. §5's characterisation of the planning MDE as a "ceiling/optimistic approximation" was **wrong** and is corrected.
   It ignores the covariates, which flatters it, but it also fixes N and the exposure fraction at hypothetical
   values, which can understate a real cohort. Its error has no known sign.
2. The adjusted-design precision check that v1.1 required but left unimplemented now exists, with two bounds and a
   table of its own, and §6 moves it from outstanding to implemented.

**Nothing else changed.** The question, estimand, population, genotype rules, outcome and covariate definitions,
model family, the six-row PLAN, the multiplicity correction, every existing floor and the whole of §7 are
unaltered from v1.1, and no threshold was relaxed: the one numeric bound added is the 1.35 v1.1 had already
adopted, now applied to the real design as well as the hypothetical one. The new gates can only stop a fit.
An investigator who read v1.1 need re-read only §5, §6 and this note. The version string is nonetheless different,
so an attestation prepared against v1.1 will be refused by the runner until it is re-entered: that refusal is the
mechanism working, not a fault.

## 1. Question and design

Among participants in the v9 Controlled Tier phased and FLARE local-ancestry releases with valid linkage and an EHR visit, is the phased five-SNP SLC16A11 haplotype associated with recorded liver-disease prevalence after conditioning on PNPLA3 rs738409 and adjustment for age, recorded gender and local and genome-wide ancestry? Primary estimand is a modified-Poisson adjusted **prevalence ratio per additional risk haplotype**, not an odds ratio, incidence rate, risk, causal effect, or interaction. Cross-sectional electronic-record ascertainment over the available observation period. A noncarrier is a participant with zero called risk haplotypes, not a person lacking genotype. No clinical diagnosis or steatosis imaging is inferred. The conditional question, rather than replication of well-established SLC16A11 and PNPLA3 associations, is the candidate increment in novelty; complete a focused full-text novelty review before manuscript work.

Prior evidence: the clean main branch's [literature/EXPECTED_RESULTS.md](https://github.com/jcaleb1908-lgtm/new/blob/main/topics/37-slc16a11-pnpla3/literature/EXPECTED_RESULTS.md) is a literature-only interpretation brief (not present on this topic branch when drafted). It cites SIGMA 2014 (doi:10.1038/nature12828), Rusu 2017 (PMID 28666119), HCHS/SOL 2019 (doi:10.1038/s41598-018-35707-7), Romeo 2008 (doi:10.1038/ng.257) and 2026 noninvasive steatosis work (doi:10.1210/jendso/bvag249). The brief does not establish a liver-effect magnitude; a positive conditional association, attenuation or precise null are all plausible. Verify citations/full text; never select an analysis or threshold because it agrees with these expectations.

## 2. Population, source and genotype

Use the linked CDR v9 `C2025Q4R6`; no other release or workspace's caches. Join the full-density phased chr17/22 callsets and FLARE by sample ID, then numeric verified person ID in CDR, never column position. Restrict to the FLARE-admixed subset and both valid SLC16A11 haplotypes with all five sites called and per-haplotype local ancestry, callable PNPLA3, at least one EHR visit (source-pattern filtered by shared visit extractor), finite age at the shared CDR reference cutoff (2025-01-01), complete genome-wide ancestry and not flagged in release relatedness list. Missingness excludes rows rather than recoding as unaffected; missing recorded gender is a Not reported category. No explicit adult-age restriction, uniform observation duration, or enrollment landmark is implemented. Report selection and limits of EHR capture.

Read exact GRCh38 variant positions and REF/risk ALT from the release; phased callset lookup per position. Protein numbering follows the original diabetes literature and differs by 24 residues from the gnomAD current transcript:

| Locus | Variant | GRCh38 position | REF > risk ALT | Legacy protein |
|---|---|---:|---|---|
| chr17 SLC16A11 | rs75493593 | 7041768 | G>T | P443T |
| | rs75418188 | 7042164 | C>T | G340S |
| | rs13342232 | 7042621 | A>G | L187L |
| | rs13342692 | 7042968 | T>C | D127G |
| | rs117767867 | 7043011 | C>T | V113I |
| chr22 PNPLA3 | rs738409 | 43928847 | C>G | I148M |

On each SLC16A11 chromosome the five-SNP exposure is precisely all five risk alleles in cis. The two-SNP comparison carries risk ALT at D127G and L187L and REF at the three discriminating SNPs. All REF is reference; other called patterns are other, not automatically the five-SNP exposure. Unphased/missing or ancestry-discontinuous haplotypes are missing. Count five-SNP and two-SNP haplotypes separately as 0/1/2. PNPLA3 is G allele dosage 0/1/2. Any missed, unphased or non-risk alternative allele code (including code 2) makes this genotype uncallable and excludes that row.

FLARE local ancestry codes from ancestry_groups.tsv, with header consistency check where available. Verify orientation using overlapping heterozygous REF/risk pairs (at least one informative pair, pooled as-written agreement ≥0.99). On each flank of SLC16A11 retain only samples with ≥1 informative heterozygous shared marker and unanimous phase agreement. Require both flanks; no orientation substitution or global-ancestry proxy. An ancestry discontinuity/missing call inside gene excludes that chromosome. Use local copy counts by ancestry across both chromosomes; carrier-by-risk-chromosome tabulation is descriptive only (two-risk-haplotype carriers assigned to first chromosome in table 12), not an ancestry-stratified causal effect.

Genome-wide PCs from ancestry_preds.tsv, otherwise release RYE admixture Q/FAM if PCs unavailable. Join by ID; finite complete PCs or valid complete admixture proportions in [0,1] summing to 1 within 0.001. No averaging only the study chromosomes. In each model omit constants; drop one separately selected local and global admixture reference (local EUR if varying, else most prevalent varying component with deterministic tie-break; independent global most prevalent varying component). Varying PCs all enter. Relatedness requires one readable, uniquely named flag-list file, validated numeric ID header and values; exclude flagged samples; valid empty list permitted; missing or malformed list stops. Verify provenance and ID match with the release dictionary before analysis; the code rejects a nonempty manifest with no ID matching the dense chr17 phased release; the cluster-selection semantics still require verification from the release documentation.

## 3. Outcome and covariates — implemented definitions, not yet approved

Topic-specific query in `code/design37.py` resolves source ICD-10-CM and ICD-9-CM concepts in the Condition domain and reads only `condition_occurrence` with a date on or before the fixed CDR reference cutoff (2025-01-01). No old shared diagnosis cache is reused. Cases require ≥2 distinct qualifying dates separated by ≥30 days within a set. Primary is union of independently qualifying liver_dx and cirrhosis sets (not two codes pooled across sets): liver_dx regex `^(K7[0-6]|571|572\\.[2-8])`, cirrhosis `^(K70\\.3|K74|571\\.2|571\\.5)`. Cirrhosis sensitivity uses that latter set alone. The T2D positive control uses E11 and ICD-9 250.x0/250.x2 (excludes explicit type 1, gestational and other diabetes code families). Unrecorded case means no qualifying documented diagnosis, not proven disease absence. A broad liver-disease outcome is not a validated metabolic/MASLD phenotype; it includes nonmetabolic causes. The planned question must be approved as **broad recorded liver disease** or an independently justified phenotype amendment must precede outcome inspection.

Adjusted model uses numeric age, PNPLA3 dosage, local ancestry counts, and PCs or admixture covariates; recorded gender uses CDR person.gender_concept_id (not sex assigned at birth). Fixed, outcome-independent categories are Female, Male, other recorded, and not reported; omit one observed category by fixed order and omit constant indicators, never pool based on outcome. No BMI, diabetes, alcohol, viral hepatitis, metabolic covariate, or EHR observation-duration adjustment is implemented. Lack of adequate ascertainment control and residual confounding limit interpretation.

## 4. Exact model family and fixed plan

All six rows in PLAN are retained. For binary outcomes, fit crude and adjusted robust modified Poisson GLM (log link, HC0 sandwich, nominal 95% Wald interval). Dosage is a numeric covariate per allele/haplotype; primary CIs nominal 95%; secondary decision threshold is Bonferroni across five nonprimary tests (0.05/5 = 0.01), not simultaneous 95% CIs. Report every prespecified row including nonestimable status. No primary substitution, p-value driven widening, or post hoc selective reporting.

| Role | Outcome | Exposure | Subset |
|---|---|---|---|
| Primary | recorded liver disease | five-SNP dosage | full eligible population |
| Secondary | same | five-SNP dosage | PNPLA3 noncarriers (0); omit constant dosage |
| Secondary | same | five-SNP dosage | PNPLA3 carriers (≥1); retain variable dosage |
| Negative-control pattern | same | two-SNP dosage | full eligible population; adjusted for PNPLA3 and ancestry |
| Positive-control sensitivity | recorded type 2 diabetes | five-SNP dosage | full eligible population |
| Severity sensitivity | cirrhosis family | five-SNP dosage | full eligible population |

A two-SNP association can reflect population structure or biological/shared allele effects; its null does not prove absence of confounding. The two PNPLA3 strata are descriptive secondary associations; no formal interaction coefficient or interaction test is implemented, so no effect-modification claim. No ancestry-specific association model or independently validated MASLD phenotype is implemented. The code checks rank, exposure term, denominator, finite estimates and divergence; unstable rows not estimated. The available fit is explicitly exploratory until approval and resolution of the outstanding items.

## 5. Feasibility and stop rules

Before *any* fitting, the topic 37 runner requires the investigator's explicit review of the exact draft version and a Boolean personal attestation; the default or mismatched version refuses fitting. This authorizes only conditional exploratory analysis inside the Workbench, not final analysis or export. Before fitting also verify release and WGS/variant resources, all five chr17 sites and rs738409, informative phase orientation ≥0.99 and bilateral continuity, genome-wide ancestry linkage and validated relatedness manifest. On the **actual complete eligible** cohort require ≥1,000 recorded liver cases, ≥50 liver cases carrying the five-SNP exposure, and primary feasibility of ≥21 exposed participants and ≥5 events per preliminary fitted parameter. Each model separately checks exposure variation, ≥21 exposed and ≥5 events per parameter, including actual matrix at fitting. Rank deficiency, nonfinite or wrong-term/denominator estimates, divergence, or empty/constant exposure means not fitted. A five-events-per-parameter floor is not adequate-power evidence.

Two precision gates run, and they answer different questions; neither substitutes for the other.

**The planning gate** is `genocore.mde_odds_ratio(cases * 11, 1/11, 0.10)`: with two-sided alpha 0.05 and power 0.80, exp((1.96+0.84)/sqrt(N*P*(1-P)*p*(1-p))) must be ≤1.35. The case count is the actual analysis cohort's, but N and p are hypothetical — ten controls per case and exposure fraction 0.10 — and it ignores covariate collinearity and locus ancestry. **v1.2 corrects v1.1 here: this is not a ceiling and not reliably optimistic.** Ignoring the covariates flatters it, but fixing N at eleven times the case count and exposure at 10% understates a cohort whose exposure is commoner, and either error can dominate. On the synthetic fixtures the adjusted figure came out *below* it both times — 1.232 against 1.304, and 1.716 against 1.953. It therefore bounds the honest figure in neither direction, and no reading of it on its own is safe. It is retained because it is cheap, prespecified and sensitive to case count, not because it is conservative.

**The adjusted-design gate** is the check v1.1 required and did not implement. `genocore.adjusted_design_precision` reads precision off the design matrix that will actually be fitted: for a log-link GLM the information is X'WX with W = diag(mu), and before fitting mu is unknown, so W = prevalence · I — the outcome's marginal rate under the null — gives Var(beta_x) = [(X'X)^-1]_xx / prevalence. That variance does **not** depend on the association being estimated, which is what allows it to gate a fit without being a result in disguise; it does depend on the outcome's overall rate, which is a property of the cohort. Two bounds, both inherited rather than newly chosen: the adjusted detectable prevalence ratio must be ≤1.35 — the figure v1.1 had already adopted, now applied to the real design — and the exposure's variance inflation against the adjustment set (its VIF, obtained as the ratio of adjusted to unadjusted variance, which equals 1/(1−R²) exactly) must be ≤10. A rank-deficient design produces no figure at all and is a stop, rather than a pseudo-inverse's invented variance. Both appear in table 12a, printed above the gates that read them.

A failed gate means STOP/HOLD; no moving goalposts. Passing both is necessary and not sufficient: they bound the smallest effect the design could resolve, which is not the same as having the power to resolve the effect that exists.

## 6. Outstanding pre-approval issues / deviations

The narrow offline correctness amendments made before proposed subsequent analysis are: condition-only/date-cutoff case capture, T2D-specific source family, invalid PNPLA3 ALT exclusion, fixed outcome-independent recorded-gender grouping, nonempty manifest ID concordance, explicit broad liver-disease label, and — new in v1.2 — the adjusted-design precision and collinearity gates with the correction to §5's account of the planning gate. These are not a claim of prospective registration. They must be investigator reviewed. Before approval, verify live concept definitions/coverage, genuine relatedness manifest provenance and cluster semantics, authorized environment, prior outcome access and citations/full-text novelty. Approve the broad outcome or justify an independently defined metabolic-specific amendment before analysis. The adjusted-design power and overlap/collinearity check is implemented as of v1.2 and reported in table 12a; verify its actual values on the real cohort rather than treating the gate's passage as adequacy, and do not relax any threshold based on results. A scientific claim requiring anything not implemented (e.g. formal interaction, ancestry-specific model, validated MASLD phenotype or follow-up ascertainment adjustment) needs a separate approved amendment. Neither exploratory output nor a signature following results demonstrates prospective confirmation. Do not sign this draft until those issues are settled, then lock the approved revision.

## 7. Reporting and disclosure

Review selection, code set, phenotype, ancestry and phase assumptions, all model rows, and sensitivity results; publish the question and honest result irrespective of sign or significance. Report association with **recorded** diagnoses in the linked admixed subset only, not generalizable penetrance, clinical disease onset, ethnicity/racial biology, causal or mechanistic proof. Allelic/haplotype, cohort and subgroup counts, rare patterns and dependencies may reveal people even when counted as chromosomes. No raw variant/person data or intermediate tables, state, notebook, screenshots, logs, private paths, or unmasked output leaves authorized workspace. Final release is subject to primary and complementary suppression, cross-table and cross-release history (including inferable small cells and derived estimates), masking of associated figures/text, and investigator's personal full disclosure review and export affirmation; automated safeguards alone are insufficient. The current entrypoint prints exploratory labels and explicitly blocks authorization for numeric export regardless of the draft-review attestation; it does not implement a separate final approved-export process. Until an independent approved release process exists, **no numeric result is authorized for external release**.

## Investigator approval (intentionally blank)

- Investigator:
- Approved version/commit:
- Date:
- Prior outcome access, independent protocol amendments and outstanding issues resolved:
- Workspace, CDR, assets and budget confirmed:
- Final disclosure review process:
