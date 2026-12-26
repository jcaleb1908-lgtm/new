# Topic 37 — DRAFT / conditional exploratory only (2026-12-25)

The original broad question was narrowed to the prespecified association of SLC16A11 risk haplotypes and PNPLA3 with a
recorded liver-disease phenotype, subject to genotype/ancestry/relatedness provenance and precision. Earlier feasibility
and technical diagnostics included a reader failure, not evidence that phase was unavailable; the dense read was repaired
to resolve each exact SNP. No prior numerical output belongs in Git. Prior outcome access must be documented honestly
before lock or protocol approval.

The current implementation is **unapproved, exploratory and Workbench-internal only**. Read `PROTOCOL.md` and
`RUN-GUIDE.md`. Investigator personally reviews the exact draft version before any conditional fit. Asset, genotype,
ancestry, case-definition, relationship, adjusted-design and precision gates can only stop; never change a question or
threshold to overcome failure. No numeric egress before a separately approved final protocol and independent review of
all tables, figures, text and earlier releases. Synthetic tests do not establish real-data feasibility or results.

Source: PR #28, current reviewed code and amendments. Historical technical details are retained in existing Git history;
this current verdict does not copy Workbench outputs and supersedes older run commands.

## 2026-12-26 — adjusted-design precision check implemented

`PROTOCOL.md` §5 says the MDE gate "is a planning approximation, not the fitted PR's precision" and that "no actual
model should be deemed confirmatory without a justified adjusted-design precision check"; §6 requires verifying
"adjusted-design power and overlap/collinearity". That check did not exist in code. It does now.

`genocore.adjusted_design_precision` reads the precision off the design matrix that will actually be fitted. For a
log-link GLM the information is `X'WX` with `W = diag(mu)`; before fitting `mu` is unknown, but under the null it is
the outcome's marginal rate, so `W = prevalence · I` gives `Var(beta_x) = [(X'X)⁻¹]_xx / prevalence`. That variance
does **not** depend on the association being estimated, which is what lets it gate a fit without being a result in
disguise. It returns the detectable prevalence ratio at 80% power, the variance inflation the adjustment costs (the
exposure's VIF against every other term, obtained as the ratio of adjusted to unadjusted variance, which equals
1/(1−R²) exactly), and the design's rank. A rank-deficient design returns NaN rather than a pseudo-inverse's invented
variance.

New table **12a**, printed in part 6 above the gates that read it, and two new prefit gates (13 → 15): the adjusted
detectable PR must be ≤ 1.35, and the exposure's VIF against the adjustment set ≤ 10. The 1.35 is **inherited** from
the existing planning gate, not chosen here — the protocol already agreed that figure as the smallest effect worth
calling detectable, and this applies it to an honest quantity. No threshold was picked with a result in view.

**What the synthetic runs showed, which contradicts the protocol's characterisation.** The adjusted figure came out
*below* the planning one on both fixtures — 1.232 against 1.304, and 1.716 against 1.953. The planning formula is
therefore not a "ceiling" and not reliably optimistic: it ignores the covariates, which flatters it, but it also
fixes N at eleven times the case count and exposure at 10%, which understates a cohort whose exposure is commoner.
Either error can dominate, so it can sit on either side of the honest number and no reading of it is safe. Both
gates are kept; neither substitutes for the other. §5's wording on this point is now known to be wrong.

Covered by five unit tests in `tests/test_flare37_contract.py` (the figure does not move with the association but
does move with the outcome's rate; adjustment that explains the exposure costs precision; the inflation equals the
textbook VIF to 4 decimal places; a rank-deficient design reports nothing; impossible inputs are not fitted) and by
a new end-to-end scenario whose FLARE release makes local ancestry *identical* to the exposure — the design loses
rank, both figures blank, the gate stops and nothing is fitted. All 16 suites pass.

**`PROTOCOL.md` was initially left at v1.1 on purpose**, because changing its text makes it no longer the exact
string the runner requires and the investigator attests to having read. Jonathan asked for the revision, so it is
drafted below.

## 2026-12-26 — protocol revision v1.2 drafted

`V37-DRAFT-2026.12.26-v1.2` supersedes `V37-DRAFT-2026.12.25-v1.1`, and **it is a draft for Jonathan to read, not an
approval.** Two changes, both in §5 and §6, both about precision rather than about what is being asked:

1. §5 called the planning MDE a "ceiling/optimistic approximation". That is wrong and is corrected. It ignores the
   covariates, which flatters it, but it also fixes N at eleven times the case count and exposure at 10%, which
   understates a cohort whose exposure is commoner — so its error has no known sign. The synthetic fixtures put the
   adjusted figure *below* it both times (1.232 against 1.304; 1.716 against 1.953). It is retained because it is
   cheap and sensitive to case count, not because it is conservative.
2. The adjusted-design precision check moves from outstanding to implemented, with its method, its two inherited
   bounds and table 12a written into §5, and §6 changed to ask that its real values be verified rather than that the
   check be built.

The question, estimand, population, genotype rules, outcome and covariate definitions, model family, the six-row
PLAN, the multiplicity correction, every existing floor and all of §7 are **unaltered**. No threshold was relaxed;
the only numeric bound added is the 1.35 v1.1 had already adopted, now also applied to the real design. A reader of
v1.1 need re-read only §5, §6 and the revision note.

**The version string change has a consequence by design:** an attestation prepared against v1.1 is refused until it
is re-entered as `V37-DRAFT-2026.12.26-v1.2`. That refusal is the mechanism working.

Updated together, because the version is load-bearing in five places: `PROTOCOL.md` (header and revision note),
`design37.DRAFT_VERSION`, the literal in `RUN_PM_IN_WORKBENCH.py`, `RUN-GUIDE.md` and `RUN-QUEUE-DEC25.md`. Drafting
this exposed a latent fault worth naming: the runner repeats the version **literally**, because it refuses a run
before `sys.path` reaches the topic's code and so cannot import `DRAFT_VERSION`. Bumping one and not the other would
have produced a confusing half-refusal — the runner accepting the string, then `reviewer_approved` rejecting it and
the fit silently skipped with every data gate passing. `tests/test_portfolio_runner_guard.py` now asserts that the
runner's literal, `design37.DRAFT_VERSION`, the run guide and the protocol header all name the same version; the
test was confirmed to fail when they are made to disagree and to pass when they agree. All 16 suites pass.
