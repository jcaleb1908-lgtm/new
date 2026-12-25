# Verdict: topic 19 - local-ancestry-aware CPIC drug-gene mismatch audit

**Verdict: PARKED for a genomics workspace, not dropped.** Written 2026-12-24, after the UTI run. Source: the topic
file (`G9B + A5`), read against the kit's data facts. No count has been run for it, and no cell is written.

**The question:** how often a participant is prescribed a drug their CPIC-actionable genotype advises against, and
whether that mismatch rate differs by local ancestry - because star-allele calling is itself less accurate where the
reference panels are thinnest, which is the part the published audits skip.

**What it needs, and what the UTI workspace has:** short-read WGS star alleles (CYP2C19, CYP2D6, SLCO1B1, DPYD,
TPMT) **and** precomputed local ancestry. The UTI workspace has the WGS metadata and the variant annotation table,
but **no local-ancestry asset at all** - `P00R_resources.py` lists none, which is the same wall topics 36 and 37 hit
before they were dropped. Star alleles are not in the variant annotation table either: CYP2D6 in particular needs
structural-variant and copy-number calling, which means Hail on Dataproc.

**What to do first in the genomics workspace:** run `P00C_capability.py` (free). It says whether local ancestry and
the variant data are loaded there. If local ancestry is present, this topic and the two that were dropped for its
absence (APOE x local ancestry, SLC16A11) all become answerable, and their cells are in git history at `7ab6fbb`.

**Binding constraint if it does run:** CPIC guidance covers drug-gene pairs, not outcomes, so the finding is a
process measure. The prescription has to be an actual exposure, and this CDR has no dispensing data.

CODE: none yet. Do not write one until `P00C_capability.py` says the workspace holds local ancestry.

---

## The workspace was listed, 2026-12-25. Everything above about Hail is wrong

`STAGE = "capability"` ran twice in topic 19's own workspace (CDR v9 `C2025Q4R6`), the second time after the folder
walk was taught four more names. **Every asset this topic needs is loaded, and none of it needs a cluster.**

| What the verdict above feared | What is actually there |
| --- | --- |
| "star alleles ... CYP2D6 needs copy-number calling, which means Hail on Dataproc" | The release has **already done the calling**. One flat TSV per gene under `snpindel/aux/pgx/`, CYP2D6 among them as `cyp2d6_cohort_foxtrot_results.tsv` - so copy number was handled upstream, by the programme |
| "no local-ancestry asset at all" | `snpindel/aux/local_ancestry_inference/v9/`, holding `local/chr1-22.anc.vcf.gz` **each with a `.tbi`**, plus `global/chrN.global.anc.gz`, `ancestry_groups.tsv`, `ref_panel_samples.tsv`, `sample_ids.txt` and a `readme.txt` |
| nothing said about confounders | `aux/relatedness/` (`relatedness_flagged_samples.tsv`, `samples_relatedness.tsv`) and `aux/pca/` with a folder per ancestry group (AFR, AMR, EAS, EUR, MID, SAS, OTH, Full) |
| - | `cb_variant_to_person`, 1,601,242,026 rows, usable |

The tabix indexes matter: ancestry at one pharmacogene locus is an **indexed read of one chromosome**, not a scan.
CYP2C19 is chr10, CYP2D6 chr22, SLCO1B1 chr12, DPYD chr1, TPMT chr6 - five indexed reads, on an ordinary app. That
is the same mechanism topic 37 already uses in `code/flare37.py`, so the route is not even new to this repo.

`topicmap.BEYOND_BIGQUERY["19"]` has been removed and topic 19 added to `READS_FILES`, because the gate was printing
that stale sentence as though it were a fact about the data.

## What the file list did to the question

The star-allele calls are split into `high_concordance/` and `low_concordance/`. In **v9**:

- **high_concordance (15):** `2c_cluster`, `abcg2`, `cacna1s`, `cftr`, `cyp2b6`, `cyp2c9`, `cyp2d6_foxtrot`,
  `cyp3a5`, `cyp4f2`, `g6pd`, `nudt15`, `ryr1`, `tpmt`, `ugt1a1`, `vkorc1`
- **low_concordance (3):** `cyp2c19`, `dpyd`, `slco1b1`

Read that against the five genes this topic named. **Three of them - CYP2C19, DPYD and SLCO1B1 - are the whole of
the low-concordance set.** CYP2C19 is the clopidogrel gene, the most-cited actionable CPIC pair there is, and the
programme's own pipeline flags its calls as the ones that agree least.

And the labels are not stable between releases. In **v8**, `cyp2b6`, `cyp3a5`, `cyp4f2` and `ugt1a1` sat in
`low_concordance` and are in `high_concordance` in v9; `cyp2c19` appears in **both** v8 folders.

That last fact has two possible readings and the file names cannot separate them:

1. the split is **per gene**, a pipeline-level quality verdict that was revised between releases; or
2. the split is **per participant within a gene**, in which case a gene appears in both folders whenever some
   participants' calls agreed and others' did not, and v9's three-file low set means something different again.

**One header read settles it**, and nothing should be written until it does.

### Why this is a better question than the one the topic started with

The original framing said star-allele calling is less accurate where reference panels are thinnest, and the first
read of this topic answered that it could not be tested, because All of Us's own calls are the thing under
suspicion and there is no truth set (long-read covers roughly 14,500 participants, far too few).

A concordance label is still **not** a truth set. But it is the programme's own published statement about which of
its calls to trust, it ships with the data, and it covers everyone. Whether low-concordance calls are enriched in
participants with African local ancestry at that locus - and what that does to who is eligible to receive an
actionable pharmacogenomic phenotype at all - is answerable here, with flat files and five indexed reads. All of Us
documentation reportedly says its own ancestry labels do not separate sub-Saharan African from other African
ancestry, weakening frequency comparisons for CYP2D6 `*19`, `*20`, `*21` and `*28`; local ancestry at the locus is
the thing that fixes that. (Unverified: `support.researchallofus.org` is outside this session's network allowlist,
so that claim comes from a search result page quoting the support article, not the article.)

## What has NOT changed, and still decides whether it is worth doing

- **The generic audit is published, in All of Us.** *Frequency of pharmacogenomic variation and medication exposures
  among participants in the All of Us Research Program*, Science Translational Medicine: 98,590 participants, 16
  pharmacogenes, 99.5% with a predicted phenotype carrying prescribing recommendations, and **24.4% with both an
  actionable phenotype and a prior exposure to an affected medication**. Repeating that adds nothing. Unverified
  against full text for the same network reason.
- **A prescription is not an exposure.** No dispensing data, and `days_supply` is mostly missing (RUTI lesson D), so
  "prescribed against guidance" can only mean "has a `drug_exposure` record".
- **It is a process measure.** CPIC covers drug-gene pairs, not outcomes.
- **Confounding that cannot be adjusted away.** Local ancestry at a pharmacogene locus tracks global ancestry, which
  tracks site, prescriber and access. A difference in mismatch rate by local ancestry may be prescribing behaviour.
  Use the PCs in `aux/pca/` and the flags in `aux/relatedness/`, and say in the paper that this is descriptive. Per
  M41 the target population is "All of Us participants with EHR", and no clinical recommendation follows from it.
- **Disclosure.** `*19`/`*20`/`*21`/`*28` inside an ancestry subgroup puts counts of 1-20 in nearly every cell
  (M29, and the RUTI B-series on what a row total gives back by subtraction).
- **The count nobody has run.** Participants with a pgx call **and** local ancestry **and** an exposure to a
  CPIC-covered drug, within African genetic ancestry. That is the number that decides the topic, and per RUTI A1 it
  is counted *before* a protocol, not after.

## The headers were read, 2026-12-25. Three more pieces of assumed work are gone

```
cyp2d6_cohort_foxtrot_results.tsv  person_id  gene  genotype  phenotype  activity_score  copy_number  cyrius_filter
tpmt / cyp2c19 / slco1b1           person_id  gene  genotype  phenotype
```

1. **The key is `person_id`** - the CDR's own key. The calls join straight to `drug_exposure`; there is no
   research-ID crosswalk to build.
2. **`phenotype` is the predicted metabolizer phenotype**, already translated from the diplotype. No CPIC
   diplotype-to-phenotype table has to be implemented. This was the largest single piece of assumed work.
3. **CYP2D6 ships `copy_number`, `activity_score` and `cyrius_filter`** - the structural variation that was the
   stated reason for a cluster is a column, called by Cyrius upstream.

**The concordance ambiguity is half-resolved.** No file carries a per-row concordance or filter column (outside
CYP2D6's caller-specific `cyrius_filter`), so the label lives in the folder and nowhere else. Whether it labels
the gene or the participants within it still cannot be read off the schema, because v8 lists cyp2c19 under both
folders and v9 under one. `pgx19.concordance_shape()` decides it from the data - a gene under both folders means
the split cuts participants - and V19 part 3 prints the verdict before anything is compared.

## What now exists

- `V19_cpic_counts.py` - the counting cell: assets, the release catalogue, the calls and what the concordance
  folders label, exposure, the mismatch count, the local-ancestry layer, and the abandon conditions.
- `topics/19-cpic-local-ancestry/code/pgx19.py` - reads the release, shaped to the columns above.
- `topics/19-cpic-local-ancestry/code/test_synthetic.py` - 21 checks on synthetic files, including all three
  concordance shapes and an unknown phenotype spelling. Passes.
- `pmcore.RX` gained 17 `cpic_*` families, one per pharmacogene in the release with CPIC guidance.
  **UNVERIFIED**: written from memory, because cpicpgx.org is outside this session's network allowlist. Check
  every pair against CPIC's published tables before a protocol; the list is versioned and does change. V19
  prints that warning beside its own counts.

## The one piece of real work left

**The gene windows.** `genocore.LOCI` has no pharmacogene entries, and V19 deliberately does not invent them: a
window guessed from memory would slice the wrong base pairs and nothing downstream would say so. Each window has
to come from the release's own annotation and be checked by reading the locus back out of the file, the way topic
37 checks its SNPs. Until that is done, V19's last abandon condition fails on purpose - without local ancestry at
the gene, what is left is the Science Translational Medicine audit over again.

CODE: `V19_cpic_counts.py`, and `code/pgx19.py` beside this file.

---

## Independent audit, 2026-12-25. Two of this repo's claims are withdrawn

A separate Kevin/Codex audit reviewed `V19_cpic_counts.py` and delivered a code-only branch,
`codex/parked-feasibility-gates`, carrying `V19_cyp2d6_gate.py`, `tests/test_v19_cyp2d6_gate.py` (six tests, all
passing here on 2026-12-25) and `PARKED-GATE-RUN.md`. Against the current `main` that branch is purely additive -
five new files, nothing else touched - and it builds on `pgx19.py` and `flare37.py` rather than reimplementing
them, so there is nothing to reconcile at the interface. `flare37` is byte-identical on both branches.

**The audit is right on all three substantive points, and two of them are defects in what this repo merged.**

### 1. The concordance split is gene-level QC. The "better question" does not stand

The section above proposed that whether low-concordance calls are enriched in participants with African local
ancestry was "a different and better paper". It is not a question this data can be asked. Per the release
documentation the high/low split is **gene-level QC** - a verdict on the calling pipeline for a gene - and carries
no per-participant, ancestry-specific accuracy information. The inference the repo built on it is **withdrawn**.
`pgx19.concordance_shape()` is kept, because confirming the release's own shape is still worth doing, but its
output may not be read as evidence about accuracy by ancestry.

### 2. A star diplotype has no phase, so a star allele cannot be given an ancestry

`V19_cpic_counts.py` part 6 said FLARE gives "the ancestry of the chromosome carrying a star allele". That was
wrong and is **withdrawn**. `*1/*2` does not say which chromosome carries `*2`, and CYP2D6 star alleles include
structural and copy-number events that are not phased SNPs at all, so FLARE's `AN1`/`AN2` cannot be aligned to
them. Local ancestry enters only as a **locus-level dosage** - how many of a person's two chromosomes carry a given
ancestry at the gene - which is what the gate does.

### 3. A non-normal phenotype plus any drug in the family is not a CPIC mismatch

CPIC recommendations attach to a phenotype **and** a drug. `ACTIONABLE_RX` lumps poor, intermediate, rapid and
ultrarapid, and `pmcore.RX["cpic_cyp2d6"]` holds 21 ingredients of very different actionability - codeine and
ondansetron are not the same case. Tables 8 and 9 therefore **overcount**, and are relabelled a co-occurrence
screen. They remain useful as a crude feasibility denominator and as nothing else. `MIN_MISMATCH` is a threshold on
that screen, not on a mismatch rate.

## What the gate does better, concretely

- **Strict phenotype normalisation**: exact match after normalising case, separators and a `CYP2D6 ` prefix;
  anything unrecognised is **ineligible**, not neutral. This repo's substring matching cannot do that.
- **Phenotype/activity-score coherence**: the called phenotype must agree with the CPIC activity-score bands
  (`0` PM, `<1.25` IM, `<=2.25` NM, above that UM), so a call that disagrees with itself is dropped.
- **`cyrius_filter` = PASS required**, and `copy_number` must be a finite non-negative integer. This repo read the
  CYP2D6 columns and then ignored them.
- **Drugs through RxNorm `concept_ancestor`**, both ingredients resolved explicitly in the live CDR and the
  descendant products included - so combination products an ingredient-name list misses are picked up.
- **Ancestry homogeneity across the locus**: identical sorted ancestry pairs at every marker in the gene body and
  at the nearest bracketing marker on each side, within 10 kb; anyone whose ancestry call changes across the gene
  is dropped. Sorting the pair is correct precisely because the estimand is a dose and not an attribution.
- **Disclosure by construction**: the only output is one string from a fixed set. No counts, no frequencies, no
  estimates. Exceptions are swallowed into `INCONCLUSIVE_<STAGE>`, so no traceback, identifier or row can escape,
  and stdout/stderr are redirected during the data work so helper-query logs cannot leak either.
- **Release assertions**: the CDR must end in `.C2025Q4R6`, and the release root must verify as v9.

## Review findings on the gate itself

Nothing blocking. Four notes, in descending order of how much they matter:

1. **The CYP2D6 gene bounds are not verifiable from this session.** The gate uses `chr22:42,126,499-42,130,810`
   against NCBI Gene 1565 / `NC_000022.11`. UniProt `P10635` confirms chromosome 22 and gives no base coordinates,
   and NCBI and Ensembl are both outside this session's network allowlist, so **the end coordinate is unverified
   here**. The impact is small: local ancestry is near-constant over tens of kilobases, the gate requires a marker
   inside a 4.3 kb body plus bracketing flanks, and a boundary off by tens of base pairs would at most reclassify
   one marker from body to flank. It should still be checked once, inside the Workbench, against All of Us's own
   annotation (`variant_annotation_table_CDRv9`) rather than an outside source - free, and the authority that
   actually governs this data.
2. **The ancestry homogeneity filter preferentially drops recently admixed participants.** It is the right call for
   validity, but the people most likely to show an ancestry switch inside a gene are exactly the admixed
   participants the dosage contrast is about, so it can shrink the informative sample and shift what a dose of 1
   means. Worth stating in any protocol; not a reason to change the gate.
3. **`max_records=200`** on the 24 kb window raises rather than truncating - so it fails safe, loudly, as
   `INCONCLUSIVE_LOCAL_ANCESTRY`. If that is the decision returned, the first thing to check is marker density
   against that cap, not the data. This is the named-stage debugging the handoff anticipates.
4. **Mixed `str`/`bytes` in the record** (`record[3]` compared as text, `record[9]` split as bytes) is correct
   against `flare37.fetch`, which decodes fields 0-8 and leaves the sample block as bytes. Noted only so a future
   reader does not "fix" it.

## Standing position

Topic 19's data is not blocked and needs no Hail or new dataset. The original broad mismatch audit is **held**: its
published form adds nothing, and the ancestry-accuracy framing that was meant to make it novel is withdrawn. What
remains is the narrow CYP2D6 PM/UM - codeine/tramadol recorded prescribing-opportunity question, and its
feasibility is decided by `V19G.1` and by nothing in this file. If too few eligible opportunities exist, the
original topic is dropped rather than widened.

## Decision, 2026-12-25: narrow conditional study, analysis prepared before data

Jonathan settled the scope - topic 19 stays a **narrow conditional study**, not a general CPIC mismatch or
calling-accuracy claim - judged the independent gate valid, and authorised preparing the whole analysis
**before** any data are seen. That is why a full protocol now exists for a topic whose feasibility is still
undecided: writing it first is what makes it a preregistration rather than a description of whatever the
numbers turn out to be.

- **`PROTOCOL.md` v1.0** - preregistration. Estimand, eligibility, index and observation definitions,
  denominator, intervals, six sensitivity analyses, sparse-strata and missingness rules, limitations,
  disclosure safeguards and a deviations policy, all fixed in advance. Section 2 lists, as commitments, the
  seven claims the design cannot support.
- **`V19A_cyp2d6_opportunity.py`** - the analysis cell. It imports every eligibility rule, the strict
  phenotype normaliser, the coherence check, the locus ancestry read and the RxNorm expansion from the gate,
  and **estimates nothing unless the gate returns `CONTINUE_TO_PROTOCOL`**.
- **`RUN-RECIPE.md`** - one terminal command, one notebook cell, one file back, and the fixed response to
  every non-GO gate decision.
- **`DEVIATIONS.md`** - empty, as it should be, and required to be written in before any changed run.
- **`tests/test_v19a_opportunity.py`** - 17 tests, including the Wilson interval pinned to statsmodels to
  nine decimal places and a test that fails if any future estimate column ships without a suppression
  dependency.

The coordinate check that previously needed its own visit now runs **inside the same execution**, against
`variant_annotation_table_CDRv9` rather than NCBI, and the analysis refuses to proceed if the gate's window
does not contain the annotated span.

On 2026-12-25 the guideline content was reported from the primary CPIC sources (Crews et al., PMID 33387367,
doi:10.1002/cpt.2149, tables 2-3): avoid codeine **and** tramadol in CYP2D6 PM (activity score 0) and UM
(activity score above 2.25), standard starting dose for NM and IM, so **IM is not avoidance**. That matches
`avoid = {PM, UM}` and the gate's activity-score bands, which is a real confirmation of the design. It is
**reported content and not an attested verification**: this session's network refuses `cpicpgx.org` and PMC,
and a request to allow them was declined, so no file here records anyone as having signed off on it.

Still true: no result exists, the protocol is **unsigned**, STUDY-LIFECYCLE stage 4 is not complete, and two
things close only at sign-off - the investigator's own confirmation of that table, and whether the guideline
has been superseded, which cannot be established from this session at all.

CODE: `PROTOCOL.md`, `V19A_cyp2d6_opportunity.py`, `V19_cyp2d6_gate.py` (imported, not duplicated),
`code/pgx19.py`, and `V19_cpic_counts.py` (co-occurrence screen only, superseded for this question).
