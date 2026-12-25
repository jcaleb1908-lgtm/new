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
