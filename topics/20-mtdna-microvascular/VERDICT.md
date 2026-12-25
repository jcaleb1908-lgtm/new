# Verdict: topic 20 - mitochondrial DNA and diabetic microvascular disease

**Verdict: DROPPED on novelty. Do not rerun or model it.** Decided 2026-12-25, after the second Workbench run and
Jonathan's independent audit, which reached the same conclusion. The haplogroup study is feasible here without a
cluster, but a much larger cohort has already published the answer, and it is null.

**Topic CLOSED 2026-12-25, on the decision of Jonathan's coordinator.** The possible replacement, mtDNA copy number and
new diabetic complications, is **parked and not approved**. No more compute or time goes into it now, because:

1. **Uncertain publication value.** The Million Veteran Program null (Zhou 2026) is far larger, and FIELD 2025 already
   reports prospectively that lower copy number goes with more new microvascular events.
2. **Heavy quality-control burden.** It would need DNA extraction method, blood counts near the draw, and proof that the
   blood came before each complication.

**To reopen:** Jonathan brings a genuinely novel question. The draft cell and all workspace resources are kept, and
`topicmap.ON_HOLD` still makes the runner refuse both cells.

**The question as posed:** among people with diabetes, does mitochondrial haplogroup, compared within one genetic
ancestry group, track nephropathy, neuropathy or retinopathy?

## Why it is dropped

Zhou 2026, Nat Commun 17:8319, doi:10.1038/s41467-026-74939-4 (Million Veteran Program; full text and Supplementary
Data 1 and 13 read, 2026-12-25). It tested 118 mtDNA variants against PheCodes that include type 2 diabetes with
renal (250.22), ophthalmic (250.23) and neurological (250.24) manifestations, polyneuropathy in diabetes (250.6) and
diabetic retinopathy (250.7), also **inside people with type 2 diabetes only**. Across those five plus hypertensive
CKD (401.22), every ancestry and every subgroup, 0 of 5,680 tests pass a 5% false discovery rate.

European ancestry, type 2 diabetes only (134,873 people; 22,891 renal, 29,213 ophthalmic, 50,221 neurological):

| Variant | Haplogroups it marks | Renal OR (95% CI) | Ophthalmic | Neurological |
|---|---|---|---|---|
| 12308A>G | U and K | 0.99 (0.958-1.03) | 1.01 (0.983-1.05) | 0.99 (0.963-1.02) |
| 13708G>A | mostly J | 1.00 (0.955-1.04) | 0.98 (0.945-1.02) | 1.01 (0.975-1.04) |
| 10398A>G | J, K1 and others | 1.01 (0.975-1.05) | 1.00 (0.965-1.03) | 0.98 (0.956-1.01) |

African ancestry (40,828 with type 2 diabetes) shows the same: for the renal and neurological codes, every variant
carried by 5% or more has an odds ratio between 0.90 and 1.11, and none passes correction.

Here, the smallest detectable odds ratio for J and nephropathy in European ancestry is 1.20. The veterans' interval
already ends at 1.04. A null here adds nothing, and a positive would contradict a sample several times larger.

**What that paper leaves open:**

- Haplogroup H was not tested directly, because its markers are not on the array. If H doubled the odds of retinopathy
  (Achilli 2011), U+K against everyone else would read about 0.67 [inference]. It reads 1.01.
- U3, V and H3 were not tested either: none of the usual markers is on the array. This cohort could test U3 (OR 4.15)
  and H3, one test each. That is a short report refuting a 466-person study, not a topic.
- It used an array, so it has no copy number, no heteroplasmy and no m.3243A>G.

## What the Workbench runs found

Second run, CDR v9 `C2025Q4R6`, code c60536a48439, every folder from v9. It replaces the first run, which had paired v9
haplogroups with v7 ancestry. **The first run's `ALL_TABLES.txt` must not be shared or committed**: one hidden count
could be solved for in it. That is fixed.

- **No cluster needed.** `mitochondria/filtered_annotated/aou_filtered_metadata.tsv` has haplogroup, `mito_cn`, coverage,
  contamination and `numt_fp_risk_tier` per person. An indexed 31 GB VCF carries heteroplasmy levels.
- 520,688 people with a haplogroup, 41,624 relatives removed, 479,064 left, **60,365 with diabetes**.

| Ancestry | Diabetes | Nephropathy | Neuropathy | Retinopathy |
|---|---|---|---|---|
| eur | 31,520 | 9,453 | 11,724 | 3,984 |
| afr | 13,923 | 4,335 | 5,047 | 2,277 |
| amr | 13,098 | 3,688 | 4,291 | 2,299 |
| eas | 1,071 | 310 | 223 | 154 |

- **Copy number** is there for the release: 25th, 50th and 75th percentiles 99.6, 174.4 and 213.4. The low first quarter
  fits the two-peaked distribution that All of Us reports as a v9 known issue, caused by DNA extraction method
  [inference: the by-method table did not print].
- **The by-method table is missing from this run.** Most likely the cell chose a column of the extraction-method file by
  its name, and that column was not a label [inference: the notebook output was not sent]. The reader now checks the
  values instead. Not rerun.
- **m.3243A>G: 207 carriers**, all at 5% heteroplasmy or more; 41 have diabetes; each complication is 20 or fewer. Too
  few for a study of complications.

## The possible replacement (not approved): copy number and new complications

**The question:** among people with type 2 diabetes, does low blood mtDNA copy number come before a new diagnosis of
neuropathy, retinopathy or nephropathy, taken one by one?

**What is already published** (searched 2026-12-25; a search, not a systematic review):

| Study | Data | Finding |
|---|---|---|
| **FIELD substudy 2025**, Diabetes, abstract 376-P, doi:10.2337/db25-376-P | 497 people with type 2 diabetes, 5 years | **Lower copy number went with more new microvascular events**; no link with new cardiovascular events |
| CRIC, He 2022, CJASN | 2,943 people with CKD | CKD progression, lowest against highest third: HR 1.28 (1.10-1.50); reported as present in people with diabetes |
| ARIC, Tin 2016, PMC4978050 | General population | Lower copy number, more new CKD |
| Latini 2020, doi:10.1089/dna.2019.5326 | 125 Italians with type 2 diabetes, case-control | Lower in neuropathy (P=0.02) |
| Science 2025, doi:10.1126/science.adk7978 | 369,912 UK Biobank participants | Heteroplasmy burden graded with CKD, and predicts acute kidney injury |

Only the Science paper was read in full. For FIELD, what was seen is a search extract of the abstract, which gives one
combined microvascular outcome; its Table 1 was not seen, so results by complication may exist. **Read the FIELD table
and CRIC in full before any approval.**

**So the direction is not new.** What could still add value is rigour: several ancestries, whole genomes, each
complication on its own, blood drawn first, and a sensitivity analysis by DNA extraction method.

**What the design needs, and where it stands:**

| Requirement | Status |
|---|---|
| DNA collected before the first complication | Drafted: a first code more than 180 days after the draw. Draw-date source not yet seen |
| Baseline exclusion of each complication | Drafted, per complication |
| DNA extraction method per person | The file exists; its label column has not been read |
| White cells and platelets near the draw | Drafted; coverage unknown |
| Genetic ancestry and principal components | Ancestry read by `V20`; **not in the draft cell** |
| NUMT tier, coverage, contamination | Fields confirmed in the release; **not in the draft cell** |
| Type 2 diabetes only | **Not in the draft cell**, which takes any diabetes |

Other risks: neuropathy is often coded years after it starts, so "new" means newly coded; and diabetes itself may lower
copy number.

**Draft stopping rule, written before any of these counts was seen:** ABANDON if there are fewer than 500 new neuropathy
codes among people with blood counts, or if the detectable neuropathy hazard ratio is above 1.10 per standard deviation.
INCONCLUSIVE if no extraction method is read. The draft cell fits nothing and never shows copy number beside a
complication.

## Other papers

| Study | Data | What it says |
|---|---|---|
| Canadas-Garre 2024, BMC Genomics, doi:10.1186/s12864-024-10449-1 (abstract only) | UK Biobank | Haplogroup X with ESKD overall and without diabetes, **not** with diabetes |
| Cannon 2023, Hum Mol Genet, doi:10.1093/hmg/ddad194 (abstract only) | UK Biobank, 179,862 genomes | m.3243A>G raises diabetes risk, far less than in clinic families |
| Achilli 2011, PLoS ONE, doi:10.1371/journal.pone.0021029 | 466 Italians with type 2 diabetes | H3 OR about 8.5 for having any complication; by type, only neuropathy was related to H3 |
| Estopinal 2014, IOVS, doi:10.1167/iovs.14-15149 (abstract only) | 392 | Proliferative retinopathy: H OR 2.0, Uk 0.5 |
| Bregman 2017, IOVS, doi:10.1167/iovs.16-20616 (abstract only) | 834 | Retinopathy presence: null after adjustment |
| Niu 2015, Exp Ther Med, doi:10.3892/etm.2015.2751 (abstract only) | 675 Han Chinese with type 2 diabetes | N9a-nephropathy OR 2.15 |

## The haplogroup rule, and what it said

ABANDON if there is no per-person table, under half the IDs join, fewer than 500 nephropathy cases, or the best corrected
detectable odds ratio for kidney or nerve disease is above 1.30. **None was met** (17,951 cases; best 1.11), so the cell
printed SIZE OK. That rule covers data and size only. Novelty is what decided.

CODE, all at the repo root: `V20_mtdna_counts.py` and `mito.py` were run with `STAGE = "topic"`, `TOPIC = "20"`. The
replacement's draft cell is `V20B_mtcn_counts.py`; the runner refuses both. `code/test_synthetic.py` in this
folder tests both, on synthetic people only.
