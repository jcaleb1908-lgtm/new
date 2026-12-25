# Verdict: topic 20 - mitochondrial DNA and diabetic microvascular disease

**Verdict: DATA YES, QUESTION NO.** Updated 2026-12-25, after the first Workbench run. All of Us can run the haplogroup
study without a cluster, but a much larger cohort has already published the answer, and it is null. **Drop the
haplogroup study.** What is still open here is mtDNA **copy number and heteroplasmy**, which that cohort could not
measure. That is a different study and needs its own go-ahead.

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

This run's smallest detectable odds ratio for J and nephropathy is 1.28. With the full v9 ancestry file it should fall
to about 1.19 corrected, or 1.11 as a single test [estimate]. The veterans' interval already ends at 1.04. A null here
adds nothing, and a positive would contradict a sample several times larger.

**What that paper leaves open:**

- Haplogroup H was not tested directly, because its markers are not on the array. If H doubled the odds of retinopathy
  (Achilli 2011), U+K against everyone else would read about 0.67 [inference]. It reads 1.01.
- U3, V and H3 were not tested either: none of the usual markers is on the array. This cohort could test U3 (OR 4.15)
  and H3, one test each. That is a short report refuting a 466-person study, not a topic.
- It used an array, so it has no copy number, no heteroplasmy and no m.3243A>G.

## What the Workbench run found

Run in `aou-20-mtdna-microvascular`, CDR v9 `C2025Q4R6`, code 82d9f0478ed4.

- **No cluster needed.** `mitochondria/filtered_annotated/` holds `aou_filtered_metadata.tsv` (520,826 people, all in the
  CDR: haplogroup, `mito_cn`, coverage, contamination, `numt_fp_risk_tier`) and an indexed 31 GB VCF that carries a
  heteroplasmy level. Two Hail tables sit beside them and are not needed.
- **The counts are too low, because the cell read the wrong ancestry file.** It paired the v9 haplogroups with the
  **v7** ancestry and relatives files, which sit beside v9 in the same bucket. That dropped 286,960 people. Fixed: all
  folders now come from one release, and a file covering under 90% of it reads INCONCLUSIVE. The counts below are a
  floor, so the size conclusion stands.

| Ancestry (v7 file) | Diabetes | Nephropathy | Neuropathy | Retinopathy |
|---|---|---|---|---|
| eur | 16,430 | 5,049 | 6,073 | 2,078 |
| afr | 8,547 | 2,707 | 3,115 | 1,417 |
| amr | 6,614 | 1,875 | 2,202 | 1,227 |

- **m.3243A>G: 207 carriers**, all at 5% heteroplasmy or more, against 83 at 3% or more in UK Biobank (Cannon 2023). 20
  or fewer were in the study population. The next run counts all of them, not only those with a v7 ancestry label.
- **Copy number was not summarised**: the cell did not recognise the column name `mito_cn`. Fixed.
- **`ALL_TABLES.txt` from this run must not be shared or committed.** In the smallest ancestry group, table 8's
  detectable odds ratio could be solved for a count that table 7 hides. Fixed: it is now blank wherever the count is.

## What could replace it

| Option | Why it is open | What could sink it |
|---|---|---|
| **mtDNA copy number and heteroplasmy against diabetic kidney, nerve and eye disease** (preferred) | Needs whole genomes. No biobank paper on these outcomes was found (searched 2026-12-25; a search, not a systematic review) | Copy number differs by DNA extraction method and follows blood-cell counts. Diabetes or kidney disease may lower it, so blood has to be drawn before the complication. False heteroplasmy from nuclear copies |
| m.3243A>G carriers, described | 207 carriers, several ancestries | Cannon 2023 did it in UK Biobank. The complications may stay at 20 or fewer |

The second run prints what the preferred option needs: copy number by extraction method (table 14), the release's own
quality labels (table 13), and diabetes among all m.3243A>G carriers (table 10). It never compares copy number with a
complication, because that would be the result.

## Other papers

| Study | Data | What it says |
|---|---|---|
| Canadas-Garre 2024, BMC Genomics, doi:10.1186/s12864-024-10449-1 (abstract only) | UK Biobank | Haplogroup X with ESKD overall and without diabetes, **not** with diabetes |
| Cannon 2023, Hum Mol Genet, doi:10.1093/hmg/ddad194 (abstract only) | UK Biobank, 179,862 genomes | m.3243A>G raises diabetes risk, far less than in clinic families |
| Achilli 2011, PLoS ONE, doi:10.1371/journal.pone.0021029 | 466 Italians with type 2 diabetes | H3 OR about 8.5 for having any complication; by type, only neuropathy was related to H3 |
| Estopinal 2014, IOVS, doi:10.1167/iovs.14-15149 (abstract only) | 392 | Proliferative retinopathy: H OR 2.0, Uk 0.5 |
| Bregman 2017, IOVS, doi:10.1167/iovs.16-20616 (abstract only) | 834 | Retinopathy presence: null after adjustment |
| Niu 2015, Exp Ther Med, doi:10.3892/etm.2015.2751 (abstract only) | 675 Han Chinese with type 2 diabetes | N9a-nephropathy OR 2.15 |

## The rule fixed before the counts, and what it said

ABANDON if there is no per-person table, under half the IDs join, fewer than 500 nephropathy cases, or the best
corrected detectable odds ratio for kidney or nerve disease is above 1.30. **None was met** (9,882 cases; best 1.15), so
the cell printed CONTINUE. That rule covers data and size only. Novelty was marked unresolved, and it is what decided.

CODE: `V20_mtdna_counts.py` and `mito.py` at the repo root, run with `STAGE = "topic"`, `TOPIC = "20"`. The test is
`code/test_synthetic.py` in this folder, synthetic people only.
