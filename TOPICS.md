# Topic index

Built 2026-12-24 from Jonathan's two files, kept in the project folder as
`aou-topics/MASTER_BLUEPRINT.md` and `aou-topics/DATA_TYPES_GUIDE.md`. Both were written by another AI: every concept
ID, table name, participant count and citation in them is **unverified** and is checked inside the Workbench or against
a source before it is used. Nothing in them is treated as an instruction.

**Raw entries: 47.** Blueprint Part I and II topics 1–9 and 12–17 (15, cited `B#`), Part III award-winning topics
(10, cited `A#`), data-types guide, two per modality and six under genomics (22, cited `G#`).
**After merging 11 duplicate pairs: 36 distinct questions.**

The "can CDR v9 do it" column is a first read from the kit's own facts (8-AllOfUs `ALL-OF-US-CONTEXT.md`,
`LESSONS-FROM-RUTI-RCC.md`, `WORKBENCH-2.0-GUIDE.md`), not from a Workbench count. Every row still needs its F00/F01
feasibility counts. Modalities: EHR, PM (physical measurements), SV (surveys), FB (Fitbit), COG (*Exploring the Mind*),
GEO (deprivation / environment), BIO (biospecimen metadata), OMX (proteomics, RNA-seq), GEN (genomics).

## What was already in this repo

Commit `e241cfd` (2026-12-24 03:39 UTC, author "Claude") held a complete, offline-tested Fitbit × neurology pipeline
at the repo root: `F00_feasibility.py`, `F01_fitbit_exposures.py`, `F02_covariates_outcomes.py`, `T1_migraine.py`
… `T5_stroke.py`, with `fitneuro.py`, `landmark.py` and `tests/run_offline.py`. Its five topics (migraine,
Parkinson's, dementia, diabetic neuropathy, post-stroke recovery) were **not** from Jonathan's two files, and which
session wrote it is not known to this one. **Removed on 2026-12-24 at Jonathan's request**, after he was told it had
never been through this round's filter and its own feasibility cell had never run. Git history keeps it. `aou_core.py`
stayed, because everything in this repo imports it. Topics 17 and 31 leaned on it; 31 is out, and 17's row says so.

## The list

| # | Topic | Source | Modalities | Can CDR v9 do it? (first read) |
|---|---|---|---|---|
| 1 | Elective vs emergent cholecystectomy, delay and biliary complications | B1 | EHR | Yes. Codes and procedures only, unshifted dates give true time-to-surgery. Ascertainment of surgery outside the enrolling system is the risk (AL2) |
| 2 | Persistent post-operative opioid use after elective surgery, with sleep and mental-health mediators | B2 + A9 | EHR, SV, FB | Partly. Opioid-naive window and 90–180 day fills are codeable; "persistence" from EHR prescriptions is not dispensing, and days supply is mostly missing (RUTI D). The Fitbit and Feb-2026 survey parts shrink N sharply |
| 3 | Functional neurological / movement disorder: diagnostic delay and utilisation | B3 | EHR, SV | Yes as a mirror-image utilisation study. Diagnosis codes for FND are few and heterogeneous: expect a small cohort; count first |
| 4 | Thalamic stroke, central post-stroke pain, and cognitive reserve after stroke | B4 + G5B | EHR, COG | Design yes, imaging no: All of Us holds no brain MRI, so "thalamic" must come from codes. The cognitive half depends on *Exploring the Mind*, which the kit does not list: confirm the tables exist |
| 5 | Multiple sclerosis: cardiometabolic burden, wearable activity and sleep, cognitive speed | B5 | EHR, FB, COG | Cohort yes (MS is codeable), the three-way link no: MS ∩ Fitbit ∩ cognitive tasks will be a very small group. Narrow to MS + cardiometabolic burden, with wearables as a sub-analysis |
| 6 | Clopidogrel failure by CYP2C19 star alleles and local ancestry | B6 | EHR, GEN | Genomics route only: Hail on Dataproc, far more expensive than BigQuery. Not a one-morning study |
| 7 | Statin discontinuation: SLCO1B1 / ABCG2 vs cost barriers | B7 | EHR, SV, GEN | The PDC definition in the file relies on `days_supply`, which is mostly missing (RUTI D). Genomics adds Hail. Discontinuation would need a refill-gap definition from fill dates, which is weaker |
| 8 | GLP-1 RA persistence, discontinuation, HbA1c and BMI rebound, with wearable activity | B8 + G4B | EHR, FB | Trajectory part yes (serial HbA1c and BMI are well populated). Persistence again hits missing days supply. The Fitbit pre/post part is a separate, smaller analysis |
| 9 | Silent liver fibrosis (FIB-4) diagnostic gap | B9 | EHR | Needs no genomics: AST, ALT and platelets are routine. DEAD on novelty, see below. The genetic half is now topic 37 |
| 10 | Herpes zoster, postherpetic neuralgia, and vaccination equity | B12 | EHR | Yes for antiviral timing and PHN. Vaccination capture in EHR is incomplete (AL2), so uptake is a floor, not a rate |
| 11 | Psoriasis / hidradenitis biologics and incident migraine or neuropathy | B13 | EHR | Yes, active-comparator design. Overlaps his existing 6-PSORIASIS work: check it before starting |
| 12 | Chemotherapy-induced peripheral neuropathy and EPHA5 / FGD4 | B14 | EHR, GEN | The real-world CIPN and pain-treatment half is feasible; the pharmacogenomic half needs Hail and will be underpowered for three candidate SNPs |
| 13 | Neurological immune-related adverse events after checkpoint inhibitors | B15 | EHR | Feasible as incidence and time-to-onset, but these events are rare: this is the classic too-few-events trap (RUTI A1). Count before planning |
| 14 | Anti-seizure medication equity in brain tumours and metastases | B16 | EHR | Yes. Cohort is small but the exposure (first ASM class) is common within it |
| 15 | Sickle cell trait (HBB rs334), with APOL1, cerebrovascular events and cognition | B17 + A1 | GEN, EHR, COG | **Removed 2026-12-25 on novelty, not on data.** An SCT phenome-wide *and* laboratory-wide meta-analysis including All of Us itself is published, and SCT with cognition is a replicated null. See the ruled-out table |
| 16 | Proteomic aging clock and dementia or vascular risk | G8A + A2 | OMX, EHR | Only about 10,000 proteomics samples (the file's figure, unverified). Fine for a clock, thin for dementia outcomes in one ancestry group |
| 17 | Digital phenotyping of prodromal Parkinson's and Alzheimer's | A3 | FB, COG, GEN | **Reopened 2026-12-24.** Twenty wearable tables are in the CDR and a HealthKit release is loaded beside it. `V17_prodromal_counts.py` counts wear in the years before the first code |
| 18 | Extreme heat and PM2.5 as triggers of asthma, COPD and stroke ED visits | G6A + A4 | GEO, EHR | **Removed 2026-12-24 after the run.** CHEL is loaded, and holds one row per hex area per release: no daily value, so no trigger study, in this workspace or any other. See the ruled-out table |
| 19 | Local-ancestry-aware CPIC drug–gene mismatch audit | G9B + A5 | GEN, EHR | **Both assets confirmed loaded in its own workspace, 2026-12-25, and neither needs Hail**: the release ships star alleles already called, one flat TSV per gene, and tabix-indexed local-ancestry VCFs. Three of the five genes this topic names (CYP2C19, DPYD, SLCO1B1) are the whole of v9's `low_concordance` set, which reshapes the question. **Counting cell written 2026-12-25** (`V19_cpic_counts.py`): `person_id` is the key, the predicted metabolizer phenotype ships as a column, and CYP2D6 ships copy number. What is left is the gene windows for the local-ancestry read. `topics/19-cpic-local-ancestry/VERDICT.md` |
| 20 | Mitochondrial haplogroup and diabetic nephropathy, neuropathy or retinopathy | G9E + A6 | GEN, EHR | **Dropped as posed 2026-12-25, on novelty, not on data.** The Million Veteran Program tested mtDNA variants against these complications inside type 2 diabetes (134,873 European-ancestry people): all null. v9 needs no Hail, and a study of mtDNA copy number and new complications is a possible replacement, **not approved** (FIELD 2025 already reports a related signal). `topics/20-mtdna-microvascular/VERDICT.md` |
| 21 | GLP-1 RA vs SGLT2 inhibitor for incident dementia or stroke (target trial) | A7 | EHR | Yes, and this is the strongest pure-EHR causal design on the list. New-user active-comparator with IPTW; needs a careful washout and immortal-time handling |
| 22 | Long-read methylation and early-onset colorectal or breast cancer | A8 | GEN | About 14,500 long-read samples (file's figure, unverified) minus cancer cases under 50 leaves very few. Likely not feasible |
| 23 | Genotype-first TTR, LDLR, APOB penetrance | G9A + A10 | GEN, EHR | **Reopened 2026-12-24.** The variant annotation table is loaded in BigQuery, so carriers can be counted without Hail; who they are depends on `cb_variant_to_person` being filled |
| 24 | Genotype-first NOTCH3 (CADASIL) penetrance, stroke and migraine | G9C + A10 | GEN, EHR | Same as 23. Cysteine-altering EGFr-domain filtering is the whole study: needs careful variant curation. **Parked 2026-12-24**, and the cheapest of the four to revive: `topics/24-notch3-cadasil/VERDICT.md` |
| 25 | Inflammatory bowel disease: diagnostic delay and emergency presentation | G1A | EHR | **Dropped 2026-12-25 on measurement and size, not on novelty.** The record misses more care in low-income and Medicaid participants, and few first IBD codes can be new diagnoses. `topics/25-ibd-diagnostic-delay/VERDICT.md` |
| 26 | SGLT2 inhibitor vs DPP-4 inhibitor and heart-failure hospitalisation (target trial) | G1B | EHR | Yes, same design family as 21. Hospitalisation capture is partial (AL2): use a sensitivity restricted to well-observed people |
| 27 | Perceived healthcare discrimination and uncontrolled hypertension or diabetes | G2A | SV, EHR | Yes. Survey timing is the catch: SDOH answers come once, after enrolment (AL4), so they are labelled, not treated as baseline confounders |
| 28 | Caregiver burden, social isolation and incident depression or anxiety | G2B | SV, EHR | Depends on the Feb 2026 Mental Health and Well-Being survey, which the kit does not list: confirm it is in this CDR. Incident depression from codes is misclassified (AL9) |
| 29 | Normal-weight central obesity (waist-to-hip ratio) and incident diabetes or CVD | G3A | PM, EHR | **Yes, and cheap.** Waist and hip are measured at enrolment and are rare in EHRs. One cohort, clear contrast |
| 30 | Silent (undiagnosed) hypertension at enrolment vs EHR diagnosis | G3B | PM, EHR | **Yes, and cheapest on the list.** Three enrolment BP readings against the absence of a code or a drug. Descriptive, defensible, quick |
| 31 | Sleep fragmentation and deep-sleep deficit predicting atrial fibrillation or stroke | G4A | FB | **Partly built**: the repo's `F01_fitbit_exposures.py` already computes sleep exposures; only the AF and stroke outcome cell would be new |
| 32 | Vascular risk factors and objective processing speed in midlife | G5A | COG, EHR, PM | Hangs entirely on *Exploring the Mind* existing in this CDR. Confirm first |
| 33 | Neighbourhood deprivation vs individual income and 30-day readmission | G6B | GEO, EHR, SV | Yes by the verified route: the Controlled Tier 3-digit-ZIP deprivation index (watch the leading-zero join bug). 30-day readmission capture is partial |
| 34 | Biospecimen availability and equity audit (rare neurological, autoimmune, pre-diagnostic windows) | G7A + G7B | BIO, EHR | **Data confirmed loaded 2026-12-24** as a dataset of its own. `V34_biospecimen.py` finds it and prints the go or no-go |
| 35 | Whole-blood RNA-seq signatures of resistant hypertension and diabetic kidney disease | G8B | OMX, EHR | About 9,000 RNA-seq samples (unverified) minus the phenotype leaves a small group. Possible, not quick |
| 36 | APOE ε4 effect modification by local ancestry on dementia and cognition | G9D | GEN, COG, EHR | **Parked for its own workspace, 2026-12-24**: RUTI has no local-ancestry asset, so `V36_apoe_counts.py` printed ABANDON here, which is the cell doing its job. It runs where the data is loaded. `topics/36-apoe-local-ancestry/VERDICT.md` |
| 37 | SLC16A11 and liver disease, conditional on PNPLA3 | G9F (split from 9) | GEN, EHR | The one part of topic 9 the literature leaves open. Only worth it if the conditional liver association is the sole primary hypothesis. **Parked for its own workspace, 2026-12-24**: RUTI has no local-ancestry asset. The five-SNP haplotype also needs phase, which `cb_variant_to_person` does not carry, so check that first in the workspace that has the data |

## Merges recorded

| Final # | Merged raw entries | Why |
|---|---|---|
| 2 | B2, A9 | Same cohort and outcome; A9 adds sleep and mental-health mediators |
| 4 | B4, G5B | Both are stroke survivors × cognitive testing |
| 8 | B8, G4B | Same GLP-1 initiators; G4B is the wearable sub-analysis |
| 9 | B9, G9F | Merged, then split again on 2026-12-24: the FIB-4 half is published (Million Veteran Program), the SLC16A11-conditional half is not. The genetic half is now topic 37 |
| 15 | B17, A1 | Same genotype-first sickle cell trait audit; A1 adds APOL1 |
| 16 | G8A, A2 | The same proteomic aging clock |
| 18 | G6A, A4 | The same heat and pollution ED-visit question |
| 19 | G9B, A5 | The same local-ancestry CPIC audit |
| 20 | G9E, A6 | The same mtDNA and microvascular question |
| 23, 24 | G9A, G9C, A10 | A10 bundles TTR, NOTCH3 and NF1: split by organ system into two studies |

## Groups that share one extraction

Running several topics off one data pull is how to make the credit go far.

1. **Enrolment measurements and blood pressure:** 29, 30 (and 27 shares its diabetes and hypertension definitions).
2. **Pure-EHR target trials:** 21, 26 (and 11) share a new-user, active-comparator skeleton.
3. **Diagnostic delay and pathway:** 1, 3, 25 share "first symptom to first diagnosis to emergency presentation".
4. **Oncology neurology:** 12, 13, 14 share chemotherapy and immunotherapy exposure code lists.
5. **Genotype-first penetrance:** 23, 24 and 36 share one variant-table and Hail workflow.
6. **Local ancestry pharmacogenomics:** 6, 7, 19 share star-allele extraction.
7. **Multi-omics:** 16, 35 share the sample and covariate pull.
8. **Fitbit:** 17 counts days of wear itself; the shared exposure cell went with the Fitbit study.
9. **Liver and metabolic labs:** 9 shares AST, ALT, platelets and HbA1c with 8.

## Loaded in the workspace, outside the CDR

The first read of topics 17, 18, 23 and 34 was wrong because the probe listed only the CDR. `P00R_resources.py` now
lists every workspace resource and its tables. What each one is worth to this list:

| Resource | Use here |
| --- | --- |
| `C_V9_R3_aou_biospecimen` | Topic 34, the whole study |
| `variant_annotation_table_CDRv9` | Topic 23, carriers per variant. Also a free check of allele counts for 36 |
| `C_v9_R2_clad_chel_hex_offcycle` | Topic 18, if it has daily values, which looks unlikely |
| `C_V9_R6_offcycle_healthkit` | Topic 17, as a second source beside the CDR's Fitbit tables |
| `C_V9_R6_offcycle_nlp` | No topic of its own yet. The v9 clinical-note extraction is documented as conditions only, from selected sites, over 99,000 people ([QC report](https://support.researchallofus.org/hc/en-us/articles/50654383799700)); that this dataset is that extraction is not confirmed. Best use: find diagnoses written in notes but never coded, for topics 3 and 25. It holds no severity, urgency or drug detail, so it does not repair topic 1 |
| `v9-genomics-folder` | Files, not tables: the sequence data topics 36 and 37 need. Reading them means Hail or a command-line tool on a bigger machine, so not before the credit ends. P00R lists the folders, which shows whether local ancestry is there |
| `long-reads-phase-2-imputation-ref` | No use here. By its name it is a reference panel for imputing variants from other data, not results about participants |

## What the credit can finish

About USD 42 and one morning. BigQuery is cheap (about USD 6.25 per TiB scanned; a full GDM-size run was about 100 GiB,
roughly USD 0.60), the app is about USD 0.15–0.25 an hour, so money is not the limit — the morning is, and so is the
fact that genomics means Hail on Dataproc, which is a different and much slower machine.

**Full ready-to-run code tonight: topics 30, 29 and 27, as one pipeline.** They share a single extraction (person,
enrolment physical measurements, hypertension and diabetes codes, antihypertensives and antidiabetics, HbA1c, and the
SDOH survey items), need no genomics, no wearables and no table whose existence is unconfirmed, and each produces a
clean descriptive result that stands on its own.

**Fitbit:** the old Fitbit cells are gone. `V17_prodromal_counts.py` now does the wear-before-diagnosis count.

**Literature and feasibility notes only, no code yet:** everything else. Four of them wait on a question that one cheap
query answers first: do *Exploring the Mind* (4, 5, 32, 36) and the Feb 2026 mental-health survey (28) exist in this
CDR? The cognitive tables do (`flanker` and others are in the P00 list). CHEL (18) and the biospecimen table (34) are
loaded beside it.

## What changed after the literature check (2026-12-24, 04:00-04:30 UTC)

The ranking above was written before anyone checked what has already been published. Checking that first turned out to
be the cheapest work of the night: it removed more topics than any count query could have, and for less.

**Verified by me, by reading the paper or the journal's own page:**

- **Topic 30 is already published.** *Hypertension* (2024, PMC10962384) ran it in All of Us v7: 219,700 participants,
  the same definition (mean of three baseline readings at or above 140/90, excluding known hypertension), 42,128
  undiagnosed, by race, ethnicity and 3-digit-ZIP deprivation. My earlier pick of this topic was wrong.
- **Topic 29 is close to taken.** A November 2026 All of Us preprint, "Waist-to-Height Ratio Identifies Cardiometabolic
  Risk Not Captured by Body Mass Index", covers most of it.
- **Topic 27 has close prior work**: perceived discrimination and health outcomes in All of Us
  (*J Gen Intern Med* 2025, 10.1007/s11606-025-09627-y).

**From two models with web search (unverified; citations not opened):** topics 7, 8, 10, 31, 32 and 33 are out, on
novelty rather than feasibility; topic 11 survives only as non-diabetic peripheral neuropathy; topics 13, 14, 15 and 4
are out on misclassification, which the counts cannot fix. One model kills topic 34 on the grounds that nearly every
participant donated blood, which is the same failure condition the other one wrote into its own spec. That
disagreement is settled by one cheap query, which is why `V34_biospecimen.py` prints a go-or-no-go verdict from the
Stage A, B and C counts before any analysis is worth writing.

Per-topic verdicts are in `topics/<topic>/VERDICT.md`. Each is under ten lines: the verdict, the binding constraint, an
N estimate marked as an estimate, and whether it is worth publishing.

## Ruled out and removed from the repo (2026-12-24, 08:40 local)

Jonathan asked for every idea that did not pass the feasibility read to come out of the repo. These folders are
deleted on this branch; git history still holds them, so any one can come back. No count has run against the CDR yet,
so this filter is the literature plus the kit's data facts, not the data.

| Topic | Why it went |
| --- | --- |
| 4 Thalamic stroke, central pain, DBS | Anatomical location is not codeable; roughly 10-50 usable cases |
| 6 Clopidogrel by CYP2C19 and local ancestry | Events too sparse after stratification; existing All of Us work raises the bar |
| 7 Statin discontinuation, SLCO1B1 / ABCG2 | Done in FinnGen and the Estonian Biobank, which have real dispensing data |
| 8 GLP-1 gaps and metabolic rebound | Published, and days supply is mostly missing in this CDR |
| 12 Chemotherapy-induced neuropathy pharmacogenomics | Not feasible and not worth it on both models' read |
| 13 Neurological immune-related adverse events | Misclassification, which counts cannot fix |
| 14 Antiseizure medicines in brain tumour | Same |
| 16 Proteomic aging clock | About 10,000 proteomics samples on the file's own unverified figure: too thin for dementia outcomes |
| 22 Long-read methylation, early-onset cancer | About 14,500 long-read samples minus cancers under 50 leaves very few |
| 25 IBD symptom-to-diagnosis interval | **Removed 2026-12-25, on measurement and size.** No US adult study by individual income, education or insurance was found, so the gap looks real. All of Us cannot fill it: for every symptom-first case in our run to be a new diagnosis, each participant would need 45 to 66 years of record, and care missing from the record depends on access itself. `topics/25-ibd-diagnostic-delay/code/interval_gate.py` |
| 28 Social isolation and depression | Doable, but neither model thought it worth publishing |
| 18 Heat and PM2.5 as triggers | **Removed 2026-12-24, after the run.** CHEL is loaded, but its area tables hold one row per hex area per release (2022 and 2024) and the location history has 94 distinct dates. A case-crossover needs a value per day, and no workspace has one |
| 15 Sickle cell trait, cerebrovascular events and cognition | **Removed 2026-12-25, on novelty, not on data.** The data was there and the Hail blocker was a phantom: rs334 is common enough to sit in the ACAF threshold callset, whose per-chromosome VCFs are tabix-indexed, so one indexed read gives zygosity on an ordinary app. What closed it is that the question is answered. Hysong et al., *Am J Hum Genet*, 3 Sep 2026 (PMID 42692015) is a phenome-wide **and** laboratory-wide SCT meta-analysis across BioVU, Penn and **All of Us** (4,813 carriers of 58,830 African-ancestry participants). SCT and cognition is a replicated null: REGARDS, OR 1.18 (0.93-1.51), PMID 31312804, and an ARIC analysis found slightly *better* scores (PMC6661502). Cerebrovascular disease is already in the Million Veteran Program PheWAS, and this repo had counted fewer than 50 carriers with a stroke code anyway. Citations are from search result pages, **unverified against full text** - the journal hosts were unreachable. The one framing left open: whether HbA1c under-reading delays diabetes diagnosis in carriers, which is a recognition study like topic 23, limited by the CDR not recording the HbA1c assay method |
| 30 Undiagnosed hypertension | Published in All of Us v7, *Hypertension* 2024, same definition. This was my first pick and it was wrong |
| 31 Fitbit sleep and atrial fibrillation | Published |
| 32 Vascular risk and processing speed | Two All of Us papers already, plus a preprint |
| 33 Deprivation vs income and readmission | 3-digit ZIP is too coarse, and open EHR misses out-of-network readmissions |
| 35 RNA-seq in resistant hypertension | About 9,000 samples give perhaps 50-200 cases |
| The Fitbit and neurology study (F00-F02, T1-T5) | Not a topic from this list. It was on `main` before this round, never went through this filter, and Jonathan asked on 2026-12-24 for it to come out too. Untested: its own feasibility cell never ran |

`V30_silent_htn.py` went with topic 30, and `aou_core.py` stayed, because everything here imports it. With the
Fitbit cells gone there is no finished analysis cell left in the repo, so the first one gets written once a topic
survives its counts.

## What the first real run settled (2026-12-24)

Everything below was written before any of it had run. It has now all run once, in the UTI workspace, against CDR v9.
`RUN.md` carries the result topic by topic; in short: **18 is removed** (STOP as a trigger study: the CHEL tables
hold one row per hex area per release, which no workspace fixes), **36 and 37 are parked for the workspace that
has local ancestry loaded** (both cells printed ABANDON in RUTI, which is the right answer for RUTI and not for
them), **17 is split**
(dementia worth a protocol, Parkinson's thin), **34 is a reportable null**, and **27, 29, 21, 26, 23, 02 and 11 need
a second run** because the first exposed faults in the code, now fixed: a missing measurement counted as controlled,
a comparator made of obese people, prevalence ratios read off arms with unequal follow-up, a nested person list in
`cb_variant_to_person`, an inverted opioid-naive step, and rare covariate levels condemning whole models. Read each
topic's VERDICT.md, which carries its own counts.

## Run order for the morning

1. `P00_probe.py`, then `P00R_resources.py` - what the CDR holds, and what else is loaded in the workspace. P00 scans
   about 50 GiB (roughly USD 0.30); P00R is free.
2. `P01_extract.py` - one pass per table, every code family at once. This is the whole data cost.
3. `P02_counts.py` - the candidate topics on real numbers, with the kit's feasibility gate. No queries.
4. `V34_biospecimen.py` - reads the loaded biospecimen release, then prints the go-or-no-go for topic 34.

Cell 4 is a counting cell, not a study: it prints the condition under which to abandon that topic, and then prints ABANDON or CONTINUE itself. It has now run, and the answer was a null - reportable, but a null.

**In any workspace other than RUTI, step 0 is `STAGE = "capability"`**: `P00R_resources.py` lists what that workspace holds, then `P00C_capability.py` says which topics that allows. Both are free. The five parked topics (19, 20, 24, 36, 37) are waiting on exactly that answer.

## What the second run settled (2026-12-24, after the fixes)

Every one of the nineteen cells ran again and no part failed. **Topic 23 feasibility was evaluated**; numerical cohort results are retained in the Workbench. **27 is a real null** (PR 1.008 on 91,625),
**29 reversed** to PR 1.186 within normal BMI, **21 agrees across all three measures** (0.83 / 0.87 / 0.83), **11
is a clean null**, **02 is countable but needs one per-fill query**, and **26 still contradicts itself** and must
not be written up yet. Details, with the numbers, are in RUN.md and in each `topics/<n>/VERDICT.md`.

Then, and only then, the analysis cell of whichever topic survives both the counts and the novelty check.

