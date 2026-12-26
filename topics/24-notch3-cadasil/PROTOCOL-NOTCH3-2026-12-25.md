# PROTOCOL — recorded CADASIL in carriers of NOTCH3 variants who already have the disease's features

Prospective: written 2026-12-25 and amended 2026-12-26 (section 14), before any carrier count, denominator or outcome was
seen for this topic. It stands alone. `code/RUN24.py` carries out exactly this and nothing else. Counts of people never appear in this file.

## 1. Header

| | |
| --- | --- |
| Definitions version | `NOTCH3-RECOGNITION-2026.12.26` (printed under every table with a hash of the code) |
| Data | All of Us Controlled Tier, CDR v9 `C2025Q4R6`, data to 2025-01-01 |
| Design | Cross-sectional measure of recorded diagnosis at the data cutoff, in a cohort defined by genotype |
| Literature | `literature/NOVELTY-2026-12-25.md`; expected findings, not targets: `literature/EXPECTED_RESULTS.md` |
| How to run it | `RUN-GUIDE.md` |

## 2. The question

**Among All of Us participants who carry a cysteine-altering NOTCH3 variant, already have a compatible stroke, vascular
dementia or white-matter record, and were still being seen at least a year after CADASIL got its own ICD-10-CM code, how
many have CADASIL recorded?**

**Prespecified claim:** fewer than half. It is supported if the upper limit of the exact 95% interval is below 50%.

What this is not: penetrance, a carrier frequency, an odds ratio for stroke, or proof of a missed diagnosis. Those first
three are published (see the literature note). A carrier with a stroke may have had it for another reason, and most
cysteine-altering variants in volunteers lie in the milder repeats. The result is how often the health record **names**
the disease, in people whose genotype and record would justify considering it.

Why carriers *with* a compatible record, rather than all carriers: published cohorts already show that most carriers have
no classical disease. "Few of all carriers are diagnosed" is therefore nearly known in advance. The group in whom an
absent diagnosis could matter is the group with the features.

## 3. Design table

| Element | Specification |
| --- | --- |
| Target population | All of Us participants with short-read genomes and linked EHR meeting the criteria below. Not the US population (AL1, M41) |
| Exposure | At least one allele of a missense variant that creates or removes a cysteine inside one of the 34 EGF-like repeats (EGFr) of NOTCH3, or p.Arg544Cys. Section 4 |
| Compatible record | First date of any code in section 5, primary families |
| Index date | The later of the first compatible record and **2018-10-01**, the first day I67.850 was valid. Before it no US clinician could have used the code |
| Observation | An EHR visit at least 365 days after the index date and on or before 2025-01-01. Survey, wearable and unattributed visits do not count |
| Outcome | CADASIL recorded on any date up to 2025-01-01: ICD-10-CM I67.850, or a SNOMED concept accepted by name |
| Estimand | The proportion with the outcome among carriers meeting all the above, with an exact (Clopper-Pearson) 95% interval |
| Comparator | None for the primary. Two reference groups are descriptive (Q2, Q3 below) |
| Founder variants | Kept, and shown apart: section 4a |
| Left out | The participants All of Us asks researchers to remove for faulty genome data (CDR v9 Known Issue 8). They are in no numerator, denominator or comparison group |
| Relatedness | Relatives are kept: the estimand counts people. Intervals treat people as independent, so they are slightly too narrow. Section 10 |

Planned cohort flow, in order: carriers of the exposure; with an EHR visit since October 2018; with a year of observation
after the first such visit. Then, starting again from all carriers: with a compatible record at any time; and with a year
of observation after the index date, which is the primary denominator.

## 4. Exposure: how a variant becomes "cysteine-altering"

| Item | Fixed value |
| --- | --- |
| Transcript | MANE Select **ENST00000263388.7 = NM_000435.3**, or **ENST00000263388.6**, an earlier version with the same coding sequence (section 14). An ID without a version, or any other version, is refused |
| Protein | UniProtKB Q9UM47-1 = ENSP00000263388.1 = NP_000426.2, 2,321 residues |
| Checksum | SHA-256 `de1abe5d688aabf4a87f460e9042587a2b972609f005b01d860b95e1ad1b70a1`; CRC64 `3E70EC12A59CD638`. A changed file stops the run |
| Repeats | `code/ref/egfr_domains.tsv`, UniProtKB entry version 238. All 34 contain exactly six cysteines; the linkers contain none |
| Named exception | p.Arg544Cys sits in the linker between repeats 13 and 14 and is an established pathogenic variant, so it is included by name. No other linker change is |

One row per variant and transcript is read; transcripts are never joined into one string. Identical parsed changes
on the accepted transcript IDs are reconciled by variant ID, without discarding variants found only on one of them.
Contradictory annotations are refused. The protein change must match a
whole missense expression, so frameshift, stop, extension, synonymous, in-frame, multiple or foreign-protein annotations
cannot pass. If a protein accession includes a version, it must equal the exact canonical cross-reference in the
header. A missense string whose consequence field says frameshift or stop is refused. Each variant's reference
residue must equal the canonical residue at that position. Refused variants are counted by reason, never guessed.

The annotation table's own MANE columns are **not** used: All of Us lists them as faulty in v9 until its fix of
2026-08-14 (Known Issue 7). The transcript column is.

### 4a. Founder variants

In the closest published cohort, a US health system, p.Arg1231Cys was 84 of 131 carriers (Hack 2020). It lies in repeat 31,
a low-risk repeat. A pooled proportion may therefore describe that one variant. p.Arg544Cys plays the same part in people
of East Asian ancestry. Dropping either would change the population to suit the result, so instead:

- P keeps every carrier, as participants actually carry these variants. No reweighting.
- P is always split into **F1**, carriers of p.Arg1231Cys, and **F2**, everyone else in P. The draft results sentence says
  whether p.Arg1231Cys makes up more than half of P.
- S6 removes both founders. The model carries "variant other than p.Arg1231Cys" as a term.
- If F1 is reportable and F2 is not, the paper's claim is about p.Arg1231Cys carriers and its title says so.

High-risk repeats, for Q4 and Q5: 1-6, 8, 11 and 26 (Hack et al., Brain 2023). Everything else is "other".

## 5. Code lists and how they are validated

| Set | ICD-10-CM | ICD-9-CM | Role |
| --- | --- | --- | --- |
| CADASIL | I67.850 | none exists | Outcome |
| Ischaemic stroke or TIA, sequelae, history | I63.x, I69.3x, Z86.73, G45.0-G45.2, G45.8, G45.9 | 433.x1, 434.x1, 435.x, V12.54 | Primary |
| Vascular dementia | F01.x | 290.4x | Primary |
| White-matter disease | I67.3, R90.82 | none | Primary |
| Migraine with aura; intracerebral haemorrhage | G43.1x; I61.x | 346.0x; 431 | Sensitivity S5 only |

Validation happens inside the run and prints as table 4 (every concept in every set):

- Codes are looked up in the release's own vocabulary. I67.850 must exist there and be named CADASIL.
- SNOMED CADASIL is accepted **by name, not by ID**: public sources disagree on the ID. Names saying type 2, HTRA1,
  recessive, family history, suspected, carrier or screening are refused.
- A record that carries an ICD code is judged by that code. A standard concept speaks only for records without one, and
  only if its name says what the code says. A broad concept that I67.850 happens to map to is never read as CADASIL.
- Diagnoses are read from both the condition and the observation tables, where history codes usually sit.

Left out on purpose: I67.858 (other hereditary cerebrovascular disease), Z82.3 (family history of stroke), G45.3, G45.4,
depression, seizures and unspecified dementia. None is specific enough to say "consider CADASIL".

## 6. Gates

**Setup comes first and is not a gate.** Before the paid scan the run finds the annotation table and the variant-to-person
table, and reads and checks the list of participants to leave out. If a table is not linked, if two match and none was named,
or if the list is missing or is not the one Known Issue 8 describes, the cell stops and says what to fix. That is not a
result: fix it and start again.

After that, the run stops at the first failure, prints the reason, and estimates nothing. There is no rescue and no second threshold.

| Gate | Must be true | If not |
| --- | --- | --- |
| 1 Transcript | An accepted version of the MANE transcript; chromosome 19 variant IDs; at least 99% of distinct missense reference-residue positions match the canonical protein over at least 100 positions; p.Arg1231Cys, the commonest published variant, is found | STOP |
| 2 Linkage | At least 95% of listed exposure variants linked; linked exposure carriers 90-110% of the annotation table's own participant counts; linker-only sensitivity is assessed independently and cannot rescue failed exposure linkage | STOP |
| 3 Diagnosis | I67.850 exists under its name; more than 20 people in the whole release have CADASIL recorded | STOP |
| 4 Denominator | EHR visits readable; **at least 56** people in the primary denominator | STOP and drop the topic |

**Why 56.** A numerator of 20 or fewer cannot be published. 56 is the smallest denominator at which the exact upper limit
stays below 50% even if the hidden numerator were 20. Below it, the likely result could not support or refute the claim
in a publishable form. What larger denominators allow, if the numerator is masked:

| Denominator | Upper limit that can be published |
| --- | --- |
| 56 | 49.6% |
| 75 | 38.1% |
| 100 | 29.2% |
| 150 | 19.8% |
| 200 | 15.0% |
| 304 | 10.0% |

## 7. Analyses

**Primary (one test).** P: the proportion in section 3.

**Secondary (descriptive).**

| ID | Denominator | What it adds |
| --- | --- | --- |
| F1, F2 | P, split into carriers of p.Arg1231Cys and all others | Whether P is one founder variant's result |
| Q1 | All carriers observed a year after their first visit since October 2018 | Comparison with earlier cohorts |
| Q2 | Sequenced non-carriers with a compatible record, same observation rule | How often the code is used without this genotype. People carrying only a cysteine change between repeats are in neither group. If linker-only carriers cannot be linked reliably, Q2 is not run |
| Q3 | Sequenced people with CADASIL recorded; numerator: carry the exposure | How often the code is backed by a variant this method can see |
| Q4, Q5 | P, split into high-risk repeats and all others | Whether the record names the severe end |

**Sensitivity (each changes one thing about P).** S1 two years of observation. S2 any later visit. S3 compatible records
on two different dates. S4 vascular dementia or white-matter record only. S5 adding migraine with aura and haemorrhage.
S6 without p.Arg1231Cys or p.Arg544Cys. S7 adding cysteine changes in linkers (not run if their linkage is incomplete).
S8 under 65 at index. S9 numerator from I67.850 alone.

**Supporting model.** Which characteristics go with being recorded: modified Poisson, HC1 errors, with age (per 10 years),
sex, years of observation, and variant other than p.Arg1231Cys. These four are fixed; none is added or dropped after
seeing data. Fitted only if at least 40 people are on each outcome side among the actual complete cases, i.e. 10 per term.
For the sex term, female versus male is the fixed binary contrast; missing or other sex is not imputed to male.
Fits violating the rank or convergence diagnostics are not estimable. Valid fits may remain internal if binary
predictor-by-outcome support or the joined ledger prevents safe release.

**Multiplicity.** One primary claim, one test, no adjustment. Everything else is reported as descriptive, in full, with no
p-values and no claim attached, whichever way it falls.

## 8. Confounding, missing data and diagnostics

**Confounding.** P is a description, so there is no effect to confound and nothing is adjusted. The causal sketch matters
for reading it: `variant -> features -> work-up -> recorded diagnosis`, with age, vascular risk factors and access to
neurology or genetic testing also feeding features and work-up. Comparing P with Q2 is therefore not a causal contrast,
and the model's ratios are associations with being recorded. Risk factors such as hypertension are not adjusted for: they
are alternative explanations of the features, and conditioning on them would change the question.

**Missing data.** A missing diagnosis code is the outcome, not missing data; the year of observation is what makes it
readable. Care outside the contributing sites is invisible (AL2) and pushes P down. A person without birth date is kept in
P and left out of S8 and the model. Missing sex, race or ethnicity is its own row. No imputation.

**Diagnostics.** Convergence, finite errors, coefficients below 10 on the log scale, condition number, and any fitted
value above 1. A failure prints "not estimable"; no alternative model is tried.

## 9. Reading the result

**What codes cannot identify.** The share of these carriers whose features are *due to* the variant is unknown, and it caps
how many could rightly be called CADASIL. A rough range comes from UK Biobank (Cho 2021): the odds ratio for stroke was 2.33
(95% CI 1.50-3.45), so about 57% of carriers' strokes, and perhaps only a third, are attributable to the variant
((OR - 1) / OR). Hence a second line, `reading`, fixed now:

| Upper limit of P | What may be written |
| --- | --- |
| Below one third | Fewer are recorded than even the low estimate of variant-attributable disease |
| One third to one half | The claim holds, but could still fit full recording of the attributable disease. Do not write "under-recognised" |

This range is for stroke, in another population, across all variants. It guides wording. It is not a test.

| Decision printed | Meaning | Next |
| --- | --- | --- |
| `STOP` at gate 1, 2 or 3 | This workspace cannot answer the question | Record it in `VERDICT.md`. No rescue |
| `STOP` at gate 4 | Too few people | Drop the topic |
| `COMPLETE: claim supported` | Fewer than half are recorded | Read P with S1-S9. If F2, S1, S3 or S6 is reportable and reaches 50%, say the claim depends on that choice |
| `COMPLETE: claim not supported` | Half or more cannot be excluded | Report it; the topic is not rescued with another denominator |
| `COMPLETE: primary not reportable` | Disclosure rules withhold P | Drop |
| `ERROR in ...` | Not a result | Send the masked file; the error text stays in the notebook |

If Q3 is low, the code itself is unreliable and P has to be written as "recorded", never as "diagnosed".

## 10. Limitations known in advance

- **Code, not chart.** I67.850 can be entered for a suspicion, or missing while a letter names the disease (AL9).
- **Recorded is not diagnosed, and unrecorded is not missed.** Clinicians may know and use I67.3 or a general stroke code.
- **Compatible is not caused.** Stroke and white-matter disease are common with age. Published UK Biobank and Geisinger
  data show raised risk in carriers, not that each event is due to the variant.
- **Participants differ from the public** (AL1), must have survived to enrol and to be seen a year later (AL5). Severe early
  disease is under-represented, which probably pushes P down.
- **Sequencing.** Short reads cover the GC-rich early exons less evenly, so some high-risk variants may be missed. Cysteine
  changes caused by small in-frame deletions, duplications or splicing are not in the exposure; they lower Q3.
- **Relatives** make the intervals slightly narrow.
- **Genotype is not a clinical result.** Whether participants were told of these variants by the programme has to be stated
  from the programme's own current return-of-results list in any manuscript. It was not checked here.

## 11. Analysis first, then one release review

**Analysis** uses complete numbers. They are written only to `internal_unmasked/` in the run folder and stay in the
Workbench. **Release** is a separate last step. It renders the masked tables, figure and draft sentence into a holding folder
and reviews them together. If anything is wrong, or the review itself fails, `release/` stays empty and the notebook names
the kind of problem without a value. The review checks:

| Check | Blocks the release when |
| --- | --- |
| Every table | A rendered table was not reviewed; an identifier, path or error text is present |
| Counts | A count of people was not cleared for its exact output cell, or a small one appears in words |
| Percentages and intervals | Any depends on a hidden count (each row is recomputed from its own printed text) |
| Figure and sentence | Either holds a number the reviewed table does not |
| Subtraction | Any mix of printed counts, across all tables, gives 1-20 people (exact arithmetic, a second method) |
| Earlier releases | Numerical release is blocked if earlier export history is unconfirmed, an earlier numerical release printed different counts, or the withdrawn V24 cell left output beside this one |

Passing is not permission. The PI reads the files and decides whether they are copied out. The investigator may
confirm that no earlier outputs left the Workbench only if that is true. A blocked final release can be reviewed
and re-rendered from the same in-memory analysis without a further extraction. A categorical STOP has no
participant counts to release.

Rules for what is shown:

- 0-20 all print as `<=20`. A masked proportion prints a bound computed as if the count were 20.
- All sets are registered in priority order (primary first). A count prints only if no group of 20 or fewer, in any overlap
  or difference of the printed sets, can be deduced; otherwise it says `withheld`. 
- The figure is drawn from the masked table. Medians and quartiles only; no minimum or maximum.
- Only `release/ALL_TABLES.txt` and `release/FIG1_recorded_share.png` may be copied out. Error text stays in the notebook.

## 12. Output shells

| File or table | Content |
| --- | --- |
| Table 0 | Decision, reason and reading |
| Table 10 | Draft results sentence |
| Table 1 | Gates: check, pass or fail |
| Table 2 | Distinct variants by class |
| Table 4 | Every concept in every set |
| Table 6 | Cohort flow |
| Table 7 | P, F1-F2, Q1-Q5, S1-S9: numerator, denominator, percent, 95% CI, exact or bound |
| Table 8 | Characteristics of the primary denominator |
| Table 9 | Supporting model, or why it was not fitted |
| Figure 1 | Table 7 as intervals, with the 50% line |

Manuscript Table 1 = table 8; Table 2 = table 7; Figure 1 = flow (table 6); Figure 2 = `FIG1_recorded_share.png`;
supplement = tables 1, 2, 4 and 9.

Results sentence, filled in by the code (table 10) and not reworded: "Of [n] carriers with a compatible record and at least
a year of observation, [x] ([%]; 95% CI) or [20 or fewer] (upper limit at most [bound]) had CADASIL recorded by 1 January
2025. p.Arg1231Cys accounted for more than half of them / No more than half of them carried p.Arg1231Cys."

## 13. Changing this protocol

After the first run, no definition, threshold or analysis here changes. An error that makes the code depart from this text
is fixed in the code, recorded in `VERDICT.md` with date and reason, and the whole run repeated. Any other change is a new
dated protocol, and its results are labelled post hoc.

## 14. Amendments made before any run

All dated 2026-12-26. No Workbench query had been made, so none of them can have been chosen for its result. The question,
the claim, the primary population's definition, every threshold and the release review are unchanged.

| Change | Before | Now | Why |
| --- | --- | --- | --- |
| Transcript version | Only ENST00000263388.7 | .7 or .6 | All of Us's documentation of the annotation table shows example transcripts in the versions of GENCODE 27, which lists this one as .6. The first gate would then have failed for a reason that has nothing to do with the data |
| Faulty samples | Not addressed | Left out everywhere | All of Us asks for it: CDR v9 Known Issue 8, seven participants |
| Two matching tables | Gate failure | A setup stop; the investigator names the table | v9's annotation table was reissued on 2026-08-14, so two can be linked. Only its MANE name columns changed, and they are not used here |
| Missing table | Gate failure, recorded as "cannot answer" | A setup stop | A table that is not linked says nothing about the question |

**Why .6 is safe.** Compared on GRCh38 from the public GENCODE files:

| GENCODE | Transcript | Protein | Coding segments | Coding bases |
| --- | --- | --- | --- | --- |
| 27 | ENST00000263388.6 | ENSP00000263388.1 | 33 | 6,963 |
| 34 and 43 | ENST00000263388.7 | ENSP00000263388.1 | 33, at identical coordinates and phase | 6,963 |

6,963 bases are the 2,321 residues of Q9UM47-1. The versions differ only outside the coding sequence, so every amino acid
has the same number. The gate that compares each reference residue with the canonical protein still has to pass.

**What is not known.** Which version v9 really carries: the documentation page may describe an earlier release. The run prints
it. All of Us's pages (Variant Annotation Table; v9 Known Issues 7 and 8) were read through search excerpts, not in full. The name of the faulty-sample list was not found in public pages, so the investigator gives it from the v9 Data Dictionary.

**How the listed participants are handled.** The list has to hold exactly seven different participant IDs, all present in this
release. The two genomic tables are compared as released (gate 2), and then the seven are dropped from every table of people.
Neither the IDs, nor whether any of them was a carrier, is printed or saved.

## Sign-off

PI: ____________ · Signed: ____-__-__ · Commit SHA: ____________

Running it before signing is possible, but then the commit that added this file is the only prespecification stamp.
