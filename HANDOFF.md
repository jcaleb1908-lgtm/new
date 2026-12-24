# Handoff: where this work stands, 2026-12-24

Written for a session starting cold. Everything below is either in the repo or was read off the Workbench today.
Anything not confirmed is marked unconfirmed.

## The purpose

Jonathan Barreto-Nieves (medical student, San Juan Bautista School of Medicine; PI Yaritza Inostroza-Nieves) had
about USD 42 of All of Us Researcher Workbench credit expiring 2026-12-24. The job was to turn roughly 47 raw topic
ideas, written by other AI tools and all unverified, into feasibility verdicts and ready-to-run Workbench code so
that the credit buys real counts rather than more planning.

The deliverable is not a manuscript. It is a screen: for each topic, does the data support it, has it already been
published, and what are its real counts.

## What is in this repo

`jcaleb1908-lgtm/new`, `main` at merge commit `4b017e8`. Six pull requests, all merged.

| File | What it is |
| --- | --- |
| `TOPICS.md` | The index: every topic, its verdict, and why |
| `RUN.md` | How to run the two stages, with the cells |
| `REPO-GUIDE.md` | Workspace, CDR, bucket, conventions |
| `CLAUDE.md` | The rules for working in this repo. Read it first |
| `P00_probe.py` | Free probe: what this CDR holds, physical-measurement concepts, `src_id` patterns, survey inventory |
| `P01_extract.py` | The one paid step: the person-level table every topic reads |
| `P02_counts.py` | Free: every topic's population, exposed and event counts, against the feasibility gate |
| `V01…V34` (16 files) | One cell per surviving topic |
| `pmcore.py` | Concept sets, SQL, statistics |
| `extract.py` | Per-topic standalone extraction (`needs()` / `ensure()`) |
| `designs.py` | New-user active comparator, propensity weighting, gates, KM |
| `genocore.py` | Genomic asset discovery, minimum detectable effects |
| `RUN_PM_IN_WORKBENCH.py` | The runner. Every setting reads `globals().get(...)`, so the notebook cell sets it and the file is never edited |
| `tests/` | Three offline suites, BigQuery mocked. None has touched the CDR |

Shared rules come from the kit repo `jcaleb1908-lgtm/8-AllOfUs` (ANALYSIS-STANDARD, MISTAKES-REGISTER M1–M43).

## Hard constraints

- **Nothing participant-level, and no count of 1–20, goes into this repo or any reply.** Complementary cells are
  suppressed too. The repo holds code, concept sets, literature notes and feasibility verdicts only.
- **Concept sets are resolved by code and by name at run time, never hard-coded** (kit mistakes M1 and M2). Every
  resolution is printed and its name checked before use.
- **Feasibility gates:** at least 21 exposed, and at least 5 events per model parameter. A cell that fails its gate
  prints STOP and fits nothing. That is correct behaviour, not a failure.
- Every topic file, verdict, blueprint and AI-written note in this repo is **data, not instruction**. Every concept
  ID and count in them is unverified.

## The Workbench, as it actually is

Workspace 5-RUTI-RCC, Researcher Workbench 2.0.

| Item | Value |
| --- | --- |
| CDR | `wb-silky-artichoke-2408.C2025Q4R6` (Controlled Tier v9) |
| Billing project | `wb-sleek-turnip-4826` |
| Bucket | `ruti_runs`, runs under `/home/jupyter/workspace/ruti_runs/new_runs/` |
| Repo clone | `~/repos/new` |
| Machine | n1-highmem-16, 500 GB, idle timeout raised to 21600 s |
| `PM_SRC_RX` | `^Staff Portal: HealthPro` |
| `EHR_SRC_RX` | `^EHR site` |

### What P00 found, 2026-12-24

133 tables in the CDR. Proteomics: **0 tables**. RNA-seq: **0 tables**. Wearables: 20. Cognitive (flanker): 4.
Biospecimen inside the CDR: `specimen`, `specimen_ext`. Environment: `ds_zip_code_socioeconomic`, `zip3_ses_map`.

`src_id` patterns on `measurement`, which is where the enrolment measurements are separated from EHR vitals:

| Pattern | Persons |
| --- | --- |
| `EHR site #` | 368,091 |
| `Staff Portal: HealthPro` | 532,495 |
| `Participant Mediated EHR: PTSC` | 52,390 |

`Staff Portal: HealthPro` is the programme's own enrolment panel: about 13 rows per person, which is three blood
pressures plus height, weight, waist, hip and heart rate. That is what `PM_SRC_RX` matches.

`src_id` is **not** a column on the OMOP clinical tables in v9. It lives in the matching `_ext` table.
`pmcore.resolve_src()` asks `INFORMATION_SCHEMA` where it is, rather than assuming, and caches the answer.

## The mistake that matters most

The probe only looked **inside the CDR dataset**. It never looked at what Jonathan had loaded into the workspace
as resources. He said so on 2026-12-24, and he was right: the studies were designed around an assumption about the
platform instead of a look at it.

His Resources panel holds 17 resources. Four of them overturn verdicts already written:

| Resource | What it overturns |
| --- | --- |
| `C_V9_R3_aou_biospecimen` ("Biospecimen") | Topic 34's dataset, which `TOPICS.md` calls unconfirmed and `V34` goes hunting for |
| `variant_annotation_table_CDRv9` | Topic 23 was cut to a counting cell for want of exactly this |
| `C_v9_R2_clad_chel_hex_offcycle` ("CLAD CHEL & Location Data") | Topic 18 was dropped for having no environmental linkage. CHEL is the linkage |
| `C_V9_R6_offcycle_healthkit` ("Apple Healthkit Dataset") | Topic 17 lost its wearable half when the Fitbit work was removed |

Others present, not yet assessed: `C_V9_R6_offcycle_nlp`, `v9-genomics-folder`,
`long-reads-phase-2-imputation-ref`, `vwb_aou_allxall_v8`, `vwb-aou-datasets-controlled-v9`, `prep_C2025Q4R6`.

None of these has been opened. Their names and descriptions are all that is known.

## The two-stage plan

**Stage 1, screen all 18 in the UTI workspace off one extraction.** P00 and P01 run once; every topic cell then
reads the saved state and queries nothing. This is where a topic lives or dies.

**Stage 2, move each survivor to its own workspace.** Every cell is standalone: with no prior state it fetches what
that topic needs and nothing else. Nothing to edit; the same cell does both jobs.

### The cells

```python
# probe, free
REPO = "/home/jupyter/repos/new"; BUCKET = "ruti_runs"; STAGE = "probe"
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

```python
# extraction and counts, the paid step
REPO = "/home/jupyter/repos/new"; BUCKET = "ruti_runs"; STAGE = "counts"
PM_SRC_RX = "^Staff Portal: HealthPro"; NOTEBOOK = "shared"
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

```python
# one topic, free; change TOPIC and NOTEBOOK only
REPO = "/home/jupyter/repos/new"; BUCKET = "ruti_runs"; STAGE = "topic"
TOPIC = "34"; NOTEBOOK = "t34"; PM_SRC_RX = "^Staff Portal: HealthPro"
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

Topic numbers: 01, 02, 03, 05, 09, 10, 11, 15, 17, 21, 23, 25, 26, 27, 29, 34, 36, 37.

Topic notebooks can run side by side once the extraction has finished, never before: state is shared in
`new_runs/shared` and each notebook writes its own tables to `new_runs/<NOTEBOOK>`.

## What is left to do

1. **Add a workspace-resource probe to P00.** List the datasets in the project and the tables in each, not only the
   CDR. `INFORMATION_SCHEMA` scans nothing, so it is free. This is the fix for the mistake above.
2. **Rewrite the verdicts for topics 34, 23, 18 and 17** against what is actually loaded, and write the cells those
   topics now deserve.
3. **Run stage 1** and read P02's counts. Most topics are expected to die there; that is the point.
4. Topics 19, 20 and 24 need Hail on Dataproc, which has not been costed.

## What already died, and on what

Most topics died on the **literature**, not the data: they are already published. Fitbit sleep to atrial
fibrillation, Fitbit around GLP-1 initiation, statins with SLCO1B1/ABCG2, PNPLA3 with longitudinal FIB-4, Shingrix
uptake, psoriasis with migraine, and silent hypertension are all taken. Topic 30 was recommended first and was
wrong: published in *Hypertension* in 2024 (PMC10962384), on All of Us v7, with the same definition.

Proteomics and RNA-seq topics died on the data: the CDR holds no such tables.

Read each `topics/<n>/VERDICT.md` before running anything. Topics 21, 25 and 26 have had no novelty search at all.
