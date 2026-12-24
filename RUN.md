# How to run what survived

Nothing here has touched the CDR. Every number below is an estimate from a model or from the kit's data facts, not
a count. The morning run is what turns that into fact.

## Before anything

1. Merge pull request 1.
2. Open the UTI workspace (CDR v9 `C2025Q4R6`) and pull this repo in the Workbench's Jupyter terminal:
   `git clone https://github.com/jcaleb1908-lgtm/new.git` (or `git pull` if it is already there).
3. Paste `RUN_PM_IN_WORKBENCH.py` into one cell. It is the only cell you edit: set `STAGE` and run.

## The order

| Order | Cell | `STAGE` | What it costs | What it tells you |
| --- | --- | --- | --- | --- |
| 1 | `P00_probe.py` | `probe` | Nothing. `INFORMATION_SCHEMA` scans no data | Which modalities this CDR holds, and the physical-measurement concept IDs |
| 2 | `P01_extract.py` | `extract` | The whole data cost, one pass per table | The person-level table every topic reads from |
| 3 | `P02_counts.py` | `counts` | Nothing. Pure pandas on step 2 | Every surviving topic's real population, exposed and event counts, with the kit's gate |
| 4 | `V34_biospecimen.py` | `counts` | A few masked counts | Go or no-go for topic 34, the lead study |
| 5 | `V36_apoe_counts.py` | `counts` | A locus slice | Go or no-go for topic 36 |
| 6 | `V37_slc16a11_counts.py` | `counts` | Nothing new, reads step 2 | Go or no-go for topic 37 |
| 7 | one topic's own cell | `topic` | Nothing new, reads step 2 | That topic's own result, if its gate passes |

**Between steps 1 and 2:** read table 4 of the P00 output and put the `src_id` pattern it shows into `PM_SRC_RX` at
the top of the runner. P01 will not find blood pressure or waist circumference without it.

Cells 4, 5 and 6 are counting cells, not studies. Each prints the condition under which to abandon its topic and then
prints ABANDON or CONTINUE itself.

**Every surviving topic now has a cell.** Set `STAGE = "topic"` and `TOPIC = "34"` (or any number in the table below)
and the runner runs that one. Each cell prints its own feasibility gate first and fits nothing unless the gate
passes, so running one on a topic the counts have already killed costs a few seconds and prints a STOP. That is the
intended behaviour, not a failure: a fitted number below the gate is noise with a confidence interval around it.

## What survived, and what each one still needs

### The three go-or-no-go cells

| Topic | Cell | What it decides |
| --- | --- | --- |
| 34 | `V34_biospecimen.py` | Whether demographic representation holds from an EHR disease cohort to the subset with usable plasma. If Stage C is roughly Stage A, this is an operations check, not a study, and it dies |
| 36 | `V36_apoe_counts.py` | Whether enough APOE e4 carriers have both a cognitive score and local ancestry, and the smallest difference that group could detect |
| 37 | `V37_slc16a11_counts.py` | Liver-disease case counts, haplotype frequency and ancestry coverage |

Topic 34 is the lead. It needs almost no BigQuery, no prior All of Us audit was found, and the pre-diagnostic window
(topic 23's second aim) rides along with it.

### The full analyses

| Topic | Cell | Design | What it fits |
| --- | --- | --- | --- |
| 21 | `V21_glp1_vs_sglt2.py` | New-user active comparator | GLP-1 against SGLT2 for incident dementia or stroke, weighted, as a prevalence ratio and a hazard ratio |
| 26 | `V26_sglt2_vs_dpp4.py` | New-user active comparator | SGLT2 against DPP-4 for heart failure, with a restriction to densely recorded people |
| 11 | `V11_derm_neuropathy.py` | New-user active comparator | Biologic against non-biologic systemic therapy for incident neuropathy |
| 09 | `V09_fib4_gap.py` | Care-gap audit | Who carries a high FIB-4 with no liver diagnosis, at three thresholds |
| 10 | `V10_zoster_phn.py` | Care-gap audit | Who is treated within 72 hours, and postherpetic neuralgia afterwards |
| 25 | `V25_ibd_delay.py` | Diagnostic delay | Days from first symptom code to IBD diagnosis, and who waits longer |
| 27 | `V27_discrimination.py` | Survey-labelled | Measured blood pressure and HbA1c control where discrimination was reported |
| 29 | `V29_central_obesity.py` | Landmark cohort | Diabetes and cardiovascular disease after normal-weight central obesity |
| 01 | `V01_cholecystectomy.py` | Cohort | Time to cholecystectomy, and biliary complications before it |
| 05 | `V05_ms_cardiometabolic.py` | Cohort | Cardiometabolic burden in MS and incident cardiovascular events |

### Counting cells, where the main extraction cannot answer the question yet

| Topic | Cell | What it says |
| --- | --- | --- |
| 02 | `V02_postop_opioid_counts.py` | Persistence needs per-fill dates; the extraction holds a first and a last date. Names the one small query that would fix it |
| 03 | `V03_fnd_counts.py` | The pre-diagnostic window needs visits dated against each person's own diagnosis, not a fixed reference year |
| 15 | `V15_sickle_trait_counts.py` | Needs short-read WGS and zygosity at rs334; counts the outcome side for free |
| 17 | `V17_prodromal_counts.py` | The wearable tables are unconfirmed and its exposure cells were removed; counts the diagnosis side |
| 23 | `V23_penetrance_counts.py` | LDLR needs a variant annotation table; TTR V122I alone is the cheaper study |

Each folder under `topics/` has a VERDICT.md. Read it before running anything: several topics survive only in a
reshaped form, and topics 21, 25 and 26 have had no novelty search at all.

### Still with no cell

Topics 18 (heat and PM2.5), 19 (local-ancestry CPIC audit), 20 (mitochondrial DNA) and 24 (NOTCH3 penetrance) have
no folder and no cell. 19, 20 and 24 all need Hail on Dataproc, which is the expensive environment, and 18 depends
on an environmental linkage that is not in the kit's data facts at all.

## How the code is tested

`python tests/run_offline_pm.py` runs every cell against a small synthetic cohort, which is where most of them stop
at their own gate. `python tests/run_offline_dense.py` runs them against a large, dense synthetic cohort so the
fitting code actually executes, and it checks that two planted treatment effects come back in the right direction
and roughly the right size. Both mock BigQuery: neither has ever touched the CDR.

Shared code: `pmcore.py` (concept sets, SQL and statistics), `designs.py` (the three design patterns and the
propensity-score weighting), `genocore.py` (genomic asset discovery and minimum detectable effects).

## Removed with the cleanup

The Fitbit and neurology study that was on `main` before this round (`F00`-`F02`, `T1`-`T5`, `fitneuro.py`,
`landmark.py`) came out at Jonathan's request on 2026-12-24. It never went through this filter and its own
feasibility cell never ran, so nothing here is known to be lost. Git history keeps it.

That leaves topic 17 with no code: its Fitbit half used those cells.
