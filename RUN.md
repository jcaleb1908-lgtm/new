# How to run what survived

Nothing here has touched the CDR. Every number below is an estimate from a model or from the kit's data facts, not
a count. The run is what turns that into fact.

## The two stages

**Stage 1, screen everything in one workspace.** Run P00, P01 and P02 once in the UTI workspace, then run each
topic cell there. P01's extraction covers every topic, so each cell finds what it needs already saved and queries
nothing more. This is where a topic lives or dies.

**Stage 2, move each survivor to its own workspace.** Every topic cell is standalone: in a workspace with no prior
run it fetches what that topic needs and nothing else, so P01 never runs again. Nothing to edit, and no dependency
on stage 1 — the same cell does both jobs.

What makes that work is `extract.py`. Each cell declares a `NEEDS` dict (which diagnosis families, drug classes,
procedures and labs, and whether it wants the physical measurements, the surveys or the visit table) and calls
`ensure()`, which reuses saved state where it covers the request and queries only the gap. Its first table prints
what was reused, what was fetched, and which CDR tables that fetch scanned.

## Setting up either workspace

In the app's terminal:

```
git clone https://github.com/jcaleb1908-lgtm/new.git ~/repos/new || git -C ~/repos/new pull
ls ~/workspace/*/
```

The second command lists this workspace's mounted resources; the bucket among them is what `BUCKET` has to be.

Then, in a notebook cell, set what this workspace needs and run the file. The file itself never needs editing:
anything set in the cell wins over its defaults.

```python
REPO = "/home/jupyter/repos/new"
BUCKET = "<this workspace's bucket>"
STAGE = "probe"
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

Later stages are the same lines with `STAGE` changed, plus `PM_SRC_RX` once P00 has printed it and `TOPIC` for a
single topic.

## Running the topic notebooks side by side

Safe, once the extraction has run. Not before: with no shared extraction, every notebook would do its own, which
is the paid step eighteen times over, and several of them writing the same state file at once would leave a mix of
two topics' data with nothing to show it had happened.

So: run the probe and the extraction alone, in one notebook, and only then open the topic notebooks. After that
each one queries nothing.

Give every topic notebook its own `NOTEBOOK` name. The run folder then splits in two ways: state lives once in
`new_runs/shared`, and each notebook writes its tables into `new_runs/<NOTEBOOK>`. Without it they append to the
same `ALL_TABLES.txt` and rewrite the same table registry, and they lose each other's output.

## Stage 1, in order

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

**Every surviving topic has a cell.** Set `STAGE = "topic"` and `TOPIC = "34"` (or any number in the tables below)
and the runner runs that one. Each cell prints its own feasibility gate first and fits nothing unless the gate
passes, so running one on a topic the counts have already killed costs a few seconds and prints a STOP. That is the
intended behaviour, not a failure: a fitted number below the gate is noise with a confidence interval around it.

## Stage 2, what a standalone run costs

`aou_core.q` prints the dry-run scan size before every query, so each cell reports its own bill before it spends
anything. Restricting a query to one topic's concept IDs filters rows but need not shrink the scan: BigQuery
charges for the columns a query reads. The saving comes from the tables a topic never touches, and `measurement`
is the expensive one.

| Needs beyond the person and visit tables | Topics | CDR tables its extraction scans |
| --- | --- | --- |
| Diagnoses only | 3, 5, 15, 17, 25 | condition_occurrence, observation, procedure_occurrence |
| Diagnoses and one procedure set | 1 | the three above, and nothing more |
| Diagnoses and a drug class | 10, 11, 21, 26 | the three above, plus drug_exposure and concept_ancestor |
| Procedures and a drug class | 2 | procedure_occurrence, drug_exposure, concept_ancestor |
| Laboratory values | 9 (three labs), 23 (one lab) | the diagnosis tables, plus measurement |
| Physical measurements | 27, 29 | the diagnosis tables, plus measurement |
| Table discovery only | 34, 36, 37 | mostly INFORMATION_SCHEMA, which scans nothing |

A diagnosis fetch is three tables, not one, because a condition code can sit in any of them. Topics 34, 36 and 37
are the cheapest standalone runs on the list, and topics 9, 23, 27 and 29 the dearest.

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

Three suites, all with BigQuery mocked. None has ever touched the CDR.

- `python tests/run_offline_pm.py` - every cell against a small synthetic cohort, which is where most of them stop
  at their own gate. That stop is the behaviour being tested.
- `python tests/run_offline_dense.py` - 120,000 synthetic people with rates high enough that the gates open, so the
  fitting code actually runs. It checks that two planted treatment effects come back in the right direction and
  roughly the right size.
- `python tests/run_offline_standalone.py` - no saved state at all, which is stage 2: each cell resolves its own
  concepts and fetches its own tables. It records every query each cell issued and fails if a cell touches the
  measurement table without needing it.

Shared code: `pmcore.py` (concept sets, SQL and statistics), `extract.py` (per-topic extraction), `designs.py`
(the three design patterns and the propensity-score weighting), `genocore.py` (genomic asset discovery and
minimum detectable effects).

## Removed with the cleanup

The Fitbit and neurology study that was on `main` before this round (`F00`-`F02`, `T1`-`T5`, `fitneuro.py`,
`landmark.py`) came out at Jonathan's request on 2026-12-24. It never went through this filter and its own
feasibility cell never ran, so nothing here is known to be lost. Git history keeps it.

That leaves topic 17 with no code: its Fitbit half used those cells.
