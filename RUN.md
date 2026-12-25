# How to run what survived

P00, P00R (the workspace-resource probe), P01, P02 and all nineteen topic cells have run in the UTI workspace
(2026-12-24, CDR v9 `C2025Q4R6`). Every topic cleared P02's floor. Read **What the first real run decided** below
before anything else: four topics are settled, and six produced a result that a fault in the code made wrong, which
is now fixed and needs a second run.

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

`STAGE = "resources"` lists everything loaded in the workspace, not only the CDR, and is free. Run it again whenever a
dataset is added: the topic cells find their tables through that saved list.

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
| 1 | `P00_probe.py` | `probe` | About 50 GiB, roughly USD 0.30 | Which modalities this CDR holds, and the physical-measurement concept IDs |
| 2 | `P00R_resources.py` | `resources`, or with `probe` | Nothing. Table listings are free | Every dataset, table and folder loaded in the workspace, and which topic needs it |
| 3 | `P01_extract.py` | `extract` | The main data cost, one pass per table. Parts already saved are not queried again | The person-level table every topic reads from |
| 4 | `P02_counts.py` | `extract`, straight after P01 | Nothing. It reads step 3 | Each topic's population, exposed and event counts, with the kit's gate |
| 5 | `V34`, `V17`, `V23` | `topic` | One small dataset each. `V23` can be larger: the scan size is printed first | The three topics whose data sit outside the main extraction |
| 6 | one topic's own cell | `topic` | Nothing new, reads step 3 | That topic's own result, if its gate passes |

`STAGE = "counts"` runs steps 1 to 4 in one go.

**Between steps 1 and 3:** read table 4 of the P00 output and set `PM_SRC_RX` to the `src_id` pattern it shows,
in the notebook cell. P01 will not find blood pressure or waist circumference without it.

The cells in steps 5 and 6 are counting cells, not studies. Each prints the condition under which to abandon its topic and then
prints ABANDON or CONTINUE itself.

**Every surviving topic has a cell.** Set `STAGE = "topic"` and `TOPIC = "34"` (or any number in the tables below)
and the runner runs that one. Each cell prints its own feasibility gate first and fits nothing unless the gate
passes, so running one on a topic the counts have already killed costs a few seconds and prints a STOP. That is the
intended behaviour, not a failure: a fitted number below the gate is noise with a confidence interval around it.

## Reading P02's table 12

One row per topic: population, exposed, events, verdict. Read a row in this order.

1. **Population**: people with the condition or measurement at all. Under 100 stops the topic.
2. **Exposed**: under 21 stops it, and `<=20` here means the same thing.
3. **Events**: under 50 stops it (five for each of ten model terms). Under 100 is `thin`: a description, not a model.
4. **`feasible` is a floor, not a yes.** Events are counted in the whole population, not among the exposed. Before
   trusting a row, take events x exposed / population: if that is under about 50, the comparison is still thin.

| Topic | What to know before believing its row |
| --- | --- |
| 1, 9, 25 | "Exposed" and "events" are the same people, so only the size of that group matters |
| 21 | Events are dementia only; stroke is added in V21, so V21 will show more |
| 21, 26 | Population is anyone who ever took either drug. New users without the other drug are fewer; V21 and V26 apply that |
| 11 | Exposed ignores whether the biologic came before the event |
| 27 | Events are high blood pressure at enrolment; HbA1c is added in V27 |
| 29 | Events are first diabetes codes in everyone measured, not in the central-obesity group. Use step 4 |
| 10 | Vaccination is not in the row. A PHN code more than 90 days after zoster is an undercount |
| 3, 5 | Mostly a cohort size. For 3 there is no event column |

Two more traps. An event is the first code after the start date, so an old illness coded late counts as new. And a very
large row means common codes, not a good question: novelty is judged in the topic's VERDICT.md. Topics 17, 18, 23, 34,
36 and 37 are not in this table: their own cells print the decision, and in RUTI that decision was ABANDON for want of local ancestry. They are parked for the workspace that has it.

## What the first real run decided (2026-12-24)

All nineteen cells ran end to end against CDR v9 in the UTI workspace, and every topic in P02's table 12 cleared the
floor, so nothing was abandoned for want of people. What the run settled, and what it exposed, is this.

**Decided by the data, and final:**

- **18 is removed** (2026-12-24): the CHEL area tables hold one row per hex area per release and the location
  history has 94 distinct dates, where a trigger study needs a value per day. No workspace fixes that, so it is in
  TOPICS.md's ruled-out table with the rest.
- **36 and 37 are parked, not dropped.** Both printed ABANDON here because RUTI has no local-ancestry asset, which
  is the cell doing its job for RUTI and says nothing about a workspace where that data is loaded. Their cells and
  folders are in the repo and they belong with the other parked topics below.
- **17** Parkinson's is thin (between 50 and 99 usable wearable records before the first code); dementia with
  Alzheimer's included clears the floor and is worth a protocol. Fitbit carries it, HealthKit alone does not.
- **34** a null result: roughly four in five of each disease cohort have a documented plasma or serum specimen, and
  the people who do look like the cohort they came from (largest shift about one percentage point). What is left to
  report is the cascade (table 7) and the pre-diagnostic specimens (table 10), which are real and sizeable.

**Changed by a fault the real data exposed, and now fixed in the code:**

- **27** every person without a blood pressure or an HbA1c counted as *controlled*, because a comparison against a
  missing value is False. Table 3 excluded nobody, which is the tell, and the prevalence ratio came back at 1.00.
  Unmeasured people now leave the analysis, so the topic is undecided until it is run again.
- **21 and 26** the prevalence ratio and the hazard ratio pointed opposite ways in both. Follow-up is what does
  that: in 26 the DPP-4 arm is watched for about twice as long as the SGLT2 arm, so counting people instead of
  person-time turns a higher rate into a lower proportion. The cells now also report an incidence-rate ratio with
  log person-time as an offset (table 5b), and the index year is in the models, since the newer class is started
  later. Read 5b and 6, not 5.
- **29** against "everyone else measured" normal-weight central obesity looked protective, because everyone else is
  mostly people who are obese by BMI. The three-group table said the opposite. The primary contrast is now inside
  normal BMI only (table 4b).
- **23** the carrier-by-person part failed: `cb_variant_to_person` is populated (1.6 billion rows), but its person
  list is a RECORD holding `list`/`element`, not a plain array, so the query was malformed and tables 5 and 6 came
  back empty. Fixed. The annotation side worked: both named variants were confirmed by rs number and protein
  change, and the pathogenic-carrier counts are in the thousands for TTR and around a thousand for LDLR.
- **02** the step labelled "no opioid record in the 180 days before the operation" kept the people who had one. The
  extraction holds first and last dates only, so what the dates can carry is "no opioid record at all before the
  operation", and that is what it now says. The procedure set also matched femur and tibia osteotomies and
  cholangiography without a cholecystectomy; it is narrower now, and the hip and shoulder replacement codes it
  claimed to cover are in it.
- Rare covariate levels (gender-identity categories with a handful of people) separated perfectly and made every
  arm comparison report `not_estimable`, through M12's rule that one diverged term condemns the whole fit. Levels
  under fifty people are now pooled into one named level, so the exposure stays estimable and the pooling is
  visible in the coefficient sheet.

**Still true and worth saying out loud:** `feasible` in P02 is a floor, not a verdict; novelty has not been searched
for 21, 25 or 26; the propensity weights are computed and their balance printed, but the outcome models are not
weighted; and in 21 `hx_dm` is still imbalanced after weighting.

**Run again:** nothing. The third run (27, 29, 21, 26, 11) closed the last of it - every fit is `estimated`, and
topic 26's apparent harm turned out to be calendar time. What remains is per topic and is in its own verdict file.

## What the third run settled (2026-12-24, five topics)

| Topic | Result |
| --- | --- |
| **26 SGLT2 vs DPP-4** | **Resolved to a null.** PR 0.973, IRR 0.999, HR 0.973, and the well-observed subset agrees (PR 0.966, IRR 1.000). The HR of 1.197 was the missing index year, not harm |
| **21 GLP-1 vs SGLT2** | All three `estimated` and agreeing: PR 0.834, IRR 0.869, HR 0.865 |
| **29 central obesity** | Table 4b `estimated`: PR 1.186 (1.122-1.253). The estimate did not move when the thin level was pooled, which is what should happen |
| **11 derm biologics** | Unchanged null, and table 6 now says why it is empty: `not_fitted:LinAlgError Singular matrix` |
| **27 discrimination** | Unchanged: PR 1.008 (0.991-1.025) on 91,625 |

Nothing in that run is `not_estimable`, and no count of 1 to 20 appears in any of its tables.

## What the second run settled (2026-12-24, after the fixes)

All nineteen cells ran again on the fixed code and **not one part failed**: topics 23 and 34, which had each lost
a part in the first run, came back whole.

| Topic | Where it stands now |
| --- | --- |
| **23 TTR / FH recognition** | **The lead.** 3,941 V142I carriers, 2,572 with EHR; 315 with heart failure, of whom 44 have an amyloidosis code; 62 carriers with amyloidosis in all. FH: 1,665 carriers, 331 with cardiovascular disease, 90 with an FH code. No Hail, one query away from a manuscript |
| **27 discrimination** | A real null: PR 1.008 (0.991-1.025) on 91,625. The first run's null was an artefact; this one is the finding |
| **29 central obesity** | Reversed by table 4b: PR 1.186 (1.122-1.253) within normal BMI. 3.9% / 7.3% / 9.4% across the three body-shape groups |
| **21 GLP-1 vs SGLT2** | All three measures agree now: PR 0.833, IRR 0.869, HR 0.827. Still flagged not estimable by one thin gender-identity level, now fixed |
| **26 SGLT2 vs DPP-4** | Still contradictory: IRR 1.000 against HR 1.197. Two of my own faults found and fixed (the Cox omitted the index year; the sensitivity analysis used a third model). Not for writing up until it is run again |
| **11 derm biologics** | A clean null: PR 0.915, IRR 0.904, on 10,898 new users and 1,570 events. Its table 6 vanished silently; a failed Cox now reports itself |
| **02 post-operative opioids** | Filter fixed: 38,853 operations, 11,738 opioid-naive, 6,355 with a record 90 days or more later. Persistence needs one small per-fill query |
| **34 biospecimen** | Null confirmed, and table 4 now counts people per specimen kind instead of inventory rows |
| 01, 03, 05, 09, 10, 15, 17 | Unchanged from the first run, which is the point: the fixes touched only what was wrong |

**What the fixes were, this round.** Pooling a rare covariate level by size was not enough: a level can clear 50
people and still separate, because what breaks a dummy is the smaller of its two outcome cells. `design()` now
pools on the outcome, and a pooled level that is still thin joins the reference level rather than carrying a dummy
of its own. A Cox model whose robust standard errors come back non-finite falls back to model-based standard
errors and says so, instead of being condemned as divergent. Table 6 adjusts for the same covariates as tables 5
and 5b. A Cox fit that raises prints a table saying so. `P02`'s shared denominators are rounded to the nearest
hundred, because suppressing them printed `<=20` for a column covering nearly everybody - the opposite of the
truth. `pr_table`'s divergence column is renamed `divergent_count`, since it holds a count where the fit functions
put names.

## Where each project lives

RUTI was the screen, not the study. Every idea below was taken as far as this workspace can take it; what each one
carries into its own workspace is listed here. The cell is the frame to build on, the verdict file is the running
record, and the run folders hold the masked tables the counts came from.

Everything is under `<bucket>/new_runs/` in the Workbench, and the shared extraction every topic reads is
`<bucket>/new_runs/shared/state` (participant-level, `_INTERNAL`, never copied out). Every cell needs
`aou_core.py`, `pmcore.py` and `extract.py`; the arm-comparison cells also need `designs.py`; the genomics cells
also need `genocore.py` and `wbres.py`.

### Passed the screen - ready for their own workspace

| Topic | Cell | Folder | Masked tables from here |
| --- | --- | --- | --- |
| 23 TTR / FH recognition | `V23_penetrance_counts.py` | `topics/23-ttr-fh-penetrance/` | `topic23/`, `topic23_r2/` |
| 27 discrimination and control | `V27_discrimination.py` | `topics/27-discrimination-control/` | `topic27/`, `topic27_r2/`, `topic27_r3/` |
| 29 normal-weight central obesity | `V29_central_obesity.py` | `topics/29-normal-weight-central-obesity/` | `topic29/`, `topic29_r2/`, `topic29_r3/` |
| 21 GLP-1 vs SGLT2 | `V21_glp1_vs_sglt2.py` | `topics/21-glp1-vs-sglt2-target-trial/` | `topic21/`, `topic21_r2/`, `topic21_r3/` |
| 26 SGLT2 vs DPP-4 | `V26_sglt2_vs_dpp4.py` | `topics/26-sglt2-vs-dpp4-target-trial/` | `topic26/`, `topic26_r2/`, `topic26_r3/` |
| 11 derm biologics and neuropathy | `V11_derm_neuropathy.py` | `topics/11-psoriasis-neuropathy/` (+ `VERDICT-models.md`) | `topic11/`, `topic11_r2/`, `topic11_r3/` |
| 34 biospecimen representation | `V34_biospecimen.py` | `topics/34-biospecimen-equity/` (+ two model files) | `topic34/`, `topic34_r2/` |
| 01 cholecystectomy pathways | `V01_cholecystectomy.py` | `topics/01-cholecystectomy-pathways/` | `topic01/`, `topic01_r2/` |
| 03 functional neurological disorder | `V03_fnd_counts.py` | `topics/03-fnd-diagnostic-odyssey/` | `topic03/`, `topic03_r2/` |
| 05 multiple sclerosis | `V05_ms_cardiometabolic.py` | `topics/05-ms-cardiometabolic/` | `topic05/`, `topic05_r2/` |
| 09 FIB-4 care gap | `V09_fib4_gap.py` | `topics/09-fib4-fibrosis/` (+ `VERDICT-models.md`) | `topic09/`, `topic09_r2/` |
| 10 zoster and PHN | `V10_zoster_phn.py` | `topics/10-zoster-phn/` (+ `VERDICT-models.md`) | `topic10/`, `topic10_r2/` |
| 25 IBD diagnostic delay | `V25_ibd_delay.py` | `topics/25-ibd-diagnostic-delay/` | `topic25/`, `topic25_r2/` |
| 17 prodromal wearables | `V17_prodromal_counts.py` | `topics/17-prodromal-digital/` | `topic17/`, `topic17_r2/` |
| 02 post-operative opioids | `V02_postop_opioid_counts.py` | `topics/02-persistent-postop-opioid/` | `topic02/`, `topic02_r2/` |

### Parked - the screen says yes, this workspace cannot run them

| Topic | Cell | Folder | What its own workspace must have |
| --- | --- | --- | --- |
| 15 sickle cell trait | `V15_sickle_trait_counts.py` | `topics/15-sickle-cell-trait/` | Zygosity at rs334: the annotation table counts carriers, it does not say who is homozygous |
| 36 APOE ε4 × local ancestry | `V36_apoe_counts.py` | `topics/36-apoe-local-ancestry/` | The local-ancestry call per haplotype, phased with rs429358 and rs7412 |
| 37 SLC16A11 \| PNPLA3 | `V37_slc16a11_counts.py` | `topics/37-slc16a11-pnpla3/` | The v9 local-ancestry release attached to the workspace. Phase is solved: `code/flare37.py` reads the FLARE VCFs, which carry phased GT and per-haplotype ancestry in the same record |
| 19 CPIC mismatch audit | none yet | `topics/19-cpic-local-ancestry/` | Star alleles (CYP2D6 needs copy number) and local ancestry |
| 20 mtDNA and microvascular disease | none yet | `topics/20-mtdna-microvascular/` | An mtDNA or heteroplasmy table; heteroplasmy itself needs Hail |
| 24 NOTCH3 (CADASIL) | `V24_notch3_counts.py` | `topics/24-notch3-cadasil/` | Nothing new to load: the same two tables topic 23 reads |

Shared across all of them: `RUN_PM_IN_WORKBENCH.py` (the only cell pasted into a notebook), `P00_probe.py`,
`P00R_resources.py`, `P00C_capability.py`, `P00G_parked_gate.py`, `P01_extract.py`, `P02_counts.py`, and the masked
tables in `resources/`, `extract/` and `extract_r2/`.

### One cell starts every parked topic

In the workspace that was supposed to have a parked topic's data, the first and only thing to paste is the gate.
It checks, and then it acts:

```python
REPO = "/home/jupyter/repos/new"; BUCKET = "<that workspace's own bucket>"; MAX_GIB = 300
STAGE = "parked"; TOPIC = "36"; NOTEBOOK = "parked36"
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

| It prints | What it means | What happens |
| --- | --- | --- |
| `GO` | every asset that topic needs is loaded here | it runs the topic's own cell next, in the same pass |
| `INDEX` | part of it is here, or a loaded name is close to what is missing | nothing is run; tables 2-4 are the index of what this workspace does hold, for a person to read |
| `DROPPED` | none of it is here and no name comes close | the topic is written off: a dated block goes into its `VERDICT.md` with the evidence, and the commit command is printed |
| `INCONCLUSIVE` | the probe listed nothing at all | nothing is decided. Mount the bucket and run `STAGE = "resources"` first |

It queries nothing, so it costs nothing, and it deletes nothing - a drop is a paragraph in a file that `git diff`
can show. What each topic needs lives in `topicmap.py`, which the runner, `P00C_capability.py` and the gate all
read, so they cannot disagree.

## The genomics workspace, after RUTI

Four topics are **parked, not dropped**: they need data this workspace does not hold, and each has a folder under
`topics/` saying what it needs and what to check first. In a workspace with genomic data loaded, start here:

```python
REPO = "/home/jupyter/repos/new"; BUCKET = "<that workspace's own bucket>"
STAGE = "capability"; NOTEBOOK = "capability"
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

That stage is free: it lists every resource the workspace holds (`P00R_resources.py`), then `P00C_capability.py`
matches what is loaded against what each topic needs and prints one row per topic - runnable here, blocked on a
named asset, or data-is-here-but-the-exposure-needs-more-than-BigQuery. It is the cell that would have prevented
2026-12-24, when four topics were written off as impossible in a workspace that had their data loaded all along.

| Topic | What it is waiting for |
| --- | --- |
| 15 sickle cell trait | Zygosity at rs334 - the annotation table counts carriers, it does not say who is homozygous. Outcome side already counted and large |
| 19 CPIC mismatch by local ancestry | Star alleles (CYP2D6 needs copy number) **and** local ancestry. No cell yet |
| 20 mtDNA and microvascular disease | An mtDNA or heteroplasmy table; heteroplasmy itself needs Hail. No cell yet |
| 24 NOTCH3 (CADASIL) penetrance | Nothing new to load: it needs V23's fixed carrier query to come back, then curated cysteine-altering EGFr-domain variants |
| 36 APOE ε4 × local ancestry | The local-ancestry call per haplotype, phased with rs429358 and rs7412. `V36_apoe_counts.py` prints the coverage and the smallest detectable difference before anything is fitted |
| 37 SLC16A11 conditional on PNPLA3 | The same local-ancestry asset. Phase no longer blocks it: the FLARE VCFs carry phased GT with the per-haplotype ancestry call, so `V37_slc16a11_counts.py` now counts the liver cases, calls the haplotype and reads the ancestry of the risk haplotype itself |

Each of the six has a folder under `topics/`, and four of them (15, 23's sibling 24 aside, 36, 37) already have a
counting cell written. Run `STAGE = "capability"` first in each workspace: it says which of them that workspace can
actually answer before any query is paid for.

## Stage 2, what a standalone run costs

`aou_core.q` prints the dry-run scan size before every query, so each cell reports its own bill before it spends
anything. Restricting a query to one topic's concept IDs filters rows but need not shrink the scan: BigQuery
charges for the columns a query reads. The saving comes from the tables a topic never touches, and `measurement`
is the expensive one.

| Needs beyond the person and visit tables | Topics | CDR tables its extraction scans |
| --- | --- | --- |
| Diagnoses only (17 adds the daily wearable tables) | 3, 5, 15, 17, 25 | condition_occurrence, observation, procedure_occurrence |
| Diagnoses and one procedure set | 1 | the three above, and nothing more |
| Diagnoses and a drug class | 10, 11, 21, 26 | the three above, plus drug_exposure and concept_ancestor |
| Procedures and a drug class | 2 | procedure_occurrence, drug_exposure, concept_ancestor |
| Laboratory values | 9 (three labs), 23 (one lab) | the diagnosis tables, plus measurement |
| Physical measurements | 27, 29 | the diagnosis tables, plus measurement |
| A dataset outside the CDR | 18, 23, 34, 36, 37 | the diagnosis tables, plus that one dataset |

A diagnosis fetch is three tables, not one, because a condition code can sit in any of them. Topics 9, 23,
27 and 29 are the dearest standalone runs.

## What survived, and what each one still needs

### The three go-or-no-go cells

| Topic | Cell | What it decides |
| --- | --- | --- |
| 34 | `V34_biospecimen.py` | Whether demographic representation holds from an EHR disease cohort to the subset with usable plasma. If Stage C is roughly Stage A, this is an operations check, not a study, and it dies |

Topic 34 was the lead and has reported: a null, with the pre-diagnostic specimens as what is left to write.
Topics 36 and 37, the other two go-or-no-go cells, answered for RUTI only: no local-ancestry asset here, so both printed ABANDON. They are parked for their own workspace, where that data is loaded. 37's cell reads that release as files, through its tabix index, so for 37 alone a files-only listing is GO and not INDEX (`topicmap.READS_FILES`).

### The full analyses

| Topic | Cell | Design | What it fits |
| --- | --- | --- | --- |
| 21 | `V21_glp1_vs_sglt2.py` | New-user active comparator | GLP-1 against SGLT2 for incident dementia or stroke, covariate-adjusted, as a prevalence ratio (table 5), an incidence-rate ratio per person-year (5b) and a hazard ratio (6). Read 5b and 6: the arms are followed for different lengths of time. Propensity weights are computed and their balance printed, but the outcome models do not use them yet |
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
| 17 | `V17_prodromal_counts.py` | Days of Fitbit and HealthKit data in the years before a first Parkinson's or dementia code |
| 23 | `V23_penetrance_counts.py` | Carriers of pathogenic TTR, LDLR and APOB variants, and their diagnoses if the CDR links variants to people |

Each folder under `topics/` has a VERDICT.md. Read it before running anything: several topics survive only in a
reshaped form, and topics 21, 25 and 26 have had no novelty search at all.

### Still with no cell

Topics 19 (local-ancestry CPIC audit), 20 (mitochondrial DNA) and 24 (NOTCH3 penetrance) have no folder and no cell.
All three were set aside as needing Hail on Dataproc, the expensive environment. If V23 finds that the CDR links
variants to people, 24 can be counted the same way.

## How the code is tested

Three suites, all with BigQuery and the workspace's resource list mocked (`tests/fake_wb.py`). None has ever touched the
CDR. `tests/bqcheck.py` rejects a query BigQuery would refuse (parameter types, request size, syntax) and fails a suite
when a printed table holds a count of 1 to 20.

- `python tests/run_offline_pm.py` - every cell against a small synthetic cohort, which is where most of them stop
  at their own gate. That stop is the behaviour being tested.
- `python tests/run_offline_dense.py` - 120,000 synthetic people with rates high enough that the gates open, so the
  fitting code actually runs. It checks that two planted treatment effects come back in the right direction and
  roughly the right size.
- `python tests/run_offline_standalone.py` - no saved state at all, which is stage 2: each cell resolves its own
  concepts and fetches its own tables. It also runs P00, P00R, P01 and P02 in order, then P01 again. It records every query each cell issued and fails if a cell touches the
  measurement table without needing it.

Shared code: `pmcore.py` (concept sets, SQL and statistics), `extract.py` (per-topic extraction), `designs.py`
(the three design patterns and the propensity-score weighting), `genocore.py` (genomic asset discovery and
minimum detectable effects), `wbres.py` (what is loaded in the workspace).

## Removed with the cleanup

The Fitbit and neurology study that was on `main` before this round (`F00`-`F02`, `T1`-`T5`, `fitneuro.py`,
`landmark.py`) came out at Jonathan's request on 2026-12-24. It never went through this filter and its own
feasibility cell never ran, so nothing here is known to be lost. Git history keeps it.

Topic 17 used those cells; `V17_prodromal_counts.py` now does its own count.
