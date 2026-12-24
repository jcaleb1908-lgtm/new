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

**Between steps 1 and 2:** read table 4 of the P00 output and put the `src_id` pattern it shows into `PM_SRC_RX` at
the top of the runner. P01 will not find blood pressure or waist circumference without it.

Cells 4, 5 and 6 are counting cells, not studies. Each prints the condition under which to abandon its topic and then
prints ABANDON or CONTINUE itself. No modelling code exists downstream of them, on purpose: a model built before the
counts exist is built on a guess.

## What survived, and what each one still needs

### Ready to run, with a cell written

| Topic | Question | What the cell decides |
| --- | --- | --- |
| 34 | Does demographic representation hold from an EHR disease cohort to the subset with usable plasma or serum? | Whether Stage C is roughly Stage A. If it is, this is an operations check, not a study, and it dies |
| 36 | Does APOE e4's effect on cognition differ by local ancestry at the locus? | Whether enough e4 carriers have both a cognitive score and local ancestry, and the smallest difference that group could detect |
| 37 | Does SLC16A11 contribute to liver disease after conditioning on PNPLA3? | Liver-disease case counts, haplotype frequency and ancestry coverage |

Topic 34 is the lead. It needs almost no BigQuery, no prior All of Us audit was found, and the pre-diagnostic window
(topic 23's second aim) rides along with it.

### Counts come free in step 3, no cell written yet

9 silent fibrosis by FIB-4 · 10 zoster antiviral timing and PHN · 11 psoriasis or hidradenitis and incident
neuropathy · 15 sickle cell trait and cognition · 17 prodromal Parkinson's and Alzheimer's (no code left) · 21 GLP-1 vs SGLT2
target trial · 23 genotype-first TTR, LDLR, APOB penetrance · 25 IBD diagnostic delay · 26 SGLT2 vs DPP-4 target
trial · 27 discrimination and uncontrolled hypertension or diabetes · 29 normal-weight central obesity

Each folder has a VERDICT.md. Read it before building anything: several survive only in a reshaped form, and topics
21, 25 and 26 have had no novelty search at all.

### Parked, viable but not scheduled

1 cholecystectomy pathways · 2 persistent post-operative opioid use · 3 FND diagnostic odyssey · 5 MS and incident
cardiovascular disease · 18 heat and PM2.5 as ED-visit triggers · 19 local-ancestry CPIC audit · 20 mtDNA and
microvascular disease · 24 NOTCH3 penetrance

Topics 19, 20 and 24 all need Hail on Dataproc, which is the expensive route.

## Removed with the cleanup

The Fitbit and neurology study that was on `main` before this round (`F00`-`F02`, `T1`-`T5`, `fitneuro.py`,
`landmark.py`) came out at Jonathan's request on 2026-12-24. It never went through this filter and its own
feasibility cell never ran, so nothing here is known to be lost. Git history keeps it.

That leaves topic 17 with no code: its Fitbit half used those cells.
