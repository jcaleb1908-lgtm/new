# Repo guide: All of Us multi-topic studies (Dec 2026)

One repo, one folder per topic under `topics/`. Each topic goes from idea to ready-to-run Workbench code in the same
order: idea → literature → feasibility → protocol → code → masked outputs. Owner: Jonathan Barreto-Nieves.
Shared rules come from the kit repo `jcaleb1908-lgtm/8-AllOfUs`. The root `aou_core.py` is the kit core, already in
this repo with the Fitbit work (commit `e241cfd`); topics reuse it rather than adding a second copy. The topic index is
`TOPICS.md`. The root `README.md` documents the Fitbit x neurology work that was here first.

## Shared setup (all topics)

| Item | Value | Status |
|---|---|---|
| Workspace | the UTI (5-RUTI-RCC) Researcher Workbench 2.0 workspace, reused for speed | Jonathan to add each topic to the workspace description (Policies). Kit rule is one workspace per project: this reuse is a recorded deviation (2026-12-24) |
| CDR | Controlled Tier v9 `C2025Q4R6`, data cutoff 2025-01-01 | as used by 5-RUTI-RCC; each run prints and checks it |
| CDR reference | `wb-silky-artichoke-2408.C2025Q4R6` | from 5-RUTI-RCC; confirm with `wb resource list` / `wb resolve` |
| Bucket | `ruti_runs`, each topic in its own folder `new_runs/<topic>/` | the UTI run folders are never read or written |
| Repo in the Workbench | clone into `~/repos/new` (terminal: `git clone`), or add as a Git resource | — |
| Credits | about USD 42 of initial credit, ending 2026-12-24 (Jonathan, 2026-12-23) | check the exact time on the Workbench profile page |

**Shared participant pool.** Every topic queries the full CDR v9 directly with BigQuery; nothing has to be "loaded"
first. The saved UTI state covers only people with UTI or kidney-cancer codes and is not reused here. To save credit,
each topic pulls only its own concept sets, aggregates in SQL before pulling rows, and keeps a `max_gib` scan guard.
Approximate cost (8-AllOfUs `WORKBENCH-2.0-GUIDE.md` §8, list prices Oct 2026): BigQuery about USD 6.25 per TiB scanned
(a full GDM-size run was about 100 GiB, about USD 0.60); a standard JupyterLab app about USD 0.15–0.25 per hour.
Genomics (Hail on Dataproc) costs far more and is out of scope for the Dec 24 run unless a topic needs it and says so.

## Rules (from 8-AllOfUs; they hold for every topic)

- **This repo is public.** Code, documents and synthetic tests only. No participant-level data, no Workbench output
  except masked aggregate tables, no counts 1–20 (direct or derivable), no bucket contents. Clear notebook outputs before
  any commit.
- No typed concept IDs as truth: code sets are source codes or named roots with an expected-name check, resolved inside
  the CDR at run time (M1–M2). IDs in `ai_inputs/` drafts are unverified.
- Every table leaves through `aou_core.show()` / `suppress()` (counts 1–20 shown as `<=20`, complementary cells hidden).
- Keep decedents; non-response is a level; race/ethnicity from a printed crosswalk with Hispanic origin separate;
  exposure fixed by time zero; follow-up ends at last EHR activity, death or the CDR cutoff (MISTAKES-REGISTER).
- Outcomes over ~10 % → prevalence ratios (modified Poisson), not odds ratios. Time-to-event outcomes → Cox.
- Literature claims need a confirmed PMID or DOI. Drafts from ChatGPT, Gemini or Perplexity go in `ai_inputs/` and
  are checked before they move into a topic's documents.
- All of Us must be notified at least 2 weeks before any publication or presentation.

## Topic folder layout (`topics/_TEMPLATE/`)

```
topics/<NN>-<short-name>/
  README.md          status, decisions (date, who), open items
  01_IDEA.md         question, why it matters, scope (widened or narrowed to fit All of Us)
  02_LITERATURE.md   recent supporting literature, each with PMID/DOI, and the gap
  03_FEASIBILITY.md  data needed vs what CDR v9 has, expected N and events [estimate], limitations (AL#), go / narrow / drop
  04_PROTOCOL.md     short target-trial / design table, DAG, analysis plan with labels
  outputs/           masked ALL_TABLES.txt from the Workbench only
  ai_inputs/         raw drafts from ChatGPT / Gemini / Perplexity (unverified)
```

Analysis cells live at the repo root, so one notebook cell can paste any of them: `P00_probe.py`,
`P00R_resources.py`, `P00C_capability.py`, `P01_extract.py` and `P02_counts.py` are shared by every candidate topic,
and `V<topic>_<name>.py` is one topic's analysis. `pmcore.py` holds their shared definitions, SQL and model helpers.

**Opening a workspace that is not RUTI starts with one free cell:** `STAGE = "capability"` runs `P00R_resources.py`,
which lists every dataset, table and bucket folder the workspace can see, then `P00C_capability.py`, which matches
that list against what each topic needs and prints runnable, blocked-on-a-named-asset, or data-is-here-but-the-
exposure-needs-more-than-BigQuery. Neither queries the CDR, so neither costs anything.

**Opening the workspace a parked topic was waiting for starts with one cell that also decides:** `STAGE = "parked"`
with that topic's number runs `P00R_resources.py` and then `P00G_parked_gate.py`, which prints GO and runs the
topic's own cell in the same pass, INDEX and prints what this workspace holds instead, DROPPED and writes a dated
block into that topic's `VERDICT.md`, or INCONCLUSIVE when the probe listed nothing at all. It queries nothing and
deletes nothing. `topicmap.py` holds what each topic needs and which cell it is, and the runner, `P00C` and `P00G`
all read it, so they cannot disagree about a topic.

## Other files

- `CELLS-TO-PASTE.md`: one ready notebook cell per job, with what each setting does, which stage a topic needs, and
  what to do when a run stops. The answer to "which cell do I run" lives there, not in a chat log.
- `WORKSPACE-LESSONS.md`: what a night of running these cells in a real workspace taught, in hours and in dollars -
  where a genomics release actually keeps its data, why four probe runs said it was missing, what a CDR v9 workspace
  holds that the topic list did not expect, loaded vs readable, the two error messages and what they mean, and the
  cost of a counting stage. Read it before opening a new workspace.
- `reference/`: curated reference data a cell reads instead of hard-coding, each file carrying its own provenance
  in comment lines. `NOTCH3_EGFr.tsv` holds the 34 EGF-like repeat boundaries from UniProtKB Q9UM47, which topic
  24's exposure definition rests on. `AOU_V9_LOCAL_ANCESTRY.md` records what the v9 local-ancestry release says
  about itself: the nine-rung path, the admixed subset of 329,756, the five ancestry codes in VCF order, and the
  tabix index that keeps topic 36 off a cluster.
- `JOURNALS.md`: journals that publish All of Us research, with open-access status, fees and scope.
- `AI-PROMPTS.md`: what to ask ChatGPT, Gemini and Perplexity for each topic.
- `topicmap.py`: one table of which cell each topic is, what each needs loaded, which are parked, and the
  looser words that catch an asset loaded under a name nobody guessed.
- `aou_core.py`: the 8-AllOfUs kit's shared helpers. Everything here imports it.
- `tests/run_offline_pm.py`: runs every analysis cell against synthetic data, with BigQuery mocked.

## Start here

`RUN.md` says what survived the feasibility read, the order to run it in, and what each cell decides.
