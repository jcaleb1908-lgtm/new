# Run topic 34

One notebook cell. It checks everything first, analyses only if the gates pass, and releases only what the disclosure gate passes.

## Before the run

1. Read `PROTOCOL-34-2026-12-25.md` and `AMENDMENTS-34-2026-12-25.md`, and sign. The code cannot check a signature: `SIGNED` only prints a line.
2. Use topic34’s own workspace, where the exact `C_V9_R3_aou_biospecimen` and v9 CDR are linked. The runner resolves the latter from workspace resources; no other workspace CDR is assumed. Mount a workspace-owned bucket (or choose a private OUT_DIR).

## Terminal

The repository's history was rewritten on 2026-12-25, so do not pull into the old `~/repos/new`. Clone into a new folder:

```bash
git clone --branch main --single-branch https://github.com/jcaleb1908-lgtm/new.git ~/repos/new34
```

```bash
wb resource mount
```

Use a fresh notebook kernel and a clean checkout of the commit you signed.

## Notebook, first: gates only

Analyses nothing and needs no ledger. It shows whether the table, its dates and its statuses can be read.

```python
REPO = "/home/jupyter/repos/new34"; BUCKET = "YOUR_WORKSPACE_BUCKET"; GATES_ONLY = True
exec(open(f"{REPO}/topics/34-biospecimen-equity/code/run34.py").read())
```

## Notebook, after signing: the full run

```python
REPO = "/home/jupyter/repos/new34"; BUCKET = "YOUR_WORKSPACE_BUCKET"; GATES_ONLY = False; SIGNED = "yes"
# From V34's own tables, read inside the Workbench. Replace every None. Never commit, paste or send this cell once it is filled in.
PRIOR_RELEASE_LEDGER = {
    "reviewed": False,                 # True once every number below has been checked against the V34 tables
    "listed": None,                    # table 4, persons_with_a_record (one number: everyone in the inventory)
    # table 7, column cohort
    "cohort":               {"ms": None, "parkinson": None, "sle": None, "alzheimer": None, "pancreatic_ca": None},
    # table 7, column documented_available
    "documented_available": {"ms": None, "parkinson": None, "sle": None, "alzheimer": None, "pancreatic_ca": None},
    # table 7, column no_inventory_record
    "no_inventory_record":  {"ms": None, "parkinson": None, "sle": None, "alzheimer": None, "pancreatic_ca": None},
    # table 10, column people_with_specimen_before_diagnosis
    "before":               {"ms": None, "parkinson": None, "sle": None, "alzheimer": None, "pancreatic_ca": None},
    # table 10, column people_in_the_1_to_5_year_window
    "window":               {"ms": None, "parkinson": None, "sle": None, "alzheimer": None, "pancreatic_ca": None},
}
exec(open(f"{REPO}/topics/34-biospecimen-equity/code/run34.py").read())
```

Where V34 left a cell empty, enter `"not shown"`. If V34 was run more than once and a number differs, use the one that left the Workbench; if
both did, stop and ask before the run. An incomplete or inconsistent ledger stops the run before anything is read, and says which entry.
Leave `SIGNED` out if the protocol is not signed.

Every query is dry-run first and the run stops if one would scan more than 120 GiB
(`MAX_GIB`). A second run reuses the saved extraction.

Each start deletes this runner's previous `release/` and `INTERNAL_never_copy_out/`. To keep them, copy `new_runs/topic34/` elsewhere
**inside** the Workbench first.

## What comes back

| Last lines say | Meaning | Do |
|---|---|---|
| `RELEASE CANDIDATE, gate passed` | Tables and figures are in `new_runs/topic34/release/` | Read `ALL_TABLES.txt`, decide, send it back |
| `GATES ONLY` | The checks passed and nothing was analysed | Read it, then send `ALL_TABLES.txt` or go on to the full run |
| `STOPPED AT A GATE` | No result was released. The gate and reason are named | Send back `ALL_TABLES.txt`; change no threshold |
| `CASCADE ONLY` | Too few people for the primary contrast (G9) | Send back `ALL_TABLES.txt` |
| `FAILED` | A code error; its message is not printed because it can hold data | Send back `ALL_TABLES.txt` only, not the red traceback |

If G2 stops because a collection date could belong to two columns, its message gives the exact `DATE_MAP = {...}` line to add to
the cell. Choose from the data dictionary, never by trying both.

Before any export, compare table 4 with V34's tables 6, 9, 11 and 12 by eye: the code does not compare counts by sex, race or phenotype.

**Send back only `new_runs/topic34/release/ALL_TABLES.txt`** (and the two PNG files if you want them reviewed). Nothing with `INTERNAL`
in its name, no screenshots of exact tables, no logs.

## What offline testing can and cannot show

| Checked offline, on made-up data | Only the real run can show |
|---|---|
| The real SQL runs (in DuckDB, translated from BigQuery) and every gate stops when it should | The real column names and status words of the table |
| A no-difference world is called equivalent, a planted loss is called a departure at the right step, a small world is called inconclusive | Whether the real sample passes G9 |
| Aliquots and repeat tubes do not change any count | Whether the release records repeat collections |
| Planted leaks in tables, notes and figures are blocked | How much must be pooled in the real tables |
| Equivalence, standard errors and bootstrap agree with textbook formulas | BigQuery cost, permissions and speed |

Test it: `python topics/34-biospecimen-equity/code/test_synthetic.py` (about a minute; one test by name also works).
