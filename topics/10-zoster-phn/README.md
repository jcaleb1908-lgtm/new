# Topic 10: recorded antiviral treatment near a first zoster code

**Status:** protocol frozen, code tested on invented data, **not run**. Waiting for Jonathan's approval and run.

| File | What it is |
|---|---|
| `PROTOCOL.md` | question, cohort, outcome, analysis, gates; read before approving |
| `VERDICT.md` | the decision and its history |
| `literature/` | `EXPECTED_RESULTS.md` (directions), `NOVELTY.md` (closest papers) |
| `TABLE-SHELLS.md` | empty tables and figures |
| `code/RUN_Z10.py` | the one entry point: `plan`, `run`, `release` |
| `code/z10_config.py`, `z10_core.py` | every definition; what is done with them |
| `code/test_synthetic.py`, `synthetic_cdr.py` | the tests and their invented data |
| `code/lock.py`, `PROTOCOL_LOCK.json` | the freeze |

## Running it in the Workbench

1. Terminal:

```bash
git clone --branch claude/z10-zoster-antiviral-timing https://github.com/jcaleb1908-lgtm/new.git ~/repos/new-z10
```

2. Notebook, one cell. Before running, confirm `CDR` matches the **current topic 10 workspace** referenced
   dataset (the project prefix below is only the previous example) and `BUCKET` is that workspace's own
   authorized mount, not another workspace's cache. Run `plan` first; it resolves codes and prices extraction,
   and extracts no participant rows.

```python
Z10_RUN = dict(
    REPO="/home/jupyter/repos/new-z10",
    BUCKET="ruti_runs",
    CDR="wb-silky-artichoke-2408.C2025Q4R6",
    MODE="plan",                 # then "run", then "release"
    PROTOCOL_APPROVED="",        # for "run": "Z10-2026.12.25-v1.1", after reading PROTOCOL.md
    MAX_TOTAL_GIB=300,
)
exec(open(Z10_RUN["REPO"] + "/topics/10-zoster-phn/code/RUN_Z10.py").read())
```

3. If it prints `PLAN: PASS` and the cost is acceptable, set `MODE="run"` and `PROTOCOL_APPROVED="Z10-2026.12.25-v1.1"`, and run the same cell.
4. Set `MODE="release"` and run the same cell. It writes `RELEASE_FOR_REVIEW/` in the bucket.
5. Read every file there. Only if you authorise it, send back `ALL_TABLES.txt`. Nothing from `internal_unmasked/` or `cache/` ever leaves.

## Tests

```bash
pip install duckdb sqlglot pandas scipy statsmodels pyarrow matplotlib
```

```bash
python topics/10-zoster-phn/code/test_synthetic.py
```

**The tests can show:** the SQL parses as BigQuery and gives the right rows on an invented CDR; old antivirals no longer hide
treatment; window, incidence, follow-up and PHN edges; a planted gap is found and a planted zero is not; intervals cover;
each broken input stops the run before any estimate; planted leaks are refused.

**They cannot show:** that the real CDR's names, record types and site labels match the patterns (the gates check that), real
drug capture, cohort size, cost, that a zoster code is truly zoster, or any result.
