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
git clone --single-branch --branch main https://github.com/jcaleb1908-lgtm/new.git ~/repos/new-z10
```

2. Notebook, one cell. Before running, confirm `CDR` matches the **current topic 10 workspace** referenced
   dataset and `BUCKET` is that workspace's own
   authorized mount, not another workspace's cache. Run `plan` first; it resolves codes and prices extraction,
   and extracts no participant rows.

```python
Z10_RUN = dict(
    REPO="/home/jupyter/repos/new-z10",
    BUCKET=None,                 # enter this workspace's authorized mount, or set RUN_ROOT privately
    CDR=None,                    # enter the verified topic-10 project.dataset; no default
    MODE="plan",                 # then "run", then "release"
    PROTOCOL_APPROVED="",        # for "run": "Z10-2026.12.26-v1.3", after reading PROTOCOL.md
    MAX_TOTAL_GIB=300,
    PRIOR_RELEASE_LEDGER=None,   # private path, entered only after personal review before release
)
exec(open(Z10_RUN["REPO"] + "/topics/10-zoster-phn/code/RUN_Z10.py").read())
```

3. If it prints `PLAN: PASS` and the cost is acceptable, set `MODE="run"` and `PROTOCOL_APPROVED="Z10-2026.12.26-v1.3"`, and run the same cell.
   Record your approval in a private note, not in `PROTOCOL.md`: any edit to that file breaks the lock.
4. Before release, verify every earlier release and create a private Workbench-only JSON ledger with keys
   `reviewed`, `complete` (both literal true only after personal review) and `counts` (integer array of all earlier
   released relevant counts). Earlier releases exist; do not claim none left. Do not send the ledger or its values to Git,
   chat or any external tool. A new count within 60 of a listed one is shown as `withheld`, so a long ledger thins the
   tables; that is not a reason to shorten it. Set `PRIOR_RELEASE_LEDGER` to its private path and `MODE="release"`, then run the same cell.
   Missing/incomplete ledger prevents creation of `RELEASE_FOR_REVIEW/`. A passing gate only creates a candidate for review.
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
