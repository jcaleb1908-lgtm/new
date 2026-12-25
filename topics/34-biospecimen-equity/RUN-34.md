# Run topic 34

One notebook cell. It checks everything first, analyses only if the gates pass, and releases only what the disclosure gate passes.

## Before the run

1. Read `PROTOCOL-34-2026-12-25.md` and sign it. The run works unsigned, but its output then says "sign-off: none".
2. Use topic34’s own workspace, where the exact `C_V9_R3_aou_biospecimen` and v9 CDR are linked. The runner resolves the latter from workspace resources; no other workspace CDR is assumed. Mount a workspace-owned bucket (or choose a private OUT_DIR).

## Terminal

The repository's history was rewritten on 2026-12-25, so do not pull into the old `~/repos/new`. Clone into a new folder:

```bash
git clone --branch claude/focused-cray-kangk7 --single-branch https://github.com/jcaleb1908-lgtm/new.git ~/repos/new34
```

```bash
wb resource mount
```

After the pull request is merged, use `--branch main` instead.

## Notebook, one cell

```python
REPO = "/home/jupyter/repos/new34"; BUCKET = "YOUR_WORKSPACE_BUCKET"; SIGNED = "yes"
# Set EARLIER_NEVER_LEFT = True ONLY after verifying no earlier numeric output left.
# Otherwise supply a reviewer-approved PRIOR_RELEASE_LEDGER locally, not in Git.
exec(open(f"{REPO}/topics/34-biospecimen-equity/code/run34.py").read())
```

Leave `SIGNED` out if the protocol is not signed. Numeric release is blocked until earlier egress is verified: either `EARLIER_NEVER_LEFT=True` or a local-only reviewer-approved ledger with `reviewed=True`, `window` (per-disease earlier count), `before` (prior timing counts), and `listed` (prior inventory count). Never commit that ledger. A gate-only result can be sent while review is pending. Every query is dry-run first and the run stops if one would scan more than 120 GiB
(`MAX_GIB`). A second run reuses the saved extraction.

## What comes back

| Last lines say | Meaning | Do |
|---|---|---|
| `RELEASE CANDIDATE, gate passed` | Tables and figures are in `new_runs/topic34/release/` | Read `ALL_TABLES.txt`, decide, send it back |
| `STOPPED AT A GATE` | Nothing was analysed or released. The gate and reason are named | Send back `ALL_TABLES.txt`; change no threshold |
| `CASCADE ONLY` | Too few people for the primary contrast (G9) | Send back `ALL_TABLES.txt` |
| `FAILED` | A code error; its message is not printed because it can hold data | Send back `ALL_TABLES.txt` only, not the red traceback |

If G2 stops because a collection date could belong to two columns, its message gives the exact `DATE_MAP = {...}` line to add to
the cell. Choose from the data dictionary, never by trying both.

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
