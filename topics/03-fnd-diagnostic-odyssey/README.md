# Topic 03 — recorded care before a first repeated FND code

Status: code and protocol complete, tested on invented data only. **Not run on All of Us data. Protocol not signed.**

Read `PROTOCOL-fnd-2026-12-25.md` first, then `literature/LITERATURE.md`.

## Run it
1. The PI signs section 13 of the protocol.
2. In a Workbench **terminal**, make a fresh clone. Do not reuse an older folder: the repo history was rewritten.
```bash
git clone --single-branch --branch claude/busy-fermat-rackcr https://github.com/jcaleb1908-lgtm/new.git ~/repos/new-topic03
```
3. In one **notebook cell**:
```python
from pathlib import Path
REPO = str(Path.home() / "repos" / "new-topic03"); BUCKET = "ruti_runs"; MODE = "full"
exec(open(f"{REPO}/topics/03-fnd-diagnostic-odyssey/code/RUN_FND.py").read())
```
4. The last lines give a `STATUS` and a path ending in `release/ALL_TABLES.txt`. Open that file and read it. If you approve it, send back only that file.

`MODE = "design"` stops after matching and queries no outcome. A repeat run reuses saved extractions, so it costs little.

| STATUS starts with | Meaning |
|---|---|
| COMPLETE | All analyses ran and the release gate passed |
| STOPPED BY A GATE | The data cannot support the study as designed. This is a finding |
| STOPPED BY THE RELEASE GATE | Something could reveal a small group. Nothing was released; send only the STATUS line |
| CODE ERROR | A bug. It says nothing about the data |

## What stays inside
`<run>/INTERNAL` (complete tables), `<run>/tables` and the state folder never leave the Workbench. Only `<run>/release` is made for export.

## What the offline tests do and do not show
`python code/test_synthetic.py` runs the real entry point and the real SQL on an invented CDR (about a minute).

| Tested offline | Only the Workbench can show |
|---|---|
| A known ratio is recovered; no effect gives an interval covering 1 | The true ratio |
| Repeat rule, windows, matching, exclusion of fugue and amnesia codes | How many people have a repeated code, and how many match |
| Every gate stops when it should, before outcomes are queried | Whether the real data pass |
| Estimator equals statsmodels; interval coverage near 95% | Fit on real, more skewed counts |
| Planted leaks in tables, captions, titles, figures and across tables block release | Human review of the real file |
| SQL parses as BigQuery and runs in DuckDB | Real scan size, code names, `src_id` values, visit classes |

## Files
`code/RUN_FND.py` entry point · `fnd_config.py` definitions · `fnd_sql.py` queries · `fnd_core.py` matching, models, checks ·
`fnd_pipeline.py` order of work and gates · `fnd_release.py` release gate and figures · `test_synthetic.py` tests · `CODELISTS.md` generated code lists
