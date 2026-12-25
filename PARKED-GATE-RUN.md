# Parked feasibility gates (code only)

This branch contains **feasibility diagnostics**, not signed study protocols or final models. Run each diagnostic only inside its corresponding All of Us Researcher Workbench. No participant-level data may leave the Workbench. No external AI service is connected by these scripts.

## Terminal setup (once in each approved workspace)

```bash
git clone --branch codex/parked-feasibility-gates --single-branch https://github.com/jcaleb1908-lgtm/new.git ~/repos/new-codex-gates
```

If that dedicated clone already exists, first confirm `git -C ~/repos/new-codex-gates status --short` is empty and the checked out branch is `codex/parked-feasibility-gates`, then run `git -C ~/repos/new-codex-gates pull --ff-only`. Do not reset an existing clone.

## Notebook

Use a new notebook kernel. Set the topic to the exact diagnostic file stem (not the numbered legacy topic). No automatic export or confirmation is performed.

```python
from pathlib import Path
from datetime import datetime, timezone
REPO = str(Path.home() / "repos" / "new-codex-gates")
BUCKET = ""
OUT_DIR = str(Path.home() / "parked_gate_runs")
CDR = ""
MAX_GIB = 120
STAGE = "topic"
TOPIC = "V36_apoe_final_gate"
NOTEBOOK = TOPIC + "_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
REFRESH = False
LA_RELEASE = ""
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

The runner may print resource metadata first; keep raw logs, row-level data, and internal state in the Workbench. Review only the named diagnostic decision table before sharing a disclosure-compliant categorical result. Do not export participant IDs, row data, raw genomic records, raw exception output, models trained on participant-level data, or suppressed or inferable small counts. Do not treat a feasibility GO as authorization to run a final model.

## Choose the topic

| Workspace study | TOPIC | Decision to review |
|---|---|---|
| APOE × local ancestry | `V36_apoe_final_gate` | `V36F.1` |
| CYP2D6 and recorded codeine/tramadol | `V19_cyp2d6_gate` | `V19G.1` |

## Offline checks

Run from the repository root: `python -m unittest discover -s tests -p 'test_v36_apoe_final_gate.py'` and `python -m unittest discover -s tests -p 'test_v19_cyp2d6_gate.py'`. These tests use synthetic fixtures and mocked Workbench inputs only; real execution has not been verified.
