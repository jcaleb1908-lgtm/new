# Topic 19 — the one run recipe

Branch `claude/v19-audit-reconcile-1798175013` (pull request #31), code only. Nothing here has been run.

Implements `PROTOCOL.md` v1.0. **One terminal command, one notebook cell, one file back.** Everything else in this
folder is reading material.

The cell runs the preregistered gate first and **estimates nothing unless the gate returns
`CONTINUE_TO_PROTOCOL`**. The CYP2D6 coordinate check happens inside this same run, so there is no separate
coordinate-only visit.

## Before the run

**The guideline content is settled; its attestation is not.** The content the study rests on — avoid codeine **and**
tramadol in CYP2D6 PM (activity score 0) and UM (activity score > 2.25), standard starting dose for NM and IM, so
**IM is not avoidance** — was reported from Crews et al., PMID 33387367, doi:10.1002/cpt.2149, tables 2–3, and
matches `avoid = {PM, UM}` and the activity-score bands the gate already uses.

Three things are outstanding, and none of them is code (`PROTOCOL.md` §6):

1. the investigator confirms that table against the primary sources;
2. and confirms the guideline has not been **superseded** — the authoring session could not reach `cpicpgx.org` at
   all, so this is unknown from here;
3. **investigator sign-off.** The protocol is **not signed**, and running the recipe does not sign it.

## 1. Terminal — in the topic 19 workspace

```bash
git clone --branch claude/v19-audit-reconcile-1798175013 --single-branch https://github.com/jcaleb1908-lgtm/new.git ~/repos/new-v19-clean
```

Use the clean-history checkout above, not an older clone. If that exact checkout already exists, confirm it is clean before updating, and do not reset or merge old history. The fast-forward-only pull must succeed or the checkout must be refreshed without overwriting local work:

```bash
git -C ~/repos/new-v19-clean status --short && git -C ~/repos/new-v19-clean rev-parse --abbrev-ref HEAD && git -C ~/repos/new-v19-clean pull --ff-only
```

## 2. Notebook — one new kernel, one cell

```python
from pathlib import Path
from datetime import datetime, timezone
REPO = str(Path.home() / "repos" / "new-v19-clean")
BUCKET = ""
OUT_DIR = str(Path.home() / "v19_protocol_runs")
CDR = ""
MAX_GIB = 150
STAGE = "topic"
TOPIC = "V19A_cyp2d6_opportunity"
NOTEBOOK = TOPIC + "_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
REFRESH = False
LA_RELEASE = ""
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

## 3. What comes back

`<OUT_DIR>/new_runs/<NOTEBOOK>/tables/ALL_TABLES.txt` — suppressed aggregate tables, no person identifiers, genotype, or per-participant row.
V19A completes all six prespecified sensitivities from the same internal gate inputs and then checks flow and
contrast memberships across tables; no unmasked intermediate output is saved or eligible to leave the Workbench.
Review the complete proposed release (including cross-table differences) before export; the export affirmation
is Jonathan's alone. If any part failed, no numeric result is approved for export. Do not export notebooks,
state, raw logs, or private data.

| Table | What it is |
|---|---|
| 1 | The gate decision, and the action fixed for it |
| 2 | The only two drug-gene pairs, and the CPIC citation with its unverified status |
| 3 | The CYP2D6 coordinate check against the CDR's own annotation |
| 4 | The eligibility flow and the denominator |
| 5 | **The primary estimand** — prevalence difference in percentage points, with intervals |
| 6 | All prespecified sensitivity analyses S1–S6; includes both mutually exclusive S4 ingredient groups |
| 7 | RxNorm concept expansion and observed concept coverage (not person counts) |
| 8 | The limitations, printed with the numbers so a copied table carries its own limits |

## If the gate does not say GO

| Decision | What it means and what happens |
|---|---|
| `HOLD_PRELIMINARY_GATE` | Too few eligible opportunities. Report the HOLD. **Do not** widen the drug set, gene set, phenotype definition or ancestry grouping to reach a threshold. If the hold is final, topic 19 is **DROPPED** |
| `INCONCLUSIVE_RELEASE` | The release root or CDR version did not verify. Check `CDR` and `LA_RELEASE`, nothing else |
| `INCONCLUSIVE_PGX` | The CYP2D6 star-allele file was not found or not unique |
| `INCONCLUSIVE_LOCAL_ANCESTRY` | The locus ancestry read failed. The bounded marker read uses separate non-overlapping windows; inspect the named stage inside the Workbench, without exporting raw logs |
| `INCONCLUSIVE_RECORDED_OPIOID` | The two RxNorm ingredients did not resolve to exactly two concepts in this CDR |
| `INCONCLUSIVE_LINKAGE` | The three sources did not join one-to-one |

Debug only the stage named. No partial result, no substitute question.

## Offline checks, before any of the above

From the repository root, synthetic only (optional DuckDB/sqlglot executes the translated SQL on a synthetic OMOP dataset):

```bash
python -m unittest discover -s tests -p 'test_v19_cyp2d6_gate.py' && python -m unittest discover -s tests -p 'test_v19a_opportunity.py' && python topics/19-cpic-local-ancestry/code/test_synthetic.py
```
