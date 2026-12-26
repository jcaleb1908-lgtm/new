# Topic 37 investigator run guide

**Not approved.** Read `PROTOCOL.md`, including amendments and unresolved checks. Investigators must approve a locked revision and attest prior outcome access before undertaking a final analysis. Existing code reports exploratory estimates only. Do not sign retroactively or convert a broad liver-code result into a validated MASLD claim.

In the topic-37 Workbench verify v9 CDR `C2025Q4R6` and authenticated scope, chr17/22 full-density phased callset, FLARE local ancestry and index/header files, validated relatedness manifest, genome-wide PCs or RYE Q/FAM, condition source-code concepts and EHR visits. Verify primary literature and design adequacy; if a genuine gate fails do not substitute exposures, phenotypes, ancestry levels or thresholds. Confirm cost limit before run.

Use a fresh clone of the reviewed integrated main, not an older PR checkout:
```bash
git clone --single-branch --branch main https://github.com/jcaleb1908-lgtm/new.git ~/repos/new37-clean
```
Source PR [#28](https://github.com/jcaleb1908-lgtm/new/pull/28); use the integrated main and its latest reviewed commit, not the historical PR branch. Clean status and `git pull --ff-only` if refreshing; never reset unrelated work or merge old history. In one newly started kernel set actual topic-owned workspace CDR/bucket (or choose private authorized app disk), unique notebook, reviewed query limit and optional verified local-ancestry release path; leave no default pointing to another workspace.

```python
from pathlib import Path
from datetime import datetime, timezone
REPO = str(Path.home() / "repos" / "new37-clean")
CDR = ""    # resolve from this workspace; verify before proceeding
BUCKET = "" # authorized topic-specific mount, or leave blank for private app disk
OUT_DIR = str(Path.home() / "topic37_internal_runs")
LA_RELEASE = "" # only if verified explicit path is needed
MAX_GIB = 120  # review and approve budget before run
V37_PROTOCOL_VERSION = None # Jonathan enters the exact draft version only after review
V37_INVESTIGATOR_REVIEWED = None # Jonathan sets Boolean True personally only after review
STAGE = "topic"
TOPIC = "V37_slc16a11_counts"
NOTEBOOK = "v37_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S")
REFRESH = False
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

The version to review is `V37-DRAFT-2026.12.26-v1.2`. It supersedes `V37-DRAFT-2026.12.25-v1.1`: §5 and §6 changed, nothing about the question, the population, the outcome definitions, the model family or any existing threshold did, and the revision note at the top of `PROTOCOL.md` says exactly what moved. An attestation prepared against v1.1 is refused until re-entered against this string. Jonathan alone supplies both entries after reading and accepting the conditional exploratory design, verifying assets and documenting prior outcome access. Absent, false or mismatched input automatically prevents fitting, even when all data gates pass. This is not final approval, a signed protocol, or permission for numeric export. No prior shared DX extraction is reused for the diagnosis definition. If phase or asset QC fails, or later complete-case/precision/design gates fail, STOP/HOLD; no primary numeric result. Review `<workspace output root>/new_runs/<NOTEBOOK>/tables/ALL_TABLES.txt` **inside** the Workbench only. It is an exploratory aggregate candidate, not a final release. Final numeric export is withheld until the protocol/independent disclosure review described in `PROTOCOL.md` is approved, complete tables/figures/prose and earlier releases checked, and Jonathan personally affirms allowed export. No raw state, participant rows, variant IDs linked to participants, notebooks, screenshots, logs or unmasked outputs leave. If a gate fails, communicate only safe categorical reason.

Offline tests (invented data only): `python topics/37-slc16a11-pnpla3/code/test_synthetic.py` (requires duckdb and shared offline dependencies). Real CDR schema, completeness, budget, assay quality and effect remain unverified.
