# Running topic 24: one cell, one pass

## Before

1. Sign and date the last section of `PROTOCOL-NOTCH3-2026-12-25.md`. The workspace description has to name this project.
2. In the workspace's Resources, check that the v9 annotation table is linked. It was seen in the UTI workspace, which does
   not mean it is in this one. If two are linked, use the one reissued on 2026-08-14 or later.
3. Look up CDR v9 **Known Issue 8** in the v9 Data Dictionary. All of Us asks that those seven participants be left out, and it
   names a table or a file that lists them. The cell needs that name in `EXCLUDE`. Do not copy the IDs anywhere.
4. Verify whether any topic 24 numeric table ever left the Workbench. Only if none did, set EARLIER_NEVER_LEFT = True.
   If the status is uncertain, leave it False: the analysis can finish internally, but its first numerical release
   is blocked until export history is resolved. After anything has been copied out, set it back to False for good: True
   switches off the comparison with earlier releases.
5. The run is billed to the workspace. Each query is priced first and refused above `MAX_GIB = 600` (about USD 3.70 at
   list price). The variant annotation scan is the large one: my estimate is up to about 530 GiB. It is an estimate.

## In the Workbench terminal

A separate clone, so no other notebook changes under you:

```bash
git clone --single-branch --branch main https://github.com/jcaleb1908-lgtm/new.git ~/repos/new24-clean
```

Use this new clean-history checkout, not an old clone. If it already exists, verify that it is clean and only
fast-forward it; never merge an old history back into the rewritten repository.

```bash
test -z "$(git -C ~/repos/new24-clean status --porcelain)" && git -C ~/repos/new24-clean pull --ff-only
```

If you have a controlled workspace-owned bucket, run wb resource mount and set BUCKET to that mounted resource.
Otherwise the following writes to the secure Workbench app disk (not your computer); those files are lost if the
app is deleted.

## In a Python notebook, one cell

```python
from pathlib import Path
REPO = str(Path.home() / "repos" / "new24-clean")
CDR = ""  # resolve exactly one linked C2025Q4R6 dataset in this workspace
EXCLUDE = ""  # REQUIRED: "dataset.table" or "gs://..." of the Known Issue 8 list, from the v9 Data Dictionary
ANNOTATION_TABLE = ""  # only if the cell says that more than one matches
LINKAGE_TABLE = ""  # only if the cell says that more than one matches
BUCKET = ""
OUT_DIR = str(Path.home() / "topic24_internal_runs")
EARLIER_NEVER_LEFT = False  # change to True ONLY if you verified no prior topic 24 output ever left the Workbench
exec(open(f"{REPO}/topics/24-notch3-cadasil/code/RUN24.py").read())
```

## How it ends

| Last lines | What to do |
| --- | --- |
| `STOPPED in the setup` | Nothing large was scanned and this is not a result. Fix every line it lists and run the cell again |
| `Release review passed` | Read the files in `release/` yourself. If you approve, copy out `ALL_TABLES.txt` and, if present, `FIG1_recorded_share.png`. A `STOP` decision is a finished run too |
| `RELEASE BLOCKED` | Copy nothing out. Send only the reason lines, which hold no numbers |

`internal_unmasked/` holds complete numbers for you to read inside the Workbench. It never leaves, and neither does error
text printed in the notebook.

A second numerical release is permitted only if it matches previously reviewed numerical counts. If it differs, or
old V24 output is present, it is blocked. If the first release is blocked solely because earlier export history was
unconfirmed, and you subsequently establish that nothing from those runs ever left the Workbench, set
EARLIER_NEVER_LEFT = True and call release() in the same notebook before the kernel is restarted. This re-renders
the existing internal analysis without a further query. Never set that declaration merely to bypass a block.

## What the offline tests show, and what they cannot

| Tested here, on invented data | Only the Workbench can show |
| --- | --- |
| Parser, repeat assignment, canonical residues, and the old cell's frameshift error | Real column names and text formats in the annotation table |
| The run's own SQL, executed on an invented CDR, for both layouts of the person list | Which transcript version v9 carries |
| Version .6 and .7 of the transcript give identical tables; the listed participants leave every count | The name and format of the Known Issue 8 list |
| Each setup problem stops before the paid scan; each gate stops where it should and queries nothing afterwards | Whether SNOMED CADASIL is present, and how often anything is recorded |
| Primary numerator and denominator equal an independent recount; so does the model | The real denominator |
| The release review catches planted leaks, exact-cell substitutions and unconfirmed/changed numerical releases | Bytes scanned, run time |
| An unexpected error is reported as an error, without its text | Whether the sequencing flag exists; without it Q2 and Q3 say "not run" |

Offline check, from the repo root (seconds):

```bash
python3 topics/24-notch3-cadasil/code/test_synthetic.py
```
