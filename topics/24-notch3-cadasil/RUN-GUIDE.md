# Running topic 24: one cell, one pass

## Before

1. Sign and date the last section of `PROTOCOL-NOTCH3-2026-12-25.md`. The workspace description has to name this project.
2. If any topic 24 table was ever copied out before, stop: the new counts could be subtracted from the old ones.
3. The run is billed to the workspace. Each query is priced first and refused above `MAX_GIB = 600` (about USD 3.70 at
   list price). The variant annotation scan is the large one: my estimate is up to about 530 GiB. It is an estimate.

## In the Workbench terminal

A separate clone, so no other notebook changes under you:

```bash
git clone https://github.com/jcaleb1908-lgtm/new.git ~/repos/new24 || true
```

```bash
git -C ~/repos/new24 fetch origin claude/upbeat-brown-tpyzld && git -C ~/repos/new24 checkout --detach FETCH_HEAD
```

```bash
wb resource mount
```

## In a Python notebook, one cell

```python
REPO = "/home/jupyter/repos/new24"; BUCKET = "ruti_runs"
exec(open(f"{REPO}/topics/24-notch3-cadasil/code/RUN24.py").read())
```

## How it ends

| Last lines | What to do |
| --- | --- |
| `Release review passed` | Read the files in `release/` yourself. If you approve, copy out `ALL_TABLES.txt` and, if present, `FIG1_recorded_share.png`. A `STOP` decision is a finished run too |
| `RELEASE BLOCKED` | Copy nothing out. Send only the reason lines, which hold no numbers |

`internal_unmasked/` holds complete numbers for you to read inside the Workbench. It never leaves, and neither does error
text printed in the notebook.

A second run is released only if it prints the same counts as the first. If it differs, or if old V24 output is in the bucket,
it is blocked. When nothing from those runs was ever copied out, add `EARLIER_NEVER_LEFT = True` to the first line of the cell.

## What the offline tests show, and what they cannot

| Tested here, on invented data | Only the Workbench can show |
| --- | --- |
| Parser, repeat assignment, canonical residues, and the old cell's frameshift error | Real column names and text formats in the annotation table |
| The run's own SQL, executed on an invented CDR, for both layouts of the person list | Which transcript version v9 carries |
| Each gate stops where it should and queries nothing afterwards | Whether SNOMED CADASIL is present, and how often anything is recorded |
| Primary numerator and denominator equal an independent recount; so does the model | The real denominator |
| The release review catches eleven kinds of planted leak, and blocks a changed rerun | Bytes scanned, run time |
| An unexpected error is reported as an error, without its text | Whether the sequencing flag exists; without it Q2 and Q3 say "not run" |

Offline check, from the repo root (seconds):

```bash
python3 topics/24-notch3-cadasil/code/test_synthetic.py
```
