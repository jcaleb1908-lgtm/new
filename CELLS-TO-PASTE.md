# The cells, ready to paste

One notebook cell per job. Copy the whole block, change nothing but what a line says you may. Everything in a cell
is set explicitly, so a cell cannot inherit a stale value from one you ran earlier.

**Terminal or notebook.** A command starting with `cd`, `git`, `gcloud`, `wb` or `pip` goes in the **terminal**. A
block of Python goes in a **notebook cell**. Pasting one into the other is where `bash: REPO: command not found`
comes from, and it is the most common way to lose ten minutes.

**Pull before any notebook cell.** A cell runs the code in your clone, so an old clone runs old code. A terminal
command talks to Google, not to the clone, and needs no pull.

```bash
cd ~/repos/new && git fetch origin main && git checkout -B claude/sleepy-ramanujan-lsf4i3 origin/main && git log --oneline -1
```

---

## Which cell do I want?

| if you want | STAGE | TOPIC | costs |
|---|---|---|---|
| what this workspace holds: resources, tables, folders | `"resources"` | - | free, metadata only |
| the same, plus which topics this workspace could run | `"capability"` | - | free |
| can this workspace run one **parked** topic, and run it if so | `"parked"` | the number | free; runs the topic's cell on GO |
| one topic's own analysis cell | `"topic"` | the number | the cell's own queries |

Parked topics: **15, 19, 20, 24, 36, 37**. Topics with an analysis cell: 01, 02, 03, 05, 09, 10, 11, 15, 17, 21,
23, 24, 26, 27, 29, 34, 36, 37. **Topic 25 is DROPPED; do not run it.** **19 and 20 have no cell yet**, so `STAGE = "topic"` stops and says so - use
`"parked"` for them.

---

## Topic 36 - APOE e4 by local ancestry (has a cell)

```python
REPO = "/home/jupyter/repos/new"; BUCKET = ""; OUT_DIR = "/home/jupyter"; CDR = ""; MAX_GIB = 300
LA_RELEASE = ""
STAGE = "topic"; TOPIC = "36"; NOTEBOOK = "topic36"; REFRESH = False
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

Change `NOTEBOOK` on a re-run (`topic36b`, `topic36c`) so each run's tables land in their own folder instead of
appending to the last one's. Set `REFRESH = True` only when the workspace's contents have changed since the last
probe. Send back `/home/jupyter/new_runs/<NOTEBOOK>/tables/ALL_TABLES.txt`.

## A parked topic's gate - 15, 19, 20, 24, 37

```python
REPO = "/home/jupyter/repos/new"; BUCKET = ""; OUT_DIR = "/home/jupyter"; CDR = ""; MAX_GIB = 300
LA_RELEASE = ""
STAGE = "parked"; TOPIC = "20"; NOTEBOOK = "parked20"; REFRESH = True
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

Change `TOPIC` and `NOTEBOOK` together, to the same number. The gate prints GO, INDEX, DROPPED or INCONCLUSIVE and,
on GO, runs that topic's own cell in the same pass - so for a topic that has a cell, this is the one cell to run in
a workspace you have not probed yet.

## Just look at the workspace

```python
REPO = "/home/jupyter/repos/new"; BUCKET = ""; OUT_DIR = "/home/jupyter"; CDR = ""; MAX_GIB = 300
STAGE = "capability"; NOTEBOOK = "capability"; REFRESH = True
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

---

## What each setting does

| setting | what it is | when to change it |
|---|---|---|
| `REPO` | where this repo is cloned in the workspace | only if you cloned it elsewhere |
| `BUCKET` | a **CONTROLLED** bucket resource to write runs into | leave `""` in a workspace that has none; a REFERENCED bucket is read-only and will not work |
| `OUT_DIR` | where runs go when `BUCKET` is `""`: a folder on the **app disk**, which is deleted with the app | copy `ALL_TABLES.txt` out before deleting the app |
| `CDR` | the BigQuery dataset | leave `""`: the runner finds the `C####Q#R#` dataset in this workspace's resource list and prints which one it used |
| `MAX_GIB` | refuse any query whose dry run is bigger than this | 300 is fine; a low cap refuses cheap queries and leaves you reading a STOP instead of a count |
| `LA_RELEASE` | an explicit path to the local-ancestry release | leave `""`: it is found on the mount, and table 2 prints how |
| `NOTEBOOK` | the subfolder this run's tables go into | every run, so runs do not append to each other |
| `REFRESH` | re-read the workspace's resource list instead of the saved one | `True` the first time in a workspace, `False` after |

## When something stops

| it says | it means | do this |
|---|---|---|
| `bash: REPO: command not found` | Python pasted into the terminal | paste it into a notebook cell |
| `requester pays bucket but no user project provided` | a `gcloud storage` command without `--billing-project` | add `--billing-project="$P"`; not a permissions problem |
| `this repo has no cell for topic N` | that topic's analysis cell is not written | use `STAGE = "parked"` |
| `tabix is not on PATH` | the slicer is missing | `pip install --quiet pysam`, then re-run the cell |
| `STOPPED: set BUCKET ...` | no bucket and no `OUT_DIR` | set `BUCKET = ""` and `OUT_DIR` to a folder on the app disk |
| `LA_RELEASE is ..., which holds no ancestry_groups.tsv` | the path is not the release's version folder | set `LA_RELEASE = ""` and let the search find it |

Closing the browser tab does not delete anything: the app keeps running, the files stay on its disk, and the tables
are written as they are produced. You lose the live output, not the run.
