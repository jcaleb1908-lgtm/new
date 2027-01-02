"""RUN_PM_IN_WORKBENCH.py - paste into one notebook cell in a JupyterLab app of the workspace.

What it runs, in order: P00 (which modalities and concepts this CDR holds), P01 (one extraction for every candidate
topic) and P02 (the feasibility counts that rank the topics on real numbers). STAGE "topic" then runs one topic's
own cell, named in TOPIC below: P02's table is what decides which topic is worth that run.

STAGE "topic" also works in a workspace where nothing has run before. Each topic cell declares what it needs and
fetches only that, so a surviving topic can move to a workspace of its own without P01 running again. Set BUCKET to
that workspace's own bucket first: the default below is the UTI workspace's.

Before the run: `git pull` in the repo folder, and raise the app's idle autostop above the expected run time
(Edit app, or `wb app update gcp --id=<app> --new-idle-timeout-seconds=21600`). Copy out only the masked
ALL_TABLES.txt. Never copy out state/ or anything with _INTERNAL in the name.
"""
import hashlib
import sys
from pathlib import Path

# Every setting below can be set in the notebook cell that runs this file, so the file itself never has to be
# edited in the workspace:
#
#     REPO = "/home/jupyter/repos/new"; STAGE = "probe"; BUCKET = "my_bucket"
#     exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
#
# A value set that way wins; the defaults here are only what is used when the cell sets nothing.
REPO = Path(globals().get("REPO", Path.home() / "repos" / "new"))   # where this repo is cloned in the workspace
CDR = globals().get("CDR", "")     # v9 Controlled Tier
BUCKET = globals().get("BUCKET", "")   # workspace bucket resource; the run writes to new_runs/ inside it
# Where to write when this workspace has NO bucket of its own. `wb resource list` can show only REFERENCED buckets
# (the shared data buckets, which are read-only); a workspace opened for one topic often has no CONTROLLED bucket
# at all. Set BUCKET = "" and OUT_DIR to a folder on the app disk to run anyway. The app disk is not permanent:
# copy the tables out, and add a bucket resource before a run is worth keeping.
OUT_DIR = globals().get("OUT_DIR", "")
# An explicit path to the local-ancestry release, for a workspace that keeps it somewhere the search does not look.
# Empty is the normal case: the release is found on the mount and table 2 of V36 says where.
LA_RELEASE = globals().get("LA_RELEASE", "")
STAGE = globals().get("STAGE", "")         # "parked" = can THIS workspace run one parked topic? free, and
                                                # it runs the topic's own cell when the answer is yes
                                                # | "capability" = what is loaded AND which topics it can run, free
                                                # | "resources" = what is loaded in the workspace, free | "probe" = P00
                                                # and resources | "extract" = P01, P02 | "counts" = all of them
                                                # | "topic" = one topic's own cell
TOPIC = globals().get("TOPIC", "")              # with STAGE "topic": a topic number such as "34", or a cell name
# Set NOTEBOOK to something unique when several notebooks run at the same time: each then writes its tables into
# its own folder while they all read the ONE extraction from the shared state folder. Without it, concurrent
# notebooks append to the same ALL_TABLES.txt and rewrite the same table registry, and they lose each other's
# output. Leave it empty for the probe and the extraction, which run alone.
NOTEBOOK = globals().get("NOTEBOOK", "")

# Set this from P00 table 4 before STAGE "counts": the src_id pattern of the programme's own physical measurements.
PM_SRC_RX = globals().get("PM_SRC_RX", "")
EHR_SRC_RX = globals().get("EHR_SRC_RX", r"^EHR site")   # src_id values counted as EHR (checked in P00)
MAX_GIB = globals().get("MAX_GIB", 120)         # per-query scan guard; raise on purpose, never by habit
# Topic 37 only. The folder holding `local/`, `global/` and `ancestry_groups.tsv` of the v9 local-ancestry release,
# e.g. "gs://vwb-aou-datasets-controlled/v9/wgs/short_read/snpindel/aux/local_ancestry_inference/v9". Leave it empty
# and V37 finds the release itself from the workspace's resource list; set it when the bucket is readable but not
# listed as a resource, which is the usual case for the shared data buckets.
LA_RELEASE = globals().get("LA_RELEASE", "")
REFRESH = globals().get("REFRESH", False)       # True = P01 fetches again what an earlier run already saved

# The legacy portfolio-wide screening route is retired. Only three currently reviewed packages use this shared runner.
# Other survivors have topic-local entrypoints; archived or parked topics are never run here.
_CURRENT = {"V19A_cyp2d6_opportunity", "V36A_apoe_association", "V37_slc16a11_counts"}
if STAGE != "topic" or TOPIC not in _CURRENT:
    raise SystemExit("STOPPED: use the exact current topic entrypoint in RUN-QUEUE-DEC25.md; legacy screening is retired.")
if not isinstance(NOTEBOOK, str) or not NOTEBOOK.strip():
    raise SystemExit("STOPPED: provide a fresh named NOTEBOOK for this topic's dedicated Workbench.")
if not BUCKET and not OUT_DIR:
    raise SystemExit("STOPPED: supply this workspace's own authorized bucket or private app directory.")
if TOPIC == "V36A_apoe_association" and (globals().get("V36_INVESTIGATOR_REVIEWED") is not True
                                         or globals().get("V36_PROTOCOL_VERSION") != "V36-PROTOCOL-2026.12.25-v1.0"):
    raise SystemExit("STOPPED: topic 36 needs Jonathan's exact-version protocol attestation; see "
                     "topics/36-apoe-local-ancestry/PROTOCOL.md section 8. Nothing was queried.")
if TOPIC == "V37_slc16a11_counts" and (globals().get("V37_INVESTIGATOR_REVIEWED") is not True
                                      or globals().get("V37_PROTOCOL_VERSION") != "V37-DRAFT-2026.12.26-v1.2"):   # == design37.DRAFT_VERSION
    raise SystemExit("STOPPED: topic 37 is an unapproved draft; exact-version personal review is required.")

if not (REPO / "pmcore.py").exists():
    raise SystemExit(f"STOPPED: {REPO / 'pmcore.py'} not found. Clone or update the repo in {REPO} first.")
sys.path = [p for p in sys.path if not p.endswith("/new")]
sys.path.insert(0, str(REPO))
# Every module of this repo, not two of them: a `git pull` in a running kernel otherwise keeps the old extract.py.
# The topics' own code counts: a cell imports it by name after putting its folder on sys.path, so a stale copy
# survives a pull exactly as a top-level module would. Workspace 37, 2026-12-25: V37 asked a flare37 left over from
# the previous run for an attribute the pulled one had, and the part failed with AttributeError.
for _m in {f.stem for f in REPO.glob("*.py")} | {f.stem for f in REPO.glob("topics/*/code/*.py")}:
    sys.modules.pop(_m, None)
import aou_core as C  # noqa: E402
import pmcore as P  # noqa: E402
import topicmap as TM  # noqa: E402

# One cell per surviving topic, read from topicmap.py so the runner, P00C and P00G cannot disagree about which
# cell a topic is. Each reads P01's saved state, prints its own feasibility gate first, and fits nothing unless
# that gate passes. The go-or-no-go counting cells are V17, V23 and V34.
TOPIC_CELLS = TM.TOPIC_CELLS
_held = TOPIC_CELLS.get(TOPIC, TOPIC)
if STAGE in ("topic", "parked") and _held in TM.ON_HOLD:
    raise SystemExit(f"STOPPED, nothing was run: {TM.ON_HOLD[_held]}. See the topic's VERDICT.md.")
if STAGE == "topic":
    _cell = TOPIC_CELLS.get(TOPIC, TOPIC)
    if not _cell:
        raise SystemExit("Set TOPIC to a topic number such as \"34\", or to a cell name such as "
                         "\"V34_biospecimen\". The numbers are the keys of topicmap.TOPIC_CELLS.")
    # A topic this repo has no cell for must say so, by name, instead of failing later on a missing file called
    # after the topic number. A parked topic is the usual reason to be here, and its gate is the cell to run.
    if not (REPO / f"{_cell}.py").exists():
        _parked = f' Topic {TOPIC} is parked, so run STAGE = "parked" with TOPIC = "{TOPIC}": the gate checks ' \
                  "whether this workspace holds what that topic was waiting for." if TOPIC in TM.PARKED else ""
        raise SystemExit(f"STOPPED: this repo has no cell for topic {TOPIC}. Topics with a cell: "
                         + ", ".join(sorted(k for k, v in TOPIC_CELLS.items() if v)) + "." + _parked)
    # The resource probe comes first and is free: a topic cell asks what this workspace holds, and in a workspace
    # whose listing was never saved it would otherwise ask an empty table and conclude the asset is absent.
    CELLS = ["P00R_resources", _cell]
elif STAGE == "parked":
    # One cell decides for a parked topic: it checks whether this workspace holds what that topic was waiting
    # for, then queues the topic's own cell (GO), prints an index of what is here instead (INDEX), or writes the
    # topic off (DROPPED). TOPIC is required: a gate with no topic has nothing to decide.
    if not TOPIC:
        raise SystemExit("Set TOPIC to a parked topic: " + ", ".join(f'"{t}"' for t in TM.PARKED))
    CELLS = ["P00R_resources", "P00G_parked_gate"]
else:
    CELLS = {"resources": ["P00R_resources"],
             "capability": ["P00R_resources", "P00C_capability"],
             "probe": ["P00_probe", "P00R_resources"],
             "counts": ["P00_probe", "P00R_resources", "P01_extract", "P02_counts"],
             "extract": ["P01_extract", "P02_counts"]}[STAGE]
RUN_CONTROL = {"new_run": CELLS[0] == "P00_probe", "pm_src_rx": PM_SRC_RX, "ehr_src_rx": EHR_SRC_RX,
               "max_gib": MAX_GIB, "refresh": REFRESH}

CODE_HASH = hashlib.sha256(b"".join(f.read_bytes() for f in sorted(REPO.glob("*.py")))).hexdigest()[:12]
C.CFG.update(project="PM-TOPICS", version=P.VERSION, hide_max=20, footnote_extra=f"code {CODE_HASH}")
C.CFG["cdr"] = CDR or (C.resolve_resource("cdr") or "")
if not C.CFG["cdr"]:
    # The CDR resource is not always called "cdr": in a workspace opened for one topic it is usually named after
    # the release itself, such as C2025Q4R6. Ask the workspace's own resource list rather than stop.
    try:
        import wbres as _W  # noqa: E402
        _r = _W.list_resources()
        _cdr = _r.loc[_r["dataset"].astype(str).str.match(r"^C\d{4}Q\dR\d+$") & _r["project"].astype(bool)]
        if len(_cdr):
            C.CFG["cdr"] = f"{_cdr.iloc[0]['project']}.{_cdr.iloc[0]['dataset']}"
            print("CDR resolved from this workspace's resource list:", C.CFG["cdr"])
    except Exception as _exc:
        print(f"NOTE: the resource list was not readable ({type(_exc).__name__}), so the CDR is unset. Set CDR by "
              f"hand from `wb resource resolve --id=<the BQ_DATASET id>`.")
root = None
if BUCKET:
    mnt = C.bucket_mount(BUCKET)
    if mnt is None:
        raise SystemExit(f"STOPPED: bucket {BUCKET} is not mounted (run `wb resource mount`).")
    root = mnt / "new_runs"
elif OUT_DIR:
    root = Path(OUT_DIR).expanduser() / "new_runs"
    print(f"NOTE: no bucket was given, so this run writes to {root} on the APP DISK. Those files go when the app is "
          "deleted: review the candidate path printed at the end inside the workspace, and add a Cloud Storage bucket resource to "
          "this workspace before a run is worth keeping.")
else:
    raise SystemExit("STOPPED: set BUCKET to a bucket resource of this workspace - `wb resource list`, a GCS_BUCKET "
                     "row whose stewardship is CONTROLLED, because a REFERENCED bucket is read-only - or, if there "
                     "is none, set BUCKET = \"\" and OUT_DIR to a folder on the app disk.")
if LA_RELEASE:
    C.CFG["la_release"] = str(LA_RELEASE)
if root is not None:
    C.CFG["run_root"] = str(root)
    # One state folder for the whole screening run, one output folder per notebook. The extraction writes its
    # state into "shared"; every topic notebook reads that and writes its own tables somewhere else, so two
    # notebooks running at once cannot overwrite each other.
    C.CFG["state_dir"] = str(root / "shared")
    C.CFG["run_dir"] = str(root / (NOTEBOOK or "shared"))
    print("state folder:", C.CFG["state_dir"])
    print("this notebook writes its tables to:", C.CFG["run_dir"])
C.CFG["own_bucket"] = BUCKET
C.CFG["la_release"] = LA_RELEASE
if not RUN_CONTROL["new_run"]:
    C.STATE["run"] = C.run_dir()
    print("continuing run folder", C.STATE["run"])

queue = list(CELLS)
while queue:
    cell = queue.pop(0)
    print(f"\n==================== {cell} | code {CODE_HASH} ====================")
    exec(compile((REPO / f"{cell}.py").read_text(), cell, "exec"),
         {"RUN_CONTROL": {**RUN_CONTROL, "new_run": RUN_CONTROL["new_run"] and cell == "P00_probe",
                          **({"v37_protocol_version": globals().get("V37_PROTOCOL_VERSION"),
                              "v37_investigator_reviewed": globals().get("V37_INVESTIGATOR_REVIEWED")}
                             if cell == "V37_slc16a11_counts" else {})},
          # TOPIC reaches the cell too: a topic cell does not need it (each one IS its topic), but P00G is one
          # cell for every parked topic and has nothing to decide without it.
          "TOPIC": TOPIC, "CODE_HASH": CODE_HASH, "__name__": "__main__"})
    # Stop here rather than after the loop. On 2026-12-24 P01 failed three parts, P02 then ran on what was missing and
    # crashed with a FileNotFoundError that hid the real errors above it.
    if C.STATE["failed"]:
        raise RuntimeError(f"STOPPED after {cell}: failed parts: " + "; ".join(C.STATE["failed"])
                           + ". The parts that worked are saved and will be reused; send the PART FAILED lines above.")
    # A cell may hand the runner the cell that should follow it. P00G does this when a parked topic's data turns
    # out to be loaded here, so that one paste checks and then builds.
    nxt = C.STATE.pop("run_next", None)
    if nxt and nxt not in CELLS:
        CELLS.append(nxt)
        queue.append(nxt)

out = C._run() / "tables" / "ALL_TABLES.txt"
print(f"\nDone. Masked tables: {out}")
if "V37_slc16a11_counts" in CELLS:
    print("Topic 37: INTERNAL REVIEW ONLY. Do not export numerical tables; no numeric release is authorized by this runner.")
else:
    print("Review the complete candidate and all earlier releases personally before any permitted export. Never export state, raw rows, or INTERNAL files.")
