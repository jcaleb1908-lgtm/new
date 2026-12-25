"""RUN_FND.py - topic 03, the only entry point. In one notebook cell of the workspace:

    from pathlib import Path
    REPO = str(Path.home() / "repos" / "new-topic03"); BUCKET = "ruti_runs"; MODE = "full"
    exec(open(f"{REPO}/topics/03-fnd-diagnostic-odyssey/code/RUN_FND.py").read())

It resolves and checks every code, builds both arms, applies the gates, and queries outcomes only if they pass. The
complete results stay in <run>/INTERNAL. The joint release gate then writes <run>/release/ALL_TABLES.txt, or nothing. It
prints one STATUS line and that path; read the file, and copy it out only if you approve it."""
import sys
from pathlib import Path

REPO = Path(globals().get("REPO", Path.home() / "repos" / "new-topic03"))
CDR = globals().get("CDR", "wb-silky-artichoke-2408.C2025Q4R6")
BUCKET = globals().get("BUCKET", "ruti_runs")
OUT_DIR = globals().get("OUT_DIR", "")                  # only with BUCKET = "": a folder on the app disk, not permanent
MODE = globals().get("MODE", "full")                    # "design" stops after the gates, before any outcome query
EHR_SRC_RX = globals().get("EHR_SRC_RX", r"^EHR site")
MAX_GIB = globals().get("MAX_GIB", 200)                 # one query
MAX_TOTAL_GIB = globals().get("MAX_TOTAL_GIB", 600)     # the whole run
REFRESH = globals().get("REFRESH", False)

_code = REPO / "topics" / "03-fnd-diagnostic-odyssey" / "code"
if not (_code / "fnd_pipeline.py").exists():
    raise SystemExit(f"STOPPED: {_code} does not hold this study's code. Update the clone in {REPO} first.")
for _p in (str(REPO), str(_code)):
    sys.path = [p for p in sys.path if p != _p]
    sys.path.insert(0, _p)
for _m in ("aou_core", "pmcore", "fnd_config", "fnd_sql", "fnd_core", "fnd_release", "fnd_pipeline"):
    sys.modules.pop(_m, None)                           # a git pull in a running kernel must reach the code
import aou_core as _C  # noqa: E402
import fnd_pipeline as _S  # noqa: E402

if BUCKET:
    _root = _C.bucket_mount(BUCKET)
    if _root is None:
        raise SystemExit(f"STOPPED: bucket {BUCKET} is not mounted here. In the terminal: wb resource mount")
elif OUT_DIR:
    _root = Path(OUT_DIR).expanduser()
else:
    raise SystemExit("STOPPED: set BUCKET, or BUCKET = \"\" and OUT_DIR.")
_root = Path(_root) / "new_runs" / "topic03_fnd"
_run = _root / __import__("datetime").datetime.now(__import__("datetime").timezone.utc).strftime("%Y%m%dT%H%M%SZ")
_C.CFG.update(project="FND03", cdr=CDR, run_dir=str(_run), state_dir=str(_root / "shared"))
if not _C.CFG.get("q_override") and not _C.bq_preflight():
    raise SystemExit("STOPPED: BigQuery is not usable from this app; the fix is printed above.")
FND_STATUS = _S.main(MODE, EHR_SRC_RX, REFRESH, MAX_GIB, MAX_TOTAL_GIB)
