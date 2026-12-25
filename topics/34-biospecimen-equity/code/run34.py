"""run34.py - the one entry point of topic 34. Paste into one notebook cell (RUN-34.md):

    REPO = "/home/jupyter/repos/new"; BUCKET = "ruti_runs"
    exec(open(f"{REPO}/topics/34-biospecimen-equity/code/run34.py").read())

Order: gates G0 to G9; the whole analysis on exact numbers, saved as INTERNAL files that stay in the Workbench; a release
candidate; one joint disclosure gate (G10) over its tables, figures and prose. Only a candidate that passes reaches
release/. Whatever happens, release/ALL_TABLES.txt says what happened and is the one file to read and send back.
Optional settings in the same cell: GATES_ONLY = True; REFRESH = True; DATE_MAP = {"availability column": "date column"}
if G2 asks for it; SIGNED = "initials" once the protocol is signed.
"""
import hashlib
import shutil
import subprocess
import sys
import traceback
from pathlib import Path


def run34(settings):
    repo = Path(settings.get("REPO", "/home/jupyter/repos/new"))
    code = repo / "topics" / "34-biospecimen-equity" / "code"
    if not (code / "config34.py").exists():
        raise SystemExit(f"STOPPED: {code} not found. Clone or update the repo in {repo} first.")
    # Drop every module of this repo that an earlier cell or an earlier pull left in the kernel.
    for m in {f.stem for f in repo.glob("*.py")} | {f.stem for f in repo.glob("topics/*/code/*.py")}:
        sys.modules.pop(m, None)
    here = [str(code), str(repo)]
    sys.path[:] = here + [p for p in sys.path if p not in here]
    import pandas as pd
    import analysis34 as AN
    import aou_core as C
    import config34 as K
    import extract34 as E
    import figures34 as F
    import release34 as L
    import wbres as W

    C.CFG.update(cdr="", project="T34", version=K.VERSION, hide_max=K.SMALL)
    if settings.get("OUT_DIR"):
        root = Path(settings["OUT_DIR"]).expanduser()
        print("NOTE: OUT_DIR is on the app disk, which goes when the app is deleted.")
    else:
        bucket = settings.get("BUCKET", "ruti_runs")
        mnt = C.bucket_mount(bucket)
        if mnt is None:
            raise SystemExit(f"STOPPED: bucket {bucket} is not mounted. In a terminal: wb resource mount")
        root = mnt / "new_runs"
    home = root / "topic34"
    C.CFG.update(own_bucket=settings.get("BUCKET", ""), run_root=str(root), run_dir=str(home), state_dir=str(home))
    C.STATE["run"] = None
    C.CFG.update(settings.get("_TEST_CFG") or {})   # the offline suite's fake BigQuery; never set in the Workbench
    out, private, staged = home / "release", home / "INTERNAL_never_copy_out", home / "INTERNAL_never_copy_out" / "candidate"
    for d in (out, private):                       # this runner's own folders: two versions of a table can be subtracted
        shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True)

    used = [f for f in sorted(code.glob("*.py")) if f.name != "test_synthetic.py"] + [repo / f for f in ("aou_core.py", "pmcore.py", "wbres.py")]
    sha = hashlib.sha256(b"".join(f.read_bytes() for f in used)).hexdigest()[:12]
    try:
        git = lambda *a: subprocess.run(["git", "-C", str(repo), *a], capture_output=True, text=True, timeout=30).stdout.strip()  # noqa: E731
        commit = git("rev-parse", "--short=12", "HEAD") + (" with local edits" if git("status", "--porcelain", "-uno") else "")
    except Exception:
        commit = ""
    head = [f"TOPIC 34 | {K.VERSION} | code {sha} | commit {commit or 'unknown'}",
            f"Protocol sign-off stated in the cell: {'yes' if settings.get('SIGNED') else 'none'}"]
    if C.CFG.get("q_override"):
        head.insert(0, "*** SYNTHETIC TEST DATA, NOT ALL OF US ***")
    gates = lambda: {"1": ("Gates", pd.DataFrame(E.GATES, columns=["gate", "check", "result", "detail"]), "")}  # noqa: E731

    def only_gates(status):
        """No result leaves: the gate table alone, itself scanned."""
        text = L.body(head, status, gates())
        found = L.prose_findings(text, "gate table")
        if found:
            text = "\n".join([*head, "STATUS: stopped; the gate table itself did not pass the text scan (" + "; ".join(found) + "). Read it on screen in the Workbench."]) + "\n"
        shutil.rmtree(staged, ignore_errors=True)
        (out / "ALL_TABLES.txt").write_text(text)
        print("\n" + text)
        print(f"No result was released. Send back ONLY {out / 'ALL_TABLES.txt'}")

    a = None
    try:
        # Resolve the workspace-linked CDR, not a hardcoded project or synthetic fallback.
        refs = W.list_resources()
        cdrs = set(refs.loc[refs["dataset"].eq(K.CDR_EXPECTED) & refs["status"].eq("ok"), ["project", "dataset"]].itertuples(index=False, name=None))
        cdr = settings.get("CDR") if settings.get("_TEST_CFG") else (".".join(next(iter(cdrs))) if len(cdrs) == 1 else "")
        E.gate("G0a", "exactly one linked v9 CDR", bool(cdr) and (settings.get("_TEST_CFG") is not None or len(cdrs)==1),
               "linked" if cdr else "missing or ambiguous")
        C.CFG["cdr"] = cdr
        X = E.run(settings.get("MAX_GIB", 120), settings.get("REFRESH", False), settings.get("DATE_MAP"),
                  settings.get("EHR_SRC_RX", r"^EHR site"))
        if settings.get("GATES_ONLY"):
            only_gates("GATES ONLY: G0 to G8 passed, nothing analysed")
            return None
        # Phase 1: everything on exact numbers, kept inside.
        a = AN.Analysis(X)
        a.run()
        for k, d in a.INTERNAL.items():
            d.to_csv(private / f"t34_{k}_INTERNAL.csv", index=False)
        # Phase 2: the candidate, and one gate over all of it.
        # Earlier outputs may be assessed only inside the Workbench. Require a verified
        # never-exported attestation or an explicitly reviewed prior-release ledger.
        ledger = settings.get("PRIOR_RELEASE_LEDGER")
        if settings.get("EARLIER_NEVER_LEFT") is not True:
            E.gate("G10p", "earlier egress independently reviewed", isinstance(ledger, dict) and ledger.get("reviewed") is True
                   and set(ledger.get("window", {})) == set(K.DISEASES) and bool(ledger.get("before")) and ledger.get("listed") is not None,
                   "reviewed ledger supplied" if isinstance(ledger, dict) and ledger.get("reviewed") is True else
                   "verify that earlier outputs never left, or supply local-only reviewed ledger")
            K.PRIOR_WINDOW = ledger["window"]
            K.PRIOR_BEFORE = tuple(ledger["before"])
            K.PRIOR_LISTED = ledger["listed"]
        a.release_tables()
        pd.DataFrame(a.R.rows, columns=["table", "cohort", "stage", "variable", "level", "exact"]).to_csv(
            private / "t34_register_INTERNAL.csv", index=False)
        a.T["1"] = gates()["1"]
        figs = [(F.cascade, "3", ())] + ([(F.representation, "5a", (a.primary_verdict,))] if a.enough else [])
        status, extra = ("COMPLETE", [f"PRIMARY RESULT: {a.primary_verdict}. Across sensitivity analyses: {a.robust}"]) if a.enough else \
            ("CASCADE ONLY: gate G9 did not pass, so composition was not analysed", [])
        drawn = L.stage(staged, head, status, a.T, extra, figs)
        bad = L.joint_gate(staged, drawn, a, head)
        E.gate("G10", "tables, figures and prose, read together and with the earlier release, give away no small count", not bad,
               "; ".join(bad) or "nothing found")
        a.T["1"] = gates()["1"]                    # now with G10 in it, and through the same gate again
        drawn = L.stage(staged, head, status, a.T, extra, figs)
        bad = L.joint_gate(staged, drawn, a, head)
        if bad:
            raise E.Stop("G10: the final file did not pass")
    except E.Stop as exc:
        only_gates(f"STOPPED AT A GATE, no result was released. {exc}")
        if a is not None:
            print("The exact INTERNAL tables were kept in the Workbench.")
        return None
    except Exception as exc:
        # The message of an unexpected error can hold data, so only its type and place are written.
        at = traceback.extract_tb(exc.__traceback__)[-1]
        only_gates(f"FAILED, no result was released: {type(exc).__name__} at {Path(at.filename).name}:{at.lineno}")
        raise RuntimeError("topic34 failed; inspect the internal traceback only within the Workbench") from None
    shutil.rmtree(out)
    shutil.move(str(staged), str(out))
    print("\n" + (out / "ALL_TABLES.txt").read_text())
    print(f"RELEASE CANDIDATE, gate passed: {out}\nRead it first; taking it out of the Workbench is your decision. Copy ONLY ALL_TABLES.txt and "
          "the two PNG files from that folder. Never copy anything with INTERNAL in its name.")
    return a


T34 = run34(globals())
