"""lock.py - the protocol freeze. PROTOCOL_LOCK.json holds the hash of the protocol and of every file that makes a result.

  python topics/10-zoster-phn/code/lock.py          check
  python topics/10-zoster-phn/code/lock.py --write  freeze again, only with an entry in the amendment log of PROTOCOL.md
"""
import hashlib
import json
import sys
from pathlib import Path

CODE = Path(__file__).resolve().parent
REPO = CODE.parents[2]
FILES = ["topics/10-zoster-phn/PROTOCOL.md"] + [f"topics/10-zoster-phn/code/{n}" for n in (
    "z10_config.py", "z10_core.py", "RUN_Z10.py", "make_figures.py", "lock.py")] + ["aou_core.py"]
LOCK = CODE / "PROTOCOL_LOCK.json"


def digest(f):
    return hashlib.sha256((REPO / f).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def changed():
    """Files that differ from the frozen version."""
    want = json.loads(LOCK.read_text())["files"]
    return [f for f in FILES if want.get(f) != digest(f)]


def code_id():
    return hashlib.sha256("".join(digest(f) for f in FILES).encode()).hexdigest()[:12]


if __name__ == "__main__":
    if "--write" in sys.argv:
        sys.path.insert(0, str(CODE))
        import z10_config
        LOCK.write_text(json.dumps({"version": z10_config.VERSION, "files": {f: digest(f) for f in FILES}}, indent=1) + "\n")
    bad = changed()
    print(f"code {code_id()}: " + ("frozen, nothing changed" if not bad else "CHANGED since the freeze: " + ", ".join(bad)))
    sys.exit(bool(bad))
