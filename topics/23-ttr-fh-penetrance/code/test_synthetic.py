"""Checks for topic 23: the gate against simulated people, the gate's failure cases, and the disclosure rule in V23."""
import ast
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(HERE), str(ROOT)]
import identification_gate as G  # noqa: E402
import topicmap as TM  # noqa: E402


def check(name, ok):
    print(("ok    " if ok else "FAIL  ") + name)
    if not ok:
        raise SystemExit(1)


def raises(f, *a):
    try:
        f(*a)
    except ValueError:
        return True
    return False


def simulate(has_disease, recognition, n=200_000, seed=23):
    """Share of flagged carriers with a code, when only the truly ill can be recognised."""
    rng = random.Random(seed)
    return sum(rng.random() < has_disease and rng.random() < recognition for _ in range(n)) / n


ttr, fh = simulate(0.27, 0.20), simulate(1.0, 0.20)
check("equal recognition still shows a gap in codes", abs((fh - ttr) - G.false_gap(0.20, 0.27)) < 0.01)
check("the formula gives back the true recognition", abs(G.recognised(ttr, 0.27) - 0.20) < 0.01)
check("the gate fails on the published range", G.verdict()[0] == "FAIL")
check("the gate passes when the share with disease is known", G.verdict(shares=[0.50, 0.55])[0] == "PASS")
check("more coded than ill is refused", raises(G.recognised, 0.5, 0.2))
check("a zero share is refused", raises(G.recognised, 0.1, 0.0))

# V23's own masking helper, taken from the file so the test breaks if the file changes.
src = ast.parse((ROOT / "V23_penetrance_counts.py").read_text())
fn = next(x for x in src.body if isinstance(x, ast.FunctionDef) and x.name == "_nested")


class np:  # noqa: N801
    nan = float("nan")


class C:
    hide_max = staticmethod(lambda: 20)


ns = {"np": np, "C": C}
exec(compile(ast.Module([fn], []), "V23", "exec"), ns)
nested, hidden = ns["_nested"], lambda x: x != x
check("a cell 1 to 20 below its parent is hidden", hidden(nested(480, 500)) and hidden(nested(499, 500)))
check("a cell 0 or 21 below its parent is shown", nested(500, 500) == 500 and nested(479, 500) == 479)
check("a cell is hidden when either of its two parents gives it away",
      hidden(nested(200, 900, 210)) and hidden(nested(200, 210, 900)) and nested(200, 900, 300) == 200)
use = (ROOT / "V23_penetrance_counts.py").read_text()
check("the overlap row is checked against both of its parents", "len(hf), len(amy))" in use)
check("the runner refuses V23", "V23_penetrance_counts" in TM.ON_HOLD)
print("ALL PASSED")
