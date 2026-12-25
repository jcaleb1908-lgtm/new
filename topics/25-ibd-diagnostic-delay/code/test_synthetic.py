"""Checks for topic 25: the arithmetic, the simulation against known truths, both gates' pass and fail cases, and the
runner's refusal. Synthetic only."""
import math
import sys
from pathlib import Path
from statistics import NormalDist

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(HERE), str(ROOT)]
import interval_gate as G  # noqa: E402


def check(name, ok):
    print(("ok    " if ok else "FAIL  ") + name)
    if not ok:
        raise SystemExit(1)


def raises(f, *a, **k):
    try:
        f(*a, **k)
    except ValueError:
        return True
    return False


# size
check("cases and years undo each other", abs(G.years_needed(G.new_cases(10, 15.9, share=1), 15.9) - 10) < 1e-9)
r = np.random.default_rng(1)
need = G.people_needed(1.3, 0.5)
n1, n0 = round(need * .4), round(need * .6)
a, b = r.binomial(n1, .65, 40_000) / n1, r.binomial(n0, .5, 40_000) / n0
power = (np.abs(a - b) / np.sqrt(a * (1 - a) / n1 + b * (1 - b) / n0) > 1.959964).mean()
check(f"the sample size gives about 80% power in simulated trials ({power:.2f})", 0.78 < power < 0.83)
check("the default illustrative size scenario fails", G.size_verdict()[0] == "FAIL")
check("the illustrative size scenario can pass", G.size_verdict(enrich=4)[0] == "PASS")
check("a share above 1 is refused", raises(G.new_cases, 10, 15.9, share=1.2))
check("a ratio of 1 is refused", raises(G.people_needed, 1.0, 0.5))
check("a risk above 1 is refused", raises(G.people_needed, 1.5, 0.8))

# capture
check("equal care days means no points lost", G.points_lost(0) == 0)
check("the uninsured go the other way from Medicaid", G.points_lost(-42.5) < 0 < G.points_lost(74.1))
below = {d: NormalDist(math.log(15.6 * 30.44), 1.1).cdf(math.log(d)) for d in (365.25, 5 * 365.25)}
truth = 1 - below[365.25] / below[5 * 365.25]          # over 12 months, among intervals of 5 years or less
for w in G.WAYS:
    full = G.recorded(w, 1 - 1e-9)
    check(f"with all care visible, {w} gives back the truth ({truth:.3f})", abs(full[1] - truth) < 0.01)
check("equal capture gives a ratio of exactly 1", all(x == 1 for x in G.false_ratios(0).values()))
check("a truly longer wait still shows", G.recorded("scattered", .48, 1.5)[1] > G.recorded("scattered", .48)[1])
v, lo, hi = G.capture_verdict(G.points_lost(78.2))
check("the capture gate fails for the lowest income group", v == "FAIL")
check("the false difference can go either way", lo < 0.97 and hi > 1.03)
check("keeping only engaged people does not rescue it", G.capture_verdict(G.points_lost(78.2), True)[0] == "FAIL")
check("the capture gate passes for a small loss", G.capture_verdict(4)[0] == "PASS")
check("an unknown way is refused", raises(G.recorded, "other", 0.5))
check("a visible share of 0 is refused", raises(G.recorded, "scattered", 0.0))

# the runner refuses the old cell, by number and by name, before it opens anything
for stage, topic in (("topic", "25"), ("topic", "V25_ibd_delay"), ("parked", "25")):
    try:
        exec((ROOT / "RUN_PM_IN_WORKBENCH.py").read_text(), {"REPO": str(ROOT), "STAGE": stage, "TOPIC": topic})
        said = ""
    except SystemExit as e:
        said = str(e)
    check(f"the runner refuses {stage} {topic}", said.startswith("STOPPED, nothing was run: topic 25 is DROPPED"))
# Direct execution (e.g. an old paste cell) must also stop before any import or extraction.
try:
    exec(compile((ROOT / "V25_ibd_delay.py").read_text(), "V25_ibd_delay.py", "exec"), {"__name__": "__main__"})
    said = ""
except SystemExit as e:
    said = str(e)
check("the historical topic cell itself refuses direct execution", said.startswith("STOPPED, nothing was run: topic 25 is DROPPED"))
print("ALL PASSED")
