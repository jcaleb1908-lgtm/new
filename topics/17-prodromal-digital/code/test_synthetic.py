"""Checks for power_gate.py: the formula against simulated people, and that the gate can both pass and fail."""
import random
import sys
from pathlib import Path
from statistics import fmean, variance

sys.path.insert(0, str(Path(__file__).resolve().parent))
import power_gate as G  # noqa: E402


def simulated_power(effect, n, sd, reps=3000, seed=17):
    """Simulate each person's change, test the difference in means, count rejections."""
    rng, hits = random.Random(seed), 0
    for _ in range(reps):
        a = [rng.gauss(-effect, sd) for _ in range(n)]
        b = [rng.gauss(0, sd) for _ in range(n * G.RATIO)]
        hits += abs(fmean(a) - fmean(b)) / (variance(a) / len(a) + variance(b) / len(b)) ** 0.5 > 1.96
    return hits / reps


def check(name, ok):
    print(("ok    " if ok else "FAIL  ") + name)
    if not ok:
        raise SystemExit(1)


sd = G.SDS["optimistic"]
check("no effect gives a 5% false-positive rate", abs(simulated_power(0, 147, sd) - 0.05) < 0.015)
for eff, n in ((317, 147), (380, 75)):
    check(f"formula matches simulation at {eff} steps, {n} cases",
          abs(simulated_power(eff, n, sd) - G.power(eff, n, sd)) < 0.03)
check("detectable effect has 80% power", abs(G.power(G.detectable(147, sd), 147, sd) - 0.80) < 0.001)
need = G.cases_needed(380, sd)
check("cases_needed is the smallest n that passes", G.power(380, need, sd) >= 0.7999 > G.power(380, need - 1, sd))
check("SDs run optimistic < central < wide", G.SDS["optimistic"] < G.SDS["central"] < G.SDS["wide"])
check("the gate fails on the real count", G.verdict()[0] == "FAIL")
real, G.CEILING = G.CEILING, 1000
check("the gate would pass with 1,000 cases", G.verdict()[0] == "PASS")
G.CEILING = real
print("ALL PASSED")
