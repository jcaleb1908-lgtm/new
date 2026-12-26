"""disclose34.py - disclosure control for topic 34 (protocol section 14).

Pool, never blank. A blank cell in a table whose total is shown can be solved by subtraction, so any level that cannot
be shown is merged with another one, and the merged row has to pass the same test. Then a rank check asks whether small
cells can be solved across tables, and an independent audit re-derives every structural difference before release.

"small" everywhere means a count of 1 to 20.
"""
import re

import numpy as np
import pandas as pd

import config34 as K

POOL = "Levels combined (too few to show apart)"


def small(x):
    x = np.asarray(x, dtype=float)
    return (x >= 1) & (x <= K.SMALL)


def shown(n, base=None):
    """A count as printed. Callers must already have established that it may be shown; this refuses if not."""
    n = int(n)
    if small(n):
        raise RuntimeError("a count of 1 to 20 reached the formatter: refused")
    if n == 0:
        return 0
    base = base or K.ROUND
    r = int(base * np.floor(n / base + 0.5))
    return max(r, 25)


def near_prior(public, new, base=None):
    """Is a new count so close to an already public one that their difference could be a small group? Conservative by the
    rounding step, and exact equality counts too."""
    return public is not None and abs(int(public) - int(new)) <= K.SMALL + (base or K.ROUND)


def read_ledger(ledger, diseases, parts):
    """The reviewer's record of the earlier release, checked for completeness. Returns ({part: {disease: count or None}},
    everyone listed, problems). A problem names the place, never a number. None: the earlier table did not show it."""
    if not isinstance(ledger, dict):
        return {}, None, ["no ledger supplied"]
    bad = [] if ledger.get("reviewed") is True else ["reviewed is not True"]
    bad += [f"unknown entry {str(k)[:40]}" for k in ledger if k not in {*parts, "reviewed", "listed"}]
    def number(x, where):
        if x == "not shown":
            return None
        if isinstance(x, bool) or not isinstance(x, (int, np.integer)) or x < 0:
            bad.append(f"{where} is not filled in")
        elif small(x):
            bad.append(f"{where} is a count that must not be shown; enter 'not shown'")
        return x if isinstance(x, (int, np.integer)) and not isinstance(x, bool) else None
    out = {}
    for p in parts:
        d = ledger.get(p)
        if not isinstance(d, dict) or set(d) != set(diseases):
            bad.append(f"{p} needs exactly one entry per disease")
            continue
        out[p] = {k: number(d[k], f"{p}/{k}") for k in diseases}
    listed = number(ledger.get("listed"), "listed")
    if not bad:                                    # a swapped or mistyped entry breaks the order the counts must have
        for k in diseases:
            chain = [out[p][k] for p in ("cohort", "documented_available", "before", "window")]
            chain = [x for x in chain if x is not None]
            if chain != sorted(chain, reverse=True):
                bad.append(f"{k}: the counts do not get smaller from cohort to window")
            a, c, z = (out[p][k] for p in ("cohort", "documented_available", "no_inventory_record"))
            if None not in (a, c, z) and z > a - c:
                bad.append(f"{k}: cohort, available and no_inventory_record do not fit together")
    return out, listed, bad


def pct(k, n, digits=0):
    """A percentage, or a statement that it cannot be shown, when k or n-k is small."""
    k, n = int(k), int(n)
    if n <= K.SMALL or small(k) or small(n - k):
        return "not shown"
    return f"{100 * k / n:.{digits}f}"


def with_differences(X, stages, nested):
    """Stack stage counts and the differences between nested stages: everything a reader can get by subtraction.
    X: {stage: array}. Transitive pairs are included."""
    pairs = closure(nested)
    rows = [X[s] for s in stages]
    rows += [X[a] - X[b] for a, b in pairs if a in stages and b in stages]
    return np.stack(rows).astype(float)


def closure(nested):
    p = set(nested)
    while True:
        new = {(a, d) for a, b in p for c, d in p if b == c} - p
        if not new:
            return sorted(p)
        p |= new


def usable_stages(T, stages, nested, core=()):
    """Drop stages until no shown total and no difference of two shown totals is small. T: {stage: array of cohort totals}.
    A stage in `core` is dropped last; the caller must check whether one was lost."""
    keep = list(stages)
    order = [s for s in reversed(stages) if s not in core] + [s for s in reversed(stages) if s in core]
    def bad(ks):
        return bool(small(with_differences(T, ks, nested)).any())
    while bad(keep):
        # Prefer a single removal that fixes everything; otherwise take away the first non-core stage involved.
        one = [s for s in order if s in keep and not bad([k for k in keep if k != s])]
        keep.remove(one[0] if one else next(s for s in order if s in keep))
        if not keep:
            break
    return keep


def pool_levels(Y, must=()):
    """Which levels to pool. Y: quantities x levels (counts and differences). Returns a set of level positions such that
    every level left alone and the pooled sum are free of small values in every quantity."""
    n = Y.shape[1]
    H = {j for j in range(n) if small(Y[:, j]).any()} | set(must)
    if not Y[:, sorted(H)].any():
        return H                                   # only empty levels, or nothing to pool
    while small(Y[:, sorted(H)].sum(axis=1)).any():
        rest = [j for j in range(n) if j not in H and Y[:, j].any()]
        if not rest:
            break
        H.add(min(rest, key=lambda j: (Y[0, j], j)))
    return H


def _in_span(R, v):
    if not len(R):
        return False
    sol, *_ = np.linalg.lstsq(R.T, v, rcond=None)
    return bool(np.linalg.norm(R.T @ sol - v) < 1e-7)


def protect(Yall, Ycoh):
    """Pooling for one variable shown for the pooled cohort (all stages) and for each disjoint disease cohort (core
    stages). Yall: quantities x levels. Ycoh: quantities x cohorts x levels.
    Returns (levels pooled in the pooled cohort, [levels pooled in each cohort])."""
    q, D, L = Ycoh.shape
    HU = pool_levels(Yall)
    H = [pool_levels(Ycoh[:, d, :], must=HU) for d in range(D)]
    cell = lambda d, l: d * L + l  # noqa: E731
    flat = Ycoh.reshape(q, D * L)
    for _ in range(D * L + 1):
        rows = []
        for d in range(D):
            for l in range(L):
                if l not in H[d]:
                    v = np.zeros(D * L); v[cell(d, l)] = 1; rows.append(v)
            v = np.zeros(D * L); v[[cell(d, l) for l in H[d]]] = 1; rows.append(v)
        for l in range(L):
            if l not in HU:
                v = np.zeros(D * L); v[[cell(d, l) for d in range(D)]] = 1; rows.append(v)
        v = np.zeros(D * L); v[[cell(d, l) for d in range(D) for l in HU]] = 1; rows.append(v)
        R = np.array([r for r in rows if r.any()])
        targets = [[cell(d, l)] for d in range(D) for l in H[d]]
        targets += [[cell(d, a), cell(d, b)] for d in range(D) for a in H[d] for b in H[d] if a < b]
        targets += [[cell(a, l), cell(b, l)] for l in range(L) for a in range(D) for b in range(a + 1, D)
                    if l in H[a] and l in H[b]]
        targets += [[cell(d, l) for d in range(D) if l in H[d]] for l in range(L)
                    if l not in HU and any(l in h for h in H)]          # pooled cohort minus the diseases shown
        leak = None
        for t in targets:
            if small(flat[:, t].sum(axis=1)).any():
                v = np.zeros(D * L); v[t] = 1
                if _in_span(R, v):
                    leak = t
                    break
        if leak is None:
            return HU, H
        lv = {c % L for c in leak}
        cand = [(Ycoh[0, d, l], d, l) for d in range(D) for l in range(L)
                if l not in H[d] and Ycoh[0, d, l] > 0 and (l in lv or d in {c // L for c in leak})]
        if not cand:
            cand = [(Ycoh[0, d, l], d, l) for d in range(D) for l in range(L) if l not in H[d] and Ycoh[0, d, l] > 0]
        if not cand:
            raise RuntimeError("disclosure pooling did not converge")
        _, d, l = min(cand)
        H[d] = pool_levels(Ycoh[:, d, :], must=H[d] | {l})
    raise RuntimeError("disclosure pooling did not converge")


class Register:
    """Every count that leaves is recorded here with its exact value and where it sits. audit() is written apart from
    the pooling code above and shares none of its logic except the definition of small."""

    def __init__(self):
        self.rows = []

    def add(self, table, cohort, stage, variable, level, n):
        self.rows.append((table, cohort, stage, variable, level, int(n)))

    def audit(self, nested, cohorts, pooled, timing_contains=()):
        """Reasons not to release. Never includes a number, so the message itself is safe."""
        bad = set()
        d = pd.DataFrame(self.rows, columns=["table", "cohort", "stage", "variable", "level", "n"])
        if d.empty:
            return ["nothing was registered"]
        sm = lambda s: s.between(1, K.SMALL)  # noqa: E731
        for r in d.loc[sm(d["n"])].itertuples():
            bad.add(f"table {r.table}: small count at {r.cohort}/{r.stage}/{r.variable}")
        u = d.drop_duplicates(["cohort", "stage", "variable", "level"])
        if d.groupby(["cohort", "stage", "variable", "level"])["n"].nunique().gt(1).any():
            bad.add("one quantity has two values in two tables")
        for a, b in closure(list(nested) + list(timing_contains)):
            m = u[u["stage"].eq(a)].merge(u[u["stage"].eq(b)], on=["cohort", "variable", "level"], suffixes=("", "_in"))
            for r in m.loc[sm(m["n"] - m["n_in"])].itertuples():
                bad.add(f"{a} minus {b} is small at {r.cohort}/{r.variable}")
            if (m["n"] < m["n_in"]).any():
                bad.add(f"{b} is not inside {a}")
        # levels against their total, and the pooled cohort against the disease cohorts
        tot = u[u["variable"].eq("total")].set_index(["cohort", "stage"])["n"]
        for (co, st, va), g in u[~u["variable"].eq("total")].groupby(["cohort", "stage", "variable"]):
            if (co, st) in tot.index:
                if small(tot[(co, st)] - g["n"].sum()):
                    bad.add(f"levels leave a small remainder at {co}/{st}/{va}")
        inner = u[u["cohort"].isin(cohorts)]
        for (st, va, le), g in inner.groupby(["stage", "variable", "level"]):
            top = u[u["cohort"].eq(pooled) & u["stage"].eq(st) & u["variable"].eq(va) & u["level"].eq(le)]
            if le != POOL and len(top):
                if small(int(top["n"].iloc[0]) - g["n"].sum()):
                    bad.add(f"the pooled cohort minus the diseases is small at {st}/{va}")
        return sorted(bad)


COUNT_COL = re.compile(r"^(people|n)\b", re.I)


def scan_released(df, name):
    """Last look at a table exactly as it will be written."""
    out = []
    for c in df.columns:
        if re.search(r"person_id|research_id|participant_id", str(c), re.I):
            out.append(f"{name}: identifier column")
        if COUNT_COL.search(str(c)):
            v = pd.to_numeric(df[c], errors="coerce")
            if small(v.fillna(0)).any():
                out.append(f"{name}: small count in a count column")
    text = " ".join(df.astype(str).to_numpy().ravel())
    if re.search(r"\b(19|20)\d\d-\d\d-\d\d\b", text):
        out.append(f"{name}: a calendar date")
    return out
