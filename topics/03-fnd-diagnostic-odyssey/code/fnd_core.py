"""fnd_core.py - topic 03. Matching, weighted count models, and the disclosure rules. No query and no file access."""
import re

import numpy as np
import pandas as pd
from scipy import stats

import aou_core as C
import fnd_config as F


class GateStop(Exception):
    """A deliberate stop: the data cannot support the study. Anything else that stops the run is a bug, and the
    runner reports the two differently, so that a broken cell is never read as a verdict on the data."""


# ------------------------------------------------------------------------------------------------ disclosure
def r50(n):
    """Every cohort size outside Table 1 is rounded to the nearest 50, so two sizes can never be subtracted to
    recover a group of 1 to 20 people."""
    n = int(n)
    return "0" if n == 0 else "<=20" if n <= 20 else f"~{max(50, int(round(n / 50.0)) * 50):,}"


def small(n):
    return 1 <= int(n) <= C.hide_max()


def unsafe_pairs(flags, known=None):
    """Pairs (a, b) where b sits inside a and a holds 1 to 20 more people: subtracting one from the other gives them
    away. known: groups already shown elsewhere. Each pair names a flag of `flags` first or second, never two knowns."""
    M = {**{("known", k): np.asarray(v, bool) for k, v in (known or {}).items()},
         **{k: np.asarray(v, bool) for k, v in flags.items()}}
    names = list(M)
    if not names:
        return []
    I = np.column_stack([M[k] for k in names]).astype(float)
    both = (I.T @ I).round().astype(int)                       # people in both groups; the diagonal is each group's size
    n = np.diag(both)
    return [(names[i], names[j]) for i in range(len(names)) for j in range(len(names))
            if i != j and both[i, j] == n[j] and small(n[i] - n[j]) and (names[i] in flags or names[j] in flags)]


def safe_flags(flags, known=None):
    """flags: {name: boolean array over the people of ONE arm}. Returns the names whose share must be hidden, because
    the count, its complement, its difference from a group it contains or sits in, or any linear combination of the
    shown counts would give away 1 to 20 people."""
    n = len(next(iter(flags.values())))
    cnt = {k: int(np.sum(v)) for k, v in flags.items()}
    out = {k for k, c in cnt.items() if c == 0 or small(c) or small(n - c)}
    for a, b in unsafe_pairs({k: v for k, v in flags.items() if k not in out}, known):
        if not {a, b} & out:                                   # hide the smaller of the two that can still be hidden
            out.add(b if b in flags else a)
    left = {k: v for k, v in flags.items() if k not in out}
    M = {("all",): np.ones(n, bool), **{("known", k): v for k, v in (known or {}).items()}, **left}
    base = {k for k in M if isinstance(k, tuple)}
    return out | {k for k in C.leak_hidden(M, np.ones(n), known=base)[0] if k in flags}


COUNT_COL = re.compile(r"^(n|n_.*|.*_n|persons?|people.*|cases|comparators|events?.*|count)$", re.I)


def release_problems(tables):
    """The last check before the review file is written. tables: {name: DataFrame as saved}. Returns problems."""
    bad = []
    for name, t in tables.items():
        for c in t.columns:
            if re.search(r"person_id|research_id|participant", str(c), re.I):
                bad.append(f"{name}: identifier column")
            s = t[c].astype(str).str.strip()
            if s.str.contains(r"\b(?:19|20)\d\d-\d\d-\d\d\b").any():
                bad.append(f"{name}: a calendar date in column {c}")
            if s.str.contains(r"(?<![\d.,~])\d{7,}(?![\d.])").any():
                bad.append(f"{name}: a long integer in column {c}")
            if PRIVATE.search(" ".join(s)):
                bad.append(f"{name}: a path, address or raw error in column {c}")
            if COUNT_COL.match(str(c)) and s.str.fullmatch(r"([1-9]|1\d|20)(\.0+)?").any():
                bad.append(f"{name}: a count of 1 to 20 in column {c}")
    return bad


PRIVATE = re.compile(r"/home/|/mnt/|/tmp/|gs://|s3://|Traceback|\w@\w+\.\w|_INTERNAL")
PEOPLE = r"(?:people|persons?|participants?|patients?|cases|comparators|individuals)"


def text_problems(text):
    """The same scan for everything that is not a cell: titles, captions, the summary, the status line."""
    bad = []
    if re.search(r"\b(?:19|20)\d\d-\d\d-\d\d\b", text):
        bad.append("text: a calendar date")
    if re.search(r"\b\d{7,}\b", text):
        bad.append("text: a long integer")
    if PRIVATE.search(text):
        bad.append("text: a path, address or raw error")
    if re.search(rf"(?<![\d.,~=-])(?:[1-9]|1\d|20)\s+{PEOPLE}\b", text, re.I) or \
            re.search(r"\b[nN]\s*=\s*(?:[1-9]|1\d|20)(?![\d.,]*\d)", text):
        bad.append("text: a count of 1 to 20 people")
    return bad


# ------------------------------------------------------------------------------------------------ matching
def band(x):
    for i, (lo, hi) in enumerate(F.INTENSITY_BANDS):
        if lo <= x <= hi:
            return i
    return -1


def match(cases, pool, key_map, use_site=True, use_band=True, seed=F.SEED):
    """Greedy nearest matching without replacement, up to F.RATIO comparators per case, one per case per round so that
    comparators are spread over cases. Exact on presentation (through key_map), sex, coding era, and unless told
    otherwise recording site and anchor-year intensity band; calipers on age and index date. Nothing here has seen an
    outcome. Returns one row per person with set_id, arm (1 = FND) and w (1 for a case, 1/m for its m comparators)."""
    ex = ["sex", "era"] + (["site"] if use_site else []) + (["band"] if use_band else [])
    rng = np.random.default_rng(seed)
    cases = cases.sort_values("person_id").reset_index(drop=True)
    cases = cases.iloc[rng.permutation(len(cases))].reset_index(drop=True)
    pool = pool.sort_values(["person_id", "index_date", "set_key"]).reset_index(drop=True)
    pool = pool.iloc[rng.permutation(len(pool))].reset_index(drop=True)        # ties are broken by this seeded order
    groups = {k: g.index.to_numpy() for k, g in pool.groupby(ex + ["set_key"], sort=False)}
    p_age, p_ord = pool["age"].to_numpy(float), pool["index_ord"].to_numpy(float)
    p_pid = pool["person_id"].to_numpy()
    cand = []
    for r in cases.itertuples():
        idx = [groups.get(tuple(getattr(r, c) for c in ex) + (k,)) for k in key_map[r.domain]]
        idx = [i for i in idx if i is not None]
        if not idx:
            cand.append(np.array([], int)); continue
        idx = np.concatenate(idx)
        da, dd = np.abs(p_age[idx] - r.age), np.abs(p_ord[idx] - r.index_ord)
        ok = (da <= F.CAL_AGE) & (dd <= F.CAL_DAYS)
        idx, dist = idx[ok], (da / F.CAL_AGE + dd / F.CAL_DAYS)[ok]
        cand.append(idx[np.argsort(dist, kind="stable")])
    used, at, got = set(), np.zeros(len(cases), int), [[] for _ in range(len(cases))]
    for _ in range(F.RATIO):
        for i, c in enumerate(cand):
            while at[i] < len(c):
                j = c[at[i]]; at[i] += 1
                if p_pid[j] not in used:
                    used.add(p_pid[j]); got[i].append(j)
                    break
    rows = []
    for i, js in enumerate(got):
        if js:
            rows.append(cases.iloc[[i]].assign(set_id=i, arm=1, w=1.0))
            rows.append(pool.iloc[js].assign(set_id=i, arm=0, w=1.0 / len(js), domain=cases["domain"].iloc[i]))
    if not rows:
        return cases.iloc[:0].assign(set_id=0, arm=0, w=0.0)
    return pd.concat(rows, ignore_index=True)


def reweight(d):
    """After a restriction: keep sets that still hold a case and a comparator, and spread weight over who is left."""
    d = d.copy()
    ok = d.groupby("set_id")["arm"].transform("max").eq(1) & d.groupby("set_id")["arm"].transform("min").eq(0)
    d = d.loc[ok].copy()
    m = d.loc[d["arm"].eq(0)].groupby("set_id").size()
    d["w"] = np.where(d["arm"].eq(1), 1.0, 1.0 / d["set_id"].map(m).astype(float))
    return d.reset_index(drop=True)


def smd_table(d, numeric, cats):
    """Weighted standardized mean differences. Rare category levels are pooled, not printed one by one."""
    rows, a, w = [], d["arm"].eq(1).to_numpy(), d["w"].to_numpy(float)

    def one(x):
        x = np.asarray(x, float)
        m1, m0 = np.average(x[a], weights=w[a]), np.average(x[~a], weights=w[~a])
        v1, v0 = np.average((x[a] - m1) ** 2, weights=w[a]), np.average((x[~a] - m0) ** 2, weights=w[~a])
        s = np.sqrt((v1 + v0) / 2)
        if s == 0:                                         # no spread in either arm: identical, or completely separated
            return m1, m0, 0.0 if m1 == m0 else np.inf
        return m1, m0, (m1 - m0) / s

    for c in numeric:
        m1, m0, s = one(d[c])
        rows.append({"covariate": c, "FND": round(m1, 2), "comparator": round(m0, 2), "SMD": round(s, 3)})
    for c in cats:
        v = d[c].astype(str)
        big = v.value_counts()
        worst = max((abs(one(v.eq(lv))[2]) for lv in big.index[big >= C.MIN_CELL]), default=0.0)
        rows.append({"covariate": f"{c} (largest over levels)", "FND": np.nan, "comparator": np.nan,
                     "SMD": round(worst, 3)})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ models
def irls(X, y, w, off=None, tol=1e-10, it=60):
    """Weighted Poisson log-link fit. Plain numpy, so 400 bootstrap refits take seconds."""
    off = np.zeros(len(y)) if off is None else off
    b = np.zeros(X.shape[1])
    b[0] = np.log(max(np.average(y, weights=w), 1e-8)) - np.average(off, weights=w)
    for _ in range(it):
        eta = np.clip(X @ b + off, -30, 30)
        mu = np.exp(eta)
        XtW = (X * (w * mu)[:, None]).T
        step = np.linalg.solve(XtW @ X, X.T @ (w * (y - mu)))
        b = b + step
        if np.max(np.abs(step)) < tol:
            return b, np.exp(np.clip(X @ b + off, -30, 30)), True
    return b, mu, False


def sandwich(X, y, w, mu, g):
    """Cluster-robust covariance (clusters = matched sets, or sites), with the G/(G-1) correction."""
    bread = np.linalg.inv((X * (w * mu)[:, None]).T @ X)
    codes = pd.factorize(g)[0]
    G = codes.max() + 1
    s = np.zeros((G, X.shape[1]))
    np.add.at(s, codes, X * (w * (y - mu))[:, None])
    return bread @ (s.T @ s) @ bread * G / (G - 1)


def build_x(d, covs, numeric, extra=None, outcome=None):
    """Intercept, `extra` columns (the exposure terms, first), then covariates centred and scaled. Constant columns go."""
    X, _ = C.design(d, list(covs), numeric=[c for c in numeric if c in d], outcome=outcome)
    for c in X:
        if X[c].nunique() > 2:
            X[c] = (X[c] - X[c].mean()) / X[c].std()
    X = X[[c for c in X if X[c].nunique() > 1]]
    if extra is not None:
        X = pd.concat([extra, X], axis=1)
    X.insert(0, "const", 1.0)
    return X.astype(float)


def gate_outcome(d, y, k, kind="count"):
    """M13, per arm and on both sides of a yes/no outcome. Returns 'ok' or the reason nothing is fitted."""
    pos, a = d[y].gt(0), d["arm"].eq(1)
    n1, n0 = int((pos & a).sum()), int((pos & ~a).sum())
    if min(n1, n0) < F.MIN_ARM:
        return f"not_feasible: fewer than {F.MIN_ARM} people with the outcome in an arm"
    if kind == "any" and min(int((~pos & a).sum()), int((~pos & ~a).sum())) < F.MIN_ARM:
        return f"not_feasible: fewer than {F.MIN_ARM} people without the outcome in an arm"
    if n1 + n0 < F.MIN_EPP * k:
        return f"not_feasible: fewer than {F.MIN_EPP} people with the outcome per parameter"
    return "ok"


def fit_ratio(d, y, covs=F.COVS_PRIMARY, numeric=F.NUMERIC, kind="count", cluster="set_id"):
    """Ratio of means (count outcome) or of proportions (yes/no outcome), FND over comparator: weighted log-link
    Poisson with variance clustered on the matched set. The whole coefficient vector is read, not one row (M12)."""
    out = {"ratio": np.nan, "lo": np.nan, "hi": np.nan, "p": np.nan, "status": "", "se": np.nan}
    if d["arm"].nunique() < 2:
        return {**out, "status": "not_feasible: one arm is empty"}
    yv = d[y].to_numpy(float) if kind == "count" else d[y].gt(0).to_numpy(float)
    X = build_x(d, covs, numeric, pd.DataFrame({"arm": d["arm"].astype(float)}),
                outcome=pd.Series(yv, index=d.index) if kind == "any" else None)
    st = gate_outcome(d, y, X.shape[1], kind)
    if st != "ok":
        return {**out, "status": st}
    if np.linalg.matrix_rank(X.to_numpy()) < X.shape[1]:
        return {**out, "status": "not_estimable: covariates are collinear"}
    if d[cluster].nunique() < 2:
        return {**out, "status": "not_estimable: fewer than two variance clusters"}
    A, w = X.to_numpy(), d["w"].to_numpy(float)
    try:
        b, mu, ok = irls(A, yv, w)
        V = sandwich(A, yv, w, mu, d[cluster])
    except np.linalg.LinAlgError:
        return {**out, "status": "not_estimable: singular information matrix"}
    se = np.sqrt(np.diag(V))
    if not ok or not np.isfinite(se).all() or np.abs(b).max() > C.DIVERGENT_LOG:
        return {**out, "status": "not_estimable: divergent or non-converged coefficient"}
    if se[1] <= 0:
        return {**out, "status": "not_estimable: nonpositive exposure standard error"}
    z = b[1] / se[1]
    phi = float(np.sum(w * (yv - mu) ** 2 / mu) / (w.sum() - A.shape[1]))
    a = d["arm"].to_numpy()
    return {"ratio": float(np.exp(b[1])), "lo": float(np.exp(b[1] - 1.96 * se[1])),
            "hi": float(np.exp(b[1] + 1.96 * se[1])), "p": float(2 * stats.norm.sf(abs(z))), "status": "estimated",
            "se": float(se[1]), "dispersion": phi, "n_params": A.shape[1],
            "calibration": [float(np.average(yv[a == k], weights=w[a == k]) / np.average(mu[a == k], weights=w[a == k]))
                            for k in (1, 0)], "beta": b, "X": X, "mu": mu, "y": yv}


def excess(d, y, covs=F.COVS_PRIMARY, numeric=F.NUMERIC, n_boot=F.N_BOOT, seed=F.SEED):
    """Adjusted excess encounter-days per person with FND: standardized over the FND group, matched sets resampled."""
    X = build_x(d, covs, numeric, pd.DataFrame({"arm": d["arm"].astype(float)})).to_numpy()
    yv, w, a = d[y].to_numpy(float), d["w"].to_numpy(float), d["arm"].to_numpy() == 1
    X0 = X[a].copy(); X0[:, 1] = 0

    def diff(ix_w):
        b, _, ok = irls(X, yv, ix_w)
        cw = ix_w[a]
        return np.average(np.exp(X[a] @ b) - np.exp(X0 @ b), weights=cw) if ok else np.nan

    codes = pd.factorize(d["set_id"])[0]
    G, rng = codes.max() + 1, np.random.default_rng(seed)
    bs = []
    for _ in range(n_boot):
        k = np.bincount(rng.integers(0, G, G), minlength=G)[codes].astype(float)
        try:
            bs.append(diff(np.maximum(w * k, 1e-12)))
        except np.linalg.LinAlgError:
            bs.append(np.nan)
    bs = np.array(bs)
    good = np.isfinite(bs)
    if good.mean() < 0.95:
        return np.nan, np.nan, np.nan, "not_estimable: more than 5% of bootstrap refits failed"
    return (float(diff(w)), *[float(v) for v in np.percentile(bs[good], [2.5, 97.5])], "estimated")


def wald(b, V, idx):
    b, V = b[idx], V[np.ix_(idx, idx)]
    q = float(b @ np.linalg.solve(V, b))
    return q, len(idx), float(stats.chi2.sf(q, len(idx)))


def trajectory(long, covs=F.COVS_PRIMARY, numeric=F.NUMERIC):
    """long: one row per person and look-back period (y, days, period). A ratio per period, and one joint test that the
    ratio is the same in every period. That single test is the inference; the period estimates describe it. Returns
    (table, (chi2, df, p)), or the reason in place of the test when the model cannot be estimated."""
    per = sorted(long["period"].unique())
    E = {f"period{p}": (long["period"] == p).astype(float) for p in per[1:]}
    E.update({f"arm_p{p}": ((long["period"] == p) & (long["arm"] == 1)).astype(float) for p in per})
    X = build_x(long, covs, numeric, pd.DataFrame(E))
    A, y, w = X.to_numpy(), long["y"].to_numpy(float), long["w"].to_numpy(float)
    none = pd.DataFrame({"period": per, "ratio": np.nan, "lo": np.nan, "hi": np.nan})
    for p in per:
        st = gate_outcome(long.loc[long["period"].eq(p)], "y", 1)
        if st != "ok":
            return none, st
    if (y > 0).sum() < F.MIN_EPP * A.shape[1]:
        return none, "not_feasible: insufficient outcome observations per parameter"
    if np.linalg.matrix_rank(A) < A.shape[1]:
        return none, "not_estimable: covariates are collinear"
    try:
        b, mu, ok = irls(A, y, w, np.log(long["days"].to_numpy(float)))
        V = sandwich(A, y, w, mu, long["set_id"])
    except np.linalg.LinAlgError:
        return none, "not_estimable: singular information matrix"
    cols = list(X.columns)
    ix = [cols.index(f"arm_p{p}") for p in per]
    if not ok or not np.isfinite(V).all() or (np.diag(V) <= 0).any() or np.abs(b).max() > C.DIVERGENT_LOG:
        return none, "not_estimable: divergent or non-converged coefficient"
    rows = [{"period": p, "ratio": float(np.exp(b[i])), "lo": float(np.exp(b[i] - 1.96 * V[i, i] ** .5)),
             "hi": float(np.exp(b[i] + 1.96 * V[i, i] ** .5))} for p, i in zip(per, ix)]
    L = np.zeros((len(ix) - 1, len(b)))                # each period against the earliest one
    for r in range(len(ix) - 1):
        L[r, ix[r]], L[r, ix[-1]] = 1, -1
    d = L @ b
    try:
        q = float(d @ np.linalg.solve(L @ V @ L.T, d))
    except np.linalg.LinAlgError:
        return none, "not_estimable: singular trajectory contrast"
    return pd.DataFrame(rows), (q, len(d), float(stats.chi2.sf(q, len(d))))


def subgroup(d, y, by, covs=F.COVS_PRIMARY, numeric=F.NUMERIC):
    """The ratio inside every level of `by`, from ONE model, and the joint test that the ratios are equal (M24, M25).
    A level too small to fit is reported as such and left out of the joint test."""
    rows, keep = [], []
    lv = d[by].astype(str)
    for v in sorted(lv.unique()):
        s = d.loc[lv.eq(v)]
        ok = s["arm"].nunique() == 2 and min(s.loc[s["arm"].eq(k), y].gt(0).sum() for k in (0, 1)) >= 50
        keep += [v] if ok else []
        rows.append({"subgroup": by, "level": v, "cases": "not released", "ratio": np.nan, "lo": np.nan,
                     "hi": np.nan, "status": "estimated" if ok else "not_feasible: under 50 people with the outcome in an arm"})
    t = pd.DataFrame(rows)
    if len(keep) < 2:
        t["status"] = "not_feasible: fewer than two estimable levels"
        return t, None
    e = d.loc[lv.isin(keep)]
    l2 = lv.loc[e.index]
    E = {f"lv_{v}": l2.eq(v).astype(float) for v in keep[1:]}
    E.update({f"arm_{v}": (l2.eq(v) & e["arm"].eq(1)).astype(float) for v in keep})
    X = build_x(e, [c for c in covs if c != by], numeric, pd.DataFrame(E))
    cols = list(X.columns)
    A, yv, w = X.to_numpy(), e[y].to_numpy(float), e["w"].to_numpy(float)
    if np.linalg.matrix_rank(A) < A.shape[1]:
        t["status"] = "not_estimable: covariates are collinear"
        return t, None
    if (yv > 0).sum() < F.MIN_EPP * A.shape[1]:
        t["status"] = "not_feasible: insufficient outcomes per parameter"
        return t, None
    try:
        b, mu, ok = irls(A, yv, w)
        V = sandwich(A, yv, w, mu, e["set_id"])
    except np.linalg.LinAlgError:
        t["status"] = "not_estimable: singular information matrix"
        return t, None
    if not ok or not np.isfinite(V).all() or (np.diag(V) <= 0).any() or np.abs(b).max() > C.DIVERGENT_LOG:
        t["status"] = "not_estimable: divergent or non-converged coefficient"
        return t, None
    ix = [cols.index(f"arm_{v}") for v in keep]
    for v, i in zip(keep, ix):
        t.loc[t["level"].eq(v), ["ratio", "lo", "hi"]] = [np.exp(b[i] + k * V[i, i] ** .5) for k in (0, -1.96, 1.96)]
    L = np.zeros((len(ix) - 1, len(b)))
    for r in range(len(ix) - 1):
        L[r, ix[r]], L[r, ix[-1]] = 1, -1
    dd = L @ b
    try:
        q = float(dd @ np.linalg.solve(L @ V @ L.T, dd))
    except np.linalg.LinAlgError:
        t[["ratio", "lo", "hi"]] = np.nan
        t["status"] = "not_estimable: singular interaction contrast"
        return t, None
    return t, (q, len(dd), float(stats.chi2.sf(q, len(dd))))


def mde(cv, n1, n0_eff, k):
    """Smallest ratio detectable at 80% power, two-sided 5%, from the POOLED coefficient of variation (blind to arm)."""
    se = np.sqrt(cv ** 2 * (1 / n1 + 1 / n0_eff))
    return float(np.exp((stats.norm.ppf(0.975) + stats.norm.ppf(0.8)) * se))
