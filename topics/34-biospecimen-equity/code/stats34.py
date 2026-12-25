"""stats34.py - the estimates of protocol 34, sections 5 to 7. Counts in, estimates out; no data access here."""
from statistics import NormalDist

import numpy as np

import config34 as K

Z = NormalDist().inv_cdf


def cells(level, den, sub, levels):
    """{level: (in S, in D but not S)} as an array levels x 2, over the people of D."""
    lv, d, s = np.asarray(level, dtype=object), np.asarray(den, bool), np.asarray(sub, bool)
    if (s & ~d).any():
        raise ValueError("the subset is not inside its denominator")
    return np.array([[int((s & (lv == l)).sum()), int((d & ~s & (lv == l)).sum())] for l in levels])


def contrast(c):
    """Difference (points), ratio and standardized difference for each level, with influence-function SEs.

    S lies inside D, so the two shares are dependent. With f = P(S), the influence of person i on the difference is
    s_i (y_i - p_s) / f - (y_i - p_d), and on the log ratio s_i (y_i - p_s) / (f p_s) - (y_i - p_d) / p_d. Both take
    only four values, one for each (s, y), so the variance is a sum over four cells."""
    c = np.asarray(c, float)
    ns, N = c[:, 0].sum(), c.sum()
    ps, pd_ = c[:, 0] / ns, c.sum(1) / N
    f = ns / N
    n4 = [c[:, 0], ns - c[:, 0], c[:, 1], (N - ns) - c[:, 1]]                 # (s,y) = 11, 10, 01, 00
    sy = [(1, 1), (1, 0), (0, 1), (0, 0)]
    with np.errstate(divide="ignore", invalid="ignore"):
        v_d = sum(n * (s * (y - ps) / f - (y - pd_)) ** 2 for n, (s, y) in zip(n4, sy)) / N ** 2
        v_r = sum(n * (s * (y - ps) / (f * ps) - (y - pd_) / pd_) ** 2 for n, (s, y) in zip(n4, sy)) / N ** 2
        ratio = ps / pd_
        smd = (ps - pd_) / np.sqrt((ps * (1 - ps) + pd_ * (1 - pd_)) / 2)
    return {"n_den": c.sum(1), "n_sub": c[:, 0], "p_den": pd_, "p_sub": ps, "diff": 100 * (ps - pd_),
            "se_diff": 100 * np.sqrt(v_d), "ratio": ratio, "se_log": np.sqrt(v_r), "smd": np.where(np.isfinite(smd), smd, 0.0)}


def variable_smd(c):
    """Multi-category standardized difference (Mahalanobis distance between the two sets of shares). c: ... x levels x 2,
    so a stack of bootstrap tables is done in one call. An empty level contributes nothing (pseudo-inverse)."""
    c = np.asarray(c, float)
    if c.shape[-2] < 2:
        return np.full(c.shape[:-2], np.nan)[()]
    with np.errstate(divide="ignore", invalid="ignore"):
        ps, pd_ = c[..., 0] / c[..., 0].sum(-1, keepdims=True), c.sum(-1) / c.sum((-1, -2))[..., None]
    ps, pd_ = np.nan_to_num(ps)[..., 1:], pd_[..., 1:]
    cov = lambda p: p[..., None] * np.eye(p.shape[-1]) - p[..., :, None] * p[..., None, :]  # noqa: E731
    d = ps - pd_
    q = np.einsum("...i,...ij,...j->...", d, np.linalg.pinv((cov(ps) + cov(pd_)) / 2, hermitian=True), d)
    return np.sqrt(np.maximum(q, 0))[()]


def bootstrap(c, seed, draws=None):
    """Resampling people of D with replacement is a multinomial draw over the cells, exactly."""
    c = np.asarray(c)
    rng = np.random.default_rng(seed)
    b = rng.multinomial(int(c.sum()), (c / c.sum()).ravel(), size=draws or K.BOOT).reshape(-1, *c.shape).astype(float)
    ps = b[:, :, 0] / b[:, :, 0].sum(1, keepdims=True)
    pd_ = b.sum(2) / b.sum((1, 2))[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        lr = np.log(ps / pd_)
        smd = (ps - pd_) / np.sqrt((ps * (1 - ps) + pd_ * (1 - pd_)) / 2)
    lr = np.where(np.isfinite(lr), lr, np.nan)
    ok = np.isfinite(lr).mean(0) > 0.99
    return {"se_diff": 100 * (ps - pd_).std(0, ddof=1),
            "se_log": np.where(ok, np.nanstd(np.where(ok, lr, 0.0), axis=0, ddof=1), np.nan),
            "smd_lo": np.nanpercentile(np.nan_to_num(smd), 2.5, axis=0), "smd_hi": np.nanpercentile(np.nan_to_num(smd), 97.5, axis=0),
            "var_smd": np.nanpercentile(variable_smd(b[:500]), [2.5, 97.5])}


def choose_se(e, b):
    """Influence-function SE unless the bootstrap disagrees by more than the protocol's tolerance."""
    used = np.zeros(len(e["diff"]), bool)
    for k in ("se_diff", "se_log"):
        a, z = e[k], b[k]
        with np.errstate(divide="ignore", invalid="ignore"):
            off = np.isfinite(z) & (np.abs(z / a - 1) > K.SE_TOLERANCE)
        e[k] = np.where(off, z, a)
        used |= off
    e["boot_used"] = used
    return e


def intervals(e, z):
    with np.errstate(divide="ignore", invalid="ignore"):
        lr = np.log(e["ratio"])
        return (e["diff"] - z * e["se_diff"], e["diff"] + z * e["se_diff"],
                np.exp(lr - z * e["se_log"]), np.exp(lr + z * e["se_log"]))


def verdicts(e, judged, m, pp=None, ratio=None):
    """Section 6. e: contrast(); judged: boolean per level; m: number of judged levels in the whole contrast."""
    pp, (rl, rh) = pp or K.PP_LIMIT, ratio or K.RATIO_LIMIT
    lo, hi, r0, r1 = intervals(e, Z(0.95))
    slo, shi, s0, s1 = intervals(e, Z(1 - 0.05 / (2 * max(m, 1))))
    out = []
    for i in range(len(judged)):
        if not judged[i]:
            out.append("not judged")
        elif e["n_sub"][i] == 0:
            # Nobody from this level is in S. The ratio is 0 and has no log SE: exact upper limit on availability instead.
            up = (1 - (0.05 / (2 * max(m, 1))) ** (1 / e["n_den"][i])) / (e["n_sub"].sum() / e["n_den"].sum())
            out.append("departure" if up < rl else "inconclusive")
        elif -pp < lo[i] and hi[i] < pp and rl < r0[i] and r1[i] < rh:
            out.append("equivalent")
        elif slo[i] > pp or shi[i] < -pp or s0[i] > rh or s1[i] < rl:
            out.append("departure")
        else:
            out.append("inconclusive")
    return out


def overall(v):
    v = [x for x in v if x != "not judged"]
    return "nothing to judge" if not v else "departure" if "departure" in v else \
        "equivalent" if all(x == "equivalent" for x in v) else "inconclusive"


def half_width(n_sub, n_den, p=0.5, z=None):
    """Expected 90% half-width in points if S were a random part of D. Uses sizes only (gate G9)."""
    return 100 * (z or Z(0.95)) * np.sqrt(p * (1 - p) / n_sub * (1 - n_sub / n_den))


def poststratify(c, draws=0, seed=0):
    """c: strata x levels x 2 (in S, in D only). S is reweighted to D's distribution over strata that contain anyone in S.
    Returns shares, difference, share of D left out, effective sample size and largest weight (mean 1)."""
    def one(c):
        c = np.asarray(c, float)
        nh, Nh = c[:, :, 0].sum(1), c.sum((1, 2))
        ok = nh > 0
        W_ = Nh[ok] / Nh[ok].sum()
        ps = (W_[:, None] * c[ok, :, 0] / nh[ok][:, None]).sum(0)
        pd_ = c[ok].sum((0, 2)) / Nh[ok].sum()
        return ps, pd_, ok, nh, Nh
    ps, pd_, ok, nh, Nh = one(c)
    w = np.zeros(len(nh)); w[ok] = (Nh[ok] / Nh[ok].sum()) / (nh[ok] / nh.sum())
    out = {"diff": 100 * (ps - pd_), "p_sub": ps, "p_den": pd_, "left_out": float(Nh[~ok].sum() / Nh.sum()),
           "ess": float((w * nh).sum() ** 2 / (w ** 2 * nh).sum()), "max_weight": float(w.max())}
    if draws:
        c = np.asarray(c)
        rng = np.random.default_rng(seed)
        b = rng.multinomial(int(c.sum()), (c / c.sum()).ravel(), size=draws).reshape(-1, *c.shape)
        d = np.array([100 * (r[0] - r[1]) for r in map(one, b)])
        out["lo"], out["hi"] = np.percentile(d, [2.5, 97.5], axis=0)
    return out
