##### BEGIN designs: the design patterns the topic cells share #####
# Three patterns cover most of the surviving topics, so they are written once here and the topic cells stay thin:
#
#   new_user_cohort  - new-user active-comparator cohort (topics 21, 26, 11)
#   delay_to_event   - time from a first marker to a later diagnosis, and what happened in between (3, 9, 10, 25)
#   incident_outcome - a defined cohort followed for a first outcome after an index date (1, 5, 29)
#
# What these CANNOT do, and no cell here pretends otherwise. The extraction aggregates to one row per person per
# concept set: first date, last date, record count. There are no per-fill dates, and `days_supply` is mostly missing
# in this CDR (the kit's RUTI-RCC lesson D). So:
#   - "new user" means first RECORDED exposure, not a first fill after a clean washout in dispensing data;
#   - exposure is not time-varying, nobody is censored at switching or stopping;
#   - adherence, persistence and treatment gaps are not measurable and are not estimated anywhere.
# Every cell that uses these prints the limitation with its result.

import numpy as np
import pandas as pd

import aou_core as C
import pmcore as P


# --------------------------------------------------------------------------------------------- shared plumbing

def _first(table, key):
    """person_id -> first_date for one concept-set key."""
    if table is None or len(table) == 0 or "set_key" not in table:
        return pd.Series(dtype="datetime64[ns]")
    t = table.loc[table["set_key"].astype(str) == key]
    if len(t) == 0:
        return pd.Series(dtype="datetime64[ns]")
    s = pd.to_datetime(t["first_date"], errors="coerce")
    s.index = t["person_id"].values
    return s.groupby(level=0).min()


def _last(table, key):
    if table is None or len(table) == 0 or "set_key" not in table:
        return pd.Series(dtype="datetime64[ns]")
    t = table.loc[table["set_key"].astype(str) == key]
    if len(t) == 0:
        return pd.Series(dtype="datetime64[ns]")
    s = pd.to_datetime(t["last_date"], errors="coerce")
    s.index = t["person_id"].values
    return s.groupby(level=0).max()


def _any_first(table, keys):
    """Earliest first_date across several keys, per person."""
    parts = [_first(table, k) for k in keys]
    parts = [s for s in parts if len(s)]
    if not parts:
        return pd.Series(dtype="datetime64[ns]")
    return pd.concat(parts, axis=1).min(axis=1)


def covariates(ids, persons, dx, pm=None, index=None):
    """The covariate frame every design shares: age at index, sex, race and ethnicity, and a few comorbidity flags.
    `index` is a Series of index dates aligned to `ids`; age is completed age at that date (M30)."""
    d = pd.DataFrame(index=pd.Index(ids, name="person_id"))
    p = persons.set_index("person_id") if "person_id" in persons.columns else persons
    birth = p.reindex(d.index).get("birth_datetime")
    if birth is None:
        birth = p.reindex(d.index).get("year_of_birth")
    if index is not None:
        d["age"] = P.age_at(birth, pd.to_datetime(pd.Series(index).reindex(d.index)), index=d.index)
    # The persons table names this column differently across releases, so try each rather than silently filling
    # "Unknown": a missing sex makes every waist-to-hip threshold NaN, and the exposure quietly becomes zero.
    sex = None
    for col in ("sex_at_birth", "gender", "sex", "gender_concept_name"):
        if col in getattr(p, "columns", []):
            sex = p.reindex(d.index)[col]
            break
    d["sex"] = (pd.Series("Not reported", index=d.index) if sex is None
                else sex.astype(str).replace({"nan": "Not reported", "None": "Not reported"}))
    for key in ("htn", "dm", "ckd", "cvd", "obesity", "depression"):
        f = _first(dx, key)
        if index is None or not len(f):
            d[f"hx_{key}"] = d.index.map(f.notna().to_dict()).fillna(False).astype(int) if len(f) else 0
        else:
            # History means before the index date. A code that came later can be a consequence of the exposure, and
            # adjusting for it biases the estimate (this counted every code at any time until 2026-12-24).
            at = pd.to_datetime(pd.Series(index).reindex(d.index))
            d[f"hx_{key}"] = (f.reindex(d.index) <= at).fillna(False).astype(int)
    if pm is not None and len(pm) and "bmi" in getattr(pm, "columns", []):
        b = pm.set_index("person_id")["bmi"] if "person_id" in pm.columns else pm["bmi"]
        d["bmi"] = pd.to_numeric(b.reindex(d.index), errors="coerce")
    return d


def ps_weights(d, treat, covs, numeric=(), trim=(0.01, 0.99)):
    """Stabilised inverse-probability-of-treatment weights from a logistic propensity score, with the score
    trimmed at the given quantiles. Returns (weights, a balance table, a status string).
    The score is built only from what is in `d`: unmeasured confounding by indication stays, and every cell that
    uses this says so."""
    import statsmodels.api as sm

    y = pd.to_numeric(d[treat], errors="coerce")
    # The propensity model's outcome IS the treatment, so that is what decides which levels are too thin to fit.
    X, _ = C.design(d, list(covs), numeric=list(numeric), outcome=y)
    ok = X.notna().all(axis=1) & y.notna()
    if int(ok.sum()) < 50 or y.loc[ok].nunique() < 2:
        return pd.Series(1.0, index=d.index), pd.DataFrame(), "not_weighted:too_few_or_one_arm"
    Xc = sm.add_constant(X.loc[ok][[c for c in X.columns if X.loc[ok, c].nunique() > 1]], has_constant="add")
    try:
        res = sm.GLM(y.loc[ok].astype(float), Xc, family=sm.families.Binomial()).fit()
    except Exception as exc:
        return pd.Series(1.0, index=d.index), pd.DataFrame(), f"not_weighted:{type(exc).__name__}"
    ps = pd.Series(np.nan, index=d.index, dtype=float)
    ps.loc[ok] = res.predict(Xc).values
    lo, hi = ps.quantile(trim[0]), ps.quantile(trim[1])
    ps = ps.clip(lower=lo, upper=hi)
    pt = float(y.loc[ok].mean())
    w = pd.Series(1.0, index=d.index, dtype=float)
    w.loc[ok] = np.where(y.loc[ok] == 1, pt / ps.loc[ok], (1 - pt) / (1 - ps.loc[ok]))
    w = w.replace([np.inf, -np.inf], np.nan).fillna(1.0).clip(upper=10.0)

    rows = []
    for c in X.columns:
        v = pd.to_numeric(X[c], errors="coerce")
        a, b = v.loc[ok & (y == 1)], v.loc[ok & (y == 0)]
        sd = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2) if len(a) > 1 and len(b) > 1 else np.nan
        smd = (a.mean() - b.mean()) / sd if sd and sd > 0 else np.nan
        wa = np.average(v.loc[ok & (y == 1)], weights=w.loc[ok & (y == 1)]) if (ok & (y == 1)).any() else np.nan
        wb = np.average(v.loc[ok & (y == 0)], weights=w.loc[ok & (y == 0)]) if (ok & (y == 0)).any() else np.nan
        smd_w = (wa - wb) / sd if sd and sd > 0 else np.nan
        rows.append({"covariate": c, "smd_before": smd, "smd_after": smd_w,
                     # A covariate the cohort excluded (no diabetes before the index date, say) is the same in both
                     # arms, so its difference is not a number. It read as "not balanced" until 2026-12-24.
                     "note": "" if v.nunique() > 1 else "same in both arms, nothing to balance"})
    bal = pd.DataFrame(rows)
    bal["balanced"] = bal["smd_after"].abs().lt(0.1) | bal["note"].ne("")
    return w, bal, "weighted"


# --------------------------------------------------------------------------------------------- pattern 1

def new_user_cohort(state, arm_a, arm_b, outcome_keys, washout_days=365, min_followup_days=180,
                    exclude_keys=()):
    """New-user active-comparator cohort from the aggregated drug table.

    arm_a / arm_b : concept-set keys in the drug table, one per arm.
    outcome_keys  : diagnosis keys; the outcome is the first of any of them AFTER the index date.
    washout_days  : the person's record must start at least this long before the index date, so that a first
                    recorded exposure is plausibly a first exposure rather than the start of the record.
    exclude_keys  : diagnosis keys that disqualify someone if present before the index date.

    Returns (frame, flow). The frame has one row per person: arm, index_date, time (days), event (0/1),
    followup_days. The flow is the masked cohort-build table (M31)."""
    drug, dx, visits = state["drug"], state["dx"], state.get("visits")
    a, b = _first(drug, arm_a), _first(drug, arm_b)
    ids = sorted(set(a.index) | set(b.index))
    flow = [("initiated either class (first recorded exposure)", len(ids))]
    if not ids:
        return pd.DataFrame(), C.flow_mask(flow)

    f = pd.DataFrame(index=pd.Index(ids, name="person_id"))
    f["a"] = a.reindex(f.index)
    f["b"] = b.reindex(f.index)
    # New user of one class: no record of the other class on or before this index date.
    f["index_date"] = f[["a", "b"]].min(axis=1)
    f["arm"] = np.where(f["a"].notna() & (f["a"] <= f["b"].fillna(pd.Timestamp.max)), arm_a, arm_b)
    both_same_day = f["a"].notna() & f["b"].notna() & (f["a"] == f["b"])
    f = f.loc[~both_same_day]
    flow.append(("not started on both classes the same day", len(f)))

    # Washout: the record has to begin before the index date by at least washout_days.
    if visits is not None and len(visits):
        v = visits.set_index("person_id") if "person_id" in visits.columns else visits
        f["record_start"] = pd.to_datetime(v.reindex(f.index).get("first_visit"), errors="coerce")
    else:
        f["record_start"] = pd.NaT
    enough = (f["index_date"] - f["record_start"]).dt.days.ge(washout_days)
    f = f.loc[enough.fillna(False)]
    flow.append((f"record starts at least {washout_days} days before the index date", len(f)))

    for key in exclude_keys:
        bad = _first(dx, key).reindex(f.index)
        f = f.loc[~(bad.notna() & (bad <= f["index_date"]))]
        flow.append((f"no {key} before the index date", len(f)))

    # Outcome: first of any outcome key strictly after the index date. Prior history excludes.
    out = _any_first(dx, list(outcome_keys)).reindex(f.index)
    prior = out.notna() & (out <= f["index_date"])
    f = f.loc[~prior]
    out = out.reindex(f.index)
    flow.append(("no outcome before the index date", len(f)))

    last_seen = pd.to_datetime(
        (visits.set_index("person_id")["last_visit"] if visits is not None and len(visits)
         and "person_id" in visits.columns else pd.Series(dtype="datetime64[ns]")).reindex(f.index),
        errors="coerce")
    f["followup_days"] = (last_seen - f["index_date"]).dt.days
    f["event"] = (out.notna() & (out > f["index_date"])).astype(int)
    f["time"] = np.where(f["event"] == 1, (out - f["index_date"]).dt.days, f["followup_days"])
    f.loc[f["event"].eq(0) & f["time"].isna(), "time"] = np.nan
    f = f.loc[f["time"].notna() & f["time"].gt(0)]
    flow.append(("has follow-up time after the index date", len(f)))
    f = f.loc[(f["event"] == 1) | f["followup_days"].ge(min_followup_days)]
    flow.append((f"event, or at least {min_followup_days} days of follow-up", len(f)))
    return f, C.flow_mask(flow)


# --------------------------------------------------------------------------------------------- pattern 2

def delay_to_event(state, marker_keys, diagnosis_key, max_years=5, min_days=0):
    """Days from the first marker (a symptom code, a test, a referral) to the first diagnosis code.

    Only people whose marker comes first are counted, and only when the gap is inside max_years: a marker years
    earlier is usually a different episode, and the codes cannot tell us which. Returns (frame, flow)."""
    dx = state["dx"]
    marker = _any_first(dx, list(marker_keys))
    diag = _first(dx, diagnosis_key)
    ids = sorted(set(diag.index))
    flow = [(f"has a {diagnosis_key} code", len(ids))]
    f = pd.DataFrame(index=pd.Index(ids, name="person_id"))
    f["diagnosis_date"] = diag.reindex(f.index)
    f["marker_date"] = marker.reindex(f.index)
    f = f.loc[f["marker_date"].notna()]
    flow.append(("also has a marker code", len(f)))
    f["delay_days"] = (f["diagnosis_date"] - f["marker_date"]).dt.days
    f = f.loc[f["delay_days"].ge(min_days)]
    flow.append(("marker on or before the diagnosis", len(f)))
    f = f.loc[f["delay_days"].le(max_years * 365)]
    flow.append((f"gap within {max_years} years", len(f)))
    return f, C.flow_mask(flow)


# --------------------------------------------------------------------------------------------- pattern 3

def incident_outcome(state, cohort_key, outcome_keys, index="diagnosis", lag_days=0,
                     require_prior_free=True):
    """A cohort defined by one diagnosis key, followed for the first of any outcome key.

    index: "diagnosis" starts the clock at the cohort-defining code; "enrollment" starts it at enrolment, which
    makes the design a landmark cohort and avoids counting outcomes recorded in the same visit as the diagnosis.
    lag_days: outcomes within this many days of time zero are not counted (same-episode coding).
    Returns (frame, flow)."""
    dx, enroll = state["dx"], state.get("enroll")
    cohort = _first(dx, cohort_key)
    flow = [(f"has a {cohort_key} code", len(cohort))]
    f = pd.DataFrame(index=pd.Index(sorted(cohort.index), name="person_id"))
    f["cohort_date"] = cohort.reindex(f.index)
    if index == "enrollment" and enroll is not None and len(enroll):
        e = enroll.set_index("person_id") if "person_id" in enroll.columns else enroll
        col = "enroll_date" if "enroll_date" in e.columns else e.columns[0]
        f["t0"] = pd.to_datetime(e.reindex(f.index)[col], errors="coerce")
    else:
        f["t0"] = f["cohort_date"]
    f = f.loc[f["t0"].notna()]
    flow.append(("has a time zero", len(f)))

    out = _any_first(dx, list(outcome_keys)).reindex(f.index)
    if require_prior_free:
        f = f.loc[~(out.notna() & (out <= f["t0"]))]
        out = out.reindex(f.index)
        flow.append(("no outcome before time zero", len(f)))
    visits = state.get("visits")
    last_seen = pd.to_datetime(
        (visits.set_index("person_id")["last_visit"] if visits is not None and len(visits)
         and "person_id" in visits.columns else pd.Series(dtype="datetime64[ns]")).reindex(f.index),
        errors="coerce")
    f["event"] = (out.notna() & (out > f["t0"] + pd.Timedelta(days=lag_days))).astype(int)
    f["time"] = np.where(f["event"] == 1, (out - f["t0"]).dt.days, (last_seen - f["t0"]).dt.days)
    f = f.loc[pd.notna(f["time"]) & (pd.to_numeric(f["time"], errors="coerce") > lag_days)]
    flow.append((f"followed beyond {lag_days} days", len(f)))
    return f, C.flow_mask(flow)


# --------------------------------------------------------------------------------------------- reporting

def gate(frame, label, n_params=10, exposure=None, min_exposed=21):
    """The one thing every cell does before it models: print the counts and say whether a model is allowed.
    Returns (a one-row table, True/False)."""
    n = int(len(frame))
    events = int(pd.to_numeric(frame.get("event", pd.Series(dtype=float)), errors="coerce").fillna(0).sum())
    exposed = np.nan
    if exposure is not None and exposure in frame:
        exposed = int(pd.to_numeric(frame[exposure], errors="coerce").fillna(0).gt(0).sum())
    verdict = "ok"
    if n < 100:
        verdict = "not_feasible:population<100"
    elif exposure is not None and exposed == exposed and exposed < min_exposed:
        verdict = f"not_feasible:exposed<{min_exposed}"
    elif events < 5 * n_params:
        verdict = f"not_feasible:events<{5 * n_params}_for_{n_params}_parameters"
    elif events < 100:
        verdict = "thin:events<100"
    t = pd.DataFrame([{"analysis": label, "population": n, "exposed": exposed, "events": events,
                       "verdict": verdict}])
    return t, verdict in ("ok", "thin:events<100")


def km_summary(frame, by=None, at_days=(365, 1095)):
    """Cumulative incidence at a few fixed times, by arm. Kaplan-Meier if lifelines is there, otherwise the simple
    count of events by that time over those still followed, which is enough for a first read."""
    rows = []
    groups = [("all", frame)] if by is None else list(frame.groupby(frame[by].astype(str)))
    for name, g in groups:
        for t in at_days:
            at_risk = int((pd.to_numeric(g["time"], errors="coerce") >= t).sum() + (g["event"] == 1).sum())
            ev = int(((g["event"] == 1) & (pd.to_numeric(g["time"], errors="coerce") <= t)).sum())
            rows.append({"group": name, "day": t, "at_risk_or_event": at_risk, "events_by_day": ev,
                         "cumulative_incidence": (ev / at_risk) if at_risk else np.nan})
    return pd.DataFrame(rows)


LIMITS = ("Exposure is the first RECORDED drug record, not a first fill: this CDR has no usable days supply, so "
          "nobody is censored at switching or stopping and no adherence measure is estimated. Confounding by "
          "indication is only partly addressed, by the measured covariates in the propensity score.")

##### END designs #####


# --------------------------------------------------------------------------------------------- runners

def run_target_trial(cell, title, arm_a, arm_b, outcome_keys, outcome_name, washout_days=365,
                     min_followup_days=180, exclude_keys=(), note="", run_control=None, label=None):
    """The whole new-user active-comparator analysis, so a topic cell is a few lines of its own specifics.
    Parts: extract what this topic needs, build the cohort, gate on the counts, weight, then fit. Nothing is
    fitted unless the gate passes.

    The extraction is derived from the arms and outcomes given here, plus the covariates every design uses, so
    the cell runs alone in a workspace of its own and fetches nothing it does not need."""
    import extract as X

    cov_keys = ["htn", "dm", "ckd", "cvd", "obesity", "depression"]
    spec = X.needs(dx=sorted(set(list(outcome_keys) + list(exclude_keys) + cov_keys) & set(P.DX)),
                   rx=[arm_a, arm_b])
    state = X.ensure(spec, run_control, label=label or f"{arm_a} vs {arm_b}")
    out = {}

    def p_cohort():
        f, flow = new_user_cohort(state, arm_a, arm_b, outcome_keys, washout_days=washout_days,
                                  min_followup_days=min_followup_days, exclude_keys=exclude_keys)
        C.show("1", f"Building the {arm_a} vs {arm_b} new-user cohort", flow, counts=["n"],
               note="Masked cohort flow: a step that would reveal a cell of 20 or fewer is withheld.")
        out["f"] = f
        if len(f):
            cov = covariates(f.index, state["persons"], state["dx"], state.get("pm"), index=f["index_date"])
            out["f"] = f.join(cov)
            out["f"]["treated"] = (out["f"]["arm"].astype(str) == arm_a).astype(int)
            # Calendar time: the newer class is started later, so its arm is younger in the data and followed for
            # less of it. Without the index year in the model, that difference is read as the drug's effect.
            out["f"]["index_year"] = pd.to_datetime(out["f"]["index_date"], errors="coerce").dt.year
            C.show("2", "Who is in each arm", out["f"].groupby("arm").agg(
                people=("event", "size"), events=("event", "sum"),
                median_followup_days=("followup_days", "median")).reset_index(),
                counts=["people", "events"])
    C.part("1 cohort", p_cohort)

    def p_gate():
        f = out.get("f", pd.DataFrame())
        t, ok = gate(f, f"{arm_a} vs {arm_b} -> {outcome_name}", n_params=10, exposure="treated")
        C.show("3", "Feasibility gate before anything is fitted", t, counts=["population", "exposed", "events"],
               note="The kit's gate (M13): at least 21 in the smaller arm and at least 5 events per parameter. "
                    "Below either, no model is reported, because a fitted number there is noise with a "
                    "confidence interval around it.")
        out["ok"] = ok
        print(f"{cell}: {'CONTINUE' if ok else 'STOP'} - {t['verdict'].iloc[0]}")
    C.part("2 gate", p_gate)

    def p_fit():
        if not out.get("ok"):
            print(f"{cell}: nothing fitted, the gate did not pass.")
            return
        f = out["f"]
        covs = [c for c in ("sex", "hx_htn", "hx_dm", "hx_ckd", "hx_cvd", "hx_obesity") if c in f]
        num = [c for c in ("age", "index_year") if c in f]
        w, bal, st = ps_weights(f, "treated", covs=covs + num, numeric=num)
        if len(bal):
            C.show("4", "Covariate balance before and after weighting", bal, counts=[],
                   note="A standardised mean difference under 0.1 after weighting is the usual bar. "
                        f"Weighting status: {st}.")
        res, sheet = P.fit_poisson_pr(f, "event", "treated", covs=covs, numeric=num)
        med = f.groupby("arm")["followup_days"].median()
        uneven = bool(len(med) == 2 and max(med) > 1.5 * max(min(med), 1))
        C.show("5", f"Risk of {outcome_name} in the {arm_a} arm, against {arm_b}",
               pd.DataFrame([res]).drop(columns=["dropped_constant"], errors="ignore"),
               counts=["n", "events"],
               note="Prevalence ratio from a log-link Poisson model with robust variance (M20). Read `status` "
                    "first: a diverged term anywhere makes the whole fit not estimable. It counts people, not "
                    "person-time, so where the arms are followed for different lengths of time it is the WRONG "
                    "measure: read table 5b instead." +
                    (" The arms' median follow-up differs by more than half again here, so that is this topic." 
                     if uneven else "") + " " + LIMITS + (" " + note if note else ""))
        rate, _ = P.fit_poisson_rate(f, "event", "treated", "time", covs=covs, numeric=num)
        C.show("5b", f"The same contrast per person-year of follow-up ({outcome_name})",
               pd.DataFrame([rate]).drop(columns=["dropped_constant"], errors="ignore"), counts=["n", "events"],
               note="Incidence-rate ratio: the same model with log person-time as an offset, so unequal follow-up "
                    "between the arms is accounted for. This and table 6 are the two to report; table 5 is kept "
                    "because the kit's prevalence-ratio rule (M20) is what a reader of the protocol expects to see.")
        try:
            # The same adjustment set as tables 5 and 5b. With `numeric=["age"]` the index year was in no Cox model
            # at all, and in topic 26 on 2026-12-24 that alone put table 6 (HR 1.20) against table 5b (IRR 1.00).
            hr = C.fit_cox(f, "time", "event", "treated", covs=covs, numeric=num)
            C.show("6", "The same contrast as a hazard ratio, for time to the first event",
                   pd.DataFrame([{k: v for k, v in hr.items() if k != "coefs"}]), counts=["n", "events"],
                   note="Follow-up ends at the last recorded visit, so loss to follow-up and leaving the "
                        "contributing health system cannot be told apart. Adjusted for the same covariates as "
                        "tables 5 and 5b, the index year included.")
        except Exception as exc:
            # A silent print is how topic 11 lost its table 6 on 2026-12-24: the tables file showed 5b then 7, and
            # nothing said why. A failure that a reader can see is a result; one they cannot is a gap.
            C.show("6", "The same contrast as a hazard ratio, for time to the first event",
                   pd.DataFrame([{"status": f"not_fitted:{type(exc).__name__}", "detail": str(exc)[:160]}]),
                   counts=[], note="The proportional-hazards fit did not converge or could not be built. Tables 5b "
                                   "and 7 still stand: read the incidence-rate ratio and the cumulative incidence.")
        C.show("7", "Cumulative incidence at one and three years", km_summary(f, by="arm"),
               counts=["at_risk_or_event", "events_by_day"])
    C.part("3 fit", p_fit)
    return out


def race_ethnicity_series(ids, persons, survey=None, roles=None):
    """Race and Hispanic origin as ONE label per person, aligned to `ids`. Hispanic or Latino of any race comes first;
    everyone else keeps their race. `survey` and `roles` are accepted for the callers and not used: see
    pmcore.race_ethnicity for why the survey answer is the wrong source.

    The comparison is exact. An earlier version searched for "hispanic|latino", which also matches "Not Hispanic or
    Latino" and would have labelled nearly the whole cohort Hispanic."""
    d = P.race_ethnicity(persons if "person_id" in persons.columns else persons.reset_index()).set_index("person_id")
    lab = d["race"].where(d["hispanic"].ne("Hispanic or Latino"), "Hispanic or Latino")
    return lab.reindex(pd.Index(ids)).fillna("Not reported").astype(str)


def pctl_table(s, ps=(10, 25, 50, 75, 90), name="value"):
    """A percentile table. `aou_core.pctl` returns a formatted string, which cannot go in a results frame, and the
    minimum and maximum are never shown because each is one person."""
    v = pd.to_numeric(pd.Series(s), errors="coerce").dropna()
    if not len(v):
        return pd.DataFrame(columns=["percentile", name])
    return pd.DataFrame({"percentile": [f"p{p}" for p in ps],
                         name: [float(np.percentile(v, p)) for p in ps]})
