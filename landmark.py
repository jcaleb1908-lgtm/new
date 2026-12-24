"""landmark.py — the shared landmark-Cox engine for topic cells T1 (migraine), T3 (dementia/MCI), T4 (neuropathy).

Design (same for every topic, only the config changes):
  index      = last day of the month in which a person reaches K_DAYS valid Fitbit days
  exposure   = day-weighted mean of the monthly Fitbit measures from the first valid month to the index month
  eligible   = age >= min_age at index; EHR visit in index or prior calendar year; >= 1 y EHR look-back;
               no outcome code or outcome drug on/before index; optional required condition (e.g. T2D) before index
  outcome    = tier 1: first outcome code (or drug, if cfg says so) after the lag;
               tier 2: second outcome code, or outcome code + outcome drug
  follow-up  = from index + lag to the earliest of event, death, last EHR visit, CDR end
  models     = Cox (statsmodels PHReg, robust SE), crude and adjusted; lag sensitivity; quartiles of the primary
Reads F01/F02 state only. Every table goes through aou_core.show (masked)."""
import numpy as np
import pandas as pd
import aou_core as C
import fitneuro as FN

SLEEP_COLS = {"onset_sd", "trad_onset_share", "sleep_min", "deep_pct", "rem_pct", "efficiency", "sleep_min_sd",
              "onset_min", "awake_min"}
ACT_COLS = {"steps", "mvpa", "light", "sed", "hr_min", "hr_min_p10", "steps_sd", "wear"}
DERIVED = {"sleep_h": ("sleep_min", 1 / 60.0), "steps_k": ("steps", 1 / 1000.0)}   # name: (source, multiplier)

BASE_COVS = ["age", "sex", "race", "ethnicity", "bmi_cat", "depression", "anxiety", "osa", "insomnia", "htn",
             "steps_k", "log_visits", "index_year"]
NUMERIC = ["age", "steps_k", "log_visits", "index_year", "hr_min"]


def load():
    st = {n: C.load_state(n) for n in ("fb_month", "demo", "dx", "rx", "visits", "bmi", "death")}
    st["fb_month"]["month"] = C.to_date(st["fb_month"]["month"])
    for n in ("dx", "rx", "bmi"):
        st[n]["date"] = C.to_date(st[n]["date"])
    st["visits"]["last_visit"] = C.to_date(st["visits"]["last_visit"])
    st["death"]["death"] = C.to_date(st["death"]["death"])
    return st


def _src(col):
    return DERIVED[col][0] if col in DERIVED else col


def cohort(cfg, st):
    """Landmark cohort with exposures and a masked flow. Returns (F, flow list)."""
    fbm, dx, rx, visits = st["fb_month"], st["dx"], st["rx"], st["visits"]
    flow = []
    F = FN.index_from_months(fbm, cfg["k_days"])
    flow.append((f"Fitbit participants with >= {cfg['k_days']} valid days", F["person_id"].nunique()))
    F = F.merge(st["demo"], on="person_id", how="left")
    F["age"] = FN.num(C.completed_age(F["birth_datetime"], F["index_date"]))
    F = F.loc[F["age"] >= cfg["min_age"]]
    flow.append((f"aged >= {cfg['min_age']} at index", len(F)))
    F["visits_1y"] = F["person_id"].map(FN.visits_prior_year(visits, F, "index_date")).fillna(0)
    fvy = FN.first_visit_year(visits)
    F = F.loc[(F["visits_1y"] > 0) & (F["person_id"].map(fvy) <= F["index_date"].dt.year - 1)]
    flow.append(("EHR visit in index or prior year and >= 1 y EHR look-back", len(F)))
    for req in cfg.get("require_before", []):
        have = set()
        for k in req if isinstance(req, (list, tuple)) else [req]:
            have |= FN.any_before(dx, k, F, "index_date")
        F = F.loc[F["person_id"].isin(have)]
        flow.append((f"has {'/'.join(req) if isinstance(req, (list, tuple)) else req} on/before index", len(F)))
    prev = set()
    for k in cfg["outcome_dx"] + cfg.get("exclude_dx", []):
        prev |= FN.any_before(dx, k, F, "index_date")
    for k in cfg.get("outcome_rx", []):
        prev |= FN.any_before(rx, k, F, "index_date")
    F = F.loc[~F["person_id"].isin(prev)]
    flow.append(("no outcome code or outcome drug on/before index", len(F)))
    F["first_month"] = C.to_date(F["first_month"])
    want = {_src(c) for c in cfg["exposures"]} | {"steps", "hr_min"}
    sl = sorted(want & SLEEP_COLS)
    ac = sorted(want & ACT_COLS)
    if sl:
        E = FN.window_exposure(fbm, F, "first_month", "index_date", sl, cfg["min_nights"], "n_nights")
        F = F.merge(E.drop(columns="days_in_window"), on="person_id")
        flow.append((f">= {cfg['min_nights']} valid main-sleep nights in the exposure window", len(F)))
    A = FN.window_exposure(fbm, F, "first_month", "index_date", ac, 1, "n_days")
    F = F.merge(A.drop(columns="days_in_window"), on="person_id", how="left")
    return F, flow


def outcomes_and_covariates(cfg, F, st):
    dx, rx = st["dx"], st["rx"]
    od = dx.loc[dx["key"].isin(cfg["outcome_dx"]), ["person_id", "date"]].merge(F[["person_id", "index_date"]],
                                                                                 on="person_id")
    od = od.loc[od["date"] > od["index_date"]].drop_duplicates(["person_id", "date"]).sort_values("date")
    c1 = od.groupby("person_id")["date"].min()
    c2 = od.groupby("person_id")["date"].apply(lambda s: s.iloc[1] if len(s) > 1 else pd.NaT)
    r1 = pd.Series(dtype="datetime64[ns]")
    for k in cfg.get("outcome_rx", []):
        r = FN.first_after(rx, k, F, "index_date")
        r1 = r if len(r1) == 0 else pd.concat([r1, r], axis=1).min(axis=1)
    F = F.copy()
    for c, x in (("c1", c1), ("c2", c2), ("r1", r1)):
        F[c] = FN.map_dates(F["person_id"], x)
    if cfg.get("tier1_includes_rx"):
        F["c1"] = pd.concat([F["c1"], F["r1"]], axis=1).min(axis=1)
    both = pd.concat([F["c1"], F["r1"]], axis=1).max(axis=1).where(F["c1"].notna() & F["r1"].notna())
    F["t2"] = pd.concat([F["c2"], both], axis=1).min(axis=1)
    cdr_end = st["visits"]["last_visit"].max()
    last = st["visits"].groupby("person_id")["last_visit"].max()
    death = st["death"].set_index("person_id")["death"]
    F["end"] = pd.concat([F["person_id"].map(last), F["person_id"].map(death)], axis=1).min(axis=1) \
        .fillna(cdr_end).clip(upper=cdr_end)
    for c in ("sex_at_birth", "race", "ethnicity"):
        F[c] = F[c].fillna("missing").astype(str)
    F["sex"] = F["sex_at_birth"]
    b = FN.nearest_before(st["bmi"], F, "index_date", "bmi")
    F["bmi_cat"] = pd.cut(F["person_id"].map(b), [0, 18.5, 25, 30, 35, 200],
                          labels=["<18.5", "18.5-25", "25-30", "30-35", ">=35"]).astype(object).fillna("missing").astype(str)
    for k in ["depression", "anxiety", "osa", "insomnia", "htn", "t2d", "af", "ckd", "lipid"]:
        F[k] = F["person_id"].isin(FN.any_before(dx, k, F, "index_date")).astype(int)
    F["log_visits"] = np.log1p(F["visits_1y"].astype(float))
    F["index_year"] = F["index_date"].dt.year.astype(float)
    for name, (src, mult) in DERIVED.items():
        if src in F.columns:
            F[name] = F[src].astype(float) * mult
    for c, (div, _) in cfg["exposures"].items():
        F[c + "_u"] = F[c].astype(float) / div
    return F


def at_lag(F, lag, col):
    d = F.copy()
    d["t0"] = d["index_date"] + pd.Timedelta(days=lag)
    d = d.loc[(d["end"] > d["t0"]) & ~(d[col].notna() & (d[col] <= d["t0"]))]
    d["event"] = (d[col].notna() & (d[col] <= d["end"])).astype(int)
    d["time"] = (d[col].where(d["event"].eq(1), d["end"]) - d["t0"]).dt.days / 365.25
    return d.loc[d["time"] > 0]


def covs_for(cfg, x):
    """Adjusted covariates minus the exposure itself (steps or hr as exposure are not also adjusted for)."""
    drop = {x, _src(x), "steps_k" if x in ("steps_k", "mvpa") else None}
    return [c for c in cfg.get("covs", BASE_COVS) if c not in drop]


def usable(d, covs):
    """Covariates that vary in this analysis set (a constant column makes the Cox fit singular)."""
    keep = [c for c in covs if c in d.columns and d[c].nunique(dropna=True) > 1]
    gone = [c for c in covs if c not in keep]
    return keep, gone


def models(cfg, F):
    rows = []
    lags, primary = cfg["lags"], cfg["primary"]
    for lag in lags:
        for tier, col in [("tier1", "c1"), ("tier2", "t2")]:
            d = at_lag(F, lag, col)
            for x, (_, lab) in cfg["exposures"].items():
                for model in ("crude", "adjusted"):
                    if lag != lags[0] and (model == "crude" or x != primary):
                        continue
                    if tier == "tier2" and x != primary:
                        continue
                    covs, gone = usable(d, covs_for(cfg, x) if model == "adjusted" else [])
                    base = {"exposure": lab, "tier": tier, "lag_days": lag, "model": model,
                            "dropped_constant": ",".join(gone)}
                    try:
                        r = C.fit_cox(d, "time", "event", x + "_u", covs, numeric=NUMERIC)
                        rows.append({**base, "n": r["n"], "events": r["events"], "HR": r["HR"], "lo": r["lo"],
                                     "hi": r["hi"], "p": r["p"], "status": r["status"]})
                    except Exception as exc:
                        rows.append({**base, "status": f"failed: {type(exc).__name__}: {str(exc)[:60]}"})
    return pd.DataFrame(rows)


def quartiles(cfg, F):
    x = cfg["primary"]
    d = at_lag(F, cfg["lags"][0], "c1")
    d = d.loc[d[x].notna()]
    d["q"] = FN.quartile(d[x])
    out = pd.DataFrame([{"quartile": q, "n_persons": len(g), "events": int(g["event"].sum()),
                         "person_years": round(float(g["time"].sum()), 0)} for q, g in d.groupby("q")])
    covs, _ = usable(d, covs_for(cfg, x))
    r = C.fit_cox(d, "time", "event", "q", covs, cat_ref={"q": "Q1"}, numeric=NUMERIC)
    sh = r["coefs"]
    hr = sh.loc[sh["term"].str.startswith("q["), ["term", "HR", "lo", "hi", "p"]].copy()
    hr["quartile"] = hr["term"].str.extract(r"q\[(.*)\]")[0]
    return out.merge(hr.drop(columns="term"), on="quartile", how="left"), r["status"]


def baseline_table(cfg, F):
    """Masked Table 1 by quartile of the primary exposure: n, median (IQR) age, % female, mean exposures."""
    d = F.loc[F[cfg["primary"]].notna()].copy()
    d["q"] = FN.quartile(d[cfg["primary"]])
    rows = []
    for q, g in d.groupby("q"):
        row = {"quartile": q, "n_persons": len(g), "age_p25_p50_p75": FN.pctl_safe(g["age"]),
               "n_female": int(g["sex"].str.contains("Female", case=False).sum())}
        for k in ["depression", "anxiety", "osa", "insomnia", "htn", "t2d"]:
            row[f"n_{k}"] = int(g[k].sum())
        for c in cfg["exposures"]:
            row[f"{c}_p50"] = round(float(g[c].median()), 2) if g[c].notna().sum() > C.hide_max() else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def run(cell, title, cfg):
    """The whole topic cell: cohort, outcomes, baseline table, models, quartiles."""
    C.CFG.update(project="FITNEURO", version=cfg["version"])
    S = {}
    C.begin(cell, title)

    def p1():
        """Load F01/F02 state and build the landmark cohort."""
        S["st"] = load()
        S["F"], flow = cohort(cfg, S["st"])
        C.show("T1", "Cohort flow", C.flow_mask(flow))

    def p2():
        """Outcomes, censoring and covariates; masked baseline table."""
        S["F"] = outcomes_and_covariates(cfg, S["F"], S["st"])
        C.show("T2", f"Baseline by quartile of {cfg['exposures'][cfg['primary']][1]}", baseline_table(cfg, S["F"]))

    def p3():
        """Cox models: each exposure crude and adjusted; tier 2 and lag sensitivity for the primary exposure."""
        C.show("T3", f"Fitbit exposures and incident {cfg['outcome_label']} (Cox, robust SE)", models(cfg, S["F"]),
               note=f"index = month reaching {cfg['k_days']} valid days; main lag {cfg['lags'][0]} d")

    def p4():
        """Primary exposure by quartile (adjusted, main lag, tier 1)."""
        t, status = quartiles(cfg, S["F"])
        C.show("T4", f"Incident {cfg['outcome_label']} by quartile of {cfg['exposures'][cfg['primary']][1]}", t,
               note=f"adjusted, Q1 = reference; status {status}")

    for name, fn in [("1 cohort", p1), ("2 outcomes and covariates", p2), ("3 models", p3), ("4 quartiles", p4)]:
        C.part(name, fn)
    C.end()
    return S
