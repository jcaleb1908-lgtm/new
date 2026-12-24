# T2 — Fitbit trajectories in the 4 years before a Parkinson's disease diagnosis (matched case-control).
# Reads F01/F02 state; no BigQuery. Shows masked tables only.
# Cases: first parkinson code (G20 / 332.0), age >= 40, >= MIN_PRE_MONTHS months with >= 10 valid days in the
#        48 months before diagnosis. Tier 2 = >= 2 distinct parkinson code dates.
# Controls: never a parkinson code or PD drug; same sex, birth year +/- 2, same Fitbit coverage rule before the
#        case's diagnosis date (risk-set style, without replacement); up to N_CONTROLS per case.
import numpy as np
import pandas as pd
import aou_core as C
import fitneuro as FN
import landmark as L

C.CFG.update(project="FITNEURO", version="FITNEURO-T2-2026.12.24")
PRE_MONTHS, MIN_PRE_MONTHS, MIN_DAYS_MONTH, N_CONTROLS, MIN_AGE = 48, 12, 10, 4, 40
MEASURES = {"steps": "daily steps", "hr_min": "lowest daily HR (bpm)", "sleep_min": "main sleep (min)",
            "onset_sd": "sleep-onset SD (min)", "mvpa": "MVPA (min/day)"}
BIN = 6   # months per bin in the trajectory table
S = {}
C.begin("T2", "Fitbit trajectories before Parkinson's diagnosis")


def months_between(a, b):
    return (a.dt.year - b.dt.year) * 12 + (a.dt.month - b.dt.month)


def coverage(fbm, P):
    """Months with >= MIN_DAYS_MONTH valid days in the PRE_MONTHS before P.ref_date (exclusive of the dx month)."""
    m = fbm.loc[fbm["n_days"].fillna(0) >= MIN_DAYS_MONTH, ["person_id", "month"]].merge(P, on="person_id")
    rel = months_between(m["month"], m["ref_date"])
    m = m.loc[(rel >= -PRE_MONTHS) & (rel <= -1)]
    return m.groupby("person_id")["month"].nunique()


def p1():
    """Cases and matched controls, with a masked flow."""
    st = L.load()
    fbm, dx, rx, demo = st["fb_month"], st["dx"], st["rx"], st["demo"]
    pd_codes = dx.loc[dx["key"].eq("parkinson")]
    first = pd_codes.groupby("person_id")["date"].min().rename("ref_date")
    ndates = pd_codes.groupby("person_id")["date"].nunique()
    fb_people = set(fbm["person_id"])
    flow = [("Fitbit participants with any parkinson code", len(set(first.index) & fb_people))]
    K = first.reset_index().merge(demo, on="person_id")
    K = K.loc[K["person_id"].isin(fb_people)]
    K["age"] = FN.num(C.completed_age(K["birth_datetime"], K["ref_date"]))
    K = K.loc[K["age"] >= MIN_AGE]
    flow.append((f"aged >= {MIN_AGE} at first code", len(K)))
    cov = coverage(fbm, K[["person_id", "ref_date"]])
    K = K.loc[K["person_id"].map(cov).fillna(0) >= MIN_PRE_MONTHS]
    flow.append((f">= {MIN_PRE_MONTHS} Fitbit months before diagnosis", len(K)))
    K["tier2"] = (K["person_id"].map(ndates) >= 2).astype(int)
    # control pool
    ever = set(pd_codes["person_id"]) | set(rx.loc[rx["key"].eq("pd_rx"), "person_id"])
    pool = demo.loc[demo["person_id"].isin(fb_people - ever)].copy()
    pool["byear"] = pool["birth_datetime"].dt.year
    K["byear"] = K["birth_datetime"].dt.year
    rng = np.random.default_rng(C.CFG["seed"])
    used, pairs = set(), []
    span = fbm.groupby("person_id")["month"].agg(["min", "max"])
    for _, c in K.sample(frac=1, random_state=1).iterrows():
        cand = pool.loc[(pool["sex_at_birth"] == c["sex_at_birth"]) & (pool["byear"].sub(c["byear"]).abs() <= 2)
                        & ~pool["person_id"].isin(used), "person_id"]
        cand = cand[cand.map(span["min"]) <= c["ref_date"] - pd.DateOffset(months=MIN_PRE_MONTHS)]
        if len(cand) == 0:
            continue
        cand = cand.to_numpy().copy()
        rng.shuffle(cand)
        P = pd.DataFrame({"person_id": cand[: N_CONTROLS * 5], "ref_date": c["ref_date"]})
        ok = coverage(fbm, P)
        chosen = [p for p in P["person_id"] if ok.get(p, 0) >= MIN_PRE_MONTHS][:N_CONTROLS]
        if not chosen:
            continue
        used.update(chosen)
        pairs.append({"person_id": c["person_id"], "set_id": c["person_id"], "case": 1, "ref_date": c["ref_date"]})
        pairs += [{"person_id": p, "set_id": c["person_id"], "case": 0, "ref_date": c["ref_date"]} for p in chosen]
    M = pd.DataFrame(pairs)
    flow.append(("cases with >= 1 matched control", int(M["case"].sum()) if len(M) else 0))
    S.update(st=st, M=M, K=K)
    C.show("T1", "Case flow", C.flow_mask(flow))
    if len(M):
        C.show("T1b", "Matched sets", pd.DataFrame([{"n_cases": int(M["case"].sum()),
                                                      "n_controls": int((M["case"] == 0).sum())}]))


def p2():
    """Monthly measures by months before diagnosis, cases vs controls (masked n per cell)."""
    M, fbm = S["M"], S["st"]["fb_month"]
    if not len(M):
        print("no matched sets"); return
    m = fbm.merge(M, on="person_id")
    m["rel"] = months_between(m["month"], m["ref_date"])
    m = m.loc[(m["rel"] >= -PRE_MONTHS) & (m["rel"] <= -1) & (m["n_days"].fillna(0) >= MIN_DAYS_MONTH)].copy()
    m["bin"] = ((m["rel"] + 1) // BIN) * BIN       # -6..-1 -> -6 ... ; label = start month of the bin
    m["bin"] = m["bin"].map(lambda b: f"{int(b)}..{int(b) + BIN - 1}")
    S["m"] = m
    rows = []
    for (b, case), g in m.groupby(["bin", "case"]):
        per = g.groupby("person_id")[list(MEASURES)].mean()
        row = {"months_before_dx": b, "group": "case" if case else "control", "n_persons": len(per)}
        for c in MEASURES:
            row[f"{c}_p50"] = round(float(per[c].median()), 1) if per[c].notna().sum() > C.hide_max() else np.nan
        rows.append(row)
    t = pd.DataFrame(rows).sort_values(["months_before_dx", "group"])
    C.show("T2", "Monthly Fitbit measures before diagnosis (median of person means)", t,
           note="medians blank where 20 or fewer persons contribute")


def p3():
    """Mixed models: measure ~ case * years_before + age + sex, random intercept per person."""
    m = S.get("m")
    if m is None or not len(m):
        print("no data"); return
    import statsmodels.formula.api as smf
    demo = S["st"]["demo"].set_index("person_id")
    m = m.copy()
    m["age"] = FN.num(C.completed_age(m["person_id"].map(demo["birth_datetime"]), m["ref_date"]))
    m["female"] = m["person_id"].map(demo["sex_at_birth"]).astype(str).str.contains("Female", case=False).astype(int)
    m["yrs"] = m["rel"] / 12.0
    rows = []
    for c, lab in MEASURES.items():
        d = m[["person_id", "case", "yrs", "age", "female", c]].dropna()
        if d["case"].sum() == 0 or d["person_id"].nunique() < 50:
            rows.append({"measure": lab, "status": "too few persons"}); continue
        try:
            r = smf.mixedlm(f"{c} ~ case * yrs + age + female", d, groups=d["person_id"]).fit(reml=True)
            for term, name in [("case", "case vs control at diagnosis"), ("case:yrs", "case x years-before (slope diff)")]:
                lo, hi = r.conf_int().loc[term]
                rows.append({"measure": lab, "term": name, "estimate": r.params[term], "lo": lo, "hi": hi,
                             "p": r.pvalues[term], "n_persons": d["person_id"].nunique(),
                             "n_cases": int(d.groupby("person_id")["case"].first().sum()), "status": "estimated"})
        except Exception as exc:
            rows.append({"measure": lab, "status": f"failed: {type(exc).__name__}"})
    C.show("T3", "Mixed models of pre-diagnosis trajectories", pd.DataFrame(rows),
           note="yrs = years relative to diagnosis (negative before); a positive slope difference = steeper decline in cases")


for name, fn in [("1 cases and controls", p1), ("2 trajectories", p2), ("3 mixed models", p3)]:
    C.part(name, fn)
C.end()
