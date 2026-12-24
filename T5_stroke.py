# T5 — Activity recovery after a first stroke and recurrent stroke / incident depression. No BigQuery.
# Index = first stroke code (I63/I61, 433.x1/434.x1). Pre window = months -6..-1, post window = months +1..+6.
# Landmark = end of month +6; outcomes after it. Exposure = post-stroke steps (per 1,000) adjusted for pre-stroke
# steps, and recovery ratio (post / pre). Models only when there are >= MIN_EVENTS events.
import numpy as np
import pandas as pd
import aou_core as C
import fitneuro as FN
import landmark as L

C.CFG.update(project="FITNEURO", version="FITNEURO-T5-2026.12.24")
MIN_PRE_DAYS, MIN_POST_DAYS, MIN_AGE, MIN_EVENTS = 60, 30, 18, 100
S = {}
C.begin("T5", "Activity after a first stroke and later outcomes")


def months_between(a, b):
    return (a.dt.year - b.dt.year) * 12 + (a.dt.month - b.dt.month)


def p1():
    """Stroke cohort with pre- and post-stroke Fitbit windows (masked flow)."""
    st = L.load()
    fbm, dx, demo = st["fb_month"], st["dx"], st["demo"]
    s = dx.loc[dx["key"].eq("stroke")].groupby("person_id")["date"].min().rename("index_date").reset_index()
    s = s.loc[s["person_id"].isin(set(fbm["person_id"]))]
    flow = [("Fitbit participants with a stroke code", len(s))]
    m = fbm.merge(s, on="person_id")
    m["rel"] = months_between(m["month"], m["index_date"])
    w = lambda lo, hi: m.loc[(m["rel"] >= lo) & (m["rel"] <= hi)]
    def agg(d):
        g = d.assign(sw=d["steps"] * d["n_days"]).groupby("person_id")
        return pd.DataFrame({"days": g["n_days"].sum(), "steps": g["sw"].sum() / g["n_days"].sum()})
    pre, post = agg(w(-6, -1)), agg(w(1, 6))
    s["pre_days"], s["pre_steps"] = s["person_id"].map(pre["days"]).fillna(0), s["person_id"].map(pre["steps"])
    s["post_days"], s["post_steps"] = s["person_id"].map(post["days"]).fillna(0), s["person_id"].map(post["steps"])
    s = s.loc[s["pre_days"] >= MIN_PRE_DAYS]
    flow.append((f">= {MIN_PRE_DAYS} valid days in the 6 months before", len(s)))
    s = s.loc[s["post_days"] >= MIN_POST_DAYS]
    flow.append((f">= {MIN_POST_DAYS} valid days in months 1-6 after", len(s)))
    s = s.merge(demo, on="person_id", how="left")
    s["age"] = FN.num(C.completed_age(s["birth_datetime"], s["index_date"]))
    s = s.loc[s["age"] >= MIN_AGE]
    flow.append((f"aged >= {MIN_AGE}", len(s)))
    s["landmark"] = s["index_date"] + pd.offsets.MonthEnd(0) + pd.DateOffset(months=6)
    cdr_end = st["visits"]["last_visit"].max()
    last = st["visits"].groupby("person_id")["last_visit"].max()
    death = st["death"].set_index("person_id")["death"]
    s["end"] = pd.concat([s["person_id"].map(last), s["person_id"].map(death)], axis=1).min(axis=1) \
        .fillna(cdr_end).clip(upper=cdr_end)
    s = s.loc[s["end"] > s["landmark"]]
    flow.append(("alive and in EHR after month 6", len(s)))
    s["ratio"] = s["post_steps"] / s["pre_steps"].replace(0, np.nan)
    s["post_k"], s["pre_k"] = s["post_steps"] / 1000.0, s["pre_steps"] / 1000.0
    s["ratio_10"] = s["ratio"] / 0.10
    s["sex"] = s["sex_at_birth"].fillna("missing").astype(str)
    for k in ["depression", "htn", "t2d", "af", "lipid", "ckd"]:
        s[k] = s["person_id"].isin(FN.any_before(dx, k, s, "index_date")).astype(int)
    S.update(st=st, s=s)
    C.show("T1", "Stroke cohort flow", C.flow_mask(flow))
    C.show("T1b", "Steps before and after stroke", pd.DataFrame([
        {"window": "months -6..-1", "n_persons": len(s), "steps_p25_p50_p75": FN.pctl_safe(s["pre_steps"])},
        {"window": "months +1..+6", "n_persons": len(s), "steps_p25_p50_p75": FN.pctl_safe(s["post_steps"])},
        {"window": "ratio post/pre", "n_persons": int(s["ratio"].notna().sum()), "steps_p25_p50_p75": FN.pctl_safe(s["ratio"])}]))


def p2():
    """Recurrent stroke and incident depression after the landmark; Cox only with enough events."""
    s, dx = S["s"], S["st"]["dx"]
    rows = []
    for outcome, excl_prior in [("stroke", False), ("depression", True)]:
        d = s.loc[s[outcome].eq(0)] if excl_prior else s
        ev = FN.first_after(dx, outcome, d, "landmark")
        d = d.copy()
        d["t_ev"] = FN.map_dates(d["person_id"], ev)
        d["event"] = (d["t_ev"].notna() & (d["t_ev"] <= d["end"])).astype(int)
        d["time"] = (d["t_ev"].where(d["event"].eq(1), d["end"]) - d["landmark"]).dt.days / 365.25
        n_ev = int(d["event"].sum())
        base = {"outcome": "recurrent stroke" if outcome == "stroke" else "incident depression",
                "n": len(d), "events": n_ev, "person_years": round(float(d["time"].sum()), 0)}
        if n_ev < MIN_EVENTS:
            rows.append({**base, "status": f"descriptive only (< {MIN_EVENTS} events)"}); continue
        covs = ["pre_k", "age", "sex", "htn", "t2d", "af", "lipid", "ckd"] + (["depression"] if not excl_prior else [])
        for x, lab in [("post_k", "post-stroke steps per 1,000 (adjusted for pre)"),
                       ("ratio_10", "post/pre step ratio, per 10 points")]:
            cv = covs if x == "post_k" else [c for c in covs if c != "pre_k"]
            cv, _ = L.usable(d, cv)
            try:
                r = C.fit_cox(d, "time", "event", x, cv, numeric=["pre_k", "age"])
                rows.append({**base, "exposure": lab, "HR": r["HR"], "lo": r["lo"], "hi": r["hi"], "p": r["p"],
                             "status": r["status"]})
            except Exception as exc:
                rows.append({**base, "exposure": lab, "status": f"failed: {type(exc).__name__}"})
    C.show("T2", "Post-stroke activity and later outcomes", pd.DataFrame(rows),
           note="recurrent stroke = any stroke code after month 6; follow-up codes can be history-of codes (AL9)")


for name, fn in [("1 stroke cohort", p1), ("2 outcomes", p2)]:
    C.part(name, fn)
C.end()
