##### BEGIN V29: normal-weight central obesity and incident diabetes or cardiovascular disease (TOPICS.md 29) #####
# Close to taken: a November 2026 All of Us preprint covers waist-to-height ratio against BMI. This cell keeps the
# waist-to-HIP angle, which that preprint does not use, and says plainly in its output that the framing has to be
# checked against the preprint before anything is written.
#
# The strength here is the measurement: waist and hip are measured at enrolment by staff, to a protocol, and are
# almost never in an EHR. The weakness is that they are measured once, so this is a baseline exposure and not a
# trajectory.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P

C.begin("V29", "Normal-weight central obesity and incident diabetes or cardiovascular disease")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["dm", "cvd", "stroke", "htn", "dm", "ckd", "cvd", "obesity", "depression"],
                 pm=True)
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 29, central obesity")
OUT = {}


def p_exposure():
    pm = STATE["pm"]
    pm = pm.set_index("person_id") if "person_id" in pm.columns else pm
    need = [c for c in ("waist", "hip", "bmi") if c in pm.columns]
    if len(need) < 3:
        print(f"V29: STOP - the enrolment measurements are not all present (found {need}). "
              "P00's table 4 names the src_id pattern that P01 needs for these.")
        return
    f = pm.loc[pm[["waist", "hip", "bmi"]].notna().all(axis=1)].copy()
    flow = [("has waist, hip and BMI at enrolment", len(f))]
    f["whr"] = f["waist"] / f["hip"]
    f = f.loc[f["whr"].between(0.5, 1.5)]
    flow.append(("waist-to-hip ratio inside a plausible range", len(f)))
    cov = D.covariates(f.index, STATE["persons"], STATE["dx"], index=pd.to_datetime(
        f.get("pm_date", pd.Series(pd.NaT, index=f.index)), errors="coerce"))
    f = f.join(cov)
    cut = f["sex"].map(P.WHR_CUT)
    f["central"] = (f["whr"] > cut).astype(int)
    f["normal_bmi"] = f["bmi"].between(18.5, 25).astype(int)
    f["nwco"] = ((f["central"] == 1) & (f["normal_bmi"] == 1)).astype(int)
    f["obese_bmi"] = f["bmi"].ge(30).astype(int)
    flow.append(("normal BMI with a high waist-to-hip ratio", int(f["nwco"].sum())))
    C.show("1", "Building the exposure", C.flow_mask(flow), counts=["n"],
           note=f"Waist-to-hip thresholds: {P.WHR_CUT}. People whose sex is unknown get no threshold and fall "
                "out of the exposure, which is the honest handling, not an assumption.")
    OUT["f"] = f
C.part("1 exposure", p_exposure)


def p_outcome():
    f = OUT.get("f")
    if f is None or len(f) < 100:
        print("V29: STOP.")
        return
    out = D._any_first(STATE["dx"], ["dm", "cvd", "stroke"])
    t0 = pd.to_datetime(f.get("pm_date", pd.Series(pd.NaT, index=f.index)), errors="coerce")
    o = out.reindex(f.index)
    prior = o.notna() & (o <= t0)
    g = f.loc[~prior.fillna(False)].copy()
    g["event"] = (o.reindex(g.index).notna() & (o.reindex(g.index) > t0.reindex(g.index))).astype(int)
    C.show("2", "Free of diabetes and cardiovascular disease at the measurement",
           C.flow_mask([("measured", len(f)), ("no diabetes or cardiovascular disease before it", len(g)),
                        ("developed one afterwards", int(g["event"].sum()))]), counts=["n"])
    t, ok = D.gate(g, "normal-weight central obesity", n_params=8, exposure="nwco")
    C.show("3", "Feasibility gate", t, counts=["population", "exposed", "events"])
    OUT["g"], OUT["ok"] = g, ok
    if not ok:
        print("V29: STOP.")
C.part("2 outcome", p_outcome)


def p_fit():
    g, ok = OUT.get("g"), OUT.get("ok")
    if g is None or not ok:
        return
    covs = [c for c in ("sex", "hx_htn") if c in g]
    res, _ = P.fit_poisson_pr(g, "event", "nwco", covs=covs, numeric=["age"] if "age" in g else [])
    C.show("4", "Diabetes or cardiovascular disease after normal-weight central obesity",
           pd.DataFrame([res]).drop(columns=["dropped_constant"], errors="ignore"), counts=["n", "events"],
           note="The comparison group is everyone else measured, which includes people who are obese by BMI. "
                "Table 5 separates them, because mixing them is what makes this contrast easy to misread.")
    # Against everyone else measured (table 4) the exposure looks protective, because "everyone else" is mostly
    # people who are obese by BMI. The contrast the topic is about is against people whose BMI AND waist-to-hip are
    # both normal, which is this table.
    nb = g.loc[g["normal_bmi"] == 1]
    if int(nb["nwco"].sum()) >= 21 and int(nb["event"].sum()) >= 40:
        res2, _ = P.fit_poisson_pr(nb, "event", "nwco", covs=covs, numeric=["age"] if "age" in nb else [])
        C.show("4b", "The same outcome within normal BMI only: high waist-to-hip against normal waist-to-hip",
               pd.DataFrame([res2]).drop(columns=["dropped_constant"], errors="ignore"), counts=["n", "events"],
               note="This is the primary contrast for this topic. Table 4 keeps the comparison with everyone else "
                    "measured, which answers a different question and points the other way.")
    rows = []
    for name, mask in (("normal BMI, normal waist-to-hip", (g["normal_bmi"] == 1) & (g["central"] == 0)),
                       ("normal BMI, high waist-to-hip", g["nwco"] == 1),
                       ("obese by BMI", g["obese_bmi"] == 1)):
        sub = g.loc[mask]
        rows.append({"group": name, "people": int(len(sub)), "events": int(sub["event"].sum()),
                     "share_with_event": float(sub["event"].mean()) if len(sub) else np.nan})
    C.show("5", "The three body-shape groups side by side", pd.DataFrame(rows),
           counts=["people", "events"], pct={"share_with_event": "events"},
           deps={"share_with_event": ["people", "events"]},
           note="If the middle row sits near the bottom row, BMI alone is missing a group, which is the whole "
                "claim of this topic. Check the November 2026 All of Us waist-to-height preprint before writing "
                "this up: the overlap is in the framing, not in the data.")
C.part("3 the three groups", p_fit)
C.end()
##### END V29 #####
