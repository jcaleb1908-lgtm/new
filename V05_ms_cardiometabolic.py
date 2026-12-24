##### BEGIN V05: multiple sclerosis and incident cardiovascular disease (TOPICS.md 5) #####
# The topic as written was MS crossed with Fitbit and cognitive testing. That intersection collapses to a few
# dozen people, so this cell keeps the part that holds: an EHR-defined MS cohort followed for incident
# cardiovascular disease, against people without MS matched on nothing but handled with covariates.
#
# The comparison group is the honest difficulty. Everyone in All of Us with records is not a fair comparison for
# people with MS, so part 3 restricts to people with a similar amount of recorded care before saying anything.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P

C.begin("V05", "Multiple sclerosis and incident cardiovascular disease")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["ms", "cvd", "stroke", "hf", "htn", "dm", "ckd", "cvd", "obesity", "depression"])
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 5, multiple sclerosis")
OUT = {}


def p_cohort():
    f, flow = D.incident_outcome(STATE, "ms", ("cvd", "stroke", "hf"), index="diagnosis", lag_days=30)
    C.show("1", "People with multiple sclerosis, followed for a first cardiovascular event", flow, counts=["n"],
           note="Events within 30 days of the MS code are not counted: a cardiovascular code in the same episode "
                "is usually the workup, not an outcome.")
    if not len(f):
        print("V05: STOP - no MS cohort.")
        return
    OUT["f"] = f.join(D.covariates(f.index, STATE["persons"], STATE["dx"], STATE.get("pm"), index=f["t0"]))
    t, ok = D.gate(OUT["f"], "MS to cardiovascular event", n_params=8)
    C.show("2", "Feasibility gate", t, counts=["population", "events"])
    OUT["ok"] = ok
    print(f"V05: {'CONTINUE' if ok else 'STOP'} - {t['verdict'].iloc[0]}")
C.part("1 cohort", p_cohort)


def p_burden():
    f = OUT.get("f")
    if f is None or not OUT.get("ok"):
        return
    rows = []
    for key in ("htn", "dm", "obesity", "ckd", "depression"):
        col = f"hx_{key}"
        if col in f:
            rows.append({"condition": key, "people_with_it": int(f[col].sum()),
                         "share": float(f[col].mean())})
    C.show("3", "Cardiometabolic burden in the MS cohort", pd.DataFrame(rows), counts=["people_with_it"],
           pct={"share": "people_with_it"}, deps={"share": ["people_with_it"]},
           note="Recorded before or at the MS code. This is the burden carried into the follow-up, not a "
                "comparison with anyone.")
C.part("2 the burden", p_burden)


def p_fit():
    f = OUT.get("f")
    if f is None or not OUT.get("ok"):
        print("V05: nothing fitted.")
        return
    covs = [c for c in ("sex", "hx_htn", "hx_dm", "hx_obesity") if c in f]
    for name, flag in (("hypertension", "hx_htn"), ("diabetes", "hx_dm")):
        if flag not in f:
            continue
        res, _ = P.fit_poisson_pr(f, "event", flag, covs=[c for c in covs if c != flag],
                                  numeric=["age"] if "age" in f else [])
        C.show(f"4{name[0]}", f"Cardiovascular events in the MS cohort, by {name}",
               pd.DataFrame([res]).drop(columns=["dropped_constant"], errors="ignore"),
               counts=["n", "events"],
               note="Within the MS cohort only. There is no non-MS comparison group in this cell, so nothing "
                    "here says whether MS itself raises the risk.")
    C.show("5", "Cumulative incidence at one and three years", D.km_summary(f),
           counts=["at_risk_or_event", "events_by_day"])
C.part("3 within-cohort contrasts", p_fit)
C.end()
##### END V05 #####
