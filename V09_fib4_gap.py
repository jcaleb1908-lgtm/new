##### BEGIN V09: advanced fibrosis by FIB-4 with no liver diagnosis (TOPICS.md 9) #####
# Weakest of the surviving group, and the cell says so: the Million Veteran Program covers PNPLA3 and longitudinal
# FIB-4, and a 2026 Lancet Regional Health Americas paper covers FIB-4 risk and outcomes. What is left here is a
# care-gap audit: how many people carry lab values that meet the advanced-fibrosis threshold while no liver
# diagnosis appears anywhere in their record, and whether that gap falls unevenly.
#
# FIB-4 is a surrogate, not histology, and an absent diagnosis code is not proof of an absent diagnosis. Both
# limitations are printed with the result because they bound what the number can mean.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P

C.begin("V09", "Advanced fibrosis by FIB-4 with no liver diagnosis")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["liver_dx", "cirrhosis", "htn", "dm", "ckd", "cvd", "obesity", "depression"],
                 labs=["ast", "alt", "platelet"],
                 survey=True)
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 9, FIB-4")
OUT = {}


def p_fib4():
    labs = STATE["labs"]
    if labs is None or not len(labs):
        print("V09: STOP - no laboratory values were extracted.")
        return
    key = "set_key" if "set_key" in labs.columns else "lab"
    wide = (labs.assign(_d=pd.to_datetime(labs["d"], errors="coerce"))
                .pivot_table(index=["person_id", "_d"], columns=key, values="v", aggfunc="median"))
    need = [c for c in ("ast", "alt", "platelet") if c in wide.columns]
    if len(need) < 3:
        print(f"V09: STOP - the FIB-4 inputs are not all present (found {need}).")
        return
    w = wide.dropna(subset=need).reset_index()
    persons = STATE["persons"].set_index("person_id")
    age = P.age_at(persons.reindex(w["person_id"]).get("birth_datetime",
                   persons.reindex(w["person_id"]).get("year_of_birth")),
                   w["_d"], index=w.index)
    w["age_at_lab"] = pd.to_numeric(age, errors="coerce")
    w["fib4"] = (w["age_at_lab"] * w["ast"]) / (w["platelet"] * np.sqrt(w["alt"]))
    w = w.loc[w["fib4"].between(0, 50)]
    # One row per person: their highest FIB-4, and when it was measured.
    idx = w.sort_values("fib4").groupby("person_id").tail(1).set_index("person_id")
    flow = [("has AST, ALT and platelets on the same day", int(w["person_id"].nunique()))]
    liver = D._any_first(STATE["dx"], ["liver_dx", "cirrhosis"]).reindex(idx.index)
    idx["liver_code_ever"] = liver.notna().astype(int)
    idx["liver_code_before_lab"] = (liver.notna() & (liver <= idx["_d"])).astype(int)
    idx["high_fib4"] = idx["fib4"].ge(P.FIB4_HIGH).astype(int)
    idx["gap"] = ((idx["high_fib4"] == 1) & (idx["liver_code_ever"] == 0)).astype(int)
    flow.append((f"highest FIB-4 at or above {P.FIB4_HIGH}", int(idx["high_fib4"].sum())))
    flow.append(("and no liver diagnosis anywhere in the record", int(idx["gap"].sum())))
    C.show("1", "From laboratory values to an undiagnosed-fibrosis count", C.flow_mask(flow), counts=["n"])
    OUT["f"] = idx.join(D.covariates(idx.index, STATE["persons"], STATE["dx"], STATE.get("pm"),
                                     index=idx["_d"]))
    C.show("2", "Where the FIB-4 values sit",
           D.pctl_table(idx["fib4"], ps=(50, 75, 90, 95, 99), name="fib4"), counts=[])
C.part("1 FIB-4 and the gap", p_fib4)


def p_who():
    f = OUT.get("f")
    if f is None or len(f) < 100:
        print("V09: STOP - too few people with the three laboratory values.")
        return
    t, ok = D.gate(f.assign(event=f["gap"]), "undiagnosed advanced fibrosis", n_params=8)
    C.show("3", "Feasibility gate", t, counts=["population", "events"])
    if not ok:
        print("V09: STOP.")
        return
    f = f.assign(race_ethnicity=D.race_ethnicity_series(
        f.index, STATE["persons"], C.load_state("survey", required=False),
        C.load_state("survey_roles", internal=False, required=False)))
    covs = [c for c in ("sex", "hx_dm", "hx_obesity") if c in f]
    C.show("4", "Who carries an undiagnosed high FIB-4", P.pr_table(
        f, "gap", "race_ethnicity", covs=covs, numeric=["age"] if "age" in f else [],
        label="high FIB-4, no liver diagnosis"), counts=["n", "events"],
        note="Among people who had the three tests. Who gets tested is itself unequal, so this measures the gap "
             "inside the tested group and not in the population.")
    OUT["f"] = f
    OUT["ok"] = True
C.part("2 who carries the gap", p_who)


def p_threshold():
    f = OUT.get("f")
    if f is None or not OUT.get("ok"):
        return
    rows = []
    for cut, name in ((P.FIB4_LOW, "low (rules fibrosis out)"), (P.FIB4_HIGH, "primary"), (3.25, "stricter")):
        g = (f["fib4"].ge(cut) & f["liver_code_ever"].eq(0))
        rows.append({"threshold": cut, "reading": name, "people_in_the_gap": int(g.sum()),
                     "share_of_tested": float(g.mean())})
    C.show("5", "How the count moves with the threshold", pd.DataFrame(rows),
           counts=["people_in_the_gap"], pct={"share_of_tested": "people_in_the_gap"},
           deps={"share_of_tested": ["people_in_the_gap"]},
           note="The threshold is a choice, so the count is reported at three of them rather than one. FIB-4 is "
                "a surrogate for fibrosis, not a diagnosis, and an absent code is not proof of an absent "
                "diagnosis: care received outside contributing systems is invisible here.")
C.part("3 threshold sensitivity", p_threshold)
C.end()
##### END V09 #####
