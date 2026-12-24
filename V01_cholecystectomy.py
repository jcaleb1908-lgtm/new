##### BEGIN V01: time to cholecystectomy after gallstones, and biliary complications (TOPICS.md 1) #####
# Surgical urgency is not recorded in structured OMOP. The proxy here is time from the first gallstone code to the
# cholecystectomy, which the unshifted dates in the Controlled Tier make measurable to the day, and the outcome is
# a biliary complication coded before the operation.
#
# The real risk is ascertainment, not sample size: an operation done outside a contributing health system is
# invisible, and someone who never appears to have surgery may simply have had it elsewhere. Part 1 reports how
# many people that could be.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P

C.begin("V01", "Time to cholecystectomy after gallstones, and biliary complications")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["gallstone", "biliary_complication", "htn", "dm", "ckd", "cvd", "obesity", "depression"],
                 px=["cholecystectomy"],
                 survey=True)
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 1, cholecystectomy")
OUT = {}


def p_cohort():
    dx, px = STATE["dx"], STATE.get("px")
    stone = D._first(dx, "gallstone")
    surg = D._first(px, "cholecystectomy") if px is not None and len(px) else pd.Series(dtype="datetime64[ns]")
    comp = D._first(dx, "biliary_complication")
    flow = [("has a gallstone code", len(stone))]
    f = pd.DataFrame(index=pd.Index(sorted(stone.index), name="person_id"))
    f["stone_date"] = stone.reindex(f.index)
    f["surgery_date"] = surg.reindex(f.index) if len(surg) else pd.NaT
    f["complication_date"] = comp.reindex(f.index)
    f = f.loc[~(f["surgery_date"].notna() & (f["surgery_date"] < f["stone_date"]))]
    flow.append(("no cholecystectomy recorded before the first gallstone code", len(f)))
    f["had_surgery"] = f["surgery_date"].notna().astype(int)
    f["days_to_surgery"] = (f["surgery_date"] - f["stone_date"]).dt.days
    f["complication_before_surgery"] = (
        f["complication_date"].notna()
        & (f["complication_date"] >= f["stone_date"])
        & ((f["surgery_date"].isna()) | (f["complication_date"] <= f["surgery_date"]))).astype(int)
    flow.append(("has a recorded cholecystectomy", int(f["had_surgery"].sum())))
    flow.append(("a biliary complication coded first", int(f["complication_before_surgery"].sum())))
    C.show("1", "Building the gallstone cohort", C.flow_mask(flow), counts=["n"],
           note="A person with no recorded operation may have had one outside a contributing health system. That "
                "is the main threat to this design, and the count above is what it would affect.")
    OUT["f"] = f.join(D.covariates(f.index, STATE["persons"], dx, STATE.get("pm"), index=f["stone_date"]))
C.part("1 cohort", p_cohort)


def p_delay():
    f = OUT.get("f")
    if f is None or len(f) < 100:
        print("V01: STOP - fewer than 100 people with a gallstone code.")
        return
    operated = f.loc[f["had_surgery"] == 1]
    if len(operated) >= 21:
        C.show("2", "How long people wait for the operation",
               D.pctl_table(operated["days_to_surgery"], name="days"), counts=[])
    f = f.assign(race_ethnicity=D.race_ethnicity_series(
        f.index, STATE["persons"], C.load_state("survey", required=False),
        C.load_state("survey_roles", internal=False, required=False)))
    OUT["f"] = f
    t, ok = D.gate(f.assign(event=f["complication_before_surgery"]), "biliary complication first", n_params=8)
    C.show("3", "Feasibility gate for the complication outcome", t, counts=["population", "events"])
    OUT["ok"] = ok
C.part("2 the wait", p_delay)


def p_fit():
    f, ok = OUT.get("f"), OUT.get("ok")
    if f is None or not ok:
        print("V01: nothing fitted.")
        return
    covs = [c for c in ("sex", "hx_dm", "hx_obesity") if c in f]
    C.show("4", "Who has a biliary complication before the operation", P.pr_table(
        f, "complication_before_surgery", "race_ethnicity", covs=covs,
        numeric=["age"] if "age" in f else [], label="complication before surgery"),
        counts=["n", "events"],
        note="Read with table 1: people whose operation happened elsewhere look like people who never had one, "
             "and if that differs by group it would produce exactly this pattern without any difference in care.")
C.part("3 complications", p_fit)
C.end()
##### END V01 #####
