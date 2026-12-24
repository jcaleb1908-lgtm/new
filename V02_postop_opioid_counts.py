##### BEGIN V02 counting cell: persistent opioid use after elective surgery (TOPICS.md 2) #####
# This cell deliberately fits nothing, and the reason is a data fact rather than a sample size. "Persistent use"
# means fills in a window 90 to 180 days after the operation, and the main extraction aggregates each drug class
# to one first date and one last date per person. A last date after day 90 does not tell us a fill happened IN
# that window.
#
# So this counts the people a proper version would run on, and names the one extra query it needs: per-record
# opioid dates for those people only. That query is small, because the person list is small.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P

C.begin("V02", "Persistent opioid use after elective surgery: counting cell")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(rx=["opioid"],
                 px=["elective_surgery", "cholecystectomy"])
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 2, post-operative opioids")
DX, PX, DRUG = STATE["dx"], STATE["px"], STATE["drug"]
OUT = {}


def p_counts():
    surg = D._any_first(PX, ["elective_surgery", "cholecystectomy"]) if PX is not None and len(PX) \
        else pd.Series(dtype="datetime64[ns]")
    first_op = D._first(DRUG, "opioid")
    last_op = D._last(DRUG, "opioid")
    flow = [("has a recorded elective operation", len(surg))]
    if not len(surg):
        C.show("1", "Counting the post-operative cohort", C.flow_mask(flow), counts=["n"],
               note="No procedures were extracted. The procedure code set in pmcore is narrow by design: it is an "
                    "index date, not a complete surgical list.")
        print("V02: ABANDON for now - no recorded operations.")
        return
    f = pd.DataFrame(index=pd.Index(sorted(surg.index), name="person_id"))
    f["surgery_date"] = surg.reindex(f.index)
    f["opioid_first"] = first_op.reindex(f.index)
    f["opioid_last"] = last_op.reindex(f.index)
    # The extraction holds each person's FIRST and LAST opioid record, not every fill, so "none in the 180 days
    # before" cannot be evaluated: someone whose first record is years old may or may not have one in that window.
    # Until 2026-12-24 the filter kept people whose first record fell AFTER (operation - 180 days), which is the
    # opposite of naive, under a label that said the opposite. What the dates can carry is: no opioid record at all
    # before the operation.
    naive = f["opioid_first"].isna() | (f["opioid_first"] >= f["surgery_date"])
    f = f.loc[naive]
    flow.append(("no opioid record at all before the operation", len(f)))
    f["any_opioid_after"] = (f["opioid_first"].notna() & (f["opioid_first"] >= f["surgery_date"])).astype(int)
    flow.append(("an opioid record on or after the operation", int(f["any_opioid_after"].sum())))
    possible = f["opioid_last"].notna() & ((f["opioid_last"] - f["surgery_date"]).dt.days.ge(90))
    flow.append(("last opioid record at least 90 days after it", int(possible.sum())))
    C.show("1", "Counting the post-operative cohort", C.flow_mask(flow), counts=["n"])
    OUT["eligible"] = int(possible.sum())
    OUT["people"] = f.loc[possible].index.tolist()
C.part("1 counts", p_counts)


def p_what_is_missing():
    n = OUT.get("eligible", 0)
    C.show("2", "What this topic needs that the main extraction does not hold", pd.DataFrame([
        {"needed": "opioid fills with their own dates, per person",
         "why": "persistence is fills inside day 90 to 180, and first and last dates cannot show that",
         "cost": f"one small query over {n} people, using pmcore.EVENTS_SQL"},
        {"needed": "days supply or quantity",
         "why": "to tell a long single prescription from repeated short ones",
         "cost": "not available: mostly missing in this CDR (the kit's RUTI-RCC lesson D)"},
        {"needed": "a wider elective-surgery code set",
         "why": "the current set is a handful of common operations, chosen as an index date only",
         "cost": "code curation, no query"},
    ]), counts=[])
    abandon = n < 200
    C.show("3", "Abandon condition", pd.DataFrame([
        {"condition": "fewer than 200 opioid-naive people with an operation and later opioid records",
         "value": n, "abandon_if": "yes" if abandon else "no"}]), counts=["value"],
        note="Below that, the window analysis cannot carry a comparison by group, which is the only part of this "
             "topic that would be new. The second row above cannot be fixed by spending money.")
    print("TOPIC 2:", "ABANDON" if abandon else "needs the per-record opioid query before anything is fitted")
C.part("2 what is missing", p_what_is_missing)
C.end()
##### END V02 #####
