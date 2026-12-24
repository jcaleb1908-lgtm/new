##### BEGIN V18 counting cell: environmental exposure and asthma, COPD and stroke (TOPICS.md 18) #####
# The question was whether extreme heat and PM2.5 TRIGGER emergency visits. A trigger study compares each person's
# exposure on the day of the event with their own exposure on other days, so it needs a value per place per day.
# The environmental linkage loaded in this workspace (CHEL) is described as area indicators for whole years. This cell
# reads what it really holds and says which question it can carry; it fits nothing.
import re

import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P
import wbres as W

C.begin("V18", "Environmental exposure: counting cell")
STATE = X.ensure(X.needs(dx=["asthma", "copd", "stroke"]), globals().get("RUN_CONTROL", {}),
                 label="topic 18, environmental exposure")
DX, VIS = STATE["dx"], STATE["visits"]
MG = globals().get("RUN_CONTROL", {}).get("max_gib", 120)
HEAT_RX = r"temp|heat|wbgt|tmax|humid"
PM_RX = r"pm_?2|pm25|particulate|ozone|(?<![a-z])no2|air_?(quality|pollut)"
NAME_RX = r"^(variable|indicator|measure|metric|exposure|feature)(_?(name|label|id))?$"
DAILY_MIN = 300                          # distinct dates below which "daily" is not what the column means
OUT = {"daily": False, "people": pd.Index([]), "exposures": 0}


def p_find():
    """The linkage's tables, and every column with what it looks like."""
    t = W.find(r"chel|clad|hexagon|environmental_?linkage")
    OUT["tables"] = t
    W.show_tables("1", "Loaded tables of the environmental linkage", t)
    if not t:
        print("TOPIC 18: STOP - no environmental linkage is loaded in this workspace.")
        return
    rows = []
    for x in t:
        for c, ty in x["columns"].items():
            kind = ("person" if c == x.person else "place" if re.search(r"hex|h3|geoid|zip", c, re.I) else
                    "heat" if re.search(HEAT_RX, c, re.I) else "air" if re.search(PM_RX, c, re.I) else "time" if
                    re.search(r"date|year|month|(?<![a-z])day", c, re.I) or ty in ("DATE", "TIMESTAMP") else "")
            rows.append({"table": x["table"], "column": c, "type": ty, "looks_like": kind})
    C.show("2", "Every column, and what its name looks like", pd.DataFrame(rows), counts=[], max_rows=400)
    OUT["exposures"] = sum(r["looks_like"] in ("heat", "air") for r in rows)
C.part("1 what the linkage holds", p_find)


def p_shape():
    """How many people it links, and how many points in time it has. This decides the design."""
    rows = []
    for i, x in enumerate(OUT.get("tables") or []):
        when = x.col(r"^date$", r"date", types=("DATE", "DATETIME", "TIMESTAMP", "STRING")) or x.col(r"year", r"month")
        name = x.col(NAME_RX, types=("STRING",))
        if not (x.person or when or name):
            continue
        sel = ["COUNT(*) AS n_rows"]
        sel.append(f"COUNT(DISTINCT {x.person}) AS persons" if x.person else "CAST(NULL AS INT64) AS persons")
        sel.append(f"COUNT(DISTINCT CAST({when} AS STRING)) AS time_points" if when else "0 AS time_points")
        try:
            d = P.qn(f"SELECT {', '.join(sel)} FROM {x.fq}", [], f"environment shape {i + 1}", max_gib=MG)
            rows.append({"table": x["table"], "time_column": when or "(none)", "persons": d["persons"].iloc[0],
                         "time_points": int(d["time_points"].iloc[0] or 0)})
            if when and re.search(r"date", when, re.I) and rows[-1]["time_points"] >= DAILY_MIN and (
                    x.col(HEAT_RX) or x.col(PM_RX) or name):
                OUT["daily"] = True
            if name:
                v = P.qn(f"SELECT CAST({name} AS STRING) AS variable FROM {x.fq} GROUP BY 1 ORDER BY 1 LIMIT 300", [],
                         f"environment variables {i + 1}", max_gib=MG)
                C.show(f"3_{i + 1}", f"Variables listed in {x.label}", v, counts=[], max_rows=300)
                OUT["exposures"] += int(v["variable"].astype(str).str.contains(f"{HEAT_RX}|{PM_RX}", case=False,
                                                                               regex=True).sum())
            if x.person:
                ids = P.qn(f"SELECT DISTINCT {x.person} AS person_id FROM {x.fq}", [], f"people linked {i + 1}",
                           max_gib=MG)
                OUT["people"] = OUT["people"].union(pd.Index(ids["person_id"]))
        except RuntimeError as exc:
            rows.append({"table": x["table"], "time_column": f"not read: {str(exc)[:80]}"})
    if rows:
        C.show("4", "People linked, and points in time", pd.DataFrame(rows), counts=["persons"],
               note=f"A trigger study needs a date column with a value for every day. Fewer than {DAILY_MIN} distinct "
                    "dates means one value per year or per release, which cannot separate the day of an event from "
                    "the day before.")
C.part("2 its shape", p_shape)


def p_counts():
    """What an association by area could use: linked people with EHR data, and new diagnoses after enrolment."""
    ppl = OUT["people"]
    if not len(ppl):
        return
    ehr = pd.Index(VIS.loc[pd.to_numeric(VIS["n_visits"], errors="coerce").fillna(0) >= 1, "person_id"])
    base = ppl.intersection(ehr)
    t0 = STATE["enroll"].set_index("person_id")["primary_consent_date"]
    rows = []
    for key, label in (("asthma", "asthma"), ("copd", "COPD"), ("stroke", "stroke")):
        f = D._first(DX, key)
        f = f.loc[f.index.isin(base)]
        rows.append({"outcome": label, "linked_people_with_ehr": len(base), "people_with_the_code": len(f),
                     "cases_first_coded_after_enrolment": int((f > t0.reindex(f.index)).sum())})
    OUT["events"] = max(r["cases_first_coded_after_enrolment"] for r in rows)
    C.show("5", "What an association by area could use", pd.DataFrame(rows),
           counts=["linked_people_with_ehr", "people_with_the_code", "cases_first_coded_after_enrolment"],
           partitions=[("linked_people_with_ehr", "people_with_the_code"),
                       ("people_with_the_code", "cases_first_coded_after_enrolment")])
C.part("3 the outcome side", p_counts)


def p_decide():
    if not OUT.get("tables"):
        return
    ev = OUT.get("events", 0)
    if OUT["daily"]:
        v = "the trigger question can be asked: a dated exposure exists. Write the case-crossover next"
    elif not len(OUT["people"]):
        v = "STOP: no table links people to places, so nothing can be joined"
    elif not OUT["exposures"]:
        v = "STOP: no heat or air-pollution variable was recognised by name. Read tables 2 and 3 before accepting this"
    elif ev < 100:
        v = "STOP: fewer than 100 new diagnoses among linked people"
    else:
        v = ("STOP for heat and PM2.5 as triggers: no daily value. An association of long-term area exposure with new "
             "asthma or COPD is countable, and is a different, weaker question")
    C.show("6", "Decision for topic 18", pd.DataFrame([{"decision": v}]), counts=[],
           note="Exposure is the area's, not the person's, and the area is where they lived when it was recorded.")
    print("TOPIC 18:", v)
C.part("4 decision", p_decide)
C.end()
##### END V18 #####
