##### BEGIN V03 counting cell: the functional neurological disorder diagnostic odyssey (TOPICS.md 3) #####
# The interesting measure here is what happens BEFORE the first FND code: how many visits, how many tests, how
# many other diagnoses were tried. The extraction counts visits in one fixed reference year, the same year for
# everybody, so it cannot answer a question about each person's own pre-diagnostic window.
#
# This cell counts the cohort and names the query that would answer it, and it checks the thing most likely to
# kill the topic first: how few people carry an FND code at all.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P

C.begin("V03", "Functional neurological disorder: counting cell")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["fnd", "depression", "anxiety", "migraine", "stroke"])
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 3, functional neurological disorder")
DX, VISITS = STATE["dx"], STATE["visits"]
OUT = {}


def p_counts():
    fnd = D._first(DX, "fnd")
    OUT["n"] = int(len(fnd))
    rows = [{"measure": "people with an FND code", "value": int(len(fnd))}]
    if len(fnd) and VISITS is not None and len(VISITS):
        v = VISITS.set_index("person_id")
        have = v.reindex(fnd.index)["n_visits"] if "n_visits" in v.columns else pd.Series(dtype=float)
        rows.append({"measure": "of those, with any recorded visits", "value": int(have.notna().sum())})
        rows.append({"measure": "median recorded visits among them",
                     "value": float(pd.to_numeric(have, errors="coerce").median())
                     if have.notna().any() else np.nan})
    for other in ("depression", "anxiety", "migraine", "stroke"):
        o = D._first(DX, other).reindex(fnd.index) if len(fnd) else pd.Series(dtype="datetime64[ns]")
        earlier = int((o.notna() & (o < fnd)).sum()) if len(fnd) else 0
        rows.append({"measure": f"had a {other} code before the FND code", "value": earlier})
    C.show("1", "What the FND cohort looks like", pd.DataFrame(rows), counts=["value"],
           note="FND codes are few and heterogeneous, so this count is the first thing that decides the topic.")
C.part("1 counts", p_counts)


def p_verdict():
    n = OUT.get("n", 0)
    C.show("2", "What this topic needs that the main extraction does not hold", pd.DataFrame([
        {"needed": "visits dated relative to each person's own first FND code",
         "why": "the extraction counts visits in one fixed reference year for everybody",
         "cost": f"one small query over {n} people, using pmcore.EVENTS_SQL with visits included"},
        {"needed": "imaging and neurophysiology procedure codes",
         "why": "the odyssey is mostly tests, and the procedure set here has none of them",
         "cost": "code curation, no query"},
    ]), counts=[])
    abandon = n < 300
    C.show("3", "Abandon condition", pd.DataFrame([
        {"condition": "fewer than 300 people with an FND code", "value": n,
         "abandon_if": "yes" if abandon else "no"}]), counts=["value"],
        note="Below that the utilisation comparison has no room for subgroups, and a single median with no "
             "comparison is a descriptive statistic rather than a study.")
    print("TOPIC 3:", "ABANDON" if abandon else "needs the per-person visit window before anything is fitted")
C.part("2 verdict", p_verdict)
C.end()
##### END V03 #####
