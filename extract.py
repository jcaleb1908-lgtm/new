##### BEGIN extract: per-topic extraction, so a topic cell can stand on its own #####
# Why this exists. P01 pulls every code family in one pass, which is right when all the topics are being screened
# together in one workspace. It is wrong once a surviving topic moves to a workspace of its own: there, the cell
# has to fetch what it needs and nothing else, with no earlier shared run to depend on.
#
# So each topic cell declares a NEEDS dict and calls ensure(). ensure() reuses saved state where it already covers
# what the cell asked for, and queries only the gap. In the screening workspace, after P01, that gap is empty and
# ensure() queries nothing. In a fresh workspace it does the whole small extraction itself.
#
# WHAT IT COSTS. `aou_core.q` prints the dry-run scan size before every query, so each cell reports its own bill
# before spending anything: that printed number is the figure to trust, not an estimate here. Restricting a query
# to one topic's concept IDs filters rows but does not necessarily shrink the scan, because BigQuery charges for
# the columns a query reads. The saving comes from skipping whole tables a topic does not need, and `measurement`
# is the expensive one: a topic that needs no labs and no physical measurements never touches it.

import numpy as np
import pandas as pd

import aou_core as C
import pmcore as P

# Every table ensure() can fill, and the state name it saves under.
TABLES = ("persons", "death", "enroll", "pm", "dx", "px", "drug", "labs", "survey", "visits")

EMPTY = pd.DataFrame(columns=["person_id", "set_key", "first_date", "last_date", "n_records"])

# Which CDR tables each fetch actually scans, read off the SQL in pmcore rather than remembered. This is the cost
# picture: `dx` is three tables, not one, because a diagnosis code can sit in any of them, and `measurement` is the
# expensive table, which only the lab and physical-measurement fetches touch.
SCANS = {
    "persons, death, enrolment": ("person", "observation", "death"),
    "dx": ("condition_occurrence", "observation", "procedure_occurrence"),
    "px": ("procedure_occurrence",),
    "drug": ("drug_exposure", "concept_ancestor"),
    "labs": ("measurement",),
    "pm": ("measurement",),
    "survey": ("observation",),
    "visits": ("visit_occurrence",),
}


def needs(dx=(), rx=(), px=(), labs=(), pm=False, survey=False, visits=True, person=True):
    """Build a NEEDS dict. Defaults: person and visit tables yes, the rest only if asked for."""
    return {"dx": tuple(dx), "rx": tuple(rx), "px": tuple(px), "labs": tuple(labs),
            "pm": bool(pm), "survey": bool(survey), "visits": bool(visits), "person": bool(person)}


def _have(name, keys=()):
    """Saved state for one table, if it exists and covers the keys asked for; otherwise None."""
    d = C.load_state(name, required=False)
    if d is None or not len(d):
        return None
    if keys and name != "labs":
        # Saved as covering these keys even when a key had nobody in it, or an empty family is fetched for ever.
        done = C.load_state(f"{name}_keys", internal=False, required=False)
        if done is not None and set(keys).issubset(set(done["set_key"].astype(str))):
            return d
    if keys:
        col = "set_key" if "set_key" in d.columns else ("lab" if "lab" in d.columns else None)
        if col is None:
            return None
        if not set(keys).issubset(set(d[col].astype(str).unique())):
            return None
    return d


def _mg(run_control):
    return (run_control or {}).get("max_gib", 120)


def _save_keyed(d, name, keys):
    """Save a keyed table together with the list of keys it was asked for, so "nobody has this code" and "this code
    was never fetched" stay different answers."""
    C.save_state(d, name)
    C.save_state(pd.DataFrame({"set_key": sorted(set(keys))}), f"{name}_keys", internal=False)
    return d


def _covered(name):
    """Keys a saved table already covers. A gap is fetched together with these, because a fetch replaces the table:
    asking for one topic's keys alone would delete every other topic's rows from the shared state."""
    if C.load_state(name, required=False) is None:
        return []
    k = C.load_state(f"{name}_keys", internal=False, required=False)
    return [] if k is None else k["set_key"].astype(str).tolist()


# ------------------------------------------------------------------------------- one table at a time

def person_tables(run_control=None):
    p = P.qn(P.PERSON_SQL, [], "person")
    p["birth_datetime"] = C.to_date(p["birth_datetime"])
    C.save_state(p, "persons")
    d = P.qn(C.PRIMARY_DEATH_SQL, [], "primary death record")
    d["death_date"] = C.to_date(d["death_date"])
    d = d.sort_values("death_date").drop_duplicates("person_id")      # v9 can flag more than one (RUTI C3)
    C.save_state(d, "death")
    e = P.qn(C.PRIMARY_CONSENT_SQL, [], "primary consent date")
    e["primary_consent_date"] = C.to_date(e["primary_consent_date"])
    C.save_state(e, "enroll")
    return p, d, e


def pm_table(run_control=None):
    """Enrolment physical measurements. Needs the src_id pattern P00 found, or 'measured at enrolment' is not what
    the variable would mean."""
    src = (run_control or {}).get("pm_src_rx", "")
    if not src:
        raise SystemExit("STOPPED: this topic needs the enrolment physical measurements, so set pm_src_rx in the "
                         "runner to the src_id pattern P00 table 4 showed. Run STAGE 'probe' first if you have "
                         "not.")
    res = C.load_state("pm_concepts", internal=False, required=False)
    if res is None or not len(res):
        # Resolve the measurement concepts the way P00 does: LOINC code first, then the name regex. Nothing is
        # assumed from a concept ID written in a topic file (M1, M2).
        by_code = P.qn(P.CONCEPT_BY_CODE_SQL,
                       [C.A("vocabs", "STRING", ["LOINC"]),
                        C.S("rx", "STRING", "^(" + "|".join(
                            c for sp in P.PM_ITEMS.values() for c in sp["loinc"]).replace(".", r"\.") + ")$")],
                       "PM concepts by LOINC code")
        by_name = P.qn(P.MEASUREMENT_NAME_SQL, [C.S("rx", "STRING", P.PM_NAME_SEARCH)],
                       "measurement concepts by name", max_gib=_mg(run_control))
        res, problems = P.resolve_pm_concepts(by_code, by_name)
        if res is None or res.empty:
            raise SystemExit("STOPPED: no physical-measurement concept resolved in this CDR.")
        C.save_state(res, "pm_concepts", internal=False)
    ids = res.loc[res["name_ok"], "concept_id"].astype(int).unique().tolist()
    d = P.qn(P.with_src(P.PM_SQL, "measurement", "m"),
             [C.A("ids", "INT64", ids), C.S("pm_src_rx", "STRING", src)],
             "enrolment physical measurements", max_gib=_mg(run_control))
    if d.empty:
        raise SystemExit(f"STOPPED: no measurement matched src_id /{src}/. Check P00 table 4 and reset it.")
    d["pm_date"] = C.to_date(d["pm_date"])
    w = P.pm_wide(d, res)
    C.save_state(w, "pm")
    C.save_state(pd.DataFrame({"pm_src_rx": [src]}), "pm_source", internal=False)
    return w


def dx_table(keys, run_control=None):
    """Diagnosis families, restricted to the keys this topic asked for."""
    keys = [k for k in keys if k in P.DX]
    if not keys:
        return _save_keyed(EMPTY.copy(), "dx", keys)
    con = P.qn(P.CONCEPT_BY_CODE_SQL,
               [C.A("vocabs", "STRING", ["ICD10CM", "ICD9CM"]),
                C.S("rx", "STRING", P.all_code_regex(keys))], "diagnosis source concepts")
    resolved = P.assign_dx_keys(con)
    resolved = resolved.loc[resolved["set_key"].isin(keys)]
    if resolved.empty:
        print(f"NOTE: no diagnosis concept resolved for {keys}; this topic will report as not feasible.")
        return _save_keyed(EMPTY.copy(), "dx", keys)
    C.save_state(resolved, "dx_concepts", internal=False)
    d = P.qn(P.DX_SQL, [C.A("ids", "INT64", resolved["concept_id"].astype(int).unique().tolist())]
             + P.key_params(resolved),
             "diagnosis dates", max_gib=_mg(run_control))
    for c in ("first_date", "last_date"):
        d[c] = C.to_date(d[c])
    return _save_keyed(d, "dx", keys)


def px_table(keys, run_control=None):
    keys = [k for k in keys if k in P.PX]
    if not keys:
        return _save_keyed(EMPTY.copy(), "px", keys)
    rx = "(" + "|".join(P.PX[k] for k in keys) + ")"
    con = P.qn(P.CONCEPT_BY_CODE_SQL,
               [C.A("vocabs", "STRING", ["CPT4", "ICD10PCS", "ICD9Proc", "HCPCS"]), C.S("rx", "STRING", rx)],
               "procedure source concepts")
    rows = []
    for key in keys:
        if "concept_code" not in getattr(con, "columns", []):
            continue        # nothing in this workspace's concept table matched: an empty family, not a crash
        m = con.loc[con["concept_code"].astype(str).str.contains(P.PX[key], regex=True, na=False)]
        rows += [{"set_key": key, "concept_id": int(c), "concept_code": code, "concept_name": name}
                 for c, code, name in zip(m["concept_id"], m["concept_code"], m["concept_name"])]
    k = pd.DataFrame(rows)
    if k.empty:
        print(f"NOTE: no procedure concept resolved for {keys}.")
        return _save_keyed(EMPTY.copy(), "px", keys)
    C.save_state(k, "px_concepts", internal=False)
    d = P.qn(P.PX_SQL, [C.A("ids", "INT64", k["concept_id"].astype(int).unique().tolist())] + P.key_params(k),
             "procedure dates", max_gib=_mg(run_control))
    for c in ("first_date", "last_date"):
        d[c] = C.to_date(d[c])
    return _save_keyed(d, "px", keys)


def drug_table(keys, run_control=None):
    """Drug classes as ingredient trees: ingredients by name, then every descendant (M5), for these classes only."""
    keys = [k for k in keys if k in P.RX]
    if not keys:
        return _save_keyed(EMPTY.copy(), "drug", keys)
    ing = P.qn(P.INGREDIENT_SQL, P.ingredient_params(keys), "RxNorm ingredients by name")
    k, missing = P.assign_rx_keys(ing, keys)
    C.save_state(pd.DataFrame({"ingredient": missing}, dtype=object), "drug_missing", internal=False)
    if k.empty:
        print(f"NOTE: no RxNorm ingredient resolved for {keys}.")
        return _save_keyed(EMPTY.copy(), "drug", keys)
    C.save_state(k, "drug_concepts", internal=False)
    d = P.qn(P.DRUG_SQL, P.key_params(k),
             "drug exposure dates", max_gib=_mg(run_control))
    for c in ("first_date", "last_date"):
        d[c] = C.to_date(d[c])
    return _save_keyed(d, "drug", keys)


def labs_table(keys, run_control=None):
    keys = [k for k in keys if k in P.LABS]
    # Each laboratory test is its own scan of `measurement`, the expensive table, so fetch only the missing ones and
    # keep the rest.
    old = C.load_state("labs", required=False)
    res = [] if old is None or not len(old) else [old]
    have = set() if not res else set(old["lab"].astype(str))
    for key in [k for k in keys if k not in have]:
        spec = P.LABS[key]
        con = P.qn(P.CONCEPT_BY_CODE_SQL,
                   [C.A("vocabs", "STRING", ["LOINC"]),
                    C.S("rx", "STRING", "^(" + "|".join(spec["loinc"]).replace(".", r"\.") + ")$")],
                   f"{key} concepts")
        ok = con.loc[con["concept_name"].astype(str).str.contains(spec["name_rx"], case=False, regex=True)] \
            if len(con) else con
        if ok.empty:
            print(f"NOTE: no concept for lab {key}; this topic may report as not feasible.")
            continue
        d = P.qn(P.LAB_SQL, [C.A("ids", "INT64", ok["concept_id"].astype(int).tolist()),
                             C.S("lo", "FLOAT64", float(spec["lo"])), C.S("hi", "FLOAT64", float(spec["hi"]))],
                 f"{key} values", max_gib=_mg(run_control))
        d["d"] = C.to_date(d["d"])
        d.insert(1, "lab", key)
        res.append(d)
    out = pd.concat(res, ignore_index=True) if res else pd.DataFrame(columns=["person_id", "lab", "d", "v"])
    C.save_state(out, "labs")
    return out


def refresh_roles():
    """The survey roles, re-derived from P00's saved inventory when there is one (see pmcore.survey_roles)."""
    inv = C.load_state("survey_inventory", internal=False, required=False)
    if inv is not None and len(inv) and "question" in inv.columns:
        roles = P.survey_roles(inv)
        C.save_state(roles, "survey_roles", internal=False)
        return roles
    return C.load_state("survey_roles", internal=False, required=False)


def survey_table(run_control=None):
    roles = refresh_roles()
    empty = pd.DataFrame(columns=["person_id", "question_code", "answer_code", "answer", "first_date"])
    if roles is None or roles.empty:
        print("NOTE: no survey roles recorded. Run STAGE 'probe' first: P00 writes them. Survey-based parts of "
              "this topic will report as not feasible.")
        C.save_state(empty, "survey")
        return empty
    d = P.qn(P.SURVEY_SQL, [C.A("qcodes", "STRING", sorted(roles["question_code"].astype(str).unique()))],
             "survey answers", max_gib=_mg(run_control))
    d["first_date"] = C.to_date(d["first_date"])
    C.save_state(d, "survey")
    return d


def visits_table(run_control=None):
    e = C.load_state("enroll", required=False)
    ref = pd.Timestamp(e["primary_consent_date"].median()) if e is not None and len(e) else pd.Timestamp("2020-01-01")
    d = P.qn(P.with_src(P.VISIT_SQL, "visit_occurrence", "v"),
             [C.S("ref", "DATE", str(ref.date())),
              C.S("ehr_rx", "STRING", (run_control or {}).get("ehr_src_rx", r"^EHR site"))],
             "EHR visits", max_gib=_mg(run_control))
    for c in ("first_visit", "last_visit"):
        d[c] = C.to_date(d[c])
    C.save_state(d, "visits")
    return d


# ------------------------------------------------------------------------------- the one call a cell makes

def ensure(spec, run_control=None, label="this topic"):
    """Make sure the state this topic needs exists, and return it as a dict of frames.

    Reuses whatever a previous run already saved and covers, and queries only the gap, so the same cell works in
    the screening workspace after P01 (where it queries nothing) and in a fresh workspace of its own (where it
    does its own small extraction). Prints a table of what it reused and what it fetched, because the difference
    is the bill."""
    spec = {**needs(), **(spec or {})}
    out, actions = {}, []

    def mark(name, source):
        actions.append({"table": name, "source": source})

    if spec["person"]:
        if _have("persons") is not None and _have("enroll") is not None:
            mark("persons, death, enrolment", "reused")
        else:
            person_tables(run_control)
            mark("persons, death, enrolment", "fetched")
    for name, keys in (("dx", spec["dx"]), ("px", spec["px"]), ("drug", spec["rx"]), ("labs", spec["labs"])):
        if not keys:
            continue
        if _have(name, keys) is not None:
            mark(name, "reused")
        else:
            if name != "labs":
                keys = sorted(set(keys) | set(_covered(name)))
            {"dx": dx_table, "px": px_table, "drug": drug_table, "labs": labs_table}[name](keys, run_control)
            mark(name, "fetched")
    if spec["pm"]:
        if _have("pm") is not None:
            mark("pm", "reused")
        else:
            pm_table(run_control)
            mark("pm", "fetched")
    if spec["survey"]:
        if _have("survey") is not None:
            mark("survey", "reused")
        else:
            survey_table(run_control)
            mark("survey", "fetched")
    if spec["visits"]:
        if _have("visits") is not None:
            mark("visits", "reused")
        else:
            visits_table(run_control)
            mark("visits", "fetched")

    for name in TABLES:
        out[name] = C.load_state(name, required=False)
    out["survey_roles"] = C.load_state("survey_roles", internal=False, required=False)
    t = pd.DataFrame(actions) if actions else pd.DataFrame(columns=["table", "source"])
    if len(t):
        t["cdr_tables_scanned"] = t.apply(
            lambda r: ", ".join(SCANS.get(r["table"], ())) if r["source"] == "fetched" else "", axis=1)
    C.show("0", f"Extraction for {label}: what was reused and what was fetched", t, counts=[],
           note="'reused' means a previous run in this workspace already held it and nothing was queried. "
                "'fetched' means this cell queried it; the scan size for each of those queries is printed above "
                "this table, and that printed figure is the bill, not an estimate. Restricting a query to one "
                "topic's concept IDs filters rows but need not shrink the scan, because BigQuery charges for the "
                "columns a query reads: the saving comes from the tables a topic never touches.")
    return out

##### END extract #####
