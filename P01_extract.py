##### BEGIN P01 one extraction for every candidate topic #####
# One pass per CDR table, every code family at once, aggregated in SQL to one row per person per key. This is the
# whole data cost of the candidate topics: P02 counts them and the V cells analyse them with no further queries.
# Everything saved here is participant-level: _INTERNAL, stays in the run folder, never copied out.
#
# The queries themselves live in extract.py, the same ones a topic cell uses on its own. This cell used to carry a
# second copy of each, and both copies had the same two bugs on the first real run. A part whose data an earlier run
# saved is reused and costs nothing; set REFRESH = True in the runner to fetch everything again.
import pandas as pd

import aou_core as C
import extract as X
import pmcore as P

C.begin("P01", "extraction for every candidate topic")
MG = RUN_CONTROL.get("max_gib", 120)
EHR_RX = RUN_CONTROL.get("ehr_src_rx", r"^EHR site")
PM_SRC_RX = RUN_CONTROL.get("pm_src_rx", r"")
REFRESH = bool(RUN_CONTROL.get("refresh", False))


def reuse(name, keys=()):
    """The table an earlier run saved, when it covers what is asked for now; otherwise None."""
    d = None if REFRESH else X._have(name, keys)
    if d is not None:
        print(f"reusing the saved '{name}' table: nothing is queried for it.")
    return d


def by_key(d):
    return d.groupby("set_key")["person_id"].nunique().rename("persons").reset_index()


def p_person():
    """Person and death. Decedents are kept: death ends follow-up, it is not an exclusion (M8)."""
    p, e, d = reuse("persons"), reuse("enroll"), reuse("death")
    if p is None or e is None or d is None:
        p, d, e = X.person_tables(RUN_CONTROL)
    C.show("1", "People, enrolment dates and death records", pd.DataFrame([{
        "persons": p["person_id"].nunique(), "with_enrolment_date": e["person_id"].nunique(),
        "with_death_record": d["person_id"].nunique()}]),
        counts=["persons", "with_enrolment_date", "with_death_record"],
        partitions=[("persons", "with_enrolment_date")],
        note="with_enrolment_date reads <=20 when the number of people WITHOUT a date is 1 to 20: the cell is hidden "
             "to protect that difference, it is not itself small.")
C.part("1 person, death, enrolment", p_person)


def p_pm():
    """Enrolment physical measurements, from the source P00 identified as the programme's own."""
    if not PM_SRC_RX:
        raise SystemExit("STOPPED: set PM_SRC_RX in the runner to the src_id pattern P00 table 4 showed for the "
                         "programme's physical measurements. Without it, 'measured at enrolment' is not what the "
                         "variable would mean.")
    w = reuse("pm")
    src = C.load_state("pm_source", internal=False, required=False)
    if w is not None and src is not None and src["pm_src_rx"].iloc[0] != PM_SRC_RX:
        print(f"the saved measurements used src_id /{src['pm_src_rx'].iloc[0]}/, not /{PM_SRC_RX}/: fetching again.")
        w = None
    if w is None:
        w = X.pm_table(RUN_CONTROL)
    have = [c for c in ("sbp", "dbp", "bmi", "waist", "hip", "height", "weight") if c in w.columns]
    # Systolic and diastolic pressure are recorded together, and so are waist and hip, so two of these counts can
    # differ by 1 to 20 people: that difference is a small cell even though neither count is small. Availability
    # counts above a thousand are reported to the nearest hundred.
    t = pd.DataFrame([{"measurement": c, "persons": int(w[c].notna().sum()),
                       "p25_p50_p75": C.pctl(w[c].dropna())} for c in have])
    t["persons"] = C.coarse(t["persons"])
    C.show("2", "Enrolment measurements available per person (counts to the nearest hundred)", t,
           counts=["persons"])
C.part("2 physical measurements", p_pm)


def p_dx():
    """Every diagnosis family in one pass: first and last date per person per family."""
    d = reuse("dx", list(P.DX))
    if d is None:
        d = X.dx_table(list(P.DX), RUN_CONTROL)
    k = C.load_state("dx_concepts", internal=False, required=False)
    if k is not None and len(k):
        n = k.groupby("set_key").size().reindex(list(P.DX)).fillna(0).astype(int)
        C.show("3", "Diagnosis code families resolved in this CDR", n.rename("codes").rename_axis("set_key")
               .reset_index(), counts=[], note="A family with 0 codes was not found by its regex: fix the regex, do "
                                               "not read its topic as rare.")
    if d is not None and len(d):
        C.show("4", "People with at least one code, by family", by_key(d), counts=["persons"])
C.part("3 diagnoses", p_dx)


def p_px():
    """Procedures (CPT-4, PCS, ICD-9 procedures) for the pathway topics."""
    d = reuse("px", list(P.PX))
    if d is None:
        d = X.px_table(list(P.PX), RUN_CONTROL)
    k = C.load_state("px_concepts", internal=False, required=False)
    if k is None or not len(k):
        print("NOTE: no procedure concept resolved; topics 1 and 25 will report as not feasible.")
        return
    C.show("5a", "Procedure codes each regex matched (read every name: a wrong one is a wrong cohort)",
           k[["set_key", "concept_code", "concept_name"]].sort_values(["set_key", "concept_code"]), counts=[],
           max_rows=250)
    if len(d):
        C.show("5", "People with each procedure", by_key(d), counts=["persons"])
C.part("4 procedures", p_px)


def p_drug():
    """Drug classes as ingredient trees: ingredients by name, then every descendant (M5)."""
    d = reuse("drug", list(P.RX))
    if d is None:
        d = X.drug_table(list(P.RX), RUN_CONTROL)
        k = C.load_state("drug_concepts", internal=False, required=False)
        if k is not None and len(k):
            C.show("7", "Drug concepts reached per class",
                   P.qn(P.DRUG_KEY_COUNT_SQL, P.key_params(k), "drug concepts per class", max_gib=MG), counts=[])
    miss = C.load_state("drug_missing", internal=False, required=False)
    if miss is not None and len(miss):
        C.show("6", "Ingredient names not found in this CDR", miss, counts=[])
    k = C.load_state("drug_concepts", internal=False, required=False)
    if k is not None and len(k):
        C.show("6a", "Ingredients in each drug class", k.groupby("set_key")["ingredient"].apply(
            lambda s: ", ".join(sorted(set(s.astype(str).str.lower())))).reset_index(), counts=[])
    if len(d):
        C.show("8", "People with at least one exposure, by class", by_key(d), counts=["persons"])
C.part("5 drugs", p_drug)


def p_labs():
    """Laboratory values for the lab-based topics, with implausible values dropped, not clipped."""
    d = reuse("labs", list(P.LABS))
    if d is None:
        if REFRESH:
            C.save_state(pd.DataFrame(columns=["person_id", "lab", "d", "v"]), "labs")
        d = X.labs_table(list(P.LABS), RUN_CONTROL)
    if len(d):
        C.show("9", "Laboratory tests and people", pd.DataFrame([{
            "lab": key, "n_tests": len(g), "persons": g["person_id"].nunique(),
            "p25_p50_p75": C.pctl(pd.to_numeric(g["v"], errors="coerce").dropna())}
            for key, g in d.groupby("lab")]), counts=["n_tests", "persons"])
C.part("6 labs", p_labs)


def p_survey():
    """Survey answers for the roles P00 matched. Skips stay as their own level; invalidated responses are excluded
    in the SQL."""
    roles = X.refresh_roles()
    d = reuse("survey")
    if d is not None and roles is not None and not set(roles["question_code"].astype(str)) <= set(
            d["question_code"].astype(str)):
        print("the saved answers do not cover every question matched now: fetching again.")
        d = None
    if d is None:
        d = X.survey_table(RUN_CONTROL)
    if len(d):
        # Two questions that are asked together differ by a handful of people, and that difference is a small cell
        # even where both counts are large, so counts above a thousand are reported to the nearest hundred.
        q = d.groupby("question_code")["person_id"].nunique().rename("persons").reset_index()
        q["persons"] = C.coarse(q["persons"])
        C.show("10", "People answering each question (counts to the nearest hundred)", q, counts=["persons"])
C.part("7 survey", p_survey)


def p_visits():
    """EHR engagement: span, visit count, and visits in the year before enrolment (AL2, AL6)."""
    d = reuse("visits")
    if d is None:
        d = X.visits_table(RUN_CONTROL)
    C.show("11", "EHR engagement", pd.DataFrame([{
        "persons_with_ehr_visit": d["person_id"].nunique(),
        "visits_p25_p50_p75": C.pctl(pd.to_numeric(d["n_visits"], errors="coerce").dropna()),
        "ehr_years_p25_p50_p75": C.pctl(((d["last_visit"] - d["first_visit"]).dt.days / 365.25).dropna())}]),
        counts=["persons_with_ehr_visit"],
        note=f"EHR rows are those whose src_id matches /{EHR_RX}/ (checked in P00).")
C.part("8 visits", p_visits)
C.end()
##### END P01 #####
