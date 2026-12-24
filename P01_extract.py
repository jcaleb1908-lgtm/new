##### BEGIN P01 one extraction for every candidate topic #####
# One pass per CDR table, every code family at once, aggregated in SQL to one row per person per key. This is the
# whole data cost of the candidate topics: P02 counts them and the V cells analyse them with no further queries.
# Everything saved here is participant-level: _INTERNAL, stays in the run folder, never copied out.
import numpy as np
import pandas as pd

import aou_core as C
import pmcore as P

C.begin("P01", "extraction for every candidate topic")
MG = RUN_CONTROL.get("max_gib", 120)
EHR_RX = RUN_CONTROL.get("ehr_src_rx", r"^EHR site")
PM_SRC_RX = RUN_CONTROL.get("pm_src_rx", r"")


def p_person():
    """Person and death. Decedents are kept: death ends follow-up, it is not an exclusion (M8)."""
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
    C.show("1", "People, enrolment dates and death records", pd.DataFrame([{
        "persons": p["person_id"].nunique(), "with_enrolment_date": e["person_id"].nunique(),
        "with_death_record": d["person_id"].nunique()}]), counts=["persons", "with_enrolment_date",
                                                                 "with_death_record"])
C.part("1 person, death, enrolment", p_person)


def p_pm():
    """Enrolment physical measurements, from the source P00 identified as the programme's own."""
    res = C.load_state("pm_concepts", internal=False)
    if not PM_SRC_RX:
        raise SystemExit("STOPPED: set pm_src_rx in the runner to the src_id pattern P00 table 4 showed for the "
                         "programme's physical measurements. Without it, 'measured at enrolment' is not what the "
                         "variable would mean.")
    ids = res.loc[res["name_ok"], "concept_id"].astype(int).unique().tolist()
    d = P.qn(P.with_src(P.PM_SQL, "measurement", "m"),
             [C.A("ids", "INT64", ids), C.S("pm_src_rx", "STRING", PM_SRC_RX)],
             "enrolment physical measurements", max_gib=MG)
    if d.empty:
        raise SystemExit(f"STOPPED: no measurement matched src_id /{PM_SRC_RX}/. Check P00 table 4 and reset it.")
    d["pm_date"] = C.to_date(d["pm_date"])
    w = P.pm_wide(d, res)
    C.save_state(w, "pm")
    have = [c for c in ("sbp", "dbp", "bmi", "waist", "hip", "height", "weight") if c in w.columns]
    t = pd.DataFrame([{"measurement": c, "persons": int(w[c].notna().sum()),
                       "p25_p50_p75": C.pctl(w[c].dropna())} for c in have])
    C.show("2", "Enrolment measurements available per person", t, counts=["persons"])
C.part("2 physical measurements", p_pm)


def p_dx():
    """Every diagnosis family in one pass: first and last date per person per family."""
    con = P.qn(P.CONCEPT_BY_CODE_SQL,
               [C.A("vocabs", "STRING", ["ICD10CM", "ICD9CM"]), C.S("rx", "STRING", P.all_code_regex())],
               "diagnosis source concepts")
    keys = P.assign_dx_keys(con)
    C.save_state(keys, "dx_concepts", internal=False)
    C.show("3", "Diagnosis code families resolved in this CDR", keys.groupby("set_key").size().rename("codes")
           .reset_index(), counts=[])
    d = P.qn(P.DX_SQL, [C.A("ids", "INT64", keys["concept_id"].astype(int).unique().tolist()),
                        C.A("keys", "STRUCT<concept_id INT64, set_key STRING>",
                            P.struct_keys(keys).to_dict("records"))],
             "diagnosis dates", max_gib=MG)
    for c in ("first_date", "last_date"):
        d[c] = C.to_date(d[c])
    C.save_state(d, "dx")
    C.show("4", "People with at least one code, by family", d.groupby("set_key")["person_id"].nunique()
           .rename("persons").reset_index(), counts=["persons"])
C.part("3 diagnoses", p_dx)


def p_px():
    """Procedures (CPT-4, PCS, ICD-9 procedures) for the pathway topics."""
    rx = "(" + "|".join(P.PX.values()) + ")"
    con = P.qn(P.CONCEPT_BY_CODE_SQL,
               [C.A("vocabs", "STRING", ["CPT4", "ICD10PCS", "ICD9Proc", "HCPCS"]), C.S("rx", "STRING", rx)],
               "procedure source concepts")
    rows = []
    for key, r in P.PX.items():
        m = con.loc[con["concept_code"].astype(str).str.contains(r, regex=True, na=False)]
        rows += [{"set_key": key, "concept_id": int(c)} for c in m["concept_id"]]
    keys = pd.DataFrame(rows)
    if keys.empty:
        print("NOTE: no procedure concept resolved; topics 1 and 25 will report as not feasible.")
        C.save_state(pd.DataFrame(columns=["person_id", "set_key", "first_date", "last_date", "n_records"]), "px")
        return
    d = P.qn(P.DX_SQL.replace("condition_source_concept_id", "procedure_source_concept_id")
             .replace("condition_start_date", "procedure_date")
             .replace("`{CDR}.condition_occurrence`", "`{CDR}.procedure_occurrence`"),
             [C.A("ids", "INT64", keys["concept_id"].astype(int).unique().tolist()),
              C.A("keys", "STRUCT<concept_id INT64, set_key STRING>", keys.to_dict("records"))],
             "procedure dates", max_gib=MG)
    for c in ("first_date", "last_date"):
        d[c] = C.to_date(d[c])
    C.save_state(d, "px")
    C.show("5", "People with each procedure", d.groupby("set_key")["person_id"].nunique().rename("persons")
           .reset_index(), counts=["persons"])
C.part("4 procedures", p_px)


def p_drug():
    """Drug classes as ingredient trees: ingredients by name, then every descendant (M5)."""
    names = sorted({n.lower() for v in P.RX.values() for n in v})
    ing = P.qn(P.INGREDIENT_SQL, [C.A("names", "STRING", names)], "RxNorm ingredients by name")
    missing = sorted(set(names) - set(ing["concept_name"].astype(str).str.lower()))
    C.show("6", "Ingredient names not found in this CDR", pd.DataFrame({"ingredient": missing}), counts=[])
    desc = P.qn(P.DRUG_DESC_SQL, [C.A("ids", "INT64", ing["concept_id"].astype(int).tolist())],
                "drug descendants", max_gib=MG)
    lname = ing.assign(l=ing["concept_name"].astype(str).str.lower()).set_index("concept_id")["l"]
    desc["ingredient"] = desc["root_id"].map(lname)
    rows = []
    for key, members in P.RX.items():
        mem = {m.lower() for m in members}
        sub = desc.loc[desc["ingredient"].isin(mem), ["concept_id"]].drop_duplicates()
        rows += [{"set_key": key, "concept_id": int(c)} for c in sub["concept_id"]]
    keys = pd.DataFrame(rows).drop_duplicates()
    C.save_state(keys, "drug_concepts", internal=False)
    C.show("7", "Drug concepts reached per class", keys.groupby("set_key").size().rename("drug_concepts")
           .reset_index(), counts=[])
    d = P.qn(P.DRUG_SQL, [C.A("keys", "STRUCT<concept_id INT64, set_key STRING>", keys.to_dict("records"))],
             "drug exposure dates", max_gib=MG)
    for c in ("first_date", "last_date"):
        d[c] = C.to_date(d[c])
    C.save_state(d, "drug")
    C.show("8", "People with at least one exposure, by class", d.groupby("set_key")["person_id"].nunique()
           .rename("persons").reset_index(), counts=["persons"])
C.part("5 drugs", p_drug)


def p_labs():
    """Laboratory values for the lab-based topics, with implausible values dropped, not clipped."""
    res = []
    for key, spec in P.LABS.items():
        con = P.qn(P.CONCEPT_BY_CODE_SQL, [C.A("vocabs", "STRING", ["LOINC"]),
                                           C.S("rx", "STRING", "^(" + "|".join(spec["loinc"]).replace(".", r"\.") + ")$")],
                   f"{key} concepts")
        ok = con.loc[con["concept_name"].astype(str).str.contains(spec["name_rx"], case=False, regex=True)]
        if ok.empty:
            print(f"NOTE: no concept for lab {key}; topics needing it report as not feasible.")
            continue
        d = P.qn(P.LAB_SQL, [C.A("ids", "INT64", ok["concept_id"].astype(int).tolist()),
                             C.S("lo", "FLOAT64", float(spec["lo"])), C.S("hi", "FLOAT64", float(spec["hi"]))],
                 f"{key} values", max_gib=MG)
        d["d"] = C.to_date(d["d"])
        d.insert(1, "lab", key)
        res.append(d)
        C.show(f"9_{key}", f"{key}: tests and people", pd.DataFrame([{
            "lab": key, "n_tests": len(d), "persons": d["person_id"].nunique(),
            "p25_p50_p75": C.pctl(pd.to_numeric(d["v"], errors="coerce").dropna())}]),
            counts=["n_tests", "persons"])
    C.save_state(pd.concat(res, ignore_index=True) if res else
                 pd.DataFrame(columns=["person_id", "lab", "d", "v"]), "labs")
C.part("6 labs", p_labs)


def p_survey():
    """Survey answers for the roles P00 matched. Skips stay as their own level; invalidated responses are excluded
    in the SQL."""
    roles = C.load_state("survey_roles", internal=False, required=False)
    if roles is None or roles.empty:
        print("NOTE: P00 matched no survey question; the survey-based topics report as not feasible.")
        C.save_state(pd.DataFrame(columns=["person_id", "question_code", "answer_code", "answer", "first_date"]),
                     "survey")
        return
    d = P.qn(P.SURVEY_SQL, [C.A("qcodes", "STRING", sorted(roles["question_code"].astype(str).unique()))],
             "survey answers", max_gib=MG)
    d["first_date"] = C.to_date(d["first_date"])
    C.save_state(d, "survey")
    C.show("10", "People answering each question", d.groupby("question_code")["person_id"].nunique()
           .rename("persons").reset_index(), counts=["persons"])
C.part("7 survey", p_survey)


def p_visits():
    """EHR engagement: span, visit count, and visits in the year before enrolment (AL2, AL6)."""
    e = C.load_state("enroll")
    ref = e["primary_consent_date"].median()
    d = P.qn(P.with_src(P.VISIT_SQL, "visit_occurrence", "v"),
             [C.S("ref", "DATE", str(pd.Timestamp(ref).date())), C.S("ehr_rx", "STRING", EHR_RX)],
             "EHR visits", max_gib=MG)
    for c in ("first_visit", "last_visit"):
        d[c] = C.to_date(d[c])
    C.save_state(d, "visits")
    C.show("11", "EHR engagement", pd.DataFrame([{
        "persons_with_ehr_visit": d["person_id"].nunique(),
        "visits_p25_p50_p75": C.pctl(pd.to_numeric(d["n_visits"], errors="coerce").dropna()),
        "ehr_years_p25_p50_p75": C.pctl(((d["last_visit"] - d["first_visit"]).dt.days / 365.25).dropna())}]),
        counts=["persons_with_ehr_visit"],
        note=f"EHR rows are those whose src_id matches /{EHR_RX}/ (checked in P00).")
C.part("8 visits", p_visits)
C.end()
##### END P01 #####
