##### BEGIN P00 data probe and concept resolution #####
# Answers, in one cheap cell, the questions TOPICS.md could not: which tables this CDR holds (Exploring the Mind, the
# 2026 mental-health survey, CHEL, biospecimen, proteomics, RNA-seq), and which concepts the physical-measurement
# topics need. Saves the resolved concept tables (no participant-level data). Run this first: if the physical
# measurements do not resolve, nothing after it can run.
import pandas as pd

import aou_core as C
import pmcore as P

C.CFG.update(project="PM-TOPICS", version=P.VERSION, hide_max=20)
C.begin("P00", "data probe and concept resolution", create=RUN_CONTROL.get("new_run", True))
if not C.bq_preflight():
    raise SystemExit("STOPPED: BigQuery preflight failed (see the message above).")
if P.CDR_EXPECTED not in C.CFG["cdr"]:
    print(f"WARNING: CFG['cdr'] = {C.CFG['cdr']} does not contain {P.CDR_EXPECTED}. Confirm the workspace CDR.")


def p_tables():
    """Which tables exist. INFORMATION_SCHEMA scans no data, so this costs nothing."""
    t = P.qn(P.TABLES_SQL, [], "table list")
    t["table_name"] = t["table_name"].astype(str)
    names = sorted(t["table_name"])
    print(f"{len(names)} tables in {C.CFG['cdr']}")
    probes = {
        "cognitive (Exploring the Mind)": r"cognit|mind|nih_?tb|toolbox|reaction|flanker|dccs|picture_seq",
        "mental health / well-being survey": r"survey|ds_survey|emotional|well_?being|mental",
        "environment (CHEL / geospatial)": r"chel|hex|geo|environment|clad|zip",
        "biospecimen": r"biospec|specimen|sample",
        "proteomics": r"prote|olink|somascan",
        "RNA-seq": r"rna|expression|transcript",
        "wearables": r"fitbit|activity_summary|sleep_|steps|heart_rate|apple",
        "genomics helpers": r"vat|variant|ancestry|mt_?dna|lai",
    }
    rows = []
    for label, rx in probes.items():
        hit = [n for n in names if pd.Series([n]).str.contains(rx, case=False, regex=True).iloc[0]]
        rows.append({"modality": label, "tables_found": len(hit), "examples": ", ".join(hit[:6])})
    C.show("1", "Which modalities this CDR actually holds (table-name probe)", pd.DataFrame(rows), counts=[],
           note="A modality with 0 tables cannot be studied here whatever a topic file says; a name match still has "
                "to be opened before it is trusted.")
    C.save_state(pd.DataFrame({"table_name": names}), "tables", internal=False)
C.part("1 tables", p_tables)


def p_pm_concepts():
    """Resolve the enrolment measurements by LOINC code, then by name. Nothing is assumed (M1, M2)."""
    by_code = P.qn(P.CONCEPT_BY_CODE_SQL,
                   [C.A("vocabs", "STRING", ["LOINC"]),
                    C.S("rx", "STRING", "^(" + "|".join(
                        c for s in P.PM_ITEMS.values() for c in s["loinc"]).replace(".", r"\.") + ")$")],
                   "PM concepts by LOINC code")
    by_name = P.qn(P.MEASUREMENT_NAME_SQL, [C.S("rx", "STRING", P.PM_NAME_SEARCH)], "measurement concepts by name",
                   max_gib=RUN_CONTROL.get("max_gib", 60))
    res, problems = P.resolve_pm_concepts(by_code, by_name)
    C.save_state(res, "pm_concepts", internal=False)
    C.show("2", "Enrolment measurements resolved in this CDR (read every name)", res, counts=["persons"])
    C.show("3", "Measurements that did not resolve or whose name does not match (fix before P01)", problems, counts=[])
    if res.empty:
        raise SystemExit("STOPPED: no physical-measurement concept resolved. P01 cannot run.")
    miss = sorted(set(P.PM_ITEMS) - set(res["item"]))
    if miss:
        print("NOTE: no concept for:", ", ".join(miss), "- the topics that need them will report as not feasible.")
C.part("2 physical-measurement concepts", p_pm_concepts)


def p_pm_source():
    """Which src_id values carry those measurements: the programme's own measurements must be separable from EHR
    vitals, or 'measured at enrolment' is not what the variable means."""
    res = C.load_state("pm_concepts", internal=False)
    d = P.qn(P.with_src(P.MEASUREMENT_SRC_SQL, "measurement", "m"),
             [C.A("ids", "INT64", res["concept_id"].astype(int).unique().tolist())],
             "measurement src_id patterns", max_gib=RUN_CONTROL.get("max_gib", 60))
    C.show("4", "Where these measurements come from (src_id pattern, digits replaced by #)", d, counts=["persons"],
           note="Set PM_SRC_RX in the runner to the pattern that is the programme's own physical measurements.")
C.part("3 measurement source", p_pm_source)


def p_survey():
    """Every survey question and answer this CDR holds for race, Hispanic origin, income, education, insurance and the
    discrimination items, with its code: the crosswalk is filled from this, not from memory (M10)."""
    d = P.qn(P.SURVEY_INVENTORY_SQL, [C.S("rx", "STRING", P.SURVEY_SEARCH_RX)], "survey inventory",
             max_gib=RUN_CONTROL.get("max_gib", 60))
    C.save_state(d.drop(columns=["persons"]), "survey_inventory", internal=False)
    roles = {}
    for role, rx in P.SURVEY_ROLE_RX.items():
        q = d.loc[d["question"].astype(str).str.contains(rx, case=False, regex=True),
                  ["question_code", "question"]].drop_duplicates()
        roles[role] = q["question_code"].tolist()
        C.show(f"5_{role}", f"Questions matched to role '{role}'", q, counts=[])
    C.save_state(pd.DataFrame([{"role": k, "question_code": c} for k, v in roles.items() for c in v]),
                 "survey_roles", internal=False)
    empty = [k for k, v in roles.items() if not v]
    if empty:
        print("NOTE: no question matched:", ", ".join(empty), "- analyses needing them will report as not feasible.")
    C.show("6", "Answers available per question (read the levels before the crosswalk is used)",
           d.sort_values(["question_code", "answer_code"]), counts=["persons"], group_cols=["question_code"],
           max_rows=500)
C.part("4 survey inventory", p_survey)
C.end()
##### END P00 #####
