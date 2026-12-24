# F02 — covariates, diagnosis dates, drug dates, visits, enrollment and death for Fitbit participants.
# Run once after F01 in the same run folder. Saves participant-level state (_INTERNAL); shows masked summaries only.
import pandas as pd
import aou_core as C
import fitneuro as FN

C.CFG.update(project="FITNEURO", version="FITNEURO-F02-2026.12.24")
if not C.CFG["cdr"]:
    C.CFG["cdr"] = (C.resolve_resource("all_of_us_cdr") or "").strip()
MAX_GIB = 80
FB = "SELECT DISTINCT person_id FROM `{CDR}.activity_summary`"

C.begin("F02", "Covariates and outcome dates")
if not C.bq_preflight():
    raise SystemExit("fix BigQuery / CDR first")


def p1():
    """Demographics (person table, concept names)."""
    sql = f"""SELECT p.person_id, p.birth_datetime,
                     cs.concept_name AS sex_at_birth, cr.concept_name AS race, ce.concept_name AS ethnicity
              FROM `{{CDR}}.person` p
              LEFT JOIN `{{CDR}}.concept` cs ON cs.concept_id = p.sex_at_birth_concept_id
              LEFT JOIN `{{CDR}}.concept` cr ON cr.concept_id = p.race_concept_id
              LEFT JOIN `{{CDR}}.concept` ce ON ce.concept_id = p.ethnicity_concept_id
              WHERE p.person_id IN ({FB})"""
    d = FN.qn(sql, [], "demographics")
    d["birth_datetime"] = C.to_date(d["birth_datetime"])
    C.save_state(d, "demo")
    t = d["sex_at_birth"].fillna("missing").value_counts().rename_axis("sex_at_birth").reset_index(name="n")
    C.show("T1", "Sex at birth", t)


def p2():
    """All diagnosis dates (distinct person-date) for every list in fitneuro.DX (one scan)."""
    cases = " ".join(f"WHEN REGEXP_CONTAINS(c.concept_code, r'{rx}') THEN '{k}'" for k, rx in FN.DX.items())
    sql = f"""SELECT DISTINCT person_id, key, date FROM (
                SELECT co.person_id, co.condition_start_date AS date, CASE {cases} END AS key
                FROM `{{CDR}}.condition_occurrence` co
                JOIN `{{CDR}}.concept` c ON c.concept_id = co.condition_source_concept_id
                WHERE c.vocabulary_id IN ('ICD10CM', 'ICD9CM') AND co.person_id IN ({FB}))
              WHERE key IS NOT NULL"""
    d = FN.qn(sql, [], "dx dates", max_gib=MAX_GIB)
    d["date"] = C.to_date(d["date"])
    C.save_state(d, "dx")
    t = d.groupby("key")["person_id"].nunique().rename("n_persons").reset_index()
    C.show("T2", "Persons with >= 1 code, by list (any time)", t)


def p3():
    """Drug era start dates for the drug lists in fitneuro.RX (ingredient level)."""
    cases = " ".join(f"WHEN REGEXP_CONTAINS(LOWER(c.concept_name), r'{rx}') THEN '{k}'" for k, rx in FN.RX.items())
    sql = f"""SELECT DISTINCT person_id, key, date FROM (
                SELECT de.person_id, de.drug_era_start_date AS date, CASE {cases} END AS key
                FROM `{{CDR}}.drug_era` de JOIN `{{CDR}}.concept` c ON c.concept_id = de.drug_concept_id
                WHERE de.person_id IN ({FB}))
              WHERE key IS NOT NULL"""
    d = FN.qn(sql, [], "rx dates", max_gib=MAX_GIB)
    d["date"] = C.to_date(d["date"])
    C.save_state(d, "rx")
    C.show("T3", "Persons with >= 1 drug era, by list", d.groupby("key")["person_id"].nunique()
           .rename("n_persons").reset_index())


def p4():
    """Visits per person per year (EHR capture, AL2) and last EHR date (censoring)."""
    sql = f"""SELECT person_id, EXTRACT(YEAR FROM visit_start_date) AS year,
                     COUNT(DISTINCT visit_start_date) AS n_visit_days, MAX(visit_start_date) AS last_visit
              FROM `{{CDR}}.visit_occurrence` WHERE person_id IN ({FB}) GROUP BY person_id, year"""
    d = FN.qn(sql, [], "visits per year", max_gib=MAX_GIB)
    d["last_visit"] = C.to_date(d["last_visit"])
    C.save_state(d, "visits")


def p5():
    """Most recent BMI before or at any time (LOINC 39156-5); topic cells pick the value nearest the index."""
    sql = f"""SELECT m.person_id, m.measurement_date AS date, m.value_as_number AS bmi
              FROM `{{CDR}}.measurement` m JOIN `{{CDR}}.concept` c ON c.concept_id = m.measurement_concept_id
              WHERE c.vocabulary_id = 'LOINC' AND c.concept_code = '39156-5'
                AND m.value_as_number BETWEEN 12 AND 90 AND m.person_id IN ({FB})"""
    d = FN.qn(sql, [], "bmi", max_gib=MAX_GIB)
    d["date"] = C.to_date(d["date"])
    C.save_state(d, "bmi")


def p6():
    """Enrollment (primary consent) and primary death record."""
    e = FN.normalize(C.enrollment_dates().rename("enroll").reset_index())
    dd = FN.death_dates_earliest().rename("death").reset_index()
    C.save_state(e, "enroll"); C.save_state(dd, "death")


for name, fn in [("1 demographics", p1), ("2 diagnoses", p2), ("3 drugs", p3), ("4 visits", p4),
                 ("5 bmi", p5), ("6 enrollment and death", p6)]:
    C.part(name, fn)
C.end()
