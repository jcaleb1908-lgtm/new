# F00 — Fitbit x neurology feasibility (all five topics in one run)
# Purpose: masked counts that decide which topics go on. Summary Fitbit tables only (no intraday).
# Needs: aou_core.py from 8-AllOfUs/starter uploaded next to the notebook. Controlled Tier workspace.
# Output: tables/ALL_TABLES.txt in the run folder. Paste only those masked tables back to Claude.
import os
import pandas as pd
import aou_core as C
import fitneuro as FN

C.CFG.update(project="FITNEURO", version="FITNEURO-F00-2026.12.24")
# Workbench 2.0: set the CDR dataset (project.dataset) if WORKSPACE_CDR is empty (see WORKBENCH-2.0-GUIDE.md)
if not C.CFG["cdr"]:
    C.CFG["cdr"] = (C.resolve_resource("all_of_us_cdr") or "").strip()   # resource id may differ: check Resources tab

MIN_DAYS = 180        # valid Fitbit days before the outcome clock starts
WEAR_MIN = 600        # valid day = >= 10 h heart-rate minutes (sum of minute_in_zone)
MAX_GIB = 60          # refuse any query that would scan more than this
FITBIT_TABLES = ["activity_summary", "heart_rate_summary", "sleep_daily_summary", "sleep_level",
                 "steps_intraday", "heart_rate_minute_level", "device"]

# ICD-10-CM / ICD-9-CM source-code regexes (on concept_code). "tier2" = >= 2 distinct diagnosis dates.
OUTCOMES = {
    "migraine":  r"^(G43|346)",
    "parkinson": r"^(G20|332\.0)",
    "dementia":  r"^(F01|F02|F03|G30|G31\.0|G31\.83|290|294\.1|331\.0|331\.1|331\.82)",
    "mci":       r"^(G31\.84|331\.83)",
    "dpn":       r"^(E11\.4|E10\.4|E13\.4|250\.6|357\.2)",
    "stroke":    r"^(I63|I61|433\.[0-9]1|434\.[0-9]1)",
    "epilepsy":  r"^(G40|345)",
    "ms":        r"^(G35|340)",
}
T2D_RX = r"^(E11|250\.[0-9][02])"   # denominator for topic 4

S = {}

C.begin("F00", "Fitbit x neurology feasibility", create=True)
if not C.bq_preflight():
    raise SystemExit("fix BigQuery / CDR first")


def p1():
    """Which Fitbit tables and columns exist in this CDR (metadata only, no scan cost)."""
    cdr = C.CFG["cdr"]
    proj, ds = cdr.split(".", 1)
    sql = f"""SELECT table_name, column_name, data_type
              FROM `{proj}.{ds}.INFORMATION_SCHEMA.COLUMNS`
              WHERE table_name IN UNNEST(@t) ORDER BY table_name, ordinal_position"""
    d = FN.qn(sql, [C.A("t", "STRING", FITBIT_TABLES)], "fitbit schema")
    S["schema"] = d
    print(d.groupby("table_name")["column_name"].apply(lambda s: ", ".join(s)).to_string())


def p2():
    """Per person: first valid day, last valid day, number of valid days, date of the MIN_DAYS-th valid day."""
    sql = """
    WITH hr AS (SELECT person_id, date, SUM(minute_in_zone) AS wear
                FROM `{CDR}.heart_rate_summary` GROUP BY person_id, date),
    valid AS (SELECT a.person_id, a.date, a.steps
              FROM `{CDR}.activity_summary` a JOIN hr USING (person_id, date)
              WHERE hr.wear >= @wear),
    o AS (SELECT person_id, date, ROW_NUMBER() OVER (PARTITION BY person_id ORDER BY date) AS rn FROM valid)
    SELECT person_id, MIN(date) AS first_valid, MAX(date) AS last_valid, COUNT(*) AS n_valid,
           MAX(IF(rn = @k, date, NULL)) AS day_k
    FROM o GROUP BY person_id"""
    d = FN.qn(sql, [C.S("wear", "INT64", WEAR_MIN), C.S("k", "INT64", MIN_DAYS)], "fitbit valid days", max_gib=MAX_GIB)
    for c in ["first_valid", "last_valid", "day_k"]:
        d[c] = C.to_date(d[c])
    P = FN.qn("""SELECT person_id, birth_datetime FROM `{CDR}.person`
               WHERE person_id IN (SELECT DISTINCT person_id FROM `{CDR}.activity_summary`)""", [], "person birth")
    d = d.merge(P, on="person_id", how="left")
    d["age_k"] = FN.num(C.completed_age(d["birth_datetime"], d["day_k"].fillna(d["last_valid"])))
    S["fb"] = d
    span = (d["last_valid"] - d["first_valid"]).dt.days / 365.25
    out = pd.DataFrame([{
        "n_any_valid_day": len(d),
        "n_ge_k_valid_days": int(d["day_k"].notna().sum()),
        "n_ge_k_and_age50": int((d["day_k"].notna() & (d["age_k"] >= 50)).sum()),
        "span_years_p25_p50_p75": FN.pctl_safe(span),
    }])
    C.show("T1", f"Fitbit cohort (valid day = >= {WEAR_MIN} HR minutes; k = {MIN_DAYS})", out)


def p3():
    """First ICD diagnosis date per outcome among Fitbit participants (one scan of condition_occurrence)."""
    cases = " ".join([f"WHEN REGEXP_CONTAINS(c.concept_code, r'{rx}') THEN '{k}'" for k, rx in OUTCOMES.items()]
                     + [f"WHEN REGEXP_CONTAINS(c.concept_code, r'{T2D_RX}') THEN 't2d'"])
    sql = f"""
    SELECT person_id, outcome, MIN(condition_start_date) AS first_dx,
           COUNT(DISTINCT condition_start_date) AS n_dates
    FROM (
      SELECT co.person_id, co.condition_start_date, CASE {cases} END AS outcome
      FROM `{{CDR}}.condition_occurrence` co
      JOIN `{{CDR}}.concept` c ON c.concept_id = co.condition_source_concept_id
      WHERE c.vocabulary_id IN ('ICD10CM', 'ICD9CM')
        AND co.person_id IN (SELECT DISTINCT person_id FROM `{{CDR}}.activity_summary`))
    WHERE outcome IS NOT NULL
    GROUP BY person_id, outcome"""
    d = FN.qn(sql, [], "neuro outcomes first dx", max_gib=MAX_GIB)
    d["first_dx"] = C.to_date(d["first_dx"])
    S["dx"] = d


def p4():
    """Masked counts per outcome: prevalent, incident after first valid day, incident after k valid days."""
    fb, dx = S["fb"], S["dx"]
    # E11.4x rows are labelled "dpn" (first CASE match), so people with only E11.4x codes count as T2D too
    t2d = set(dx.loc[dx["outcome"].isin(["t2d", "dpn"]), "person_id"])
    rows = []
    for k in OUTCOMES:
        m = fb.merge(dx.loc[dx["outcome"].eq(k), ["person_id", "first_dx", "n_dates"]], on="person_id", how="left")
        has = m["first_dx"].notna()
        after_k = has & m["day_k"].notna() & (m["first_dx"] > m["day_k"])
        base = m if k != "dpn" else m.loc[m["person_id"].isin(t2d)]
        bk = base.index
        rows.append({
            "outcome": k,
            "n_denominator": len(base),
            "n_prevalent_before_fitbit": int((has & (m["first_dx"] <= m["first_valid"])).loc[bk].sum()),
            "n_incident_after_first_day": int((has & (m["first_dx"] > m["first_valid"])).loc[bk].sum()),
            "n_incident_after_k_days": int(after_k.loc[bk].sum()),
            "n_incident_after_k_2dates": int((after_k & (m["n_dates"] >= 2)).loc[bk].sum()),
            "n_incident_after_k_age50": int((after_k & (m["age_k"] >= 50)).loc[bk].sum()),
        })
    C.show("T2", "Outcome counts among Fitbit participants (dpn denominator = T2D)", pd.DataFrame(rows),
           note="incident = first ICD code after the date; 2dates = >= 2 distinct diagnosis dates")


def p5():
    """Sleep coverage: people with >= k main-sleep nights (needed for topics 1 and 3)."""
    cols = set(S["schema"].loc[S["schema"]["table_name"].eq("sleep_daily_summary"), "column_name"])
    if "is_main_sleep" not in cols:
        print("sleep_daily_summary has no is_main_sleep column; columns:", sorted(cols)); return
    datecol = "sleep_date" if "sleep_date" in cols else "date"
    sql = f"""SELECT COUNTIF(n >= @k) AS n_ge_k_nights, COUNT(*) AS n_any_night FROM (
              SELECT person_id, COUNT(DISTINCT {datecol}) AS n FROM `{{CDR}}.sleep_daily_summary`
              WHERE is_main_sleep GROUP BY person_id)"""
    d = FN.qn(sql, [C.S("k", "INT64", MIN_DAYS)], "sleep coverage", max_gib=MAX_GIB)
    C.show("T3", f"Sleep coverage (main sleep, k = {MIN_DAYS} nights)", d)


for name, fn in [("1 schema", p1), ("2 fitbit days", p2), ("3 outcomes", p3), ("4 counts", p4), ("5 sleep", p5)]:
    C.part(name, fn)
C.end()
