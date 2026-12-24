"""pmcore.py - shared definitions, SQL and model helpers for the enrolment physical-measurement topics.

Covers TOPICS.md numbers 30 (undiagnosed hypertension), 29 (normal-weight central obesity) and 27 (perceived
discrimination and uncontrolled hypertension or diabetes). One extraction serves all three.

Rules followed here (8-AllOfUs MISTAKES-REGISTER): no typed concept IDs (M1, M2) - every measurement, drug and survey
item is resolved inside the CDR by LOINC code, RxNorm ingredient name or question name, and printed for review;
decedents are kept (M8); non-response is a level (M9); race and ethnicity come from a printed crosswalk with Hispanic
origin separate (M10); a prevalent condition is codes or drugs, not codes alone; the outcome here is common, so the
model is a modified Poisson prevalence ratio, not an odds ratio (M20); every model's whole coefficient sheet is read
(M12) and a feasibility gate runs before fitting (M13); every table leaves through aou_core.show (M33).

Upload next to aou_core.py. Nothing here queries anything by itself.
"""
import re

import numpy as np
import pandas as pd

import aou_core as C

CDR_EXPECTED = "C2025Q4R6"          # v9 Controlled Tier; data through 2025-01-01
CDR_CUTOFF = "2025-01-01"
VERSION = "PM-TOPICS-2026.12.24-v0.1"

# --------------------------------------------------------------------------------------------------------
# WHAT TO RESOLVE INSIDE THE CDR (names and source codes only)
# --------------------------------------------------------------------------------------------------------
# Enrolment physical measurements. LOINC code first, then a name regex the resolved concept's name must match.
PM_ITEMS = {
    "sbp":    dict(loinc=["8480-6"], name_rx=r"systolic",            unit_rx=r"mm\[?Hg|millimeter of mercury", lo=60,  hi=260),
    "dbp":    dict(loinc=["8462-4"], name_rx=r"diastolic",           unit_rx=r"mm\[?Hg|millimeter of mercury", lo=30,  hi=160),
    "height": dict(loinc=["8302-2"], name_rx=r"body height|height",  unit_rx=r"cm|centimeter",                 lo=120, hi=220),
    "weight": dict(loinc=["29463-7", "3141-9"], name_rx=r"body weight|weight", unit_rx=r"kg|kilogram",         lo=25,  hi=300),
    "bmi":    dict(loinc=["39156-5"], name_rx=r"body mass index",    unit_rx=r"kg/m2|kilogram per square meter", lo=10, hi=80),
    "waist":  dict(loinc=["8280-0", "56086-2"], name_rx=r"waist",    unit_rx=r"cm|centimeter",                 lo=40,  hi=200),
    "hip":    dict(loinc=["8281-8", "62409-8"], name_rx=r"hip",      unit_rx=r"cm|centimeter",                 lo=50,  hi=220),
}
# Names to search when a LOINC code is not in this CDR (the probe prints what it finds; nothing is assumed).
PM_NAME_SEARCH = r"(systolic|diastolic|body height|body weight|body mass index|waist circumference|hip circumference)"

# Diagnosis source-code families (ICD-10-CM and ICD-9-CM), matched on concept.concept_code. One SQL pass resolves
# every family here, so adding a candidate topic costs no extra query. Each list still has to be checked against a
# published definition before results are reported.
DX = {
    # shared cardiometabolic
    "htn":        r"^(I1[0-6]|40[1-5])",
    "dm":         r"^(E08|E09|E10|E11|E13|250)",
    "dm_t1":      r"^(E10|250\.[0-9][13])",
    "ckd":        r"^(N18|585)",
    "cvd":        r"^(I2[0-5]|I6[0-4]|I50|41[0-4]|43[0-4]|428)",
    "esrd":       r"^(N18\.6|585\.6)",
    "pregnancy":  r"^(O0[0-9]|O1[0-9]|O2[0-9]|O3[0-9]|O4[0-9]|O[6-7][0-9]|O8[0-9]|O9[0-9]|63[0-9]|64[0-9]|65[0-9]|66[0-9]|67[0-9]|V22|Z34)",
    "obesity":    r"^(E66|278\.0)",
    # candidate topics (TOPICS.md numbers in the comment)
    "psoriasis":  r"^(L40|696\.[01])",                      # 11
    "hs":         r"^(L73\.2|705\.83)",                    # 11
    "migraine":   r"^(G43|346)",                             # 11
    "neuropathy": r"^(G6[02]|356|357)",                       # 11, 12
    "zoster":     r"^(B02|053)",                             # 10
    "phn":        r"^(B02\.2|G53\.0|053\.1)",              # 10
    "ibd":        r"^(K5[01]|555|556)",                      # 25
    "gi_symptom": r"^(R10|R19\.7|K92\.1|789\.0|787\.91|578)",  # 25
    "ms":         r"^(G35|340)",                             # 5, 34 (G36-G37 are not in the set)
    "gallstone":  r"^(K80|574)",                             # 1
    "biliary_complication": r"^(K80\.[0134]|K81|K83\.0|K85|574\.[0136]|575\.0|576\.1|577\.0)",   # 1: acute cholecystitis, cholangitis, gallstone pancreatitis
    "fnd":        r"^(F44\.[4-7]|300\.1[13])",              # 3
    "stroke":     r"^(I6[0-4]|43[0-4])",                     # 4, 21
    "liver_dx":   r"^(K7[0-6]|571|572\.[2-8])",              # 9
    "cirrhosis":  r"^(K70\.3|K74|571\.2|571\.5)",           # 9
    "depression": r"^(F3[23]|296\.[23]|311)",                # 28
    "anxiety":    r"^(F41|300\.0)",                          # 28
    "hf":         r"^(I50|428)",                              # 26
    # 34: the spec's sets. Parkinson's keeps the October 2023 ICD-10-CM subtypes (G20.A1-G20.B2) and excludes
    # unspecified parkinsonism G20.C and secondary G21; lupus excludes drug-induced M32.0 and cutaneous L93.
    "parkinson":  r"^(G20(\.(A1|A2|B1|B2))?$|G20$|332\.0)",      # 34
    "sle":        r"^(M32\.1|M32\.8|M32\.9|710\.0)",            # 34
    "alzheimer":  r"^(G30|331\.0)",                           # 34
    "pancreatic_ca": r"^(C25|157)",                           # 34
    "dementia":   r"^(F0[123]|G31\.0|290|294\.1)",            # 34
}
# Procedure source codes (CPT-4, ICD-10-PCS, ICD-9 procedures).
PX = {
    "cholecystectomy": r"\b(4731[0-9]|4756[0-9]|5177[0-9]|0FT4|0FB4)",        # 1
    "colonoscopy": r"\b(4523[0-9]|4537[0-9]|4538[0-9]|G0105|G0121)",          # 25
    # 2: a narrow set of common elective operations, used only as an index date. Not a complete surgical list.
    "elective_surgery": r"\b(4731[0-9]|4756[0-9]|2744[0-9]|2745[0-9]|2713[0-9]|2713[0-9]|4934[0-9]|5807[0-9]"
                        r"|6414[0-9]|2744[0-9]|2792[0-9]|0SRC|0SRD|0RRJ|0FT4)",
}

# RxNorm ingredient names. Resolved by name, then all descendants (M5: read the routes the probe prints).
RX = {
    "biologic_derm": [          # 11: TNF / IL-17 / IL-23 agents
        "adalimumab", "etanercept", "infliximab", "certolizumab", "golimumab", "ustekinumab", "secukinumab",
        "ixekizumab", "brodalumab", "guselkumab", "risankizumab", "tildrakizumab", "bimekizumab",
    ],
    "nonbiologic_derm": ["methotrexate", "acitretin", "cyclosporine", "apremilast", "deucravacitinib"],
    "statin": ["atorvastatin", "simvastatin", "rosuvastatin", "pravastatin", "lovastatin", "fluvastatin",
               "pitavastatin"],                                                     # 7
    "glp1": ["semaglutide", "liraglutide", "dulaglutide", "exenatide", "lixisenatide", "tirzepatide"],   # 8, 21
    "sglt2": ["empagliflozin", "dapagliflozin", "canagliflozin", "ertugliflozin"],  # 21, 26
    "dpp4": ["sitagliptin", "saxagliptin", "linagliptin", "alogliptin"],            # 26
    "zoster_antiviral": ["valacyclovir", "acyclovir", "famciclovir"],               # 10
    "neuropathic_pain": ["gabapentin", "pregabalin", "duloxetine", "amitriptyline", "nortriptyline"],    # 10, 12
    "opioid": [                 # 2: ingredients only. Dose and days supply are not usable in this CDR
        "oxycodone", "hydrocodone", "morphine", "hydromorphone", "oxymorphone", "codeine", "tramadol",
        "tapentadol", "fentanyl", "methadone", "buprenorphine",
    ],
    "antihypertensive": [
        "lisinopril", "enalapril", "ramipril", "benazepril", "captopril", "quinapril", "fosinopril", "perindopril",
        "losartan", "valsartan", "irbesartan", "olmesartan", "candesartan", "telmisartan", "azilsartan",
        "amlodipine", "nifedipine", "felodipine", "diltiazem", "verapamil", "nicardipine", "isradipine",
        "hydrochlorothiazide", "chlorthalidone", "indapamide", "metolazone",
        "spironolactone", "eplerenone", "amiloride", "triamterene",
        "furosemide", "torsemide", "bumetanide",
        "metoprolol", "atenolol", "carvedilol", "bisoprolol", "nebivolol", "propranolol", "labetalol", "nadolol",
        "clonidine", "hydralazine", "minoxidil", "doxazosin", "terazosin", "prazosin", "guanfacine", "methyldopa",
        "aliskiren", "sacubitril",
    ],
    "antidiabetic": [
        "metformin", "glipizide", "glyburide", "glimepiride", "gliclazide", "repaglinide", "nateglinide",
        "sitagliptin", "saxagliptin", "linagliptin", "alogliptin",
        "empagliflozin", "dapagliflozin", "canagliflozin", "ertugliflozin",
        "semaglutide", "liraglutide", "dulaglutide", "exenatide", "lixisenatide", "tirzepatide",
        "pioglitazone", "rosiglitazone", "acarbose", "miglitol",
        "insulin", "insulin glargine", "insulin lispro", "insulin aspart", "insulin detemir", "insulin degludec",
        "insulin human", "pramlintide",
    ],
}
# Laboratory measurements (LOINC), pulled as values with a plausible range.
LABS = {
    "hba1c":    dict(loinc=["4548-4", "17856-6", "4549-2", "71875-9"], name_rx=r"hemoglobin a1c|hba1c|glycated",
                     lo=3.0, hi=20.0),
    "ast":      dict(loinc=["1920-8", "30239-8"], name_rx=r"aspartate aminotransferase", lo=5.0, hi=2000.0),
    "alt":      dict(loinc=["1742-6", "1743-4", "1744-2"], name_rx=r"alanine aminotransferase", lo=5.0, hi=2000.0),
    "platelet": dict(loinc=["777-3", "26515-7"], name_rx=r"platelet", lo=10.0, hi=1000.0),
    "ldl":      dict(loinc=["13457-7", "18262-6"], name_rx=r"(ldl|low density lipoprotein)", lo=10.0, hi=400.0),
}
FIB4_HIGH = 2.67        # advanced-fibrosis threshold used for topic 9's diagnostic-gap count
FIB4_LOW = 1.30
# Survey questions, found by the text of the question. The probe prints every question and answer it matches, with
# its code, so the crosswalk below can be filled from this CDR rather than assumed.
SURVEY_SEARCH_RX = (r"(race|ethnic|hispanic|latino|spanish|income|education|insurance|health care coverage|"
                    r"respect|discriminat|courtes|insult|threaten|poorer service|not listen|afraid)")
SURVEY_ROLE_RX = {                      # role: regex matched against the question text
    "race":        r"which categories describe you|what race|racial",
    "ethnicity":   r"hispanic|latino|spanish",
    "income":      r"annual income|household income",
    "education":   r"highest grade|school.*completed|education",
    "insurance":   r"insurance|health care coverage",
    "discrim_hc":  r"(health care|doctor|clinic|medical).*(respect|courtes|listen|poorer service|insult)|"
                   r"(respect|courtes|listen|poorer service|insult).*(health care|doctor|clinic|medical)",
    "discrim_day": r"(treated with less (courtesy|respect)|poorer service|not smart|afraid of you|insult)",
}
SKIP_CODES = {"903096"}                 # PMI_SKIP: shown but skipped (kept as its own level, never an answer)

# WHO cut-offs for central obesity, used for topic 29 (stated here so the config is the single source of truth).
WHR_CUT = {"Male": 0.90, "Female": 0.85}
NORMAL_BMI = (18.5, 25.0)               # [lo, hi)
HTN_BP = (140, 90)                      # Stage 2 by the older threshold; 130/80 is the sensitivity (ACC/AHA 2017)
HTN_BP_SENS = (130, 80)
UNCONTROLLED_A1C = 8.0

# --------------------------------------------------------------------------------------------------------
# SQL
# --------------------------------------------------------------------------------------------------------
CONCEPT_BY_CODE_SQL = """
SELECT concept_id, concept_name, vocabulary_id, concept_code, domain_id, standard_concept
FROM `{CDR}.concept`
WHERE vocabulary_id IN UNNEST(@vocabs) AND REGEXP_CONTAINS(concept_code, @rx)
"""

MEASUREMENT_NAME_SQL = """
SELECT m.measurement_concept_id AS concept_id, c.concept_name, c.vocabulary_id, c.concept_code,
       COUNT(DISTINCT m.person_id) AS persons, COUNT(*) AS n_rows
FROM `{CDR}.measurement` m
JOIN `{CDR}.concept` c ON c.concept_id = m.measurement_concept_id
WHERE REGEXP_CONTAINS(LOWER(c.concept_name), @rx)
GROUP BY 1, 2, 3, 4
ORDER BY persons DESC
"""

# Where src_id lives. In this CDR (v9) the OMOP clinical tables do NOT carry src_id: it sits in the matching
# _ext table, and a query that writes m.src_id fails outright with "Name src_id not found inside m". So the column
# is resolved from INFORMATION_SCHEMA, which scans nothing, instead of being assumed (M1, M2).
SRC_COLUMNS_SQL = """
SELECT table_name, column_name
FROM `{CDR}`.INFORMATION_SCHEMA.COLUMNS
WHERE table_name IN UNNEST(@tables) AND column_name IN UNNEST(@cols)
"""

MEASUREMENT_SRC_SQL = """
SELECT REGEXP_REPLACE(COALESCE({SRC_EXPR}, 'none'), r'[0-9]+', '#') AS src_pattern,
       COUNT(DISTINCT m.person_id) AS persons, COUNT(*) AS n_rows
FROM `{CDR}.measurement` m
{SRC_JOIN}
WHERE m.measurement_concept_id IN UNNEST(@ids)
GROUP BY 1 ORDER BY n_rows DESC
"""

# Per-person enrolment physical measurements: the earliest programme measurement date, and the mean of the readings
# taken that day (blood pressure is recorded three times). Aggregated in SQL so no row-level data is pulled.
PM_SQL = """
WITH pm AS (
  SELECT m.person_id, m.measurement_concept_id AS cid, m.measurement_date AS d,
         CAST(m.value_as_number AS FLOAT64) AS v, LOWER(COALESCE(cu.concept_name, '')) AS unit
  FROM `{CDR}.measurement` m
  LEFT JOIN `{CDR}.concept` cu ON cu.concept_id = m.unit_concept_id
  {SRC_JOIN}
  WHERE m.measurement_concept_id IN UNNEST(@ids)
    AND REGEXP_CONTAINS(COALESCE({SRC_EXPR}, ''), @pm_src_rx)
    AND m.value_as_number IS NOT NULL
),
first_day AS (SELECT person_id, MIN(d) AS pm_date FROM pm GROUP BY person_id)
SELECT p.person_id, f.pm_date, p.cid, p.unit,
       AVG(p.v) AS value_mean, COUNT(*) AS n_readings
FROM pm p JOIN first_day f ON f.person_id = p.person_id AND f.pm_date = p.d
GROUP BY 1, 2, 3, 4
"""

# Earliest and latest date per person per diagnosis key, from the four tables a source code can land in.
DX_SQL = """
WITH ev AS (
  SELECT person_id, condition_source_concept_id AS cid, condition_start_date AS d
  FROM `{CDR}.condition_occurrence` WHERE condition_source_concept_id IN UNNEST(@ids)
  UNION ALL
  SELECT person_id, observation_source_concept_id, observation_date
  FROM `{CDR}.observation` WHERE observation_source_concept_id IN UNNEST(@ids)
  UNION ALL
  SELECT person_id, procedure_source_concept_id, procedure_date
  FROM `{CDR}.procedure_occurrence` WHERE procedure_source_concept_id IN UNNEST(@ids)
)
SELECT ev.person_id, k.set_key, MIN(ev.d) AS first_date, MAX(ev.d) AS last_date, COUNT(*) AS n_records
FROM ev JOIN UNNEST(@keys) k ON k.concept_id = ev.cid
GROUP BY 1, 2
"""

INGREDIENT_SQL = """
SELECT concept_id, concept_name
FROM `{CDR}.concept`
WHERE vocabulary_id = 'RxNorm' AND concept_class_id = 'Ingredient' AND standard_concept = 'S'
  AND LOWER(concept_name) IN UNNEST(@names)
"""

DRUG_DESC_SQL = """
SELECT ca.ancestor_concept_id AS root_id, c.concept_id, c.concept_name, c.concept_class_id
FROM `{CDR}.concept_ancestor` ca
JOIN `{CDR}.concept` c ON c.concept_id = ca.descendant_concept_id
WHERE ca.ancestor_concept_id IN UNNEST(@ids) AND c.domain_id = 'Drug'
"""

DRUG_SQL = """
SELECT d.person_id, k.set_key, MIN(d.drug_exposure_start_date) AS first_date,
       MAX(d.drug_exposure_start_date) AS last_date, COUNT(*) AS n_records
FROM `{CDR}.drug_exposure` d
JOIN UNNEST(@keys) k ON k.concept_id = d.drug_concept_id
GROUP BY 1, 2
"""

LAB_SQL = """
SELECT m.person_id, m.measurement_date AS d, CAST(m.value_as_number AS FLOAT64) AS v
FROM `{CDR}.measurement` m
WHERE m.measurement_concept_id IN UNNEST(@ids)
  AND m.value_as_number BETWEEN @lo AND @hi
"""

SURVEY_INVENTORY_SQL = """
SELECT q.concept_code AS question_code, q.concept_name AS question,
       a.concept_code AS answer_code, a.concept_name AS answer,
       COUNT(DISTINCT o.person_id) AS persons
FROM `{CDR}.observation` o
JOIN `{CDR}.concept` q ON q.concept_id = o.observation_source_concept_id
LEFT JOIN `{CDR}.concept` a ON a.concept_id = o.value_source_concept_id
WHERE q.vocabulary_id = 'PPI' AND REGEXP_CONTAINS(LOWER(q.concept_name), @rx)
GROUP BY 1, 2, 3, 4
"""

SURVEY_SQL = """
SELECT o.person_id, q.concept_code AS question_code, a.concept_code AS answer_code,
       a.concept_name AS answer, MIN(o.observation_date) AS first_date
FROM `{CDR}.observation` o
JOIN `{CDR}.concept` q ON q.concept_id = o.observation_source_concept_id
LEFT JOIN `{CDR}.concept` a ON a.concept_id = o.value_source_concept_id
WHERE q.concept_code IN UNNEST(@qcodes)
  AND COALESCE(o.value_source_concept_id, 0) != 2000000010      -- invalidated responses (AoUDRC_ResponseRemoval)
GROUP BY 1, 2, 3, 4
"""

PERSON_SQL = """
SELECT p.person_id, p.birth_datetime,
       cg.concept_name AS gender, cr.concept_name AS race_omop, ce.concept_name AS ethnicity_omop
FROM `{CDR}.person` p
LEFT JOIN `{CDR}.concept` cg ON cg.concept_id = p.gender_concept_id
LEFT JOIN `{CDR}.concept` cr ON cr.concept_id = p.race_concept_id
LEFT JOIN `{CDR}.concept` ce ON ce.concept_id = p.ethnicity_concept_id
"""

VISIT_SQL = """
SELECT v.person_id,
       MIN(v.visit_start_date) AS first_visit, MAX(v.visit_start_date) AS last_visit,
       COUNT(*) AS n_visits,
       COUNTIF(v.visit_start_date BETWEEN DATE_SUB(@ref, INTERVAL 365 DAY) AND @ref) AS n_visits_ref_year
FROM `{CDR}.visit_occurrence` v
{SRC_JOIN}
WHERE REGEXP_CONTAINS(COALESCE({SRC_EXPR}, ''), @ehr_rx)
GROUP BY 1
"""

# Existence probe for the modalities TOPICS.md could not confirm. INFORMATION_SCHEMA scans no data.
# Per-record dates for one concept set, restricted to a person list. Used only by the cells that need a window
# relative to each person's own index date; the main extraction aggregates to one row per person per key and cannot
# answer those. Each use is a separate, small query: keep the person list short.
EVENTS_SQL = """
SELECT person_id, d AS event_date FROM (
  SELECT person_id, drug_exposure_start_date AS d, drug_concept_id AS cid
  FROM `{CDR}.drug_exposure`
  UNION ALL
  SELECT person_id, visit_start_date, 0 FROM `{CDR}.visit_occurrence` WHERE @include_visits
)
WHERE person_id IN UNNEST(@people) AND (cid IN UNNEST(@ids) OR (@include_visits AND cid = 0))
"""

TABLES_SQL = """
SELECT table_name, ddl
FROM `{CDR}.INFORMATION_SCHEMA.TABLES`
"""


# --------------------------------------------------------------------------------------------------------
# HELPERS
# --------------------------------------------------------------------------------------------------------
SRC_CACHE = {}


def resolve_src(table, alias):
    """Where src_id lives for `table` in THIS CDR, and the SQL to reach it.

    v9 keeps src_id in the matching _ext table, not on the clinical table, and an earlier version of this code
    assumed otherwise and failed with "Name src_id not found inside m". So this asks INFORMATION_SCHEMA, which
    scans no data and costs nothing, and the answer is cached for the session.

    Returns (join_sql, src_expr). When no src_id can be found anywhere, src_expr is a NULL literal and the caller
    is told: a filter on src_id then matches nothing, which is a visible failure rather than a silent one."""
    key = str(table)
    if key in SRC_CACHE:
        join, expr = SRC_CACHE[key]
        return join.replace("{A}", alias), expr.replace("{A}", alias)
    ext = f"{table}_ext"
    id_col = f"{table}_id"
    found = qn(SRC_COLUMNS_SQL,
               [C.A("tables", "STRING", [table, ext]), C.A("cols", "STRING", ["src_id", id_col])],
               f"where src_id lives for {table}")
    have = set(zip(found["table_name"].astype(str), found["column_name"].astype(str))) if len(found) else set()
    if (table, "src_id") in have:
        out = ("", "{A}.src_id")
    elif (ext, "src_id") in have and (ext, id_col) in have and (table, id_col) in have:
        out = (f"LEFT JOIN `{{CDR}}.{ext}` src_x ON src_x.{id_col} = {{A}}.{id_col}", "src_x.src_id")
    elif (ext, "src_id") in have and (ext, id_col) in have:
        # The clinical table's own id column was not listed; OMOP always has it, so join on it anyway and let a
        # failure here be loud rather than silently dropping the filter.
        out = (f"LEFT JOIN `{{CDR}}.{ext}` src_x ON src_x.{id_col} = {{A}}.{id_col}", "src_x.src_id")
    else:
        print(f"NOTE: no src_id found for {table} or {ext} in this CDR. A filter on it would match nothing, so "
              f"it is left out and the rows are not restricted by source.")
        out = ("", "CAST(NULL AS STRING)")
    SRC_CACHE[key] = out
    return out[0].replace("{A}", alias), out[1].replace("{A}", alias)


def with_src(sql, table, alias):
    """Fill a template's {SRC_JOIN} and {SRC_EXPR} for one table."""
    join, expr = resolve_src(table, alias)
    return sql.replace("{SRC_JOIN}", join).replace("{SRC_EXPR}", expr)


def qn(sql, prms=(), label="query", max_gib=None):
    """aou_core.q with BigQuery nullable Int64/boolean columns normalised (RUTI C2)."""
    d = C.q(sql, prms, label, max_gib=max_gib)
    for c in d.columns:
        if str(d[c].dtype) in ("Int64", "Int32", "boolean", "Float64"):
            d[c] = d[c].astype("float64") if "oat" in str(d[c].dtype) else d[c].astype("object")
            if str(d[c].dtype) == "object":
                d[c] = pd.to_numeric(d[c], errors="ignore")
    return d


def all_code_regex(keys=None):
    """One regex for every diagnosis family, for the single concept-by-code query."""
    ks = list(DX) if keys is None else keys
    return "(" + "|".join(DX[k] for k in ks) + ")"


def assign_dx_keys(con):
    """Label each resolved source concept with every DX key whose regex it matches (a code can serve two keys)."""
    rows = []
    for key, rx in DX.items():
        m = con.loc[con["concept_code"].astype(str).str.contains(rx, regex=True, na=False)]
        for cid, name, code in zip(m["concept_id"], m["concept_name"], m["concept_code"]):
            rows.append({"set_key": key, "concept_id": int(cid), "concept_name": name, "concept_code": code})
    return pd.DataFrame(rows)


def struct_keys(df):
    """[{'concept_id': .., 'set_key': ..}] for a BigQuery ARRAY<STRUCT> parameter, as a two-array substitute."""
    return df[["concept_id", "set_key"]].drop_duplicates()


def resolve_pm_concepts(by_code, by_name):
    """Match PM_ITEMS to concepts in this CDR: LOINC code first, then the name regex over measurement concepts.
    Returns (table, problems) - nothing is guessed, and an item with no concept is reported, not filled in."""
    out, problems = [], []
    seen_names = by_name.copy()
    seen_names["lname"] = seen_names["concept_name"].astype(str).str.lower()
    for item, spec in PM_ITEMS.items():
        hit = by_code.loc[by_code["concept_code"].isin(spec["loinc"])]
        route = "loinc"
        if hit.empty:
            hit = seen_names.loc[seen_names["lname"].str.contains(spec["name_rx"], regex=True, na=False)]
            route = "name"
        if hit.empty:
            problems.append({"item": item, "problem": "no concept found by LOINC code or name"})
            continue
        for _, r in hit.iterrows():
            ok = bool(re.search(spec["name_rx"], str(r["concept_name"]), re.I))
            out.append({"item": item, "concept_id": int(r["concept_id"]), "concept_name": r["concept_name"],
                        "concept_code": r.get("concept_code"), "route": route, "name_ok": ok,
                        "persons": r.get("persons", np.nan)})
            if not ok:
                problems.append({"item": item, "problem": f"name does not match /{spec['name_rx']}/: {r['concept_name']}"})
    return pd.DataFrame(out), pd.DataFrame(problems)


def pm_wide(pm, concepts):
    """Per-person wide frame of the enrolment measurements, with out-of-range values dropped (not clipped)."""
    m = pm.merge(concepts[["concept_id", "item"]].drop_duplicates(), left_on="cid", right_on="concept_id", how="inner")
    keep = []
    for item, spec in PM_ITEMS.items():
        s = m.loc[m["item"].eq(item)].copy()
        if s.empty:
            continue
        s["value_mean"] = pd.to_numeric(s["value_mean"], errors="coerce")
        s = s.loc[s["value_mean"].between(spec["lo"], spec["hi"])]
        keep.append(s)
    if not keep:
        return pd.DataFrame(columns=["person_id", "pm_date"])
    m = pd.concat(keep, ignore_index=True)
    w = m.pivot_table(index=["person_id", "pm_date"], columns="item", values="value_mean", aggfunc="mean").reset_index()
    w.columns.name = None
    n = m.pivot_table(index=["person_id", "pm_date"], columns="item", values="n_readings", aggfunc="sum").reset_index()
    n.columns.name = None
    n = n.rename(columns={c: f"n_{c}" for c in n.columns if c not in ("person_id", "pm_date")})
    return w.merge(n, on=["person_id", "pm_date"], how="left")


def crosswalk(survey, role_codes):
    """Per-person answer for each survey role, as a printed-crosswalk level. A skip or no answer is its own level,
    never a deletion (M9). When a person has several answers to one question, the earliest is kept and the count of
    people with more than one is returned, so the choice is visible."""
    out, multi = {}, {}
    for role, codes in role_codes.items():
        s = survey.loc[survey["question_code"].isin(codes)].copy()
        if s.empty:
            out[role] = pd.Series(dtype=object)
            multi[role] = 0
            continue
        s = s.sort_values(["person_id", "first_date"])
        multi[role] = int(s.groupby("person_id")["answer_code"].nunique().gt(1).sum())
        first = s.groupby("person_id").first()
        lvl = first["answer"].astype(str)
        lvl = lvl.where(~first["answer_code"].astype(str).isin(SKIP_CODES), "Skipped")
        out[role] = lvl
    return out, multi


def race_ethnicity(person, cw):
    """Race and Hispanic origin as separate variables, from the survey crosswalk where it exists and the OMOP columns
    otherwise. No substring matching (M10); 'Not reported' is a level."""
    d = person[["person_id"]].copy().reset_index(drop=True)
    pr = person.set_index("person_id")
    for col, role, omop in (("race", "race", "race_omop"), ("hispanic", "ethnicity", "ethnicity_omop")):
        survey_level = d["person_id"].map(cw.get(role, pd.Series(dtype=object))).astype(object)
        omop_level = pd.Series(np.asarray(pr[omop].reindex(d["person_id"]).values, dtype=object), index=d.index)
        d[col] = survey_level.where(survey_level.notna(), omop_level).fillna("Not reported").astype(str)
    d["race_source"] = np.where(d["person_id"].isin(cw.get("race", pd.Series(dtype=object)).index), "survey", "omop")
    return d


def age_at(birth_values, when, index=None):
    """Completed years at `when`, returned on `index`. Both sides are built as aligned Series first, because
    aou_core.completed_age compares month and day element by element and a scalar or a bare array breaks it."""
    b = pd.Series(pd.to_datetime(pd.Series(np.asarray(birth_values)).values, errors="coerce"))
    n = len(b)
    w = pd.Series(pd.to_datetime(pd.Series(np.asarray(when)).values, errors="coerce")) if np.ndim(when) else \
        pd.Series([pd.Timestamp(when)] * n)
    age = pd.to_numeric(C.completed_age(b, w), errors="coerce").astype(float)
    return pd.Series(age.values, index=(index if index is not None else range(n)))


def feasibility_gate(d, y, x, n_params, min_exposed=21, min_per_param=5):
    """M13: too few exposed people, or too few outcomes per parameter, is 'not feasible', never a fitted number."""
    n_exp = int(pd.to_numeric(d[x], errors="coerce").fillna(0).gt(0).sum()) if x in d else 0
    n_out = int(pd.to_numeric(d[y], errors="coerce").fillna(0).gt(0).sum())
    if n_exp < min_exposed:
        return f"not_feasible:exposed<{min_exposed}"
    if n_out < min_per_param * max(n_params, 1):
        return f"not_feasible:outcomes_per_parameter<{min_per_param}"
    return "ok"


def fit_poisson_pr(d, y, x, covs=(), cat_ref=None, numeric=(), cluster=None):
    """Modified Poisson: log-link Poisson with robust (or cluster-robust) variance, which gives a prevalence ratio
    for a common binary outcome (M20, RUTI A3). Returns the exposure row, the whole coefficient sheet and a status.
    A diverged term anywhere in the model makes the fit not estimable (M12)."""
    import statsmodels.api as sm

    X, _terms = C.design(d, list(covs) + [x], cat_ref=cat_ref, numeric=list(numeric))
    yv = pd.to_numeric(d[y], errors="coerce").fillna(0).astype(float)
    ok = X.notna().all(axis=1) & yv.notna()
    X, yv = X.loc[ok], yv.loc[ok]
    keep = [c for c in X.columns if X[c].nunique() > 1]
    dropped = [c for c in X.columns if c not in keep]
    X = sm.add_constant(X[keep], has_constant="add")
    status = feasibility_gate(d.loc[ok], y, x if x in d.columns else keep[0], n_params=X.shape[1])
    if status != "ok":
        return {"PR": np.nan, "lo": np.nan, "hi": np.nan, "p": np.nan, "n": int(len(X)),
                "events": int(yv.sum()), "status": status, "dropped_constant": dropped}, pd.DataFrame()
    try:
        mod = sm.GLM(yv, X, family=sm.families.Poisson())
        if cluster is not None:
            g = pd.Series(cluster).loc[ok].astype("category").cat.codes
            res = mod.fit(cov_type="cluster", cov_kwds={"groups": g})
        else:
            res = mod.fit(cov_type="HC0")
    except Exception as exc:
        return {"PR": np.nan, "lo": np.nan, "hi": np.nan, "p": np.nan, "n": int(len(X)),
                "events": int(yv.sum()), "status": f"failed:{type(exc).__name__}", "dropped_constant": dropped}, pd.DataFrame()
    sheet = pd.DataFrame({"term": res.params.index, "beta": res.params.values, "se": res.bse.values,
                          "PR": np.exp(res.params.values), "p": res.pvalues.values})
    sheet["lo"] = np.exp(res.params.values - 1.96 * res.bse.values)
    sheet["hi"] = np.exp(res.params.values + 1.96 * res.bse.values)
    sheet["divergent"] = (sheet["beta"].abs() > C.DIVERGENT_LOG) & ~sheet["term"].eq("const")
    rows = [t for t in sheet["term"] if t == x or t.startswith(f"{x}_") or t.startswith(f"{x}[")]
    main = sheet.loc[sheet["term"].isin(rows)]
    st = "not_estimable:divergent_coefficient" if bool(sheet["divergent"].any()) else "estimated"
    head = main.iloc[0] if len(main) else sheet.iloc[0]
    return ({"term": head["term"], "PR": float(head["PR"]), "lo": float(head["lo"]), "hi": float(head["hi"]),
             "p": float(head["p"]), "n": int(len(X)), "events": int(yv.sum()), "status": st,
             "dropped_constant": dropped}, sheet)


def total_variation(p_a, p_c):
    """Total variation distance between two distributions over the same categories: 0.5 * sum |p_C - p_A|.
    One number for how far the Stage C composition has moved from Stage A."""
    idx = sorted(set(p_a.index) | set(p_c.index))
    a = p_a.reindex(idx).fillna(0).astype(float)
    c = p_c.reindex(idx).fillna(0).astype(float)
    a = a / a.sum() if a.sum() else a
    c = c / c.sum() if c.sum() else c
    return float(0.5 * (c - a).abs().sum())


def adjust_p(pvals, method="holm"):
    """Holm (primary; makes no independence assumption, which matters because one person can be in two disease
    cohorts) or Benjamini-Hochberg (secondary dimensions). Returns adjusted p-values in the input order."""
    s = pd.Series(pvals, dtype=float)
    ok = s.notna()
    v = s[ok].sort_values()
    m = len(v)
    out = pd.Series(np.nan, index=s.index)
    if m == 0:
        return out.tolist()
    if method == "holm":
        adj, run = [], 0.0
        for i, pv in enumerate(v.values):
            run = max(run, (m - i) * pv)
            adj.append(min(run, 1.0))
    else:
        adj, run = [0.0] * m, 1.0
        for i in range(m - 1, -1, -1):
            run = min(run, v.values[i] * m / (i + 1))
            adj[i] = min(run, 1.0)
    out.loc[v.index] = adj
    return out.tolist()


def chi_square(table):
    """Pearson chi-square on a contingency table, with the statistic, degrees of freedom, p and Cramer's V.
    Returns a status instead of a number when an expected cell is too small for the test to hold."""
    from scipy import stats
    a = np.asarray(table, dtype=float)
    if a.ndim != 2 or a.shape[0] < 2 or a.shape[1] < 2 or a.sum() == 0:
        return {"chi2": np.nan, "df": np.nan, "p": np.nan, "cramers_v": np.nan, "status": "not_testable:shape"}
    chi2, p, dof, exp = stats.chi2_contingency(a)
    small = int((exp < 5).sum())
    n = a.sum()
    v = float(np.sqrt(chi2 / (n * (min(a.shape) - 1)))) if n else np.nan
    return {"chi2": float(chi2), "df": int(dof), "p": float(p), "cramers_v": round(v, 3),
            "status": "estimated" if small == 0 else f"assumption_warning:{small}_expected_cells_below_5"}


def pr_table(d, y, by, covs=(), numeric=(), cluster=None, label=""):
    """One prevalence-ratio row per level of `by`, crude and adjusted, with the reference level named."""
    lv = d[by].astype(str)
    ref = lv.value_counts().idxmax()
    rows = []
    for level in sorted(lv.unique()):
        if level == ref:
            rows.append({"level": level, "n": int((lv == level).sum()), "ref": True})
            continue
        sub = d.loc[lv.isin([ref, level])].copy()
        sub["_x"] = (sub[by].astype(str) == level).astype(int)
        crude, _ = fit_poisson_pr(sub, y, "_x", covs=(), cluster=None if cluster is None else cluster)
        adj, sheet = fit_poisson_pr(sub, y, "_x", covs=covs, numeric=numeric, cluster=cluster)
        rows.append({"level": level, "n": int((lv == level).sum()), "ref": False,
                     "events": adj.get("events"), "PR_crude": crude.get("PR"), "PR_adj": adj.get("PR"),
                     "lo": adj.get("lo"), "hi": adj.get("hi"), "p": adj.get("p"), "status": adj.get("status"),
                     "divergent_terms": int(sheet["divergent"].sum()) if len(sheet) else 0})
    t = pd.DataFrame(rows)
    t.insert(0, "variable", by)
    t.insert(1, "reference", ref)
    if label:
        t.insert(0, "analysis", label)
    return t
