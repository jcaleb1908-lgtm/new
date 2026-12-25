"""fnd_sql.py - topic 03. The queries. No concept ID is typed anywhere: every ID arrives as a parameter resolved from
the CDR's own vocabulary by fnd_pipeline. Lists travel as one delimited STRING (the first real run of this repo, on
2026-12-24, showed that BigQuery refuses STRUCT arrays built by aou_core and requests near 10 MB)."""

NAMES = """SELECT concept_id, concept_name, vocabulary_id, concept_code, domain_id
FROM `{CDR}.concept` WHERE vocabulary_id IN UNNEST(@vocabs) AND REGEXP_CONTAINS(concept_code, @rx)"""

MAPS_TO = """SELECT DISTINCT r.concept_id_1 AS source_id, r.concept_id_2 AS standard_id, c.concept_name
FROM `{CDR}.concept_relationship` r JOIN `{CDR}.concept` c ON c.concept_id = r.concept_id_2
WHERE r.relationship_id = 'Maps to' AND r.concept_id_1 IN UNNEST(@ids)"""

VISIT_CLASSES = """SELECT LOWER(c.concept_name) AS root_name, ca.descendant_concept_id AS concept_id
FROM `{CDR}.concept` c JOIN `{CDR}.concept_ancestor` ca ON ca.ancestor_concept_id = c.concept_id
WHERE c.domain_id = 'Visit' AND c.standard_concept = 'S' AND LOWER(c.concept_name) IN UNNEST(@names)"""

INGREDIENTS = """SELECT concept_id, LOWER(concept_name) AS ingredient FROM `{CDR}.concept`
WHERE vocabulary_id = 'RxNorm' AND concept_class_id = 'Ingredient' AND standard_concept = 'S'
  AND LOWER(concept_name) IN UNNEST(@names)"""

COLUMNS = """SELECT table_name, column_name FROM `{CDR}`.INFORMATION_SCHEMA.COLUMNS
WHERE table_name IN UNNEST(@tables)"""

# Every dissociative / conversion record, one row per person, code and day, plus people who carry only the standard
# concept those codes map to (a site that sends no ICD source code).
FND_ROWS = """
SELECT person_id, condition_source_concept_id AS cid, condition_start_date AS d, 'source' AS route
FROM `{CDR}.condition_occurrence` WHERE condition_source_concept_id IN UNNEST(@src)
UNION DISTINCT
SELECT person_id, observation_source_concept_id, observation_date, 'source'
FROM `{CDR}.observation` WHERE observation_source_concept_id IN UNNEST(@src)
UNION DISTINCT
SELECT person_id, condition_concept_id, condition_start_date, 'standard'
FROM `{CDR}.condition_occurrence`
WHERE condition_concept_id IN UNNEST(@std) AND COALESCE(condition_source_concept_id, 0) NOT IN UNNEST(@src)
"""

COHORT = """cohort AS (
  SELECT DISTINCT CAST(SPLIT(x, '|')[OFFSET(0)] AS INT64) AS person_id, CAST(SPLIT(x, '|')[OFFSET(1)] AS DATE) AS index_date
  FROM UNNEST(SPLIT(@cohort, ',')) AS x)"""

KEYS = """keys AS (
  SELECT CAST(SPLIT(x, '|')[OFFSET(0)] AS INT64) AS concept_id, SPLIT(x, '|')[OFFSET(1)] AS set_key
  FROM UNNEST(SPLIT(@keymap, ',')) AS x)"""

EVENTS = """ev AS (
  SELECT o.person_id, k.set_key, o.condition_start_date AS d
  FROM `{CDR}.condition_occurrence` o JOIN keys k ON k.concept_id = o.condition_source_concept_id
  UNION DISTINCT
  SELECT o.person_id, k.set_key, o.observation_date
  FROM `{CDR}.observation` o JOIN keys k ON k.concept_id = o.observation_source_concept_id)"""

# Candidate comparator index dates. A symptom code gives one candidate per half-year (its first date), because the
# same person may be eligible beside cases from different years; a diagnosis gives one, the first ever recorded.
# coded_again is the comparator's side of the repeat rule (for cases it is worked out from the FND records).
CAND_POOL = "WITH " + KEYS + ", " + EVENTS + """,
cand0 AS (
  SELECT person_id, set_key, MIN(d) AS index_date FROM ev
  WHERE STARTS_WITH(set_key, 'sym_')
  GROUP BY person_id, set_key, EXTRACT(YEAR FROM d), CASE WHEN EXTRACT(MONTH FROM d) <= 6 THEN 1 ELSE 2 END
  UNION ALL
  SELECT person_id, set_key, MIN(d) FROM ev WHERE STARTS_WITH(set_key, 'dx_') GROUP BY person_id, set_key),
cand AS (
  SELECT c.person_id, c.set_key, c.index_date, MAX(CASE WHEN e.d IS NULL THEN 0 ELSE 1 END) AS coded_again
  FROM cand0 c LEFT JOIN ev e ON e.person_id = c.person_id AND e.set_key = c.set_key
    AND DATE_DIFF(e.d, c.index_date, DAY) BETWEEN @again_lo AND @again_hi
  GROUP BY c.person_id, c.set_key, c.index_date)"""
CAND_CASES = "WITH " + COHORT + ", cand AS (SELECT person_id, 'case' AS set_key, index_date, 0 AS coded_again FROM cohort)"

# The part both arms share, so that a case and a comparator are described by the very same query. It returns ONLY what
# was recorded before the look-back window opened: nothing here can reveal an outcome to the matching.
ANCHOR = """,
v AS (
  SELECT DISTINCT v.person_id, v.visit_start_date AS d, {SRC_EXPR} AS site
  FROM `{CDR}.visit_occurrence` v {SRC_JOIN}
  WHERE REGEXP_CONTAINS(COALESCE({SRC_EXPR}, ''), @ehr_rx)),
fv AS (SELECT person_id, MIN(d) AS first_visit FROM v GROUP BY person_id),
j AS (
  SELECT c.person_id, c.set_key, c.index_date, v.d, v.site
  FROM cand c JOIN v ON v.person_id = c.person_id
  WHERE v.d BETWEEN DATE_SUB(c.index_date, INTERVAL 1095 DAY) AND DATE_SUB(c.index_date, INTERVAL 731 DAY)),
a AS (SELECT person_id, set_key, index_date, COUNT(DISTINCT d) AS anchor_days FROM j GROUP BY person_id, set_key, index_date),
s AS (
  SELECT person_id, set_key, index_date, site,
         ROW_NUMBER() OVER (PARTITION BY person_id, set_key, index_date ORDER BY COUNT(DISTINCT d) DESC, site) AS rn
  FROM j GROUP BY person_id, set_key, index_date, site)
SELECT c.person_id, c.set_key, c.index_date, c.coded_again, a.anchor_days, s.site, fv.first_visit
FROM cand c
JOIN a ON a.person_id = c.person_id AND a.set_key = c.set_key AND a.index_date = c.index_date
JOIN s ON s.person_id = c.person_id AND s.set_key = c.set_key AND s.index_date = c.index_date AND s.rn = 1
JOIN fv ON fv.person_id = c.person_id
WHERE c.index_date >= CAST(@min_index AS DATE) AND c.index_date <= CAST(@last_index AS DATE)
"""

PERSON = """SELECT p.person_id, CAST(p.birth_datetime AS DATE) AS birth, cs.concept_name AS sex,
       cr.concept_name AS race_omop, ce.concept_name AS ethnicity_omop
FROM `{CDR}.person` p
LEFT JOIN `{CDR}.concept` cs ON cs.concept_id = p.{SEX_COL}
LEFT JOIN `{CDR}.concept` cr ON cr.concept_id = p.race_concept_id
LEFT JOIN `{CDR}.concept` ce ON ce.concept_id = p.ethnicity_concept_id"""

# Outcomes. These run only after every design gate has passed, and only for the matched people.
VISITS = "WITH " + COHORT + """
SELECT DISTINCT c.person_id, c.index_date, v.visit_concept_id AS cid,
       DATE_DIFF(c.index_date, v.visit_start_date, DAY) AS days_before
FROM cohort c JOIN `{CDR}.visit_occurrence` v ON v.person_id = c.person_id {SRC_JOIN}
WHERE REGEXP_CONTAINS(COALESCE({SRC_EXPR}, ''), @ehr_rx)
  AND DATE_DIFF(c.index_date, v.visit_start_date, DAY) BETWEEN 1 AND 1095"""

CONDITIONS = "WITH " + COHORT + ", " + KEYS + ", " + EVENTS + """
SELECT DISTINCT c.person_id, c.index_date, ev.set_key, DATE_DIFF(c.index_date, ev.d, DAY) AS days_before
FROM cohort c JOIN ev ON ev.person_id = c.person_id
WHERE DATE_DIFF(c.index_date, ev.d, DAY) >= 1"""

# {TABLE}/{PREFIX}/{DATE}: a CPT code sits in the table its vocabulary domain names, not always procedure_occurrence.
PROCEDURES = "WITH " + COHORT + ", " + KEYS + """
SELECT DISTINCT c.person_id, c.index_date, k.set_key, DATE_DIFF(c.index_date, o.{DATE}, DAY) AS days_before
FROM cohort c JOIN `{CDR}.{TABLE}` o ON o.person_id = c.person_id JOIN keys k ON k.concept_id = o.{PREFIX}_source_concept_id
WHERE DATE_DIFF(c.index_date, o.{DATE}, DAY) BETWEEN 1 AND 730"""

DRUGS = "WITH " + COHORT + """,
dc AS (SELECT DISTINCT descendant_concept_id AS concept_id FROM `{CDR}.concept_ancestor` WHERE ancestor_concept_id IN UNNEST(@ids))
SELECT DISTINCT c.person_id, c.index_date, 'asm' AS set_key,
       DATE_DIFF(c.index_date, o.drug_exposure_start_date, DAY) AS days_before
FROM cohort c JOIN `{CDR}.drug_exposure` o ON o.person_id = c.person_id JOIN dc ON dc.concept_id = o.drug_concept_id
WHERE DATE_DIFF(c.index_date, o.drug_exposure_start_date, DAY) BETWEEN 1 AND 730"""
