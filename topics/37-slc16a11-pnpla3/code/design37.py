"""Topic-specific definitions; no dependence on shared broad diagnosis or outcome-driven pooling."""
import numpy as np
import pandas as pd

# The one definition of the version the investigator attests to. RUN_PM_IN_WORKBENCH.py cannot import this module
# at the point where it refuses an unreviewed run - sys.path is not set up that early - so it repeats the string
# literally, and tests/test_portfolio_runner_guard.py asserts the two still agree. Change this and the runner's
# literal together, or the runner accepts a version the cell then rejects.
DRAFT_VERSION = "V37-DRAFT-2026.12.26-v1.2"

def reviewer_approved(control):
    """Explicit investigator attestation for guarded exploratory fit, not final release approval."""
    return (control.get("v37_protocol_version") == DRAFT_VERSION
            and control.get("v37_investigator_reviewed") is True)

# Broad liver diagnoses retained intentionally. This is NOT a validated MASLD definition.
LIVER = r"^(K7[0-6]|571|572\.[2-8])"
CIRRHOSIS = r"^(K70\.3|K74|571\.2|571\.5)"
T2D = r"^(E11(?:\.|$)|250\.[0-9][02]$)"
STRICT_SQL = """
WITH concepts AS (
  SELECT concept_id, concept_code FROM `{CDR}.concept`
  WHERE vocabulary_id IN ('ICD10CM','ICD9CM') AND domain_id = 'Condition'
), families AS (
  SELECT concept_id, 'liver_dx' AS set_key FROM concepts WHERE REGEXP_CONTAINS(concept_code,@liver)
  UNION ALL
  SELECT concept_id, 'cirrhosis' FROM concepts WHERE REGEXP_CONTAINS(concept_code,@cirrhosis)
  UNION ALL
  SELECT concept_id, 'dm' FROM concepts WHERE REGEXP_CONTAINS(concept_code,@t2d)
)
SELECT c.person_id, f.set_key, MIN(c.condition_start_date) AS first_date,
       MAX(c.condition_start_date) AS last_date, COUNT(DISTINCT c.condition_start_date) AS n_records
FROM `{CDR}.condition_occurrence` c
JOIN families f ON f.concept_id = c.condition_source_concept_id
WHERE c.condition_start_date <= @cutoff
GROUP BY c.person_id, f.set_key
"""

def strict_dx(C, P, max_gib):
    d = P.qn(STRICT_SQL, [C.S("liver","STRING",LIVER), C.S("cirrhosis","STRING",CIRRHOSIS),
                          C.S("t2d","STRING",T2D), C.S("cutoff","DATE",P.CDR_CUTOFF)],
             "topic37 strict condition dates", max_gib=max_gib)
    if not set(("person_id","set_key","first_date","last_date","n_records")).issubset(d):
        raise ValueError("invalid strict diagnosis schema")
    for col in ("first_date", "last_date"):
        d[col] = C.to_date(d[col])
    # Defensive cutoff check: a violating aggregate cannot safely be repaired after aggregation.
    if (d["last_date"] > pd.Timestamp(P.CDR_CUTOFF)).any():
        raise ValueError("strict diagnosis cutoff violation")
    return d

def pnpla3_dosage(g):
    g = np.asarray(g)
    # The reader's 2 means a different ALT, not two risk alleles.
    return np.where(np.isin(g, [0, 1]).all(axis=0), g.sum(axis=0), -1).astype(np.int8)

GENDER_TERMS = ["gender_female", "gender_male", "gender_other", "gender_not_reported"]

def gender_terms(values):
    v = values.astype(str).str.strip().str.lower()
    # Fixed outcome-independent grouping; nonbinary & other recorded categories retained separately from missing.
    female, male = v.eq("female"), v.eq("male")
    missing = v.isin(["not reported", "unknown", "no matching concept", "", "nan", "none"])
    return dict(zip(GENDER_TERMS, [female.astype(int), male.astype(int),
                    (~(female | male | missing)).astype(int), missing.astype(int)]))

def gender_design_terms(frame):
    # Deterministic reference based only on category availability.
    present = [c for c in GENDER_TERMS if frame[c].sum() > 0]
    ref = next((c for c in GENDER_TERMS if c in present), None)
    return [c for c in present if c != ref]
