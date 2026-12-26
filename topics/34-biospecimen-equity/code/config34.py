"""config34.py - every number and definition of PROTOCOL-34-2026-12-25.md, once. The section is in the comment.
Change nothing here after the protocol is signed without an entry in AMENDMENTS-34."""

VERSION = "T34-PROTOCOL-1.1-2026.12.26"
CDR_EXPECTED = "C2025Q4R6"
RELEASE = "C_V9_R3_aou_biospecimen"                # G1: this resource, exactly. Another release needs an amendment
TABLE_NAME = "aou_sample_biospecimen"              # G1: this table, exactly

# Section 2. Order is the tie-break when two index dates fall on the same day.
DISEASES = {"ms": "Multiple sclerosis", "parkinson": "Parkinson's disease", "sle": "Systemic lupus erythematosus",
            "alzheimer": "Alzheimer's disease", "pancreatic_ca": "Pancreatic cancer"}
POOLED = "All five, each person once"
# Section 9. Regexes on concept_code; the third entry is the pattern every concept name must match (G6).
CODES = {
    "ms":            (r"^G35(\..*)?$", r"^340(\..*)?$", r"multiple sclerosis"),
    "parkinson":     (r"^G20(\.(A1|A2|B1|B2))?$", r"^332\.0$", r"parkinson|paralysis agitans"),
    "sle":           (r"^M32\.(1.*|8|9)$", r"^710\.0$", r"lupus"),
    "alzheimer":     (r"^G30(\..*)?$", r"^331\.0$", r"alzheimer"),
    "pancreatic_ca": (r"^C25(\..*)?$", r"^157(\..*)?$", r"pancrea|langerhans"),
}
COMORBID = {"htn": "Hypertension", "dm": "Diabetes", "cvd": "Cardiovascular disease",
            "ckd": "Chronic kidney disease"}       # codes: pmcore.DX

MIN_AGE = 18
DATES_APART = 30                                   # days between first and last qualifying code
LOOKBACK = 365                                     # days of EHR before index
WINDOW = (365, 1826)                               # days before index, both ends included
PROGRAM_START = "2017-05-01"

# Section 3
STAGES = {"S0": "Disease cohort", "S1": "Upstream programme data present (verifiable parts)",
          "S2": "Listed in the biospecimen table", "S3": "Plasma or serum documented available",
          "S4": "Available with a valid collection date",
          "L4": "Available, dated, and 1+ year of EHR before index",
          "P1": "Window possible (diagnosed 1+ year after consent, 1+ year of EHR before)",
          "P2": "Window possible and listed", "P3": "Window possible, available and dated",
          "P4": "Window ready (collected 1 to 5 years before index)"}
# (outer, inner): inner is a subset of outer by definition, so a reader can subtract one from the other.
NESTED = [("S0", "S1"), ("S1", "S2"), ("S2", "S3"), ("S3", "S4"), ("S0", "P1"), ("P1", "P2"), ("P2", "P3"),
          ("P3", "P4"), ("S2", "P2"), ("S4", "L4"), ("L4", "P3")]
CORE = ("S0", "S3", "P1", "P4")                    # the stages any disease-level composition uses

# Section 4
COMBINED = "Another single category, or more than one (combined)"
NR = "Not reported"
RACE = {"white": "White", "black or african american": "Black or African American", "asian": "Asian",
        "american indian or alaska native": COMBINED, "native hawaiian or other pacific islander": COMBINED,
        "middle eastern or north african": COMBINED, "another single population": COMBINED,
        "more than one population": COMBINED, "none of these": COMBINED,
        "more than one race": COMBINED, "other race": COMBINED}
RACE_NR = {"", "nan", "none", "no matching concept", "none indicated", "pmi: skip", "pmi: prefer not to answer",
           "i prefer not to answer", "prefer not to answer", "not reported", "skip", "unknown"}
HISPANIC, NOT_HISPANIC = "Hispanic or Latino", "Not Hispanic or Latino"
QUESTIONS = {"education": "EducationLevel_HighestGrade", "income": "Income_AnnualIncome"}
# Matched on the answer's code and name together, lower case with everything but letters and digits removed.
ANSWERS = {
    "education": [(r"neverattended|onethroughfour|fivethrougheight|ninethrougheleven", "Less than high school"),
                  (r"twelveorged", "High school or GED"), (r"collegeonetothree", "Some college"),
                  (r"advanceddegree", "Advanced degree"), (r"collegegraduate", "College graduate")],
    "income": [(r"less10k|10k25k", "Under $25,000"), (r"25k35k|35k50k|50k75k", "$25,000 to $75,000"),
               (r"75k100k|100k150k|150k200k|more200k", "Over $75,000")]}
SKIP_RX = r"pmiskip|dontknow|prefernottoanswer|^$|^nan"

JUDGED = {"race_ethnicity": "Race and ethnicity", "sex": "Sex assigned at birth", "age": "Age at consent",
          "education": "Education", "income": "Household income"}
CLINICAL = {k: f"{v} recorded by index" for k, v in COMORBID.items()}
CAPTURE = {"ehr_years": "Years of EHR before index", "visit_rate": "EHR visits per observed year",
           "consent_era": "Consent period", "opportunity": "Time at risk for a window specimen"}
STRATA = ("ehr_years", "visit_rate", "consent_era")     # B6
AGE_BANDS = ([18, 45, 65, 75, 200], ["18-44", "45-64", "65-74", "75 or over"])
EHR_BANDS = ([-1e9, 1, 5, 10, 1e9], ["Under 1 year", "1 to under 5 years", "5 to under 10 years", "10 years or more"])
OPP_BANDS = ([-1e9, 1e-9, 1, 2, 3, 99], ["None", "Under 1 year", "1 to under 2 years", "2 to under 3 years", "3 to 4 years"])
VISIT_BANDS = ([-1, 2, 6, 1e9], ["Under 2", "2 to under 6", "6 or more"])

# Section 6
PP_LIMIT, RATIO_LIMIT = 5.0, (0.80, 1.25)
TIGHT = (3.0, (0.90, 1 / 0.90))
MIN_LEVEL = 50                                     # people in the denominator before a level is judged
MIN_DISEASE_READY = 100                            # P4 size before a single disease gets a verdict

# Section 7
BOOT, SEED, SE_TOLERANCE = 2000, 20261225, 0.25

# Section 12
MAX_UNKNOWN_FLAG, MIN_DATED, MAX_EARLY = 0.01, 0.95, 0.01
MIN_LINKED, MAX_UNMAPPED = 0.99, 0.02
MIN_FLAG_POPULATED, MIN_RULE_HOLDS = 0.01, 0.99
MIN_READY, MIN_NOT_READY, MAX_HALF_WIDTH = 200, 50, 5.0

# Section 13
MIN_EPP, MAX_ABS_COEF, MAX_EMPTY_STRATA = 10, 10.0, 0.05

# Section 14
SMALL, ROUND, ROUND_REFERENCE = 20, 5, 100
# No participant-derived prior counts belong in Git. Reviewer-supplied ledger stays in the Workbench.
# One number per disease for each part, named after the columns of the feasibility cell's tables 7 and 10.
PRIOR_PARTS = {"cohort": "table 7, cohort", "documented_available": "table 7, documented_available",
               "no_inventory_record": "table 7, no_inventory_record", "before": "table 10, people_with_specimen_before_diagnosis",
               "window": "table 10, people_in_the_1_to_5_year_window"}
PRIOR = {}                                         # {part: {disease: count, or None where the earlier table hid it}}
PRIOR_LISTED = None                                # everyone in the inventory
