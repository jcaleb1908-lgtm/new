"""z10_config.py - every definition of topic 10 in one place (codes, windows, gates, analyses).

PROTOCOL.md says the same things in words. Change a value here only through the amendment log in PROTOCOL.md, and
bump VERSION: it is printed under every table. Nothing in this file queries anything.
"""
VERSION = "Z10-2026.12.25-v1.2"
CDR_EXPECTED = "C2025Q4R6"            # v9 Controlled Tier
CDR_CUTOFF = "2025-01-01"
ICD10_START = "2015-10-01"

# ------------------------------------------------------------------------------------------------- windows (days)
AGE_MIN = 18
LOOKBACK = 365                        # observed record before the index date
CLEAN = 365                           # alternative index rule: no zoster code in this many days before
WINDOW = (-1, 3)                      # the outcome: a systemic antiviral start in this window around the index date
RECENT_AV = (-90, -2)                 # a start here means already treated or on suppression, so not at risk
STEROID_WINDOW = (-90, -2)
IMMUNO_DRUG_WINDOW = (-180, -2)
PHN_WINDOW = (90, 365)                # descriptive only

# ------------------------------------------------------------------------------------------------- zoster codes
# (vocabulary, code, role, what the CDR's own name for it must contain).
#   acute   = can start an incident episode;   sequela = postherpetic, never an index;   phn = the descriptive outcome
# type    = none / eye / severe, the complication recorded ON the index date.
ZOSTER = [
    ("ICD10CM", "B02",    "acute",   "none",   r"zoster"),
    ("ICD10CM", "B02.0",  "acute",   "severe", r"zoster.*enceph|enceph.*zoster"),
    ("ICD10CM", "B02.1",  "acute",   "severe", r"zoster.*mening|mening.*zoster"),
    ("ICD10CM", "B02.2",  "acute",   "severe", r"zoster.*nervous"),
    ("ICD10CM", "B02.21", "acute",   "severe", r"geniculate"),
    ("ICD10CM", "B02.22", "phn",     "none",   r"postherpetic trigeminal"),
    ("ICD10CM", "B02.23", "phn",     "none",   r"postherpetic polyneuropathy"),
    ("ICD10CM", "B02.24", "sequela", "none",   r"postherpetic myelitis"),
    ("ICD10CM", "B02.29", "phn",     "none",   r"postherpetic|nervous system"),
    ("ICD10CM", "B02.3",  "acute",   "eye",    r"zoster.*(ocular|eye)"),
    ("ICD10CM", "B02.30", "acute",   "eye",    r"zoster.*(ocular|eye)"),
    ("ICD10CM", "B02.31", "acute",   "eye",    r"zoster.*conjunctivitis"),
    ("ICD10CM", "B02.32", "acute",   "eye",    r"zoster.*iridocyclitis"),
    ("ICD10CM", "B02.33", "acute",   "eye",    r"zoster.*keratitis"),
    ("ICD10CM", "B02.34", "acute",   "eye",    r"zoster.*scleritis"),
    ("ICD10CM", "B02.39", "acute",   "eye",    r"zoster.*eye|eye.*zoster"),
    ("ICD10CM", "B02.7",  "acute",   "severe", r"disseminated"),
    ("ICD10CM", "B02.8",  "acute",   "severe", r"zoster.*complication"),
    ("ICD10CM", "B02.9",  "acute",   "none",   r"zoster without complication"),
    ("ICD9CM",  "053",    "acute",   "none",   r"zoster"),
    ("ICD9CM",  "053.0",  "acute",   "severe", r"zoster.*mening"),
    ("ICD9CM",  "053.1",  "acute",   "severe", r"zoster.*nervous"),
    ("ICD9CM",  "053.10", "acute",   "severe", r"zoster.*nervous"),
    ("ICD9CM",  "053.11", "acute",   "severe", r"geniculate"),
    ("ICD9CM",  "053.12", "phn",     "none",   r"postherpetic trigeminal"),
    ("ICD9CM",  "053.13", "phn",     "none",   r"postherpetic polyneuropathy"),
    ("ICD9CM",  "053.14", "acute",   "severe", r"myelitis"),
    ("ICD9CM",  "053.19", "phn",     "none",   r"nervous"),
    ("ICD9CM",  "053.2",  "acute",   "eye",    r"zoster.*ophthalmic"),
    ("ICD9CM",  "053.20", "acute",   "eye",    r"zoster.*eyelid|eyelid.*zoster"),
    ("ICD9CM",  "053.21", "acute",   "eye",    r"zoster.*kerato"),
    ("ICD9CM",  "053.22", "acute",   "eye",    r"zoster.*iridocyclitis"),
    ("ICD9CM",  "053.29", "acute",   "eye",    r"zoster.*ophthalmic"),
    ("ICD9CM",  "053.7",  "acute",   "severe", r"zoster.*complication"),
    ("ICD9CM",  "053.71", "acute",   "severe", r"otitis"),
    ("ICD9CM",  "053.79", "acute",   "severe", r"zoster.*complication"),
    ("ICD9CM",  "053.8",  "acute",   "severe", r"zoster.*complication"),
    ("ICD9CM",  "053.9",  "acute",   "none",   r"zoster without"),
]
ZOSTER_RX = r"^(B02|053)(\.|$)"
ZOSTER_MUST = {("ICD10CM", "B02.9"), ("ICD9CM", "053.9")}     # without these the phenotype does not exist

# Covariate families: source-code regex, and one anchor code whose CDR name must match, so a family that resolved to
# the wrong thing stops the run (register M1-M3).
DX = {
    "hsv":       dict(rx=r"^(B00|A60)(\.|$)|^054(\.|$)", anchor=("ICD10CM", "B00.1", r"herpes")),
    "hiv":       dict(rx=r"^(B20|Z21)$|^042$|^V08$", anchor=("ICD10CM", "B20", r"immunodeficiency virus")),
    # Solid organ and stem cell only: skin, bone and cornea grafts are left out on purpose.
    "transplant": dict(rx=r"^Z94\.([0-4]|8[1-4])|^T86\.([0-5]|81|85)|^V42\.([0167]$|8[1-4])|^996\.8",
                       anchor=("ICD10CM", "Z94.0", r"kidney transplant")),
    "heme_ca":   dict(rx=r"^C(8[1-9]|9[0-6])(\.|$)|^20[0-8](\.|$)", anchor=("ICD10CM", "C90.00", r"myeloma")),
    "immunodef": dict(rx=r"^D8[0-4](\.|$)|^279\.([0-3]|5|8|9)", anchor=("ICD10CM", "D84.9", r"immunodeficiency")),
    "chemo":     dict(rx=r"^Z51\.1[12]$|^V58\.1[12]$", anchor=("ICD10CM", "Z51.11", r"chemotherapy")),
    "dm":        dict(rx=r"^E(08|09|10|11|13)(\.|$)|^250(\.|$)", anchor=("ICD10CM", "E11.9", r"type 2 diabetes")),
    "ckd":       dict(rx=r"^N18(\.|$)|^585(\.|$)", anchor=("ICD10CM", "N18.6", r"renal disease|kidney disease")),
}
IMMUNO_DX = ("hiv", "transplant", "heme_ca", "immunodef", "chemo")

# ------------------------------------------------------------------------------------------------- drugs
ANTIVIRAL = ("acyclovir", "valacyclovir", "famciclovir")       # all three must resolve, or the outcome is not measured
IMMUNO_RX = ("methotrexate", "azathioprine", "mercaptopurine", "mycophenolate mofetil", "mycophenolic acid",
             "tacrolimus", "cyclosporine", "sirolimus", "everolimus", "cyclophosphamide", "leflunomide",
             "tofacitinib", "upadacitinib", "baricitinib", "ruxolitinib", "adalimumab", "etanercept", "infliximab",
             "golimumab", "certolizumab pegol", "abatacept", "tocilizumab", "sarilumab", "rituximab", "ocrelizumab",
             "ofatumumab", "belatacept", "fingolimod")
STEROID_RX = ("prednisone", "prednisolone", "methylprednisolone", "dexamethasone")
# Forms that do not treat zoster systemically. Matched on the drug concept's own name and on the recorded route.
# "Buccal" is the acyclovir tablet for cold sores.
NONSYSTEMIC_RX = (r"topical|cream|ointment|ophthalmic|\beye\b|\bgel\b|lotion|buccal|otic|\bear\b|nasal|inhal|"
                  r"intravitreal|shampoo|cutaneous|conjunctival|vaginal|rectal")
# A documented oral/injected systemic form or route is required for the antiviral outcome.
SYSTEMIC_RX = r"\b(?:oral|tablet|capsule|injectable|injection|intravenous|intramuscular|infusion|iv)\b"
# drug_type_concept_id, by name. LIST is tested first.
TYPE_LIST_RX = r"medication list|self.?report|reconcil|patient.?report|history|problem list|survey"
TYPE_ORDER_RX = r"order|prescri|dispens|administ|claim"
TYPE_GENERIC_RX = r"\behr\b|electronic health record|encounter"
# condition_type_concept_id: an entry of this kind carries a list date, not an encounter date.
PROBLEM_LIST_RX = r"problem list|history|self.?report|survey"

# ------------------------------------------------------------------------------------------------- visit setting
# First match wins, in this order.
VISIT_RX = [("Emergency", r"emergency"), ("Inpatient", r"inpatient|hospital(?!.*outpatient)|intensive care"),
            ("Telehealth", r"tele|phone|video|virtual|e-?visit"),
            ("Outpatient", r"outpatient|office|ambulatory|clinic|urgent care|home visit|visit")]

# ------------------------------------------------------------------------------------------------- race and ethnicity
WHITE, BLACK, HISP, ASIAN = ("Non-Hispanic White", "Non-Hispanic Black", "Hispanic or Latino", "Non-Hispanic Asian")
OTHER, NOTREP = ("Another or more than one group", "Not reported")
GROUPS = [WHITE, BLACK, HISP, ASIAN, OTHER, NOTREP]
# Exact names only, lower case (register M10). A name that is not here is counted by a gate, never guessed.
RACE_XWALK = {
    "white": WHITE, "black or african american": BLACK, "asian": ASIAN,
    "middle eastern or north african": OTHER, "native hawaiian or other pacific islander": OTHER,
    "american indian or alaska native": OTHER, "more than one population": OTHER, "another single population": OTHER,
    "none of these": OTHER,
    "none indicated": NOTREP, "pmi: skip": NOTREP, "pmi: prefer not to answer": NOTREP, "no matching concept": NOTREP,
    "i prefer not to answer": NOTREP, "prefer not to answer": NOTREP, "": NOTREP,
}
HISPANIC_YES = {"hispanic or latino"}
ETH_KNOWN = {"hispanic or latino", "not hispanic or latino", "no matching concept", "pmi: skip", "none indicated",
             "pmi: prefer not to answer", "what race ethnicity: race ethnicity none of these", "none of these",
             "i prefer not to answer", "prefer not to answer", ""}

# ------------------------------------------------------------------------------------------------- survey (access)
SURVEY = {"insured": ["Insurance_HealthInsurance"],
          "ins_type": ["Insurance_InsuranceType", "HealthInsurance_InsuranceTypeUpdate"],
          "income": ["Income_AnnualIncome"], "education": ["EducationLevel_HighestGrade"]}

# ------------------------------------------------------------------------------------------------- gates
GATE = dict(unlisted_zoster_max=0.01, ehr_src_min=0.80, bad_date_max=0.01, race_unmapped_max=0.01,
            type_unclassified_max=0.05, form_unclassified_max=0.05, captured_sites_min=0.70, outcome_lo=0.05, outcome_hi=0.95,
            index_day_ratio_min=5.0, cohort_min=1000, group_min=200, cell_min=50, events_per_param=10,
            clusters_min=10)
SITE_CAPTURE_MIN = 0.50               # a site counts only if at least half its people have any drug record before index
SITE_SMALL = 20                       # sites with fewer people are judged together

# ------------------------------------------------------------------------------------------------- analyses
CONTRASTS = [BLACK, HISP]             # the two co-primary contrasts, each against WHITE, Holm-adjusted
CONTRASTS_2 = [ASIAN]                 # secondary
AGE_KNOTS = (30, 45, 60, 80)
YEAR_KNOTS = (2010, 2015, 2019, 2023)
M_NEED = ["sex", "immuno", "steroid", "compl", "dm", "ckd", "hsv_prior"]
M_CAPT = ["visits_cat"]
M_ACCESS = ["insurance", "income", "education"]
MODELS = {                            # name -> (categorical covariates, spline terms, extra numeric)
    "0 crude": ([], [], []),
    "1 age, sex, calendar year": (["sex"], ["age", "year"], []),
    "2 primary: + clinical need + encounter intensity": (M_NEED + M_CAPT, ["age", "year"], []),
    "3 + access (survey, area deprivation)": (M_NEED + M_CAPT + M_ACCESS + ["dep_missing"], ["age", "year"], ["deprivation"]),
    "4 primary + care setting on the index date": (M_NEED + M_CAPT + ["setting"], ["age", "year"], []),
    "5 primary within site (site indicators)": (M_NEED + M_CAPT + ["site"], ["age", "year"], []),
}
PRIMARY = "2 primary: + clinical need + encounter intensity"
BASE = dict(index_rule="first_ever", lookback=LOOKBACK, window=WINDOW, types="not_list", need_post=True,
            exclude_recent=True, site_capture=True, drop_problem_list=True)
# Each line: label, what it answers, changes to BASE, row filter on the finished frame.
SENS = [
    ("same-day start only", "coding lag", dict(window=(0, 0)), None),
    ("start in days 0 to 3", "coding lag", dict(window=(0, 3)), None),
    ("start in days -1 to 7", "late starts; Forbes 2012 used 7 days", dict(window=(-1, 7)), None),
    ("orders, prescriptions, dispensing or administration only", "record type", dict(types="order_only"), None),
    ("any record type, medication lists included", "record type", dict(types="all"), None),
    ("no herpes simplex code ever before, or on, the index date", "HSV coded or treated as zoster", {}, "hsv_prior==0 and hsv_day==0"),
    ("an encounter is recorded on the index date", "a treatment opportunity existed", {}, "setting!='None recorded'"),
    ("any drug record in the prior year", "person-level drug capture", {}, "any_drug_prior==1"),
    ("all sites, whatever their drug capture", "site-level drug capture", dict(site_capture=False), None),
    ("no requirement of a record after day 3", "selection on later contact", dict(need_post=False), None),
    ("recent antiviral users kept", "prevalent users", dict(exclude_recent=False), None),
    ("problem-list dates allowed as index", "index date", dict(drop_problem_list=False), None),
    ("two years of prior record", "look-back (AL6)", dict(lookback=730), None),
    ("first episode after 365 days without a zoster code", "incidence rule", dict(index_rule="clean365"), None),
    ("ICD-10-CM era only", "coding era (AL10)", {}, "icd10_era==1"),
    ("index on or after enrolment", "left truncation (AL5)", {}, "after_enrol==1"),
    ("age 50 and older", "the group guidelines single out", {}, "age>=50"),
]
MODIFIERS = [("age_50plus", "Age 50 or older"), ("immuno", "Immunosuppressed")]
