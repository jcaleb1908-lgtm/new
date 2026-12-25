"""fnd_config.py - topic 03. Every definition the study uses, once. The protocol describes it, the code reads it, and
test_synthetic.py checks that CODELISTS.md still says the same thing. Change a definition here, bump VERSION, and file
the change in AMENDMENTS (PROTOCOL section 14)."""

VERSION = "FND03-2026.12.25-v1.1"
CDR_DATASET = "C2025Q4R6"                # v9 Controlled Tier; another release is refused, not silently used
CDR_CUTOFF = "2025-01-01"
SEED = 20261225

ICD10_START = "2015-10-01"               # first day of ICD-10-CM: the strict phenotype cannot begin earlier
LAST_INDEX = "2024-01-01"                # so that days 30-365 after every index date fall before CDR_CUTOFF
MIN_INDEX = "2008-01-01"                 # the broad (ICD-9) sensitivity goes no further back than this
AGE_MIN = 18                             # completed years at the index date

# The repeat rule, the same in both arms. A case needs a second F44.4-F44.7 record this many days AFTER the first; a
# comparator needs its own symptom (or diagnosis) family recorded again in the same interval. It is a coding-certainty
# rule, applied alike so that both arms were still being seen after the index date.
REPEAT_DAYS = (30, 365)

# Days before the index date. Day 0 is the index encounter and is never counted, in either arm.
WINDOW_1 = (1, 365)                      # primary window
WINDOW_2 = (1, 730)                      # sensitivity window
ANCHOR = (731, 1095)                     # the year BEFORE the look-back window: observation and habitual intensity
BINS = [(1, 91), (92, 182), (183, 273), (274, 365), (366, 456), (457, 547), (548, 638), (639, 730)]

INTENSITY_BANDS = [(1, 2), (3, 5), (6, 11), (12, 23), (24, 10 ** 6)]     # encounter-days in the anchor year
RATIO = 4                                # comparators per case, without replacement
CAL_AGE = 5.0                            # years
CAL_DAYS = 180                           # calendar days between the two index dates

# ------------------------------------------------------------------------------------------------ hard gates
GATE_MIN_CASES = 300                     # eligible cases, and matched cases
GATE_MIN_MATCHED = 0.80                  # share of eligible cases matched, or the site-free rule, or STOP
GATE_MAX_SMD = 0.25                      # any matched covariate above this after matching: STOP
WARN_SMD = 0.10                          # above this: reported; every covariate is in the model anyway
GATE_MIN_CAPTURE = 0.80                  # pooled share of people with any encounter in the 730 days
MIN_ARM = 21                             # people with the outcome in EACH arm, or that outcome is not modelled
MIN_EPP = 10                             # people with the outcome per model parameter
N_BOOT = 400                             # matched-set bootstrap for the absolute difference

# ------------------------------------------------------------------------------------------------ diagnosis codes
# family: (ICD-10-CM / ICD-9-CM regex on concept_code, regex every matched concept NAME must satisfy)
STRICT = ("F44.4", "F44.5", "F44.6", "F44.7")       # all four must exist in the CDR's vocabulary or the run stops
ICD9_FND = ("300.11",)                              # conversion disorder; broad phenotype only
FND_DOMAIN = {"F44.4": "motor", "F44.5": "seizure", "F44.6": "sensory", "F44.7": "mixed", "300.11": "mixed"}
FND_NAME_RX = r"conversion|functional neurolog"
# Nobody with ANY dissociative / conversion code may be a comparator. 300.13 (fugue), 300.12 (amnesia), F44.0, F44.1
# and the rest are here and only here: they are not FND.
EXCLUDE_RX = r"^(F44(\..+)?|300\.1[0-5]?)$"
EXCLUDE_NAME_RX = r"conversion|dissociat|hyster|functional neurolog|factitious|amnesia|fugue|identity|ganser|trance|" \
                  r"stupor|personality|psychogenic"

DX = {
    # neurologic symptom codes: the comparator's index, by presentation
    "sym_seizure": (r"^(R56\.9|R55|R40\.4|780\.39|780\.2|780\.02)$", r"convuls|seizure|syncope|awareness"),
    "sym_motor": (r"^(R25(\..+)?|R26(\..+)?|R27(\..+)?|R29\.810|R47(\..+)?|M62\.81|781\.0|781\.2|781\.3|781\.94|"
                  r"784\.5[0-9]?|728\.87)$",
                  r"involuntary|movement|tremor|spasm|fascicul|cramp|gait|walking|mobility|unstead|coordinat|atax|"
                  r"facial|speech|dysarth|slurred|fluency|aphasia|dysphasia|weakness"),
    "sym_sensory": (r"^(R20(\..+)?|782\.0|H53\.13[0-9]?|368\.11)$",
                    r"sensation|sensibility|anesthes|hypoesthes|paresthes|hyperesthes|visual loss"),
    # first specific neurologic diagnosis: the second comparator's index
    "dx_epilepsy": (r"^(G40(\..+)?|345(\..+)?)$", r"epilep|seizure|spasm|status|lennox|petit mal|grand mal|syndrome"),
    "dx_ms": (r"^(G35(\..+)?|340)$", r"multiple sclerosis"),
    "dx_movement": (r"^(G20(\..+)?|G24(\..+)?|G25\.[0-5].*|332\.0|333\.[1-8].*)$",
                    r"parkinson|paralysis agitans|dyston|tremor|myoclon|chorea|tic|torticollis|blepharo|orofacial|"
                    r"athet|dyskines|movement|writer|torsion|hemiballism|cramp"),
    # recorded history, for the extended adjustment set and the pathway description
    "migraine": (r"^(G43(\..+)?|346(\..+)?)$", r"migraine|headache|vomiting|abdominal|ophthalmopleg"),
    "stroke": (r"^(I6[0134](\..+)?|G45(\..+)?|43[0145](\..+)?)$",
               r"hemorrhage|haemorrhage|infarct|occlusion|stroke|cerebr|ischem|amnesia|syndrome|amaurosis"),
    "anxiety": (r"^(F41(\..+)?|300\.0[0-9]?)$", r"anxi|panic"),
    "depression": (r"^(F3[23](\..+)?|296\.[23][0-9]?|311)$", r"depress|dysphoric|remission"),
    "ptsd": (r"^(F43\.1[0-2]?|309\.81)$", r"post-?\s?traumatic|posttraumatic"),
    "diabetes": (r"^(E1[01](\..+)?|250(\..+)?)$", r"diabet"),
    # negative-control outcomes: common, elective to record, no plausible part in an FND work-up. A ratio above 1 here
    # measures residual difference in how completely the two arms are recorded.
    "nc_refractive": (r"^(H52(\..+)?|367(\..+)?)$", r"refract|myopia|hyperm|hyperop|astigm|presby|accommod|aniso|"
                                                    r"transient|cylindr|disorder"),
    "nc_skin": (r"^(D22(\..+)?|D23(\..+)?|L82(\..+)?|216(\..+)?|702\.1[0-9]?)$",
                r"nevi|nevus|benign|keratos|melanocytic|neoplasm"),
}
CASE_TO_SYMPTOM = {"motor": ("sym_motor",), "seizure": ("sym_seizure",), "sensory": ("sym_sensory",),
                   "mixed": ("sym_motor", "sym_seizure", "sym_sensory")}
CASE_TO_DX = {"motor": ("dx_movement", "dx_ms"), "seizure": ("dx_epilepsy",), "sensory": ("dx_ms",),
              "mixed": ("dx_movement", "dx_ms", "dx_epilepsy")}

# ------------------------------------------------------------------------------------------------ procedures
# CPT-4, ICD-10-PCS and ICD-9 procedure codes on concept_code; the name must match too.
PX = {
    "mri_brain": (r"^(7055[1-3]|B030.{0,3}|88\.91)$", r"brain|mri|magnetic"),
    "ct_head": (r"^(70450|70460|70470|B020.{0,3}|BW28.{0,3}|87\.03)$", r"head|brain|tomogra"),
    "mri_spine": (r"^(7214[1246789]|7215[678]|B03B.{0,3}|BR3[079].{0,3}|88\.93)$", r"spin|canal|magnetic"),
    "eeg": (r"^(9581[2369]|95822|9595[0136]|95700|957(0[5-9]|1[0-9]|2[0-6])|4A[01]0X4Z|89\.14|89\.19)$",
            r"electroenceph|eeg|electrical activity|monitoring"),
    "emg_ncs": (r"^(9586[0134]|95870|9588[567]|9590[03457-9]|9591[0-3]|93\.08)$",
                r"electromyo|needle|nerve conduction|emg|motor and/or sensory|conduction"),
    "lumbar_puncture": (r"^(62270|62328|009U3ZX|03\.31)$", r"spinal|lumbar|puncture|tap|drainage"),
}
PX_REQUIRED = ("mri_brain", "ct_head", "eeg")       # a family the design needs; missing = STOP
IMAGING = ("mri_brain", "ct_head", "mri_spine")

# RxNorm ingredient names used mainly for epilepsy. Gabapentin, pregabalin, topiramate, valproate, lamotrigine,
# carbamazepine, clonazepam and other benzodiazepines are left out: pain, migraine and mood use would dominate them.
ASM = ("levetiracetam", "brivaracetam", "lacosamide", "phenytoin", "fosphenytoin", "zonisamide", "oxcarbazepine",
       "eslicarbazepine", "perampanel", "cenobamate", "rufinamide", "felbamate", "ethosuximide", "vigabatrin")

# Standard OMOP visit concepts, by NAME; every descendant is taken from concept_ancestor.
VISIT_ROOTS = {"emergency room visit": "ed", "emergency room and inpatient visit": "ed_inpatient",
               "inpatient visit": "inpatient", "outpatient visit": "outpatient", "office visit": "outpatient",
               "telehealth": "outpatient", "laboratory visit": "ancillary", "pharmacy visit": "ancillary"}

# ------------------------------------------------------------------------------------------------ outcomes
# name: (kind, source, window, tier, label). Windows are in days before the index date.
OUTCOMES = {
    "visits_365": ("count", "clinical", WINDOW_1, "primary", "Encounter-days, 365 d"),
    "visits_730": ("count", "clinical", WINDOW_2, "sensitivity", "Encounter-days, 730 d"),
    "ed_365": ("count", "ed", WINDOW_1, "secondary", "Emergency encounter-days, 365 d"),
    "inpatient_365": ("count", "inpatient", WINDOW_1, "secondary", "Inpatient encounter-days, 365 d"),
    "imaging_365": ("any", "imaging", WINDOW_1, "secondary", "Any brain or spine imaging, 365 d"),
    "eeg_365": ("any", "eeg", WINDOW_1, "secondary", "Any EEG, 365 d"),
    "asm_365": ("any", "asm", WINDOW_1, "secondary", "Any antiseizure prescription, 365 d"),
    "nc_refractive_365": ("any", "nc_refractive", WINDOW_1, "negative control", "Refractive error code, 365 d"),
    "nc_skin_365": ("any", "nc_skin", WINDOW_1, "negative control", "Benign skin lesion code, 365 d"),
}
NUMERIC = ["age", "index_year", "log_anchor", "lookback_years"]
COVS_PRIMARY = ["sex", "race", "hispanic"]                          # plus NUMERIC; all of them also matched or balanced
HX = ["hx_anxiety_depression", "hx_ptsd", "hx_migraine", "hx_epilepsy", "hx_stroke", "hx_diabetes"]   # before day -730
