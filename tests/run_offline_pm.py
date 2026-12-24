"""Offline test for the candidate-topic cells: synthetic data, BigQuery mocked, no participant data anywhere.

Runs P01's save/load contract, P02 (the feasibility counts) and the counting cells on a synthetic cohort with a planted
effect, and checks that no masked table leaks a count of 1 to 20. Usage: python tests/run_offline_pm.py
"""
import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import aou_core as C  # noqa: E402
import bqcheck  # noqa: E402
import pmcore as P  # noqa: E402

rng = np.random.default_rng(7)
N = 8000
pid = np.arange(1, N + 1)
TMP = tempfile.mkdtemp(prefix="pm_offline_")
C.CFG.update(project="PM-TOPICS-TEST", version="test", run_dir=TMP, hide_max=20,
              cdr="testproject.C2025Q4R6")

C.STATE["run"] = None

birth = pd.Timestamp("1950-01-01") + pd.to_timedelta(rng.integers(0, 20000, N), "D")
sex = rng.choice(["Female", "Male"], N, p=[0.6, 0.4])
race = rng.choice(["White", "Black or African American", "Asian", "Not reported"], N, p=[.55, .25, .1, .1])
hisp = rng.choice(["Hispanic or Latino", "Not Hispanic or Latino", "Not reported"], N, p=[.2, .7, .1])
persons = pd.DataFrame({"person_id": pid, "birth_datetime": birth, "gender": sex,
                        "race_omop": race, "ethnicity_omop": hisp})
pm_date = pd.Timestamp("2019-01-01") + pd.to_timedelta(rng.integers(0, 1200, N), "D")
# Planted effect: one race level has more undiagnosed hypertension, through a lower chance of having a code.
sbp = rng.normal(126, 18, N) + 8 * (race == "Black or African American")
dbp = rng.normal(78, 11, N) + 4 * (race == "Black or African American")
pm = pd.DataFrame({"person_id": pid, "pm_date": pm_date, "sbp": sbp, "dbp": dbp,
                   "bmi": rng.normal(28, 6, N).clip(14, 70),
                   "waist": rng.normal(95, 15, N).clip(50, 180), "hip": rng.normal(104, 13, N).clip(60, 190),
                   "n_sbp": 3, "n_dbp": 3})
high = (sbp >= 140) | (dbp >= 90)
p_code = np.where(race == "Black or African American", 0.45, 0.75)
coded = high & (rng.random(N) < p_code)
dx_rows = [pd.DataFrame({"person_id": pid[coded], "set_key": "htn",
                         "first_date": pm_date[coded] - pd.Timedelta(days=200),
                         "last_date": pm_date[coded], "n_records": 3})]
for key, frac, offset in [("dm", .12, -400), ("psoriasis", .03, -900), ("hs", .01, -900), ("migraine", .09, 500),
                          ("neuropathy", .05, 600), ("zoster", .04, -100), ("phn", .01, 200), ("ibd", .01, -50),
                          ("gi_symptom", .06, -500), ("ms", .01, -800), ("gallstone", .04, -300),
                          ("fnd", .004, -200), ("cvd", .08, 400), ("liver_dx", .03, -100), ("hf", .05, 400),
                          ("parkinson", .02, -300), ("sle", .03, -600), ("alzheimer", .025, -200),
                          ("pancreatic_ca", .012, 300),
                          ("stroke", .03, 400), ("pregnancy", .02, -3000),
                          ("dementia", .03, 500), ("ckd", .06, -400), ("obesity", .20, -500),
                          ("depression", .14, -600), ("anxiety", .12, -600), ("cirrhosis", .01, -50),
                          ("biliary_complication", .012, -250), ("dm_t1", .01, -800),
                          ("nonbiologic_derm" if False else "esrd", .006, -100)]:
    s = rng.random(N) < frac
    dx_rows.append(pd.DataFrame({"person_id": pid[s], "set_key": key,
                                 "first_date": pm_date[s] + pd.Timedelta(days=offset),
                                 "last_date": pm_date[s] + pd.Timedelta(days=offset + 100), "n_records": 2}))
dx = pd.concat(dx_rows, ignore_index=True)
drug_rows = []
for key, frac, offset in [("antihypertensive", .28, -300), ("antidiabetic", .11, -200), ("statin", .22, -250),
                          ("glp1", .04, -150), ("sglt2", .03, -150), ("dpp4", .02, -150),
                          ("biologic_derm", .01, -400), ("zoster_antiviral", .03, -98),
                          ("neuropathic_pain", .06, 300), ("opioid", .09, 40),
                          ("nonbiologic_derm", .012, -400)]:
    s = rng.random(N) < frac
    drug_rows.append(pd.DataFrame({"person_id": pid[s], "set_key": key,
                                   "first_date": pm_date[s] + pd.Timedelta(days=offset),
                                   "last_date": pm_date[s] + pd.Timedelta(days=offset + 500), "n_records": 4}))
drug = pd.concat(drug_rows, ignore_index=True)
lab_rows = []
for lab, lo, hi in [("hba1c", 5.0, 11.0), ("ast", 15, 90), ("alt", 12, 95), ("platelet", 120, 350)]:
    s = rng.random(N) < 0.45
    lab_rows.append(pd.DataFrame({"person_id": pid[s], "lab": lab, "d": pm_date[s] + pd.Timedelta(days=30),
                                 "v": rng.uniform(lo, hi, s.sum())}))
labs = pd.concat(lab_rows, ignore_index=True)
visits = pd.DataFrame({"person_id": pid, "first_visit": pm_date - pd.Timedelta(days=900),
                       "last_visit": pm_date + pd.Timedelta(days=700),
                       "n_visits": rng.integers(0, 40, N), "n_visits_ref_year": rng.integers(0, 5, N)})
enroll = pd.DataFrame({"person_id": pid, "primary_consent_date": pm_date - pd.Timedelta(days=10)})
death = pd.DataFrame({"person_id": pid[rng.random(N) < .03], "death_date": pd.Timestamp("2023-06-01")})
q_codes = {"race": "q_race", "ethnicity": "q_eth", "income": "q_inc", "education": "q_edu",
           "insurance": "q_ins", "discrim_hc": "q_dhc", "discrim_day": "q_dday"}
sv_rows = []
for role, code in q_codes.items():
    s = rng.random(N) < 0.6
    ans = rng.choice({"income": ["< 25k", "25-50k", "50-100k", "100k+"],
                      "education": ["< high school", "high school", "college", "graduate"],
                      "insurance": ["Employer", "Medicaid", "Medicare", "None"],
                      "race": ["White", "Black or African American", "Asian"],
                      "ethnicity": ["Hispanic or Latino", "Not Hispanic or Latino"]}.get(role, ["Never", "Sometimes", "Often"]),
                     s.sum())
    qtext = {"discrim_hc": "In the past year, were you treated with less courtesy than other people?",
             "discrim_day": "Do you feel you have been discriminated against in day to day life?"}.get(
                 role, f"survey question about {role}")
    sv_rows.append(pd.DataFrame({"person_id": pid[s], "question_code": code, "answer_code": "a" + role,
                                 "question": qtext, "answer": ans,
                                 "first_date": pm_date[s] + pd.Timedelta(days=60)}))
survey = pd.concat(sv_rows, ignore_index=True)
survey_roles = pd.DataFrame([{"role": r, "question_code": c} for r, c in q_codes.items()])

def _fake_bq(sql, params, label):
    # v9 keeps src_id in the _ext tables, not on the clinical table, so the resolver asks where it lives.
    if label.startswith("where src_id lives for"):
        t = label.split()[-1]
        return pd.DataFrame([{"table_name": f"{t}_ext", "column_name": "src_id"},
                             {"table_name": f"{t}_ext", "column_name": f"{t}_id"},
                             {"table_name": t, "column_name": f"{t}_id"}])

    """Nothing may reach BigQuery in a test. V34 discovers its table from INFORMATION_SCHEMA, so the test answers
    those two queries with a synthetic schema and synthetic specimens."""
    if label in ("datasets", "project datasets"):
        return pd.DataFrame({"schema_name": ["C2025Q4R6", "C_V9_R3_aou_biospecimen",
                                             "C_V9_R3_aou_local_ancestry", "C_V9_R3_aou_cognitive",
                                             "C_V9_R3_aou_srwgs"]})
    if label.startswith("tables in"):
        d = label.split()[-1]
        if "local_ancestry" in d:
            return pd.DataFrame({"table_name": ["flare_participant_manifest", "flare_calls_chr19"],
                                 "row_count": [329756, 0]})
        if "cognitive" in d:
            return pd.DataFrame({"table_name": ["cognitive_assessment_scores"], "row_count": [97000]})
        return pd.DataFrame({"table_name": ["variants"], "row_count": [1]})
    if "columns of" in label and "cognitive_assessment_scores" in label:
        return pd.DataFrame({"column_name": ["person_id", "assessment_date", "processing_speed_score"]})
    if label in ("local ancestry manifest columns", "manifest columns"):
        return pd.DataFrame({"column_name": ["person_id", "n_haplotypes"]})
    if label == "local ancestry participants":
        return pd.DataFrame({"person_id": pid[rng.random(N) < 0.6]})
    if label == "people with a cognitive assessment":
        s = rng.random(N) < 0.15
        return pd.DataFrame({"person_id": pid[s],
                             "first_assessment": pm_date[s] + pd.Timedelta(days=400)})
    if label.startswith("columns of"):
        if "biospecimen" not in label:
            return pd.DataFrame(columns=["table_name", "column_name", "data_type"])
        # the v8 dictionary's shape: one row per participant with availability flags, no sample_type column
        return pd.DataFrame([{"table_name": "participant_sample_availability", "column_name": c,
                              "data_type": "STRING"} for c in
                             ("person_id", "pst_plasma_availability", "serum_availability",
                              "dna_availability", "sample_collection_date")])
    if label in ("biospecimen metadata", "biospecimen availability"):
        s = rng.random(N) < 0.35
        kinds = rng.choice(["pst_plasma_availability", "serum_availability", "dna_availability"], s.sum(),
                           p=[.4, .3, .3])
        return pd.DataFrame({"person_id": pid[s], "sample_type": kinds, "flag": "Yes",
                             "collection_date": pm_date[s] + pd.to_timedelta(rng.integers(-1800, 200, s.sum()), "D")})
    return pd.DataFrame()


C.CFG["q_override"] = bqcheck.checked(_fake_bq)

for name, df, internal in [("persons", persons, True), ("pm", pm, True), ("dx", dx, True), ("px", pd.concat([
        pd.DataFrame({"person_id": pid[rng.random(N) < .02], "set_key": "cholecystectomy",
                      "first_date": pd.Timestamp("2020-01-01"), "last_date": pd.Timestamp("2020-01-01"),
                      "n_records": 1}),
        pd.DataFrame({"person_id": pid[rng.random(N) < .05], "set_key": "elective_surgery",
                      "first_date": pd.Timestamp("2019-06-01"), "last_date": pd.Timestamp("2019-06-01"),
                      "n_records": 1})], ignore_index=True), True),
        ("drug", drug, True), ("labs", labs, True), ("visits", visits, True), ("enroll", enroll, True),
        ("death", death, True), ("survey", survey, True), ("survey_roles", survey_roles, False)]:
    C.save_state(df, name, internal=internal)

C.CFG["q_override"] = bqcheck.checked(_fake_bq)
RUN_CONTROL = {"new_run": False, "pm_src_rx": "x", "ehr_src_rx": "x", "max_gib": 1}
fails = []
CELLS = ("P02_counts",
         "V01_cholecystectomy", "V02_postop_opioid_counts", "V03_fnd_counts", "V05_ms_cardiometabolic",
         "V09_fib4_gap", "V10_zoster_phn", "V11_derm_neuropathy", "V15_sickle_trait_counts",
         "V17_prodromal_counts", "V21_glp1_vs_sglt2", "V23_penetrance_counts", "V25_ibd_delay",
         "V26_sglt2_vs_dpp4", "V27_discrimination", "V29_central_obesity",
         "V34_biospecimen", "V36_apoe_counts", "V37_slc16a11_counts")
for cell in CELLS:
    path = os.path.join(ROOT, f"{cell}.py")
    if not os.path.exists(path):
        raise SystemExit(f"missing cell: {cell}")
    print(f"\n=========== {cell} ===========")
    C.STATE["failed"] = []
    exec(compile(open(path).read(), cell, "exec"),
         {"RUN_CONTROL": RUN_CONTROL, "CODE_HASH": "test", "__name__": "__main__"})
    fails += C.STATE["failed"]

# Checks
tbl = os.path.join(TMP, "tables", "ALL_TABLES.txt")
text = open(tbl).read() if os.path.exists(tbl) else ""
feas = C.load_state("feasibility", internal=False)
print("\n--- results")
print(f"failed parts: {fails or 'none'}")
print(f"candidate topics counted: {len(feas)} | feasible: {int((feas['verdict'] == 'feasible').sum())}")
print(feas[["topic", "population", "exposed", "events", "verdict"]].to_string(index=False))
assert not fails, f"parts failed: {fails}"
assert len(feas) >= 10, "the counts cell did not cover the candidate topics"
assert "<=20" in text, "nothing was suppressed in a cohort built to need it"
bqcheck.assert_masked(os.path.join(TMP, "tables"))
print("\nOFFLINE TEST PASSED (synthetic data only; nothing ran against the CDR).")
print("tables:", tbl)
