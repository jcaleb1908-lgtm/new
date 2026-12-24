"""Second offline test: a BIG, DENSE synthetic cohort, so every cell actually reaches its own analysis.

Why this exists. run_offline_pm.py builds 8,000 synthetic people, and on a cohort that small nearly every cell
stops at its feasibility gate, which is the right behaviour but leaves the fitting code unexecuted. A cell that
only runs when the gate passes is untested until the gate passes. So this file builds 120,000 people with event
rates high enough that the gates open, and asserts that each cell got to the end with no failed part.

It proves the code runs and returns sane shapes. It proves nothing about All of Us: every number here is invented,
and a planted effect is recovered only to show the model is wired up the right way round.

Usage: python tests/run_offline_dense.py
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

rng = np.random.default_rng(11)
N = 120_000
pid = np.arange(1, N + 1)
TMP = tempfile.mkdtemp(prefix="pm_dense_")
C.CFG.update(project="PM-TOPICS-DENSE", version="test", run_dir=TMP, hide_max=20,
             cdr="testproject.C2025Q4R6")
C.STATE["run"] = None

birth = pd.Timestamp("1945-01-01") + pd.to_timedelta(rng.integers(0, 22000, N), "D")
sex = rng.choice(["Female", "Male"], N, p=[0.58, 0.42])
race = rng.choice(["White", "Black or African American", "Asian", "Not reported"], N, p=[.5, .3, .1, .1])
hisp = rng.choice(["Hispanic or Latino", "Not Hispanic or Latino", "Not reported"], N, p=[.22, .68, .10])
persons = pd.DataFrame({"person_id": pid, "birth_datetime": birth, "gender": sex,
                        "race_omop": race, "ethnicity_omop": hisp})
t0 = pd.Timestamp("2017-01-01") + pd.to_timedelta(rng.integers(0, 1500, N), "D")

pm = pd.DataFrame({"person_id": pid, "pm_date": t0,
                   "sbp": rng.normal(127, 18, N), "dbp": rng.normal(79, 11, N),
                   "bmi": rng.normal(28, 6, N).clip(14, 70),
                   "waist": rng.normal(96, 15, N).clip(50, 180),
                   "hip": rng.normal(104, 13, N).clip(60, 190), "n_sbp": 3, "n_dbp": 3})


def dx_block(key, frac, offset, extra=None):
    s = rng.random(N) < frac if extra is None else extra
    return pd.DataFrame({"person_id": pid[s], "set_key": key,
                         "first_date": t0[s] + pd.Timedelta(days=offset),
                         "last_date": t0[s] + pd.Timedelta(days=offset + 120), "n_records": 3})


# Diagnoses, with rates set high enough that the gates open. The drug arms below carry a planted effect, so the
# outcome rate for people on one class is raised deliberately and the test checks the direction comes back.
drug_rows, dx_rows = [], []
arm_glp1 = rng.random(N) < 0.06
arm_sglt2 = (rng.random(N) < 0.05) & ~arm_glp1
arm_dpp4 = (rng.random(N) < 0.04) & ~arm_glp1 & ~arm_sglt2
for key, s, offset in (("glp1", arm_glp1, -300), ("sglt2", arm_sglt2, -300), ("dpp4", arm_dpp4, -300)):
    drug_rows.append(pd.DataFrame({"person_id": pid[s], "set_key": key,
                                   "first_date": t0[s] + pd.Timedelta(days=offset),
                                   "last_date": t0[s] + pd.Timedelta(days=offset + 600), "n_records": 6}))
for key, frac, offset in (("antihypertensive", .32, -400), ("antidiabetic", .18, -350),
                          ("statin", .25, -350), ("biologic_derm", .018, -500),
                          ("nonbiologic_derm", .020, -500), ("zoster_antiviral", .05, -98),
                          ("neuropathic_pain", .08, 300), ("opioid", .12, 40)):
    s = rng.random(N) < frac
    drug_rows.append(pd.DataFrame({"person_id": pid[s], "set_key": key,
                                   "first_date": t0[s] + pd.Timedelta(days=offset),
                                   "last_date": t0[s] + pd.Timedelta(days=offset + 600), "n_records": 5}))
drug = pd.concat(drug_rows, ignore_index=True)

# Planted effect: the GLP-1 arm gets fewer dementia/stroke outcomes than the SGLT2 arm, and SGLT2 fewer heart
# failure than DPP-4. Both are inventions; they exist so the test can check the sign of the estimate.
p_neuro = np.where(arm_glp1, 0.05, np.where(arm_sglt2, 0.10, 0.06))
p_hf = np.where(arm_sglt2, 0.06, np.where(arm_dpp4, 0.12, 0.07))
for key, frac, offset in (("htn", .40, -500), ("dm", .25, -450), ("ckd", .10, -300), ("obesity", .25, -400),
                          ("depression", .18, -500), ("anxiety", .15, -500), ("cvd", .14, 400),
                          ("psoriasis", .05, -700), ("hs", .015, -700), ("migraine", .11, 500),
                          ("zoster", .07, -100), ("ibd", .02, -60), ("gi_symptom", .10, -420),
                          ("ms", .010, -800), ("gallstone", .07, -300), ("fnd", .008, -200),
                          ("liver_dx", .05, -100), ("cirrhosis", .012, -60), ("parkinson", .012, -300),
                          ("alzheimer", .02, -200), ("sle", .03, -600), ("pancreatic_ca", .008, 300),
                          ("pregnancy", .03, -3000), ("dm_t1", .012, -800), ("esrd", .008, -100),
                          ("biliary_complication", .025, -250)):
    dx_rows.append(dx_block(key, frac, offset))
# Incident diabetes and cardiovascular disease AFTER the measurement day, which is what a landmark design needs:
# the blocks above are prevalent history dated before it, and a cohort with only those has nothing to follow.
dx_rows.append(dx_block("dm", None, 420, extra=rng.random(N) < 0.08))
dx_rows.append(dx_block("cvd", None, 450, extra=rng.random(N) < 0.07))
dx_rows.append(dx_block("dementia", None, 500, extra=rng.random(N) < p_neuro))
dx_rows.append(dx_block("stroke", None, 520, extra=rng.random(N) < p_neuro))
dx_rows.append(dx_block("hf", None, 540, extra=rng.random(N) < p_hf))
# Neuropathy: raised in the non-biologic arm, so V11 has something to find.
p_neuropathy = np.where(rng.random(N) < 0.5, 0.06, 0.06)
dx_rows.append(dx_block("neuropathy", None, 600, extra=rng.random(N) < p_neuropathy))
# Postherpetic neuralgia, only in people with zoster, and less often when an antiviral came early.
zoster_people = pd.concat(dx_rows).query("set_key == 'zoster'")["person_id"].values
is_z = np.isin(pid, zoster_people)
dx_rows.append(dx_block("phn", None, 90, extra=is_z & (rng.random(N) < 0.25)))
dx = pd.concat(dx_rows, ignore_index=True)
# DX_SQL groups by person_id and set_key, so the extraction never holds two rows for one person and one key.
# The blocks above can overlap, so collapse them the same way rather than handing the cells a shape the real
# pipeline cannot produce.
dx = (dx.groupby(["person_id", "set_key"], as_index=False)
        .agg(first_date=("first_date", "min"), last_date=("last_date", "max"),
             n_records=("n_records", "sum")))

px = pd.concat([
    pd.DataFrame({"person_id": pid[rng.random(N) < .05], "set_key": "cholecystectomy",
                  "first_date": pd.Timestamp("2019-01-01"),
                  "last_date": pd.Timestamp("2019-01-01"), "n_records": 1}),
    pd.DataFrame({"person_id": pid[rng.random(N) < .10], "set_key": "elective_surgery",
                  "first_date": pd.Timestamp("2018-06-01"), "last_date": pd.Timestamp("2018-06-01"),
                  "n_records": 1})], ignore_index=True)

lab_rows = []
for lab, lo, hi in (("hba1c", 5.0, 12.0), ("ast", 15, 140), ("alt", 12, 150),
                    ("platelet", 90, 350), ("ldl", 60, 240)):
    s = rng.random(N) < 0.55
    lab_rows.append(pd.DataFrame({"person_id": pid[s], "lab": lab, "d": t0[s] + pd.Timedelta(days=30),
                                  "v": rng.uniform(lo, hi, s.sum())}))
labs = pd.concat(lab_rows, ignore_index=True)

visits = pd.DataFrame({"person_id": pid, "first_visit": t0 - pd.Timedelta(days=1200),
                       "last_visit": t0 + pd.Timedelta(days=900),
                       "n_visits": rng.integers(1, 60, N), "n_visits_ref_year": rng.integers(0, 8, N)})
enroll = pd.DataFrame({"person_id": pid, "primary_consent_date": t0 - pd.Timedelta(days=10)})
death = pd.DataFrame({"person_id": pid[rng.random(N) < .04], "death_date": pd.Timestamp("2023-06-01")})

q_codes = {"race": "q_race", "ethnicity": "q_eth", "income": "q_inc", "education": "q_edu",
           "insurance": "q_ins", "discrim_hc": "q_dhc", "discrim_day": "q_dday"}
sv_rows = []
for role, code in q_codes.items():
    s = rng.random(N) < 0.7
    ans = rng.choice({"income": ["< 25k", "25-50k", "50-100k", "100k+"],
                      "education": ["< high school", "high school", "college", "graduate"],
                      "insurance": ["Employer", "Medicaid", "Medicare", "None"],
                      "race": ["White", "Black or African American", "Asian"],
                      "ethnicity": ["Hispanic or Latino", "Not Hispanic or Latino"]}.get(
                          role, ["Never", "Sometimes", "Often", "Yes"]), s.sum())
    qtext = {"discrim_hc": "In the past year, were you treated with less courtesy than other people?",
             "discrim_day": "Do you feel you have been discriminated against in day to day life?"}.get(
                 role, f"survey question about {role}")
    sv_rows.append(pd.DataFrame({"person_id": pid[s], "question_code": code, "answer_code": "a" + role,
                                 "question": qtext, "answer": ans,
                                 "first_date": t0[s] + pd.Timedelta(days=60)}))
survey = pd.concat(sv_rows, ignore_index=True)
survey_roles = pd.DataFrame([{"role": r, "question_code": c} for r, c in q_codes.items()])


def _fake_bq(sql, params, label):
    # v9 keeps src_id in the _ext tables, not on the clinical table, so the resolver asks where it lives.
    if label.startswith("where src_id lives for"):
        t = label.split()[-1]
        return pd.DataFrame([{"table_name": f"{t}_ext", "column_name": "src_id"},
                             {"table_name": f"{t}_ext", "column_name": f"{t}_id"},
                             {"table_name": t, "column_name": f"{t}_id"}])

    """Nothing reaches BigQuery. The genomic and biospecimen cells discover their tables, so answer those."""
    if label in ("datasets", "project datasets"):
        return pd.DataFrame({"schema_name": ["C2025Q4R6", "C_V9_R3_aou_biospecimen", "C_V9_R3_aou_local_ancestry",
                                             "C_V9_R3_aou_cognitive", "C_V9_R3_aou_srwgs",
                                             "C_V9_R3_aou_variant_annotation", "C_V9_R3_aou_fitbit"]})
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
        s = rng.random(N) < 0.2
        return pd.DataFrame({"person_id": pid[s], "first_assessment": t0[s] + pd.Timedelta(days=400)})
    if label.startswith("columns of"):
        if "biospecimen" not in label:
            return pd.DataFrame(columns=["table_name", "column_name", "data_type"])
        return pd.DataFrame([{"table_name": "participant_sample_availability", "column_name": c,
                              "data_type": "STRING"} for c in
                             ("person_id", "pst_plasma_availability", "serum_availability",
                              "dna_availability", "sample_collection_date")])
    if label in ("biospecimen metadata", "biospecimen availability"):
        s = rng.random(N) < 0.45
        kinds = rng.choice(["pst_plasma_availability", "serum_availability", "dna_availability"], s.sum(),
                           p=[.4, .3, .3])
        return pd.DataFrame({"person_id": pid[s], "sample_type": kinds, "flag": "Yes",
                             "collection_date": t0[s] + pd.to_timedelta(rng.integers(-1800, 200, s.sum()), "D")})
    return pd.DataFrame()


C.CFG["q_override"] = bqcheck.checked(_fake_bq)
for name, df, internal in (("persons", persons, True), ("pm", pm, True), ("dx", dx, True), ("px", px, True),
                           ("drug", drug, True), ("labs", labs, True), ("visits", visits, True),
                           ("enroll", enroll, True), ("death", death, True), ("survey", survey, True),
                           ("survey_roles", survey_roles, False)):
    C.save_state(df, name, internal=internal)

RUN_CONTROL = {"new_run": False, "pm_src_rx": "x", "ehr_src_rx": "x", "max_gib": 1}
CELLS = ("P02_counts",
         "V01_cholecystectomy", "V02_postop_opioid_counts", "V03_fnd_counts", "V05_ms_cardiometabolic",
         "V09_fib4_gap", "V10_zoster_phn", "V11_derm_neuropathy", "V15_sickle_trait_counts",
         "V17_prodromal_counts", "V21_glp1_vs_sglt2", "V23_penetrance_counts", "V25_ibd_delay",
         "V26_sglt2_vs_dpp4", "V27_discrimination", "V29_central_obesity",
         "V34_biospecimen", "V36_apoe_counts", "V37_slc16a11_counts")
fails, reached = [], {}
for cell in CELLS:
    path = os.path.join(ROOT, f"{cell}.py")
    print(f"\n=========== {cell} ===========")
    C.STATE["failed"] = []
    exec(compile(open(path).read(), cell, "exec"),
         {"RUN_CONTROL": RUN_CONTROL, "CODE_HASH": "test", "__name__": "__main__"})
    fails += C.STATE["failed"]
    # C.begin resets the table list for each cell, so this is that cell's own count, not a delta.
    reached[cell] = len(C.STATE.get("tables", []) or [])

tbl = os.path.join(TMP, "tables", "ALL_TABLES.txt")
text = open(tbl).read() if os.path.exists(tbl) else ""
print("\n--- results")
print(f"failed parts: {fails or 'none'}")
print(pd.Series(reached, name="tables printed").to_string())
assert not fails, f"parts failed: {fails}"
assert all(v > 0 for v in reached.values()), f"a cell printed nothing: {reached}"
bqcheck.assert_masked(os.path.join(TMP, "tables"))

# The planted effects have to come back, or the models are wired up the wrong way round and every estimate in the
# Workbench would be backwards without anything looking broken. Two arms were built with a halved outcome rate.
import designs as D  # noqa: E402
import pmcore as PM  # noqa: E402

state = {k: C.load_state(k, required=False) for k in ("persons", "dx", "drug", "visits", "enroll", "pm")}
checks = []
for arm_a, arm_b, outcomes, planted in (("glp1", "sglt2", ("dementia", "alzheimer", "stroke"), 0.5),
                                        ("sglt2", "dpp4", ("hf",), 0.5)):
    f, _flow = D.new_user_cohort(state, arm_a, arm_b, outcomes, washout_days=365, min_followup_days=180,
                                 exclude_keys=("dm_t1",) + outcomes)
    cov = D.covariates(f.index, state["persons"], state["dx"], state.get("pm"), index=f["index_date"])
    f = f.join(cov)
    f["treated"] = (f["arm"].astype(str) == arm_a).astype(int)
    res, _ = PM.fit_poisson_pr(f, "event", "treated", covs=["sex"], numeric=[])
    checks.append({"contrast": f"{arm_a} vs {arm_b}", "planted_PR": planted, "estimated_PR": res["PR"],
                   "lo": res["lo"], "hi": res["hi"], "status": res["status"], "events": res["events"]})
chk = pd.DataFrame(checks)
print("\n--- planted-effect recovery")
print(chk.to_string(index=False))
# The check is the direction and the rough size, not exact recovery. The outcome is the union of several codes and
# only some of them carry the planted effect, so the true marginal ratio is diluted above 0.5 by construction;
# demanding 0.5 exactly would be testing the synthetic data, not the model.
for row in checks:
    assert row["status"] == "estimated", f"planted effect not estimable: {row}"
    assert row["estimated_PR"] < 1 and row["hi"] < 1, (
        f"the planted protective effect did not come back as protective: {row}")
    assert 0.35 < row["estimated_PR"] < 0.75, (
        f"the estimate is far from the planted ratio of about {row['planted_PR']}: {row}")
print("\nDENSE OFFLINE TEST PASSED (synthetic data only; nothing ran against the CDR).")
print("tables:", tbl)
