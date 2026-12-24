"""Third offline test: NO saved state at all, so every topic cell has to do its own extraction.

Why this exists. The other two tests pre-save the state P01 would have written, which is the screening workspace.
This one saves nothing, which is a topic's own workspace on its first run: `extract.ensure` has to resolve the
concepts and fetch the tables itself. If a cell is not genuinely standalone, it fails here and nowhere else.

It also records which queries each cell issued, and asserts that a cell never fetches a table it does not need:
a topic with no laboratory values must never touch `measurement`, which is the expensive one.

Every number is invented. Nothing here has touched the CDR. Usage: python tests/run_offline_standalone.py
"""
import os
import re
import sys
import tempfile
from collections import defaultdict

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import aou_core as C  # noqa: E402
import bqcheck  # noqa: E402
import pmcore as P  # noqa: E402

rng = np.random.default_rng(23)
N = 30_000
pid = np.arange(1, N + 1)
t0 = pd.Timestamp("2018-01-01") + pd.to_timedelta(rng.integers(0, 1200, N), "D")
TMP = tempfile.mkdtemp(prefix="pm_standalone_")

ISSUED = defaultdict(list)          # cell -> labels of the queries it ran
CURRENT = {"cell": "(setup)"}
PM_CID = {}
# Question codes and wording of the kind the first real probe returned. The last two must NOT be matched to a role.
SURVEY_QUESTIONS = {
    "sdoh_dms_1": "How often are you treated with less courtesy than other people when you go to a doctor's office?",
    "sdoh_dms_4": "How often does a doctor or nurse act as if they think you are not smart?",
    "sdoh_eds_1": "In your day-to-day life, how often are you treated with less respect than other people are?",
    "Insurance_HealthInsurance": "Are you covered by health insurance or some other kind of health care plan?",
    "ace_8": "Before you were 18, how often did a parent or adult in your home ever swear at you, insult you?",
    "other_1": "How many hours do you sleep?"}


def _concepts_for(regexes):
    """Invent source concepts whose codes match the regexes the cell asked for, so concept resolution works the
    way it does in the CDR: by code, never by a hard-coded concept ID."""
    rows, cid = [], 9_000_000
    samples = {
        r"^(K80|574)": ["K80.20", "574.00"],
        r"^(K80\.[0134]|K81|K83\.0|K85|574\.[0136]|575\.0|576\.1|577\.0)": ["K81.0", "K85.1", "574.30"],
        r"^(E11|E10|250)": ["E11.9", "250.00"], r"^(I1[0-6]|401|405)": ["I10", "401.9"],
        r"^(N18|585)": ["N18.3"], r"^(I2[0-5]|I50|410|414|428)": ["I25.10", "I50.9"],
        r"^(E66|278\.0)": ["E66.9"], r"^(F3[23]|296\.[23]|311)": ["F32.9"],
    }
    for rx in regexes:
        codes = samples.get(rx)
        if codes is None:
            # Build one code that the regex will match: take its first literal run of characters.
            lit = re.sub(r"[\\^$()\[\]{}|?*+]", "", rx.split("|")[0])[:6] or "X00"
            codes = [lit, lit + ".9"]
        for code in codes:
            cid += 1
            rows.append({"concept_id": cid, "concept_code": code, "concept_name": f"invented {code}"})
    return pd.DataFrame(rows)


def _prm(params, name, default=()):
    return next((p.value for p in params if p.name == name), default)


def _keys_param(params):
    """The set_keys a query carries, so the mock can answer with exactly those families."""
    return sorted(set(_prm(params, "key_sets")))


def _dates(frac, offset):
    s = rng.random(N) < frac
    return pid[s], t0[s] + pd.Timedelta(days=offset)


def _fake_bq(sql, params, label):
    # v9 keeps src_id in the _ext tables, not on the clinical table, so the resolver asks where it lives.
    if label.startswith("where src_id lives for"):
        t = label.split()[-1]
        return pd.DataFrame([{"table_name": f"{t}_ext", "column_name": "src_id"},
                             {"table_name": f"{t}_ext", "column_name": f"{t}_id"},
                             {"table_name": t, "column_name": f"{t}_id"}])

    ISSUED[CURRENT["cell"]].append(label)

    if label == "person":
        return pd.DataFrame({"person_id": pid,
                             "birth_datetime": pd.Timestamp("1950-01-01") + pd.to_timedelta(
                                 rng.integers(0, 20000, N), "D"),
                             "gender": rng.choice(["Female", "Male"], N),
                             "race_omop": rng.choice(["White", "Black or African American", "Asian"], N),
                             "ethnicity_omop": rng.choice(["Hispanic or Latino", "Not Hispanic or Latino"], N)})
    if label == "primary death record":
        s = rng.random(N) < 0.03
        return pd.DataFrame({"person_id": pid[s], "death_date": pd.Timestamp("2023-06-01")})
    if label == "primary consent date":
        return pd.DataFrame({"person_id": pid, "primary_consent_date": t0 - pd.Timedelta(days=10)})
    if label == "EHR visits":
        return pd.DataFrame({"person_id": pid, "first_visit": t0 - pd.Timedelta(days=1200),
                             "last_visit": t0 + pd.Timedelta(days=900),
                             "n_visits": rng.integers(1, 50, N), "n_visits_ref_year": rng.integers(0, 6, N)})

    if label == "diagnosis source concepts":
        rx = next((getattr(p, "value", "") for p in params if getattr(p, "name", "") == "rx"), "")
        inner = rx[1:-1] if rx.startswith("(") and rx.endswith(")") else rx
        return _concepts_for([r for r in P.DX.values() if r in inner] or [inner])
    if label == "procedure source concepts":
        rx = next((getattr(p, "value", "") for p in params if getattr(p, "name", "") == "rx"), "")
        inner = rx[1:-1] if rx.startswith("(") and rx.endswith(")") else rx
        return _concepts_for([r for r in P.PX.values() if r in inner] or [inner])
    if label in ("diagnosis dates", "procedure dates"):
        keys = _keys_param(params)
        out = []
        for i, k in enumerate(keys):
            people, when = _dates(0.06 + 0.01 * (i % 5), -200 + 40 * i)
            out.append(pd.DataFrame({"person_id": people, "set_key": k, "first_date": when,
                                     "last_date": when + pd.Timedelta(days=120), "n_records": 3}))
        return pd.concat(out, ignore_index=True) if out else pd.DataFrame(
            columns=["person_id", "set_key", "first_date", "last_date", "n_records"])

    if label == "RxNorm ingredients by name":
        # RxNorm files some of these under a longer name, which is how the real CDR answered.
        longer = {"insulin": "insulin glargine", "certolizumab": "certolizumab pegol"}
        names = [longer.get(n, n) for n in _prm(params, "names")]
        return pd.DataFrame({"concept_id": list(range(8_000_001, 8_000_001 + len(names))),
                             "concept_name": names})
    if label == "drug concepts per class":
        return pd.DataFrame({"set_key": _keys_param(params), "drug_concepts": 100})
    if label == "drug exposure dates":
        keys = _keys_param(params)
        out = []
        for i, k in enumerate(keys):
            people, when = _dates(0.07, -300 + 30 * i)
            out.append(pd.DataFrame({"person_id": people, "set_key": k, "first_date": when,
                                     "last_date": when + pd.Timedelta(days=500), "n_records": 5}))
        return pd.concat(out, ignore_index=True) if out else pd.DataFrame(
            columns=["person_id", "set_key", "first_date", "last_date", "n_records"])

    if label.endswith(" concepts") and label.split()[0] in P.LABS:
        key = label.split()[0]
        return pd.DataFrame({"concept_id": [7_000_001], "concept_code": P.LABS[key]["loinc"][0],
                             "concept_name": {"ast": "Aspartate aminotransferase", "alt": "Alanine aminotransferase",
                                              "platelet": "Platelet count", "hba1c": "Hemoglobin A1c",
                                              "ldl": "LDL cholesterol"}[key]})
    if label.endswith(" values") and label.split()[0] in P.LABS:
        key = label.split()[0]
        s = rng.random(N) < 0.5
        lo, hi = {"ast": (15, 140), "alt": (12, 150), "platelet": (90, 350),
                  "hba1c": (5, 12), "ldl": (60, 240)}[key]
        return pd.DataFrame({"person_id": pid[s], "d": t0[s] + pd.Timedelta(days=30),
                             "v": rng.uniform(lo, hi, s.sum())})

    if label == "PM concepts by LOINC code":
        rows = []
        for cid, (item, spec) in enumerate(P.PM_ITEMS.items(), start=6_000_001):
            PM_CID[item] = cid
            rows.append({"concept_id": cid, "concept_code": spec["loinc"][0], "concept_name": item})
        return pd.DataFrame(rows)
    if label == "measurement concepts by name":
        return pd.DataFrame(columns=["concept_id", "concept_name"])
    if label == "enrolment physical measurements":
        # cid has to be the concept_id the concept query above handed back, because pm_wide joins on it: that
        # join is how a measurement becomes "waist" rather than a number with no name.
        rows = []
        for item, spec in P.PM_ITEMS.items():
            mid = {"sbp": 127, "dbp": 79, "bmi": 28, "waist": 96, "hip": 104, "height": 170, "weight": 80}.get(
                item, (spec["lo"] + spec["hi"]) / 2)
            rows.append(pd.DataFrame({"person_id": pid, "pm_date": t0, "cid": PM_CID.get(item, 0),
                                      "value_mean": rng.normal(mid, max(mid * 0.05, 1), N), "n_readings": 3}))
        return pd.concat(rows, ignore_index=True)

    if label == "survey answers":
        # The columns SURVEY_SQL really returns (no question text), and real-looking codes: a skip is a concept code.
        out = []
        for code in _prm(params, "qcodes"):
            s = rng.random(N) < 0.7
            ans = rng.choice(["Never", "Rarely", "Sometimes", "Most of the time", "PMI: Skip"], s.sum())
            out.append(pd.DataFrame({"person_id": pid[s], "question_code": code,
                                     "answer_code": np.where(ans == "PMI: Skip", "PMI_Skip", "a_code"), "answer": ans,
                                     "first_date": t0[s] + pd.Timedelta(days=60)}))
        return pd.concat(out, ignore_index=True)

    if label == "table list":
        return pd.DataFrame({"table_name": ["person", "condition_occurrence", "specimen", "activity_summary"],
                             "ddl": ""})
    if label == "measurement src_id patterns":
        return pd.DataFrame({"src_pattern": ["Staff Portal: HealthPro", "EHR site #"], "persons": [500_000, 12]})
    if label == "survey inventory":
        return pd.DataFrame([{"question_code": c, "question": q, "answer_code": a, "answer": a, "persons": n}
                             for c, q in SURVEY_QUESTIONS.items() for a, n in (("x", 5000), ("y", 9))])

    # The genomic and biospecimen cells discover their own tables.
    if label in ("datasets", "project datasets"):
        return pd.DataFrame({"schema_name": ["C2025Q4R6", "C_V9_R3_aou_biospecimen", "C_V9_R3_aou_local_ancestry",
                                             "C_V9_R3_aou_cognitive", "C_V9_R3_aou_srwgs"]})
    if label.startswith("tables in"):
        d = label.split()[-1]
        if "local_ancestry" in d:
            return pd.DataFrame({"table_name": ["flare_participant_manifest"], "row_count": [329756]})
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
        # The OMOP shape the probe found in this CDR: `specimen` in the CDR dataset itself, with specimen_date
        # rather than a collection_date column. The other suites cover the availability-flag shape.
        return pd.DataFrame([{"table_name": "specimen", "column_name": c, "data_type": "STRING"} for c in
                             ("specimen_id", "person_id", "specimen_concept_id",
                              "specimen_type_concept_id", "specimen_date", "specimen_source_value")])
    if label in ("biospecimen metadata", "biospecimen availability"):
        s = rng.random(N) < 0.45
        kinds = rng.choice(["pst_plasma_availability", "serum_availability", "dna_availability"], s.sum())
        return pd.DataFrame({"person_id": pid[s], "sample_type": kinds, "flag": "Yes",
                             "collection_date": t0[s] + pd.to_timedelta(rng.integers(-1800, 200, s.sum()), "D")})
    return pd.DataFrame()


RUN_CONTROL = {"new_run": False, "pm_src_rx": r"^PPI", "ehr_src_rx": r"^EHR site", "max_gib": 1}
CELLS = ("V01_cholecystectomy", "V02_postop_opioid_counts", "V03_fnd_counts", "V05_ms_cardiometabolic",
         "V09_fib4_gap", "V10_zoster_phn", "V11_derm_neuropathy", "V15_sickle_trait_counts",
         "V17_prodromal_counts", "V21_glp1_vs_sglt2", "V23_penetrance_counts", "V25_ibd_delay",
         "V26_sglt2_vs_dpp4", "V27_discrimination", "V29_central_obesity",
         "V34_biospecimen", "V36_apoe_counts", "V37_slc16a11_counts")

# Cells whose topic needs no laboratory value and no physical measurement must never query `measurement`.
NO_MEASUREMENT = {"V01_cholecystectomy", "V02_postop_opioid_counts", "V03_fnd_counts", "V05_ms_cardiometabolic",
                  "V10_zoster_phn", "V11_derm_neuropathy", "V15_sickle_trait_counts", "V17_prodromal_counts",
                  "V21_glp1_vs_sglt2", "V25_ibd_delay", "V26_sglt2_vs_dpp4", "V34_biospecimen",
                  "V36_apoe_counts", "V37_slc16a11_counts"}
MEASUREMENT_LABELS = tuple(f"{k} values" for k in P.LABS) + ("enrolment physical measurements",
                                                             "measurement concepts by name")

fails = []
for cell in CELLS:
    # A fresh run folder per cell: nothing saved, which is what a new workspace looks like.
    run = tempfile.mkdtemp(prefix=f"{cell}_", dir=TMP)
    C.CFG.update(project="PM-STANDALONE", version="test", run_dir=run, hide_max=20,
                 cdr="testproject.C2025Q4R6", q_override=bqcheck.checked(_fake_bq))
    C.STATE["run"] = None
    C.STATE["failed"] = []
    CURRENT["cell"] = cell
    print(f"\n=========== {cell} ===========")
    exec(compile(open(os.path.join(ROOT, f"{cell}.py")).read(), cell, "exec"),
         {"RUN_CONTROL": RUN_CONTROL, "CODE_HASH": "test", "__name__": "__main__"})
    fails += [f"{cell}: {f}" for f in C.STATE["failed"]]

# The screening path exactly as the runner takes it: P00, P01, P02 in one run folder, then P01 again. No suite ran P01
# before 2026-12-24, so its three broken queries were first executed in the Workbench.
run = tempfile.mkdtemp(prefix="screening_", dir=TMP)
C.CFG.update(run_dir=run)
C.STATE["run"], C.STATE["failed"] = None, []
P.SRC_CACHE.clear()
for cell, tag in (("P00_probe", "P00"), ("P01_extract", "P01"), ("P02_counts", "P02"), ("P01_extract", "P01 again")):
    CURRENT["cell"] = tag
    print(f"\n=========== {tag} ===========")
    exec(compile(open(os.path.join(ROOT, f"{cell}.py")).read(), cell, "exec"),
         {"RUN_CONTROL": {**RUN_CONTROL, "new_run": tag == "P00"}, "CODE_HASH": "test", "__name__": "__main__"})
fails += [f"screening: {f}" for f in C.STATE["failed"]]
again = ISSUED.get("P01 again", [])
assert not again, f"P01 queried again what it had already saved: {again}"
assert "drug exposure dates" in ISSUED["P01"] and "procedure dates" in ISSUED["P01"], "P01 skipped a table"
roles = C.load_state("survey_roles", internal=False)
assert not roles["question_code"].isin(["ace_8", "other_1"]).any(), "a question about something else took a role"
assert set(roles.loc[roles["role"].eq("discrim_hc"), "question_code"]) == {"sdoh_dms_1", "sdoh_dms_4"}, roles
dc = C.load_state("drug_concepts", internal=False)
assert {"insulin glargine", "certolizumab pegol"} <= set(dc["ingredient"]), "a longer RxNorm name was missed"
bqcheck.assert_masked(os.path.join(run, "tables"))

# Shapes the real CDR returned that the synthetic people did not have.
who = pd.DataFrame({"person_id": [1, 2, 3], "race_omop": ["White", "None Indicated", "Asian"],
                    "ethnicity_omop": ["Not Hispanic or Latino", "Hispanic or Latino", "PMI: Skip"]})
import designs as D  # noqa: E402
got = D.race_ethnicity_series([1, 2, 3], who).tolist()
assert got == ["White", "Hispanic or Latino", "Asian"], f"race and Hispanic origin are mislabelled: {got}"

# History is what came before the index date, and age reaches the model when it is only named as numeric.
dxs = pd.DataFrame({"person_id": [1, 2], "set_key": "dm",
                    "first_date": pd.to_datetime(["2019-01-01", "2021-01-01"])})
ppl = pd.DataFrame({"person_id": [1, 2], "birth_datetime": pd.Timestamp("1960-01-01"), "gender": "Female"})
cv = D.covariates([1, 2], ppl, dxs, index=pd.Series(pd.Timestamp("2020-01-01"), index=[1, 2]))
assert cv["hx_dm"].tolist() == [1, 0], "a diagnosis after the index date was counted as history"
assert "age" in C.design(pd.DataFrame({"age": [1., 2.], "x": [0, 1]}), ["x"], numeric=["age"])[1], "age was dropped"

print("\n--- queries each cell issued on its own")
for cell in CELLS:
    labels = ISSUED.get(cell, [])
    print(f"{cell:34s} {len(labels):3d}  {', '.join(sorted(set(labels)))[:96]}")

leaked = {c: [l for l in ISSUED.get(c, []) if l in MEASUREMENT_LABELS] for c in NO_MEASUREMENT}
leaked = {c: v for c, v in leaked.items() if v}

print("\n--- results")
print(f"failed parts: {fails or 'none'}")
assert not fails, f"parts failed: {fails}"
assert all(ISSUED.get(c) for c in CELLS), "a cell issued no query at all, so it cannot have extracted anything"
assert not leaked, f"a cell queried the measurement table without needing it: {leaked}"
print("\nSTANDALONE OFFLINE TEST PASSED: every cell extracted what it needed with no prior state,")
print("and no cell touched the measurement table without needing it.")
