"""Offline test: synthetic data (no participant data), BigQuery mocked. Runs F00-F02 with BigQuery-like nullable
dtypes, then T1-T5 on synthetic state with planted effects. Usage: python tests/run_offline.py"""
import os, sys, runpy, tempfile
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import aou_core as C

rng = np.random.default_rng(11)
N = 6000
pid = np.arange(1, N + 1)
months = pd.date_range("2018-01-01", periods=60, freq="MS")
start = rng.integers(0, 24, N); length = rng.integers(3, 36, N)
osd = rng.gamma(4, 15, N); stp = rng.normal(7500, 2500, N).clip(500)
birth = pd.Timestamp("1945-01-01") + pd.to_timedelta(rng.integers(0, 20000, N), "D")
sex = rng.choice(["Female", "Male"], N, p=[.6, .4])
rows = []
for i, p in enumerate(pid):
    for m in months[start[i]: start[i] + length[i]]:
        rows.append((p, m, int(rng.integers(12, 31)), int(rng.integers(10, 31))))
fbm = pd.DataFrame(rows, columns=["person_id", "month", "n_days", "n_nights"])
ix = fbm["person_id"].values - 1
fbm["steps"] = stp[ix] + rng.normal(0, 800, len(fbm)); fbm["mvpa"] = (stp[ix] / 300 + rng.normal(0, 5, len(fbm))).clip(0)
fbm["sed"] = rng.normal(600, 90, len(fbm)); fbm["light"] = rng.normal(200, 40, len(fbm))
fbm["hr_min"] = rng.normal(58, 6, len(fbm)); fbm["onset_sd"] = osd[ix] + rng.normal(0, 5, len(fbm))
fbm["trad_onset_share"] = np.clip(0.9 - osd[ix] / 200, 0, 1); fbm["sleep_min"] = rng.normal(420, 45, len(fbm))
fbm["deep_pct"] = rng.normal(.15, .03, len(fbm))
first_m = months[start]
idx = first_m + pd.to_timedelta(240, "D")

def ev(rate, key, scale=365):
    t = np.minimum(rng.exponential(1 / rate) * scale, 30000)
    d = pd.DataFrame({"person_id": pid, "key": key, "date": idx + pd.to_timedelta(t, "D")})
    return pd.concat([d, d.assign(date=d["date"] + pd.Timedelta(days=45))])

age_idx = (idx - birth).days / 365.25
dx = pd.concat([
    ev(0.02 * np.exp(0.4 * (osd - 60) / 30), "migraine"),
    ev(0.004 * np.exp(0.08 * (age_idx - 60)) * np.exp(0.3 * (osd - 60) / 30), "dementia"),
    ev(0.003 * np.exp(0.07 * (age_idx - 60)), "parkinson"),
    ev(0.006 * np.exp(0.05 * (age_idx - 60)), "stroke"),
    ev(0.03, "depression"),
])
t2d = rng.choice(pid, 1500, replace=False)
dpn = ev(0.05 * np.exp(-0.25 * (stp - 7500) / 1000), "dpn"); dpn = dpn.loc[dpn["person_id"].isin(t2d)]
dx = pd.concat([dx, dpn, pd.DataFrame({"person_id": t2d, "key": "t2d", "date": pd.Timestamp("2016-01-01")}),
                pd.DataFrame({"person_id": rng.choice(pid, 2500), "key": rng.choice(["htn", "anxiety", "osa", "insomnia", "lipid", "af"], 2500),
                              "date": pd.Timestamp("2015-06-01")})])
dx = dx.loc[dx["date"] < "2023-10-01"]
# PD cases: steps decline in the 3 years before dx
pdd = dx.loc[dx["key"].eq("parkinson")].groupby("person_id")["date"].min()
for p, d in pdd.items():
    k = fbm["person_id"].eq(p)
    rel = (d - fbm.loc[k, "month"]).dt.days / 365.25
    fbm.loc[k, "steps"] -= (np.clip(3 - rel, 0, 3) * 600).values
rx = pd.DataFrame({"person_id": rng.choice(pid, 400), "key": "migraine_rx", "date": pd.Timestamp("2021-06-01")})
visits = pd.DataFrame([(p, y, int(rng.integers(1, 10)), pd.Timestamp(f"{y}-12-15")) for p in pid for y in range(2013, 2024)],
                      columns=["person_id", "year", "n_visit_days", "last_visit"])
demo = pd.DataFrame({"person_id": pid, "birth_datetime": birth, "sex_at_birth": sex,
                     "race": rng.choice(["White", "Black or African American", "None of these"], N),
                     "ethnicity": rng.choice(["Not Hispanic or Latino", "Hispanic or Latino"], N)})
bmi = pd.DataFrame({"person_id": pid, "date": pd.Timestamp("2018-06-01"), "bmi": rng.normal(28, 5, N)})
death = pd.DataFrame({"person_id": [1, 2], "death": [pd.Timestamp("2021-01-01")] * 2})

tmp = tempfile.mkdtemp()
os.chdir(ROOT)
C.CFG.update(cdr="proj.ds", run_dir=os.path.join(tmp, "run"))

# ---- F00-F02 with mocked BigQuery returning nullable dtypes ----
def bq(df):
    df = df.copy()
    for c in df.columns:
        if pd.api.types.is_integer_dtype(df[c]): df[c] = df[c].astype("Int64")
    return df
sch = {"activity_summary": ["person_id", "date", "steps", "very_active_minutes", "fairly_active_minutes", "lightly_active_minutes", "sedentary_minutes"],
       "heart_rate_summary": ["person_id", "date", "zone_name", "minute_in_zone", "min_heart_rate"],
       "sleep_daily_summary": ["person_id", "sleep_date", "is_main_sleep", "minute_asleep", "minute_in_bed", "minute_deep", "minute_light", "minute_rem", "minute_awake"],
       "sleep_level": ["person_id", "sleep_date", "is_main_sleep", "level", "start_datetime", "duration_in_min"]}
SCH = pd.DataFrame([(t, c, "X") for t, cs in sch.items() for c in cs], columns=["table_name", "column_name", "data_type"])
def ov(sql, prms, label):
    if "schema" in label: return SCH
    if label == "fitbit valid days":
        g = fbm.groupby("person_id").agg(first_valid=("month", "min"), last_valid=("month", "max"), n_valid=("n_days", "sum")).reset_index()
        g["day_k"] = g["first_valid"] + pd.Timedelta(days=200); g.loc[g["n_valid"] < 180, "day_k"] = pd.NaT
        return bq(g)
    if label == "person birth": return demo[["person_id", "birth_datetime"]]
    if label == "neuro outcomes first dx":
        g = dx.groupby(["person_id", "key"])["date"].agg(["min", "nunique"]).reset_index()
        return bq(g.rename(columns={"key": "outcome", "min": "first_dx", "nunique": "n_dates"}))
    if label == "sleep coverage": return bq(pd.DataFrame({"n_ge_k_nights": [100], "n_any_night": [200]}))
    if label == "activity person-month": return bq(fbm.drop(columns=["n_nights", "onset_sd", "trad_onset_share", "sleep_min", "deep_pct"]))
    if label == "sleep person-month": return bq(fbm[["person_id", "month", "n_nights", "onset_sd", "trad_onset_share", "sleep_min", "deep_pct"]])
    if label == "demographics": return demo
    if label == "dx dates": return dx
    if label == "rx dates": return rx
    if label == "visits per year": return bq(visits)
    if label == "bmi": return bmi
    if label == "primary consent date": return pd.DataFrame({"person_id": pid, "primary_consent_date": pd.Timestamp("2018-01-01")})
    if label.startswith("primary death record"):
        return pd.DataFrame({"person_id": [1, 2, 2], "death_date": [pd.Timestamp("2021-01-01"), pd.Timestamp("2021-01-01"), pd.Timestamp("2021-03-01")]})
    raise KeyError(label)
C.CFG["q_override"] = ov
fails = []
for f in ["F00_feasibility.py", "F01_fitbit_exposures.py", "F02_covariates_outcomes.py",
          "T1_migraine.py", "T2_parkinson.py", "T3_dementia.py", "T4_neuropathy.py", "T5_stroke.py"]:
    print(f"\n################ {f} ################")
    C.STATE["failed"] = []
    runpy.run_path(os.path.join(ROOT, f), run_name="__main__")
    fails += C.STATE["failed"]
print("\nOFFLINE TEST:", "ALL PARTS RAN" if not fails else f"FAILED PARTS: {fails}")
sys.exit(1 if fails else 0)
