# F01 — Fitbit exposures per person-month (shared by every topic). Run once, after F00, in the same run folder.
# Reads summary tables only. Saves state/fb_month_INTERNAL.parquet (participant-level: never leaves the Workbench).
# Shows only masked aggregate summaries.
import pandas as pd
import aou_core as C
import fitneuro as FN

C.CFG.update(project="FITNEURO", version="FITNEURO-F01-2026.12.24")
if not C.CFG["cdr"]:
    C.CFG["cdr"] = (C.resolve_resource("all_of_us_cdr") or "").strip()

WEAR_MIN = 600                 # valid day: >= 10 h heart-rate minutes (same rule as F00)
SLEEP_MIN, SLEEP_MAX = 180, 960  # valid main sleep: 3-16 h asleep
TRAD_ONSET = (180, 420)        # "traditional" onset 21:00-01:00, as minutes after 18:00 (approximation of Zheng 2024)
MAX_GIB = 80

NEED = {
    "activity_summary": ["person_id", "date", "steps", "very_active_minutes", "fairly_active_minutes",
                         "lightly_active_minutes", "sedentary_minutes"],
    "heart_rate_summary": ["person_id", "date", "minute_in_zone", "min_heart_rate"],
    "sleep_daily_summary": ["person_id", "sleep_date", "is_main_sleep", "minute_asleep", "minute_in_bed",
                            "minute_deep", "minute_light", "minute_rem", "minute_awake"],
    "sleep_level": ["person_id", "sleep_date", "is_main_sleep", "start_datetime"],
}
S = {}

C.begin("F01", "Fitbit exposures per person-month")
if not C.bq_preflight():
    raise SystemExit("fix BigQuery / CDR first")


def p1():
    """Stop early if a column this cell needs is missing (metadata query, no scan cost)."""
    proj, ds = C.CFG["cdr"].split(".", 1)
    d = FN.qn(f"""SELECT table_name, column_name FROM `{proj}.{ds}.INFORMATION_SCHEMA.COLUMNS`
                WHERE table_name IN UNNEST(@t)""", [C.A("t", "STRING", list(NEED))], "schema check")
    have = d.groupby("table_name")["column_name"].apply(set).to_dict()
    miss = {t: [c for c in cols if c not in have.get(t, set())] for t, cols in NEED.items()}
    miss = {t: m for t, m in miss.items() if m}
    S["miss"] = miss
    print("all needed columns present" if not miss else f"MISSING COLUMNS: {miss}  (send this line to Claude)")


def p2():
    """Activity and heart rate: valid days -> person-month means."""
    if "activity_summary" in S["miss"] or "heart_rate_summary" in S["miss"]:
        raise RuntimeError("activity/heart-rate columns missing, see part 1")
    sql = """
    WITH hr AS (SELECT person_id, date, SUM(minute_in_zone) AS wear, MIN(min_heart_rate) AS hr_min
                FROM `{CDR}.heart_rate_summary` GROUP BY person_id, date),
    d AS (SELECT a.person_id, a.date, a.steps,
                 a.very_active_minutes + a.fairly_active_minutes AS mvpa,
                 a.lightly_active_minutes AS light, a.sedentary_minutes AS sed, hr.wear, hr.hr_min
          FROM `{CDR}.activity_summary` a JOIN hr USING (person_id, date)
          WHERE hr.wear >= @wear)
    SELECT person_id, DATE_TRUNC(date, MONTH) AS month, COUNT(*) AS n_days,
           AVG(steps) AS steps, STDDEV(steps) AS steps_sd, AVG(mvpa) AS mvpa, AVG(light) AS light,
           AVG(sed) AS sed, AVG(wear) AS wear, AVG(hr_min) AS hr_min,
           APPROX_QUANTILES(hr_min, 10)[OFFSET(1)] AS hr_min_p10
    FROM d GROUP BY person_id, month"""
    a = FN.qn(sql, [C.S("wear", "INT64", WEAR_MIN)], "activity person-month", max_gib=MAX_GIB)
    a["month"] = C.to_date(a["month"])
    S["act"] = a


def p3():
    """Main sleep: duration, stages, onset timing and night-to-night regularity -> person-month."""
    if "sleep_daily_summary" in S["miss"]:
        raise RuntimeError("sleep columns missing, see part 1")
    onset_ok = "sleep_level" not in S["miss"]
    onset_cte = """, onset AS (SELECT person_id, sleep_date, MIN(start_datetime) AS onset_dt
                   FROM `{CDR}.sleep_level` WHERE is_main_sleep GROUP BY person_id, sleep_date)""" if onset_ok else ""
    onset_join = "LEFT JOIN onset USING (person_id, sleep_date)" if onset_ok else ""
    onset_min = ("MOD(EXTRACT(HOUR FROM onset_dt) * 60 + EXTRACT(MINUTE FROM onset_dt) - 1080 + 1440, 1440)"
                 if onset_ok else "CAST(NULL AS INT64)")
    sql = f"""
    WITH s AS (SELECT person_id, sleep_date, minute_asleep, minute_in_bed, minute_deep, minute_light,
                      minute_rem, minute_awake
               FROM `{{CDR}}.sleep_daily_summary`
               WHERE is_main_sleep AND minute_asleep BETWEEN @lo AND @hi){onset_cte},
    n AS (SELECT s.*, {onset_min} AS onset_min FROM s {onset_join})
    SELECT person_id, DATE_TRUNC(sleep_date, MONTH) AS month, COUNT(*) AS n_nights,
           AVG(minute_asleep) AS sleep_min, STDDEV(minute_asleep) AS sleep_min_sd,
           AVG(SAFE_DIVIDE(minute_asleep, minute_in_bed)) AS efficiency,
           COUNTIF(minute_deep IS NOT NULL) AS n_staged,
           AVG(SAFE_DIVIDE(minute_deep, minute_asleep)) AS deep_pct,
           AVG(SAFE_DIVIDE(minute_rem, minute_asleep)) AS rem_pct,
           AVG(SAFE_DIVIDE(minute_light, minute_asleep)) AS light_pct,
           AVG(minute_awake) AS awake_min,
           AVG(onset_min) AS onset_min, STDDEV(onset_min) AS onset_sd,
           AVG(IF(onset_min BETWEEN @t0 AND @t1, 1, 0)) AS trad_onset_share
    FROM n GROUP BY person_id, month"""
    prm = [C.S("lo", "INT64", SLEEP_MIN), C.S("hi", "INT64", SLEEP_MAX),
           C.S("t0", "INT64", TRAD_ONSET[0]), C.S("t1", "INT64", TRAD_ONSET[1])]
    s = FN.qn(sql, prm, "sleep person-month", max_gib=MAX_GIB)
    s["month"] = C.to_date(s["month"])
    if not onset_ok:
        print("note: sleep_level onset not available; onset_min / onset_sd / trad_onset_share are empty")
    S["sleep"] = s


def p4():
    """Join, save, and show masked summaries."""
    m = S["act"].merge(S.get("sleep", pd.DataFrame(columns=["person_id", "month"])),
                       on=["person_id", "month"], how="outer")
    C.save_state(m, "fb_month")
    per = m.groupby("person_id").agg(months=("month", "nunique"), steps=("steps", "mean"),
                                     sleep_min=("sleep_min", "mean"), onset_sd=("onset_sd", "mean"),
                                     hr_min=("hr_min", "mean"))
    rows = [{"measure": c, "n_persons": int(per[c].notna().sum()), "p25_p50_p75": FN.pctl_safe(per[c])}
            for c in per.columns]
    C.show("T1", "Per-person means of monthly Fitbit measures", pd.DataFrame(rows),
           note=f"valid day >= {WEAR_MIN} HR min; main sleep {SLEEP_MIN}-{SLEEP_MAX} min; "
                "hr_min = lowest daily HR (resting-HR proxy, not Fitbit's RHR)")


for name, fn in [("1 schema", p1), ("2 activity", p2), ("3 sleep", p3), ("4 save", p4)]:
    C.part(name, fn)
C.end()
