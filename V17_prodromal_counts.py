##### BEGIN V17 counting cell: wearables before a Parkinson's or dementia diagnosis (TOPICS.md 17) #####
# One question decides this topic: how many people were already wearing a device in the years BEFORE their first
# diagnosis? The CDR holds the Fitbit tables and the workspace also holds a separate HealthKit release. This cell counts
# days with data in both, against each person's own diagnosis date, and fits nothing.
#
# It used to look for the word "fitbit" in dataset names only. The Fitbit tables are inside the CDR, so it would have
# printed ABANDON on a CDR with twenty wearable tables in it.
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P
import wbres as W

C.begin("V17", "Wearables before Parkinson's and dementia: counting cell")
STATE = X.ensure(X.needs(dx=["parkinson", "dementia", "alzheimer"]), globals().get("RUN_CONTROL", {}),
                 label="topic 17, wearables before diagnosis")
DX, VIS, PER = STATE["dx"], STATE["visits"], STATE["persons"]
MG = globals().get("RUN_CONTROL", {}).get("max_gib", 120)
MIN_DAYS = 30                                   # days with data inside the window for a person to be usable
WINDOW_Y = (1, 5)                               # years before the first code; the last year is left out because the
                                                # work-up has begun by then and behaviour changes with it
OUT = {}
GROUPS = (("parkinson", "Parkinson's disease", ["parkinson"]),
          ("dementia", "dementia, Alzheimer's included", ["dementia", "alzheimer"]))


def p_tables():
    """Daily tables from both sources. Minute-level tables are left out: they hold the same days at many times the
    price. The ds_ tables are copies made for the Dataset Builder."""
    skip = r"^ds_|intraday|minute|device|level|metadata|sample"
    fit = [t for t in W.find(r"activity_summary|sleep_daily_summary|heart_rate_summary", exclude=skip)
           if t.person and "healthkit" not in (t["dataset"] + t["resource"]).lower()]
    hk = [t for t in W.find(r"healthkit") if t.person]
    OUT["src"] = {"Fitbit": fit, "HealthKit": hk}
    W.show_tables("1", "Loaded tables with a person column", fit + hk)
    if hk:
        for i, t in enumerate(hk[:8]):
            W.show_columns(f"1_{i + 1}", t)
C.part("1 wearable tables", p_tables)


def p_days():
    """Days with data per person and month, one query per table, aggregated in BigQuery."""
    keep = []
    for source, tabs in OUT.get("src", {}).items():
        parts = []
        for t in tabs:
            when = t.col(r"^date$", r"^sleep_date$", r"(activity|summary|measurement|record|observation).*date",
                         r"start.*(date|time)", r"date", r"time")
            if when:
                parts.append((t, f"SELECT {t.person} AS person_id, {t.day(when)} AS d FROM {t.fq}"))
        for t, sql in parts:
            try:
                m = P.qn("SELECT person_id, DATE_TRUNC(d, MONTH) AS month, COUNT(DISTINCT d) AS days FROM (" + sql +
                         ") WHERE d IS NOT NULL GROUP BY 1, 2", [], f"days with data {t['table']}", max_gib=MG)
            except RuntimeError as exc:
                print(f"NOTE: {t.label} was not read: {str(exc)[:120]}")
                continue
            m["month"] = C.to_date(m["month"])
            m["source"] = source
            keep.append(m)
    if not keep:
        print("TOPIC 17: STOP - no wearable table could be read.")
        return
    # Tables of one source describe the same days, so take the best-covered table per person and month, not the sum.
    w = pd.concat(keep, ignore_index=True)
    w["days"] = pd.to_numeric(w["days"], errors="coerce").fillna(0)
    w = w.groupby(["source", "person_id", "month"], as_index=False)["days"].max()
    C.save_state(w, "wear_months")
    OUT["wear"] = w
    both = w.groupby("person_id")["source"].nunique().ge(2).sum()
    rows = [{"source": s, "persons": g["person_id"].nunique(),
             "days_with_data_p25_p50_p75": C.pctl(g.groupby("person_id")["days"].sum())}
            for s, g in w.groupby("source")]
    if not any(1 <= r["persons"] - both <= C.hide_max() for r in rows):
        rows.append({"source": "both", "persons": int(both), "days_with_data_p25_p50_p75": ""})
    C.show("2", "People with wearable data, and how much", pd.DataFrame(rows), counts=["persons"])
C.part("2 days with data", p_days)


def _hide_overlap(three):
    """Fitbit, HealthKit and either, for one diagnosis. Fitbit + HealthKit - either is the number with both, so when
    that, or the number with only one of them, is 1 to 20, the HealthKit figure goes, and "either" too if it must."""
    fit, hk, any_ = three
    for c in ("people_with_any_wear", "people_with_wear_before", "people_usable"):
        f, h, e = fit[c], hk[c], any_[c]
        small = [1 <= x <= C.hide_max() for x in (f + h - e, e - f, e - h)]
        if any(small):
            hk[c] = float("nan")
        if small[1]:
            any_[c] = float("nan")


def p_overlap():
    """The intersection the whole topic rests on."""
    w = OUT.get("wear")
    if w is None:
        return
    rows = []
    for key, label, keys in GROUPS:
        first = D._any_first(DX, keys)
        for source in ("Fitbit", "HealthKit", "either"):
            g = w if source == "either" else w.loc[w["source"].eq(source)]
            g = g.loc[g["person_id"].isin(first.index)].copy()
            at = g["person_id"].map(first)
            before = g.loc[g["month"] < at]
            lo, hi = at - pd.DateOffset(years=WINDOW_Y[1]), at - pd.DateOffset(years=WINDOW_Y[0])
            inside = g.loc[(g["month"] >= lo) & (g["month"] < hi)]
            days = inside.groupby(["person_id", "month"])["days"].max().groupby(level=0).sum()
            n = int((days >= MIN_DAYS).sum())
            rows.append({"diagnosis": label, "source": source, "people_with_the_code": int(len(first)),
                         "people_with_any_wear": int(g["person_id"].nunique()),
                         "people_with_wear_before": int(before["person_id"].nunique()),
                         "people_usable": n})
            if source == "either":
                OUT[key] = n
        _hide_overlap(rows[-3:])
    C.show("3", "Wearable data before the first diagnosis code", pd.DataFrame(rows),
           counts=["people_with_the_code", "people_with_any_wear", "people_with_wear_before", "people_usable"],
           partitions=[("people_with_the_code", "people_with_any_wear"),
                       ("people_with_any_wear", "people_with_wear_before"),
                       ("people_with_wear_before", "people_usable")],
           note=f"Usable means at least {MIN_DAYS} days with data between {WINDOW_Y[1]} and {WINDOW_Y[0]} years before "
                "the first code. The first code is not the onset, and a wearable owner is not a typical participant. "
                "An empty cell is hidden because a difference between rows would be 1 to 20.")
    ehr = VIS.loc[pd.to_numeric(VIS["n_visits"], errors="coerce").fillna(0) >= 1, "person_id"]
    ill = pd.concat([D._any_first(DX, k) for _, _, k in GROUPS]).index
    p = PER.loc[PER["person_id"].isin(w["person_id"]) & PER["person_id"].isin(ehr) & ~PER["person_id"].isin(ill)]
    age = P.age_at(p["birth_datetime"].values, pd.Timestamp(P.CDR_CUTOFF), p.index)
    C.show("4", "People to compare them with", pd.DataFrame([{"people_50_or_over_with_wear_ehr_and_no_diagnosis":
                                                             int((age >= 50).sum())}]),
           counts=["people_50_or_over_with_wear_ehr_and_no_diagnosis"])
C.part("3 before the diagnosis", p_overlap)


def p_decide():
    if OUT.get("wear") is None:
        return
    rows = []
    for key, label, _ in GROUPS:
        n = OUT.get(key, 0)
        rows.append({"diagnosis": label, "decision": "ABANDON: fewer than 50 usable people" if n < 50 else
                     "thin: 50 to 99, a description at most" if n < 100 else "worth a protocol"})
    C.show("5", "Decision for topic 17", pd.DataFrame(rows), counts=[],
           note="Fifty cases is five events for each of ten model parameters, the kit's floor (M13).")
    for r in rows:
        print(f"TOPIC 17, {r['diagnosis']}: {r['decision']}")
C.part("4 decision", p_decide)
C.end()
##### END V17 #####
