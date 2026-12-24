"""fitneuro.py — shared definitions and helpers for the Fitbit x neurology cells (F02, T1-T5).
Upload next to aou_core.py. Code lists are ICD-10-CM / ICD-9-CM source-code regexes on concept.concept_code.
Every list here must be checked (Gemini source pack + Claude) before results are reported."""
import numpy as np
import pandas as pd

# Outcomes and comorbidities (first match wins inside one SQL CASE, so order specific -> general)
DX = {
    "migraine":   r"^(G43|346)",
    "parkinson":  r"^(G20|332\.0)",
    "dementia":   r"^(F01|F02|F03|G30|G31\.0|G31\.83|290|294\.1|331\.0|331\.1|331\.82)",
    "mci":        r"^(G31\.84|331\.83)",
    "dpn":        r"^(E11\.4|E10\.4|E13\.4|250\.6|357\.2)",
    "stroke":     r"^(I63|I61|433\.[0-9]1|434\.[0-9]1)",
    "epilepsy":   r"^(G40|345)",
    "ms":         r"^(G35|340)",
    "osa":        r"^(G47\.33|327\.23)",
    "insomnia":   r"^(G47\.0|F51\.0|327\.0|780\.52)",
    "t2d":        r"^(E11|250\.[0-9][02])",
    "htn":        r"^(I1[0-6]|40[1-5])",
    "depression": r"^(F32|F33|296\.2|296\.3|311)",
    "anxiety":    r"^(F41|300\.0)",
    "af":         r"^(I48|427\.31)",
    "ckd":        r"^(N18|585)",
    "lipid":      r"^(E78|272)",
    "headache_other": r"^(G44|R51|784\.0)",
}
# Drug ingredients (RxNorm ingredient names in drug_era), for outcome tiers and exclusions
RX = {
    "migraine_rx": r"(sumatriptan|rizatriptan|zolmitriptan|eletriptan|naratriptan|almotriptan|frovatriptan|"
                   r"erenumab|fremanezumab|galcanezumab|eptinezumab|ubrogepant|rimegepant|atogepant|lasmiditan)",
    "pd_rx":       r"(levodopa|carbidopa|pramipexole|ropinirole|rotigotine|rasagiline|selegiline|safinamide|"
                   r"entacapone|opicapone|amantadine)",
    "dementia_rx": r"(donepezil|rivastigmine|galantamine|memantine|lecanemab|donanemab|aducanumab)",
}


def window_exposure(fbm, idx, start_col, end_col, cols, min_days=90, day_col="n_days"):
    """Per-person exposure over months [start, end]: day-weighted mean of each monthly column.
    fbm: F01 person-month table. idx: person_id + start/end dates. Returns person_id + cols + days_in_window."""
    m = fbm.merge(idx[["person_id", start_col, end_col]], on="person_id", how="inner")
    m = m.loc[(m["month"] >= m[start_col].values.astype("datetime64[M]")) & (m["month"] <= m[end_col])]
    w = m[day_col].fillna(0).astype(float)
    out = {"days_in_window": m.assign(_w=w).groupby("person_id")["_w"].sum()}
    for c in cols:
        ok = m[c].notna() & (w > 0)
        num = (m.loc[ok, c].astype(float) * w[ok]).groupby(m.loc[ok, "person_id"]).sum()
        den = w[ok].groupby(m.loc[ok, "person_id"]).sum()
        out[c] = num / den
    r = pd.DataFrame(out).reset_index().rename(columns={"index": "person_id"})
    return r.loc[r["days_in_window"] >= min_days]


def quartile(s, labels=("Q1", "Q2", "Q3", "Q4")):
    return pd.qcut(s, 4, labels=list(labels)).astype(object).fillna("missing").astype(str)


def first_after(dx, key, F, col, strict=True):
    """First date of records[key] after F[col], per person. records: F02 dx or rx table (person_id, key, date)."""
    d = dx.loc[dx["key"].eq(key), ["person_id", "date"]].merge(F[["person_id", col]], on="person_id")
    d = d.loc[d["date"] > d[col]] if strict else d.loc[d["date"] >= d[col]]
    return d.groupby("person_id")["date"].min()


def any_before(dx, key, F, col):
    """Persons with any records[key] on or before F[col]."""
    d = dx.loc[dx["key"].eq(key), ["person_id", "date"]].merge(F[["person_id", col]], on="person_id")
    return set(d.loc[d["date"] <= d[col], "person_id"])


def index_from_months(fbm, k_days=180, day_col="n_days"):
    """Index = last day of the month in which the cumulative valid-day count reaches k_days.
    Returns person_id, first_month, index_date (persons who never reach k_days are dropped)."""
    m = fbm.loc[fbm[day_col].fillna(0) > 0, ["person_id", "month", day_col]].sort_values(["person_id", "month"])
    m["cum"] = m.groupby("person_id")[day_col].cumsum()
    first = m.groupby("person_id")["month"].min().rename("first_month")
    hit = m.loc[m["cum"] >= k_days].groupby("person_id")["month"].min()
    out = pd.concat([first, (hit + pd.offsets.MonthEnd(0)).rename("index_date")], axis=1).dropna()
    return out.reset_index()


def nearest_before(rec, F, col, value, days=730):
    """Value of the record nearest before F[col] within `days` (e.g. BMI). Returns a Series by person_id."""
    m = rec.merge(F[["person_id", col]], on="person_id")
    m = m.loc[(m["date"] <= m[col]) & (m["date"] >= m[col] - pd.Timedelta(days=days))]
    return m.sort_values("date").groupby("person_id")[value].last()


def visits_prior_year(visits, F, col):
    """Visit-days in the calendar year before the index year plus the index year (approximate 1-y capture)."""
    m = visits.merge(F[["person_id", col]], on="person_id")
    y = m[col].dt.year
    k = m["year"].astype(int).between(y - 1, y)
    return m.loc[k].groupby("person_id")["n_visit_days"].sum()


def first_visit_year(visits):
    return visits.groupby("person_id")["year"].min().astype(int)


# -----------------------------------------------------------------------------
# Guards for gaps in the shipped aou_core.py (kit copy of 2026-12-16, commit 55676af):
# it does not normalize BigQuery nullable dtypes in q(), and death_dates() stops when a person has more than
# one primary death record. These wrappers fix that here without changing the shared kit.
# -----------------------------------------------------------------------------
def normalize(df):
    """BigQuery dtypes -> plain pandas: Int64 -> int64 (float64 if NA), boolean -> bool/object, dbdate -> datetime64."""
    if df is None:
        return df
    out = df.copy()
    for c in out.columns:
        dt = str(out[c].dtype)
        if dt in ("Int64", "Int32", "Int16", "Int8"):
            out[c] = out[c].astype("float64") if out[c].isna().any() else out[c].astype("int64")
        elif dt == "Float64":
            out[c] = out[c].astype("float64")
        elif dt == "boolean":
            out[c] = out[c].astype(object) if out[c].isna().any() else out[c].astype(bool)
        elif dt in ("dbdate", "dbtime") or dt.startswith("datetime64[ns,") or dt.startswith("datetime64[us"):
            out[c] = __import__("aou_core").to_date(out[c]).values
    return out


def qn(sql, prms=(), label="query", max_gib=None):
    """aou_core.q + normalize()."""
    import aou_core as C
    return normalize(C.q(sql, prms, label, max_gib=max_gib))


def death_dates_earliest():
    """person_id -> earliest death_date among primary death records (no stop on duplicates)."""
    d = qn("SELECT person_id, death_date FROM `{CDR}.aou_death` WHERE primary_death_record = TRUE", [],
           "primary death record (earliest)")
    import aou_core as C
    d["death_date"] = C.to_date(d["death_date"])
    n_dup = int(d["person_id"].duplicated().sum())
    if n_dup:
        print(f"note: {n_dup} extra primary death rows; earliest date kept")
    return d.groupby("person_id")["death_date"].min()


def num(s):
    """Any numeric-like Series -> float64 numpy array with NaN (safe for Int64 with NA)."""
    return pd.to_numeric(pd.Series(s), errors="coerce").astype("float64").to_numpy()


def pctl_safe(s, ps=(25, 50, 75)):
    """aou_core.pctl, blank when 20 or fewer non-missing values (a percentile of a small group is near a person)."""
    import aou_core as C
    s = pd.to_numeric(pd.Series(s), errors="coerce").dropna()
    return "" if len(s) <= C.hide_max() else C.pctl(s, ps)


def map_dates(keys, ser):
    """keys.map(ser) for a date Series that may be empty -> datetime64 column."""
    import aou_core as C
    if ser is None or len(ser) == 0:
        return pd.Series(pd.NaT, index=keys.index, dtype="datetime64[ns]")
    return C.to_date(keys.map(ser)).set_axis(keys.index)
