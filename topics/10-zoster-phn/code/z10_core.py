"""z10_core.py - topic 10: extraction, cohort, outcome, gates, estimators and disclosure control.

Order of work: z10_config.py holds every definition, this file holds what is done with them, RUN_Z10.py runs it.
Shared code used: aou_core.py only (query wrapper, design matrix, suppression, table writer). Nothing here falls back
to invented data: a missing input stops the run (register M27).
"""
import hashlib
import json
import re
import shutil

import numpy as np
import pandas as pd
from scipy import stats

import aou_core as C
import z10_config as K

DAY = pd.Timedelta(days=1)


class Stop(Exception):
    """A gate said no. The run ends cleanly with the reason; nothing after it is computed."""


# ====================================================================================================== SQL
# Everything after the first query is limited to people with a zoster code, inside BigQuery.
CONCEPT_SQL = """
SELECT concept_id, vocabulary_id, concept_code, concept_name FROM `{CDR}.concept`
WHERE vocabulary_id IN ('ICD9CM', 'ICD10CM') AND REGEXP_CONTAINS(concept_code, @rx)"""
INGREDIENT_SQL = """
SELECT concept_id, LOWER(concept_name) AS ingredient FROM `{CDR}.concept`
WHERE vocabulary_id = 'RxNorm' AND concept_class_id = 'Ingredient' AND standard_concept = 'S'
  AND LOWER(concept_name) IN UNNEST(@names)"""
COLUMNS_SQL = """
SELECT table_name, column_name FROM `{CDR}`.INFORMATION_SCHEMA.COLUMNS WHERE table_name IN UNNEST(@tables)"""
ZP = """z AS (SELECT DISTINCT person_id FROM `{CDR}.condition_occurrence`
              WHERE condition_source_concept_id IN UNNEST(@zids))"""
ZOSTER_SQL = """
SELECT DISTINCT c.person_id, c.condition_start_date AS d, c.condition_source_concept_id AS cid,
       {SRC} AS src_id, t.concept_name AS type_name
FROM `{CDR}.condition_occurrence` c
{SRC_JOIN}
LEFT JOIN `{CDR}.concept` t ON t.concept_id = c.condition_type_concept_id
WHERE c.condition_source_concept_id IN UNNEST(@zids)"""
DX_SQL = "WITH " + ZP + """
SELECT DISTINCT e.person_id, e.d, e.cid FROM (
  SELECT person_id, condition_start_date AS d, condition_source_concept_id AS cid
  FROM `{CDR}.condition_occurrence` WHERE condition_source_concept_id IN UNNEST(@dids)
  UNION ALL
  SELECT person_id, observation_date AS d, observation_source_concept_id AS cid
  FROM `{CDR}.observation` WHERE observation_source_concept_id IN UNNEST(@dids)
) e JOIN z ON z.person_id = e.person_id"""
# One scan of drug_exposure: named ingredients keep their product name and route, every other drug is only a date.
DRUG_SQL = "WITH " + ZP + """,
k AS (SELECT DISTINCT ancestor_concept_id AS ing, descendant_concept_id AS cid
      FROM `{CDR}.concept_ancestor` WHERE ancestor_concept_id IN UNNEST(@ings))
SELECT DISTINCT x.person_id, x.drug_exposure_start_date AS d, k.ing,
       CASE WHEN k.ing IS NULL THEN NULL ELSE n.concept_name END AS drug_name,
       CASE WHEN k.ing IS NULL THEN NULL ELSE r.concept_name END AS route_name,
       t.concept_name AS type_name
FROM `{CDR}.drug_exposure` x
JOIN z ON z.person_id = x.person_id
LEFT JOIN k ON k.cid = x.drug_concept_id
LEFT JOIN `{CDR}.concept` n ON n.concept_id = x.drug_concept_id
LEFT JOIN `{CDR}.concept` r ON r.concept_id = x.route_concept_id
LEFT JOIN `{CDR}.concept` t ON t.concept_id = x.drug_type_concept_id"""
VISIT_SQL = "WITH " + ZP + """
SELECT DISTINCT v.person_id, v.visit_start_date AS d, n.concept_name AS visit_name
FROM `{CDR}.visit_occurrence` v JOIN z ON z.person_id = v.person_id
LEFT JOIN `{CDR}.concept` n ON n.concept_id = v.visit_concept_id"""
PERSON_SQL = "WITH " + ZP + """
SELECT p.person_id, p.birth_datetime, r.concept_name AS race, e.concept_name AS ethnicity, s.concept_name AS sex
FROM `{CDR}.person` p JOIN z ON z.person_id = p.person_id
LEFT JOIN `{CDR}.concept` r ON r.concept_id = p.race_concept_id
LEFT JOIN `{CDR}.concept` e ON e.concept_id = p.ethnicity_concept_id
LEFT JOIN `{CDR}.concept` s ON s.concept_id = p.{SEXCOL}"""
SURVEY_SQL = "WITH " + ZP + """
SELECT DISTINCT o.person_id, q.concept_code AS question, a.concept_name AS answer, o.observation_date AS d
FROM `{CDR}.observation` o JOIN z ON z.person_id = o.person_id
JOIN `{CDR}.concept` q ON q.concept_id = o.observation_source_concept_id
LEFT JOIN `{CDR}.concept` a ON a.concept_id = o.value_source_concept_id
WHERE q.concept_code IN UNNEST(@qcodes) AND COALESCE(o.value_source_concept_id, 0) != 2000000010"""
# The CDR's own area table, already linked by the programme; no outside data is joined.
ZIP_SQL = "WITH " + ZP + """
SELECT o.person_id, AVG(CAST(m.deprivation_index AS FLOAT64)) AS deprivation
FROM `{CDR}.observation` o JOIN z ON z.person_id = o.person_id
JOIN `{CDR}.concept` q ON q.concept_id = o.observation_source_concept_id
JOIN `{CDR}.zip3_ses_map` m ON LPAD(CAST(m.zip3 AS STRING), 3, '0') = SUBSTR(o.value_as_string, 1, 3)
WHERE q.concept_code = 'StreetAddress_PIIZIP'
GROUP BY 1"""


# ====================================================================================================== extraction
def cached(sql, prms, label, max_gib=None, refresh=False):
    """One query, kept in the run's cache inside the workspace so that a restart does not pay twice. The key covers
    the CDR, the SQL and the parameters, so a changed definition is never answered from an old result."""
    key = hashlib.sha256(repr((C.CFG["cdr"], sql, [(p.name, p.typ, p.value) for p in prms])).encode()).hexdigest()[:16]
    name = f"q_{re.sub('[^a-z0-9]+', '_', label.lower())}_{key}"
    if not refresh:
        d = C.load_state(name, required=False)
        if d is not None:
            print(f"   {label}: reused from the cache, nothing queried")
            return d
    d = C.q(sql, prms, label, max_gib=max_gib)
    C.save_state(d, name)
    return d


def dry_gib(sql, prms):
    """What BigQuery says the query would scan. Costs nothing."""
    if C.CFG.get("q_override"):
        return float(C.CFG.get("dry_override", 0.1))
    bigquery = C._bq()
    bp = [bigquery.ArrayQueryParameter(p.name, p.typ, p.value) if p.array else
          bigquery.ScalarQueryParameter(p.name, p.typ, p.value) for p in prms]
    job = C._client().query(sql.replace("{CDR}", C.CFG["cdr"]), job_config=bigquery.QueryJobConfig(
        query_parameters=bp, dry_run=True, use_query_cache=False))
    return int(job.total_bytes_processed or 0) / 1024 ** 3


def resolve():
    """Code lists and columns, resolved inside this CDR. Returns a dict; raises Stop when the phenotype or the
    outcome cannot be built."""
    rx = "|".join([K.ZOSTER_RX] + [v["rx"] for v in K.DX.values()])
    con = C.q(CONCEPT_SQL, [C.S("rx", "STRING", rx)], "source codes")
    con["concept_id"] = con["concept_id"].astype("int64")
    con["concept_code"], con["concept_name"] = con["concept_code"].astype(str), con["concept_name"].astype(str)

    # zoster: every B02*/053* code in the CDR, matched to the list
    zc = con.loc[con["concept_code"].str.contains(K.ZOSTER_RX, regex=True)].copy()
    spec = {(v, c): (role, typ, nm) for v, c, role, typ, nm in K.ZOSTER}
    look = [spec.get((v, c)) for v, c in zip(zc["vocabulary_id"], zc["concept_code"])]
    zc["role"] = [s[0] if s else "unlisted" for s in look]
    zc["compl"] = [s[1] if s else "none" for s in look]
    zc["name_ok"] = [bool(s) and bool(re.search(s[2], n, re.I)) for s, n in zip(look, zc["concept_name"])]
    zc.loc[~zc["name_ok"], "role"] = "unlisted"          # a listed code under an unexpected name is not used either
    got = set(zip(zc.loc[zc["name_ok"], "vocabulary_id"], zc.loc[zc["name_ok"], "concept_code"]))
    if not K.ZOSTER_MUST <= got:
        raise Stop(f"zoster codes missing from this CDR or under another name: {sorted(K.ZOSTER_MUST - got)}")

    fam = []
    for key, v in K.DX.items():
        m = con.loc[con["concept_code"].str.contains(v["rx"], regex=True)]
        voc, code, name_rx = v["anchor"]
        a = m.loc[m["vocabulary_id"].eq(voc) & m["concept_code"].eq(code), "concept_name"]
        ok = len(a) > 0 and bool(re.search(name_rx, a.iloc[0], re.I))
        fam.append({"family": key, "source_codes": len(m), "anchor": f"{voc} {code}",
                    "anchor_name_in_cdr": a.iloc[0] if len(a) else "NOT FOUND", "name_ok": ok, "ids": m["concept_id"].tolist()})
    fam = pd.DataFrame(fam)
    if not fam["name_ok"].all():
        raise Stop(f"covariate code families failed the name check: {fam.loc[~fam['name_ok'], 'family'].tolist()}")

    names = sorted(set(K.ANTIVIRAL) | set(K.IMMUNO_RX) | set(K.STEROID_RX))
    ing = C.q(INGREDIENT_SQL, [C.A("names", "STRING", names)], "drug ingredients")
    ing["concept_id"] = ing["concept_id"].astype("int64")
    miss = sorted(set(names) - set(ing["ingredient"]))
    if set(K.ANTIVIRAL) & set(miss):
        raise Stop(f"antiviral ingredients not found in this CDR: {sorted(set(K.ANTIVIRAL) & set(miss))}")

    col = C.q(COLUMNS_SQL, [C.A("tables", "STRING", ["person", "condition_occurrence", "condition_occurrence_ext",
                                                     "zip3_ses_map"])], "columns")
    have = set(zip(col["table_name"].astype(str), col["column_name"].astype(str)))
    if ("condition_occurrence", "src_id") in have:
        src = ("c.src_id", "")
    elif ("condition_occurrence_ext", "src_id") in have:
        src = ("x.src_id", "LEFT JOIN `{CDR}.condition_occurrence_ext` x "
                           "ON x.condition_occurrence_id = c.condition_occurrence_id")
    else:
        raise Stop("no src_id for condition_occurrence: sites cannot be told apart, so drug capture cannot be checked")
    if not {("person", "race_concept_id"), ("person", "ethnicity_concept_id")} <= have:
        raise Stop("person has no race_concept_id / ethnicity_concept_id: the exposure needs a new crosswalk")
    return {"zc": zc, "fam": fam, "ing": ing, "missing_ingredients": miss, "src": src,
            "sexcol": "sex_at_birth_concept_id" if ("person", "sex_at_birth_concept_id") in have else "gender_concept_id",
            "zip": {("zip3_ses_map", "zip3"), ("zip3_ses_map", "deprivation_index")} <= have,
            "self_reported_category": any(c.startswith("self_reported_category") for t, c in have if t == "person")}


def queries(R):
    """Every query of the extraction, in order: label -> (sql, parameters). Built once so that the cost check and the
    run cannot differ."""
    z = C.A("zids", "INT64", [int(v) for v in R["zc"]["concept_id"]])
    dids = sorted({int(i) for ids in R["fam"]["ids"] for i in ids})
    out = {
        "zoster": (ZOSTER_SQL.replace("{SRC_JOIN}", R["src"][1]).replace("{SRC}", R["src"][0]), [z]),
        "diagnoses": (DX_SQL, [z, C.A("dids", "INT64", dids)]),
        "drugs": (DRUG_SQL, [z, C.A("ings", "INT64", [int(v) for v in R["ing"]["concept_id"]])]),
        "visits": (VISIT_SQL, [z]),
        "persons": (PERSON_SQL.replace("{SEXCOL}", R["sexcol"]), [z]),
        "survey": (SURVEY_SQL, [z, C.A("qcodes", "STRING", sorted({q for v in K.SURVEY.values() for q in v}))]),
        "death": (C.PRIMARY_DEATH_SQL, []),
        "enrolment": (C.PRIMARY_CONSENT_SQL, []),
    }
    if R["zip"]:
        out["deprivation"] = (ZIP_SQL, [z])
    return out


def extract(R, max_gib, refresh=False):
    raw = {}
    for label, (sql, prms) in queries(R).items():
        try:
            raw[label] = cached(sql, prms, label, max_gib, refresh)
        except Exception as exc:
            if label != "deprivation":           # the only optional input; its absence is reported in table 3
                raise
            print(f"   deprivation: not available ({type(exc).__name__}); model 3 runs without it")
    return raw


# ====================================================================================================== preparation
def _dates(d, cols=("d",)):
    d = d.copy()
    for c in cols:
        d[c] = C.to_date(d[c]).values
    d["person_id"] = d["person_id"].astype("int64")
    return d


def type_class(s):
    s = s.fillna("").astype(str)
    out = pd.Series("unclassified", index=s.index)
    out[s.str.contains(K.TYPE_GENERIC_RX, case=False, regex=True)] = "ehr_unspecified"
    out[s.str.contains(K.TYPE_ORDER_RX, case=False, regex=True)] = "order"
    out[s.str.contains(K.TYPE_LIST_RX, case=False, regex=True)] = "list"
    return out


def visit_class(s):
    s = s.fillna("").astype(str)
    out = pd.Series("Other or unnamed", index=s.index)
    for name, rx in reversed(K.VISIT_RX):
        out[s.str.contains(rx, case=False, regex=True)] = name
    return out


def race_group(race, eth):
    r, e = (v.fillna("").astype(str).str.strip().str.lower() for v in (race, eth))
    g = r.map(K.RACE_XWALK)
    unmapped = g.isna() | ~e.isin(K.ETH_KNOWN)
    g = g.fillna(K.NOTREP).where(e.eq("not hispanic or latino"), K.NOTREP)
    return g.mask(e.isin(K.HISPANIC_YES), K.HISP), unmapped & ~e.isin(K.HISPANIC_YES)


def survey_levels(s, ids):
    """One level per person per item. A skip, or no answer, is the level 'Not reported', never a deletion (M9)."""
    out = pd.DataFrame("Not reported", index=ids, columns=["insurance", "income", "education"])
    if s is None or not len(s):
        return out
    a = s["answer"].fillna("").astype(str)
    s = s.assign(a=a.str.replace(r"^[^:]{1,60}:\s*", "", regex=True).str.lower())
    s = s.loc[~s["a"].str.contains(r"skip|prefer not|don.?t know|no matching", regex=True) & s["a"].ne("")]
    s = s.sort_values(["person_id", "question", "d", "a"])

    def first(item):
        t = s.loc[s["question"].isin(K.SURVEY[item])]
        return t.groupby("person_id")["a"].first()

    has = first("insured")
    t = s.loc[s["question"].isin(K.SURVEY["ins_type"])]
    t = t.loc[t["d"].eq(t.groupby("person_id")["d"].transform("min"))]       # the first time the item was answered
    typ = pd.Series("Other coverage", index=t.index)
    for lab, rx in [("Private", r"employer|union|purchased"), ("Medicare", r"medicare"), ("Medicaid", r"medicaid"),
                    ("None", r"^none$|no coverage")]:
        typ[t["a"].str.contains(rx, regex=True)] = lab
    # Several answers: Medicaid, then Medicare, then private, then other. A fixed order, so a rerun gives the same.
    rank = typ.map({"Medicaid": 0, "Medicare": 1, "Private": 2, "Other coverage": 3, "None": 4})
    ins = typ[rank.sort_values(kind="stable").index].groupby(t["person_id"]).first()
    ins = ins.reindex(ids)
    ins = ins.mask(ins.isna() & has.reindex(ids).eq("no"), "None")
    out["insurance"] = ins.fillna("Not reported")
    num = first("income")
    lo = num.str.contains(r"less 10k|less than \$?10|10k 25k|\$?10,000 ?- ?\$?24", regex=True)
    mid = num.str.contains(r"25k 35k|35k 50k|50k 75k|\$?25,000 ?-|\$?35,000 ?-|\$?50,000 ?-", regex=True)
    hi = num.str.contains(r"75k 100k|100k|150k|200k|\$?75,000 ?-|\$?100,000|\$?150,000|\$?200,000", regex=True)
    inc = pd.Series("Not reported", index=num.index)
    inc[hi], inc[mid], inc[lo] = "75k or more", "25k to under 75k", "Under 25k"
    out["income"] = inc.reindex(ids).fillna("Not reported")
    ed = first("education")
    e2 = pd.Series("Not reported", index=ed.index)
    e2[ed.str.contains(r"college|graduate|advanced|some college", regex=True)] = "Some college or more"
    e2[ed.str.contains(r"college graduate|advanced degree|graduate degree", regex=True)] = "College degree or more"
    e2[ed.str.contains(r"never|one through four|five through eight|nine through eleven|twelve|ged|high school|grades? ",
                       regex=True) & ~ed.str.contains("college", regex=False)] = "High school or less"
    out["education"] = e2.reindex(ids).fillna("Not reported")
    return out


def prepare(raw, R, ehr_rx):
    """Raw rows -> tidy event tables, plus the numbers the extraction gates need."""
    qc = {}
    z = _dates(raw["zoster"])
    z["cid"] = z["cid"].astype("int64")
    z = z.merge(R["zc"][["concept_id", "vocabulary_id", "concept_code", "role", "compl"]], left_on="cid",
                right_on="concept_id", how="left")
    n_all = z["person_id"].nunique()
    qc["people_any"] = n_all
    qc["unlisted"] = (n_all - z.loc[z["role"].ne("unlisted"), "person_id"].nunique(), n_all)
    ehr = z["src_id"].fillna("").astype(str).str.contains(ehr_rx, regex=True)
    qc["src_patterns"] = z.assign(p=z["src_id"].fillna("none").astype(str).str.replace(r"\d+", "#", regex=True)
                                  ).groupby("p")["person_id"].nunique()
    qc["ehr_src"] = (z.loc[ehr, "person_id"].nunique(), n_all)
    qc["code_people"] = z.groupby("cid")["person_id"].nunique()
    bad = z["d"].isna() | (z["d"] > pd.Timestamp(K.CDR_CUTOFF)) | (z["d"] < pd.Timestamp("1980-01-01"))
    qc["bad_date"] = (int(bad.sum()), len(z))
    # Keep earlier unlisted family codes as incidence barriers: they cannot start an acute
    # episode but cannot be silently deleted to turn a later code into the first-ever one.
    z = z.loc[ehr & ~bad].copy()
    z["listed_only"] = z["type_name"].fillna("").astype(str).str.contains(K.PROBLEM_LIST_RX, case=False, regex=True)
    z["sev"] = z["compl"].map({"none": 0, "eye": 1, "severe": 2})
    z["acute"], z["seq"], z["phn"] = z["role"].eq("acute"), z["role"].ne("acute"), z["role"].eq("phn")
    ac = z.loc[z["acute"]].sort_values(["person_id", "d", "listed_only", "src_id"])
    day = z.groupby(["person_id", "d"]).agg(acute=("acute", "any"), seq=("seq", "any")).reset_index()
    a2 = ac.groupby(["person_id", "d"]).agg(sev=("sev", "max"), problem_only=("listed_only", "all"),
                                            site=("src_id", "first")).reset_index()
    day = day.merge(a2, on=["person_id", "d"], how="left").sort_values(["person_id", "d"]).reset_index(drop=True)

    rx = _dates(raw["drugs"])
    rx = rx.loc[rx["d"].notna() & (rx["d"] >= pd.Timestamp("1980-01-01")) & (rx["d"] <= pd.Timestamp(K.CDR_CUTOFF))].copy()
    name_of = dict(zip(R["ing"]["concept_id"], R["ing"]["ingredient"]))
    rx["ingredient"] = pd.to_numeric(rx["ing"], errors="coerce").map(name_of)
    rx["tclass"] = type_class(rx["type_name"])
    form = (rx["drug_name"].fillna("").astype(str) + " | " + rx["route_name"].fillna("").astype(str))
    rx["systemic"] = ~form.str.contains(K.NONSYSTEMIC_RX, case=False, regex=True)
    av = rx["ingredient"].isin(K.ANTIVIRAL)
    rx["av_form"] = np.select([~rx["systemic"], form.str.contains(K.SYSTEMIC_RX, case=False, regex=True)],
                              ["nonsystemic", "systemic"], default="unknown")
    rx.loc[av, "systemic"] = rx.loc[av, "av_form"].eq("systemic")
    vis = _dates(raw["visits"])
    vis = vis.loc[vis["d"].notna() & (vis["d"] >= pd.Timestamp("1980-01-01")) & (vis["d"] <= pd.Timestamp(K.CDR_CUTOFF))].copy()
    vis["setting"] = visit_class(vis["visit_name"])
    dx = _dates(raw["diagnoses"])
    dx = dx.loc[dx["d"].notna()].copy()
    fam_of = R["fam"][["family", "ids"]].explode("ids").rename(columns={"ids": "cid"})
    fam_of["cid"], dx["cid"] = fam_of["cid"].astype("int64"), dx["cid"].astype("int64")
    dx = dx.merge(fam_of, on="cid")

    # Observed record = dated care. A medication list can carry a start date from years before the first contact.
    act = pd.concat([vis[["person_id", "d"]], rx.loc[rx["tclass"].ne("list"), ["person_id", "d"]]], ignore_index=True)
    p = _dates(raw["persons"], ("birth_datetime",)).drop_duplicates("person_id").set_index("person_id")
    p["group"], um = race_group(p["race"], p["ethnicity"])
    qc["race_unmapped"] = (int(um.sum()), len(p))
    qc["race_names"] = p.groupby([p["race"].fillna("(null)"), p["ethnicity"].fillna("(null)"), "group"]).size()
    sx = p["sex"].fillna("").astype(str).str.strip().str.lower()
    p["sex"] = np.select([sx.eq("female"), sx.eq("male")], ["Female", "Male"], "Another answer or not reported")
    p["death"] = _dates(raw["death"], ("death_date",)).groupby("person_id")["death_date"].min().reindex(p.index)
    p["enrol"] = _dates(raw["enrolment"], ("primary_consent_date",)).groupby("person_id")["primary_consent_date"].min().reindex(p.index)
    p["first_act"], p["last_act"] = act.groupby("person_id")["d"].min().reindex(p.index), act.groupby("person_id")["d"].max().reindex(p.index)
    p = p.join(survey_levels(_dates(raw["survey"]) if len(raw["survey"]) else None, p.index))
    dep = raw.get("deprivation")
    p["deprivation"] = (pd.to_numeric(dep.set_index("person_id")["deprivation"], errors="coerce").reindex(p.index)
                        if dep is not None and len(dep) else np.nan)
    qc["deprivation"] = dep is not None and len(dep) > 0
    # Only the antiviral records matter for the type gate, and only those that could count.
    qc["av_types"] = rx.loc[av].groupby([rx.loc[av, "type_name"].fillna("(null)"), "tclass"])["person_id"].nunique()
    qc["av_forms"] = rx.loc[av].groupby(["ingredient", "av_form"]).agg(
        products=("drug_name", "nunique"), people=("person_id", "nunique")).reset_index()
    qc["visit_names"] = vis.groupby([vis["visit_name"].fillna("(null)"), "setting"])["person_id"].nunique()
    return {"day": day, "phn": z.loc[z["phn"], ["person_id", "d"]].drop_duplicates(),
            "vocab": z.loc[z["acute"], ["person_id", "d", "vocabulary_id"]].drop_duplicates(),
            "av": rx.loc[av, ["person_id", "d", "ingredient", "tclass", "systemic", "av_form"]].drop_duplicates(),
            "immuno_rx": rx.loc[rx["ingredient"].isin(K.IMMUNO_RX) & rx["systemic"], ["person_id", "d"]].drop_duplicates(),
            "steroid_rx": rx.loc[rx["ingredient"].isin(K.STEROID_RX) & rx["systemic"], ["person_id", "d"]].drop_duplicates(),
            "other_rx": rx.loc[~av & rx["tclass"].ne("list"), ["person_id", "d"]].drop_duplicates(),
            "vis": vis[["person_id", "d", "setting"]].drop_duplicates(), "dx": dx[["person_id", "d", "family"]], "p": p}, qc


# ====================================================================================================== cohort
def near(ev, idx, lo, hi):
    """Events of each person in days [lo, hi] around that person's index date, with the day number. The window is
    applied to EVERY event. Taking a person's first event ever and asking whether it falls in the window is the
    mistake this replaces: anyone treated for herpes simplex years earlier then counts as untreated for zoster."""
    m = ev.merge(idx.rename("t0").rename_axis("person_id").reset_index(), on="person_id")
    m["day"] = (m["d"] - m["t0"]).dt.days
    keep = pd.Series(True, index=m.index)
    if lo is not None:
        keep &= m["day"] >= lo
    if hi is not None:
        keep &= m["day"] <= hi
    return m.loc[keep]


def alive_events(events, f):
    """A dated event after a recorded death cannot be a treatment or observed PHN event."""
    # reindex, not map: pandas 3 cannot map through a cohort that a gate is about to find empty.
    death = pd.Series(f["death"].reindex(events["person_id"]).values, index=events.index)
    return events.loc[death.isna() | events["d"].le(death)]


def flag(ev, idx, lo, hi):
    return idx.index.isin(near(ev, idx, lo, hi)["person_id"].unique())


def index_dates(E, rule, lookback):
    """One index date per person."""
    day, p = E["day"], E["p"]
    ok = day["acute"] & ~day["seq"]
    if rule == "first_ever":              # the person's first zoster-family code must itself be an acute one
        f = day.drop_duplicates("person_id")
        return f.loc[ok.loc[f.index]].set_index("person_id")
    gap = (day["d"] - day.groupby("person_id")["d"].shift(1)).dt.days
    start = day["person_id"].map(p["first_act"])
    c = day.loc[ok & (gap.isna() | gap.ge(K.CLEAN)) & ((day["d"] - start).dt.days >= lookback)]
    return c.drop_duplicates("person_id").set_index("person_id")


def build(E, **change):
    """The one cohort builder: every analysis calls it with the base definition plus named changes.
    Returns (frame, flow steps with exact counts, sites table). Exact counts never leave: see tab() and flow()."""
    s = {**K.BASE, **change}
    p = E["p"]
    steps = [("a listed zoster code from an EHR site", E["day"]["person_id"].nunique())]
    f = index_dates(E, s["index_rule"], s["lookback"])
    f = f.loc[f.index.isin(p.index)].rename(columns={"d": "index_date"})
    steps.append(("the first zoster code is an acute one, not postherpetic" if s["index_rule"] == "first_ever" else
                  "an acute code after 365 days without any zoster code", len(f)))
    if s["drop_problem_list"]:
        f = f.loc[~f["problem_only"].astype(bool)]
        steps.append(("index date comes from an encounter record, not only a problem list", len(f)))
    f = f.join(p)
    f["age"] = pd.to_numeric(C.completed_age(f["birth_datetime"], f["index_date"]), errors="coerce").astype(float).values
    f = f.loc[f["age"].ge(K.AGE_MIN) & ~(f["death"] < f["index_date"])]
    steps.append(("aged 18 or older at index, and not dated after a recorded death", len(f)))
    f = f.loc[f["index_date"] <= pd.Timestamp(K.CDR_CUTOFF) - s["window"][1] * DAY]
    steps.append(("the treatment window ends before the data cutoff", len(f)))
    idx = f["index_date"]
    v = near(E["vis"], idx, -365, -1)
    f["visit_days"] = v.groupby("person_id")["d"].nunique().reindex(f.index).fillna(0).astype(int)
    f = f.loc[((f["index_date"] - f["first_act"]).dt.days >= s["lookback"]) & f["visit_days"].ge(1)]
    steps.append((f"record starts {s['lookback']} days or more before index, with a visit in the prior year", len(f)))
    if s["need_post"]:
        end = f["index_date"] + s["window"][1] * DAY
        f = f.loc[(f["last_act"] >= end) | (f["death"] <= end)]
        steps.append((f"record continues to day {s['window'][1]}, or the person died by then", len(f)))
    av = E["av"].loc[E["av"]["systemic"]]
    # Primary recent-use exclusion also uses dated starts, never a medication-list date.
    # The all-record-types sensitivity deliberately changes the outcome only; it does not
    # reinterpret a historical medication-list date as a prior systemic start.
    f["recent_av"] = flag(av.loc[av["tclass"].ne("list")], f["index_date"], *K.RECENT_AV)
    if s["exclude_recent"]:
        f = f.loc[~f["recent_av"]]
        steps.append(("no systemic antiviral start in days -90 to -2", len(f)))
    f = f.copy()
    idx = f["index_date"]
    f["any_drug_prior"] = flag(E["other_rx"], idx, -365, -1).astype(int)
    f["site"] = f["site"].fillna("none").astype(str)
    unit = f["site"].where(f.groupby("site")["age"].transform("size") >= K.SITE_SMALL, "small sites together")
    cap = f["any_drug_prior"].groupby(unit).agg(["mean", "size"])
    f["site_ok"] = unit.map(cap["mean"] >= K.SITE_CAPTURE_MIN).astype(bool)
    n_before = len(f)
    if s["site_capture"]:
        f = f.loc[f["site_ok"]].copy()
        steps.append(("the site records drugs (half or more of its people have a drug record in the prior year)", len(f)))
        idx = f["index_date"]

    # ---- outcome: every start in the window, not the first ever
    use = {"not_list": av["tclass"].ne("list"), "order_only": av["tclass"].eq("order"),
           "all": pd.Series(True, index=av.index)}[s["types"]]
    w = alive_events(near(av.loc[use], idx, *s["window"]), f)
    f["treated"] = f.index.isin(w["person_id"].unique()).astype(int)
    # ---- covariates, all dated on or before the index date
    dx = {k: g[["person_id", "d"]] for k, g in E["dx"].groupby("family")}
    none = E["dx"].iloc[:0][["person_id", "d"]]
    imm = np.zeros(len(f), bool)
    for k in K.IMMUNO_DX:
        imm |= flag(dx.get(k, none), idx, -365, 0)
    f["immuno"] = (imm | flag(E["immuno_rx"], idx, *K.IMMUNO_DRUG_WINDOW)).astype(int)
    f["steroid"] = flag(E["steroid_rx"], idx, *K.STEROID_WINDOW).astype(int)
    f["compl"] = f["sev"].map({0: "None recorded", 1: "Eye", 2: "Neurologic, disseminated or other"})
    for k in ("dm", "ckd"):
        f[k] = flag(dx.get(k, none), idx, None, 0).astype(int)
    f["hsv_prior"] = flag(dx.get("hsv", none), idx, None, -1).astype(int)
    f["hsv_day"] = flag(dx.get("hsv", none), idx, 0, 0).astype(int)
    f["visits_cat"] = pd.cut(f["visit_days"], [0, 2, 5, 11, 23, 1e9], labels=["1-2", "3-5", "6-11", "12-23", "24+"]).astype(str)
    on = near(E["vis"], idx, 0, 0)
    order = [n for n, _ in K.VISIT_RX] + ["Other or unnamed"]
    f["setting"] = on.assign(r=on["setting"].map({n: i for i, n in enumerate(order)})).groupby("person_id")["r"].min().map(
        dict(enumerate(order))).reindex(f.index).fillna("None recorded")
    f["year"] = f["index_date"].dt.year + (f["index_date"].dt.dayofyear - 1) / 366
    f["icd10_era"] = (f["index_date"] >= pd.Timestamp(K.ICD10_START)).astype(int)
    f["after_enrol"] = (f["index_date"] >= f["enrol"]).astype(int)
    f["age_50plus"] = f["age"].ge(50).astype(int)
    f["dep_missing"] = f["deprivation"].isna().astype(int)
    sd = f["deprivation"].std()
    f["deprivation"] = ((f["deprivation"] - f["deprivation"].mean()) / sd).fillna(0.0) if sd and sd > 0 else 0.0
    sites = {"n_sites": int(f["site"].nunique()), "kept": (len(f), n_before)}
    return f, steps, sites


def order_share(E, f):
    """(records whose type names an order, prescription, dispensing or administration, all counted records) in the window."""
    av = E["av"].loc[E["av"]["systemic"] & E["av"]["tclass"].ne("list")]
    w = alive_events(near(av, f["index_date"], *K.WINDOW), f)
    return int(w["tclass"].eq("order").sum()), len(w)


def timing(E, f):
    """Day of the systemic antiviral start nearest to the index date's own window, and what the earlier code did."""
    av = E["av"].loc[E["av"]["systemic"] & E["av"]["tclass"].ne("list")]
    m = alive_events(near(av, f["index_date"], None, None), f)
    m["prio"] = np.select([m["day"].between(*K.WINDOW), m["day"].between(4, 30), m["day"].between(*K.RECENT_AV)], [0, 1, 2], 3)
    b = m.sort_values(["person_id", "prio", "day"]).drop_duplicates("person_id").set_index("person_id")["day"].reindex(f.index)
    lab = pd.Series("No systemic antiviral start in the record", index=f.index)
    lab[b.lt(-90)] = "Only more than 90 days before index (remote)"
    lab[b.gt(30)] = "Only after day 30"
    lab[b.between(4, 7)], lab[b.between(8, 30)], lab[b.between(-90, -2)] = "Days 4 to 7", "Days 8 to 30", "Days -90 to -2"
    for k in range(K.WINDOW[0], K.WINDOW[1] + 1):
        lab[b.eq(k)] = f"Day {k}"
    order = [f"Day {k}" for k in range(K.WINDOW[0], K.WINDOW[1] + 1)] + [
        "Days 4 to 7", "Days 8 to 30", "Only after day 30", "Days -90 to -2", "Only more than 90 days before index (remote)",
        "No systemic antiviral start in the record"]
    t = lab.value_counts().reindex(order).fillna(0).astype(int).rename_axis("first_start_nearest_index").reset_index(name="people")
    first_ever = E["av"].groupby("person_id")["d"].min().reindex(f.index)
    old = (first_ever - f["index_date"]).dt.days.between(*K.WINDOW)
    return t, int((f["treated"].eq(1) & ~old).sum()), int(f["treated"].sum())


def index_day_ratio(E):
    """Starts per day in the outcome window over starts per day in days -90 to -31, before recent users are removed.
    Near 1 means the index dates are not when care happened, and the outcome would be background prescribing."""
    f, _, _ = build(E, exclude_recent=False, site_capture=False)
    av = E["av"].loc[E["av"]["systemic"] & E["av"]["tclass"].ne("list")]
    inside = len(alive_events(near(av, f["index_date"], *K.WINDOW), f).drop_duplicates(["person_id", "d"])) / (K.WINDOW[1] - K.WINDOW[0] + 1)
    back = len(near(av, f["index_date"], -90, -31).drop_duplicates(["person_id", "d"])) / 60
    return inside / max(back, 1 / 60)


def phn_sets(E, f):
    """Postherpetic neuralgia codes on days 90 to 365, in two stated denominators.
    elapsed    = the whole window lies before the data cutoff, whatever happened to the person (a floor);
    observable = also alive at day 365, a visit within days 90 to 365 (a code needs a visit), and a record that goes on
                 to day 365 or later."""
    lo, hi = K.PHN_WINDOW
    a = f.loc[f["index_date"] <= pd.Timestamp(K.CDR_CUTOFF) - hi * DAY].copy()
    end = a["index_date"] + hi * DAY
    a["phn"] = a.index.isin(alive_events(near(E["phn"], a["index_date"], lo, hi), a)["person_id"])
    seen = flag(E["vis"], a["index_date"], lo, hi)
    return a, a.loc[seen & (a["last_act"] >= end) & ~(a["death"] <= end)]


# ====================================================================================================== gates
def share(k, n):
    """A share in words that cannot be turned back into a count of 1 to 20, on either side."""
    if n == 0:
        return "nothing to measure"
    if 1 <= k <= 20:
        return "20 or fewer"
    if 1 <= n - k <= 20:
        return "all but 20 or fewer"
    return f"{100 * k / n:.1f}%"


def gates(E, qc, f, sites):
    """The hard gates, read before any comparison between groups is computed. Shares, not counts, are printed."""
    G, rows = K.GATE, []

    def add(name, value, rule, ok):
        rows.append({"gate": name, "value": value, "rule": rule, "pass": "yes" if ok else "NO"})

    add("CDR release", C.CFG["cdr"].split(".")[-1], f"is {K.CDR_EXPECTED}", C.CFG["cdr"].split(".")[-1] == K.CDR_EXPECTED)
    def most(name, kn, lim):                             # nothing to measure is a failure, not a pass
        ok = kn[1] > 0 and kn[0] / kn[1] <= lim
        add(name, "within limit" if ok else "outside limit or missing", f"<= {lim:.0%}", ok)

    def least(name, kn, lim):
        ok = kn[1] > 0 and kn[0] / kn[1] >= lim
        add(name, "within limit" if ok else "outside limit or missing", f">= {lim:.0%}", ok)

    most("people whose only zoster codes are unlisted", qc["unlisted"], G["unlisted_zoster_max"])
    least("people with a zoster code from an EHR site", qc["ehr_src"], G["ehr_src_min"])
    most("zoster rows with an impossible date", qc["bad_date"], G["bad_date_max"])
    most("people with a race or ethnicity name not in the crosswalk", qc["race_unmapped"], G["race_unmapped_max"])
    possible = E["av"].loc[E["av"]["av_form"].ne("nonsystemic") & E["av"]["tclass"].ne("list")]
    near_possible = alive_events(near(possible, f["index_date"], *K.WINDOW), f)
    most("potential systemic antiviral starts with unknown formulation or route",
         (int(near_possible["av_form"].eq("unknown").sum()), len(near_possible)),
         G["form_unclassified_max"])
    w = near_possible.loc[near_possible["systemic"]]
    most("antiviral records in the window with an unknown record type", (int(w["tclass"].eq("unclassified").sum()), len(w)),
         G["type_unclassified_max"])
    least("cohort kept after requiring sites that record drugs", sites["kept"], G["captured_sites_min"])
    add("sites in the cohort", "enough" if sites["n_sites"] >= G["clusters_min"] else "too few", f">= {G['clusters_min']}", sites["n_sites"] >= G["clusters_min"])
    ratio = index_day_ratio(E)
    add("antiviral starts per day, window over days -90 to -31", "enough" if ratio >= G["index_day_ratio_min"] else "too few", f">= {G['index_day_ratio_min']:.0f}",
        ratio >= G["index_day_ratio_min"])
    add("cohort size", "at least 1,000" if len(f) >= G["cohort_min"] else "under 1,000", f">= {G['cohort_min']:,}", len(f) >= G["cohort_min"])
    prev = float(f["treated"].mean()) if len(f) else 0.0
    add("recorded treatment, whole cohort", "inside" if G["outcome_lo"] <= prev <= G["outcome_hi"] else "outside",
        f"{G['outcome_lo']:.0%} to {G['outcome_hi']:.0%}", G["outcome_lo"] <= prev <= G["outcome_hi"])
    for g in [K.WHITE] + K.CONTRASTS:
        y = f.loc[f["group"].eq(g), "treated"]
        ok = len(y) >= G["group_min"] and min(int(y.sum()), int((1 - y).sum())) >= G["cell_min"]
        add(f"{g}: enough people", "enough" if ok else "too few", f"{G['group_min']} people, {G['cell_min']} treated, {G['cell_min']} not", ok)
    small = min(int(f["treated"].sum()), int((1 - f["treated"]).sum()))
    epp = small / design(prep_groups(f)[0], K.PRIMARY)[0].shape[1] if small >= 50 else 0.0
    add("primary model: people in the smaller outcome group per parameter", "enough" if epp >= G["events_per_param"] else "too few",
        f">= {G['events_per_param']}", epp >= G["events_per_param"])
    t = pd.DataFrame(rows)
    return t, bool(t["pass"].eq("yes").all())


# ====================================================================================================== estimation
def rcs(x, knots, name):
    """Restricted cubic spline (Harrell's basis): linear beyond the outer knots, k-1 columns."""
    k = np.asarray(knots, float)
    x = np.asarray(x, float)
    c = lambda v: np.clip(v, 0, None) ** 3                                                       # noqa: E731
    out = {f"{name}_lin": (x - k.mean()) / (k[-1] - k[0])}
    for j in range(len(k) - 2):
        out[f"{name}_s{j + 1}"] = (c(x - k[j]) - c(x - k[-2]) * (k[-1] - k[j]) / (k[-1] - k[-2])
                                   + c(x - k[-1]) * (k[-2] - k[j]) / (k[-1] - k[-2])) / (k[-1] - k[0]) ** 3 * 10
    return out


def prep_groups(f):
    """Use prespecified race/ethnicity groups without outcome-dependent pooling or exclusions.
    A sparse or unstable model is reported as not estimable rather than redefining the estimand.
    """
    return f.copy(), []


def design(f, model, drop=()):
    """Intercept, group indicators (White is the reference), covariates. Columns that repeat others are dropped in
    order, so the group indicators always stay. Returns (matrix, dropped names)."""
    cats, splines, nums = K.MODELS[model]
    cols = {"const": np.ones(len(f))}
    for g in K.GROUPS[1:]:
        if f["group"].eq(g).any():
            cols[f"group[{g}]"] = f["group"].eq(g).astype(float).values
    for s in splines:
        # Same curve, but each term on a standard-deviation scale and free of the ones before it. On the raw scale a
        # subgroup (one coding era, say) gives huge offsetting coefficients, and the divergence rule then rejects a sound fit.
        done = [np.ones(len(f))]
        for name, v in rcs(f[s], K.AGE_KNOTS if s == "age" else K.YEAR_KNOTS, s).items():
            size = np.linalg.norm(v - v.mean())
            for u in done:
                v = v - u * (u @ v) / (u @ u)
            if size > 0 and np.linalg.norm(v) > 1e-3 * size:
                done.append(v / v.std())
                cols[name] = done[-1]
    X = pd.DataFrame(cols, index=f.index)
    cov = [c for c in list(cats) + list(nums) if c not in drop and f[c].nunique() > 1]
    if cov:
        Z, _ = C.design(f, cov, numeric=[c for c in nums if c in cov], min_cell=0, outcome=None)
        X = pd.concat([X, Z], axis=1)
    Q, keep, gone = [], [], []
    for c in X.columns:
        v = X[c].values.astype(float)
        n0 = np.linalg.norm(v)
        for u in Q:
            v = v - u * (u @ v)
        if n0 == 0 or np.linalg.norm(v) < 1e-6 * n0:
            gone.append(c)
        else:
            Q.append(v / np.linalg.norm(v)); keep.append(c)
    return X[keep], gone


def fit(f, X, y="treated"):
    """Logistic model by maximum likelihood. Returns (beta, status)."""
    import warnings

    import statsmodels.api as sm
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = sm.GLM(f[y].astype(float).values, X.values, family=sm.families.Binomial()).fit(maxiter=100)
    b = np.asarray(r.params, float)
    if not r.converged or not np.isfinite(b).all():
        return b, "not_estimable:no_convergence"
    if (np.abs(b) > C.DIVERGENT_LOG).any():
        return b, "not_estimable:divergent_coefficient"
    return b, "estimated"


def spread(inf, cluster):
    """Standard error of a mean of influence values, allowing any correlation within a site. With fewer than 30 sites
    the larger of the site-level and person-level errors is used, because few clusters understate it."""
    n = len(inf)
    s = pd.Series(inf).groupby(np.asarray(cluster)).sum().values
    G = len(s)
    se_c = np.sqrt(G / max(G - 1, 1) * np.sum(s ** 2)) / n if G > 1 else np.inf
    se_i = np.sqrt(np.sum(np.asarray(inf) ** 2)) / n
    return (se_c if G >= 30 else max(se_c, se_i)), max(G - 1, 1)


def standardise(f, X, b, groups, y="treated"):
    """Marginal standardisation. For each group the model predicts everyone in the cohort as if they belonged to it,
    all else as observed; the averages are the adjusted percentages, their difference is the estimand. Errors come from
    the influence function, so they include the sampling of the covariates and correlation within sites."""
    Xv, n = X.values, len(X)
    mu = 1 / (1 + np.exp(-Xv @ b))
    A = np.linalg.inv((Xv * (mu * (1 - mu))[:, None]).T @ Xv / n)
    score = (Xv * (f[y].values - mu)[:, None]) @ A
    gi = [i for i, c in enumerate(X.columns) if c.startswith("group[")]

    def risk(g):
        Z = Xv.copy(); Z[:, gi] = 0.0
        if g != K.WHITE:
            Z[:, list(X.columns).index(f"group[{g}]")] = 1.0
        m = 1 / (1 + np.exp(-Z @ b))
        return m.mean(), (m - m.mean()) + score @ (Z * (m * (1 - m))[:, None]).mean(0)
    r0, i0 = risk(K.WHITE)
    out = {}
    for g in groups:
        if f"group[{g}]" not in X.columns:
            continue
        r1, i1 = risk(g)
        se, df = spread(i1 - i0, f["site"])
        q = stats.t.ppf(0.975, df)
        se_l, _ = spread(i1 / r1 - i0 / r0, f["site"])
        rd = r1 - r0
        out[g] = {"risk_ref": r0, "risk": r1, "RD": rd, "lo": rd - q * se, "hi": rd + q * se, "se": se,
                  "p": float(2 * stats.t.sf(abs(rd) / se, df)), "RR": r1 / r0, "RR_lo": np.exp(np.log(r1 / r0) - q * se_l),
                  "RR_hi": np.exp(np.log(r1 / r0) + q * se_l)}
    return out


def analyse(f, model=K.PRIMARY, groups=None, drop=(), y="treated", floor=21):
    """Gate, fit, standardise. Every contrast comes back with a status, including the ones that were not run (M25)."""
    groups = groups or (K.CONTRASTS + K.CONTRASTS_2)
    g0 = f if y == "treated" else f.assign(treated=f[y])
    d, did = prep_groups(g0)
    y0 = d.loc[d["group"].eq(K.WHITE), "treated"]
    bad = {}
    for g in groups:
        y1 = d.loc[d["group"].eq(g), "treated"]
        if min([int(v.sum()) - floor + 1 for v in (y0, y1)]
               + [int((1 - v).sum()) - floor + 1 for v in (y0, y1)]) <= 0:
            bad[g] = "not_feasible:too_few_people"
    if len(d) == 0 or len(bad) == len(groups):
        return {g: {"status": bad.get(g, "not_feasible:empty")} for g in groups}, None
    if d["site"].nunique() < K.GATE["clusters_min"]:
        return {g: {"status": "not_feasible:too_few_sites"} for g in groups}, None
    X, gone = design(d, model, drop)
    if min(int(d["treated"].sum()), int((1 - d["treated"]).sum())) < K.GATE["events_per_param"] * X.shape[1]:
        return {g: {"status": "not_feasible:people_per_parameter"} for g in groups}, None
    b, st = fit(d, X)
    fitted = {"d": d, "X": X, "b": b, "dropped": gone, "groups_note": did, "status": st}
    if st != "estimated":
        return {g: {"status": st} for g in groups}, fitted
    r = standardise(d, X, b, [g for g in groups if g not in bad])
    return {g: ({**r[g], "status": "estimated"} if g in r else {"status": bad.get(g, "not_feasible:group_pooled")}) for g in groups}, fitted


def interaction(f, mod):
    """Joint test of the co-primary groups by a modifier in the primary model, with site-level errors."""
    d, _ = prep_groups(f)
    if d["site"].nunique() < K.GATE["clusters_min"]:
        return np.nan, "not_feasible:too_few_sites"
    # Both co-primary groups and their reference must satisfy the same observed (not projected)
    # minimum in both modifier strata before a joint interaction is fitted.
    for v in (0, 1):
        for g in [K.WHITE] + K.CONTRASTS:
            yy = d.loc[d[mod].eq(v) & d["group"].eq(g), "treated"]
            if min(int(yy.sum()), int((1 - yy).sum())) < 21:
                return np.nan, "not_feasible:too_few_people"
    X, _ = design(d, K.PRIMARY)
    if mod not in X.columns:
        X = X.assign(**{mod: d[mod].astype(float)})
    # The modifier's product with every group enters; the test is on the two co-primary groups.
    for g in K.GROUPS[1:]:
        c = f"group[{g}]"
        if c in X.columns:
            X[f"{c} x {mod}"] = X[c] * d[mod].astype(float)
    X = X.loc[:, [c for c in X.columns if c == "const" or X[c].nunique() > 1]]
    test = [f"group[{g}] x {mod}" for g in K.CONTRASTS]
    if not set(test) <= set(X.columns) or np.linalg.matrix_rank(X.values) < X.shape[1]:
        return np.nan, "not_estimable:no_variation"
    if min(int(d["treated"].sum()), int((1 - d["treated"]).sum())) < K.GATE["events_per_param"] * X.shape[1]:
        return np.nan, "not_feasible:people_per_parameter"
    b, st = fit(d, X)
    if st != "estimated":
        return np.nan, st
    mu = 1 / (1 + np.exp(-X.values @ b))
    A = np.linalg.inv((X.values * (mu * (1 - mu))[:, None]).T @ X.values)
    s = pd.DataFrame(X.values * (d["treated"].values - mu)[:, None]).groupby(d["site"].values).sum().values
    G = len(s)
    V = A @ (s.T @ s) @ A * G / max(G - 1, 1)
    i = [list(X.columns).index(c) for c in test]
    F = b[i] @ np.linalg.solve(V[np.ix_(i, i)], b[i]) / len(i)
    return float(stats.f.sf(F, len(i), max(G - 1, 1))), "estimated"


def adjust(ps, how):
    """Holm or Benjamini-Hochberg, missing p-values left out of the family size and returned missing."""
    p = np.asarray(ps, float)
    out, ok = np.full(len(p), np.nan), np.where(np.isfinite(p))[0]
    o, m = ok[np.argsort(p[ok])], len(ok)
    if how == "holm":
        out[o] = np.minimum(np.maximum.accumulate((m - np.arange(m)) * p[o]), 1)
    elif m:
        out[o] = np.minimum(np.minimum.accumulate((p[o] * m / (np.arange(m) + 1))[::-1])[::-1], 1)
    return out


# ====================================================================================================== results and release
# Two phases (CLAUDE.md, 2026-12-25). tab() and flow() keep the EXACT table inside the Workbench, in a folder and under
# file names that .gitignore blocks. release() is a separate step: it reads the frozen exact tables, masks all of them
# together, checks tables, figures and sentences as one package, and only then writes files that may be reviewed for export.
INTERNAL = "internal_unmasked"
CELL = "Z10"
# Historical release counts must be supplied only as a reviewed Workbench-local ledger.
# The empty module value is for pure helper tests only; release() refuses without the ledger.
PRIOR_PUBLIC, PRIOR_GAP = (), 60

def _prior_counts(ledger):
    if not isinstance(ledger, dict) or ledger.get("reviewed") is not True or ledger.get("complete") is not True:
        raise RuntimeError("RELEASE REFUSED: the complete earlier-release ledger was not personally reviewed")
    counts = ledger.get("counts")
    if not isinstance(counts, list) or any(type(n) is not int or n < 0 for n in counts):
        raise RuntimeError("RELEASE REFUSED: earlier-release ledger has invalid count entries")
    # Earlier releases are known to exist; an empty ledger or only one entry cannot establish completeness.
    if len(set(counts)) < 2:
        raise RuntimeError("RELEASE REFUSED: earlier-release ledger is incomplete")
    return tuple(sorted(set(counts)))

ROUND_NOTE = "Counts of people are rounded up to the next multiple of 20; 1 to 20 is shown as <=20; 'hidden' protects such a cell from subtraction."


def up20(v):
    """0, '<=20', or the count rounded UP to the next multiple of 20. The value 20 itself is never printed, and two
    rounded counts cannot be subtracted to give a group of 1 to 20."""
    if v is None or v == "" or (not isinstance(v, str) and not np.isfinite(float(v))):
        return ""
    if isinstance(v, str):
        return v
    v = int(v)
    if any(abs(v - p) < PRIOR_GAP for p in PRIOR_PUBLIC):
        return "withheld"
    return 0 if v == 0 else ("<=20" if v <= 20 else int(np.ceil(v / 20) * 20))


def _keep(tid, spec, df):
    d = C._run() / INTERNAL
    d.mkdir(parents=True, exist_ok=True)
    df.to_json(d / f"{CELL}_{tid}_INTERNAL.json", orient="split", index=False, double_precision=15)
    df.to_csv(d / f"{CELL}_{tid}_INTERNAL.csv", index=False)               # the same table, for reading in the Workbench
    (d / f"{CELL}_{tid}_spec_INTERNAL.json").write_text(json.dumps({"tid": tid, **spec}))
    print(f"table {tid} saved inside the Workbench, exact and INTERNAL: {spec['title']}")


def tab(tid, title, df, counts=(), partitions=None, group_cols=None, deps=None, note=None):
    """Keep one exact table, with the instructions release() needs to mask it."""
    _keep(tid, dict(kind="table", title=title, counts=[c for c in counts if c in df.columns], partitions=partitions or [],
                    group_cols=group_cols, deps=deps or {}, note=note), df.reset_index(drop=True))


def flow(tid, title, steps, note=None):
    _keep(tid, dict(kind="flow", title=title, note=note), pd.DataFrame(steps, columns=["step", "n"]))


def freeze(run, outcome, sha):
    """Close the analysis: record a hash of every internal table. release() refuses if any of them changed since."""
    d = run / INTERNAL
    files = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(d.glob(f"{CELL}_*_INTERNAL.json"))}
    (d / "FROZEN_INTERNAL.json").write_text(json.dumps({"outcome": outcome, "code": sha, "version": K.VERSION,
                                                        "cdr": C.CFG["cdr"].split(".")[-1], "files": files}, indent=1))


def _masked(spec, df):
    """One exact table -> what may be shown, and which of its columns hold counts of people."""
    if spec["kind"] == "flow":
        t = C.flow_mask(list(zip(df["step"], df["n"].astype(int))))
        ex = [v if isinstance(v, str) else up20(v) for v in t["excluded"]]
        return pd.DataFrame({"step": t["step"], "people": [up20(v) for v in t["n"]],
                             "excluded": ["<=20" if str(v).startswith("<=20") else v for v in ex]}), ["people", "excluded"]
    counts = spec["counts"]
    s = C.suppress(df, counts, [tuple(p) for p in spec["partitions"]], None, spec["group_cols"], False, spec["deps"])
    for c in counts:
        s[c] = [up20(v) for v in s[c]]
        # Hidden only to protect a small neighbour: say so, rather than claim that a large group has 20 people or fewer.
        big = pd.to_numeric(df[c], errors="coerce").gt(20).values & s[c].astype(str).eq("<=20").values
        s[c] = s[c].astype(object).mask(big, "hidden")
        for dc, src in spec["deps"].items():                                   # a withheld count takes its percentage along
            if c in src and dc in s:
                s[dc] = s[dc].astype(object).where(s[c].ne("withheld"), "")
    hidden = {"", "<=20", "hidden", "withheld"}
    # Table 1 percentages also depend on the group denominator in its People row.
    # A numerator's own masking does not protect a hidden denominator in another row.
    if spec.get("tid") == "10" and "characteristic" in s:
        denom = s.loc[s["characteristic"].eq("People")]
        if len(denom) != 1:
            raise RuntimeError("RELEASE REFUSED: no unique Table 1 denominator")
        for c in counts:
            if f"pct {c}" in s and str(denom.iloc[0][c]) in hidden:
                s[f"pct {c}"] = ""
    # Investigator's rerun explanation is arbitrary user text. Keep it in the frozen internal
    # run log, never return the literal string as a publishable metadata field.
    if spec.get("tid") == "1" and {"item", "value"} <= set(s):
        m = s["item"].eq("reason for a second run") & s["value"].ne("none, this is the first")
        s.loc[m, "value"] = "reason recorded internally"
    if "status" in s and "difference_points" in s:
        withheld = s["status"].eq("estimated") & s["difference_points"].astype(str).eq("")
        s.loc[withheld, "status"] = "not shown: disclosure"
    return s, counts


COUNT_OK = re.compile(r"0|<=20|hidden|withheld|")
NUM = re.compile(r"(?<![\w.])-?\d[\d,]*\.?\d*")


def count_ok(v):
    v = re.sub(r"\.0$", "", str(v))
    return bool(COUNT_OK.fullmatch(v)) or (v.isdigit() and int(v) >= 40 and int(v) % 20 == 0)


def check_tables(tables, exact, specs=None):
    """Problems in the masked package as a whole. Reads what is about to leave, not how it was made.
    tables: tid -> (masked frame, count columns); exact: tid -> the internal frame."""
    bad = []
    rules = {s["tid"]: s for s in (specs or [])}
    hidden = {"", "<=20", "hidden", "withheld"}
    for tid, (d, counts) in tables.items():
        for c in d.columns:
            txt = d[c].astype(str)
            if re.search(r"person_?id|research_?id|src_?id", str(c), re.I):
                bad.append(f"table {tid}: identifier column {c}")
            if txt.str.contains(r"\b(?:19|20)\d\d-\d\d-\d\d\b", regex=True).any():
                bad.append(f"table {tid}: a full date in {c}")
            if txt.str.contains(r"/home/|gs://|Traceback|_INTERNAL", regex=True).any():
                bad.append(f"table {tid}: a path or a raw error in {c}")
        for c in counts:
            if not all(count_ok(v) for v in d[c]):
                bad.append(f"table {tid}: a count in {c} is not masked or not rounded")
        for derived, source in rules.get(tid, {}).get("deps", {}).items():
            if derived not in d or not set(source) <= set(d):
                continue
            blocked = d[list(source)].astype(str).isin(hidden).any(axis=1)
            if (blocked & d[derived].fillna("").astype(str).ne("")).any():
                bad.append(f"table {tid}: dependent estimate beside a hidden source")
        if tid == "10" and "characteristic" in d:
            denom = d.loc[d["characteristic"].eq("People")]
            if len(denom) != 1:
                bad.append("table 10: no unique denominator")
            else:
                for c in counts:
                    if f"pct {c}" in d and str(denom.iloc[0][c]) in hidden and d[f"pct {c}"].fillna("").astype(str).ne("").any():
                        bad.append("table 10: percentage beside a hidden denominator")
        # A column of whole numbers of people that nobody declared as a count would slip past the mask.
        for c in set(d.columns) - set(counts):
            if re.search(r"^(people|treated|untreated|phn|no_phn|n|events?|persons?|excluded)$", str(c), re.I):
                bad.append(f"table {tid}: {c} looks like a count but was not declared as one")
    # Against the internal values: nothing small is visible, and what is shown is the rounded truth.
    shown = set()
    for tid, (d, counts) in tables.items():
        e = exact[tid]
        for c in counts:
            if c not in e.columns:
                continue
            for x, v in zip(pd.to_numeric(e[c], errors="coerce"), d[c]):
                if np.isfinite(x) and re.sub(r"\.0$", "", str(v)).isdigit() and int(float(v)) not in (0, int(np.ceil(x / 20) * 20)):
                    bad.append(f"table {tid}: {c} does not match its internal value")
                if 1 <= x <= 20 and str(v) != "<=20":
                    bad.append(f"table {tid}: a small count in {c} is visible")
                if np.isfinite(x) and x > 0 and re.sub(r"\.0$", "", str(v)).isdigit():
                    shown.add((int(x), int(float(v)), 19))
    # Across tables, earlier public totals included: subtract every shown count from every other one. A reader knows
    # each count only to within its rounding; if that is still enough to place the difference inside 1 to 20, refuse.
    # Two earlier counts are not compared with each other: both are already out, so this release adds nothing to that
    # difference, and refusing on it would make a complete ledger impossible to use. Every pair with a new count is.
    released = sorted({(*s, 1) for s in shown} | {(p, p, 0, 0) for p in PRIOR_PUBLIC})
    if released:
        a = np.array(released)
        new = (a[:, None, 3] + a[None, :, 3]) > 0
        hi = a[:, None, 1] - (a[None, :, 1] - a[None, :, 2])                   # largest possible difference
        lo = (a[:, None, 1] - a[:, None, 2]) - a[None, :, 1]                   # smallest possible difference
        if (new & (lo >= 1) & (hi <= 20)).any():
            bad.append("across tables: two counts can be subtracted to give a group of 1 to 20")
    return sorted(set(bad))


def check_prose(text, tables):
    """Every number in a sentence or caption must already stand in a masked table, or be part of a definition."""
    allowed = {n.replace(",", "").rstrip(".") for d, _ in tables.values() for c in d.columns for v in [*d[c].astype(str), str(c)]
               for n in NUM.findall(v)}
    allowed |= {n.lstrip("-") for n in allowed}
    allowed |= {"0", "3", "-1", "1", "20", "18", "95", "90", "365", "72", "2", "10"}          # window, age, interval, mask, topic
    return sorted({n for n in (m.replace(",", "").rstrip(".") for m in NUM.findall(text)) if n not in allowed})


def prose(T, outcome):
    """Plain sentences and figure captions, written only from the masked tables."""
    out = [f"Outcome of the run: {outcome}."]
    if "12" in T:
        for _, r in T["12"][0].iterrows():
            if r["status"] != "estimated":
                out.append(f"{r['contrast']}: not shown." if str(r["status"]).startswith("not shown") else
                           f"{r['contrast']}: not estimated ({r['status']}).")
                continue
            lo, hi = float(r["ci_low"]), float(r["ci_high"])
            clear = float(r["p_holm"]) < 0.05 if r["p_holm"] != "" else (hi < 0 or lo > 0)
            say = "not clearly different" if not clear else ("lower" if float(r["difference_points"]) < 0 else "higher")
            out.append(f"{r['contrast']} ({r['role']}{'' if r['p_holm'] != '' else ', not corrected for multiple comparisons'}): recorded antiviral start within the window was {say}; adjusted difference "
                       f"{r['difference_points']} percentage points (95% CI {r['ci_low']} to {r['ci_high']}).")
        out += ["This describes records near the first zoster code. It does not show time since the rash began, use of the drug, or a cause.",
                "Figure 1. Cohort flow. Figure 2. Day of the nearest recorded systemic antiviral start. Figure 3. Adjusted "
                "differences in the primary and all sensitivity analyses, percentage points with 95% intervals."]
    return "\n".join(out)


def release(run, sha, figures=True, prior_release_ledger=None):
    """Release is blocked unless a complete, personally reviewed local prior-release ledger is supplied.
    All prior counts are used transiently for disclosure checks; none is printed, logged or written to the release.
    Do not confuse a passing automated gate with investigator approval to export.
    """
    global PRIOR_PUBLIC
    previous = PRIOR_PUBLIC
    PRIOR_PUBLIC = _prior_counts(prior_release_ledger)
    try:
        return _release_checked(run, sha, figures)
    finally:
        PRIOR_PUBLIC = previous


def _release_checked(run, sha, figures=True):
    """The final gate, run once the analysis is frozen. Masks and checks every table, sentence and figure together. If
    anything fails, no file is written. Returns the path of ALL_TABLES.txt, still to be reviewed by the investigator."""
    d = run / INTERNAL
    fz = json.loads((d / "FROZEN_INTERNAL.json").read_text())
    now = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(d.glob(f"{CELL}_*_INTERNAL.json"))}
    if now != fz["files"]:
        raise RuntimeError("RELEASE REFUSED: the internal tables changed after the analysis was frozen")
    if fz["code"] != sha:
        raise RuntimeError("RELEASE REFUSED: the code is not the code that made these results")
    specs = sorted((json.loads(p.read_text()) for p in d.glob(f"{CELL}_*_spec_INTERNAL.json")), key=lambda s: int(s["tid"]))
    exact = {s["tid"]: pd.read_json(d / f"{CELL}_{s['tid']}_INTERNAL.json", orient="split", dtype=False, convert_dates=False, precise_float=True) for s in specs}
    T = {s["tid"]: _masked(s, exact[s["tid"]]) for s in specs}
    text = prose(T, fz["outcome"])
    words = text + "\n" + "\n".join(f"{s['title']} {s['note'] or ''}" for s in specs)
    bad = check_tables(T, exact, specs) + [f"text: the number {n} is in no released table" for n in check_prose(text.split("\n", 1)[-1] if "\n" in text else "", T)]
    if re.search(r"/home/|gs://|Traceback|_INTERNAL", words):
        bad.append("text: a path or a raw error")
    if bad:
        raise RuntimeError("RELEASE REFUSED: " + "; ".join(bad))
    # C.show is the kit's own guard: it refuses identifiers and writes the footnote with the CDR and code hash.
    shutil.rmtree(run / "tables", ignore_errors=True)
    old, C.STATE["run"], C.STATE["cell"] = C.STATE["run"], run, CELL
    for s in specs:
        C.show(s["tid"], s["title"], T[s["tid"]][0], counts=T[s["tid"]][1], partitions=[],
               note=" ".join(x for x in (s["note"], ROUND_NOTE if T[s["tid"]][1] else "") if x))
    idx = pd.read_csv(run / "tables" / "_index.csv", dtype=str)
    C.STATE["run"] = old
    final = run / "RELEASE_FOR_REVIEW"
    out = run / ".RELEASE_INCOMPLETE_INTERNAL"
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir()
    with open(out / "ALL_TABLES.txt", "w") as fh:
        fh.write(f"TOPIC 10 | {fz['version']} | CDR {fz['cdr']} | code {sha}\n")
        fh.write(f"RELEASE CHECK: PASS, {len(specs)} tables, text and figures checked together\n\n{text}\n")
        for _, r in idx.iterrows():
            t = pd.read_csv(run / "tables" / r["file"], dtype=str, keep_default_na=False)
            fh.write(f"\n=== {r['tid']} | {r['title']}\n{t.to_csv(index=False)}{r['footnote']}\n")
    if figures and "12" in T:
        import make_figures                                                   # draws from ALL_TABLES.txt and nothing else
        make_figures.main(str(out / "ALL_TABLES.txt"), str(out))
    shutil.rmtree(final, ignore_errors=True)
    out.rename(final)
    return final / "ALL_TABLES.txt"
