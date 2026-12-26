"""extract34.py - validated extraction and the gates G0 to G8 of protocol 34.

Every query is this topic's own, so a cached table made under another definition can never be reused by mistake. What is
saved is saved under t34_* names, with a fingerprint of the definitions; a changed definition makes it fetch again.
Gates raise Stop, which the runner turns into a gate table and nothing else.
"""
import hashlib
import json
import re

import numpy as np
import pandas as pd

import aou_core as C
import config34 as K
import pmcore as P
import wbres as W


class Stop(Exception):
    """A gate that did not pass."""


GATES = []


def gate(gid, what, ok, detail, stops=True):
    GATES.append({"gate": gid, "check": what, "result": "PASS" if ok else ("STOP" if stops else "NOTE"), "detail": detail})
    print(f"{gid} {GATES[-1]['result']}: {what}. {detail}", flush=True)
    if stops and not ok:
        raise Stop(f"{gid}: {what}. {detail}")


def share(x):
    """A share as text for a gate row: coarse on purpose, so it cannot be turned back into a small count."""
    x = float(x)
    return "none" if x == 0 else "under 0.5%" if x < 0.005 else "over 99.5%, not all" if 0.995 < x < 1 else f"about {100 * x:.0f}%"


# ------------------------------------------------------------------------------------------------ SQL
COLUMNS_SQL = """
SELECT table_name, column_name FROM `{CDR}`.INFORMATION_SCHEMA.COLUMNS
WHERE table_name IN UNNEST(@tables)
"""
DX_SQL = """
WITH ev AS (
  SELECT person_id, condition_source_concept_id AS cid, condition_start_date AS d
  FROM `{CDR}.condition_occurrence` WHERE condition_source_concept_id IN UNNEST(@ids)
  UNION ALL
  SELECT person_id, observation_source_concept_id AS cid, observation_date AS d
  FROM `{CDR}.observation` WHERE observation_source_concept_id IN UNNEST(@ids)
  UNION ALL
  SELECT person_id, procedure_source_concept_id AS cid, procedure_date AS d
  FROM `{CDR}.procedure_occurrence` WHERE procedure_source_concept_id IN UNNEST(@ids)
)
SELECT person_id, set_key, MIN(d) AS first_date, MAX(d) AS last_date, COUNT(DISTINCT d) AS n_dates
FROM (SELECT person_id, d, CASE {CASES} END AS set_key FROM ev)
WHERE set_key IS NOT NULL AND d IS NOT NULL
GROUP BY person_id, set_key
"""
PERSON_SQL = """
SELECT p.person_id, p.birth_datetime, cs.concept_name AS sex, cr.concept_name AS race, ce.concept_name AS ethnicity
FROM `{CDR}.person` p
LEFT JOIN `{CDR}.concept` cs ON cs.concept_id = p.sex_at_birth_concept_id
LEFT JOIN `{CDR}.concept` cr ON cr.concept_id = p.race_concept_id
LEFT JOIN `{CDR}.concept` ce ON ce.concept_id = p.ethnicity_concept_id
"""


# ------------------------------------------------------------------------------------------------ saved state
def fingerprint():
    """Definitions that decide what the extraction returns."""
    what = {k: getattr(K, k) for k in ("CODES", "QUESTIONS", "CDR_EXPECTED", "TABLE_NAME", "RELEASE")}
    what["comorbid"] = {k: P.DX[k] for k in K.COMORBID}
    what["cdr"] = C.CFG["cdr"]
    what["sql"] = [DX_SQL, PERSON_SQL, P.SURVEY_SQL, P.VISIT_SQL, C.PRIMARY_CONSENT_SQL]
    return hashlib.sha256(json.dumps(what, sort_keys=True, default=str).encode()).hexdigest()[:16]


def cached(name, refresh, make):
    """Saved result of `make` if it was made under these exact definitions; otherwise run it and save."""
    tag = C.load_state(f"t34_{name}_made", internal=False, required=False)
    if not refresh and tag is not None and str(tag["fingerprint"].iloc[0]) == fingerprint():
        d = C.load_state(f"t34_{name}", required=False)
        if d is not None:
            print(f"   {name}: reused, same definitions")
            return d
    d = make()
    C.save_state(d, f"t34_{name}")
    C.save_state(pd.DataFrame({"fingerprint": [fingerprint()]}), f"t34_{name}_made", internal=False)
    return d


# ------------------------------------------------------------------------------------------------ biospecimen table
def kind_of(name):
    """Specimen kind from a column name or a value, or None."""
    s = re.sub(r"[^a-z0-9]+", " ", str(name).lower())
    if re.search(r"plasma|\bpst\b", s) and not re.search(r"dna|whole blood|buffy coat", s):
        return "EDTA plasma" if "edta" in s else "PST plasma" if "pst" in s else "Plasma, tube not stated"
    if re.search(r"serum|\bsst\b", s) and not re.search(r"dna|whole blood|buffy coat", s):
        return "Serum"
    if "dna" in s:
        return "Saliva DNA" if "saliva" in s else "Blood DNA" if "blood" in s else "DNA, source not stated"
    return None


BLOOD_LIQUID = ("EDTA plasma", "PST plasma", "Plasma, tube not stated", "Serum")


def map_columns(columns, date_map=None):
    """Read the release's layout from its column names: {'layout', 'person', 'flags': {column: (kind, date column)}} for
    one row per person with flags, or {'layout': 'long', 'person', 'type', 'status', 'date'}. Raises Stop on ambiguity."""
    cols = list(columns)
    persons = [c for c in cols if re.fullmatch(r"person_id|research_id|participant_id", c, re.I)]
    if len(persons) != 1:
        raise Stop("G2: the biospecimen table must have exactly one person column")
    person = persons[0]
    dates = [c for c in cols if re.search(r"date|time", c, re.I) and re.search(r"DATE|TIME|STRING", str(columns[c]), re.I)]
    coll = [c for c in dates if re.search(r"collect|draw", c, re.I) and not re.search(r"releas|updat|snapshot|process|ship|birth|created|loaded", c, re.I)]
    flags = [c for c in cols if re.search(r"avail", c, re.I) and c not in dates and kind_of(c)]
    if flags:
        out = {}
        for f in flags:
            k = kind_of(f)
            if date_map and f in date_map:
                if date_map[f] not in coll:
                    raise Stop(f"G2: DATE_MAP names {date_map[f]}, which is not an eligible collection-date column")
                out[f] = (k, date_map[f])
                continue
            own = [c for c in coll if kind_of(c) == k]
            shared = [c for c in coll if kind_of(c) is None]
            if len(own) == 1:
                out[f] = (k, own[0])
            elif not own and len(shared) == 1:
                out[f] = (k, shared[0])
            elif k not in BLOOD_LIQUID:
                out[f] = (k, None)
            else:
                raise Stop(f"G2: the collection date of {f} is ambiguous (candidates: {own or shared or 'none'}). Set "
                           "DATE_MAP in the notebook cell from the release's data dictionary; it is not guessed")
        if len({k for k, _ in out.values()}) < len(out):
            raise Stop("G2: two availability columns read as the same specimen kind")
        return {"layout": "wide", "person": person, "flags": out}
    typ = [c for c in cols if re.fullmatch(r"(sample|specimen|biospecimen|material)_?(type|kind|name|category)", c, re.I)]
    status = [c for c in cols if re.search(r"avail|status", c, re.I) and c not in dates]
    if len(typ) == 1 and len(coll) == 1 and len(status) == 1:
        return {"layout": "long", "person": person, "type": typ[0], "date": coll[0], "status": status[0]}
    if len(typ) == 1 and not status:
        raise Stop("G2: the table lists specimens but has no availability status. A row is not proof of availability")
    raise Stop("G2: no availability columns, and no single type, status and collection-date column")


YES = {"yes", "y", "true", "t", "available", "1", "1.0"}
NO = {"no", "n", "false", "f", "not available", "unavailable", "0", "0.0"}


def read_flag(s):
    """available / not available / no status / unknown, from a closed vocabulary. Only an explicit positive value is ever
    'available'. An empty value is 'no status' (not documented, never available) when the column writes yes and leaves
    the rest empty; when the column also writes an explicit no, an empty value is 'unknown' and counts against gate G3."""
    v = s.astype("string").str.strip().str.lower()
    yes, no = v.isin(YES).fillna(False).astype(bool), v.isin(NO).fillna(False).astype(bool)
    blank = (v.isna() | v.isin({"", "nan", "none", "null"})).fillna(True).astype(bool) & bool(yes.any() and not no.any())
    return pd.Series(np.select([yes, no, blank], ["available", "not available", "no status"], "unknown"), index=s.index)


def find_table():
    hits = []
    for refresh in (False, True):                  # the saved listing may be older than the day the release was added
        hits = hits or [t for t in W.find(re.escape(K.RELEASE), refresh=refresh)
                        if K.RELEASE == t["dataset"] and t["table"] == K.TABLE_NAME]
    uniq = {t.fq: t for t in hits}
    gate("G1", f"the inventory is {K.RELEASE}.{K.TABLE_NAME}, exactly", len(uniq) == 1,
         "found" if len(uniq) == 1 else "found more than once" if uniq else "not found. Nothing with a similar name is "
         "used, nor the CDR's own specimen table. Add that release to this workspace and run the cell again")
    return next(iter(uniq.values()))


def biospecimen(t, max_gib, date_map=None):
    """One row per person, kind and date with its availability state."""
    m = map_columns(t["columns"], date_map)
    if m["layout"] == "wide":
        used = sorted({d for _, d in m["flags"].values() if d})
        sel = [f"CAST(b.{c} AS STRING) AS f{i}" for i, c in enumerate(m["flags"])]
        sel += [f"{t.day('b.' + c)} AS d{i}" for i, c in enumerate(used)]
        raw = P.qn(f"SELECT b.{m['person']} AS person_id, {', '.join(sel)} FROM {t.fq} b", [], "t34 biospecimen", max_gib=max_gib)
        parts = [pd.DataFrame({"person_id": raw["person_id"], "kind": k, "state": read_flag(raw[f"f{i}"]),
                               "date": C.to_date(raw[f"d{used.index(d)}"]) if d else pd.NaT})
                 for i, (c, (k, d)) in enumerate(m["flags"].items())]
        out = pd.concat(parts, ignore_index=True)
    else:
        st = f"CAST(b.{m['status']} AS STRING)"
        raw = P.qn(f"SELECT DISTINCT b.{m['person']} AS person_id, CAST(b.{m['type']} AS STRING) AS kind_text, "
                   f"{st} AS flag, {t.day('b.' + m['date'])} AS d FROM {t.fq} b", [], "t34 biospecimen", max_gib=max_gib)
        kinds = {v: kind_of(v) for v in raw["kind_text"].dropna().unique()}
        out = pd.DataFrame({"person_id": raw["person_id"], "kind": raw["kind_text"].map(kinds), "state": read_flag(raw["flag"]),
                            "date": C.to_date(raw["d"])})
        out["kind"] = out["kind"].fillna("Other or unread kind")
    out["date"] = pd.to_datetime(out["date"], errors="coerce")
    out = out.drop_duplicates()
    if out["person_id"].isna().any():
        raise Stop("G5: missing inventory participant key")
    # A contradiction at the same participant/kind/date cannot count as available.
    conflict = out.groupby(["person_id", "kind", "date"], dropna=False)["state"].transform("nunique").gt(1)
    out.loc[conflict, "state"] = "unknown"
    return out.drop_duplicates(), m


# ------------------------------------------------------------------------------------------------ the CDR side
def code_lists(max_gib):
    rx = "|".join([f"({a})|({b})" for a, b, _ in K.CODES.values()] + [f"({P.DX[k]})" for k in K.COMORBID])
    con = P.qn(P.CONCEPT_BY_CODE_SQL, [C.A("vocabs", "STRING", ["ICD10CM", "ICD9CM"]), C.S("rx", "STRING", rx)],
               "t34 source concepts", max_gib=max_gib)
    rows, problems = [], []
    for key, (i10, i9, name_rx) in K.CODES.items():
        for vocab, r in (("ICD10CM", i10), ("ICD9CM", i9)):
            m = con[con["vocabulary_id"].eq(vocab) & con["concept_code"].astype(str).str.match(r)]
            if m.empty:
                problems.append(f"{key} has no {vocab} code")
            off = m[~m["concept_name"].astype(str).str.contains(name_rx, case=False, regex=True)]
            problems += [f"{key}: {c} is named '{n}'" for c, n in zip(off["concept_code"], off["concept_name"])]
            rows.append(m.assign(set_key=key))
    for key in K.COMORBID:
        rows.append(con[con["concept_code"].astype(str).str.contains(P.DX[key], regex=True)].assign(set_key=key))
    codes = pd.concat(rows, ignore_index=True)
    dup = codes.loc[codes.duplicated("concept_id", keep=False), "concept_code"].unique()
    if len(dup):
        problems.append("codes in two families: " + ", ".join(sorted(dup)[:5]))
    gate("G6", "code lists resolve in both coding systems and mean what they should", not problems,
         "; ".join(problems[:6]) or "all families resolved; every code is printed in table 2")
    return codes


def diagnoses(codes, max_gib):
    prm, cases = [C.A("ids", "INT64", sorted(int(i) for i in codes["concept_id"].unique()))], []
    for k, g in codes.groupby("set_key"):
        prm.append(C.A(f"ids_{k}", "INT64", sorted(int(i) for i in g["concept_id"].unique())))
        cases.append(f"WHEN cid IN UNNEST(@ids_{k}) THEN '{k}'")
    d = P.qn(DX_SQL.replace("{CASES}", " ".join(cases)), prm, "t34 diagnosis dates", max_gib=max_gib)
    for c in ("first_date", "last_date"):
        d[c] = pd.to_datetime(C.to_date(d[c]))
    return d


def program_flags(have, max_gib):
    """Upstream components recorded in cb_search_person. A flag that is zero for nearly everyone is reported as not
    populated: public reports say v9's genomic flags are, and a filter on one would delete the whole cohort."""
    cols = have.get("cb_search_person", set())
    want = {"Physical measurements": ["has_physical_measurement_data"], "Survey": ["has_ppi_survey_data"],
            "EHR": ["has_ehr_data"], "Genomic data": ["has_whole_genome_variant", "has_array_data"]}
    use = {k: [c for c in v if c in cols] for k, v in want.items()}
    use = {k: v for k, v in use.items() if v}
    if not use:
        return pd.DataFrame({"person_id": pd.Series(dtype="int64")}), {k: "not in this CDR" for k in want}
    sel = ", ".join(f"GREATEST({', '.join(f'COALESCE(CAST({c} AS INT64), 0)' for c in v)}, 0) AS c{i}"
                    for i, v in enumerate(use.values()))
    d = P.qn(f"SELECT person_id, {sel} FROM `{{CDR}}.cb_search_person`", [], "t34 programme data flags", max_gib=max_gib)
    d = d.rename(columns={f"c{i}": k for i, k in enumerate(use)})
    status = {k: "not in this CDR" for k in want if k not in use}
    for k in use:
        ok = len(d) and pd.to_numeric(d[k], errors="coerce").gt(0).mean() >= K.MIN_FLAG_POPULATED
        status[k] = "verified" if ok else "not populated in this CDR"
    return d, status


def answers(raw):
    """One level per person and question. The earliest answer wins; ties are broken by answer code (M28)."""
    out, unmapped = {}, {}
    raw = raw.assign(answer_code=raw["answer_code"].astype("string").fillna(""), answer=raw["answer"].astype("string").fillna(""))
    raw = raw.sort_values(["person_id", "first_date", "answer_code"], kind="stable")
    for var, code in K.QUESTIONS.items():
        g = raw[raw["question_code"].eq(code)].drop_duplicates("person_id").set_index("person_id")
        text = (g["answer_code"] + " " + g["answer"]).str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
        lev = pd.Series(pd.NA, index=g.index, dtype="object")
        for rx, label in K.ANSWERS[var]:
            lev = lev.mask(lev.isna() & text.str.contains(rx, regex=True), label)
        skip = text.str.contains(K.SKIP_RX, regex=True)
        lev = lev.mask(lev.isna() & skip, K.NR)
        unmapped[var] = float(lev.isna().mean()) if len(lev) else 1.0
        out[var] = lev.fillna(K.NR)
    return out, unmapped


def race_ethnicity(p):
    r = p["race"].astype("string").fillna("").str.strip().str.lower()
    e = p["ethnicity"].astype("string").fillna("").str.strip()
    lev = r.map(K.RACE).where(~r.isin(K.RACE_NR), K.NR).astype("object")
    lev = lev.mask(e.eq(K.HISPANIC), K.HISPANIC)
    return lev.fillna(K.NR), float((lev.isna()).mean())


# ------------------------------------------------------------------------------------------------ everything, in gate order
def run(max_gib=120, refresh=False, date_map=None, ehr_rx=r"^EHR site"):
    ok = C.bq_preflight()
    gate("G0", "BigQuery answers and the CDR is v9", ok and C.CFG["cdr"].split(".")[-1] == K.CDR_EXPECTED,
         f"CDR {C.CFG['cdr'].split('.')[-1] or 'not set'}, expected {K.CDR_EXPECTED}")
    t = find_table()
    try:
        cmap = map_columns(t["columns"], date_map)
    except Stop as exc:
        gate("G2", "availability and collection-date columns are read without guessing", False,
             str(exc).removeprefix("G2: ") + ". Columns: " + ", ".join(t["columns"]))
    kinds = [k for k, _ in cmap["flags"].values()] if cmap["layout"] == "wide" else []
    gate("G2", "availability and collection-date columns are read without guessing",
         cmap["layout"] == "long" or any(k in BLOOD_LIQUID for k in kinds),
         "; ".join(f"{c} = {k}, dated by {d or 'nothing'}" for c, (k, d) in cmap["flags"].items()) if kinds else
         f"one row per specimen: type {cmap.get('type')}, date {cmap.get('date')}, status {cmap.get('status')}")

    have = P.qn(COLUMNS_SQL, [C.A("tables", "STRING", ["person", "cb_search_person"])], "t34 columns")
    have = have.groupby("table_name")["column_name"].agg(set).to_dict() if len(have) else {}
    if "sex_at_birth_concept_id" not in have.get("person", set()):
        gate("G8", "sex assigned at birth is in the person table", False, "sex_at_birth_concept_id is not a column here")

    # Cheap things first: a code list or a flag that is wrong should stop the run before the large scan.
    codes = code_lists(max_gib)
    bio = cached("bio_" + hashlib.sha256(json.dumps({"mapping": cmap, "table": t.fq}, default=str).encode()).hexdigest()[:8], refresh,
                 lambda: biospecimen(t, max_gib, date_map)[0])
    bl = bio[bio["kind"].isin(BLOOD_LIQUID)]
    unk = bl["state"].eq("unknown").mean() if len(bl) else 1.0
    unknown_kind = bio["kind"].eq("Other or unread kind") & bio["state"].eq("available")
    yes, none = (bl["state"].eq("available").mean(), bl["state"].eq("no status").mean()) if len(bl) else (0, 0)
    gate("G3", "plasma and serum availability values are understood", yes > 0 and unk <= K.MAX_UNKNOWN_FLAG and not unknown_kind.any(),
         f"explicitly available: {share(yes)}; unreadable: {share(unk)}; empty: {share(none)} (never counted as available)"
         if len(bl) and not unknown_kind.any() else "no plasma or serum rows, or explicitly available rows with an unrecognized specimen kind")

    per = cached("persons", refresh, lambda: P.qn(PERSON_SQL, [], "t34 persons", max_gib=max_gib))
    con = cached("consent", refresh, lambda: P.qn(C.PRIMARY_CONSENT_SQL, [], "t34 consent", max_gib=max_gib))
    con["consent"] = pd.to_datetime(C.to_date(con["primary_consent_date"]))
    consent = con.dropna(subset=["consent"]).groupby("person_id")["consent"].min()
    link = bio["person_id"].drop_duplicates().isin(per["person_id"]).mean()
    gate("G5", "table people are in the CDR, once each", link >= K.MIN_LINKED and not per["person_id"].duplicated().any(),
         f"linked: {share(link)}")

    av = bl[bl["state"].eq("available")]
    dated = av["date"].notna().mean() if len(av) else 0.0
    w = av.dropna(subset=["date"])
    before = (w["person_id"].map(consent).isna() | (w["date"] < w["person_id"].map(consent))).mean() if len(w) else 1.0
    early = (w["date"] < pd.Timestamp(K.PROGRAM_START)).mean() if len(w) else 1.0
    gate("G4", "collection dates are present and possible",
         dated >= K.MIN_DATED and before <= K.MAX_EARLY and early <= K.MAX_EARLY,
         f"dated: {share(dated)}; before consent: {share(before)}; before the programme began: {share(early)}")
    bio["valid_date"] = (bio["date"].notna() & bio["date"].ge(pd.Timestamp(K.PROGRAM_START))
                         & bio["date"].ge(bio["person_id"].map(consent)))

    flags, status = program_flags(have, max_gib)
    listed = pd.Index(bio["person_id"].unique())
    checks = {}
    for k, s in status.items():
        if s == "verified":
            f = flags.set_index("person_id")[k].reindex(listed).fillna(0).gt(0).mean()
            checks[k] = f
            if f < K.MIN_RULE_HOLDS:
                status[k] = "populated, but not a condition of being listed"
    gate("G7", "listed people have the upstream data the documentation describes",
         bool(checks) and all(v >= K.MIN_RULE_HOLDS for v in checks.values()),
         "; ".join(f"{k}: {status[k]}" + (f" ({share(checks[k])} of listed people)" if k in checks else "") for k in status),
         stops=False)

    sv = cached("survey", refresh, lambda: P.qn(P.SURVEY_SQL, [C.A("qcodes", "STRING", sorted(K.QUESTIONS.values()))],
                                                "t34 survey answers", max_gib=max_gib))
    ans, unmapped = answers(sv)
    race, ur = race_ethnicity(per)
    unmapped["race_ethnicity"] = ur
    gate("G8", "survey and demographic answers map to the protocol's levels", max(unmapped.values()) <= K.MAX_UNMAPPED,
         "unmapped: " + "; ".join(f"{k} {share(v)}" for k, v in unmapped.items()))

    # Keep EHR visit dates until the index-specific summaries are made in memory.
    # Aggregate same-day records only in SQL; never use post-index visits for capture. Visit days are fetched only for people
    # with a code of one of the five diseases, whatever the phenotype rule: all participants' visit days may not fit in memory.
    # Everyone else is needed only as "has an EHR visit" (table 3b), one row per person.
    visit_sql = """SELECT v.person_id, v.visit_start_date AS visit_date, COUNT(DISTINCT v.visit_occurrence_id) AS n_visits
FROM `{CDR}.visit_occurrence` v
{SRC_JOIN}
WHERE REGEXP_CONTAINS(COALESCE({SRC_EXPR}, ''), @ehr_rx) AND v.visit_start_date IS NOT NULL
  AND v.person_id IN (
    SELECT person_id FROM `{CDR}.condition_occurrence` WHERE condition_source_concept_id IN UNNEST(@ids)
    UNION DISTINCT SELECT person_id FROM `{CDR}.observation` WHERE observation_source_concept_id IN UNNEST(@ids)
    UNION DISTINCT SELECT person_id FROM `{CDR}.procedure_occurrence` WHERE procedure_source_concept_id IN UNNEST(@ids))
GROUP BY 1,2"""
    any_sql = """SELECT DISTINCT v.person_id
FROM `{CDR}.visit_occurrence` v
{SRC_JOIN}
WHERE REGEXP_CONTAINS(COALESCE({SRC_EXPR}, ''), @ehr_rx) AND v.visit_start_date IS NOT NULL"""
    key = hashlib.sha256((visit_sql + any_sql + ehr_rx).encode()).hexdigest()[:12]
    everyone = cached("ehr_people_" + key, refresh, lambda: P.qn(P.with_src(any_sql, "visit_occurrence", "v"),
                                                 [C.S("ehr_rx", "STRING", ehr_rx)], "t34 people with an EHR visit", max_gib=max_gib))
    if not len(everyone):
        gate("G5", "EHR visits can be told from other sources", False, f"no visit has a src_id matching {ehr_rx}")
    ids = sorted(int(i) for i in codes.loc[codes["set_key"].isin(list(K.DISEASES)), "concept_id"].unique())
    vis = cached("visit_days_" + key, refresh, lambda: P.qn(P.with_src(visit_sql, "visit_occurrence", "v"),
                                                 [C.S("ehr_rx", "STRING", ehr_rx), C.A("ids", "INT64", ids)],
                                                 "t34 EHR visits", max_gib=max_gib))
    dx = cached("dx", refresh, lambda: diagnoses(codes, max_gib))

    per = per.assign(birth=pd.to_datetime(C.to_date(per["birth_datetime"])), race_ethnicity=race.values,
                     consent=per["person_id"].map(consent),
                     sex=per["sex"].where(per["sex"].isin(["Female", "Male"]), K.NR).astype("object"))
    for v in K.QUESTIONS:
        per[v] = per["person_id"].map(ans[v]).fillna(K.NR)
    vis = vis.assign(visit_date=pd.to_datetime(C.to_date(vis["visit_date"])))
    return {"persons": per, "bio": bio, "dx": dx, "visits": vis, "ehr_people": everyone["person_id"], "flags": flags, "flag_status": status, "codes": codes,
            "layout": cmap, "release": t.label}
