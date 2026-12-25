"""fnd_pipeline.py - topic 03. Resolve codes -> build both arms -> GATES -> outcomes -> models -> freeze -> release gate.

Nothing about an outcome is queried until every design gate has passed. Participant-level frames go to the state folder,
and complete numerical tables to <run>/INTERNAL; both carry _INTERNAL in the name and stay in the Workbench. What may
leave is written once, at the end, by fnd_release, after it has looked at every table, caption and figure together."""
import hashlib
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

import aou_core as C
import fnd_config as F
import fnd_core as K
import fnd_release as R
import fnd_sql as Q
import pmcore as P

HERE = Path(__file__).resolve().parent
STEP = {"now": "start"}
SHOWN = {}                       # {arm: {group released: who is in it}}, for the joint check at the end
GIB = {"used": 0.0, "cap": 600.0, "one": 200.0}


# ------------------------------------------------------------------------------------------------ plumbing
def step(name):
    STEP["now"] = name
    print(f"[{time.strftime('%H:%M:%S')}] {name}", flush=True)


def run_q(sql, prms, label):
    """One query, inside a per-query cap and a cap for the whole run. The scan size is the bill, so it is printed."""
    if not C.CFG.get("q_override"):
        bq = C._bq()
        bp = [bq.ArrayQueryParameter(p.name, p.typ, p.value) if p.array else
              bq.ScalarQueryParameter(p.name, p.typ, p.value) for p in prms]
        gib = int(C._client().query(sql.replace("{CDR}", C.CFG["cdr"]), job_config=bq.QueryJobConfig(
            query_parameters=bp, dry_run=True, use_query_cache=False)).total_bytes_processed or 0) / 1024 ** 3
        if gib > GIB["one"] or GIB["used"] + gib > GIB["cap"]:
            raise K.GateStop(f"scan budget: '{label}' would read {gib:.0f} GiB with {GIB['used']:.0f} already used "
                             f"(limits: {GIB['one']:.0f} per query, {GIB['cap']:.0f} per run)")
        GIB["used"] += gib
    return P.qn(sql, prms, label)


def code_hash():
    own = [HERE / f for f in ("fnd_config.py", "fnd_sql.py", "fnd_core.py", "fnd_pipeline.py", "fnd_release.py")]
    return hashlib.sha256(b"".join(f.read_bytes() for f in own)).hexdigest()[:12]


def cached(name, tag, fn, refresh=False):
    """Extraction is paid for once: a restart with the same definitions, CDR and people reads the saved copy."""
    key = hashlib.sha256("|".join([(HERE / "fnd_config.py").read_text(), (HERE / "fnd_sql.py").read_text(),
                                   C.CFG["cdr"], str(tag)]).encode()).hexdigest()[:10]
    nm = f"fnd03_{name}_{key}"
    if not refresh and C.has_state(nm):
        print(f"   {name}: saved copy reused, nothing queried")
        return C.load_state(nm)
    d = fn()
    C.save_state(d, nm)
    return d


def show(tid, title, df, raw=None, **k):
    """Print and save the masked table; keep the complete one beside it, inside the Workbench only."""
    d = C.STATE["run"] / "INTERNAL"
    d.mkdir(parents=True, exist_ok=True)
    (df if raw is None else raw).to_csv(d / f"FND03_{tid}_INTERNAL.csv", index=False)
    return C.show(tid, title, df, **k)


def stop_if(cond, why):
    if cond:
        raise K.GateStop(why)


# ------------------------------------------------------------------------------------------------ 1. vocabulary
def preflight(ehr_rx):
    step("1. preflight")
    stop_if(not C.CFG["cdr"].endswith(F.CDR_DATASET), f"this protocol is written for CDR {F.CDR_DATASET}")
    need = {"person": ["person_id", "birth_datetime", "race_concept_id", "ethnicity_concept_id"],
            "visit_occurrence": ["person_id", "visit_concept_id", "visit_start_date"],
            "condition_occurrence": ["condition_source_concept_id", "condition_concept_id", "condition_start_date"],
            "observation": ["observation_source_concept_id", "observation_date"],
            "procedure_occurrence": ["procedure_source_concept_id", "procedure_date"],
            "measurement": [], "drug_exposure": ["drug_concept_id", "drug_exposure_start_date"]}
    col = run_q(Q.COLUMNS, [C.A("tables", "STRING", sorted(need))], "column check")
    have = set(zip(col["table_name"].astype(str), col["column_name"].astype(str)))
    miss = [f"{t}.{c}" for t, cs in need.items() for c in cs if (t, c) not in have]
    stop_if(miss, "the CDR lacks columns this study reads: " + ", ".join(miss))
    join, expr = P.resolve_src("visit_occurrence", "v")
    stop_if("NULL" in expr, "src_id was not found for visit_occurrence, so EHR encounters cannot be told from "
                            "programme records")
    sex = "sex_at_birth_concept_id" if ("person", "sex_at_birth_concept_id") in have else "gender_concept_id"
    return {"src": (join, expr), "sex_col": sex, "ehr_rx": ehr_rx}


def with_src(sql, ctx):
    return sql.replace("{SRC_JOIN}", ctx["src"][0]).replace("{SRC_EXPR}", ctx["src"][1])


def names(vocabs, rx, label):
    d = run_q(Q.NAMES, [C.A("vocabs", "STRING", vocabs), C.S("rx", "STRING", rx)], label)
    if not len(d):
        return pd.DataFrame(columns=["concept_id", "concept_name", "vocabulary_id", "concept_code", "domain_id"])
    d["concept_id"] = d["concept_id"].astype(int)
    d["concept_code"] = d["concept_code"].astype(str)
    return d


def resolve_codes():
    step("2. code lists: resolve every code by its own name")
    icd = ["ICD10CM", "ICD9CM"]
    fam, rej = [], []

    def add(key, d, name_rx):
        ok = d["concept_name"].astype(str).str.contains(name_rx, case=False, regex=True)
        fam.append(d.loc[ok].assign(set_key=key))
        rej.append(d.loc[~ok].assign(set_key=key))

    ex = names(icd, F.EXCLUDE_RX, "dissociative and conversion codes")
    add("exclude", ex, F.EXCLUDE_NAME_RX)
    add("fnd", ex.loc[ex["concept_code"].isin(F.STRICT + F.ICD9_FND)], F.FND_NAME_RX)
    allrx = "|".join(f"(?:{rx})" for rx, _ in F.DX.values())
    dx = names(icd, allrx, "diagnosis and symptom codes")
    for k, (rx, nrx) in F.DX.items():
        add(k, dx.loc[dx["concept_code"].str.contains(rx.replace("(", "(?:"), regex=True)], nrx)
    px = names(["CPT4", "ICD10PCS", "ICD9Proc"], "|".join(f"(?:{rx})" for rx, _ in F.PX.values()), "procedure codes")
    for k, (rx, nrx) in F.PX.items():
        add(k, px.loc[px["concept_code"].str.contains(rx.replace("(", "(?:"), regex=True)], nrx)
    codes, rejected = pd.concat(fam, ignore_index=True), pd.concat(rej, ignore_index=True)
    n = codes.groupby("set_key").size()
    show("1", "Code lists resolved in this CDR (vocabulary entries, not people)", pd.DataFrame(
        [{"family": k, "codes_resolved": int(n.get(k, 0)),
          "codes_dropped_by_name": int((rejected["set_key"] == k).sum()),
          "examples": "; ".join(codes.loc[codes["set_key"].eq(k)].sort_values("concept_code")["concept_code"].head(4))}
         for k in ["fnd", "exclude", *F.DX, *F.PX]]), counts=[],
        note="Vocabulary entries carry no participant information. A code whose name does not match its family is dropped.")
    if len(rejected):
        show("1b", "Codes dropped because the name did not match (read these)",
             rejected[["set_key", "concept_code", "concept_name"]].drop_duplicates(), counts=[], max_rows=80)
    f = codes.loc[codes["set_key"].eq("fnd")]
    show("1c", "The FND codes and their names", f[["vocabulary_id", "concept_code", "concept_name"]], counts=[])
    lost = [c for c in F.STRICT if c not in set(f["concept_code"])]
    stop_if(lost, "FND codes missing from the vocabulary or named as something else: " + ", ".join(lost))
    empty = [k for k in [*F.DX, *F.PX_REQUIRED] if not n.get(k, 0)]
    stop_if(empty, "code families that resolved to nothing: " + ", ".join(empty))
    std = run_q(Q.MAPS_TO, [C.A("ids", "INT64", ex["concept_id"].tolist())], "standard concepts of dissociative and conversion codes")
    ok = std["concept_name"].astype(str).str.contains(F.EXCLUDE_NAME_RX + "|non-?epileptic|functional", case=False)
    std = std.loc[ok]
    vc = run_q(Q.VISIT_CLASSES, [C.A("names", "STRING", sorted(F.VISIT_ROOTS))], "visit classes")
    vc["cls"] = vc["root_name"].map(F.VISIT_ROOTS)
    missing = {"emergency room visit", "inpatient visit", "outpatient visit"} - set(vc["root_name"])
    stop_if(missing, "standard visit concepts not found: " + ", ".join(sorted(missing)))
    ing = run_q(Q.INGREDIENTS, [C.A("names", "STRING", list(F.ASM))], "antiseizure ingredients")
    stop_if(not len(ing), "no antiseizure ingredient resolved")
    show("1d", "Antiseizure ingredients found", pd.DataFrame({"ingredients": ["; ".join(sorted(ing["ingredient"]))]}), counts=[])
    return {"codes": codes, "exclude_ids": sorted(set(ex["concept_id"].astype(int))), "std": sorted(set(std["standard_id"].astype(int))), "visit": vc,
            "ing": sorted(set(ing["concept_id"].astype(int)))}


def keymap(codes, keys):
    d = codes.loc[codes["set_key"].isin(keys), ["concept_id", "set_key"]].drop_duplicates()
    return C.S("keymap", "STRING", ",".join(f"{int(a)}|{b}" for a, b in zip(d["concept_id"], d["set_key"])))


def cohort_prm(d):
    u = d[["person_id", "index_date"]].drop_duplicates().sort_values(["person_id", "index_date"])
    return C.S("cohort", "STRING", ",".join(f"{int(p)}|{t:%Y-%m-%d}" for p, t in zip(u["person_id"], u["index_date"])))


# ------------------------------------------------------------------------------------------------ 2. people
def fnd_people(codes, refresh):
    """One row per person ever given a strict or ICD-9 conversion code: the first date, what was coded that day, and
    whether it was coded again in the repeat interval (by a strict code; by either kind for the broad phenotype)."""
    rows = cached("fnd_rows", "", lambda: run_q(Q.FND_ROWS, [
        C.A("src", "INT64", codes["exclude_ids"]), C.A("std", "INT64", codes["std"] or [-1])],
        "dissociative and conversion records"), refresh)
    rows["d"] = C.to_date(rows["d"])
    rows = rows.loc[rows["d"].ge("1990-01-01") & rows["d"].lt(F.CDR_CUTOFF)]
    never = set(rows["person_id"])                                         # may not be comparators
    f = rows.merge(codes["codes"].loc[codes["codes"]["set_key"].eq("fnd"), ["concept_id", "concept_code"]],
                   left_on="cid", right_on="concept_id")
    first = f.groupby("person_id")["d"].min().rename("index_date")
    f = f.merge(first, on="person_id")
    f["domain"] = f["concept_code"].map(F.FND_DOMAIN)
    f["strict"] = f["concept_code"].isin(F.STRICT)
    day0 = f.loc[f["d"].eq(f["index_date"])].groupby("person_id").agg(
        strict=("strict", "max"), index_date=("index_date", "first"),
        nd=("domain", lambda s: s[f.loc[s.index, "strict"]].nunique()),
        domain=("domain", lambda s: (s[f.loc[s.index, "strict"]].tolist() or s.tolist())[0])).reset_index()
    day0["domain"] = np.where(day0["nd"] > 1, "mixed", day0["domain"])     # two presentations coded on one day
    f["again"] = (f["d"] - f["index_date"]).dt.days.between(*F.REPEAT_DAYS)
    day0["again_strict"] = day0["person_id"].isin(f.loc[f["again"] & f["strict"], "person_id"])
    day0["again_any"] = day0["person_id"].isin(f.loc[f["again"], "person_id"])
    std_only = rows.loc[rows["route"].eq("standard"), "person_id"].nunique() if len(rows) else 0
    show("2", "How FND is recorded (people, rounded to 50)", pd.DataFrame(
        [{"group": f"ever coded {c}", "people": K.r50(f.loc[f["concept_code"].eq(c), "person_id"].nunique())}
         for c in F.STRICT + F.ICD9_FND] +
        [{"group": "first conversion code is F44.4-F44.7", "people": K.r50(day0["strict"].sum())},
         {"group": "of those, F44.4-F44.7 again 30-365 days later", "people": K.r50((day0["strict"] & day0["again_strict"]).sum())},
         {"group": "any other F44 / 300.1x code and no FND code", "people": K.r50(len(never - set(f["person_id"])))},
         {"group": "a record reached only through the standard concept", "people": K.r50(std_only)}]), counts=[],
        note="Nobody in any row may serve as a comparator. The last row is a capture check, not a case source.")
    return day0.drop(columns="nd"), never


def describe(cand, person):
    """Attach the matching variables. Used for cases and candidates alike."""
    d = cand.copy()
    for c in ("index_date", "first_visit"):
        d[c] = C.to_date(d[c]).to_numpy()
    d = d.merge(person, on="person_id")
    d["age"] = (d["index_date"] - d["birth"]).dt.days / 365.25
    d = d.loc[d["age"].ge(F.AGE_MIN)].copy()
    d["anchor_days"] = d["anchor_days"].astype(int)
    d["band"] = d["anchor_days"].map(K.band)
    d["era"] = np.where(d["index_date"] >= pd.Timestamp(F.ICD10_START), "icd10", "icd9")
    d["index_ord"] = (d["index_date"] - pd.Timestamp("2000-01-01")).dt.days
    d["index_year"] = 2000 + d["index_ord"] / 365.25
    d["log_anchor"] = np.log(d["anchor_days"])
    d["lookback_years"] = (d["index_date"] - d["first_visit"]).dt.days / 365.25
    return d.reset_index(drop=True)


def people(codes, ctx, refresh):
    step("3. cases: first recorded FND code")
    fnd, never = fnd_people(codes, refresh)
    fnd = fnd.loc[fnd["index_date"].le(F.LAST_INDEX) & (~fnd["strict"] | fnd["index_date"].ge(F.ICD10_START))].reset_index(drop=True)
    main_ids = set(fnd.loc[fnd["strict"] & fnd["again_strict"], "person_id"])
    stop_if(len(main_ids) < F.GATE_MIN_CASES, f"fewer than {F.GATE_MIN_CASES} people with a repeated F44.4-F44.7 code")

    def get_person():
        d = run_q(Q.PERSON.replace("{SEX_COL}", ctx["sex_col"]), [], "person")
        d["birth"] = C.to_date(d["birth"])
        r = P.race_ethnicity(d)
        d = d.merge(r[["person_id", "race", "hispanic"]], on="person_id")
        s = d["sex"].fillna("").astype(str).str.strip()
        s = s.str.replace(r"^(?:Sex At Birth|Gender Identity): ", "", regex=True).str.capitalize()
        d["sex"] = s.where(s.isin(["Male", "Female"]), "Other or not reported")
        return d[["person_id", "birth", "sex", "race", "hispanic"]]
    person = cached("person", ctx["sex_col"], get_person, refresh)
    base = [C.S("ehr_rx", "STRING", ctx["ehr_rx"]), C.S("min_index", "STRING", F.MIN_INDEX),
            C.S("last_index", "STRING", F.LAST_INDEX)]
    prm = cohort_prm(fnd)
    ca = cached("cases", hashlib.sha256(prm.value.encode()).hexdigest() + ctx["ehr_rx"], lambda: run_q(
        with_src(Q.CAND_CASES + Q.ANCHOR, ctx), [prm] + base, "cases: the anchor year"), refresh)
    stop_if(not len(ca), "no case has an EHR encounter in the anchor year: check EHR_SRC_RX against P00 table 4")
    cases = describe(ca, person).drop(columns="coded_again").merge(fnd.drop(columns="index_date"), on="person_id")
    n_strict = int(fnd["strict"].sum())
    st = cases.loc[cases["strict"] & cases["again_strict"]]
    n_anchor = int(ca["person_id"].isin(main_ids).sum())
    step("4. comparators: neurologic symptom codes and first neurologic diagnoses")
    keys = [k for k in F.DX if k.startswith(("sym_", "dx_"))]
    km = keymap(codes["codes"], keys)
    pool = cached("pool", hashlib.sha256(km.value.encode()).hexdigest() + ctx["ehr_rx"], lambda: run_q(
        with_src(Q.CAND_POOL + Q.ANCHOR, ctx), [km, C.S("again_lo", "INT64", F.REPEAT_DAYS[0]),
                                                C.S("again_hi", "INT64", F.REPEAT_DAYS[1])] + base, "comparator candidates: the anchor year"), refresh)
    stop_if(not len(pool), "no comparator candidate has an EHR encounter in the anchor year")
    pool = describe(pool.loc[~pool["person_id"].isin(never)], person)
    pool["coded_again"] = pool["coded_again"].astype(int).eq(1)
    flow = [("first conversion code is F44.4-F44.7, with a year of follow-up in the CDR", n_strict),
            ("F44.4-F44.7 recorded again 30-365 days later", len(main_ids)),
            ("1+ EHR encounter in days 731-1095 before it", n_anchor),
            (f"aged {F.AGE_MIN}+ on that day: eligible cases", len(st))]
    stop_if(len(st) < F.GATE_MIN_CASES, f"fewer than {F.GATE_MIN_CASES} eligible cases")
    return cases, pool, flow


# ------------------------------------------------------------------------------------------------ 3. design and gates
SMD_NUM = ["age", "index_year", "log_anchor", "lookback_years"]
SMD_CAT = ["sex", "race", "hispanic", "site", "band"]


def build(cases, pool, flow):
    """Every matched cohort, then the gates on the primary one. Blind: no outcome exists yet at this point."""
    step("5. matching and design gates (no outcome has been queried)")
    st = cases.loc[cases["strict"] & cases["again_strict"]].copy()
    sym1 = pool.loc[pool["set_key"].str.startswith("sym_")]                # one code is enough: sensitivity S3 only
    sym = sym1.loc[sym1["coded_again"]]
    dxp = pool.loc[pool["set_key"].str.startswith("dx_") & pool["coded_again"]]
    use_site = True
    A = K.match(st, sym, F.CASE_TO_SYMPTOM)
    if A["arm"].sum() < F.GATE_MIN_MATCHED * len(st):
        use_site = False
        A = K.match(st, sym, F.CASE_TO_SYMPTOM, use_site=False)
    n = int(A["arm"].sum())
    show("3", "Cohort flow (people, rounded to 50)", pd.DataFrame(
        [{"step": a, "people": K.r50(b)} for a, b in flow] +
        [{"step": "matched cases (primary analysis)", "people": K.r50(n)},
         {"step": "their matched comparators", "people": K.r50((A["arm"] == 0).sum())}]), counts=[],
        note="Rounded so that no step can be subtracted from another. Matching rule: " + (
            "recording site included." if use_site else "site dropped by the prespecified fallback; site is in the model."))
    stop_if(n < F.GATE_MIN_CASES, f"fewer than {F.GATE_MIN_CASES} matched cases")
    stop_if(n < F.GATE_MIN_MATCHED * len(st), f"under {F.GATE_MIN_MATCHED:.0%} of eligible cases could be matched")
    bal = K.smd_table(A, SMD_NUM, SMD_CAT)
    bal["flag"] = np.where(bal["SMD"].abs() > F.WARN_SMD, "above 0.10: adjusted in the model", "")
    if not use_site:
        bal.loc[bal["covariate"].str.startswith("site"), "flag"] = "not matched on: adjusted in the model"
    show("4", "Balance after matching (weighted standardized differences)", bal, counts=[])
    chk = bal if use_site else bal.loc[~bal["covariate"].str.startswith("site")]
    worst = chk.loc[chk["SMD"].abs() > F.GATE_MAX_SMD, "covariate"].tolist()
    stop_if(worst, f"still unbalanced beyond {F.GATE_MAX_SMD} after matching: " + ", ".join(worst))
    cs = {"primary": A,
          "no intensity matching": K.match(st, sym, F.CASE_TO_SYMPTOM, use_site=use_site, use_band=False),
          "diagnosis comparator": K.match(st, dxp, F.CASE_TO_DX, use_site=False),
          "single code": K.match(cases.loc[cases["strict"]], sym1, F.CASE_TO_SYMPTOM, use_site=use_site),
          "broad phenotype": K.match(cases.loc[cases["again_any"]], sym, F.CASE_TO_SYMPTOM, use_site=use_site)}
    return cs, use_site


def table_one(A):
    """The one table with exact counts. Every other cohort size in the output is rounded to 50."""
    d = A.assign(age_group=pd.cut(A["age"], [0, 30, 45, 60, 200], right=False,
                                  labels=["18-29", "30-44", "45-59", "60+"]).astype(str),
                 year_group=pd.cut(A["index_year"], [0, 2018, 2020, 2022, 2100], right=False,
                                   labels=["2015-2017", "2018-2019", "2020-2021", "2022-2023"]).astype(str),
                 encounters_in_anchor_year=A["band"].map({i: f"{a}-{b}" if b < 10 ** 5 else f"{a}+" for i, (a, b) in
                                                          enumerate(F.INTENSITY_BANDS)}))
    rows = [{"variable": "all", "level": "people", "n_FND": int(d["arm"].sum()), "n_comparator": int((d["arm"] == 0).sum())}]
    vs = ["domain", "age_group", "sex", "race", "hispanic", "year_group", "encounters_in_anchor_year"]
    for v in list(vs):                       # a variable whose level nearly equals a level already shown is left out whole
        for a in (0, 1):
            g = d.loc[d["arm"].eq(a)]
            lev = lambda cols: {f"{c}={x}": g[c].astype(str).eq(x).to_numpy() for c in cols for x in g[c].astype(str).unique()}
            if v in vs and K.unsafe_pairs(lev([v]), lev(vs[:vs.index(v)])):
                vs.remove(v)
    for v in vs:
        for lv, g in d.groupby(d[v].astype(str)):
            rows.append({"variable": v, "level": lv, "n_FND": int(g["arm"].sum()), "n_comparator": int((g["arm"] == 0).sum())})
    t = show("5", "Table 1. Matched cohort", pd.DataFrame(rows), counts=["n_FND", "n_comparator"], group_cols=["variable"],
         note="Comparators are shown unweighted, up to four per case. 'Not reported' is an answer level, never an exclusion.")
    for a, c in ((1, "n_FND"), (0, "n_comparator")):
        g = d.loc[d["arm"].eq(a)]
        SHOWN[a] = {f"{r.variable}={r.level}": g[r.variable].astype(str).eq(r.level).to_numpy()
                    for r in t.itertuples() if r.variable != "all" and str(getattr(r, c)) not in ("<=20", "0")}
    s = d.loc[d["arm"].eq(1), "site"].value_counts(normalize=True)
    ncase = int(d["arm"].sum())
    largest = int(round(s.iloc[0] * ncase))
    share = "hidden" if K.small(largest) or K.small(ncase - largest) else f"{round(s.iloc[0] * 20) * 5}% (nearest 5%)"
    show("5b", "Recording sites", pd.DataFrame([{"site_count_10_or_more": "yes" if len(s) >= 10 else "no",
        "largest_site_share_of_cases": share}]), counts=[])


# ------------------------------------------------------------------------------------------------ 4. outcomes
def outcomes(cs, codes, ctx, refresh):
    step("6. outcomes: dated records for the matched people only")
    u = pd.concat([d[["person_id", "index_date"]] for d in cs.values()]).drop_duplicates()
    prm = cohort_prm(u)
    tag = hashlib.sha256(prm.value.encode()).hexdigest() + ctx["ehr_rx"]
    v = cached("visits", tag, lambda: run_q(with_src(Q.VISITS, ctx), [prm, C.S("ehr_rx", "STRING", ctx["ehr_rx"])],
                                            "dated encounters"), refresh)
    cond_keys = list(F.DX)
    c = cached("conditions", tag, lambda: run_q(Q.CONDITIONS, [prm, keymap(codes["codes"], cond_keys)],
                                                "dated diagnoses"), refresh)

    def procs():
        px = codes["codes"].loc[codes["codes"]["set_key"].isin(list(F.PX))]
        route = {"Measurement": ("measurement", "measurement", "measurement_date"),
                 "Observation": ("observation", "observation", "observation_date")}
        out = []
        for dom, g in px.groupby(px["domain_id"].where(px["domain_id"].isin(route), "Procedure")):
            t, pre, dt = route.get(dom, ("procedure_occurrence", "procedure", "procedure_date"))
            out.append(run_q(Q.PROCEDURES.replace("{TABLE}", t).replace("{PREFIX}", pre).replace("{DATE}", dt),
                             [prm, keymap(g, list(F.PX))], f"dated procedures in {t}"))
        return pd.concat(out, ignore_index=True)
    p = cached("procedures", tag, procs, refresh)
    r = cached("drugs", tag, lambda: run_q(Q.DRUGS, [prm, C.A("ids", "INT64", codes["ing"])],
                                           "dated antiseizure prescriptions"), refresh)
    for d in (v, c, p, r):
        d["index_date"] = C.to_date(d["index_date"]).to_numpy()
        d["days_before"] = pd.to_numeric(d["days_before"]).astype(int)
    cls = codes["visit"].groupby("cls")["concept_id"].agg(lambda s: set(s.astype(int)))
    get = lambda k: v["cid"].isin(cls.get(k, set()))
    anc = get("ancillary")
    v["ed"], v["inpatient"] = get("ed") | get("ed_inpatient"), get("inpatient") | get("ed_inpatient")
    v["known"] = v["ed"] | v["inpatient"] | get("outpatient") | anc
    ev = [v.assign(kind="all_rows"), v.loc[~anc].assign(kind="clinical"), v.loc[v["ed"]].assign(kind="ed"),
          v.loc[v["inpatient"]].assign(kind="inpatient"), p.assign(kind=p["set_key"]),
          p.loc[p["set_key"].isin(F.IMAGING)].assign(kind="imaging"), r.assign(kind="asm"), c.assign(kind=c["set_key"]),
          c.loc[c["set_key"].str.startswith("sym_")].assign(kind="any_symptom"),
          c.loc[c["set_key"].str.startswith("dx_")].assign(kind="any_neuro_dx"),
          c.loc[c["set_key"].isin(["anxiety", "depression"])].assign(kind="anxiety_depression")]
    E = pd.concat([e[["person_id", "index_date", "kind", "days_before"]] for e in ev], ignore_index=True).drop_duplicates()
    return E, float(v["known"].mean()) if len(v) else 0.0


KEY = ["person_id", "index_date"]


def days(E, d, kind, lo, hi):
    """Number of distinct days with a record of `kind`, lo..hi days before the index, aligned to d. No record is 0:
    'none recorded', which is not the same as 'none received' (M43)."""
    s = E.loc[E["kind"].eq(kind) & E["days_before"].between(lo, hi)].groupby(KEY).size()
    return s.reindex(pd.MultiIndex.from_frame(d[KEY]), fill_value=0).to_numpy()


def attach(E, d):
    d = d.copy()
    for k, (_, src, (lo, hi), _, _) in F.OUTCOMES.items():
        d[k] = days(E, d, src, lo, hi)
    d["visits_excl30"], d["visits_excl90"] = days(E, d, "clinical", 31, 365), days(E, d, "clinical", 91, 365)
    d["visits_allrows"] = days(E, d, "all_rows", 1, 365)
    far = lambda k: (days(E, d, k, 731, 10 ** 6) > 0).astype(int)
    d["hx_anxiety_depression"] = far("anxiety_depression")
    for h in F.HX[1:]:
        d[h] = far({"hx_epilepsy": "dx_epilepsy"}.get(h, h[3:]))
    d["epilepsy_ever"] = (days(E, d, "dx_epilepsy", 1, 10 ** 6) > 0).astype(int)
    s = E.loc[E["kind"].eq("any_symptom")].groupby(KEY)["days_before"].max()
    first = s.reindex(pd.MultiIndex.from_frame(d[KEY])).to_numpy()
    d["symptom_stage"] = np.select([np.isnan(first), first <= 90, first <= 365, first <= 730],
                                   ["none before", "1-90 d", "91-365 d", "366-730 d"], "over 730 d")
    return d


# ------------------------------------------------------------------------------------------------ 5. analysis
def gate_capture(A, known):
    """The last gate, on both arms POOLED: is care recorded well enough for its absence to mean anything?"""
    any730 = float(A["visits_730"].gt(0).mean())
    y = A["visits_365"].to_numpy(float)
    cv = float(y.std(ddof=1) / y.mean()) if y.mean() > 0 else np.nan
    w0 = A.loc[A["arm"].eq(0), "w"]
    m = K.mde(cv, A["arm"].sum(), w0.sum() ** 2 / (w0 ** 2).sum(), 0)
    show("6", "Recording and precision, both arms pooled (blind to the comparison)", pd.DataFrame([
        {"measure": "share with any encounter in the 730 days", "value": "hidden" if K.small(int(A["visits_730"].gt(0).sum())) or K.small(int(A["visits_730"].eq(0).sum())) else f"{any730:.0%}"},
        {"measure": "share of encounter rows with a known class", "value": f"{known:.0%}"},
        {"measure": "coefficient of variation of the primary outcome", "value": f"{cv:.2f}"},
        {"measure": "smallest ratio detectable, 80% power", "value": f"{m:.2f}"}]), counts=[])
    stop_if(any730 < F.GATE_MIN_CAPTURE, f"under {F.GATE_MIN_CAPTURE:.0%} of matched people have any encounter in the "
                                         "look-back window")
    return known >= 0.80


def ptxt(p):
    return "" if p != p else "<0.0001" if p < .0001 else f"{p:.4f}"


def fmt(r):
    if r["status"] != "estimated":
        return {"ratio": np.nan, "lo": np.nan, "hi": np.nan, "p": np.nan, "status": r["status"]}
    return {k: round(r[k], 3) for k in ("ratio", "lo", "hi")} | {"p": r["p"], "status": "estimated"}


def analyse(cs, use_site, class_ok, E, person_enrol):
    A = cs["primary"]
    covs = F.COVS_PRIMARY + ([] if use_site else ["site"])
    step("7. primary and secondary outcomes")
    rows, res = [], {}
    for k, (kind, _, _, tier, label) in F.OUTCOMES.items():
        if k in ("ed_365", "inpatient_365") and not class_ok:
            r = {"status": "not_feasible: over 20% of encounter rows have no known class"}
        else:
            r = K.fit_ratio(A, k, covs, kind=kind)
        res[k] = r
        m = [np.average(A.loc[A["arm"].eq(a), k], weights=A.loc[A["arm"].eq(a), "w"]) for a in (1, 0)]
        rows.append({"tier": tier, "outcome": label, "measure": "ratio of means" if kind == "count" else "ratio of proportions",
                     "mean_FND": round(m[0], 2) if kind == "count" and r["status"] == "estimated" else np.nan,
                     "mean_comparator": round(m[1], 2) if kind == "count" and r["status"] == "estimated" else np.nan, **fmt(r)})
    t = pd.DataFrame(rows)
    sec = t["tier"].eq("secondary")
    t["p_holm"] = np.nan
    t.loc[sec, "p_holm"] = P.adjust_p(t.loc[sec, "p"].tolist(), "holm")
    pr = res["visits_365"]
    t["p"], t["p_holm"] = t["p"].map(ptxt), t["p_holm"].map(ptxt)
    show("7", "Table 2. Recorded care before the index date, FND against matched symptom comparators", t, counts=[],
         note="Primary: one test, no adjustment. Secondary: Holm over the five. The 730-day window is a sensitivity analysis. Negative controls should sit near 1; a "
              "ratio above 1 there is residual difference in recording, and the primary ratio is read against it.")
    ex = K.excess(A, "visits_365", covs) if pr["status"] == "estimated" else (np.nan, np.nan, np.nan, pr["status"])
    ev = (C.evalue_rr(pr["ratio"]), C.evalue_ci(pr["ratio"], pr["lo"], pr["hi"])) if pr["status"] == "estimated" else (np.nan,) * 2
    show("8", "Primary outcome on the absolute scale, and how strong an unmeasured confounder would have to be", pd.DataFrame([{
        "excess_encounter_days_per_person": ex[0], "lo": ex[1], "hi": ex[2], "status": ex[3],
        "E_value_point": ev[0], "E_value_ci": ev[1]}]).round(2), counts=[])

    step("8. trajectory over eight periods")
    long = pd.concat([A[["set_id", "arm", "w", *F.COVS_PRIMARY, *F.NUMERIC, "site"]].assign(
        period=i + 1, days=hi - lo + 1, y=days(E, A, "clinical", lo, hi)) for i, (lo, hi) in enumerate(F.BINS)],
        ignore_index=True)
    tr, test = K.trajectory(long, covs)
    said = f"no test, {test}" if isinstance(test, str) else f"Wald chi-square {test[0]:.1f}, {test[1]} df, p {ptxt(test[2])}"
    m = long.assign(wy=long["y"] * long["w"], wd=long["days"] * long["w"]).groupby(["period", "arm"])[["wy", "wd"]].sum()
    rate = (m["wy"] / m["wd"] * 91.25).unstack()
    tr = pd.DataFrame({"period": tr["period"], "days_before": [f"{a}-{b}" for a, b in F.BINS],
                       "rate_FND": np.nan if isinstance(test, str) else rate[1].to_numpy(),
                       "rate_comparator": np.nan if isinstance(test, str) else rate[0].to_numpy(),
                       "ratio": tr["ratio"], "lo": tr["lo"], "hi": tr["hi"]}).round(3)
    show("9", "Figure 2 data. Encounter-days per 91 days by period before the index", tr, counts=[],
         note=f"Joint test that the ratio is constant over the eight periods: {said}. "
              "The period intervals are pointwise and descriptive. A period is not a symptom-onset date.")

    step("9. pathways")
    pathways(A, E)

    step("10. subgroups")
    G = A.assign(presentation=A["domain"], age_band=np.where(A["age"] < 45, "under 45", "45 and over"),
                 # everyone in a set takes the case's level, so that sets are never split
                 period=np.where(A["set_id"].map(A.loc[A["arm"].eq(1)].set_index("set_id")["index_year"]) < 2020, "before 2020", "2020 on"))
    G["age_band"] = G["set_id"].map(G.loc[G["arm"].eq(1)].set_index("set_id")["age_band"])
    out, tests = [], []
    for by in ("presentation", "sex", "age_band", "period"):
        s, w = K.subgroup(G, "visits_365", by, covs)
        out.append(s)
        tests.append({"subgroup": by, "test": "not testable" if w is None else f"chi-square {w[0]:.1f}, {w[1]} df",
                      "p_interaction": np.nan if w is None else w[2]})
    st = pd.concat(out, ignore_index=True).round(3)
    raw = st.copy()
    raw["cases"] = [int((G["arm"].eq(1) & G[r.subgroup].astype(str).eq(r.level)).sum()) for r in raw.itertuples()]
    show("11", "Primary ratio by subgroup, all planned subgroups", st, counts=[], raw=raw)
    tt = pd.DataFrame(tests)
    tt["p_holm"] = P.adjust_p(tt["p_interaction"].tolist(), "holm")
    for c in ("p_interaction", "p_holm"):
        tt[c] = tt[c].map(ptxt)
    show("11b", "Tests that the ratio is the same in every level", tt, counts=[])

    step("11. sensitivity analyses")
    sensitivity(cs, covs, person_enrol, pr)
    diagnostics(A, pr)


def pathways(A, E):
    """What was recorded, how early, and in what order. Shares only, and only where nobody can be singled out."""
    steps = {"neurologic symptom code": "any_symptom", "emergency encounter": "ed", "inpatient encounter-day": "inpatient",
             "brain MRI": "mri_brain", "head CT": "ct_head", "spine MRI": "mri_spine", "EEG": "eeg",
             "EMG or nerve conduction": "emg_ncs", "lumbar puncture": "lumbar_puncture",
             "antiseizure prescription": "asm", "another neurologic diagnosis (epilepsy, MS, movement)": "any_neuro_dx",
             "migraine code": "migraine", "anxiety or depression code": "anxiety_depression", "PTSD code": "ptsd"}
    rows = {s: {"recorded_before_index": s} for s in steps}
    full = {s: {"recorded_before_index": s} for s in steps}
    for arm, nm in ((1, "FND"), (0, "comparator")):
        d = A.loc[A["arm"].eq(arm)]
        fl = {(s, h): days(E, d, k, 1, h) > 0 for s, k in steps.items() for h in (365, 730)}
        named = {f"{s}|{h}": v for (s, h), v in fl.items()}
        hide = K.safe_flags(named, SHOWN[arm])
        SHOWN[arm].update({k: v for k, v in named.items() if k not in hide})
        for s, k in steps.items():
            for h in (365, 730):
                x = fl[(s, h)]
                full[s][f"pct_{h}d_{nm}"] = 100 * np.average(x, weights=d["w"])
                rows[s][f"pct_{h}d_{nm}"] = "hidden" if f"{s}|{h}" in hide else f"{full[s][f'pct_{h}d_{nm}']:.0f}"
            e = E.loc[E["kind"].eq(k) & E["days_before"].between(1, 730)].groupby(KEY)["days_before"].max()
            f = e.reindex(pd.MultiIndex.from_frame(d[KEY])).dropna()
            full[s][f"median_days_first_{nm}"] = np.median(f) if len(f) else np.nan
            rows[s][f"median_days_first_{nm}"] = f"{np.median(f):.0f}" if len(f) > 50 and f"{s}|730" not in hide else "hidden"
    show("10", "Table 3. Pathways in the 730 days before the index", pd.DataFrame(rows.values()), counts=[], raw=pd.DataFrame(full.values()),
         note="Weighted whole percents. 'hidden' protects a small group, directly or by subtraction, also against Table 1. The median is "
              "days from the EARLIEST record in the window to the index: a recorded interval, not a delay from onset. "
              "Psychiatric codes describe what was recorded; they are not read as a cause of FND.")
    order = {"S": "any_symptom", "I": "imaging", "E": "eeg", "D": "any_neuro_dx", "M": "asm"}
    out, allseq = [], []
    for arm, nm in ((1, "FND"), (0, "comparator")):
        d = A.loc[A["arm"].eq(arm)]
        ix = pd.MultiIndex.from_frame(d[KEY])
        f = pd.DataFrame({s: E.loc[E["kind"].eq(k) & E["days_before"].between(1, 730)].groupby(KEY)["days_before"].max()
                         .reindex(ix).to_numpy() for s, k in order.items()})
        # earliest first; steps on the same day are joined, because their order is unknown
        seq = [">".join("+".join(c for c in f.columns if r[c] == t) for t in sorted({x for x in r.values() if x == x}, reverse=True))
               or "none of these" for r in f.to_dict("records")]
        seq = np.array(seq)
        vc = pd.Series(seq).value_counts()
        allseq.append(vc.rename_axis("order").rename("people").reset_index().assign(arm=nm))
        keep = vc.loc[vc > 20].head(10)
        if len(keep):
            keep = keep.drop(list(K.safe_flags({s: seq == s for s in keep.index}, SHOWN[arm])))
        while len(keep) and 1 <= len(d) - keep.sum() <= 20:
            keep = keep.iloc[:-1]
        SHOWN[arm].update({f"order {s}": seq == s for s in keep.index})
        out += [{"arm": nm, "order_of_first_records": s, "pct": f"{100 * c / len(d):.0f}"} for s, c in keep.items()]
        out.append({"arm": nm, "order_of_first_records": "every other order, pooled", "pct": f"{100 * (1 - keep.sum() / len(d)):.0f}"})
    show("10b", "Most common orders of first records in the 730 days", pd.DataFrame(out), counts=[], raw=pd.concat(allseq),
         note="S symptom code, I brain or spine imaging, E EEG, D epilepsy / MS / movement-disorder diagnosis, M antiseizure "
              "prescription. A rare order is pooled with the others. Comparator shares are unweighted.")


def sensitivity(cs, covs, enrol, primary):
    A, y = cs["primary"], "visits_365"
    case = A.loc[A["arm"].eq(1)].set_index("set_id")
    cap = float(np.percentile(A[y], 99))
    big = A.loc[A["arm"].eq(1), "site"].value_counts().index[0]
    en = pd.to_datetime(A["person_id"].map(enrol))
    after = A["index_date"].ge(en).to_numpy()
    R_ = lambda ok: K.reweight(A.loc[np.asarray(ok, bool)])
    full = (covs, F.NUMERIC)
    plan = [
        ("S1", "Window of 730 days instead of 365", A, "visits_730", full, "set_id"),
        ("S2", "Diagnosis comparator: first epilepsy, MS or movement-disorder code", cs["diagnosis comparator"], y,
         (F.COVS_PRIMARY + ["site"], F.NUMERIC), "set_id"),
        ("S3", "One code is enough, in both arms (no repeat rule)", cs["single code"], y, full, "set_id"),
        ("S4", "Broad phenotype: ICD-9 300.11 also counts, repeat rule kept", cs["broad phenotype"], y, full, "set_id"),
        ("S5", "Nobody with any earlier epilepsy code", R_(A["epilepsy_ever"].eq(0)), y, full, "set_id"),
        ("S6", "Last 30 days before the index left out", A, "visits_excl30", full, "set_id"),
        ("S7", "Last 90 days before the index left out", A, "visits_excl90", full, "set_id"),
        ("S8", "Not matched on, or adjusted for, anchor-year intensity", cs["no intensity matching"], y,
         (covs, [c for c in F.NUMERIC if c != "log_anchor"]), "set_id"),
        ("S9", "3+ encounter-days in the anchor year", R_(A["anchor_days"].ge(3)), y, full, "set_id"),
        ("S10", "Adjusted for time since the first symptom code", A, y, (covs + ["symptom_stage"], F.NUMERIC), "set_id"),
        ("S11", "Adjusted for diagnoses recorded before day -730", A, y, (covs, F.NUMERIC + F.HX), "set_id"),
        ("S12", "Index on or after programme enrolment", R_(after), y, full, "set_id"),
        ("S13", "Outcome capped at its pooled 99th percentile", A.assign(cap=A[y].clip(upper=cap)), "cap", full, "set_id"),
        ("S14", "Laboratory and pharmacy encounters counted too", A, "visits_allrows", full, "set_id"),
        ("S15", "Largest recording site left out", R_(A["set_id"].map(case["site"]).ne(big) & A["site"].ne(big)), y, full, "set_id"),
        ("S16", "Variance clustered on recording site", A, y, full, "site"),
        ("S17", "Crude: matched, no covariates", A, y, ([], []), "set_id")]
    rows = [{"id": "main", "analysis": "Primary analysis", "cases": "not released", **fmt(primary)}]
    for i, label, d, out, (cv, num), cl in plan:
        r = K.fit_ratio(d, out, cv, num, cluster=cl)
        rows.append({"id": i, "analysis": label, "cases": "not released", **fmt(r)})
    out = pd.DataFrame(rows)
    out["p"] = out["p"].map(ptxt)
    raw = out.copy()
    raw["cases"] = [int(A["arm"].sum())] + [int(d["arm"].sum()) for _, _, d, _, _, _ in plan]
    show("12", "Table 4. Sensitivity analyses of the primary ratio", out, counts=[], raw=raw,
         note="All seventeen are printed whatever they show, failures included. S2 asks whether the run-up is particular to FND or "
              "comes before any new neurologic diagnosis; it is matched without site, so site is in its model.")


def diagnostics(A, r):
    if r["status"] != "estimated":
        return
    mu, y, w = r["mu"], r["y"], A["w"].to_numpy(float)
    q = pd.qcut(pd.Series(mu).rank(method="first"), 5, labels=False)
    show("13", "Primary model: observed over predicted encounter-days, by fifth of prediction", pd.DataFrame(
        [{"fifth": f"Q{int(k) + 1}", "observed_mean": np.average(y[q == k], weights=w[q == k]),
          "predicted_mean": np.average(mu[q == k], weights=w[q == k])} for k in range(5)]).round(2), counts=[],
        note=f"Pearson dispersion {r['dispersion']:.1f} (the clustered variance allows for it); {r['n_params']} parameters. "
             f"Observed / predicted: FND {r['calibration'][0]:.3f}, comparator {r['calibration'][1]:.3f}.")
    cs = pd.DataFrame({"term": r["X"].columns, "beta": r["beta"]})
    cs["term"] = cs["term"].str.replace("site[", "site level [", regex=False)
    cs = cs.loc[~cs["term"].str.startswith("site level")]
    show("13b", "Primary model: every coefficient (log scale, numeric covariates standardized)", cs.round(3), counts=[])


def main(mode="full", ehr_rx=r"^EHR site", refresh=False, max_gib=200, max_total_gib=600):
    """mode 'design' stops after the gates; 'full' goes on when they pass. Returns the status line."""
    GIB.update(used=0.0, one=float(max_gib), cap=float(max_total_gib))
    if mode not in ("design", "full"):
        raise SystemExit('MODE must be "design" or "full"')
    P.SRC_CACHE.clear(); SHOWN.clear()
    C.CFG.update(version=F.VERSION, footnote_extra=f"code h{code_hash()}", hide_max=20)
    C.STATE.update(cell="FND03", run=C.run_dir(), tables=[], failed=[])
    run = C.STATE["run"]
    try:
        ctx = preflight(ehr_rx)
        codes = resolve_codes()
        cases, pool, flow = people(codes, ctx, refresh)
        cs, use_site = build(cases, pool, flow)
        table_one(cs["primary"])
        if mode == "design":
            status = "DESIGN GATES PASSED; no outcome was queried (MODE = design)"
        else:
            E, known = outcomes(cs, codes, ctx, refresh)
            cs = {k: attach(E, d) for k, d in cs.items()}
            class_ok = gate_capture(cs["primary"], known)
            en = cached("enrol", "", lambda: run_q(C.PRIMARY_CONSENT_SQL, [], "enrolment dates"), refresh)
            enrol = pd.Series(C.to_date(en["primary_consent_date"]).to_numpy(), index=en["person_id"])
            analyse(cs, use_site, class_ok, E, enrol)
            status = "COMPLETE"
    except K.GateStop as exc:
        status = f"STOPPED BY A GATE at '{STEP['now']}': {exc}"
    except Exception as exc:
        # The class and the line, never the message: a message can carry a value from the data.
        fr = [f for f in traceback.extract_tb(exc.__traceback__) if str(HERE) in f.filename or f.filename.endswith("aou_core.py")]
        where = " < ".join(f"{Path(f.filename).name}:{f.lineno}" for f in reversed(fr[-3:]))
        status = f"CODE ERROR at '{STEP['now']}': {type(exc).__name__} at {where}. This says nothing about the data"
    print(f"\nscanned {GIB['used']:.0f} GiB in this run")
    try:
        step("12. freeze, then the joint release gate")
        out = R.release(run, status, code_hash(), SHOWN)
        print(f"STATUS: {status}\nRead this file yourself. If you approve it, it is the only thing to send back:\n{out}")
    except K.GateStop as exc:
        status = f"STOPPED BY THE RELEASE GATE: {exc}"
        print("STATUS:", status, "\nNothing was released. Send back this STATUS line only.")
    except Exception as exc:
        status = f"CODE ERROR in the release step: {type(exc).__name__}. Nothing was released"
        print("STATUS:", status)
    return status
