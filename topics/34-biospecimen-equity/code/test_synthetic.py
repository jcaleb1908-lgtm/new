"""Offline test of topic 34. Every person is invented; the shares and sizes are chosen for the test and are not All of Us
results. The real SQL runs, translated to DuckDB, against a synthetic OMOP database and a synthetic biospecimen release.

    pip install duckdb sqlglot scipy statsmodels pyarrow matplotlib
    python topics/34-biospecimen-equity/code/test_synthetic.py            (add --keep to keep the output folder)
"""
import contextlib
import io
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import sqlglot

ROOT = Path(__file__).resolve().parents[3]
CODE = Path(__file__).resolve().parent
sys.path[:0] = [str(CODE), str(ROOT), str(ROOT / "tests")]
import bqcheck  # noqa: E402

TMP = Path(tempfile.mkdtemp(prefix="t34_"))
CDR, OTHER = "testproject.C2025Q4R6", "otherproject"
RELEASE = "C_V9_R3_aou_biospecimen"
DONE = []


def ok(name, cond, why=""):
    if not cond:
        raise AssertionError(f"{name} {why}")
    DONE.append(name)
    print("ok  ", name, flush=True)


# ------------------------------------------------------------------------------------------------ the invented world
DX = {"ms": ("G35", "340"), "parkinson": ("G20.A1", "332.0"), "sle": ("M32.10", "710.0"), "alzheimer": ("G30.9", "331.0"),
      "pancreatic_ca": ("C25.9", "157.9")}
CONCEPTS = [  # id, name, vocabulary, code
    (101, "Multiple sclerosis", "ICD10CM", "G35"), (102, "Multiple sclerosis", "ICD9CM", "340"),
    (103, "Parkinson's disease without dyskinesia", "ICD10CM", "G20.A1"), (104, "Paralysis agitans", "ICD9CM", "332.0"),
    (105, "Systemic lupus erythematosus, organ involvement unspecified", "ICD10CM", "M32.10"),
    (106, "Systemic lupus erythematosus", "ICD9CM", "710.0"), (107, "Alzheimer's disease, unspecified", "ICD10CM", "G30.9"),
    (108, "Alzheimer's disease", "ICD9CM", "331.0"), (109, "Malignant neoplasm of pancreas, unspecified", "ICD10CM", "C25.9"),
    (110, "Malignant neoplasm of pancreas, part unspecified", "ICD9CM", "157.9"),
    # decoys: must never put anybody in a cohort
    (121, "Drug-induced systemic lupus erythematosus", "ICD10CM", "M32.0"), (122, "Secondary parkinsonism", "ICD10CM", "G21.9"),
    (123, "Parkinsonism, unspecified", "ICD10CM", "G20.C"), (124, "Frontotemporal dementia", "ICD9CM", "331.19"),
    (131, "Essential hypertension", "ICD10CM", "I10"), (132, "Type 2 diabetes", "ICD10CM", "E11.9"),
    (133, "Heart failure", "ICD10CM", "I50.9"), (134, "Chronic kidney disease", "ICD10CM", "N18.3"),
    (201, "Female", "PPI", "SexAtBirth_Female"), (202, "Male", "PPI", "SexAtBirth_Male"), (203, "PMI: Skip", "PPI", "PMI_Skip"),
    (211, "White", "Race", "5"), (212, "Black or African American", "Race", "3"), (213, "Asian", "Race", "2"),
    (214, "More than one population", "PPI", "x"), (215, "None Indicated", "PPI", "y"),
    (221, "Hispanic or Latino", "Ethnicity", "H"), (222, "Not Hispanic or Latino", "Ethnicity", "N"),
    (301, "Education Level: Highest Grade", "PPI", "EducationLevel_HighestGrade"), (302, "Income: Annual Income", "PPI", "Income_AnnualIncome"),
    (311, "Highest Grade: Nine Through Eleven", "PPI", "HighestGrade_NineThroughEleven"),
    (312, "Highest Grade: Twelve Or GED", "PPI", "HighestGrade_TwelveOrGED"),
    (313, "Highest Grade: College One to Three", "PPI", "HighestGrade_CollegeOnetoThree"),
    (314, "Highest Grade: College Graduate", "PPI", "HighestGrade_CollegeGraduate"),
    (315, "Highest Grade: Advanced Degree", "PPI", "HighestGrade_AdvancedDegree"),
    (321, "Annual Income: less 10k", "PPI", "AnnualIncome_less10k"), (322, "Annual Income: 35k 50k", "PPI", "AnnualIncome_35k50k"),
    (323, "Annual Income: 100k 150k", "PPI", "AnnualIncome_100k150k"), (324, "PMI: Prefer Not To Answer", "PPI", "PMI_PreferNotToAnswer")]


def day(x):
    return pd.to_datetime(x).normalize()


def world(n=9_000, seed=1, sick=0.5, black_ready=1.0, stock=1.0, mix=(0.35, 0.2, 0.2, 0.15, 0.1), p_after=0.45):
    """Tables of the synthetic CDR. black_ready < 1 plants a real departure: that share of Black participants keeps their
    specimens, the others have none available."""
    r = np.random.default_rng(seed)
    pid = np.arange(5_000_001, 5_000_001 + n)
    pick = lambda v, p: r.choice(v, n, p=p)  # noqa: E731
    race = pick([211, 212, 213, 214, 215], [0.55, 0.23, 0.05, 0.06, 0.11])
    eth = pick([221, 222], [0.17, 0.83])
    person = pd.DataFrame({"person_id": pid, "birth_datetime": pd.Timestamp("1935-01-01") + pd.to_timedelta(r.integers(0, 60 * 365, n), "D"),
                           "sex_at_birth_concept_id": pick([201, 202, 203], [0.6, 0.38, 0.02]), "race_concept_id": race,
                           "ethnicity_concept_id": eth})
    consent = pd.Timestamp("2017-06-01") + pd.to_timedelta(r.integers(0, 6 * 365, n), "D")
    obs = [pd.DataFrame({"person_id": pid, "observation_concept_id": 402, "observation_source_concept_id": 0,
                         "value_source_concept_id": 0, "observation_date": consent})]
    for q, vals, p in ((301, [311, 312, 313, 314, 315], [0.09, 0.2, 0.27, 0.23, 0.21]), (302, [321, 322, 323, 324], [0.28, 0.27, 0.25, 0.2])):
        obs.append(pd.DataFrame({"person_id": pid, "observation_concept_id": 0, "observation_source_concept_id": q,
                                 "value_source_concept_id": pick(vals, p), "observation_date": consent}))
    # EHR
    first = consent - pd.to_timedelta(r.integers(-200, 12 * 365, n), "D")
    nv = r.integers(2, 14, n)
    who = np.repeat(np.arange(n), nv)
    end = pd.Timestamp("2025-01-01")
    vd = first[who] + pd.to_timedelta((r.random(len(who)) * (end - first[who]).days).astype(int), "D")
    vd = pd.Series(vd); vd[np.r_[0, np.cumsum(nv)[:-1]]] = first
    visit = pd.DataFrame({"visit_occurrence_id": np.arange(len(who)), "person_id": pid[who], "visit_start_date": vd.values})
    ext = pd.DataFrame({"visit_occurrence_id": visit["visit_occurrence_id"], "src_id": "EHR site 1"})
    early = pd.DataFrame({"visit_occurrence_id": 10 ** 7 + np.arange(n), "person_id": pid, "visit_start_date": pd.Timestamp("1990-01-01")})
    visit = pd.concat([visit, early], ignore_index=True)          # not EHR: must never count as look-back
    ext = pd.concat([ext, pd.DataFrame({"visit_occurrence_id": early["visit_occurrence_id"], "src_id": "PPI/PM"})], ignore_index=True)
    # Diagnoses
    ill = r.random(n) < sick
    keys = list(DX)
    k1 = pick(np.arange(5), mix)
    after = r.random(n) < p_after
    index = pd.Series(np.where(after, consent + pd.to_timedelta(r.integers(1, 7 * 365, n), "D"),
                               consent - pd.to_timedelta(r.integers(0, 10 * 365, n), "D")))
    index = index.where(index < end, end)
    cid = np.array([[101 + 2 * i, 102 + 2 * i] for i in range(5)])
    once = r.random(n) < 0.1
    cond = []
    def codes(sel, k, at, gap):  # noqa: E306
        c = cid[k[sel], (at[sel] < pd.Timestamp("2015-10-01")).astype(int)]
        cond.append(pd.DataFrame({"person_id": pid[sel], "condition_source_concept_id": c, "condition_start_date": at[sel].values}))
        two = sel & ~once
        cond.append(pd.DataFrame({"person_id": pid[two], "condition_source_concept_id": cid[k[two], (at[two] < pd.Timestamp("2015-10-01")).astype(int)],
                                  "condition_start_date": (at[two] + pd.to_timedelta(gap[two], "D")).values}))
    codes(ill, k1, index, r.integers(5, 400, n))
    third = ill & (r.random(n) < 0.85)
    codes(third, k1, index + pd.to_timedelta(20, "D"), r.integers(40, 400, n))
    second = ill & (r.random(n) < 0.04)                            # meets a second definition, later
    codes(second, (k1 + 1) % 5, index + pd.to_timedelta(r.integers(0, 900, n), "D"), r.integers(40, 400, n))
    for c, p in ((131, 0.5), (132, 0.2), (133, 0.15), (134, 0.12), (121, 0.05), (122, 0.05), (123, 0.05), (124, 0.05)):
        s = r.random(n) < p
        for g in (0, 90):
            cond.append(pd.DataFrame({"person_id": pid[s], "condition_source_concept_id": c, "condition_start_date":
                                      first[s] + pd.to_timedelta(r.integers(0, 3000, s.sum()) + g, "D")}))
    cond = pd.concat(cond, ignore_index=True)
    move = r.random(len(cond)) < 0.05                              # some codes live in observation
    obs.append(pd.DataFrame({"person_id": cond.loc[move, "person_id"], "observation_concept_id": 0,
                             "observation_source_concept_id": cond.loc[move, "condition_source_concept_id"], "value_source_concept_id": 0,
                             "observation_date": cond.loc[move, "condition_start_date"]}))
    pm = (r.random(n) < 0.9)
    listed = pm & (r.random(n) < 0.95)
    lost = (race == 212) & (eth != 221) & (r.random(n) >= black_ready)       # these people lose every tube
    avail = lambda p: np.where((r.random(n) < p * stock) & ~lost, "Yes", "No")  # noqa: E731
    drawn = consent + pd.to_timedelta(np.where(r.random(n) < 0.8, r.integers(0, 60, n), r.integers(200, 900, n)), "D")
    later = drawn + pd.to_timedelta(r.integers(0, 700, n), "D")
    bio = pd.DataFrame({"person_id": pid, "edta_plasma_availability": avail(0.85), "edta_plasma_collection_date": drawn,
                        "pst_plasma_availability": avail(0.8), "pst_plasma_collection_date": drawn, "serum_availability": avail(0.8),
                        "serum_collection_date": later, "blood_dna_availability": avail(0.95), "blood_dna_collection_date": drawn,
                        "saliva_dna_availability": np.where(r.random(n) < 0.1, "Yes", "No"), "saliva_dna_collection_date": drawn})[listed]
    con = pd.DataFrame(CONCEPTS, columns=["concept_id", "concept_name", "vocabulary_id", "concept_code"])
    con["concept_class_id"], con["domain_id"], con["standard_concept"] = "", "", ""
    con.loc[len(con)] = [401, "Consent PII", "PPI", "ConsentPII", "Module", "", ""]
    T = {"person": person, "concept": con, "concept_ancestor": pd.DataFrame({"ancestor_concept_id": [401], "descendant_concept_id": [402]}),
         "observation": pd.concat(obs, ignore_index=True), "visit_occurrence": visit, "visit_occurrence_ext": ext,
         "condition_occurrence": cond[~move].reset_index(drop=True),
         "procedure_occurrence": pd.DataFrame({"person_id": pid[:1], "procedure_source_concept_id": [0], "procedure_date": [end]}),
         "cb_search_person": pd.DataFrame({"person_id": pid, "has_physical_measurement_data": pm.astype(int), "has_ppi_survey_data": 1,
                                           "has_ehr_data": 1, "has_whole_genome_variant": 0, "has_array_data": 0}),
         "BIO": bio.reset_index(drop=True)}
    for t in T.values():
        for c in t.columns:
            if c.endswith("date") and str(t[c].dtype).startswith("datetime"):
                t[c] = t[c].dt.normalize()
    return T


# ------------------------------------------------------------------------------------------------ fake BigQuery
def database(T):
    db = duckdb.connect()
    for name, t in T.items():
        db.register("tmp_df", t)
        sel = ", ".join(f'CAST("{c}" AS DATE) AS "{c}"' if c.endswith("_date") and str(t[c].dtype).startswith("datetime") else f'"{c}"'
                        for c in t.columns)
        db.execute(f"CREATE TABLE {name} AS SELECT {sel} FROM tmp_df")
        db.unregister("tmp_df")
    info = pd.DataFrame([(n, c) for n, t in T.items() if n != "BIO" for c in t.columns], columns=["table_name", "column_name"])
    db.execute("CREATE TABLE info_cols AS SELECT * FROM info")
    return db


def answering(db):
    def run(sql, params, label):
        s = sql.replace(f"`{CDR}`.INFORMATION_SCHEMA.COLUMNS", "info_cols")
        s = re.sub(rf"`{re.escape(CDR)}\.(\w+)`", r"\1", s)
        s = re.sub(rf"`{OTHER}\.[^.`]+\.\w+`", "BIO", s)
        out = sqlglot.transpile(s, read="bigquery", write="duckdb")[0]
        d = db.execute(out, {p.name: pd.Timestamp(p.value).date() if p.typ == "DATE" else p.value for p in params}).df()
        return d
    return bqcheck.checked(run)


def listing(T, release=RELEASE, extra=(), name="aou_sample_biospecimen"):
    typ = lambda c, t: "DATE" if c.endswith("_date") else "INT64" if c == "person_id" else "STRING"  # noqa: E731
    ds = lambda n, p, d: {"id": n, "resourceType": "BQ_DATASET", "stewardshipType": "REFERENCED",  # noqa: E731
                          "attributes": {"projectId": p, "datasetId": d}}
    cols = [(c, typ(c, T["BIO"][c])) for c in T["BIO"].columns]
    tabs = {CDR: {"person": (9, [("person_id", "INT64")]), "specimen": (9, [("person_id", "INT64"), ("specimen_date", "DATE")])}}
    for r in [release, *extra]:
        if r:
            tabs[f"{OTHER}.{r}"] = {name: (len(T["BIO"]), cols)}
    return {"resources": [ds("cdr", *CDR.split("."))] + [ds(f"bio{i}", OTHER, r) for i, r in enumerate([release, *extra]) if r],
            "tables": tabs, "ls": {}}


RUN = 0


def launch(T, folder=None, release=RELEASE, extra=(), cdr=CDR, db=None, name="aou_sample_biospecimen", **settings):
    """Execute run34.py exactly as the notebook cell does. Returns (analysis or None, released text, release folder, log)."""
    global RUN
    RUN += 1
    folder = folder or TMP / f"run{RUN}"
    g = {"__name__": "__main__", "REPO": str(ROOT), "OUT_DIR": str(folder), "CDR": cdr, "EARLIER_NEVER_LEFT": True, **settings,
         "_TEST_CFG": {"q_override": answering(db or database(T)), "wb_override": listing(T, release, extra, name)}}
    log = io.StringIO()
    try:
        with contextlib.redirect_stdout(log):
            exec(compile((CODE / "run34.py").read_text(), "run34.py", "exec"), g)
    finally:
        rev = folder / "topic34" / "release"
        g["log"] = log.getvalue()
        if "--verbose" in sys.argv:
            print(g["log"])
    return g["T34"], (rev / "ALL_TABLES.txt").read_text(), rev, g["log"]


# ------------------------------------------------------------------------------------------------ an independent count
ORACLE = """
WITH fam(cid, k, o) AS (VALUES (101,'ms',1),(102,'ms',1),(103,'parkinson',2),(104,'parkinson',2),(105,'sle',3),(106,'sle',3),
                               (107,'alzheimer',4),(108,'alzheimer',4),(109,'pancreatic_ca',5),(110,'pancreatic_ca',5)),
ev AS (SELECT person_id, condition_source_concept_id cid, condition_start_date d FROM condition_occurrence
       UNION ALL SELECT person_id, observation_source_concept_id, observation_date FROM observation),
dz AS (SELECT person_id, k, o, MIN(d) ix FROM ev JOIN fam USING (cid) GROUP BY ALL HAVING MAX(d) - MIN(d) >= 30),
one AS (SELECT DISTINCT ON (person_id) person_id, k, ix FROM dz ORDER BY person_id, ix, o),
con AS (SELECT person_id, MIN(observation_date) c FROM observation WHERE observation_concept_id = 402 GROUP BY 1),
vis AS (SELECT person_id, MIN(visit_start_date) v FROM visit_occurrence JOIN visit_occurrence_ext USING (visit_occurrence_id)
        WHERE src_id LIKE 'EHR site%' GROUP BY 1),
sp AS (SELECT person_id, edta_plasma_collection_date d FROM BIO WHERE edta_plasma_availability = 'Yes'
       UNION ALL SELECT person_id, pst_plasma_collection_date FROM BIO WHERE pst_plasma_availability = 'Yes'
       UNION ALL SELECT person_id, serum_collection_date FROM BIO WHERE serum_availability = 'Yes'),
x AS (SELECT one.person_id, k, ix, c, v, race_concept_id, ethnicity_concept_id,
             ix - c >= 365 AND ix - v >= 365 AS p1,
             EXISTS (SELECT 1 FROM sp WHERE sp.person_id = one.person_id) AS s3,
             EXISTS (SELECT 1 FROM sp WHERE sp.person_id = one.person_id AND ix - d BETWEEN 365 AND 1826) AS w
      FROM one JOIN con USING (person_id) JOIN vis USING (person_id) JOIN person USING (person_id)
      WHERE date_sub('year', CAST(birth_datetime AS DATE), ix) >= 18)
SELECT k, COUNT(*) S0, COUNT(*) FILTER (WHERE s3) S3, COUNT(*) FILTER (WHERE p1) P1, COUNT(*) FILTER (WHERE p1 AND w) P4,
       COUNT(*) FILTER (WHERE p1 AND race_concept_id = 212 AND ethnicity_concept_id = 222) b1,
       COUNT(*) FILTER (WHERE p1 AND w AND race_concept_id = 212 AND ethnicity_concept_id = 222) b4
FROM x GROUP BY 1
"""


RISK = ORACLE[:ORACLE.index("SELECT k, COUNT(*) S0")].rstrip() + """,
e AS (SELECT x.*, GREATEST(c, ix - 1826) op, (SELECT MIN(d) FROM sp WHERE sp.person_id = x.person_id AND ix - d BETWEEN 365 AND 1826) f FROM x WHERE p1)
SELECT COUNT(*) n, COUNT(f) k, SUM(COALESCE(f, ix - 365) - op + 1) AS days FROM e
"""


# ------------------------------------------------------------------------------------------------ tests
def test_statistics():
    import config34 as K
    import stats34 as S
    r = np.random.default_rng(5)
    n = 4000
    lv = r.choice(["a", "b", "c"], n, p=[0.6, 0.3, 0.1])
    s = r.random(n) < np.where(lv == "c", 0.3, 0.5)
    t = S.cells(lv, np.ones(n, bool), s, ["a", "b", "c"])
    e = S.contrast(t)
    boot = []
    for _ in range(1500):                                         # people, not cells
        i = r.integers(0, n, n)
        ps = np.array([(lv[i][s[i]] == l).mean() for l in "abc"]); pd_ = np.array([(lv[i] == l).mean() for l in "abc"])
        boot.append(np.r_[100 * (ps - pd_), np.log(ps / pd_)])
    sd = np.std(boot, axis=0)
    ok("influence-function SEs agree with a person-level bootstrap", np.allclose(np.r_[e["se_diff"], e["se_log"]], sd, rtol=0.08))
    b = S.bootstrap(t, 1)
    ok("the multinomial bootstrap agrees too", np.allclose(np.r_[b["se_diff"], b["se_log"]], sd, rtol=0.08))
    # error rates of the equivalence rule at its own limit: never above 5% by much
    hit = 0
    pr = np.array([0.30, 0.70])
    f = 0.5
    q1 = 0.35                                                      # share in S; the share in D is .30, so the difference is 5
    sims = 2000
    for _ in range(sims):
        c = r.multinomial(3000, [f * q1, pr[0] - f * q1, f * (1 - q1), pr[1] - f * (1 - q1)]).reshape(2, 2)
        hit += S.verdicts(S.contrast(c), [True, False], 1)[0] == "equivalent"
    ok("a true 5-point difference is called equivalent at most about 5% of the time", hit / sims < 0.07, str(hit / sims))
    miss = sum(S.verdicts(S.contrast(r.multinomial(3000, [f * q1, pr[0] - f * q1, f * (1 - q1), pr[1] - f * (1 - q1)]).reshape(2, 2)),
                          [True, False], 1)[0] == "departure" for _ in range(sims))
    ok("and called a departure at most about 2.5% of the time", miss / sims < 0.04, str(miss / sims))
    v = S.verdicts(S.contrast(np.array([[0, 80], [900, 820]])), [True, True], 2)
    ok("a level with nobody in the subset is a departure, not a crash", v[0] == "departure", str(v))
    ok("overall rule", S.overall(["equivalent", "inconclusive"]) == "inconclusive" and S.overall(["equivalent", "departure"]) == "departure"
       and S.overall(["equivalent", "not judged"]) == "equivalent")
    x = np.array([[90, 60], [40, 70], [30, 10], [0, 0]])
    ps, qs = x[1:3, 0] / 160, x[1:3].sum(1) / 300                   # the textbook formula, levels 2 and 3 against level 1
    m = (np.diag(ps) - np.outer(ps, ps) + np.diag(qs) - np.outer(qs, qs)) / 2
    ok("the multi-category standardized difference is the textbook one, with or without an empty level",
       np.allclose([S.variable_smd(x), S.variable_smd(x[:3]), S.variable_smd(x[None])[0]], np.sqrt((ps - qs) @ np.linalg.inv(m) @ (ps - qs))))
    ok("identical groups have no standardized difference", S.variable_smd(np.array([[50, 50], [50, 50]])) < 1e-9)
    # weighting removes a shift that is made entirely by a stratum
    c = np.array([[[80, 20], [240, 60]], [[60, 540], [20, 180]]])
    w = S.poststratify(c)
    ok("weighting removes a shift produced by EHR capture alone", abs(S.contrast(c.sum(0))["diff"][0]) > 5 and abs(w["diff"][0]) < 1e-9)
    assert K.PP_LIMIT == 5


def test_disclosure():
    import config34 as K
    import disclose34 as D
    ok("rounding never prints 20 or less", D.shown(21) == 25 and D.shown(22) == 25 and D.shown(0) == 0 and D.shown(143) == 145)
    try:
        D.shown(7); bad = True
    except RuntimeError:
        bad = False
    ok("the formatter refuses a small count", not bad)
    ok("percentages hide small groups and small complements", [D.pct(5, 100), D.pct(95, 100), D.pct(50, 100), D.pct(0, 100)]
       == ["not shown", "not shown", "50", "0"])
    ok("a stage within 20 people of its neighbour is dropped, core stages last", D.usable_stages(
        {"S0": np.array([500]), "S1": np.array([490]), "S3": np.array([400])}, ["S0", "S1", "S3"], [("S0", "S1"), ("S1", "S3")], ("S0", "S3")) == ["S0", "S3"])
    # Brute force: with every exact shown sum known, is any small cell determined? By null space, not by the code under test.
    r = np.random.default_rng(8)
    pooled = 0
    for trial in range(400):
        nd, nl = r.integers(2, 6), r.integers(2, 7)
        scale = r.choice([15, 40, 120, 600])
        P1 = r.negative_binomial(0.7, 0.7 / (0.7 + scale), (nd, nl))
        P4 = r.binomial(P1, r.uniform(0.2, 0.95))
        Yc = np.stack([D.with_differences({"P1": P1[d], "P4": P4[d]}, ["P1", "P4"], [("P1", "P4")]) for d in range(nd)], axis=1)
        if D.small(Yc.sum(2)).any():
            continue                                              # the caller merges cohorts until totals can be shown
        Ya = Yc.sum(1)
        HU, H = D.protect(Ya, Yc)
        A = []
        for d in range(nd):
            for grp in [[l] for l in range(nl) if l not in H[d]] + [sorted(H[d])]:
                v = np.zeros((nd, nl)); v[d, grp] = 1; A.append(v.ravel())
        for grp in [[l] for l in range(nl) if l not in HU] + [sorted(HU)]:
            v = np.zeros((nd, nl)); v[:, grp] = 1; A.append(v.ravel())
        A = np.array(A)
        _, sv, Vt = np.linalg.svd(A)
        null = Vt[(sv > 1e-9).sum():]
        fixed = np.abs(null).max(0) < 1e-9 if len(null) else np.ones(nd * nl, bool)
        for q in range(Yc.shape[0]):
            leak = fixed & D.small(Yc[q].ravel())
            assert not leak.any(), f"trial {trial}: a small cell can be solved"
            shown_sums = A @ Yc[q].ravel()
            assert not D.small(shown_sums).any(), f"trial {trial}: a small shown count"
        pooled += any(H) or bool(HU)
    ok("400 random tables: no small cell is shown or solvable", pooled > 100, str(pooled))
    R = D.Register()
    for s, n in (("S0", 500), ("S3", 488)):
        R.add("3", "A", s, "total", "all", n)
    ok("the audit sees a small difference between two safe counts", any("minus" in x for x in R.audit(K.NESTED, ["A"], "All")))
    R = D.Register()
    R.add("4", "All", "S0", "sex", "Male", 300); R.add("4", "A", "S0", "sex", "Male", 290)
    ok("the audit sees the pooled cohort minus one disease", any("pooled" in x for x in R.audit(K.NESTED, ["A"], "All")))
    R = D.Register()
    R.add("3", "A", "S0", "total", "all", 300); R.add("4", "A", "S0", "sex", "Male", 290)
    ok("the audit sees a level left out of its total", any("remainder" in x for x in R.audit(K.NESTED, ["A"], "All")))
    import release34 as L
    leaks = ["only 12 people", "seven rows, 3 older participants", "n = 8", "on 2021-03-04", "person 1234567", "gs://x", "p < 0.05"]
    ok("the prose scan sees every planted leak and no ordinary sentence", all(L.prose_findings(t, "x") for t in leaks) and not any(L.prose_findings(t, "x") for t in (
        "Limits 5 points and 0.80 to 1.25", "1,250 people", "20.5% of people", "Window 365 days or more", "120 people")))
    ok("the last scan sees counts, identifiers and dates", len(D.scan_released(pd.DataFrame({"people": ["7"], "person_id": ["x"], "a": ["2020-01-05"]}), "t")) == 3)


def test_columns():
    import extract34 as E
    m = E.map_columns({"person_id": "INT64", "pst_plasma_availability": "STRING", "serum_availability": "STRING",
                       "dna_availability": "STRING", "sample_collection_date": "DATE", "release_date": "DATE"})
    ok("one shared collection date is used for every kind, and a release date is not", {d for _, d in m["flags"].values()} == {"sample_collection_date"})
    cols = {"person_id": "INT64", "edta_plasma_availability": "STRING", "serum_availability": "STRING",
            "edta_plasma_collection_date": "DATE", "serum_collection_date": "DATE"}
    ok("each kind gets its own date", E.map_columns(cols)["flags"] == {"edta_plasma_availability": ("EDTA plasma", "edta_plasma_collection_date"),
                                                                    "serum_availability": ("Serum", "serum_collection_date")})
    f = E.read_flag(pd.Series(["Yes", "no", "", None, "maybe", "1", "0"]))
    ok("flags are read, and what is not understood is unknown", list(f) == ["available", "not available", "unknown", "unknown", "unknown", "available", "not available"])
    ok("an empty status is never available, whatever the column holds", list(E.read_flag(pd.Series(["Y", None, "", "nan"]))) == ["available"] + ["no status"] * 3
       and not E.read_flag(pd.Series([None, "", None], dtype=object)).eq("available").any())
    ok("a number that is not 0 or 1 is not a status", list(E.read_flag(pd.Series([2, -1, 0.5, 1, 0]))) == ["unknown"] * 3 + ["available", "not available"])
    try:
        E.map_columns({"person_id": "INT64", "sample_type": "STRING", "collection_date": "DATE"}); why = ""
    except E.Stop as exc:
        why = str(exc)
    ok("a list of specimens without a status is refused: a row is not proof of availability", "no availability status" in why)


def table(rev, k):
    return pd.read_csv(rev / f"table_{k}.csv", dtype=str, keep_default_na=False)


def test_null_world():
    # 1. No true difference, large: the design can reach "equivalent".
    T = world(n=60_000, seed=3, sick=0.6, p_after=0.6)
    db = database(T)
    a, text, rev, log = launch(T, folder=TMP / "null", db=db)
    truth = db.execute(ORACLE).df().set_index("k")
    ok("the null world completes", "STATUS: COMPLETE" in text, text[:900])
    got = pd.DataFrame({s: pd.Series(a.m[s]).groupby(a.c["disease"].to_numpy()).sum() for s in ("S0", "S3", "P1", "P4")})
    ok("cohorts and stages equal an independent SQL count, disease by disease", got.eq(truth[["S0", "S3", "P1", "P4"]].loc[got.index]).all().all(),
       f"\n{got}\n{truth}")
    ok("each person is counted once", a.c["person_id"].is_unique and a.c["n_defs"].gt(1).any())
    ok("with no true difference the primary result is equivalence", a.primary_verdict == "equivalent", text)
    ok("no decoy code is in the code table", not set(table(rev, 2)["code"]) & {"M32.0", "G21.9", "G20.C", "331.19"})
    ok("unpopulated genomic flags are reported and do not empty the cohort", "Genomic data: not populated in this CDR" in text)
    d6 = table(rev, "6b")
    steps = d6[[c for c in d6.columns if " to " in c]].apply(pd.to_numeric).fillna(0).sum(axis=1)
    ok("the decomposition adds up", (steps - d6["total_shift_points"].astype(float)).abs().max() < 0.31)
    ok("all twenty sensitivity rows and the primary one are there", len(table(rev, 12)) == 21 and not table(rev, 12)["overall"].eq("too few people").any(),
       table(rev, 12).to_string())
    ok("both figures were drawn", len(list(rev.glob("figure*.png"))) == 2, text[:700])
    r = db.execute(RISK).df().iloc[0]
    n, k, py, _, _ = a._risk(np.ones(len(a.c), bool))
    ok("time at risk and events equal an independent SQL calculation", n == r["n"] and k == r["k"] and abs(py - r["days"] / 365.25) < 1e-6, f"{n, k, py} {r.to_dict()}")
    inside = sorted(p.name for p in (rev.parent / "INTERNAL_never_copy_out").iterdir())
    ok("exact tables are kept inside, named INTERNAL, and none is in the release", len(inside) == 3 and all("_INTERNAL" in x for x in inside)
       and not any("INTERNAL" in p.name for p in rev.iterdir()), str(inside))
    c = pd.read_csv(rev.parent / "INTERNAL_never_copy_out" / "t34_counts_INTERNAL.csv").query("variable == 'total' and cohort != 'All five, each person once'")
    ok("and hold the exact counts", c["P4"].sum() == truth["P4"].sum() and c["S0"].sum() == truth["S0"].sum())
    ok("the review holds no date and no p-value", not re.search(r"\bp[- ]?value|\b20\d\d-\d\d-\d\d\b", "\n".join(text.splitlines()[4:]), re.I))
    coded = set(db.execute("SELECT person_id FROM condition_occurrence WHERE condition_source_concept_id BETWEEN 101 AND 110 UNION "
                           "SELECT person_id FROM observation WHERE observation_source_concept_id BETWEEN 101 AND 110").df()["person_id"])
    ehr = db.execute("SELECT COUNT(DISTINCT person_id) FROM visit_occurrence JOIN visit_occurrence_ext USING (visit_occurrence_id) WHERE src_id LIKE 'EHR site%'").fetchone()[0]
    held = set(a.X["visits"]["person_id"])
    ok("visit days are fetched only for people with a disease code, and the reference cascade still counts everyone with EHR",
       held <= coded and len(held) < 0.8 * ehr and a.reference["S0"] == ehr, f"{len(held)} {len(coded)} {ehr} {a.reference['S0']}")
    # 2. The same data twice gives the same file, from the saved extraction.
    _, text2, _, log2 = launch(T, folder=TMP / "null", db=db)
    ok("a second run reuses the extraction and prints the same review", text2 == text and "reused, same definitions" in log2)


def test_planted_departure():
    T = world(n=60_000, seed=4, sick=0.6, p_after=0.6, black_ready=0.55)
    db = database(T)
    a, text, rev, _ = launch(T, folder=TMP / "departure", db=db)
    x = db.execute(ORACLE).df().sum(numeric_only=True)
    want = (x["b4"] / x["P4"]) / (x["b1"] / x["P1"])
    row = a.primary[a.primary["level"].eq("Black or African American")].iloc[0]
    ok("a planted loss is called a departure, at the true ratio", row["verdict"] == a.primary_verdict == "departure" and abs(row["ratio"] - want) < 1e-9, text)
    s = table(rev, "6b").query("level == 'Black or African American'").iloc[0]
    after = pd.to_numeric(s[[c for c in s.index if c.startswith("P2 to ")]]).sum()
    ok("and the decomposition puts it after listing, at the availability step", after < -2 and abs(float(s["P1 to P2"])) < 1.5, str(s.to_dict()))


def exact_tables(a):
    """Every exact count of 1 to 20 that must not be readable, by (cohort, stage, variable, level)."""
    out = {}
    for v in a.pool:
        if v in a.pool and a.pool[v]:
            for co in a.pool[v]:
                sel = np.ones(len(a.c), bool) if co == "All five, each person once" else a.dz == co
                for st in a.stage_list:
                    vc = a.c.loc[sel & a.m[st], v].value_counts()
                    out.update({(co, st, v, l): n for l, n in vc.items() if 1 <= n <= 20})
    return out


def test_small():
    # Sizes near the feasibility read: a few hundred window ready, one tiny cohort, small levels everywhere.
    T = world(n=9_000, seed=11, sick=0.45, mix=(0.4, 0.25, 0.2, 0.14, 0.01))
    a, text, rev, _ = launch(T, folder=TMP / "small")
    ok("a realistic small world completes", "STATUS: COMPLETE" in text, text[:1500])
    small = exact_tables(a)
    ok("the small world really has small cells", len(small) > 20, str(len(small)))
    ok("a cohort too small to show is merged, not blanked", "Smaller cohorts, combined" in a.who)
    d = table(rev, 4)
    ok("levels too small are pooled under a name", d["level"].str.startswith("Combined: ").any(), d.to_string())
    for f in sorted(rev.glob("table_*.csv")):
        t = pd.read_csv(f, dtype=str, keep_default_na=False)
        for c in t.columns:
            if re.match(r"(people|n)\b", c):
                v = pd.to_numeric(t[c], errors="coerce")
                assert not v.between(1, 20).any(), f"{f.name}:{c}"
                assert (v.dropna() % 5 == 0).all(), f"{f.name}:{c} is not rounded"
    ok("every printed count is 0 or at least 25, and rounded", True)
    t5 = table(rev, "5a")
    hid = t5[t5["pct_of_denominator"].eq("estimate not shown")]
    ok("a level whose numbers are hidden does not disclose its local verdict", len(hid) == 0 or hid["verdict"].eq("not shown").all())


def test_imprecise():
    """No true difference, few people: the answer must be 'inconclusive', never 'equivalent' or 'no difference'."""
    a, text, rev, _ = launch(world(n=3_600, seed=31, sick=0.5, stock=0.25))
    ready = int(a.m["P4"].sum())
    ok("a small null world passes G9 and is called inconclusive", 200 <= ready < 500 and a.primary_verdict == "inconclusive"
       and "OVERALL: INCONCLUSIVE" in text and "not applicable (the primary result is inconclusive)" in text, f"{ready} {a.primary_verdict}")


def stopped(what, gate, T, **kw):
    a, text, rev, _ = launch(T, **kw)
    files = sorted(p.name for p in rev.iterdir())
    ok(f"{gate} stops: {what}", a is None and "STOPPED AT A GATE" in text and f"{gate}:" in text.split("STATUS:")[1][:120]
       and files == ["ALL_TABLES.txt"], text[:900] + str(files))
    return text


def test_gates():
    B = lambda **k: world(n=2_500, seed=21, **k)  # noqa: E731
    T = B()
    stopped("another CDR", "G0", T, cdr="testproject.C2024Q3R8")
    stopped("only the CDR's own specimen table is there", "G1", T, release=None)
    stopped("a v8 release", "G1", T, release="C_V8_R2_aou_biospecimen")
    stopped("another v9 release", "G1", T, release="C_V9_R2_aou_biospecimen")
    stopped("a name that only contains the right one", "G1", T, release="my_C_V9_R3_aou_biospecimen_copy")
    stopped("the right release without the right table", "G1", T, name="aou_sample_biospecimen_old")
    a, text, _, _ = launch(T, extra=("C_V9_R2_aou_biospecimen",), GATES_ONLY=True)
    ok("an older release beside the right one is ignored", "GATES ONLY" in text and "G1    the inventory is C_V9_R3_aou_biospecimen.aou_sample_biospecimen, exactly" in text, text[:800])
    X = dict(T); X["BIO"] = T["BIO"].rename(columns={"edta_plasma_collection_date": "first_collection_date", "pst_plasma_collection_date": "second_collection_date"})
    text = stopped("a collection date that could be either column", "G2", X)
    ok("the message names the setting that solves it", "DATE_MAP" in text and "edta_plasma_availability" in text)
    a, text, _, _ = launch(X, DATE_MAP={"edta_plasma_availability": "first_collection_date", "pst_plasma_availability": "second_collection_date"}, GATES_ONLY=True)
    ok("DATE_MAP resolves it, and GATES_ONLY analyses nothing", "GATES ONLY" in text and "Table 3" not in text, text[:800])
    X = dict(T); X["BIO"] = T["BIO"].assign(serum_availability=np.where(np.arange(len(T["BIO"])) % 10 == 0, "Pending", T["BIO"]["serum_availability"]))
    stopped("availability values nobody can read", "G3", X)
    X = dict(T); X["BIO"] = T["BIO"].assign(**{c: None for c in T["BIO"] if re.match("(edta|pst|serum).*avail", c)}).astype({c: "object" for c in T["BIO"] if c.endswith("availability")})
    stopped("every plasma and serum status missing", "G3", X)
    X = dict(T); b = T["BIO"].copy(); b.loc[b.index % 5 == 0, [c for c in b if c.endswith("_date")]] = pd.NaT; X["BIO"] = b
    stopped("a fifth of specimens undated", "G4", X)
    X = dict(T); b = T["BIO"].copy()
    for c in [c for c in b if c.endswith("_date")]:
        b[c] = b[c] - pd.Timedelta(days=400)
    X["BIO"] = b
    stopped("specimens drawn before consent", "G4", X)
    X = dict(T); X["BIO"] = T["BIO"].assign(person_id=T["BIO"]["person_id"] + 10 ** 9)
    stopped("people who are not in the CDR", "G5", X)
    X = dict(T); X["visit_occurrence_ext"] = T["visit_occurrence_ext"].assign(src_id="PPI/PM")
    stopped("no visit recognisable as EHR", "G5", X)
    X = dict(T); c = T["concept"].copy(); c.loc[c["concept_id"].eq(101), "concept_name"] = "Neuromyelitis optica"; X["concept"] = c
    stopped("a code that means something else", "G6", X)
    X = dict(T); X["concept"] = T["concept"][~T["concept"]["concept_id"].eq(108)]
    stopped("a family missing one coding system", "G6", X)
    X = dict(T); c = T["concept"].copy(); c.loc[c["concept_id"].eq(313), ["concept_name", "concept_code"]] = ["New wording", "New_Code"]; X["concept"] = c
    stopped("survey answers with new names", "G8", X)
    a, text, rev, _ = launch(world(n=2_500, seed=22, p_after=0.1))
    ok("G9 fails: the cascade is still reported and composition is not", "CASCADE ONLY" in text and "Table 3." in text
       and not (rev / "table_5a.csv").exists() and not (rev / "table_4.csv").exists(), text[:1200])


def edited(*edits):
    """A copy of the package with changes planted in it: [(file, old, new)]."""
    global RUN
    RUN += 1
    leaky = TMP / f"repo{RUN}"
    code = leaky / "topics" / "34-biospecimen-equity" / "code"
    shutil.copytree(CODE, code, ignore=shutil.ignore_patterns("__pycache__"))
    for f in ("aou_core.py", "pmcore.py", "wbres.py"):
        shutil.copy(ROOT / f, leaky)
    for f, old, new in edits:
        t = (code / f).read_text()
        assert t.count(old) >= 1, (f, old)
        (code / f).write_text(t.replace(old, new))
    return str(leaky)


def blocked(T, db, name, why, *edits):
    folder = TMP / f"leak{len(DONE)}"
    b, text, rev, _ = launch(T, folder=folder, db=db, REPO=edited(*edits))
    ok(f"blocked: {name}", b is None and "G10:" in text and why in text and [x.name for x in rev.iterdir()] == ["ALL_TABLES.txt"]
       and "Table 3" not in text and (folder / "topic34" / "INTERNAL_never_copy_out" / "t34_counts_INTERNAL.csv").exists(), text[:1500])

def test_release_gate():
    """Leaks planted after pooling, one in a table, one in the prose, one in a figure, one against the earlier release: each
    must stop the whole release while the exact tables stay inside."""
    T = world(n=9_000, seed=11, sick=0.45, mix=(0.4, 0.25, 0.2, 0.14, 0.01))
    db = database(T)
    blocked(T, db, "pooling switched off", "small count at", ("analysis34.py", "                HU, H = D.pool_levels(Yall), []\n            self.pool", "                HU, H = set(), []\n            self.pool"),
            ("analysis34.py", "                HU, H = D.protect(Yall, Yc)\n            else", "                HU, H = set(), [set() for _ in who]\n            else"),
            ("disclose34.py", 'raise RuntimeError("a count of 1 to 20 reached the formatter: refused")', "pass"))
    blocked(T, db, "a small count written in a table note", "a small count of people in words", ("analysis34.py", '"Counts rounded to the nearest 100."', '"Only 7 older people were left out."'))
    blocked(T, db, "a number in a figure that is in no table", "a number that is not in the table", ("figures34.py", '"From disease cohort to window-ready specimen"', '"From disease cohort to specimen, 4321.7"'))
    blocked(T, db, "a table count nobody registered", "never registered", ("analysis34.py", '"people": D.shown(n[s]),', '"people": D.shown(n[s]) + 5,'))
    blocked(T, db, "a path in the text", "a path, project or address", ("analysis34.py", '"Counts rounded to the nearest 100."', '"Read from /home/jupyter/x."'))


def ledger_of(a, **change):
    """An earlier release with every count well above the new ones, except where `change` says how many people above:
    {part: {disease: people, or "not shown"}}."""
    import config34 as K
    ill = a.c["disease"].to_numpy()
    led = {"reviewed": True, "listed": 9_999_999, "no_inventory_record": dict.fromkeys(K.DISEASES, 0)}
    for part, stage, gap in (("cohort", "S0", 240), ("documented_available", "S3", 180), ("before", "P4", 60), ("window", "P4", 60)):
        up = {k: change.get(part, {}).get(k, gap) for k in K.DISEASES}
        led[part] = {k: x if isinstance(x, str) else int((a.m[stage] & (ill == k)).sum()) + x for k, x in up.items()}
    return led


def test_ledger():
    """The earlier release: refused when incomplete, before anything is analysed."""
    import copy
    import config34 as K
    import disclose34 as D
    full = {"reviewed": True, "listed": 90_000, "cohort": dict.fromkeys(K.DISEASES, 900), "documented_available": dict.fromkeys(K.DISEASES, 700),
            "no_inventory_record": dict.fromkeys(K.DISEASES, 100), "before": dict.fromkeys(K.DISEASES, 300), "window": dict.fromkeys(K.DISEASES, 100)}
    read = lambda x: D.read_ledger(x, K.DISEASES, K.PRIOR_PARTS)[2]  # noqa: E731
    ok("a complete ledger is accepted", read(full) == [])
    def but(part, disease=None, value=None):
        x = copy.deepcopy(full)
        if disease is None:
            x.pop(part)
        else:
            x[part][disease] = value
        return x
    ok("every missing part is refused", all(read(but(p)) for p in full), str([read(but(p)) for p in full]))
    ok("so is one missing, empty, small or text count in any part", all(read(but(p, "ms", v)) for p in K.PRIOR_PARTS for v in (None, 7, "300", True, -1)))
    ok("a count the earlier table hid is entered as such", read(but("no_inventory_record", "ms", "not shown")) == [])
    ok("swapped or impossible counts are refused", read(but("window", "sle", 800)) and read(but("no_inventory_record", "sle", 400)))
    ok("the old three-part ledger is refused", read({"reviewed": True, "window": full["window"], "before": [300], "listed": 1}))
    ok("no refusal repeats a count", not any(re.search(r"\d", w) for p in K.PRIOR_PARTS for v in (None, 7, 12345) for w in read(but(p, "ms", v))))
    T = world(n=2_500, seed=21)
    db = database(T)
    for name, kw in (("no ledger", {}), ("an unreviewed one", {"PRIOR_RELEASE_LEDGER": {**full, "reviewed": False}}),
                     ("a partial one", {"PRIOR_RELEASE_LEDGER": but("cohort")})):
        folder = TMP / f"ledger{len(DONE)}"
        b, text, _, log = launch(T, folder=folder, db=db, EARLIER_NEVER_LEFT=False, **kw)
        ok(f"{name} stops before any query", b is None and "STOPPED AT A GATE" in text and "G10p" in text and "G0a" in text and "rows in" not in log
           and not list((folder / "topic34" / "INTERNAL_never_copy_out").iterdir()), text[:900])
    b, text, _, _ = launch(T, db=db, EARLIER_NEVER_LEFT=False, GATES_ONLY=True)
    ok("a gates-only check needs no ledger", "GATES ONLY" in text, text[:600])
    ok("outside the offline suite nobody can declare that nothing ever left", 'settings.get("_TEST_CFG") and settings.get("EARLIER_NEVER_LEFT") is True'
       in (CODE / "run34.py").read_text())


def earlier():
    """A world where all five diseases can be shown, its first run, and a way to run it again against an earlier release."""
    T = world(n=9_000, seed=11, sick=0.45, mix=(0.3, 0.25, 0.2, 0.15, 0.1))
    db = database(T)
    a, base, rev, _ = launch(T, db=db)
    ok("all five diseases can be shown when nothing was released before", len(a.who) == 5 and "S0" in a.shared and "S3" in a.shared, str(a.who))
    return a, base, rev, lambda led, **kw: launch(T, db=db, EARLIER_NEVER_LEFT=False, PRIOR_RELEASE_LEDGER=led, **kw)


def test_earlier_general_counts():
    import config34 as K
    a, base, first, go = earlier()
    b, text, rev, _ = go(ledger_of(a))
    ok("an earlier release far from the new one changes nothing", b is not None and list(b.who) == list(a.who) and b.shared == a.shared
       and text.split("Table 2.")[1] == base.split("Table 2.")[1], text[:900])
    for part, stage, more in (("cohort", "S0", {"documented_available": {"parkinson": "not shown"}}), ("documented_available", "S3", {})):
        c, text, rev, _ = go(ledger_of(a, **{part: {"parkinson": 7}}, **more))
        ok(f"an earlier {part} count 7 people away: {stage} is withheld for every disease and no disease is merged", c is not None
           and stage not in c.shared and stage in c.pooled_stages and list(c.who) == list(a.who), text[:900])
        t = table(rev, 3)
        one = t[~t["cohort"].str.startswith("All five")]
        ok("and the table prints it for the pooled cohort only", one.loc[one["stage"].eq(K.STAGES[stage]), "people"].eq("not shown apart").all()
           and t.loc[t["cohort"].str.startswith("All five") & t["stage"].eq(K.STAGES[stage]), "people"].str.isdigit().all())
        ok("no percentage gives the withheld cohort size back", stage != "S0" or one["pct_of_cohort"].eq("").all())
        ok("the pooled tables are untouched", all(table(rev, k).equals(table(first, k)) for k in ("4", "5a", "5b", "6a", "6b", "12")))
        x, y = table(first, 7), table(rev, 7)                      # with one stage fewer to protect, a hidden level may now be shown
        shown = x["pct_of_denominator"].ne("estimate not shown")
        ok("and every disease-by-disease estimate is still there, unchanged", len(x) == len(y) and x[shown].equals(y[shown]))


def test_earlier_other_counts():
    a, _, _, go = earlier()
    led = ledger_of(a)                                             # listed in the cohort = cohort - no_inventory_record
    s2 = int((a.m["S2"] & a.c["disease"].eq("ms").to_numpy()).sum())
    led["no_inventory_record"]["ms"] = led["cohort"]["ms"] - s2 - 5
    led["documented_available"]["ms"] = "not shown"
    c, text, _, _ = go(led)
    ok("the listed count is compared too", c is not None and "S3" not in c.shared and "S0" in c.shared, text[:900])
    c, text, _, _ = go(ledger_of(a, window={"pancreatic_ca": 4}))
    ok("a window count too close merges that disease", c is not None and "Pancreatic cancer" not in c.who and "Smaller cohorts, combined" in c.who, text[:900])
    led = ledger_of(a)
    d = {x: 300 * (1 if i % 2 else -1) for i, x in enumerate(list(led["cohort"])[:4])}
    led["cohort"] = {x: int(a.c["disease"].eq(x).sum()) + d.get(x, 6) for x in led["cohort"]}
    led["documented_available"] = dict.fromkeys(led["cohort"], "not shown")
    led["before"] = led["window"] = dict.fromkeys(led["cohort"], "not shown")
    c, text, rev, _ = go(led)
    ok("a pooled count too close to the earlier sum stops the release", c is None and "G10:" in text and "too close to a count that is already public" in text
       and "Table 3" not in text and [x.name for x in rev.iterdir()] == ["ALL_TABLES.txt"], text[:900])
    c, text, _, _ = go(ledger_of(a, cohort={"parkinson": 7}, documented_available={"parkinson": "not shown"}), REPO=edited(("analysis34.py",
        "        out = [p for p in parts if D.near_prior(self.prior(p, who, dz), n)]\n", "        out = []\n")))
    ok("if the plan misses a close count, the final gate still finds it", c is None and "G10:" in text and "already public: Disease cohort, Parkinson" in text, text[:900])


def test_crash():
    T = world(n=9_000, seed=11, sick=0.45, mix=(0.4, 0.25, 0.2, 0.14, 0.01))
    db, folder = database(T), TMP / "crash"
    try:
        launch(T, folder=folder, db=db, REPO=edited(("analysis34.py", "        enough = self.size_gate()\n", "        raise ValueError('person 5000001 has 3 rows')\n")))
        raised = False
    except RuntimeError:
        raised = True
    text = (folder / "topic34" / "release" / "ALL_TABLES.txt").read_text()
    ok("an unexpected error is named without its message", raised and "FAILED, no result was released: ValueError at analysis34.py" in text and "5000001" not in text, text[:600])


def test_long_layout():
    T = world(n=9_000, seed=11, sick=0.45, mix=(0.4, 0.25, 0.2, 0.14, 0.01))
    w = T["BIO"]
    parts = [pd.DataFrame({"person_id": w["person_id"], "sample_type": k, "availability_status": w[f"{c}_availability"],
                           "collection_date": w[f"{c}_collection_date"]}) for k, c in
             (("EDTA Plasma", "edta_plasma"), ("PST Plasma", "pst_plasma"), ("Serum", "serum"), ("Whole Blood DNA", "blood_dna"), ("Saliva DNA", "saliva_dna"))]
    no_status = pd.concat(parts, ignore_index=True).drop(columns="availability_status")
    stopped("a specimen list without a status column", "G2", {**T, "BIO": no_status})
    again = parts[0][::4].assign(collection_date=parts[0]["collection_date"][::4] + pd.Timedelta(days=800))
    L = {**T, "BIO": pd.concat([*parts, again], ignore_index=True)}
    a, text, rev, _ = launch(L)
    b, _, _, _ = launch(T)
    ok("one row per specimen gives the same cohort and available counts as one row per person", "STATUS: COMPLETE" in text
       and all(int(a.m[s].sum()) == int(b.m[s].sum()) for s in ("S0", "S1", "S2", "S3", "P1")), text[:900])
    many = pd.concat([L["BIO"]] * 5, ignore_index=True)
    _, text5, _, _ = launch({**L, "BIO": many})
    ok("five aliquots of every specimen change nothing: people are counted, not tubes", text5 == text)
    t = table(rev, 11)
    v = t.loc[t["cohort"].str.startswith("All five") & t["measure"].str.startswith("More than one"), "percent"].iloc[0]
    ok("repeated collection is measured when the release holds it", v.isdigit() and int(v) > 5, v)


def test_index_capture_and_status():
    import extract34 as E
    import analysis34 as A
    import release34 as L
    import config34 as K
    ok("EDTA whole blood is not plasma", E.kind_of("EDTA whole blood availability") is None)
    try:
        E.map_columns({"person_id":"INT64","serum_availability":"STRING","shipment_date":"DATE"})
        fail = False
    except E.Stop:
        fail = True
    ok("shipping date cannot substitute for collection date", fail)
    T = world(n=9000, seed=11, sick=0.45, mix=(0.4,0.25,0.2,0.14,0.01))
    a, _, _, _ = launch(T)
    X = dict(a.X)
    p = a.c.iloc[0]
    extra = pd.DataFrame({"person_id":[p.person_id],"visit_date":[p["index"]+pd.Timedelta(days=1)],"n_visits":[10000]})
    X["visits"] = pd.concat([X["visits"],extra], ignore_index=True)
    c,_ = A.cohort(X)
    b = c.loc[c.person_id.eq(p.person_id)].iloc[0]
    ok("post-index encounters cannot change pre-index visit density", b.n_visits==p.n_visits and b.visit_rate==p.visit_rate)
    counts = pd.DataFrame({"cohort":[K.POOLED,K.POOLED],"stage":[K.STAGES["S0"],K.STAGES["S3"]],"people":["100","50"]})
    register = [("3",K.POOLED,"S0","total","all",100),("3",K.POOLED,"S3","total","all",50)]
    ok("count cell binding accepts correct cells",L.bound_counts("3",counts,register))
    counts["people"] = ["50","100"]
    ok("count cell binding rejects swapped registered values",not L.bound_counts("3",counts,register))


TESTS = {k: v for k, v in list(globals().items()) if k.startswith("test_") and callable(v)}

if __name__ == "__main__":
    picked = [a for a in sys.argv[1:] if a in TESTS]
    if picked:                                                     # one or more tests, in this process
        try:
            for t in picked:
                TESTS[t]()
            print(f"{', '.join(picked)}: {len(DONE)} checks passed", flush=True)
        finally:
            if "--keep" in sys.argv:
                print("kept:", TMP)
            else:
                shutil.rmtree(TMP, ignore_errors=True)
    else:                                                          # all of them, each in its own process
        import subprocess
        from concurrent.futures import ThreadPoolExecutor
        flags = [a for a in sys.argv[1:] if a.startswith("--")]
        one = lambda t: subprocess.run([sys.executable, __file__, t, *flags], capture_output=True, text=True)  # noqa: E731
        with ThreadPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as pool:
            res = dict(zip(TESTS, pool.map(one, TESTS)))
        for t, x in res.items():
            print(f"\n{t}\n{x.stdout}" + (x.stderr[-6000:] if x.returncode else ""))
        failed = [t for t, x in res.items() if x.returncode]
        n = sum(x.stdout.count("\nok   ") + x.stdout.startswith("ok   ") for x in res.values())
        print(f"FAILED: {', '.join(failed)}" if failed else f"ALL {n} CHECKS PASSED in {len(TESTS)} tests")
        sys.exit(bool(failed))
