"""test_synthetic.py - topic 03. Runs the real entry point on an invented CDR held in DuckDB, executing the real SQL
(BigQuery dialect, translated by sqlglot). Needs: pip install duckdb sqlglot statsmodels pandas scipy pyarrow

    python test_synthetic.py            all tests, in parallel (about a minute)
    python test_synthetic.py effect     one of them

Nothing here is, or imitates the values of, any participant. The code lists and effect sizes are made up to be found."""
import contextlib
import io
import os
import multiprocessing as mp
import re
import sys
import tempfile
import time
import traceback
import warnings
from pathlib import Path

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")               # four tests run at once; each keeps to one core

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

warnings.filterwarnings("ignore")
CODE = Path(__file__).resolve().parent
REPO = CODE.parents[2]
sys.path[:0] = [str(REPO), str(CODE), str(REPO / "tests")]

ICD = [  # id, name, vocabulary, code, domain
    (1, "Conversion disorder with motor symptom or deficit", "ICD10CM", "F44.4"),
    (2, "Conversion disorder with seizures or convulsions", "ICD10CM", "F44.5"),
    (3, "Conversion disorder with sensory symptom or deficit", "ICD10CM", "F44.6"),
    (4, "Conversion disorder with mixed symptom presentation", "ICD10CM", "F44.7"),
    (5, "Conversion disorder", "ICD9CM", "300.11"), (6, "Dissociative fugue", "ICD9CM", "300.13"),
    (7, "Dissociative amnesia", "ICD10CM", "F44.0"),
    (10, "Unspecified convulsions", "ICD10CM", "R56.9"), (11, "Syncope and collapse", "ICD10CM", "R55"),
    (12, "Unspecified abnormalities of gait and mobility", "ICD10CM", "R26.9"), (13, "Paresthesia of skin", "ICD10CM", "R20.2"),
    (14, "Tremor, unspecified", "ICD10CM", "R25.1"), (15, "Other convulsions", "ICD9CM", "780.39"),
    (16, "Disturbance of skin sensation", "ICD9CM", "782.0"), (17, "Abnormality of gait", "ICD9CM", "781.2"),
    (20, "Epilepsy, unspecified", "ICD10CM", "G40.909"), (21, "Multiple sclerosis", "ICD10CM", "G35"),
    (22, "Parkinson's disease", "ICD10CM", "G20"), (30, "Migraine, unspecified", "ICD10CM", "G43.909"),
    (31, "Cerebral infarction, unspecified", "ICD10CM", "I63.9"), (32, "Anxiety disorder, unspecified", "ICD10CM", "F41.9"),
    (33, "Major depressive disorder, single episode", "ICD10CM", "F32.9"), (34, "Post-traumatic stress disorder", "ICD10CM", "F43.10"),
    (35, "Type 2 diabetes mellitus", "ICD10CM", "E11.9"), (36, "Myopia, bilateral", "ICD10CM", "H52.13"),
    (37, "Other seborrheic keratosis", "ICD10CM", "L82.1"),
    (38, "A code whose name belongs to nothing here", "ICD10CM", "R25.9")]
PROC = [(50, "MRI brain without contrast", "CPT4", "70551", "Procedure"), (51, "CT head or brain", "CPT4", "70450", "Procedure"),
        (52, "MRI spinal canal, lumbar", "CPT4", "72148", "Procedure"), (53, "Electroencephalogram (EEG)", "CPT4", "95816", "Measurement"),
        (54, "Needle electromyography", "CPT4", "95886", "Procedure"), (55, "Spinal puncture, lumbar", "CPT4", "62270", "Procedure")]
VIS = [(60, "Outpatient Visit"), (61, "Emergency Room Visit"), (62, "Inpatient Visit"), (63, "Emergency Room and Inpatient Visit"),
       (64, "Laboratory Visit"), (65, "Office Visit")]


def world(seed=1, n_case=620, n_pool=9000, late=1.8, late0=1.2, site_overlap=True, src="EHR site", drop=(), sparse_eeg=False, again=.8):
    """People with a personal encounter rate; the index date is random; encounters run faster in the last year by
    `late` (FND) or `late0` (comparators), and a share `again` is coded a second time after the index, so the true primary ratio is late/late0 (days 366-730: 1 + (x-1)/2)."""
    g = np.random.default_rng(seed)
    n_dx, n_old, n_fug = 2500, 90, 40
    kind = np.repeat(["case", "sym", "dx", "old", "fugue"], [n_case, n_pool, n_dx, n_old, n_fug])
    N = len(kind)
    pid = 5_000_000 + g.permutation(N)
    fnd = np.isin(kind, ["case", "old"])
    idx = pd.Timestamp("2016-01-15") + pd.to_timedelta(g.integers(0, 3200, N), "D")
    idx = idx.where(kind != "old", pd.Timestamp("2012-01-01") + pd.to_timedelta(g.integers(0, 1200, N), "D"))
    birth = idx - pd.to_timedelta((g.uniform(19, 80, N) * 365.25).astype(int), "D")
    dom = g.choice(["seizure", "motor", "sensory", "mixed"], N, p=[.4, .35, .15, .1])
    site = np.where(fnd | site_overlap, g.integers(0, 3, N), 0)
    if not site_overlap:
        site = np.where(fnd, 7, site)
    rate = g.gamma(1.6, 5.0, N)
    out = dict(v=[], c=[], p=[], m=[], d=[])
    X = np.where(fnd, late, late0)
    for a, b, f in ((1, 365, X), (366, 730, 1 + (X - 1) / 2), (731, 2200, np.ones(N))):
        k = g.poisson(rate * f * (b - a + 1) / 365)
        who = np.repeat(np.arange(N), k)
        out["v"].append((who, g.integers(a, b + 1, len(who))))
    who, back = (np.concatenate(z) for z in zip(*out["v"]))
    vc = g.choice([60, 65, 61, 62, 63, 64], len(who), p=[.5, .25, .1, .03, .02, .1])
    who0 = np.arange(N)
    visit = pd.DataFrame({"i": np.r_[who, who0], "back": np.r_[back, np.zeros(N, int)], "visit_concept_id": np.r_[vc, np.full(N, 60)]})
    visit["person_id"] = pid[visit["i"]]
    visit["visit_start_date"] = idx[visit["i"]] - pd.to_timedelta(visit["back"], "D")
    visit["visit_occurrence_id"] = np.arange(len(visit))
    ext = pd.DataFrame({"visit_occurrence_id": visit["visit_occurrence_id"], "src_id": [f"{src} {s}" for s in site[visit["i"]]]})
    # a programme visit must never count as care
    prog = pd.DataFrame({"visit_occurrence_id": np.arange(N) + 10 ** 8, "person_id": pid, "visit_concept_id": 60,
                         "visit_start_date": idx - pd.Timedelta(days=100)})
    ext = pd.concat([ext, pd.DataFrame({"visit_occurrence_id": prog["visit_occurrence_id"], "src_id": "Staff Portal: HealthPro"})])
    visit = pd.concat([visit[prog.columns], prog])
    cond = []

    def add(mask, cid, back=0):
        w = np.flatnonzero(mask)
        cond.append(pd.DataFrame({"person_id": pid[w], "condition_source_concept_id": np.broadcast_to(cid, N)[w],
                                  "condition_start_date": idx[w] - pd.to_timedelta(np.broadcast_to(back, N)[w], "D")}))
    r = g.random
    add(kind == "case", np.select([dom == "motor", dom == "seizure", dom == "sensory"], [1, 2, 3], 4))
    # coded again: 60 days later satisfies the repeat rule; 10 or 500 days later does not
    more = r(N)
    rep = more < again
    late_or_early = np.where(more < again + (1 - again) / 2, -10, -500)
    add(kind == "case", 2, np.where(rep, -60, late_or_early))
    add(kind == "old", 5); add(kind == "old", 5, -60); add((kind == "old") & (r(N) < .5), 1, -900)   # ICD-9 first
    add(kind == "fugue", 6); add(kind == "fugue", 10, 30)
    symid = np.select([dom == "motor", dom == "seizure", dom == "sensory"], [g.choice([12, 14], N), g.choice([10, 11], N), 13], 10)
    add(kind == "sym", symid); add(kind == "sym", symid, np.where(rep, -60, late_or_early)); add((kind == "sym") & (r(N) < .3), 38, 0)
    add(fnd & (r(N) < .6), symid, g.integers(1, 700, N))
    dxid = np.select([dom == "motor", dom == "seizure"], [22, 20], 21)
    add(kind == "dx", dxid); add((kind == "dx") & rep, dxid, -60)
    for cid, p1, p0 in ((20, .15, .05), (30, .3, .2), (32, .5, .35), (33, .5, .35), (34, .2, .08), (35, .12, .12), (31, .04, .04),
                        (36, .5, .5), (37, .45, .45)):
        add((r(N) < np.where(fnd, p1, p0)) & (kind != "dx"), cid, g.integers(1, 600 if cid in (36, 37) else 2000, N))
    cond = pd.concat(cond, ignore_index=True)
    cond["condition_concept_id"] = cond["condition_source_concept_id"] + 1000
    std_only = pd.DataFrame({"person_id": pid[kind == "sym"][:60], "condition_source_concept_id": 0,
                             "condition_start_date": pd.Timestamp("2018-03-03"), "condition_concept_id": 1001})
    obs = cond.iloc[::9].rename(columns={"condition_source_concept_id": "observation_source_concept_id",
                                         "condition_start_date": "observation_date"})[
        ["person_id", "observation_source_concept_id", "observation_date"]].assign(observation_concept_id=0)
    cons = pd.DataFrame({"person_id": pid, "observation_source_concept_id": 0, "observation_date": pd.Timestamp("2018-06-01") +
                         pd.to_timedelta(g.integers(0, 1500, N), "D"), "observation_concept_id": 901})
    proc = []
    for cid, p1, p0 in ((50, .45, .25), (51, .4, .25), (52, .1, .1), (53, .5, .15), (54, .1, .08), (55, .06, .04)):
        if cid == 53 and sparse_eeg:
            p1 = p0 = .002
        w = np.flatnonzero(r(N) < np.where(fnd, p1, p0))
        proc.append(pd.DataFrame({"person_id": pid[w], "cid": cid, "d": idx[w] - pd.to_timedelta(g.integers(1, 700, len(w)), "D")}))
    proc = pd.concat(proc)
    w = np.flatnonzero(r(N) < np.where(fnd, .3, .1))
    drug = pd.DataFrame({"person_id": pid[w], "drug_concept_id": 71, "drug_exposure_start_date": idx[w] - pd.to_timedelta(
        g.integers(1, 700, len(w)), "D")})
    con = [(*x, "Condition") for x in ICD if x[3] not in drop] + PROC + [(i, n, "Visit", str(i), "Visit") for i, n in VIS]
    con += [(i + 1000, n, "SNOMED", str(i), "Condition") for i, n, *_ in ICD]
    con += [(70, "Levetiracetam", "RxNorm", "70", "Drug"), (71, "levetiracetam 500 MG", "RxNorm", "71", "Drug"), (900, "Consent PII", "PPI", "x", "Observation"),
            (901, "consent item", "PPI", "y", "Observation"), (80, "Female", "Gender", "F", "Gender"), (81, "Male", "Gender", "M", "Gender"),
            (82, "White", "Race", "W", "Race"), (83, "Black or African American", "Race", "B", "Race"),
            (84, "PMI: Skip", "PPI", "s", "Race"), (85, "Hispanic or Latino", "Ethnicity", "H", "Ethnicity"),
            (86, "Not Hispanic or Latino", "Ethnicity", "N", "Ethnicity")]
    con = pd.DataFrame(con, columns=["concept_id", "concept_name", "vocabulary_id", "concept_code", "domain_id"])
    con["standard_concept"] = np.where(con["vocabulary_id"].isin(["ICD10CM", "ICD9CM"]), None, "S")
    con["concept_class_id"] = con["concept_id"].map({70: "Ingredient", 900: "Module"}).fillna("x")
    anc = [(i, i) for i, _ in VIS] + [(60, 65), (70, 70), (70, 71), (900, 900), (900, 901)]
    T = {"concept": con, "concept_ancestor": pd.DataFrame(anc, columns=["ancestor_concept_id", "descendant_concept_id"]),
         "concept_relationship": pd.DataFrame({"concept_id_1": [x[0] for x in ICD], "concept_id_2": [x[0] + 1000 for x in ICD],
                                               "relationship_id": "Maps to"}),
         "person": pd.DataFrame({"person_id": pid, "birth_datetime": birth, "sex_at_birth_concept_id": g.choice([80, 81], N, p=[.7, .3]),
                                 "gender_concept_id": 80, "race_concept_id": g.choice([82, 83, 84], N, p=[.6, .25, .15]),
                                 "ethnicity_concept_id": g.choice([85, 86], N, p=[.2, .8])}),
         "visit_occurrence": visit, "visit_occurrence_ext": ext, "condition_occurrence": pd.concat([cond, std_only]),
         "observation": pd.concat([obs, cons]), "drug_exposure": drug,
         "procedure_occurrence": proc.loc[proc["cid"].ne(53)].rename(columns={"cid": "procedure_source_concept_id", "d": "procedure_date"}),
         "measurement": proc.loc[proc["cid"].eq(53)].rename(columns={"cid": "measurement_source_concept_id", "d": "measurement_date"})}
    truth = dict(kind=dict(zip(pid, kind)), std_only=set(std_only["person_id"]), once=set(pid[~rep]))
    return T, truth


class Fake:
    """aou_core's offline hook: the real SQL text, its parameters written in, run by DuckDB."""
    def __init__(self, T):
        import duckdb
        self.con, self.labels, self.break_on = duckdb.connect(), [], None
        self.con.execute("SET threads TO 1")
        info = pd.DataFrame([(t, c) for t, d in T.items() for c in d.columns], columns=["table_name", "column_name"])
        for t, d in {**T, "info_columns": info}.items():
            self.con.register("df", d)
            sel = ", ".join(f'CAST("{c}" AS DATE) AS "{c}"' if c.endswith("_date") else f'"{c}"' for c in d.columns)
            self.con.execute(f"CREATE TABLE {t} AS SELECT {sel} FROM df"); self.con.unregister("df")

    def __call__(self, sql, params, label):
        import sqlglot
        from bqcheck import check
        check(sql, params, label)
        self.labels.append(label)
        if self.break_on and self.break_on in label:
            raise KeyError("person 5000123 on 2019-04-04")                 # a message that must never be printed
        sql = re.sub(r"`[^`]*`\.INFORMATION_SCHEMA\.COLUMNS", "info_columns", sql)
        sql = re.sub(r"`[^`]*\.(\w+)`", r"\1", sql)
        lit = lambda v: str(v) if isinstance(v, (int, float)) else "'" + str(v).replace("'", "''") + "'"
        parsed = sqlglot.parse_one(sql, read="bigquery")
        duck = parsed.sql(dialect="duckdb")
        for p in sorted(params, key=lambda p: -len(p.name)):
            val = "[" + ", ".join(lit(v) for v in p.value) + "]" if p.array else lit(p.value)
            duck = re.sub(r"[$@:]" + p.name + r"\b", lambda _: val, duck)
        return self.con.execute(duck).df()


def run(T, root, **settings):
    """The notebook cell itself, executed as the workspace would."""
    import aou_core as C
    fake = T if isinstance(T, Fake) else Fake(T)
    C.CFG["q_override"] = fake
    src = (CODE / "RUN_FND.py").read_text()
    ns = {"REPO": str(REPO), "BUCKET": "", "OUT_DIR": str(root), "__name__": "__main__", **settings}
    # the entry point drops cached modules, as after a git pull, so the hook is put back on the fresh aou_core
    src = src.replace("import fnd_pipeline as _S", "_C.CFG['q_override'] = FAKE\nimport fnd_pipeline as _S")
    ns["FAKE"] = fake
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(src, "RUN_FND.py", "exec"), ns)
    runs = sorted((Path(root) / "new_runs" / "topic03_fnd").glob("2*"))
    return ns["FND_STATUS"], buf.getvalue(), runs[-1], fake


def table(run_dir, tid):
    return pd.read_csv(run_dir / "tables" / f"FND03_{tid}.csv")


def assert_clean(run_dir, text):
    """What leaves: no small count, no date, no identifier, and only the expected files."""
    import bqcheck
    bqcheck.assert_masked(str(run_dir / "tables"))
    assert not (run_dir / "tables/ALL_TABLES.txt").exists(), "a second file with the release name, not through the gate"
    assert {p.name for p in (run_dir / "release").iterdir()} <= {"ALL_TABLES.txt", "FND03_fig2_trajectory.png", "FND03_fig3_sensitivity.png"}
    for blob in (text, (run_dir / "release/ALL_TABLES.txt").read_text()):
        assert not re.search(r"\b50\d{5}\b", blob), "a person identifier was printed"
        body = re.sub(r"/new_runs\S*|FND03-2026\.12\.25\S*", "", blob)
        assert not re.search(r"\b20\d\d-\d\d-\d\d\b", body), "a calendar date was printed"
        assert "Traceback" not in blob


# ------------------------------------------------------------------------------------------------ the tests
def t_effect():
    """The whole study on a world whose true primary ratio is 1.5: found, controls near 1, every table there, clean."""
    T, truth = world(n_pool=14000)
    with tempfile.TemporaryDirectory() as root:
        st, text, rd, fake = run(T, root)
        assert st == "COMPLETE", st
        r = table(rd, "7").set_index("outcome")
        p = r.loc["Encounter-days, 365 d"]
        assert p["lo"] < 1.5 < p["hi"] and abs(p["ratio"] - 1.5) < .15, p.to_dict()
        assert r.loc["Any EEG, 365 d", "ratio"] > 1.8                       # EEG codes live in `measurement` here
        for k in ("Refractive error code, 365 d", "Benign skin lesion code, 365 d"):
            assert r.loc[k, "lo"] < 1 < r.loc[k, "hi"], r.loc[k].to_dict()
        tr = table(rd, "9")
        assert (tr["ratio"].iloc[:4] > 1.3).all() and (tr["ratio"].iloc[4:] < 1.45).all(), tr
        assert len(table(rd, "12")) == 18 and table(rd, "12")["status"].eq("estimated").all(), table(rd, "12")
        s = table(rd, "12").set_index("id")["ratio"]
        assert s["S14"] > 1.3 and abs(s["S6"] - 1.5) < .2 and abs(s["S1"] - 3.2 / 2.3) < .12      # (1.8 + 1.4) / (1.2 + 1.1)
        assert r["tier"].value_counts().to_dict() == {"secondary": 5, "negative control": 2, "primary": 1, "sensitivity": 1}
        assert r["p_holm"].notna().sum() == 5 and pd.isna(r.loc["Encounter-days, 730 d", "p_holm"])
        assert len(list((rd / "release").glob("*.png"))) == 2 and len(list((rd / "INTERNAL").glob("*_INTERNAL.csv"))) >= 15
        assert set(table(rd, "11")["subgroup"]) == {"presentation", "sex", "age_band", "period"}
        ex = table(rd, "8").iloc[0]
        assert ex["lo"] < ex["excess_encounter_days_per_person"] < ex["hi"]
        assert_clean(rd, text)
        # who was matched: no dissociative code of any kind, by any route, among comparators; nobody twice
        import fnd_config as F, fnd_pipeline as S  # noqa: E401
        import aou_core as C
        C.CFG.update(q_override=fake)
        with contextlib.redirect_stdout(io.StringIO()):
            ctx = S.preflight(r"^EHR site"); codes = S.resolve_codes(); cases, pool, _ = S.people(codes, ctx, False)
            cs, site_used = S.build(cases, pool, _)
        assert site_used
        for nm, d in cs.items():
            k = d["person_id"].map(truth["kind"])
            assert not k[d["arm"].eq(0)].isin(["case", "old", "fugue"]).any(), nm
            assert not (set(d.loc[d["arm"].eq(0), "person_id"]) & truth["std_only"]), nm
            assert k[d["arm"].eq(1)].isin(["case", "old"] if nm == "broad phenotype" else ["case"]).all(), nm
            assert not d["person_id"].duplicated().any(), nm
            assert (nm == "single code") == bool(set(d["person_id"]) & truth["once"]), nm     # the repeat rule, both arms
            for a in (0, 1):
                assert nm != "single code" or set(d.loc[d["arm"].eq(a), "person_id"]) & truth["once"]
            assert (d["index_date"] <= F.LAST_INDEX).all(), nm
            c0 = d.loc[d["arm"].eq(1)].set_index("set_id")
            for col, tol in (("age", F.CAL_AGE), ("index_ord", F.CAL_DAYS)):
                assert (d[col] - d["set_id"].map(c0[col])).abs().le(tol).all()
            assert d["sex"].eq(d["set_id"].map(c0["sex"])).all() and np.allclose(d.groupby(["set_id", "arm"])["w"].sum(), 1)
        # a restart pays for nothing it already has, and gives the same answer
        before = len(fake.labels)
        time.sleep(1.1)
        st2, _, rd2, _ = run(fake, root)
        again = fake.labels[before:]
        assert not [x for x in again if "dated" in x or "anchor year" in x], again
        assert st2 == "COMPLETE" and (rd / "tables/FND03_12.csv").read_text() == (rd2 / "tables/FND03_12.csv").read_text()


def t_null():
    """No difference between the arms: the primary interval covers 1."""
    T, _ = world(seed=7, late=1.4, late0=1.4)
    with tempfile.TemporaryDirectory() as root:
        st, text, rd, _ = run(T, root)
        p = table(rd, "7").iloc[0]
        assert st == "COMPLETE" and p["lo"] < 1 < p["hi"], (st, p.to_dict())
        assert_clean(rd, text)


def t_too_few():
    """Too few cases: STOP, and no outcome was ever queried."""
    T, _ = world(n_case=220, n_pool=1500)
    with tempfile.TemporaryDirectory() as root:
        st, text, rd, fake = run(T, root)
        assert st.startswith("STOPPED BY A GATE") and "fewer than 300" in st, st
        assert not [x for x in fake.labels if x.startswith("dated")]
        assert_clean(rd, text)


def t_repeat_rule():
    """Plenty of people coded once, few coded again in 30-365 days: STOP. A single code never counts as a case."""
    T, _ = world(seed=4, n_case=900, n_pool=1500, again=.25)
    with tempfile.TemporaryDirectory() as root:
        st, text, rd, fake = run(T, root)
        assert st.startswith("STOPPED BY A GATE") and "repeated F44.4-F44.7" in st, st
        assert not [x for x in fake.labels if x.startswith("dated")]
        assert_clean(rd, text)


def t_design_mode():
    """MODE = design: gates and Table 1, then nothing. No outcome query, no estimate."""
    T, _ = world(seed=3, n_pool=5000)
    with tempfile.TemporaryDirectory() as root:
        st, text, rd, fake = run(T, root, MODE="design")
        assert st.startswith("DESIGN GATES PASSED"), st
        assert not [x for x in fake.labels if x.startswith("dated")] and not (rd / "tables/FND03_7.csv").exists()
        assert_clean(rd, text)


def t_vocabulary():
    """A missing FND code, and a renamed one, stop the run before anyone is counted. So does another CDR."""
    T, _ = world(n_case=320, n_pool=500, drop=("F44.6",))
    with tempfile.TemporaryDirectory() as root:
        st, _, _, fake = run(T, root)
        assert "F44.6" in st and st.startswith("STOPPED BY A GATE") and "dissociative and conversion records" not in fake.labels, st
        T, _ = world(n_case=320, n_pool=500)
        T["concept"].loc[T["concept"]["concept_code"].eq("F44.5"), "concept_name"] = "Something else"
        time.sleep(1.1)
        st, *_ = run(T, root)
        assert "F44.5" in st, st
        time.sleep(1.1)
        st, _, _, fake = run(T, root, CDR="p.C2024Q3R9")
        assert "C2025Q4R6" in st and not fake.labels, st


def t_source():
    """No EHR rows under the expected src_id, and no src_id column at all: two different STOPs, not two empty results."""
    T, _ = world(n_case=560, n_pool=800, src="Renamed feed")
    with tempfile.TemporaryDirectory() as root:
        st, *_ = run(T, root)
        assert "EHR_SRC_RX" in st, st
        T["visit_occurrence_ext"] = T["visit_occurrence_ext"].rename(columns={"src_id": "other"})
        time.sleep(1.1)
        st, *_ = run(T, root)
        assert "src_id was not found" in st, st


def t_site_fallback():
    """Cases and comparators never share a site: the prespecified site-free rule is used, and the output says so."""
    T, _ = world(seed=5, n_pool=5000, site_overlap=False)
    with tempfile.TemporaryDirectory() as root:
        st, text, rd, _ = run(T, root)
        assert "site dropped by the prespecified fallback" in text, st
        r = table(rd, "7")
        # site then equals arm: the model must refuse, not print a number
        assert st == "COMPLETE" and r["status"].iloc[0].startswith("not_estimable") and r["ratio"].isna().iloc[0], r
        b = table(rd, "4").set_index("covariate")["SMD"]
        assert np.isinf(b["site (largest over levels)"]), "complete separation must not read as balance"
        assert table(rd, "9")["ratio"].isna().all()
        assert_clean(rd, text)


def t_sparse():
    """An outcome almost nobody has is reported as not feasible; the others still run. Shares of it stay hidden."""
    T, _ = world(seed=9, n_pool=5000, sparse_eeg=True)
    with tempfile.TemporaryDirectory() as root:
        st, text, rd, _ = run(T, root)
        r = table(rd, "7").set_index("outcome")
        assert st == "COMPLETE" and r.loc["Any EEG, 365 d", "status"].startswith("not_feasible"), r
        assert r["status"].iloc[0] == "estimated"
        e = table(rd, "10").set_index("recorded_before_index").loc["EEG"]
        assert e["pct_365d_FND"] == "hidden" and e["pct_730d_FND"] == "hidden", e
        assert_clean(rd, text)


def t_bug_is_not_a_verdict():
    """A query that breaks is a CODE ERROR with a place, never a gate, and its message is not repeated."""
    T, _ = world(n_case=560, n_pool=4000)
    fake = Fake(T); fake.break_on = "dated diagnoses"
    with tempfile.TemporaryDirectory() as root:
        st, text, rd, _ = run(fake, root)
        assert st.startswith("CODE ERROR") and "KeyError" in st and "fnd_pipeline.py:" in st, st
        assert "5000123" not in text and "2019-04-04" not in text
        assert_clean(rd, text)
        time.sleep(1.1)
        fake.break_on = None
        st, *_ = run(T, root, MAX_TOTAL_GIB=600)
        assert st == "COMPLETE", st


def t_windows():
    """Day 0 never counts; 1, 365, 366, 730, 731 fall where the protocol puts them."""
    import fnd_config as F, fnd_pipeline as S  # noqa: E401
    t = pd.Timestamp("2020-01-01")
    d = pd.DataFrame({"person_id": [1, 2], "index_date": t})
    E = pd.DataFrame([(1, t, "clinical", b) for b in (0, 1, 365, 366, 730, 731)], columns=["person_id", "index_date", "kind", "days_before"])
    assert list(S.days(E, d, "clinical", *F.WINDOW_1)) == [2, 0] and list(S.days(E, d, "clinical", *F.WINDOW_2)) == [4, 0]
    assert F.BINS[0][0] == 1 and F.BINS[-1][1] == 730 and all(a[1] + 1 == b[0] for a, b in zip(F.BINS, F.BINS[1:]))
    assert F.BINS[3][1] == 365 and F.ANCHOR[0] == 731


def t_models():
    """The hand-written estimator equals statsmodels' weighted GEE, and coverage under the null is near 95%."""
    import statsmodels.api as sm
    import fnd_core as K
    g = np.random.default_rng(0)

    def draw(n=500, effect=0.4):
        sid = np.repeat(np.arange(n), 5); arm = np.tile([1, 0, 0, 0, 0], n)
        age = g.normal(50, 10, n)[sid] + g.normal(0, 2, 5 * n)
        lam = np.exp(1 + effect * arm + .01 * (age - 50) + g.normal(0, .5, n)[sid]) * g.gamma(1, 1, 5 * n)
        return pd.DataFrame(dict(set_id=sid, arm=arm, w=np.where(arm == 1, 1, .25), age=age, y=g.poisson(lam)))
    d = draw()
    r = K.fit_ratio(d, "y", [], ["age"])
    X = sm.add_constant(np.c_[d["arm"], d["age"]])
    m = sm.GEE(d["y"], X, groups=d["set_id"], family=sm.families.Poisson(), weights=d["w"]).fit()
    assert abs(np.log(r["ratio"]) - m.params.iloc[1]) < 1e-5 and abs(r["se"] / m.bse.iloc[1] - 1) < .01, (r["se"], m.bse.iloc[1])
    hit = 0
    for _ in range(300):
        q = K.fit_ratio(draw(300, 0.0), "y", [], ["age"]); hit += q["lo"] < 1 < q["hi"]
    assert .915 <= hit / 300 <= .98, hit / 300
    d["y"] = np.where(d["arm"].eq(1), 0, d["y"])
    assert K.fit_ratio(d, "y", [], ["age"])["status"].startswith("not_feasible")
    d["y"] = 1
    assert "without the outcome" in K.fit_ratio(d, "y", [], ["age"], kind="any")["status"]
    assert not K.unsafe_pairs({})
    d["period"] = 1; d["days"] = 91
    d2 = d.assign(period=2, y=np.where(d["arm"].eq(1), 0, 1))
    _, st = K.trajectory(pd.concat([d, d2], ignore_index=True), [], ["age"])
    assert isinstance(st, str) and st.startswith("not_feasible")


def t_disclosure():
    """The rules themselves, on planted leaks."""
    import fnd_core as K
    assert [K.r50(x) for x in (0, 1, 20, 21, 74, 1234)] == ["0", "<=20", "<=20", "~50", "~50", "~1,250"]
    n = np.arange(400)
    h = K.safe_flags({"a": n < 100, "b": n < 110, "c": n < 8, "d": n < 390, "e": n < 200})
    assert "c" in h and "d" in h and ("a" in h or "b" in h) and "e" not in h, h
    assert K.safe_flags({"a": n < 100}, {"Table 1 level": n < 110}) == {"a"}          # a leak against another table
    # three shown groups that add up to one more than a fourth: no single pair shows it, the combination does
    g = np.random.default_rng(0).permutation(400)
    h = K.safe_flags({"x": g < 100, "y": (g >= 100) & (g < 200), "x or y or five more": g < 205})
    assert h, "a sum of two groups against a third"
    ok = pd.DataFrame({"n_FND": ["<=20", 400], "level": ["18-29", "x"]})
    assert not K.release_problems({"t": ok})
    for bad in (pd.DataFrame({"n_FND": [7]}), pd.DataFrame({"people": ["20"]}), pd.DataFrame({"note": ["seen 2019-04-04"]}),
                pd.DataFrame({"person_id": ["x"]}), pd.DataFrame({"x": ["5000123"]}), pd.DataFrame({"x": ["/home/a/b"]})):
        assert K.release_problems({"t": bad}), bad
    for bad in ("seen in 7 patients", "n = 12 had EEG", "on 2019-04-04", "id 5000123", "gs://b/x", "write a@b.org"):
        assert K.text_problems(bad), bad
    for fine in ("fewer than 300 people", "~50 cases", "n = 120", "1,017 people", "FND03-2026.12.25", "ratio 1.20 (95% CI 1.1 to 1.3)"):
        assert not K.text_problems(fine), fine


def t_release_gate():
    """A leak planted in a table, a caption, a title, a figure or across two tables: nothing at all is released."""
    import aou_core as C
    import fnd_core as K
    import fnd_pipeline as S
    import fnd_release as R
    n = np.arange(400)
    plants = {
        "table": lambda sh: S.show("99", "planted", pd.DataFrame({"cases": [12]}), counts=[]),
        "caption": lambda sh: S.show("99", "planted", pd.DataFrame({"x": ["a"]}), counts=[], note="missing in 7 patients"),
        "title": lambda sh: S.show("99", "planted, n = 7", pd.DataFrame({"x": ["a"]}), counts=[]),
        "two tables": lambda sh: sh[1].update({"Table 1 level": n < 110, "Table 3 step": n < 100}),
        "remainder": lambda sh: sh[1].update({"step": n < 390}),
        "clean": lambda sh: sh[1].update({"Table 1 level": n < 200, "Table 3 step": n < 100})}
    tr = pd.DataFrame({"period": [1, 2], "days_before": ["1-91", "in 7 patients"], "rate_FND": [3, 2], "rate_comparator": [2, 2],
                       "ratio": [1.5, 1.0], "lo": [1.2, .9], "hi": [1.8, 1.1]})
    se = pd.DataFrame({"id": ["main"], "analysis": ["Primary analysis"], "ratio": [1.5], "lo": [1.2], "hi": [1.8], "status": ["estimated"]})
    plants["figure"] = lambda sh: (S.show("9", "f", tr, counts=[]), S.show("12", "s", se, counts=[]))
    for nm, plant in plants.items():
        with tempfile.TemporaryDirectory() as root, contextlib.redirect_stdout(io.StringIO()):
            root = Path(root); shown = {0: {}, 1: {}}
            C.CFG.update(run_dir=str(root), footnote_extra=""); C.STATE.update(cell="FND03", run=root)
            S.show("1", "fine", pd.DataFrame({"x": ["a"]}), counts=[])
            plant(shown)
            try:
                R.release(root, "x", "abc", shown); released = True
            except K.GateStop as exc:
                released = False
                assert "Table 3 step" not in str(exc) and not (root / "release").exists(), nm
            assert released == (nm == "clean"), nm


def t_codes():
    """The lists do what they say, and CODELISTS.md is the same list."""
    import fnd_config as F
    m = lambda rx, c: bool(re.search(rx, c))
    assert "300.13" not in F.STRICT + F.ICD9_FND and m(F.EXCLUDE_RX, "300.13") and m(F.EXCLUDE_RX, "F44.89")
    yes = dict(sym_seizure=["R56.9", "780.39", "R55"], sym_motor=["R26.89", "R25.1", "781.2", "784.51"], sym_sensory=["R20.2", "782.0"],
               dx_epilepsy=["G40.909", "345.10"], dx_ms=["G35", "340"], dx_movement=["G20", "G20.A1", "333.1", "G24.9"],
               ptsd=["F43.10", "309.81"], stroke=["I63.9", "434.91"], nc_skin=["L82.1", "702.19"], nc_refractive=["H52.13", "367.1"])
    no = dict(sym_seizure=["R56.00", "780.31", "780.4"], sym_motor=["R29.6", "R53.1"], sym_sensory=["R21"], dx_ms=["340.1", "G36.0"],
              dx_movement=["G25.81", "333.94", "332.1"], ptsd=["F43.20"], stroke=["I65.21"], dx_epilepsy=["R56.9"])
    for k, cs in yes.items():
        assert all(m(F.DX[k][0], c) for c in cs), k
    for k, cs in no.items():
        assert not any(m(F.DX[k][0], c) for c in cs), (k, [c for c in cs if m(F.DX[k][0], c)])
    px = dict(mri_brain=["70551", "B030ZZZ"], ct_head=["70450", "BW28ZZZ"], eeg=["95816", "95951", "95700", "95726", "4A10X4Z"],
              emg_ncs=["95886", "95904", "95913"], mri_spine=["72148", "72158"], lumbar_puncture=["62270", "62328"])
    for k, cs in px.items():
        assert all(m(F.PX[k][0], c) for c in cs), k
    assert not m(F.PX["eeg"][0], "95727") and not m(F.PX["mri_brain"][0], "70554")
    doc = CODE.parent / "CODELISTS.md"
    assert doc.read_text() == codelist_md(), "CODELISTS.md is out of date: python test_synthetic.py write-codelists"
    for f in ("fnd_sql.py", "fnd_pipeline.py", "fnd_core.py", "fnd_release.py"):
        assert not re.search(r"concept_id\s*(?:=|IN)\s*\(?\d{3,}", (CODE / f).read_text()), f"a typed concept ID in {f}"


def codelist_md():
    import fnd_config as F
    row = lambda k, rx, n: f"| {k} | `{rx.replace('|', chr(92) + '|')}` | `{n.replace('|', chr(92) + '|')}` |"
    L = ["# Code lists", "", "Written from `code/fnd_config.py` by `python code/test_synthetic.py write-codelists`; do not edit by hand.",
         "Each code is looked up in the CDR's own vocabulary, and dropped if its name does not match the second pattern.", "",
         "**FND, strict (primary):** " + ", ".join(F.STRICT) + ". **Broad (sensitivity S4) adds:** " + ", ".join(F.ICD9_FND) + ".",
         f"**Repeat rule, both arms:** the same family recorded again {F.REPEAT_DAYS[0]}-{F.REPEAT_DAYS[1]} days after the index date "
         "(for a case, any of the four strict codes). **Not FND:** ICD-9 300.13 (dissociative fugue) and 300.12 (amnesia).",
         "**Never a comparator:** any code matching `" + F.EXCLUDE_RX + "`, or a record carrying only the standard concept of an FND code.", "",
         "| Family | ICD-10-CM / ICD-9-CM pattern | Name must match |", "|---|---|---|"]
    L += [row(k, *v) for k, v in F.DX.items()]
    L += ["", "| Procedure | CPT-4 / ICD-10-PCS / ICD-9 pattern | Name must match |", "|---|---|---|"] + [row(k, *v) for k, v in F.PX.items()]
    L += ["", "**Antiseizure ingredients:** " + ", ".join(F.ASM) + ".", "",
          "**Encounter classes** (standard visit concepts by name, with descendants): " +
          "; ".join(f"{k} = {v}" for k, v in F.VISIT_ROOTS.items()) + ".", ""]
    return "\n".join(L)


TESTS = {k[2:]: v for k, v in list(globals().items()) if k.startswith("t_")}


def _one(name):
    t0 = time.time()
    try:
        TESTS[name]()
        return name, True, "", time.time() - t0
    except Exception:
        return name, False, traceback.format_exc()[-3500:], time.time() - t0


if __name__ == "__main__":
    if sys.argv[1:] == ["write-codelists"]:
        (CODE.parent / "CODELISTS.md").write_text(codelist_md()); sys.exit()
    todo = sys.argv[1:] or list(TESTS)
    with mp.get_context("spawn").Pool(min(4, mp.cpu_count(), len(todo))) as pool:
        res = []
        for r in pool.imap_unordered(_one, todo):
            print(f"{'ok  ' if r[1] else 'FAIL'} {r[0]:<20} {r[3]:5.0f} s   {' '.join((TESTS[r[0]].__doc__ or '').split())}", flush=True)
            res.append(r)
    for n, ok, tb, _ in res:
        if not ok:
            print(f"\n----- {n} -----\n{tb}")
    print("\nALL TESTS PASSED (synthetic data only; nothing ran against the CDR)." if all(r[1] for r in res) else "\nTESTS FAILED")
    sys.exit(0 if all(r[1] for r in res) else 1)
