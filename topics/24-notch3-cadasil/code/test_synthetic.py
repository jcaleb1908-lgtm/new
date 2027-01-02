"""Offline test for topic 24. Invented people only: no All of Us data and no network.

RUN24.py is run whole, from the same exec a notebook uses, against a small invented CDR in DuckDB. Its real BigQuery
SQL is parsed as BigQuery and translated, so a query that only a mock would accept fails here. Each failure case
changes one thing in that CDR and must stop at its own gate, with no estimate printed.

Usage: python topics/24-notch3-cadasil/code/test_synthetic.py [rules | completes [folder] | stops | new | setup]
Needs: pandas numpy scipy statsmodels matplotlib duckdb sqlglot
"""
import contextlib
import io
import re
import shutil
import sys
import tempfile
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import sqlglot

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path[:0] = [str(HERE), str(REPO), str(REPO / "tests")]
import aou_core as C  # noqa: E402
import bqcheck  # noqa: E402
import notch3core as N  # noqa: E402
import pmcore as P  # noqa: E402
import wbres as W  # noqa: E402

SEQ, DOM = N.load_reference()
THREE = {v: k for k, v in N.AA.items()}
CAD = "Cerebral autosomal dominant arteriopathy with subcortical infarcts and leukoencephalopathy"
DONE = []


def ok(name, cond, extra=""):
    if not cond:
        raise AssertionError(f"{name} {extra}")
    DONE.append(name)


# ------------------------------------------------------------------------------------------------ the rules alone
def test_rules():
    P_ = {"p.Arg182Cys": ("missense", "R", 182, "C"), "ENSP00000263388.1:p.(Arg182Cys)": ("missense", "R", 182, "C"),
          "NP_000426.2:p.(Cys183Arg)": ("missense", "C", 183, "R"), "p.R182C": ("missense", "R", 182, "C")}
    for s, want in P_.items():
        ok(f"parses {s}", N.parse_protein(s) == want)
    for s, cls in {"p.Arg182CysfsTer5": "frameshift", "p.(Arg182CysfsTer5)": "frameshift", "p.Cys183fs": "frameshift",
                   "p.Arg182Ter": "stop gained", "p.Cys183*": "stop gained", "p.(Arg182=)": "synonymous",
                   "ENST00000263388.7:c.546C>T(p.(Arg182=))": "synonymous", "p.C183C": "synonymous",
                   "p.Arg182_Cys183delinsCysTyr": "other protein change", "p.Cys183del": "other protein change",
                   "p.Met1?": "other protein change", "p.Ter2322CysextTer9": "other protein change",
                   '"p.Arg182Cys" "p.Arg90Cys"': "refused: several annotations",
                   "p.Arg182Cys;p.Arg90Cys": "refused: several annotations",
                   "ENSP00000999999.1:p.(Arg182Cys)": "refused: another protein",
                   "ENSP00000263388.2:p.(Arg182Cys)": "refused: another protein", "": "no protein change",
                   "c.1234+5G>A": "no protein change"}.items():
        ok(f"does not read {s!r} as missense", N.parse_protein(s)[0] == cls, N.parse_protein(s)[0])
    # The withdrawn V24 cell searched inside the string, which is how a frameshift entered its exposure.
    ok("searching instead of matching reads a frameshift as missense",
       bool(re.search(r"p\.\(?([A-Z][a-z]{2})([0-9]+)([A-Z][a-z]{2})", "p.Arg182CysfsTer5")))
    try:
        exec(compile((REPO / "V24_notch3_counts.py").read_text(), "V24", "exec"), {"__name__": "__main__"})
        raise AssertionError("the withdrawn cell ran")
    except SystemExit as stop:
        ok("the withdrawn cell refuses to run and points here", "RUN24.py" in str(stop))
    import topicmap
    ok("the shared runner refuses it too", "V24_notch3_counts" in topicmap.ON_HOLD)

    for tx, st in {"ENST00000263388.7": "accepted", "ENST00000263388.6": "accepted", "NM_000435.3": "accepted",
                   "ENST00000263388.5": "other version", "ENST00000263388.60": "other version", "ENST00000263388": "unversioned",
                   "NM_000435.2": "other version", "NM_000435.2": "other version",
                   "ENST00000601011.1": "other transcript", None: "other transcript"}.items():
        ok(f"transcript {tx} is {st}", N.transcript_status(tx) == st)

    shared = pd.read_csv(REPO / "reference" / "NOTCH3_EGFr.tsv", sep="\t", comment="#")
    ok("domain table equals the shared one", (shared[["egfr", "start_aa", "end_aa"]] == DOM[["egfr", "start_aa",
                                                                                            "end_aa"]]).all().all())

    def one(prot, cons="missense_variant"):
        return N.curate(pd.DataFrame({"vid": ["v"] * len(prot), "protein": prot, "consequence": [cons] * len(prot)}),
                        DOM, SEQ).iloc[0]
    ok("p.Arg544Cys is exposure", one(["p.Arg544Cys"])["class"] == N.EXPOSURE and one(["p.Arg544Cys"])["egfr"] == 0)
    ok("another cysteine at 544's neighbour gap is linker", one(["p.Ser157Cys"])["class"] == N.LINKER)
    ok("a cysteine past repeat 34 is outside", "outside" in one(["p.Arg1400Cys"])["class"])
    ok("a cysteine-sparing change is not exposure", one(["p.Arg75Pro"])["class"] == "other missense")
    ok("two different rows for one variant are refused", "several" in one(["p.Arg182Cys", "p.Arg90Cys"])["class"])
    ok("MANE aliases with identical protein change reconcile", one([
       "ENSP00000263388.1:p.(Arg182Cys)","NP_000426.2:p.(Arg182Cys)"])["class"] == N.EXPOSURE)
    ok("a stop consequence refuses a missense string", "contradicts" in one(["p.Arg182Cys"],
                                                                         "missense_variant&stop_gained")["class"])
    ok("one wrong reference residue refuses that variant", "canonical" in one(["p.Gly182Cys"])["class"])
    ok("position zero is refused", "canonical" in one(["p.Arg0Cys"])["class"])
    ok("tier of EGFr 11 is high", one(["p.Arg449Cys"])["tier"] == "high")

    ok("minimum denominator is 56", N.min_denominator() == 56 and N.cp(20, 56)[1] < .5 <= N.cp(20, 55)[1])
    lo, hi = N.cp(8, 20)
    ok("Clopper-Pearson matches a textbook value", abs(lo - .1912) < 5e-4 and abs(hi - .6395) < 5e-4, (lo, hi))


# -------------------------------------------------------------------------------------------------- the ledger
def test_ledger():
    L = N.Ledger(range(1000))
    L.add("all", range(100)); L.add("part", range(90)); L.add("small", range(12)); L.add("none", [])
    ok("a nested difference of ten is withheld", L.text("all") == "100" and L.text("part") == "withheld")
    ok("zero and twelve print alike", L.text("small") == L.text("none") == "<=20")
    L = N.Ledger(range(1000))
    L.add("total", range(200)); L.add("a", range(100)); L.add("b", range(100, 188)); L.add("c", range(188, 200))
    ok("a partition does not give up its small level", L.text("c") == "<=20" and L.text("b") == "withheld")
    ok("priority order decides what is kept", L.text("total") == "200" and L.text("a") == "100")
    rows = {x: None for x in (0, 7, 20)}
    for x in rows:
        L = N.Ledger(range(500)); L.add("d", range(80)); L.add("n", range(x)); rows[x] = L.proportion("n", "d")
    ok("a masked row is identical for 0, 7 and 20", rows[0] == rows[7] == rows[20] and rows[0]["percent"] == "")
    L = N.Ledger(range(500)); L.add("d", range(80)); L.add("n", range(70))
    ok("a small complement is bounded, not printed", L.proportion("n", "d")["numerator"] == "withheld"
       and L.proportion("n", "d")["ci95"].startswith("above"))
    L = N.Ledger(range(500)); L.add("d", range(80)); L.add("n", range(30))
    ok("an open row is exact", L.proportion("n", "d")["percent"] == "37.5")
    L = N.Ledger(range(100)); L.add("all", range(100)); L.add("part", range(90))
    L.shown = {"all": "100", "part": "90"}
    ok("the attack itself finds a planted leak", N.recoverable(L))
    rng = np.random.default_rng(24)
    for _ in range(200):
        L = N.Ledger(range(300))
        base = rng.permutation(300)[:rng.integers(60, 200)]
        L.add("base", base)
        for k in range(5):
            L.add(f"s{k}", rng.choice(base, rng.integers(5, len(base)), replace=False) if rng.random() < .6 else
                  np.union1d(base[rng.integers(1, 40):], rng.permutation(300)[:rng.integers(1, 30)]))
        assert not N.recoverable(L), "a printed combination gives up a small set"
    ok("200 random ledgers give up nothing to an exact attack", True)
    for bad in (["15"], ["1"], ["0"], ["12.5"]):
        try:
            N.assert_safe(pd.DataFrame({"people": bad}), ["people"])
        except RuntimeError:
            continue
        raise AssertionError(f"assert_safe let {bad} through")
    ok("the last check refuses small and unformatted counts", True)


# -------------------------------------------------------------------------------------------------- an invented CDR
def world(recorded=0.05, carriers=700, sick=0.25, nested=True, seed=24):
    """Tables of an invented CDR. `recorded`: chance that a sick, observed carrier has CADASIL recorded."""
    rng = np.random.default_rng(seed)
    n = 9000
    pid = np.arange(1, n + 1) + 5_000_000
    T = {}
    # annotation table: a carpet of ordinary missense, the exposure, and one of each trap
    rows = []
    pos0 = 15_170_000

    def add(prot, cons, count, tx="ENST00000263388.7"):
        rows.append((f"19-{pos0 + len(rows)}-G-A", N.GENE, tx, prot, cons, count))
    for p in range(45, 1370, 9):
        if SEQ[p - 1] not in "CA":
            add(f"ENSP00000263388.1:p.({THREE[SEQ[p - 1]]}{p}Ala)", "missense_variant", 3)
    share = {1231: .55, 544: .12, 1006: .12, 182: .11, 1261: .10}
    want = {}
    for p, s in share.items():
        ref = SEQ[p - 1]
        want[len(rows)] = int(carriers * s)
        add(f"ENSP00000263388.1:p.({THREE[ref]}{p}{'Arg' if ref == 'C' else 'Cys'})", "missense_variant",
            int(carriers * s))
    want[len(rows)] = 30
    add("ENSP00000263388.1:p.(Ser157Cys)", "missense_variant", 30)                  # between repeats
    add("ENSP00000263388.1:p.(Arg90CysfsTer5)", "frameshift_variant", 400)          # the legacy cell's mistake
    add("ENSP00000263388.1:p.(Arg110Ter)", "stop_gained", 60)
    add("ENST00000263388.7:c.99C>T(p.(Ala33=))", "synonymous_variant", 900)
    add(None, "intron_variant", 5000)
    vat = pd.DataFrame(rows, columns=["vid", "gene_symbol", "transcript", "aa_change", "consequence", "gvs_all_sc"])
    other = vat.iloc[:40].assign(transcript="ENST00000601011.1", aa_change="ENSP00000473138.1:p.(Arg12Cys)")
    refseq = vat.assign(transcript="NM_000435.3", aa_change=vat["aa_change"].str.replace("ENSP00000263388.1",
                                                                                      "NP_000426.2"))
    T["vat"] = pd.concat([vat, other, refseq], ignore_index=True)
    # people: exposure carriers do not overlap, so listed and linked counts agree
    pool = iter(rng.permutation(pid))
    link = {vat["vid"].iloc[i]: [int(next(pool)) for _ in range(k)] for i, k in want.items()}
    link[vat["vid"].iloc[-4]] = [int(next(pool)) for _ in range(400)]
    T["link"] = link
    T["nested"] = nested
    car = np.array([p for i in want for p in link[vat["vid"].iloc[i]]])
    T["person"] = pd.DataFrame({"person_id": pid, "birth_datetime": pd.Timestamp("1955-06-01") +
                                pd.to_timedelta(rng.integers(-7000, 7000, n), unit="D"),
                                "gender_concept_id": rng.choice([8507, 8532], n),
                                "race_concept_id": rng.choice([8527, 8516, 8515, 0], n, p=[.55, .2, .15, .1]),
                                "ethnicity_concept_id": rng.choice([38003563, 38003564], n, p=[.2, .8])})
    T["cb_search_person"] = pd.DataFrame({"person_id": pid, "has_whole_genome_variant": 1})
    seen = pid[rng.random(n) < .8]
    v = [(p, "2019-01-10") for p in seen] + [(p, "2023-06-01") for p in seen if p % 10] + \
        [(p, "2012-01-01") for p in pid]
    T["visit_occurrence"] = pd.DataFrame(v, columns=["person_id", "visit_start_date"])
    T["visit_occurrence"]["visit_occurrence_id"] = range(len(v))
    T["visit_occurrence_ext"] = T["visit_occurrence"][["visit_occurrence_id"]].assign(src_id="EHR site 7")
    T["concept"] = pd.DataFrame([
        (1, CAD, "ICD10CM", "I67.850", None), (2, "Cerebral infarction, unspecified", "ICD10CM", "I63.9", None),
        (3, "Vascular dementia", "ICD10CM", "F01.50", None), (4, "White matter disease, unspecified", "ICD10CM",
                                                                "R90.82", None),
        (5, "Migraine with aura", "ICD10CM", "G43.109", None), (6, "Hereditary cerebrovascular disease, other",
                                                                "ICD10CM", "I67.858", None),
        (11, CAD, "SNOMED", "390936003", "S"), (12, "Cerebral infarction", "SNOMED", "432504007", "S"),
        (13, "Vascular dementia", "SNOMED", "429998004", "S"), (14, "Imaging finding", "SNOMED", "365853002", "S"),
        (15, "Migraine with aura", "SNOMED", "4473006", "S"),
        (16, "Family history of " + CAD, "SNOMED", "1", "S"), (17, "Cerebrovascular disease", "SNOMED", "2", "S"),
        (8507, "Male", "Gender", "M", "S"), (8532, "Female", "Gender", "F", "S"), (8527, "White", "Race", "5", "S"),
        (8516, "Black or African American", "Race", "3", "S"), (8515, "Asian", "Race", "2", "S"),
        (0, "No matching concept", "None", "0", None),
        (38003563, "Hispanic or Latino", "Ethnicity", "H", "S"), (38003564, "Not Hispanic or Latino", "Ethnicity",
                                                                  "N", "S")],
        columns=["concept_id", "concept_name", "vocabulary_id", "concept_code", "standard_concept"])
    T["concept_relationship"] = pd.DataFrame([(1, 17), (2, 12), (3, 13), (4, 14), (5, 15)],
                                             columns=["concept_id_1", "concept_id_2"]).assign(relationship_id="Maps to")
    ill = np.concatenate([car[rng.random(len(car)) < sick], pid[rng.random(n) < .05]])
    kind = rng.choice([2, 3, 4], len(ill), p=[.6, .1, .3])
    std = {2: 12, 3: 13, 4: 14}
    snomed_only = rng.random(len(ill)) < .1
    co = pd.DataFrame({"person_id": ill, "condition_concept_id": [std[k] for k in kind],
                       "condition_source_concept_id": np.where(snomed_only, 0, kind),
                       "condition_start_date": pd.Timestamp("2016-01-01") +
                       pd.to_timedelta(rng.integers(0, 2200, len(ill)), unit="D")})
    said = np.concatenate([c for c in [np.intersect1d(ill, car)[rng.random(len(np.intersect1d(ill, car))) < recorded],
                                       rng.choice(np.setdiff1d(pid, car), 45, replace=False)]])
    by_snomed = rng.random(len(said)) < .2
    T["said"] = said
    cad = pd.DataFrame({"person_id": said, "condition_concept_id": np.where(by_snomed, 11, 17),
                        "condition_source_concept_id": np.where(by_snomed, 0, 1),
                        "condition_start_date": pd.Timestamp("2021-05-05")})
    # traps: family history of CADASIL, the sibling code I67.858, and a record after the cutoff
    some = car[:300]
    k = len(some)
    trap = pd.DataFrame({"person_id": np.tile(some, 3), "condition_concept_id": np.repeat([16, 17, 11], k),
                         "condition_source_concept_id": np.repeat([0, 6, 0], k),
                         "condition_start_date": np.repeat(pd.to_datetime(["2020-01-01", "2020-01-01", "2025-06-01"]),
                                                           k)})
    T["condition_occurrence"] = pd.concat([co, cad, trap], ignore_index=True)
    T["observation"] = pd.DataFrame({"person_id": car[:5], "observation_concept_id": 0,
                                     "observation_source_concept_id": 0,
                                     "observation_date": pd.Timestamp("2020-01-01")})
    T["exposed"] = np.array([p for i in list(want)[:-1] for p in link[vat["vid"].iloc[i]]])
    # Seven listed faulty samples. By default nobody who matters, so the other tests are undisturbed; setup tests swap them.
    T["faulty_samples"] = pd.DataFrame({"research_id": np.setdiff1d(pid, np.concatenate([car, said, ill]))[:7]})
    return T


def connect(T):
    con = duckdb.connect()
    for k, d in T.items():
        if isinstance(d, pd.DataFrame):
            con.register("_x", d)
            con.execute(f'CREATE TABLE "{k}" AS SELECT * FROM _x')
            con.unregister("_x")
    for t, cols in {"visit_occurrence": ["visit_start_date"], "condition_occurrence": ["condition_start_date"],
                    "observation": ["observation_date"]}.items():
        for c in cols:
            con.execute(f'ALTER TABLE "{t}" ALTER {c} TYPE DATE')
    if T["nested"]:
        con.execute('CREATE TABLE cb_variant_to_person (vid VARCHAR, person_ids STRUCT(list STRUCT(element BIGINT)[]))')
        con.executemany("INSERT INTO cb_variant_to_person VALUES (?, ?)",
                        [(k, {"list": [{"element": p} for p in v]}) for k, v in T["link"].items()])
    else:
        con.execute("CREATE TABLE cb_variant_to_person (vid VARCHAR, person_ids BIGINT[])")
        con.executemany("INSERT INTO cb_variant_to_person VALUES (?, ?)", list(T["link"].items()))
    return con


def answer(con, labels):
    def lit(p, v):
        return f"DATE '{v}'" if p.typ == "DATE" else "r'" + v + "'" if p.typ == "STRING" else str(v)

    def run(sql, params, label):
        labels.append(label)
        if "INFORMATION_SCHEMA" in sql:
            return pd.DataFrame({"table_name": ["visit_occurrence_ext", "visit_occurrence_ext", "visit_occurrence"],
                                 "column_name": ["src_id", "visit_occurrence_id", "visit_occurrence_id"]})
        for p in sorted(params, key=lambda q: -len(q.name)):
            v = "[" + ", ".join(lit(p, x) for x in p.value) + "]" if p.array else lit(p, p.value)
            if p.array and not p.value:
                v = f"CAST([] AS ARRAY<{p.typ}>)"
            sql = re.sub(rf"@{p.name}\b", lambda _: v, sql)
        sql = re.sub(r"`[^`]*\.([A-Za-z_]+)`", r"\1", sql)
        return con.execute(sqlglot.transpile(sql, read="bigquery", write="duckdb")[0]).df()
    return bqcheck.checked(run)


def listing(T, drop=(), twice=()):
    types = {"vat": {c: "STRING" for c in T["vat"].columns} | {"gvs_all_sc": "INTEGER"},
             "cb_variant_to_person": {"vid": "STRING", "person_ids": "RECORD", "person_ids.list": "RECORD[]",
                                      "person_ids.list.element": "INTEGER"} if T["nested"] else
             {"vid": "STRING", "person_ids": "INTEGER[]"},
             "cb_search_person": {"person_id": "INTEGER", "has_whole_genome_variant": "INTEGER"},
             "faulty_samples": {"research_id": "INTEGER"}}
    out = [W.Table(resource="r", project="p", dataset="variant_annotation_x" if k == "vat" else "C2025Q4R6", table=k,
                   rows=1, columns=v) for k, v in types.items() if k not in drop]
    out += [W.Table(t, dataset="another_x") for t in out if t["table"] in twice]
    return lambda rx, exclude=None, refresh=False: [t for t in out if re.search(
        rx, f"{t['resource']}|{t['dataset']}|{t['table']}", re.I)]


def run(T, drop=(), lose=None, folder=None, extra=None, twice=()):
    """The notebook cell, on an invented CDR. Returns (decision, ALL_TABLES text, folder, query labels, namespace)."""
    tmp, labels = folder or Path(tempfile.mkdtemp()) / "topic24_recognition" / "run1", []
    P.SRC_CACHE.clear()
    con = connect(T)
    if lose:                                    # a table the runner expects and the release does not have
        con.execute(f"DROP TABLE {lose}")
    C.CFG.update(q_override=answer(con, labels), run_dir=str(tmp), state_dir=None)
    W.find = listing(T, drop, twice)
    ns = {"REPO": str(REPO), "KEEP_MODULES": True, "CDR": "proj.C2025Q4R6",
          "EARLIER_NEVER_LEFT": folder is None, "EXCLUDE": "C2025Q4R6.faulty_samples", **(extra or {})}
    log = io.StringIO()
    with contextlib.redirect_stdout(log):
        exec(compile((HERE / "RUN24.py").read_text(), "RUN24.py", "exec"), ns)
    out = tmp / "release" / "ALL_TABLES.txt"
    assert out.exists() != bool(ns["G"]["blocked"]), "release/ must hold the file exactly when nothing was blocked"
    return ns["DECISION"], out.read_text() if out.exists() else "", tmp, labels, ns, log.getvalue()


def table(tmp, tid):
    return pd.read_csv(tmp / "internal_unmasked" / "holding" / "tables" / f"V24R_{tid}.csv", dtype=str).fillna("")


def disclosure(tmp, ns):
    """Every file that may be copied out, and the independent attack on the ledger that printed them."""
    assert {f.name for f in (tmp / "release").iterdir()} <= {"ALL_TABLES.txt", "FIG1_recorded_share.png"}
    for f in (tmp / "internal_unmasked" / "holding" / "tables").glob("V24R*.csv"):
        d = pd.read_csv(f, dtype=str).fillna("")
        assert not any("person_id" in c for c in d.columns)
        for c in set(d.columns) & {"people", "numerator", "denominator"}:
            for v in d[c]:
                assert not re.fullmatch(r"[0-9,]+", v) or int(v.replace(",", "")) > 20, (f.name, c)
    if "ledger" in ns["G"]:
        assert not N.recoverable(ns["G"]["ledger"])
        hidden, _ = C.leak_hidden({k: v for k, v in ns["G"]["ledger"].sets.items() if ns["G"]["ledger"].visible(k)},
                                  np.ones(len(ns["G"]["ledger"].ix)))
        assert not hidden, f"the kit's own leak check would hide {hidden}"


def truth(T):
    """The primary numerator and denominator, recomputed from the invented tables without the runner's code."""
    v = T["visit_occurrence"]
    last = v.loc[pd.to_datetime(v["visit_start_date"]) >= "2018-10-01"].groupby("person_id")["visit_start_date"].max()
    c = T["condition_occurrence"]
    sick = c.loc[c["condition_source_concept_id"].isin([2, 3, 4]) |
                 (c["condition_source_concept_id"].eq(0) & c["condition_concept_id"].isin([12, 13]))]
    first = sick.groupby("person_id")["condition_start_date"].min()
    den = {p for p in (set(T["exposed"]) & set(first.index) & set(last.index)) - set(T["faulty_samples"]["research_id"])
           if (pd.Timestamp(last[p]) - max(first[p], pd.Timestamp("2018-10-01"))).days >= 365}
    return len(den & set(T["said"])), len(den)


def test_completes(show_folder=None):
    # A. the expected world: diagnosis rarely recorded, numerator masked, claim still decided
    T = world()
    d, text, tmp, labels, ns, log = run(T)
    x, n = truth(T)
    ok("A completes and supports the claim", d["value"] == "COMPLETE: claim supported", d)
    est = table(tmp, "7").iloc[0]
    ok("A primary is masked with a bound", x <= 20 and est["numerator"] == "<=20" and est["percent"] == ""
       and est["denominator"] == str(n) and est["ci95"] == f"below {100 * N.cp(20, n)[1]:.1f}%", (x, n, dict(est)))
    ok("A ledger holds the true numerator", ns["G"]["ledger"].n("P  carriers with a compatible record|num") == x)
    ok("A frameshift carriers are not exposed", len(ns["G"]["ex"]) == len(T["exposed"]))
    ok("A model is not fitted", "not fitted" in table(tmp, "9")["status"].iloc[0])
    ok("A family history and I67.858 are not CADASIL", set(ns["G"]["cadasil"]) == set(T["said"]))
    ok("A small variant classes are masked", set(table(tmp, "2")["distinct variants"]) == {"0", "<=20", "118"})
    ok("A figure is released", (tmp / "release" / "FIG1_recorded_share.png").stat().st_size > 5000)
    disclosure(tmp, ns)
    ok("A discloses nothing", True)
    if show_folder:
        for f in ("ALL_TABLES.txt", "FIG1_recorded_share.png"):
            shutil.copy(tmp / "release" / f, Path(show_folder) / f)

    inside = pd.read_csv(tmp / "internal_unmasked" / "estimates_INTERNAL.csv").iloc[0]
    ok("A complete numbers stay inside", (inside["numerator"], inside["denominator"]) == (x, n))
    ok("A printed reading uses the bound", d["reading"].startswith("below a third") and f"Of {n} carriers" in text)
    e = table(tmp, "7").set_index("analysis")["denominator"]
    ok("A founder split is a partition of P", int(e["F1 of P: carriers of p.Arg1231Cys"])
       + int(e["F2 of P: carriers of any other variant"]) == n)
    test_release(T, tmp, ns, n)

    # B. a world where most are recorded: exact estimate, claim refused, model fitted
    T = world(recorded=0.6, carriers=1200)
    d, text, tmp, labels, ns, log = run(T)
    x, n = truth(T)
    est = table(tmp, "7").iloc[0]
    ok("B refuses the claim", d["value"] == "COMPLETE: claim not supported", d)
    ok("B primary equals the independent recount", (est["numerator"], est["denominator"], est["percent"]) ==
       (str(x), str(n), f"{100 * x / n:.1f}"), (x, n, dict(est)))
    ok("B model is fitted", "prevalence ratio" in table(tmp, "9").columns and len(table(tmp, "9")) == 4)
    disclosure(tmp, ns)
    ok("B discloses nothing", True)

    # C. a plain ARRAY linkage column, as in earlier builds
    d, *_ = run(world(nested=False))
    ok("C reads a plain array", d["value"].startswith("COMPLETE"), d)


def test_release(T, tmp, ns, n):
    """The last review must catch each kind of leak when it is planted, and an earlier release it does not match."""
    hold = tmp / "internal_unmasked" / "holding" / "tables"
    text = (hold / "ALL_TABLES.txt").read_text()
    tables = {h[0]: pd.read_csv(hold / f"V24R_{h[0]}.csv", dtype=str, keep_default_na=False) for h in ns["HELD"]}
    est, G = tables["7"], ns["G"]
    drawn = [(a, p, c) for a, p, c in zip(est["analysis"], est["percent"], est["ci95"]) if c]
    good = dict(text=text, tables=tables, ledger=G["ledger"], people={h[0]: h[3] for h in ns["HELD"]}, plotted=drawn,
                sentence=G["sentence"], before=[], now=G["released"], expected={h[0]: h[2] for h in ns["HELD"]})

    def caught(name, says, **change):
        bad = N.release_problems(**{**good, **change})
        ok(f"release review catches {name}", any(says in b for b in bad), bad)

    def cell(tid, col, value):
        t2 = {k: v.copy() for k, v in tables.items()}
        t2[tid].loc[0, col] = value
        return t2
    ok("release review passes the clean run", N.release_problems(**good) == [])
    caught("a small count in a table", "not cleared", tables=cell("7", "numerator", "7"))
    caught("a large count the ledger never cleared", "not cleared", tables=cell("6", "people", "701"))
    other = next(v for v in good["now"].values() if v != tables["6"].iloc[0]["people"])
    caught("another cleared count copied into the wrong cell", "differs from its reviewed cell",
           tables=cell("6", "people", other))
    caught("a percentage beside a hidden count", "hidden count", tables=cell("7", "percent", "5.1"))
    caught("an interval that is not the common bound", "hidden count", tables=cell("7", "ci95", "below 9.9%"))
    caught("a figure that differs", "figure", plotted=[("P", "5.1", "2.0-9.0")] + drawn[1:])
    caught("a hidden number in the prose", "prose", sentence=G["sentence"].replace("20 or fewer", "7"))
    caught("a small count in words", "in words", text=text + "\nonly 7 people")
    caught("an identifier", "identifier", text=text + "\nperson_id 5000001")
    caught("a table nobody reviewed", "not reviewed", text=text + "\n--- V24R.99 extra ---\n")
    caught("an earlier release that can be subtracted", "earlier release", before=[{next(iter(good["now"])): "141"}])
    leaky = N.Ledger(range(100)); leaky.add("all", range(100)); leaky.add("part", range(90))
    leaky.shown = {"all": "100", "part": "90"}
    caught("two counts that subtract to ten", "combined", ledger=leaky)

    # Whole runs: an identical rerun may go out, a changed one may not, nor one beside the withdrawn cell's output.
    base = tmp.parent
    again = run(T, folder=base / "run2")
    ok("an identical rerun is released", not again[4]["G"]["blocked"])
    fewer = dict(T, visit_occurrence=T["visit_occurrence"].loc[~(T["visit_occurrence"]["person_id"] % 97 == 0)])
    d, text2, _, _, ns3, log = run(fewer, folder=base / "run3")
    ok("a changed rerun is blocked", text2 == "" and "RELEASE BLOCKED" in log and "earlier release" in log)
    ok("a blocked run prints no count", str(len(ns3["G"]["pop"])) not in log)
    d, text2, *_ = run(fewer, folder=base / "run4", extra={"EARLIER_NEVER_LEFT": True})
    ok("it goes out once the earlier ones are declared never copied", text2 != "")
    old = base.parent / "topic24" / "tables"
    old.mkdir(parents=True)
    (old / "ALL_TABLES.txt").write_text("legacy")
    ok("legacy output beside it blocks the release", "withdrawn" in run(T, folder=base / "run5")[5])


def test_stops():
    """Each failure stops at its gate; nothing after it is queried and no estimate is written."""
    def stops(name, T, gate, says, drop=(), last=None):
        d, text, tmp, labels, ns, log = run(T, drop)
        ok(f"{name}: stops", d["value"] == "STOP" and says in d["why"], d)
        g = table(tmp, "1")
        ok(f"{name}: at {gate}", g["result"].iloc[-1] == "FAIL" and g["gate"].iloc[-1].startswith(gate))
        ok(f"{name}: no estimate", not (tmp / "internal_unmasked" / "holding" / "tables" / "V24R_7.csv").exists())
        ok(f"{name}: no later query", last is None or labels[-1] == last, labels)
        disclosure(tmp, ns)

    vq, lq, rq = "NOTCH3 on the MANE transcript", "NOTCH3 carriers by person", "diagnosis records"
    T = world(); T["vat"]["transcript"] = T["vat"]["transcript"].replace({"ENST00000263388.7": "ENST00000263388.5",
                                                                          "NM_000435.3": "NM_000435.2"})
    stops("another transcript version", T, "1", "accepted version", last=vq)
    T = world(); T["vat"]["transcript"] = T["vat"]["transcript"].replace(
        {"ENST00000263388.7":"ENST00000263388", "NM_000435.3":"NM_000435"})
    stops("unversioned transcripts cannot identify exact MANE", T, "1", "accepted version", last=vq)
    T = world(); T["vat"]["aa_change"] = T["vat"]["aa_change"].str.replace(
        r"\((\w{3})(\d+)(Ala|Cys|Arg)\)", lambda m: f"({m[1]}{int(m[2]) + 1}{m[3]})", regex=True)
    stops("numbering shifted by one residue", T, "1", "not numbered", last=vq)
    T = world(); T["vat"] = T["vat"].loc[~T["vat"]["aa_change"].astype(str).str.contains("1231")]
    stops("the positive control is missing", T, "1", "commonest published", last=vq)
    T = world(); k = T["vat"].loc[T["vat"]["aa_change"].astype(str).str.contains("1231"), "vid"].iloc[0]
    T["link"][k] = T["link"][k][:100]
    stops("linkage loses carriers", T, "2", "do not match", last=lq)
    # Over-linkage in the linker-only sensitivity must not rescue loss of the
    # founder from the primary exposure; the pooled old ratio could pass.
    T = world()
    founder = T["vat"].loc[T["vat"]["aa_change"].astype(str).str.contains("1231"),"vid"].iloc[0]
    linker = T["vat"].loc[T["vat"]["aa_change"].astype(str).str.contains("Ser157Cys"),"vid"].iloc[0]
    T["link"][founder] = T["link"][founder][150:]
    T["link"][linker] += list(range(8000000,8000150))
    stops("linker-only overlinkage cannot rescue primary linkage", T, "2", "do not match", last=lq)
    T = world(); T["link"] = {"chr" + k: v for k, v in T["link"].items()}
    stops("the two tables write variant IDs differently", T, "2", "do not match", last=lq)
    T = world(); T["concept"].loc[0, "concept_name"] = "Something else"
    stops("the code has another name", T, "3", "expected name", last="concepts")
    T = world(recorded=0); c = T["condition_occurrence"]
    T["condition_occurrence"] = c.loc[~c["person_id"].isin(T["said"][10:]) | c["condition_source_concept_id"].isin([2, 3, 4])]
    stops("CADASIL is hardly recorded anywhere", T, "3", "hardly recorded", last=rq)
    stops("too few carriers with the disease", world(carriers=250, sick=.05), "4", "fewer than 56",
          last="EHR visits since the code began")
    T = world(); T["visit_occurrence"] = T["visit_occurrence"].loc[T["visit_occurrence"]["visit_start_date"].lt("2020")]
    stops("too little observation after the code", T, "4", "fewer than 56")

    # An unexpected error is an ERROR, never a result, and its message stays out of the file that leaves.
    d, text, tmp, labels, ns, log = run(world(), lose="condition_occurrence")
    ok("a query error is reported as an error", d["value"].startswith("ERROR in gate 3"), d)
    ok("its message is not in the copied file", "condition_occurrence" not in text and "condition_occurrence" in log)


def test_new_blockers():
    # A conflicting ICD source takes precedence over a named CADASIL standard
    # mapping; named SNOMED source can separately establish a record.
    T = world()
    # One qualifying variant is present only on the exact RefSeq MANE alias.
    # Selecting all Ensembl rows and discarding RefSeq would lose its carriers.
    only_refseq = T["vat"]["aa_change"].astype(str).str.contains("Arg182Cys") & T["vat"]["transcript"].eq("ENST00000263388.7")
    T["vat"] = T["vat"].loc[~only_refseq]
    no = int(next(p for p in T["exposed"] if p not in T["said"]))
    yes = int(next(p for p in T["exposed"] if p != no and p not in T["said"]))
    T["condition_occurrence"] = pd.concat([T["condition_occurrence"], pd.DataFrame({
        "person_id":[no,yes], "condition_concept_id":[11,17], "condition_source_concept_id":[6,11],
        "condition_start_date":pd.to_datetime(["2021-05-05","2021-05-05"])})],ignore_index=True)
    T["said"] = np.append(T["said"],yes)
    d, text, tmp, labels, ns, log = run(T)
    ok("ICD precedence prevents conflicting mapped CADASIL", no not in ns["G"]["cadasil"])
    ok("named SNOMED source is recognized even if broad standard mapping", yes in ns["G"]["cadasil"])
    ok("source conflict and named source match independent outcome truth", set(ns["G"]["cadasil"]) == set(T["said"]))
    ok("exact RefSeq-only MANE variants are retained", len(ns["G"]["ex"]) == len(T["exposed"]))
    ok("public release does not print the workspace project ID", "proj.C2025Q4R6" not in text)
    disclosure(tmp,ns)

    # Linker coverage failing by itself does not change the primary estimand,
    # but S7 and the linker-defined noncarrier exclusion cannot be reported.
    T = world()
    linker = T["vat"].loc[T["vat"]["aa_change"].astype(str).str.contains("Ser157Cys"),"vid"].iloc[0]
    T["link"][linker] = []
    d,text,tmp,labels,ns,log = run(T)
    est = table(tmp,"7").set_index("analysis")
    ok("incomplete linker sensitivity leaves primary intact", d["value"].startswith("COMPLETE") and
       est.loc["S7 adding cysteine changes between repeats","result"] == "linker-only carrier linkage incomplete")
    ok("incomplete linker sensitivity blocks noncarrier reference",
       est.loc["Q2 non-carriers with a compatible record","numerator"] == "not run")

    # Export history unconfirmed: complete calculation is retained, but no
    # release is made. Attestation afterwards rerenders without more queries.
    T = world()
    d,text,tmp,labels,ns,log = run(T,extra={"EARLIER_NEVER_LEFT":False})
    ok("unknown export history prevents first numerical release",
       text == "" and "earlier export history" in log)
    previous_queries = list(labels)
    ns["EARLIER_NEVER_LEFT"] = True
    with contextlib.redirect_stdout(io.StringIO()):
        bad = ns["release"]()
    ok("verified never-exported attestation allows release without rerun", bad == [] and
       (tmp/"release"/"ALL_TABLES.txt").exists() and labels == previous_queries)

    # Complete-case support, not the full cohort's event count, gates the supporting model.
    m = pd.DataFrame({"age":np.arange(120,dtype=float)+20,"years":1.5+np.arange(120)/100,
                      "sex":["Female","Male"]*60,"not p.Arg1231Cys":[0,1,1,0]*30})
    m.loc[:20,"age"] = np.nan
    before = len(ns["HELD"])
    ns["model"](None,m,pd.Index(range(60)))
    ok("model gate checks events among complete cases", len(ns["HELD"]) == before+1 and
       "complete-case" in ns["HELD"][-1][2].iloc[0]["status"])

    # Resource resolver never silently accepts a different CDR.
    old_override = C.CFG.get("q_override")
    old_list = W.list_resources
    old_cdr = ns["CDR"]
    try:
        C.CFG["q_override"] = None
        W.list_resources = lambda:pd.DataFrame({"project":["linked"],"dataset":["C2025Q4R6"]})
        ns["CDR"] = ""
        ok("one linked v9 CDR is resolved", ns["resolve_cdr"]() == "linked.C2025Q4R6")
        ns["CDR"] = "unlinked.C2025Q4R6"
        try:
            ns["resolve_cdr"]()
            raise AssertionError("unlinked CDR was accepted")
        except SystemExit:
            ok("unlinked explicit CDR is refused",True)
    finally:
        C.CFG["q_override"] = old_override
        W.list_resources = old_list
        ns["CDR"] = old_cdr


def test_setup():
    """A setup problem stops the cell before the paid scan, is never called a result, and leaves nothing to copy."""
    paid = "NOTCH3 on the MANE transcript"

    def refuses(name, says, T=None, **kw):
        labels = []
        real = globals()["answer"]
        globals()["answer"] = lambda con, _: real(con, labels)
        try:
            run(T or world(), **kw)
        except SystemExit as e:
            m = str(e)
            ok(f"setup: {name}", all(s in m for s in says) and "not a result" in m and paid not in labels, (m, labels))
            ids = (T or world())["faulty_samples"]["research_id"]
            ok(f"setup: {name}, no ID in the message", not any(str(i) in m for i in ids))
        else:
            raise AssertionError(f"{name}: the run started")
        finally:
            globals()["answer"] = real
        ok(f"setup: {name}, nothing released", not (Path(C.CFG["run_dir"]) / "release").exists())

    refuses("no annotation table", ["Add it under Resources"], drop=("vat",))
    refuses("no linkage table", ["no variant-to-person table"], drop=("cb_variant_to_person",))
    refuses("two annotation tables", ["ANNOTATION_TABLE", "p.another_x.vat", "p.variant_annotation_x.vat"], twice=("vat",))
    refuses("two linkage tables", ["LINKAGE_TABLE"], twice=("cb_variant_to_person",))
    refuses("a table name that is not there", ["no table with gene", "ANNOTATION_TABLE"],
            extra={"ANNOTATION_TABLE": "elsewhere.vat"})
    refuses("the exclusion list is not given", ["EXCLUDE is not set"], extra={"EXCLUDE": ""})
    refuses("everything wrong is reported at once", ["EXCLUDE is not set", "LINKAGE_TABLE", "Add it under Resources"],
            extra={"EXCLUDE": ""}, drop=("vat",), twice=("cb_variant_to_person",))
    refuses("the exclusion table is not linked", ["no table of that name"], extra={"EXCLUDE": "C2025Q4R6.nothing"})
    refuses("the exclusion file is missing", ["could not be read (FileNotFoundError)"], extra={"EXCLUDE": "/no/such.csv"})
    for name, change in {"one ID short": lambda d: d.iloc[:6], "one ID repeated": lambda d: d.iloc[[0, 0, 1, 2, 3, 4, 5]],
                         "an eighth ID": lambda d: pd.concat([d, d.iloc[:1] + 1000])}.items():
        T = world(); T["faulty_samples"] = change(T["faulty_samples"])
        refuses(f"exclusion list with {name}", ["exactly the number"], T)
    T = world(); T["faulty_samples"] = T["faulty_samples"] + 50_000_000
    refuses("a list of IDs from elsewhere", ["not in this release"], T)

    # Version .6, which GENCODE 27 carries, gives the same answer as .7 to the last row.
    seven, six = world(), world()
    six["vat"] = six["vat"].loc[six["vat"]["transcript"].ne("NM_000435.3")].copy()      # v9 lists Ensembl only
    six["vat"]["transcript"] = six["vat"]["transcript"].replace("ENST00000263388.7", "ENST00000263388.6")
    a, b = run(seven), run(six)
    ok("transcript .6 completes", b[0]["value"].startswith("COMPLETE") and "found: ENST00000263388.6" in b[1], b[0])
    ok("transcript .6 gives the same tables as .7", all(table(a[2], t).equals(table(b[2], t)) for t in ("2", "6", "7", "8")))
    # Choosing one of two tables works, and so does each way of giving the list.
    d = run(world(), twice=("vat",), extra={"ANNOTATION_TABLE": "variant_annotation_x.vat"})
    ok("a named annotation table is used", d[0]["value"].startswith("COMPLETE") and table(d[2], "7").equals(table(a[2], "7")))

    # The listed people, when they matter: carriers with disease, with and without CADASIL recorded.
    T = world(recorded=0.6, carriers=1200)
    x0, n0 = truth(T)
    G = run(T)[4]["G"]
    inside, named = G["pop"], G["pop"].intersection(pd.Index(T["said"]))
    ids = list(named[:4]) + list(inside.difference(named)[:3])
    T["faulty_samples"] = pd.DataFrame({"research_id": ids})
    d, text, tmp, labels, ns, log = run(T)
    x, n = truth(T)
    r = pd.read_csv(tmp / "internal_unmasked" / "estimates_INTERNAL.csv").iloc[0]
    ok("listed people leave numerator and denominator", (x0 - x, n0 - n) == (4, 7) and
       (r["numerator"], r["denominator"]) == (x, n), (x0, x, n0, n, dict(r)))
    G = ns["G"]
    for k, s in dict(who=G["who"]["person_id"], rec=G["rec"]["person_id"], visits=G["visits"].index, person=G["person"].index,
                     wgs=G["wgs"], cadasil=G["cadasil"], cadasil_code=G["cadasil_code"], ex=G["ex"],
                     first=G["first"].index).items():
        ok(f"no listed person is left in {k}", not pd.Index(s).isin(ids).any())
    ok("no listed ID is printed or saved", not any(str(i) in text + log for i in ids) and not any(
        str(i) in f.read_text(errors="ignore") for f in tmp.rglob("*") if f.suffix in (".csv", ".txt", ".sql", ".json")
        for i in ids))
    ok("the released gates say they were left out", "Known Issue 8 are left out" in text)
    disclosure(tmp, ns)
    for name, body in {"csv with a header": "research_id,why\n" + "".join(f"{i},x\n" for i in ids),
                       "plain list": "\n".join(map(str, ids)) + "\n"}.items():
        f = Path(tempfile.mkdtemp()) / "list.csv"
        f.write_text(body)
        ok(f"the list as a file, {name}", len(run(T, extra={"EXCLUDE": str(f)})[4]["G"]["pop"]) == n)
    real, W._run = W._run, lambda cmd, timeout=180: "research_id\n" + "\n".join(map(str, ids)) if cmd[-1].startswith(
        ("gs://", "--billing")) and "gs://b/list.csv" in cmd else 1 / 0
    try:
        ok("the list in a bucket", len(run(T, extra={"EXCLUDE": "gs://b/list.csv"})[4]["G"]["pop"]) == n)
    finally:
        W._run = real
    ok("two ID columns are not guessed between", N.parse_ids("person_id,sample_id\n1,2") == [])
    ok("several unnamed columns are not guessed between", N.parse_ids("1,2\n3,4") == [])


if __name__ == "__main__":
    # "rules", "completes" or "stops" runs one part, so the three can run side by side; no argument runs all.
    # "completes <folder>" also copies the invented run's two output files there, to look at.
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    if part in ("all", "rules"):
        test_rules()
        test_ledger()
    if part in ("all", "completes"):
        test_completes(sys.argv[2] if len(sys.argv) > 2 else None)
    if part in ("all", "stops"):
        test_stops()
    if part in ("all", "new"):
        test_new_blockers()
    if part in ("all", "setup"):
        test_setup()
    if not DONE:
        raise SystemExit("unknown part: use rules, completes, stops, new, setup, or nothing")
    print(f"topic 24, {part}: {len(DONE)} checks passed")
