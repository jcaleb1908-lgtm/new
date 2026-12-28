"""test_synthetic.py - offline tests of topic 10 on an invented CDR (synthetic_cdr.py). No real data, no network.

  pip install duckdb sqlglot pandas scipy statsmodels pyarrow matplotlib
  python topics/10-zoster-phn/code/test_synthetic.py            all tests, in independent groups side by side (about a minute)
  python topics/10-zoster-phn/code/test_synthetic.py estimators  one group: definitions, estimators, run, scenarios, gates1, gates2, release
"""
import contextlib
import copy
import io
import json
import re
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

CODE = Path(__file__).resolve().parent
REPO = CODE.parents[2]
for p in (str(REPO / "tests"), str(REPO), str(CODE)):
    sys.path.insert(0, p)
import aou_core as C                 # noqa: E402
import bqcheck                       # noqa: E402
import synthetic_cdr as S            # noqa: E402
import z10_config as K               # noqa: E402
import z10_core as Z                 # noqa: E402

TMP = Path(tempfile.mkdtemp(prefix="z10_"))
TESTS = {}                            # group -> its tests; groups share nothing, so they can run at the same time
GROUP = "definitions"
SYNTHETIC_PRIOR = [900000, 920000]  # invented prior releases, not Workbench results


def reviewed_ledger(counts=None):
    return {"reviewed": True, "complete": True, "counts": list(SYNTHETIC_PRIOR if counts is None else counts)}


def cell(world, name, source=None, **rc):
    """Execute RUN_Z10.py exactly as the notebook cell does. Returns (result, everything it printed)."""
    C.CFG.update(q_override=bqcheck.checked(world.query), dry_override=rc.pop("gib", 0.1))
    sys.modules["aou_core"].CFG.update(C.CFG)
    ledger = TMP / f"{name}_prior_release_INTERNAL.json"
    ledger.write_text(json.dumps(reviewed_ledger()))
    rc.setdefault("PRIOR_RELEASE_LEDGER", str(ledger))
    ns = {"Z10_RUN": dict(REPO=str(REPO), RUN_ROOT=str(TMP / name), CDR=rc.pop("CDR", S.CDR),
                          **{"MODE": "run", "PROTOCOL_APPROVED": K.VERSION, **rc})}
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(source or (CODE / "RUN_Z10.py").read_text(), "RUN_Z10.py", "exec"), ns)
    return ns["Z10_RESULT"], buf.getvalue()


def run(world, name, **rc):
    """The analysis cell, then the release cell. Returns (result, printed by the analysis, released text)."""
    res, out = cell(world, name, **rc)
    n = len(world.calls)
    rel, _ = cell(world, name, MODE="release")
    assert len(world.calls) == n, "the release step must not query"
    return res, out, Path(rel["file"]).read_text()


def blocks(txt):
    out = {}
    for b in txt.split("\n=== ")[1:]:
        head, rest = b.split("\n", 1)
        out[head.split(" | ")[0]] = pd.read_csv(io.StringIO(rest.split("\nNote: ")[0]), dtype=str, keep_default_na=False)
    return out


def test(fn):
    TESTS.setdefault(GROUP, []).append(fn)
    return fn


def prepared(world):
    C.CFG.update(q_override=bqcheck.checked(world.query), cdr=S.CDR, run_dir=str(TMP / "unit"), state_dir=str(TMP / f"s{id(world)}"))
    C.STATE.update(run=None, cell="T")
    with contextlib.redirect_stdout(io.StringIO()):
        R = Z.resolve()
        E, qc = Z.prepare(Z.extract(R, None), R, r"^EHR site")
    return E, qc, R


# ================================================================================================ definitions, by hand
def cases():
    w = S.World()
    acy, val = "acyclovir 400 MG Oral Tablet", "valacyclovir 1000 MG Oral Tablet"
    w.case(1, av=[(-700, acy), 0])                                  # remote herpes simplex course, then treated on time
    w.case(2, av=[(-700, acy)])                                     # remote course only
    w.case(3)
    for pid, k in ((4, -1), (5, 3), (6, 4), (7, -2), (8, -90), (9, -91)):
        w.case(pid, av=[k])
    w.case(10, zoster=[(-100, ("ICD10CM", "B02.29")), 0], av=[0])   # postherpetic code first: not incident
    w.case(11, zoster=[-300, 0], av=[0])                            # earlier episode: index is the first
    w.case(12, av=[-30, 1])                                         # suppression, then a new start
    w.case(13, av=[(0, "acyclovir 0.05 MG/MG Topical Cream", "EHR prescription", "Topical")])
    w.case(14, av=[(0, "acyclovir 50 MG Buccal Tablet")])
    w.case(15, av=[(0, acy, "EHR prescription", "Ophthalmic")])
    w.case(16, av=[(0, val, "EHR medication list")])
    w.case(17, av=[(0, val, "EHR")])
    w.case(18, av=[(0, "acyclovir 50 MG/ML Injectable Solution", "EHR prescription", "Intravenous")])
    w.case(19, visits=(-200, -30, 0, 60), av=[0])                   # 200 days of record
    w.case(20, visits=(-800, 0, 60), av=[0])                        # nothing in the prior year
    w.case(21, visits=(-800, -30, 0), av=[0])                       # nothing after the window
    w.case(22, visits=(-800, -30, 0), av=[0])                       # the same, but died on day 2
    w.rows["death"].append((22, S.T0 + pd.Timedelta(days=2)))
    w.case(23, ctype="EHR problem list", av=[0])
    w.case(24, birth="2001-06-02", av=[0])                          # 17 on the index date, 18 the next day
    w.case(25, birth="2001-06-01", av=[0])                          # 18 that day
    w.case(26, t0=pd.Timestamp("2024-12-30"), av=[0])               # window runs past the cutoff
    w.case(27, visits=(-200, -30, 0, 60), av=[(-900, "lisinopril 10 MG Oral Tablet", "EHR medication list"), 0])
    w.case(28, src="PPI/PM", av=[0])
    w.case(29, zoster=[-300, 100], visits=(-400, -350, -100, 0, 60, 100, 200), av=[100])
    w.case(30, zoster=[(0, ("ICD10CM", "B02.99"))], av=[0])
    w.case(31, race="Black or African American")
    w.cond(31, S.T0 - pd.Timedelta(days=100), ("ICD10CM", "B20"))
    w.cond(31, S.T0 - pd.Timedelta(days=900), ("ICD10CM", "B00.1"))
    w.case(32)
    w.drug(32, S.T0 - pd.Timedelta(days=1), "methotrexate 2.5 MG Oral Tablet")        # started with the episode: not a prior exposure
    w.case(33, zoster=[0, (0, ("ICD10CM", "B02.31"))])
    w.case(34, av=[0], race="PMI: Skip", eth="Hispanic or Latino")
    w.case(35, av=[0])
    w.rows["death"].append((35, S.T0 - pd.Timedelta(days=50)))                        # dead before the index date
    return w.freeze()


E1, QC1, _ = prepared(cases())
BASE1 = Z.build(E1, site_capture=False)[0]
ty = lambda pid, f=BASE1: int(f.loc[pid, "treated"])                                            # noqa: E731


@test
def remote_antiviral_does_not_hide_treatment():
    """An old herpes simplex course plus a start on day 0 is treated; the old course alone is not."""
    assert ty(1) == 1 and ty(2) == 0 and ty(3) == 0
    first_ever = E1["av"].groupby("person_id")["d"].min()
    assert not (first_ever[1] - S.T0).days in range(-1, 4), "the earlier rule must be wrong here, or this tests nothing"
    t, recovered, treated = Z.timing(E1, BASE1)
    assert recovered == 1 and treated == int(BASE1["treated"].sum()) and int(t["people"].sum()) == len(BASE1)
    lab = t.set_index("first_start_nearest_index")["people"]
    assert lab["Only more than 90 days before index (remote)"] == 2            # persons 2 and 9


@test
def window_edges():
    """Days -1 and +3 count, +4 does not; days -90 to -2 exclude as current users; day -91 is remote."""
    assert (ty(4), ty(5), ty(6), ty(9)) == (1, 1, 0, 0)
    assert not {7, 8, 12} & set(BASE1.index)
    f = Z.build(E1, site_capture=False, exclude_recent=False)[0]
    assert ty(12, f) == 1 and ty(7, f) == 0
    assert ty(6, Z.build(E1, site_capture=False, window=(-1, 7))[0]) == 1
    assert ty(4, Z.build(E1, site_capture=False, window=(0, 3))[0]) == 0


@test
def index_is_the_first_episode():
    """Postherpetic code first: out. Two acute codes: the first is the index, and its own window decides treatment."""
    assert 10 not in BASE1.index and 30 not in BASE1.index
    assert BASE1.loc[11, "index_date"] == S.T0 - pd.Timedelta(days=300) and ty(11) == 0
    alt = Z.build(E1, site_capture=False, index_rule="clean365")[0]
    assert 29 not in BASE1.index and alt.loc[29, "index_date"] == S.T0 + pd.Timedelta(days=100) and ty(29, alt) == 1


@test
def only_systemic_dated_starts_count():
    """Cream, cold-sore tablet, eye route and medication list do not count; injection and unspecified EHR record do."""
    assert [ty(k) for k in (13, 14, 15, 16, 17, 18)] == [0, 0, 0, 0, 1, 1]
    assert ty(16, Z.build(E1, site_capture=False, types="all")[0]) == 1
    strict = Z.build(E1, site_capture=False, types="order_only")[0]
    assert ty(17, strict) == 0 and ty(1, strict) == 1


@test
def unknown_antiviral_form_not_assumed_systemic():
    """An undetermined product/route is untreated and fails the formulation quality gate."""
    w = S.World()
    w.case(1, av=[(0, "valacyclovir 1000 MG Oral Tablet", "EHR prescription", "No matching concept")])
    w = w.freeze()
    w.t["concept"].loc[w.t["concept"]["concept_name"].eq("valacyclovir 1000 MG Oral Tablet"), "concept_name"] = "valacyclovir clinical drug"
    E, qc, _ = prepared(w)
    f, _, sites = Z.build(E, site_capture=False)
    assert E["av"]["av_form"].eq("unknown").all() and f.loc[1, "treated"] == 0
    gates, _ = Z.gates(E, qc, f, sites)
    assert gates.loc[gates["gate"].str.contains("unknown formulation"), "pass"].tolist() == ["NO"]


@test
def eligibility():
    """Look-back, prior visit, later contact, death, problem list, age, cutoff and source rules."""
    assert not {19, 20, 21, 23, 24, 26, 27, 28, 35} & set(BASE1.index), sorted(BASE1.index)
    assert {22, 25} <= set(BASE1.index), "a person who died inside the window stays; 18 on the day is adult"
    assert 21 in Z.build(E1, site_capture=False, need_post=False)[0].index
    assert 23 in Z.build(E1, site_capture=False, drop_problem_list=False)[0].index
    assert QC1["unlisted"] == (1, 35) and QC1["ehr_src"] == (34, 35)


@test
def recent_lists_unlisted_history_and_postdeath_records():
    """Historical list dates cannot exclude; earlier unlisted acute-family codes cannot create incident cases;
    post-death antiviral starts and PHN records cannot count."""
    w = S.World()
    w.case(1, av=[(-30, "valacyclovir 1000 MG Oral Tablet", "EHR medication list"), 0])
    w.case(2, zoster=[(-100, ("ICD10CM", "B02.99")), 0], av=[0])
    w.case(3, av=[3], visits=(-800, -30, 0))
    w.rows["death"].append((3, S.T0 + pd.Timedelta(days=1)))
    w.case(4, zoster=[0, (100, ("ICD10CM", "B02.29"))], visits=(-800, -30, 0, 200, 500))
    w.rows["death"].append((4, S.T0 + pd.Timedelta(days=99)))
    E, _, _ = prepared(w.freeze())
    f = Z.build(E, site_capture=False)[0]
    assert f.loc[1, "treated"] == 1 and 2 not in f.index and f.loc[3, "treated"] == 0
    a, o = Z.phn_sets(E, f)
    assert not a.loc[4, "phn"] and 4 not in o.index


@test
def covariates_and_groups():
    """Covariates look back only; the index day's worst complication is kept; Hispanic is read before race."""
    b = BASE1
    assert b.loc[31, "immuno"] == 1 and b.loc[31, "hsv_prior"] == 1 and b.loc[31, "group"] == K.BLACK
    assert b.loc[32, "immuno"] == 0 and b.loc[33, "compl"] == "Eye" and b.loc[34, "group"] == K.HISP
    g, um = Z.race_group(pd.Series(["Black", "White", "American Indian or Alaska Native", None]),
                         pd.Series(["Not Hispanic or Latino"] * 2 + ["Not Hispanic or Latino", None]))
    assert um.tolist() == [True, False, False, False] and g.tolist()[1:] == [K.WHITE, K.OTHER, K.NOTREP]


# ================================================================================================ estimators
GROUP = "estimators"


@test
def standardisation_matches_a_hand_calculation():
    """With no covariates the estimate is the plain difference and its error the textbook one."""
    r = np.random.default_rng(3)
    f = pd.DataFrame({"group": r.choice([K.WHITE, K.BLACK, K.HISP], 3000, p=[.5, .25, .25])})
    f["treated"], f["site"] = (r.random(3000) < .4).astype(int), np.arange(3000)
    out = Z.analyse(f, "0 crude", K.CONTRASTS)[0][K.BLACK]
    a, b = (f.loc[f["group"].eq(g), "treated"] for g in (K.BLACK, K.WHITE))
    assert abs(out["RD"] - (a.mean() - b.mean())) < 1e-8
    assert abs(out["se"] - np.sqrt(a.var(ddof=0) / len(a) + b.var(ddof=0) / len(b))) < 1e-4
    assert np.allclose(Z.adjust([.01, .04, np.nan], "holm")[:2], [.02, .04]) and np.allclose(Z.adjust([.01, .04], "bh"), [.02, .04])


@test
def intervals_cover_with_correlated_sites():
    """400 invented studies with 40 unequal sites: 95% intervals cover the truth near 95% of the time, and the test
    rejects a true null near 5%."""
    r = np.random.default_rng(11)
    hit, rej = 0, 0
    for _ in range(400):
        n = 1500
        site = r.choice(40, n, p=(w := r.dirichlet(np.full(40, 4.0))))
        grp = np.where(r.random(n) < .3 + .2 * (site % 2), K.BLACK, K.WHITE)
        age = r.normal(58, 14, n)
        e = -.1 + .02 * (age - 58) + r.normal(0, .35, 40)[site]
        f = pd.DataFrame({"group": grp, "site": site, "age": age, "year": r.uniform(2010, 2024, n), "sex": r.choice(["Female", "Male"], n)})
        f["treated"] = (r.random(n) < 1 / (1 + np.exp(-e))).astype(int)
        o = Z.analyse(f, "1 age, sex, calendar year", [K.BLACK])[0][K.BLACK]
        hit += o["lo"] <= 0 <= o["hi"]
        rej += o["p"] < .05
    assert .915 <= hit / 400 <= .98 and rej / 400 <= .085, (hit / 400, rej / 400)


@test
def unstable_fits_are_not_reported():
    """Separation, thin groups and too few events give a stated reason, never a number."""
    r = np.random.default_rng(5)
    f = pd.DataFrame({"group": r.choice([K.WHITE, K.BLACK], 2000), "site": r.integers(0, 40, 2000), "age": 50.0, "year": 2016.0})
    X = pd.DataFrame({"const": 1.0, "x": r.normal(size=2000)})
    f["treated"] = (X["x"] > 0).astype(int)
    assert Z.fit(f, X)[1].startswith("not_estimable")
    f["treated"] = (r.random(2000) < .3).astype(int)
    f.loc[f["group"].eq(K.BLACK), "treated"] = 0
    f.loc[f.index[f["group"].eq(K.BLACK)][:12], "treated"] = 1
    o = Z.analyse(f, "0 crude", [K.BLACK])[0][K.BLACK]
    assert o == {"status": "not_feasible:too_few_people"}


# ================================================================================================ the whole run
GROUP = "run"
W = TRUTH = RES = OUTTXT = REL = TAB = None


def main_world(analyse=True):
    global W, TRUTH, RES, OUTTXT, REL, TAB
    W, TRUTH = S.population()
    if analyse:
        RES, OUTTXT, REL = run(W, "main")
        TAB = blocks(REL)


@test
def full_run_finds_the_planted_difference():
    """The runner, start to finish: the planted gap for one group is recovered and the planted zero for the other."""
    assert RES["outcome"] == "complete", OUTTXT[-3000:]
    t = TAB["12"].set_index("contrast")
    E, _, _ = prepared(W)
    f = Z.build(E)[0]
    for g, b in ((K.BLACK, TRUTH["black"]), (K.HISP, TRUTH["hisp"])):
        r, true = t.loc[f"{g} vs {K.WHITE}"], 100 * S.true_rd(TRUTH, f.index, b)
        assert r["status"] == "estimated" and float(r["ci_low"]) <= true <= float(r["ci_high"]), (g, true, r.to_dict())
        assert abs(float(r["ratio"]) - float(r["ratio_poisson_check"])) < .06
        print(f"     {g}: planted {true:.1f} points, estimated {r['difference_points']} ({r['ci_low']} to {r['ci_high']})")
    assert float(t.loc[f"{K.BLACK} vs {K.WHITE}", "p_holm"]) < .05
    assert set(TAB) == {str(k) for k in range(1, 21)}, sorted(TAB, key=int)
    assert set(TAB["14"]["status"]) == {"estimated"}, TAB["14"].loc[TAB["14"]["status"].ne("estimated")].to_string()
    for k in ("12", "13", "15", "16"):
        assert set(TAB[k]["status"]) == {"estimated"}, (k, TAB[k].to_string())
    assert len(TAB["14"]) == 2 * len(K.SENS) and set(TAB["7"]["pass"]) == {"yes"}
    cal = TAB["17"].loc[lambda d: d["observed_pct"].ne("")]
    assert (cal["observed_pct"].astype(float) - cal["predicted_pct"].astype(float)).abs().max() < 10


@test
def old_rule_is_measurably_wrong():
    """The run itself reports how many treated people the earlier rule missed, and that share is not trivial here."""
    row = TAB["20"].loc[TAB["20"]["metric"].str.contains("earlier first-ever rule")].iloc[0]
    assert 5 < float(row["pct"]) < 20, row.to_dict()


GROUP = "scenarios"


@test
def silent_sites_do_not_make_a_disparity():
    """No true difference, but one group is seen mostly at a site that sends no drug records. The primary analysis is
    unmoved; the version that keeps such sites shows a large false gap, which is why both are printed."""
    w, _ = S.population(seed=4, n=5000, b_black=0.0, black_at_silent_site=True)
    res, out, rel = run(w, "silent")
    assert res["outcome"] == "complete", out[-2500:]
    t = blocks(rel)
    p = t["12"].iloc[0]
    assert float(p["ci_low"]) <= 0 <= float(p["ci_high"]), p.to_dict()
    s = t["14"].loc[t["14"]["analysis"].eq("all sites, whatever their drug capture")].iloc[0]
    assert float(s["difference_points"]) < -10 < float(p["difference_points"]) - 5, s.to_dict()


GROUP = "run"


@test
def full_release_passes_when_the_ledger_holds_close_pairs():
    """The finished run is released again with a ledger of earlier counts 8 to 32 apart: it passes and prints none of them."""
    shutil.copytree(TMP / "main", TMP / "close_pairs")
    prior = [900000, 900012, 900032, 900040, 901000]
    ledger = TMP / "close_pairs_INTERNAL.json"
    ledger.write_text(json.dumps(reviewed_ledger(prior)))
    res, out = cell(W, "close_pairs", MODE="release", PRIOR_RELEASE_LEDGER=str(ledger))
    text = Path(res["file"]).read_text()
    assert "RELEASE CHECK: PASS" in out and blocks(text).keys() == TAB.keys()
    assert not any(str(p) in text or str(p) in out for p in prior), "a ledger value was printed"


@test
def one_run_only_and_a_stated_rerun_repeats_it():
    """A second run is refused. With a stated reason it uses the cache, asks only the three catalogue queries, and gives
    the same tables; the reason is printed in table 1."""
    W.calls.clear()
    res, out = cell(W, "main")
    assert res is None and "already been run once" in out and not W.calls
    _, _, again = run(W, "main", RERUN_REASON="test of repeatability")
    assert W.calls == ["source codes", "drug ingredients", "columns"], W.calls
    assert "reason recorded internally" in again and "test of repeatability" not in again
    assert again.split("=== 2 |")[1] == REL.split("=== 2 |")[1]


@test
def protocol_must_be_approved_and_unchanged():
    """No approval typed in, or any frozen file edited: nothing is queried."""
    W.calls.clear()
    res, out = cell(W, "x0", PROTOCOL_APPROVED="")
    assert res is None and "read PROTOCOL.md" in out
    copy_of = TMP / "repo"
    shutil.copytree(CODE.parent, copy_of / "topics" / "10-zoster-phn")
    shutil.copy(REPO / "aou_core.py", copy_of)
    p = copy_of / "topics" / "10-zoster-phn" / "PROTOCOL.md"
    p.write_text(p.read_text() + "one more word")
    r = subprocess.run([sys.executable, str(copy_of / "topics" / "10-zoster-phn" / "code" / "lock.py")], capture_output=True, text=True)
    assert r.returncode == 1 and "PROTOCOL.md" in r.stdout
    import lock
    keep = lock.REPO
    src = (CODE / "RUN_Z10.py").read_text().replace("bad = L.changed()", f"L.REPO = Path({str(copy_of)!r}); bad = L.changed()")
    res, out = cell(W, "x0", source=src)
    lock.REPO = keep
    assert res is None and "differ from the frozen protocol" in out and not W.calls


# ================================================================================================ gates
def broken(fix):
    w = copy.copy(W)
    w.t, w.src, w.calls = {k: v.copy() for k, v in W.t.items()}, list(W.src), []
    fix(w)
    return w


def rename(w, old, new):
    c = w.t["concept"]
    assert c["concept_name"].eq(old).any()
    c.loc[c["concept_name"].eq(old), "concept_name"] = new


def drop_other_drugs(w):
    d = w.t["drug_exposure"]
    w.t["drug_exposure"] = d.loc[d["drug_concept_id"].ne(w.ids["metformin hydrochloride 500 MG Oral Tablet"])]


def few_black(w):
    p = w.t["person"]
    i = p.index[p["race_concept_id"].eq(w.ids["Black or African American"])][60:]
    p.loc[i, "race_concept_id"] = w.ids["White"]


def scatter(w):
    d = w.t["drug_exposure"]
    m = d["drug_concept_id"].eq(w.ids["valacyclovir 1000 MG Oral Tablet"])
    d.loc[m, "drug_exposure_start_date"] += pd.to_timedelta(np.random.default_rng(1).integers(-90, 90, m.sum()), unit="D")


def bad_dates(w):
    c = w.t["condition_occurrence"]
    c.loc[c.index[::20], "condition_start_date"] = pd.Timestamp("1900-01-01")


def broken_inputs():
    return [
        ("name of B02.9", lambda w: rename(w, "Zoster without complications", "Cholera"), "zoster codes missing"),
        ("anchor code", lambda w: rename(w, "End stage renal disease", "Fracture"), "name check"),
        ("ingredient", lambda w: w.t.update(concept=w.t["concept"].loc[w.t["concept"]["concept_name"].ne("famciclovir")]), "ingredients not found"),
        ("site column", lambda w: w.src.remove(("condition_occurrence_ext", "src_id")), "no src_id"),
        ("race columns", lambda w: w.src.remove(("person", "race_concept_id")), "race_concept_id"),
        ("race name", lambda w: rename(w, "Black or African American", "Black"), "race or ethnicity name"),
        ("record type", lambda w: rename(w, "EHR prescription", "Zzz"), "unknown record type"),
        ("site pattern", lambda w: w.t.update(condition_occurrence_ext=w.t["condition_occurrence_ext"].assign(src_id="somewhere")), "EHR site"),
        ("no drug capture", drop_other_drugs, "sites that record drugs"),
        ("small group", few_black, f"{K.BLACK}: enough people"),
        ("index dates not when care happened", scatter, "starts per day"),
        ("dates", bad_dates, "impossible date"),
    ]


def stops(half):
    for i, (what, fix, want) in list(enumerate(broken_inputs()))[half::2]:
        res, out, rel = run(broken(fix), f"broken{i}")
        assert res["outcome"].startswith("STOPPED") and want in res["outcome"], (what, res["outcome"], out[-1500:])
        assert not set(blocks(rel)) - {str(k) for k in range(8)}, (what, "tables after a failed gate")
        assert not (TMP / f"broken{i}" / "THE_RUN_INTERNAL.json").exists(), (what, "a stop must not use up the one run")


GROUP = "gates1"


@test
def gates_stop_the_run_first_half():
    """Six of twelve broken inputs, each through the real runner: the right reason, and no table past the gates."""
    stops(0)


@test
def cost_and_cdr_are_checked_first():
    """Wrong CDR: no query at all. Over the cost cap, or MODE plan: the catalogue only."""
    w = broken(lambda w: None)
    assert cell(w, "x1", CDR="wb-silky-artichoke-2408.C2024Q3R9")[0] is None and not w.calls
    small = ["source codes", "drug ingredients", "columns"]
    res, _ = cell(w, "x2", gib=100)
    assert "MAX_TOTAL_GIB" in res["outcome"] and w.calls == small
    w.calls.clear()
    res, out = cell(w, "x3", MODE="plan", PROTOCOL_APPROVED="")
    assert res["outcome"] == "plan only" and w.calls == small and "USD" in out and "PLAN: PASS" in out
    assert cell(w, "x3", MODE="release")[0] is None


GROUP = "gates2"


@test
def gates_stop_the_run_second_half():
    """The other six of the twelve broken inputs."""
    stops(1)


GROUP = "scenarios"


@test
def a_failing_part_is_reported():
    """One analysis that crashes is named in the outcome line; the others still run (register M25)."""
    src = (CODE / "RUN_Z10.py").read_text()
    bad = src.replace("lambda: t_negative(f)", "lambda: 1 / 0")
    assert bad != src
    res, _ = cell(W, "part", source=bad)
    rel = Path(cell(W, "part", MODE="release")[0]["file"]).read_text()
    assert "INCOMPLETE" in res["outcome"] and "16 record-keeping check" in rel.split("=== 1 |")[0] and "12" in blocks(rel)


# ================================================================================================ disclosure
GROUP = "run"


@test
def analysis_prints_no_counts_and_keeps_exact_tables_internal():
    """The analysis cell shows no table. Exact tables sit in internal_unmasked/ under names .gitignore blocks."""
    import fnmatch
    assert "treated_pct" not in OUTTXT and "difference_points" not in OUTTXT and K.HISP not in OUTTXT
    files = list((RES["run"] / "internal_unmasked").iterdir())
    ignore = (REPO / ".gitignore").read_text().split()
    assert files and all(any(fnmatch.fnmatch(p.name, g) for g in ignore) for p in files)
    exact = pd.read_csv(RES["run"] / "internal_unmasked" / "Z10_10_INTERNAL.csv")
    assert exact[K.GROUPS].apply(lambda c: c.between(1, 20)).any(axis=None), "the internal table must be exact, or the mask is not being tested"


@test
def nothing_small_or_derivable_leaves():
    """Released counts are 0, <=20 or multiples of 20 from 40; no identifier, no date; a hidden cell has a hidden partner."""
    assert "<=20" in REL and not re.search(r"\b70\d{5}\b", REL) and not re.search(r"\b(19|20)\d\d-\d\d-\d\d\b", REL)
    assert not re.search(r"INTERNAL|/tmp|Traceback", REL)
    bqcheck.assert_masked(str(RES["run"] / "tables"))
    t = TAB["10"]
    for _, g in t.groupby("characteristic"):
        for c in ["All"] + K.GROUPS:
            v = [x for x in g[c] if x != "0"]
            assert sum(x in ("<=20", "hidden") for x in v) != 1 or len(v) == 1, (g["characteristic"].iloc[0], c, v)
            assert not any(p for p, x in zip(g[f"pct {c}"], g[c]) if x in ("<=20", "hidden")), "a percentage gives a hidden count away"
    exact = pd.read_csv(RES["run"] / "internal_unmasked" / "Z10_10_INTERNAL.csv")
    for c in ["All"] + K.GROUPS:
        assert exact[c][t[c].eq("<=20").values].between(1, 20).all() and exact[c][t[c].eq("hidden").values].gt(20).all()
    old, Z.PRIOR_PUBLIC = Z.PRIOR_PUBLIC, tuple(SYNTHETIC_PRIOR)
    try:
        assert [Z.up20(v) for v in (0, 1, 20, 21, 40, 41, np.nan, "<=20", 900001, 920001)] == [
            0, "<=20", "<=20", 40, 40, 60, "", "<=20", "withheld", "withheld"]
    finally:
        Z.PRIOR_PUBLIC = old
    assert [Z.share(k, 1000) for k in (0, 5, 985, 500)] == ["0.0%", "20 or fewer", "all but 20 or fewer", "50.0%"]
    assert "Alaska" not in "".join(TAB["10"].columns) + "".join(TAB["11"]["group"])


GROUP = "release"


@test
def release_refuses_missing_or_incomplete_prior_ledger():
    """Unknown, incomplete or invalid earlier egress prevents all numeric release."""
    root = TMP / "no_ledger"
    for bad in (None, {}, {"reviewed": False, "complete": True, "counts": SYNTHETIC_PRIOR},
                {"reviewed": True, "complete": False, "counts": SYNTHETIC_PRIOR},
                {"reviewed": True, "complete": True, "counts": []},
                {"reviewed": True, "complete": True, "counts": [900000]},
                {"reviewed": True, "complete": True, "counts": [900000, "920000"]}):
        try:
            Z.release(root, "abc", prior_release_ledger=bad)
            raise AssertionError("unknown or incomplete prior egress was accepted")
        except RuntimeError as e:
            assert "RELEASE REFUSED" in str(e)
            assert not (root / "RELEASE_FOR_REVIEW").exists()


@test
def release_refuses_every_planted_leak():
    """Eleven spoiled packages, table by table, across tables and in the text: each is refused and writes no file."""
    root = TMP / "leak"
    base = pd.DataFrame({"g": ["a", "b", "c"], "people": [510, 300, 7]})

    def attempt(mask=None, after=None, words=None, prior=None):
        shutil.rmtree(root, ignore_errors=True)
        C.CFG.update(run_dir=str(root)); C.STATE.update(run=None)
        keep = Z._masked, Z.prose, Z.PRIOR_PUBLIC
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                Z.tab("1", "t", base, counts=["people"], group_cols=[])
                Z.freeze(root, "complete", "abc")
                if after:
                    after(root / Z.INTERNAL)
                if mask:
                    Z._masked = lambda sp, d: (lambda m: (mask(m[0].copy()), m[1]))(keep[0](sp, d))
                if words:
                    Z.prose = lambda T, o: "Outcome.\n" + words
                Z.PRIOR_PUBLIC = prior or keep[2]
                try:
                    return pd.read_csv(Z.release(root, "abc", prior_release_ledger=reviewed_ledger(prior)).parents[1] / "tables" / "Z10_1.csv")["people"].astype(str).tolist()
                except RuntimeError as e:
                    assert "RELEASE REFUSED" in str(e) and not (root / "RELEASE_FOR_REVIEW").exists()
                    return "refused"
        finally:
            Z._masked, Z.prose, Z.PRIOR_PUBLIC = keep
            C.CFG.update(run_dir=None)

    def put(col, v):
        def go(d):
            d[col] = d[col].astype(object) if col in d else pd.Series([""] * len(d), dtype=object)
            d.loc[0, col] = v
            return d
        return go
    assert attempt() == ["520", "hidden", "<=20"], "the clean package must pass, with the partner cell hidden"
    for v in (7, 510, 20, 540):
        assert attempt(mask=put("people", v)) == "refused", v
    assert attempt(mask=lambda d: d.assign(people=["520", "300", "7"])) == "refused"
    assert attempt(mask=put("g", "2019-06-01")) == "refused" and attempt(mask=put("g", "/home/x")) == "refused"
    assert attempt(mask=lambda d: d.rename(columns={"g": "person_id"})) == "refused"
    assert attempt(mask=put("treated", 5)) == "refused", "an undeclared count column"
    assert attempt(words="In all, 13 people were treated.") == "refused"
    assert attempt(after=lambda d: (d / "Z10_1_INTERNAL.json").write_text((d / "Z10_1_INTERNAL.json").read_text().replace("510", "511"))) == "refused"
    # A total already public can unmask a new one: 520 shown against 500 means a difference of 1 to 20.
    f = pd.DataFrame({"people": [520]}), ["people"]
    old, Z.PRIOR_PUBLIC = Z.PRIOR_PUBLIC, (500,)
    bad = Z.check_tables({"1": f}, {"1": pd.DataFrame({"people": [510]})})
    Z.PRIOR_PUBLIC = old
    assert bad == ["across tables: two counts can be subtracted to give a group of 1 to 20"], bad


@test
def earlier_counts_are_compared_with_new_ones_only():
    """Two earlier counts 1 to 20 apart do not block a release; a new count 1 to 20 from an earlier or new one still does."""
    def bad(prior, new):
        old, Z.PRIOR_PUBLIC = Z.PRIOR_PUBLIC, Z._prior_counts(reviewed_ledger(prior))
        try:
            d = pd.DataFrame({"people": [n if n % 20 == 0 else n + 20 - n % 20 for n in new]})
            return Z.check_tables({"1": (d, ["people"])}, {"1": pd.DataFrame({"people": new})})
        finally:
            Z.PRIOR_PUBLIC = old
    leak = ["across tables: two counts can be subtracted to give a group of 1 to 20"]
    for prior in ([900000, 900012], [900000, 900020], [900000, 900001, 900019, 900040]):
        assert bad(prior, [5000]) == [], prior
    for prior in ([500, 900000], [500, 512, 900000]):                      # 510 people, shown as 520, against 500
        assert bad(prior, [510]) == leak, prior
    assert Z.up20(5000) == 5000
    old, Z.PRIOR_PUBLIC = Z.PRIOR_PUBLIC, (4950, 4962)
    try:
        assert Z.up20(5000) == "withheld", "withholding near an earlier count must not change"
    finally:
        Z.PRIOR_PUBLIC = old


@test
def release_refuses_dependent_estimate_and_hidden_denominator():
    """A masked count must not keep a dependent estimate; Table 1 must also mask percentages over a hidden header."""
    spec = {"tid": "4", "kind": "table", "counts": ["people"], "partitions": [], "group_cols": None,
            "deps": {"pct": ["people"]}}
    exact = pd.DataFrame({"people": [7], "pct": [14.0]})
    d, c = Z._masked(spec, exact)
    assert d.loc[0, "pct"] == ""
    d.loc[0, "pct"] = 14.0
    assert any("dependent estimate" in x for x in Z.check_tables({"4": (d, c)}, {"4": exact}, [spec]))
    spec = {"tid": "10", "kind": "table", "counts": ["All"], "partitions": [], "group_cols": None,
            "deps": {"pct All": ["All"]}}
    # Use an intentionally withheld prior-overlap denominator and a visible numerator such that the
    # original dependent percentage would survive the ordinary same-row dependency mask.
    old, Z.PRIOR_PUBLIC = Z.PRIOR_PUBLIC, (500,)
    try:
        exact = pd.DataFrame({"characteristic": ["People", "Example"], "All": [500, 200],
                              "pct All": [100.0, 40.0]})
        d, c = Z._masked(spec, exact)
        assert list(d["pct All"]) == ["", ""], d.to_dict()
        d["pct All"] = ["", 40.0]                 # a whole column: pandas 3 refuses a number inside a text column
        assert any("hidden denominator" in x for x in Z.check_tables({"10": (d, c)}, {"10": exact}, [spec]))
    finally:
        Z.PRIOR_PUBLIC = old


GROUP = "definitions"


@test
def phn_follow_up_is_defined():
    """Day 89 and day 366 codes do not count, days 90 and 365 do; dead, unseen or short records leave the observable set."""
    w = S.World()
    long, phn = (-800, -30, 0, 200, 500), ("ICD10CM", "B02.29")
    for pid, k in ((1, 89), (2, 90), (3, 365), (4, 366)):
        w.case(pid, zoster=[0, (k, phn)], visits=long)
    w.case(5, visits=(-800, -30, 0, 30, 500))                       # never seen in days 90 to 365
    w.case(6, visits=(-800, -30, 0, 200))                           # record ends before day 365
    w.case(7, visits=long); w.rows["death"].append((7, S.T0 + pd.Timedelta(days=300)))
    w.case(8, visits=long, t0=pd.Timestamp("2024-03-01"))           # under 365 days before the cutoff
    E, _, _ = prepared(w.freeze())
    f = Z.build(E, site_capture=False)[0]
    assert 8 in f.index
    a, o = Z.phn_sets(E, f)
    assert sorted(a.index) == [1, 2, 3, 4, 5, 6, 7] and sorted(o.index) == [1, 2, 3, 4]
    assert a["phn"].astype(int).reindex([1, 2, 3, 4]).tolist() == [0, 1, 1, 0]


GROUP = "run"


@test
def figures_and_text_come_from_masked_tables():
    """The release holds three figures and a text whose numbers all stand in the masked tables; the figure script reads
    ALL_TABLES.txt alone and refuses a file without a passed check."""
    import make_figures as M
    rel = sorted((RES["run"] / "RELEASE_FOR_REVIEW").iterdir())
    assert [p.name for p in rel] == ["ALL_TABLES.txt", "figure1_flow.png", "figure2_timing.png", "figure3_forest.png"]
    assert all(p.stat().st_size > 5000 for p in rel)
    assert "adjusted difference" in REL.split("=== 1 |")[0]
    (TMP / "raw.txt").write_text(REL.replace("RELEASE CHECK: PASS", "x"))
    try:
        M.main(str(TMP / "raw.txt"), str(TMP / "fig"))
    except SystemExit:
        return
    raise AssertionError("a file without a passed release check was drawn")


def run_group(name):
    if name in ("run", "scenarios", "gates1", "gates2"):
        main_world(analyse=name == "run")
    for fn in TESTS[name]:
        fn()
        print(f"ok   {fn.__name__}: {' '.join(fn.__doc__.split())}", flush=True)


def run_all():
    env = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1"}
    names, live, bad = list(TESTS), [], []
    while names or live:
        while names and len(live) < max(1, min(4, os.cpu_count() or 1)):
            n = names.pop()
            log = open(TMP / f"{n}.log", "w+")
            live.append((n, log, subprocess.Popen([sys.executable, __file__, n], stdout=log, stderr=subprocess.STDOUT, env=env)))
        n, log, p = live.pop(0)
        code = p.wait()
        log.seek(0)
        print(f"-- {n}\n{log.read()}", end="", flush=True)
        bad += [n] if code else []
    print(f"\n{sum(map(len, TESTS.values()))} tests in {len(TESTS)} groups: " + ("all passed" if not bad else f"FAILED in {bad}"))
    return bool(bad)


if __name__ == "__main__":
    try:
        code = run_group(sys.argv[1]) if len(sys.argv) > 1 else run_all()
    finally:
        shutil.rmtree(TMP, ignore_errors=True)
    sys.exit(code or 0)
