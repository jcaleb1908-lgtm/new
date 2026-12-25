"""Offline test of V20 (mtDNA and diabetic microvascular disease). Synthetic people; nothing here has touched the CDR.
The "full" release copies the file names, columns and v7-beside-v9 layout the first real run reported (2026-12-25); the
others are invented shapes.

Usage: python topics/20-mtdna-microvascular/code/test_synthetic.py
"""
import contextlib
import io
import os
import sys
import tempfile

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path[:0] = [ROOT, os.path.join(ROOT, "tests")]
import aou_core as C  # noqa: E402
import bqcheck  # noqa: E402
import fake_wb  # noqa: E402
import mito as M  # noqa: E402
import pmcore as P  # noqa: E402

TMP = tempfile.mkdtemp(prefix="t20_")
AUX = ("controlled-data", "v9", "wgs", "short_read", "snpindel", "aux")
rng = np.random.default_rng(20)
N = 60_000
pid = np.arange(3_000_001, 3_000_001 + N)
anc = rng.choice(["eur", "afr", "eas", "sas"], N, p=[0.60, 0.355, 0.02, 0.025])
POOL = {"eur": ["H1a", "H3b", "HV0a", "U3a", "U5b", "K1a", "J1c", "T2b", "V7", "X2b"], "afr": ["L0a", "L1b", "L2a1", "L3e"],
        "eas": ["N9a1", "D4", "M7b"], "sas": ["M5a", "M3a", "M2a", "R5a"]}
METHOD = np.where(np.arange(N) % 3 == 0, "Autogen", "Chemogen")
hap = np.array([rng.choice(POOL[a]) for a in anc], dtype=object)
RATE = {"dm_renal": 0.30, "dm_neuro": 0.30, "dm_retina": 0.15, "ckd": 0.35, "esrd": 0.05, "dm_t1": 0.08}
CODE = {"dm": "E11.9", "dm_t1": "E10.9", "dm_renal": "E11.22", "dm_neuro": "E11.42", "dm_retina": "E11.319",
        "ckd": "N18.3", "esrd": "N18.6"}


def bq(dm_share, log):
    dm = rng.random(N) < dm_share
    once = dm & (rng.random(N) < 0.10)                 # a diabetes code on one date only: not in the study

    def run(sql, params, label):
        log.append(label)
        if label == "person":
            return pd.DataFrame({"person_id": pid, "birth_datetime": pd.Timestamp("1955-05-05"), "gender": "Female",
                                 "race_omop": "White", "ethnicity_omop": "Not Hispanic or Latino"})
        if label == "primary death record":
            return pd.DataFrame({"person_id": pid[:50], "death_date": pd.Timestamp("2023-01-01")})
        if label == "primary consent date":
            return pd.DataFrame({"person_id": pid, "primary_consent_date": pd.Timestamp("2019-01-01")})
        if label == "diagnosis source concepts":
            return pd.DataFrame({"concept_id": range(1, len(CODE) + 1), "concept_code": list(CODE.values()),
                                 "concept_name": [f"invented {k}" for k in CODE]})
        if label == "diagnosis dates":
            a = pd.Timestamp("2018-01-01")
            out = [pd.DataFrame({"person_id": pid[dm], "set_key": "dm", "first_date": a,
                                 "last_date": np.where(once[dm], a, a + pd.Timedelta(days=300)), "n_records": 2})]
            u = rng.random(N)
            for k, r in RATE.items():
                s = dm & (rng.random(N) < r)
                # Every sas person with a kidney code has nephropathy, bar a dozen: table 7 must hide nephropathy.
                if k == "dm_renal":
                    s = np.where(anc == "sas", dm & (u < 0.40), s)
                if k in ("ckd", "esrd"):
                    s = np.where(anc == "sas", (k == "ckd") & dm & (u >= 0.40) & (u < 0.44), s)
                out.append(pd.DataFrame({"person_id": pid[s], "set_key": k, "first_date": a,
                                         "last_date": a, "n_records": 1}))
            return pd.concat(out, ignore_index=True)
        raise AssertionError(f"unexpected query: {label}")
    return bqcheck.checked(run)


def side_files(aux, who, labels):
    """The ancestry, relatedness and qc folders of one release."""
    for f in ("ancestry", "relatedness", "qc"):
        os.makedirs(os.path.join(aux, f))
    pd.DataFrame({"research_id": who, "ancestry_pred": labels, "pca_features": "[0.1]"}).to_csv(
        os.path.join(aux, "ancestry", "ancestry_preds.tsv"), sep="\t", index=False)
    pd.DataFrame({"sample_id": who[:3000]}).to_csv(
        os.path.join(aux, "relatedness", "relatedness_flagged_samples.tsv"), sep="\t", index=False)
    pd.DataFrame({"research_id": who, "qc_flag": "none"}).to_csv(
        os.path.join(aux, "qc", "all_samples.tsv"), sep="\t", index=False)
    pd.DataFrame({"research_id": pid, "dna_extraction_method": METHOD}).to_csv(
        os.path.join(aux, "qc", "dna_extraction_method.tsv"), sep="\t", index=False)


def release(name, people=True, ancestry=True, vcf=True, hail=False, id_name="s", gz=True, real=False, covered=N):
    root = os.path.join(TMP, name)
    aux = os.path.join(root, *AUX)
    mt = os.path.join(aux, "mitochondria", "v9")
    os.makedirs(mt)
    os.makedirs(os.path.join(root, *AUX[:-3], "cram"))           # a bulk folder the walk must not enter
    open(os.path.join(mt, "readme.txt"), "w").write("Invented readme.\n535,662 samples\nexample id 3000001\n")
    if hail:
        os.makedirs(os.path.join(mt, "chrM.mt", "entries", "rows"))
    if people:
        cn = (rng.normal(200, 20, N) + 100 * (METHOD == "Autogen")).round(1)
        t = pd.DataFrame({id_name: pid, "major_haplogroup": hap, "mito_cn" if real else "mtdna_copy_number": cn})
        if real:                                                         # the header the real run reported
            t.insert(1, "participant_id", pid)
            t = t.assign(contamination=0.001, contam_high_het="false",
                         numt_fp_risk_tier=np.where(np.arange(N) < 10, "high", "low"))
        t.to_csv(os.path.join(mt, "samples.tsv" + (".bgz" if gz else "")), sep="\t", index=False,
                 compression="gzip" if gz else None)
    if vcf:
        for f in ("chrM.vcf.bgz", "chrM.vcf.bgz.tbi"):
            open(os.path.join(mt, f), "w").close()
    if ancestry:
        side_files(aux, pid[:covered], anc[:covered])
    # An older release sits beside v9 in the real bucket and sorts first. Its labels are wrong here on purpose.
    side_files(os.path.join(root, AUX[0], "v7", *AUX[2:]), pid[: N // 2], "eur")
    return root


def vcf_text(fmt="GT:DP:HL"):
    lv = np.zeros(N)
    lv[3000:3900] = np.r_[np.full(300, 0.03), np.full(300, 0.07), np.full(300, 0.30)]   # past the flagged relatives
    head = ["##fileformat=VCFv4.2", "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
                                              + [str(p) for p in pid])]
    pre = {"GT:DP:HL": "0/1:900:", "GT:DP": "0/1:900"}[fmt]
    cells = [(f"{pre}{x}" if fmt.endswith("HL") else pre) if x else "." for x in lv]
    return head, ["\t".join(["chrM", "3243", ".", "A", "G", ".", "PASS", ".", fmt] + cells)]


def run(name, root, dm_share=0.25, fmt="GT:DP:HL"):
    log = []
    head, recs = vcf_text(fmt)
    M._tabix = lambda vcf, pos: (head[-1].split("\t")[9:], recs)
    out = os.path.join(TMP, f"run_{name}")
    C.CFG.update(project="T20", version="test", run_dir=out, hide_max=20, cdr="testproject.C2025Q4R6",
                 q_override=bq(dm_share, log), wb_override=fake_wb.workspace("rows"), mount_root=root)
    C.CFG.pop("state_dir", None)
    C.STATE.update(run=None, failed=[])
    os.makedirs(out)
    ns = {"RUN_CONTROL": {"max_gib": 1}, "__name__": "__main__"}
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(open(os.path.join(ROOT, "V20_mtdna_counts.py")).read(), "V20", "exec"), ns)
    text = buf.getvalue()
    assert not C.STATE["failed"], f"{name}: {C.STATE['failed']}\n{text[-3000:]}"
    tdir = os.path.join(out, "tables")
    bqcheck.assert_masked(tdir)
    all_tables = open(os.path.join(tdir, "ALL_TABLES.txt")).read()
    assert C.STATE["v20_verdict"] in all_tables, f"{name}: the decision is not in the file that is sent back"
    assert "3000001" not in all_tables, f"{name}: a sample ID left the cell"
    print(f"{name:12s} queries {len(log)}  ->  {C.STATE['v20_verdict']}")
    return C.STATE["v20_verdict"], log, tdir, all_tables, ns


# The definitions first: a complication family must take its own codes and none of its neighbours'.
con = pd.DataFrame({"concept_code": ["E11.22", "E11.42", "E11.319", "E11.36", "E11.39", "E11.37X1", "250.40", "250.50",
                                     "250.60", "357.2", "362.01", "362.10", "E11.9", "E13.21"]})
con = con.assign(concept_id=range(len(con)), concept_name="x")
got = P.assign_dx_keys(con).groupby("set_key")["concept_code"].apply(set)
assert got["dm_renal"] == {"E11.22", "250.40", "E13.21"}, got["dm_renal"]
assert got["dm_neuro"] == {"E11.42", "250.60", "357.2"}, got["dm_neuro"]
assert got["dm_retina"] == {"E11.319", "E11.37X1", "362.01"}, got["dm_retina"]
for h, want in (("H1a", "H"), ("HV0a", "HV"), ("L2a1", "L2"), ("L3e", "L3"), ("U5b", "U"), ("N9a1", "N"), ("", "unassigned"),
                (np.nan, "unassigned"), ("NA", "unassigned"), ("H", "H")):
    assert M.major(h) == want, f"{h} -> {M.major(h)}, not {want}"

v, log, tdir, txt, ns = run("full", release("full", real=True))
assert v.startswith("SIZE OK"), v
assert {p.parts[-6] for p in ns["REL"]["dirs"].values()} == {"v9"}, f"mixed releases: {ns['REL']['dirs']}"
assert abs(ns["REL"]["ancestry_share"] - 1) < 1e-9, "the v7 ancestry file was read for a v9 release"
assert "535,662 samples" in txt and "example id #" in txt, "the readme was not printed, or its ID was not masked"
people = ns["OUT"]["people"]
assert not people["person_id"].isin(pid[:3000]).any(), "flagged relatives were kept"
assert (people["any_kidney"] >= people["nephropathy"]).all()
t8 = pd.read_csv(os.path.join(tdir, "V20_8.csv"), keep_default_na=False)
assert not [c for c in t8.columns if "with" in c or "cases" in c], "the haplogroup table shows an outcome count"
# One cell of table 8 by hand, from the closed form, so a wrong denominator (all ancestries, not one) cannot pass.
g = people[people["ancestry"].eq("eur")]
assert (people.set_index("person_id")["ancestry"] == pd.Series(anc, index=pid).loc[people["person_id"]]).all()
k, n, s = g["major"].eq("H").sum(), len(g), g["nephropathy"].mean()
from scipy.stats import norm  # noqa: E402
zz = norm.ppf(1 - 0.025 / ns["OUT"]["tests"]) + 0.84
want = np.exp(zz * np.sqrt(1 / (n * s * (1 - s) * (k / n) * (1 - k / n))))
row = t8[t8["ancestry"].eq("eur") & t8["haplogroup"].eq("H")].iloc[0]
assert abs(float(row["smallest_OR_nephropathy"]) - want) < 0.006, (row.to_dict(), want)
t9 = pd.read_csv(os.path.join(tdir, "V20_9.csv"), keep_default_na=False).set_index("haplogroup")
assert t9.loc["U3", "could_test_it"] == "yes", t9.loc["U3"].to_dict()
assert int(t9.loc["H3", "diabetes"]) == int(g["hap"].eq("H3b").sum()), "H3 did not count H3 subclades only"
# A detectable odds ratio can be solved for the complication count, so a count table 7 hides must blank it in table 8.
t7 = pd.read_csv(os.path.join(tdir, "V20_7.csv"), keep_default_na=False).set_index("ancestry")
sas = people[people["ancestry"].eq("sas")]
assert 1 <= sas["any_kidney"].sum() - sas["nephropathy"].sum() <= 20 < sas["nephropathy"].sum(), "the case is not set up"
assert t7.loc["sas", "with_nephropathy"] == "<=20", t7
leak = t8[t8["ancestry"].eq("sas") & t8["smallest_OR_nephropathy"].astype(str).ne("")]
assert leak.empty, f"a hidden count can be solved for: {leak}"
t13 = pd.read_csv(os.path.join(tdir, "V20_13.csv"), keep_default_na=False)
tier = t13[t13["field"].str.contains("NUMT")]
assert set(tier["people"].astype(str)) == {"<=20"}, f"ten people in one tier are recoverable: {t13}"
t14 = pd.read_csv(os.path.join(tdir, "V20_14.csv"), keep_default_na=False).set_index("dna_extraction_method")
med = {k: float(v.split(" / ")[1]) for k, v in t14["copy_number_p25_p50_p75"].items()}
assert abs(med["Autogen"] - 300) < 2 and abs(med["Chemogen"] - 200) < 2, med
t10 = pd.read_csv(os.path.join(tdir, "V20_10.csv"), keep_default_na=False)
assert t10["carriers"].astype(str).tolist() == ["900", "600", "300"], t10
everyone = ns["OUT"]["release"]
want = [int(everyone.loc[everyone["person_id"].isin(pid[lo:3900]), "dm"].sum()) for lo in (3000, 3300, 3600)]
assert min(want) > 20 and t10["with_diabetes"].astype(int).tolist() == want, (t10, want)

v, log, *_ = run("plain_ids", release("plain_ids", id_name="research_id", gz=False))
assert v.startswith("SIZE OK"), v
v, *_ = run("part_ancestry", release("part_ancestry", covered=N // 2))
assert v.startswith("INCONCLUSIVE: the ancestry file covers only 50%"), v
v, log, _, txt, _ = run("hail_only", release("hail_only", people=False, vcf=False, hail=True))
assert v.startswith("NOT WITHOUT A CLUSTER") and not log, "a release with only a Hail table must cost nothing"
assert "Hail table" in txt and "entries" not in txt
v, log, *_ = run("no_mount", os.path.join(TMP, "nothing_here"))
assert v.startswith("INCONCLUSIVE") and not log, "an unmounted bucket is not an absence, and must cost nothing"
v, *_ = run("no_ancestry", release("no_ancestry", ancestry=False))
assert v.startswith("INCONCLUSIVE"), v
v, *_ = run("too_few", release("too_few"), dm_share=0.01)
assert v == "ABANDON", v
*_, txt, _ = run("gt_only", release("gt_only"), fmt="GT:DP")
assert "carries no heteroplasmy fraction" in txt, "a genotype without a level was read as a level"
print("TOPIC 20 TEST PASSED (synthetic data only)")

# The replacement study's counting cell (V20B) has its own test file; run here so that this one command covers the topic.
import runpy  # noqa: E402
runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_mtcn.py"), run_name="__main__")
