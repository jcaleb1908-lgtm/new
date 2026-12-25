"""Offline test of V20B (copy number and new diabetic complications). Synthetic people only; nothing here has touched
the CDR. Run by test_synthetic.py, or alone: python topics/20-mtdna-microvascular/code/test_mtcn.py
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

TMP = tempfile.mkdtemp(prefix="t20b_")
rng = np.random.default_rng(202)
N = 40_000
pid = np.arange(3_000_001, 3_000_001 + N)
KIT = np.where(np.arange(N) % 4 == 0, "Autogen", "Chemagen")
BLOOD = pd.Timestamp("2019-06-01")
CODE = {"dm": "E11.9", "dm_t1": "E10.9", "dm_renal": "E11.22", "dm_neuro": "E11.42", "dm_retina": "E11.319"}
# Everyone has diabetes from 2017, except the last tenth, diagnosed after the draw. Days from the draw to the first
# complication code: a quarter each before the draw, inside the lag, a year later, and never.
LATE_DM = np.arange(N) >= 0.9 * N
SLOT = np.arange(N) % 4
DAYS = np.select([SLOT == 0, SLOT == 1, SLOT == 2], [-100, 90, 365], 0)
CBC = np.arange(N) % 5 != 0                                       # one in five has no blood count
FAR = np.arange(N) % 5 == 1                                       # and one in five only an old one


def answer(share):
    keep = rng.random(N) < share

    def run(sql, params, label):
        if label.startswith("where src_id lives for"):
            t = label.split()[-1]
            return pd.DataFrame([{"table_name": f"{t}_ext", "column_name": c} for c in ("src_id", f"{t}_id")] +
                                [{"table_name": t, "column_name": f"{t}_id"}])
        LOG.append(label)
        if label == "person":
            return pd.DataFrame({"person_id": pid, "birth_datetime": pd.Timestamp("1955-05-05"), "gender": "Female",
                                 "race_omop": "White", "ethnicity_omop": "Not Hispanic or Latino"})
        if label == "primary death record":
            return pd.DataFrame({"person_id": pid[:50], "death_date": pd.Timestamp("2024-01-01")})
        if label == "primary consent date":
            return pd.DataFrame({"person_id": pid, "primary_consent_date": pd.Timestamp("2019-05-01")})
        if label == "EHR visits":
            return pd.DataFrame({"person_id": pid, "first_visit": pd.Timestamp("2015-01-01"),
                                 "last_visit": pd.Timestamp("2024-01-01"), "n_visits": 9, "n_visits_ref_year": 2})
        if label == "first specimen date":
            return pd.DataFrame({"person_id": pid, "blood": BLOOD})
        if label == "diagnosis source concepts":
            return pd.DataFrame({"concept_id": range(1, len(CODE) + 1), "concept_code": list(CODE.values()),
                                 "concept_name": [f"invented {k}" for k in CODE]})
        if label == "diagnosis dates":
            a = pd.Series(np.where(LATE_DM, np.datetime64("2020-01-01"), np.datetime64("2017-01-01")))
            out = [pd.DataFrame({"person_id": pid, "set_key": "dm", "first_date": a,
                                 "last_date": a + pd.Timedelta(days=900), "n_records": 5})]
            hit = (SLOT < 3) & keep
            for k in ("dm_neuro", "dm_retina", "dm_renal"):
                f = BLOOD + pd.to_timedelta(DAYS[hit], "D")
                out.append(pd.DataFrame({"person_id": pid[hit], "set_key": k, "first_date": f, "last_date": f,
                                         "n_records": 1}))
            return pd.concat(out, ignore_index=True)
        if label.endswith(" concepts"):
            k = label.split()[0]
            return pd.DataFrame({"concept_id": [7], "concept_code": P.LABS[k]["loinc"][0], "concept_name": {
                "platelet": "Platelets [#/volume] in Blood", "wbc": "Leukocytes [#/volume] in Blood"}[k]})
        if label.endswith(" values"):
            when = np.where(FAR, np.datetime64("2016-01-01"), np.datetime64("2019-05-20"))
            return pd.DataFrame({"person_id": pid[CBC], "d": when[CBC], "v": 7.0})
        raise AssertionError(f"unexpected query: {label}")
    return bqcheck.checked(run)


def release(name, kit="named", date=True):
    aux = os.path.join(TMP, name, "data", "v9", "wgs", "short_read", "snpindel", "aux")
    for f in ("mitochondria", "qc", "relatedness"):
        os.makedirs(os.path.join(aux, f))
    cn = rng.normal(200, 20, N) - 90 * (KIT == "Autogen")
    pd.DataFrame({"s": pid, "major_haplogroup": "H1", "mito_cn": cn}).to_csv(
        os.path.join(aux, "mitochondria", "aou_filtered_metadata.tsv"), sep="\t", index=False)
    m = pd.DataFrame({"research_id": pid, "extraction_plate": np.arange(N) // 90})     # matches the name, is no label
    if kit == "named":
        m["dna_extraction_method"] = KIT
    if kit == "with_plate":
        m["extraction"] = pd.Series(KIT) + "_plate" + m["extraction_plate"].astype(str)
    m.to_csv(os.path.join(aux, "qc", "dna_extraction_method.tsv"), sep="," if kit == "with_plate" else "\t",
             index=False, header=kit != "no_header")
    g = pd.DataFrame({"research_id": pid, "sample_source": np.where(np.arange(N) < 100, "Saliva", "Whole Blood")})
    if date:
        g["biosample_collection_date"] = "" if date == "empty" else BLOOD.date()
    g.to_csv(os.path.join(aux, "qc", "genomics_metrics.tsv"), sep="\t", index=False)
    pd.DataFrame({"sample_id": pid[100:1100]}).to_csv(
        os.path.join(aux, "relatedness", "relatedness_flagged_samples.tsv"), sep="\t", index=False)
    return os.path.join(TMP, name)


LOG = []


def run(name, root, share=1.0):
    LOG.clear()
    out = os.path.join(TMP, f"run_{name}")
    os.makedirs(out)
    C.CFG.update(project="T20B", version="test", run_dir=out, hide_max=20, cdr="testproject.C2025Q4R6",
                 q_override=answer(share), wb_override=fake_wb.workspace("rows"), mount_root=root)
    C.CFG.pop("state_dir", None)
    C.STATE.update(run=None, failed=[])
    ns = {"RUN_CONTROL": {"max_gib": 1, "ehr_src_rx": "^EHR site"}, "__name__": "__main__"}
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(compile(open(os.path.join(ROOT, "V20B_mtcn_counts.py")).read(), "V20B", "exec"), ns)
    assert not C.STATE["failed"], f"{name}: {C.STATE['failed']}\n{buf.getvalue()[-3000:]}"
    t = os.path.join(out, "tables")
    bqcheck.assert_masked(t)
    text = open(os.path.join(t, "ALL_TABLES.txt")).read()
    assert C.STATE["v20b_verdict"] in text and "3000001" not in text and "3000101" not in text
    print(f"{name:12s} queries {len(LOG)}  ->  {C.STATE['v20b_verdict']}")
    return C.STATE["v20b_verdict"], t, ns


def table(t, n):
    return pd.read_csv(os.path.join(t, f"V20B_{n}.csv"), keep_default_na=False)


v, t, ns = run("full", release("full"))
assert v == "CONTINUE to a protocol", v
assert "first specimen date" not in LOG, "the release has the draw date, so nothing should have been queried for it"
i = np.arange(N)
base = (i >= 1100) & ~LATE_DM                                    # blood, unrelated, diabetes before the draw
risk = base & (SLOT >= 2)                                        # no code by the draw or inside the lag
near = CBC & ~FAR
t6 = table(t, 6).set_index("outcome")
want = {"at_risk": risk, "events": risk & (SLOT == 2), "at_risk_blood_counts": risk & near,
        "events_blood_counts": risk & (SLOT == 2) & near}
for c, m in want.items():
    assert int(t6.loc["neuropathy", c]) == m.sum(), f"{c}: {t6.loc['neuropathy', c]} not {m.sum()}"
from scipy.stats import norm  # noqa: E402
hr = np.exp((norm.ppf(1 - 0.05 / 6) + 0.84) / np.sqrt(want["events_blood_counts"].sum() * 0.7))
assert abs(float(t6.loc["neuropathy", "detectable_hr_per_sd"]) - hr) < 0.0006, (t6, hr)
t5 = table(t, 5).set_index("dna_extraction_method")
assert set(t5.index) == {"Autogen", "Chemagen"}, t5
assert abs(float(t5.loc["Autogen", "copy_number_p25_p50_p75"].split(" / ")[1]) - 110) < 2, t5
for f in os.listdir(t):
    if f.endswith(".csv") and not f.startswith("_"):
        h = open(os.path.join(t, f)).read()
        assert not ("copy_number_p25" in h and "neuropathy" in h), "copy number is shown beside a complication"

v, t, _ = run("with_plate", release("with_plate", kit="with_plate"))
assert v.startswith("CONTINUE") and len(table(t, 5)) == 2, "a kit name with a plate number was not read as the kit"
v, t, _ = run("no_label", release("no_label", kit="none"))
assert v.startswith("INCONCLUSIVE: no extraction method"), v
assert table(t, 2)["distinct_values"].astype(float).max() > 12
v, *_ = run("no_header", release("no_header", kit="no_header"))
assert v.startswith("INCONCLUSIVE: no extraction method"), v
v, *_ = run("no_date", release("no_date", date=False))
assert v.startswith("CONTINUE") and "first specimen date" in LOG, v
v, t, _ = run("empty_date", release("empty_date", date="empty"))
assert v.startswith("CONTINUE") and "first specimen date" in LOG, v
assert int(table(t, 6).set_index("outcome").loc["neuropathy", "events"]) == want["events"].sum()
v, *_ = run("too_few", release("too_few"), share=0.05)
assert v == "ABANDON", v
v, *_ = run("no_mount", os.path.join(TMP, "nothing"))
assert v.startswith("INCONCLUSIVE") and not LOG, "an unmounted bucket must cost nothing"
print("TOPIC 20 COPY-NUMBER TEST PASSED (synthetic data only)")

# The runner must refuse both of topic 20's cells, by number or by name, and by the parked gate, before anything runs.
for stage, topic in (("topic", "20"), ("parked", "20"), ("topic", "V20_mtdna_counts"), ("topic", "V20B_mtcn_counts")):
    try:
        exec(compile(open(os.path.join(ROOT, "RUN_PM_IN_WORKBENCH.py")).read(), "RUN", "exec"),
             {"REPO": ROOT, "STAGE": stage, "TOPIC": topic, "BUCKET": "", "OUT_DIR": os.path.join(TMP, "held")})
        raise AssertionError(f"the runner did not refuse {stage} {topic}")
    except SystemExit as stop:
        assert "nothing was run" in str(stop), stop
assert not os.path.exists(os.path.join(TMP, "held")), "a refused run wrote something"
print("the runner refuses both topic 20 cells")
