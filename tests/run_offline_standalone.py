"""Third offline test: NO saved state at all, so every topic cell has to do its own extraction.

Why this exists. The other two tests pre-save the state P01 would have written, which is the screening workspace.
This one saves nothing, which is a topic's own workspace on its first run: `extract.ensure` has to resolve the
concepts and fetch the tables itself. If a cell is not genuinely standalone, it fails here and nowhere else.

It also records which queries each cell issued, and asserts that a cell never fetches a table it does not need:
a topic with no laboratory values must never touch `measurement`, which is the expensive one.

Every number is invented. Nothing here has touched the CDR. Usage: python tests/run_offline_standalone.py
"""
import glob
import gzip
import os
import re
import sys
import tempfile
from collections import defaultdict

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import aou_core as C  # noqa: E402
import bqcheck  # noqa: E402
import fake_wb  # noqa: E402
import localanc as LA  # noqa: E402
import pmcore as P  # noqa: E402

rng = np.random.default_rng(23)
N = 30_000
pid = np.arange(1, N + 1)
t0 = pd.Timestamp("2018-01-01") + pd.to_timedelta(rng.integers(0, 1200, N), "D")
TMP = tempfile.mkdtemp(prefix="pm_standalone_")

ISSUED = defaultdict(list)          # cell -> labels of the queries it ran
CURRENT = {"cell": "(setup)"}
PM_CID = {}
# Question codes and wording of the kind the first real probe returned. The last two must NOT be matched to a role.
SURVEY_QUESTIONS = {
    "sdoh_dms_1": "How often are you treated with less courtesy than other people when you go to a doctor's office?",
    "sdoh_dms_4": "How often does a doctor or nurse act as if they think you are not smart?",
    "sdoh_eds_1": "In your day-to-day life, how often are you treated with less respect than other people are?",
    "Insurance_HealthInsurance": "Are you covered by health insurance or some other kind of health care plan?",
    "ace_8": "Before you were 18, how often did a parent or adult in your home ever swear at you, insult you?",
    "other_1": "How many hours do you sleep?"}


def _concepts_for(regexes):
    """Invent source concepts whose codes match the regexes the cell asked for, so concept resolution works the
    way it does in the CDR: by code, never by a hard-coded concept ID."""
    rows, cid = [], 9_000_000
    samples = {
        r"^(K80|574)": ["K80.20", "574.00"],
        r"^(K80\.[0134]|K81|K83\.0|K85|574\.[0136]|575\.0|576\.1|577\.0)": ["K81.0", "K85.1", "574.30"],
        r"^(E11|E10|250)": ["E11.9", "250.00"], r"^(I1[0-6]|401|405)": ["I10", "401.9"],
        r"^(N18|585)": ["N18.3"], r"^(I2[0-5]|I50|410|414|428)": ["I25.10", "I50.9"],
        r"^(E66|278\.0)": ["E66.9"], r"^(F3[23]|296\.[23]|311)": ["F32.9"],
    }
    for rx in regexes:
        codes = samples.get(rx)
        if codes is None:
            # Build one code that the regex will match: take its first literal run of characters.
            lit = re.sub(r"[\\^$()\[\]{}|?*+]", "", rx.split("|")[0])[:6] or "X00"
            codes = [lit, lit + ".9"]
        for code in codes:
            cid += 1
            rows.append({"concept_id": cid, "concept_code": code, "concept_name": f"invented {code}"})
    return pd.DataFrame(rows)


def _prm(params, name, default=()):
    return next((p.value for p in params if p.name == name), default)


def _keys_param(params):
    """The set_keys a query carries, so the mock can answer with exactly those families."""
    return sorted(set(_prm(params, "key_sets")))


def _dates(frac, offset):
    s = rng.random(N) < frac
    return pid[s], t0[s] + pd.Timedelta(days=offset)


def _fake_bq(sql, params, label):
    # v9 keeps src_id in the _ext tables, not on the clinical table, so the resolver asks where it lives.
    if label.startswith("where src_id lives for"):
        t = label.split()[-1]
        return pd.DataFrame([{"table_name": f"{t}_ext", "column_name": "src_id"},
                             {"table_name": f"{t}_ext", "column_name": f"{t}_id"},
                             {"table_name": t, "column_name": f"{t}_id"}])

    ISSUED[CURRENT["cell"]].append(label)

    if label == "person":
        return pd.DataFrame({"person_id": pid,
                             "birth_datetime": pd.Timestamp("1950-01-01") + pd.to_timedelta(
                                 rng.integers(0, 20000, N), "D"),
                             "gender": rng.choice(["Female", "Male"], N),
                             "race_omop": rng.choice(["White", "Black or African American", "Asian"], N),
                             "ethnicity_omop": rng.choice(["Hispanic or Latino", "Not Hispanic or Latino"], N)})
    if label == "primary death record":
        s = rng.random(N) < 0.03
        return pd.DataFrame({"person_id": pid[s], "death_date": pd.Timestamp("2023-06-01")})
    if label == "primary consent date":
        return pd.DataFrame({"person_id": pid, "primary_consent_date": t0 - pd.Timedelta(days=10)})
    if label == "EHR visits":
        return pd.DataFrame({"person_id": pid, "first_visit": t0 - pd.Timedelta(days=1200),
                             "last_visit": t0 + pd.Timedelta(days=900),
                             "n_visits": rng.integers(1, 50, N), "n_visits_ref_year": rng.integers(0, 6, N)})

    if label == "diagnosis source concepts":
        rx = next((getattr(p, "value", "") for p in params if getattr(p, "name", "") == "rx"), "")
        inner = rx[1:-1] if rx.startswith("(") and rx.endswith(")") else rx
        return _concepts_for([r for r in P.DX.values() if r in inner] or [inner])
    if label == "procedure source concepts":
        rx = next((getattr(p, "value", "") for p in params if getattr(p, "name", "") == "rx"), "")
        inner = rx[1:-1] if rx.startswith("(") and rx.endswith(")") else rx
        return _concepts_for([r for r in P.PX.values() if r in inner] or [inner])
    if label in ("diagnosis dates", "procedure dates"):
        keys = _keys_param(params)
        out = []
        for i, k in enumerate(keys):
            people, when = _dates(0.06 + 0.01 * (i % 5), -200 + 40 * i)
            out.append(pd.DataFrame({"person_id": people, "set_key": k, "first_date": when,
                                     "last_date": when + pd.Timedelta(days=120), "n_records": 3}))
        return pd.concat(out, ignore_index=True) if out else pd.DataFrame(
            columns=["person_id", "set_key", "first_date", "last_date", "n_records"])

    if label == "RxNorm ingredients by name":
        # RxNorm files some of these under a longer name, which is how the real CDR answered.
        longer = {"insulin": "insulin glargine", "certolizumab": "certolizumab pegol"}
        names = [longer.get(n, n) for n in _prm(params, "names")]
        return pd.DataFrame({"concept_id": list(range(8_000_001, 8_000_001 + len(names))),
                             "concept_name": names})
    if label == "drug concepts per class":
        return pd.DataFrame({"set_key": _keys_param(params), "drug_concepts": 100})
    if label == "drug exposure dates":
        keys = _keys_param(params)
        out = []
        for i, k in enumerate(keys):
            people, when = _dates(0.07, -300 + 30 * i)
            out.append(pd.DataFrame({"person_id": people, "set_key": k, "first_date": when,
                                     "last_date": when + pd.Timedelta(days=500), "n_records": 5}))
        return pd.concat(out, ignore_index=True) if out else pd.DataFrame(
            columns=["person_id", "set_key", "first_date", "last_date", "n_records"])

    if label.endswith(" concepts") and label.split()[0] in P.LABS:
        key = label.split()[0]
        return pd.DataFrame({"concept_id": [7_000_001], "concept_code": P.LABS[key]["loinc"][0],
                             "concept_name": {"ast": "Aspartate aminotransferase", "alt": "Alanine aminotransferase",
                                              "platelet": "Platelet count", "wbc": "Leukocytes in Blood", "hba1c": "Hemoglobin A1c",
                                              "ldl": "LDL cholesterol"}[key]})
    if label.endswith(" values") and label.split()[0] in P.LABS:
        key = label.split()[0]
        s = rng.random(N) < 0.5
        lo, hi = {"ast": (15, 140), "alt": (12, 150), "platelet": (90, 350), "wbc": (4, 11),
                  "hba1c": (5, 12), "ldl": (60, 240)}[key]
        return pd.DataFrame({"person_id": pid[s], "d": t0[s] + pd.Timedelta(days=30),
                             "v": rng.uniform(lo, hi, s.sum())})

    if label == "PM concepts by LOINC code":
        rows = []
        for cid, (item, spec) in enumerate(P.PM_ITEMS.items(), start=6_000_001):
            PM_CID[item] = cid
            rows.append({"concept_id": cid, "concept_code": spec["loinc"][0], "concept_name": item})
        return pd.DataFrame(rows)
    if label == "measurement concepts by name":
        return pd.DataFrame(columns=["concept_id", "concept_name"])
    if label == "enrolment physical measurements":
        # cid has to be the concept_id the concept query above handed back, because pm_wide joins on it: that
        # join is how a measurement becomes "waist" rather than a number with no name.
        rows = []
        for item, spec in P.PM_ITEMS.items():
            mid = {"sbp": 127, "dbp": 79, "bmi": 28, "waist": 96, "hip": 104, "height": 170, "weight": 80}.get(
                item, (spec["lo"] + spec["hi"]) / 2)
            rows.append(pd.DataFrame({"person_id": pid, "pm_date": t0, "cid": PM_CID.get(item, 0),
                                      "value_mean": rng.normal(mid, max(mid * 0.05, 1), N), "n_readings": 3}))
        return pd.concat(rows, ignore_index=True)

    if label == "survey answers":
        # The columns SURVEY_SQL really returns (no question text), and real-looking codes: a skip is a concept code.
        out = []
        for code in _prm(params, "qcodes"):
            s = rng.random(N) < 0.7
            ans = rng.choice(["Never", "Rarely", "Sometimes", "Most of the time", "PMI: Skip"], s.sum())
            out.append(pd.DataFrame({"person_id": pid[s], "question_code": code,
                                     "answer_code": np.where(ans == "PMI: Skip", "PMI_Skip", "a_code"), "answer": ans,
                                     "first_date": t0[s] + pd.Timedelta(days=60)}))
        return pd.concat(out, ignore_index=True)

    if label == "table list":
        return pd.DataFrame({"table_name": ["person", "condition_occurrence", "specimen", "activity_summary"],
                             "ddl": ""})
    if label == "measurement src_id patterns":
        return pd.DataFrame({"src_pattern": ["Staff Portal: HealthPro", "EHR site #"], "persons": [500_000, 12]})
    if label == "survey inventory":
        return pd.DataFrame([{"question_code": c, "question": q, "answer_code": a, "answer": a, "persons": n}
                             for c, q in SURVEY_QUESTIONS.items() for a, n in (("x", 5000), ("y", 9))])

    # Everything the cells find through the workspace's resource list (tests/fake_wb.py).
    d = fake_wb.answer(label, params, pid, t0, rng)
    if d is not None:
        return d
    raise AssertionError(f"no synthetic answer for the query '{label}'")


RUN_CONTROL = {"new_run": False, "pm_src_rx": r"^PPI", "ehr_src_rx": r"^EHR site", "max_gib": 1}
CELLS = ("V01_cholecystectomy", "V02_postop_opioid_counts", "V03_fnd_counts", "V05_ms_cardiometabolic",
         "V09_fib4_gap", "V10_zoster_phn", "V11_derm_neuropathy",
         "P00C_capability", "V17_prodromal_counts", "V20_mtdna_counts", "V20B_mtcn_counts", "V21_glp1_vs_sglt2",
         "V23_penetrance_counts", "V24_notch3_counts", "V25_ibd_delay", "V26_sglt2_vs_dpp4", "V27_discrimination", "V29_central_obesity",
         "V34_biospecimen", "V36_apoe_counts", "V37_slc16a11_counts", "V19_cpic_counts")

# Cells whose topic needs no laboratory value and no physical measurement must never query `measurement`.
NO_MEASUREMENT = {"V01_cholecystectomy", "V02_postop_opioid_counts", "V03_fnd_counts", "V05_ms_cardiometabolic",
                  "V10_zoster_phn", "V11_derm_neuropathy", "V17_prodromal_counts",
                  "P00C_capability", "V20_mtdna_counts", "V21_glp1_vs_sglt2", "V25_ibd_delay", "V26_sglt2_vs_dpp4",
                  "V34_biospecimen", "V36_apoe_counts", "V37_slc16a11_counts", "V19_cpic_counts"}
MEASUREMENT_LABELS = tuple(f"{k} values" for k in P.LABS) + ("enrolment physical measurements",
                                                             "measurement concepts by name")

# ---------------------------------------------------------------- the local-ancestry release, on a fake mount
# Topic 36's exposure is a tabix slice of a 121 GiB VCF through a mounted bucket. This builds a release with the
# shape the real one has - the version nested inside the asset folder, local/ and global/ beside each other, the
# ancestry codes in their own table - and puts a `tabix` on PATH that answers from files in it. The cell then runs
# against the real code path: shutil.which, subprocess, the header, the index's contig names and the region query.
LA_SAMPLES = [str(i) for i in range(1, 201)]          # person_ids 1..200, so the join to the person table holds
LA_ANCHOR, LA_WINDOW = 44908000, (44906000, 44908000, 44909500)
LA_ROOT = os.path.join(TMP, "mount")
_rel = os.path.join(LA_ROOT, "vwb-aou-datasets-controlled-v9", "wgs", "short_read", "snpindel", "aux",
                    "local_ancestry_inference", "v9")
os.makedirs(os.path.join(_rel, "local"), exist_ok=True)
os.makedirs(os.path.join(_rel, "global"), exist_ok=True)
os.makedirs(os.path.join(_rel, ".fake"), exist_ok=True)
with open(os.path.join(_rel, "ancestry_groups.tsv"), "w") as fh:
    fh.write("vcf_ancestry_index\tancestry_code\tname\n0\teas\tEast Asian\n1\tamr\tAdmixed American\n"
             "2\teur\tEuropean\n3\tafr\tAfrican\n4\tsas\tSouth Asian\n")
with open(os.path.join(_rel, "sample_ids.txt"), "w") as fh:
    fh.write("\n".join(LA_SAMPLES) + "\n")
# Three backgrounds, each over the disclosure floor, so the abandon condition on "two backgrounds with 21+" passes
# on real counts rather than on an assumption: 90 eur/eur, 70 amr/amr, 40 amr/eur.
_pairs = [("2", "2")] * 90 + [("1", "1")] * 70 + [("1", "2")] * 40
_records = []
for _pos in LA_WINDOW:
    _cells = "\t".join(f"0|1:{a}:{b}" for a, b in _pairs)
    _records.append(f"chr19\t{_pos}\trs{_pos}\tT\tC\t.\tPASS\t.\tGT:AN1:AN2\t{_cells}")
open(os.path.join(_rel, ".fake", "records"), "w").write("\n".join(_records) + "\n")
open(os.path.join(_rel, ".fake", "contigs"), "w").write("chr19\n")
open(os.path.join(_rel, ".fake", "header"), "w").write(
    '##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=AN1,Number=1,Type=Integer,Description="Ancestry of first haplotype">\n'
    '##FORMAT=<ID=AN2,Number=1,Type=Integer,Description="Ancestry of second haplotype">\n')
for _name in ("chr19.anc.vcf.gz", "chr19.anc.vcf.gz.tbi"):
    open(os.path.join(_rel, "local", _name), "wb").write(b"")
with gzip.open(os.path.join(_rel, "global", "chr19.global.anc.gz"), "wt") as fh:
    fh.write("SAMPLE\teas\tamr\teur\tafr\tsas\n")
    for _s in LA_SAMPLES:
        fh.write(f"{_s}\t0.01\t0.40\t0.50\t0.08\t0.01\n")
# Topic 20's release, beside it: a per-person haplogroup table and the global-ancestry predictions. The topic's own
# test (topics/20-mtdna-microvascular/code/test_synthetic.py) covers the shapes this one leaves out.
_aux = os.path.dirname(os.path.dirname(_rel))
os.makedirs(os.path.join(_aux, "mitochondria"), exist_ok=True)
os.makedirs(os.path.join(_aux, "ancestry"), exist_ok=True)
pd.DataFrame({"s": pid, "haplogroup": np.where(pid % 2 == 0, "H1a", "L2a1"), "mito_cn": 150 + pid % 50}).to_csv(
    os.path.join(_aux, "mitochondria", "haplogroups.tsv"), sep="\t", index=False)
pd.DataFrame({"research_id": pid, "ancestry_pred": np.where(pid % 3 == 0, "afr", "eur")}).to_csv(
    os.path.join(_aux, "ancestry", "ancestry_preds.tsv"), sep="\t", index=False)
os.makedirs(os.path.join(_aux, "qc"), exist_ok=True)
pd.DataFrame({"research_id": pid, "dna_extraction_method": np.where(pid % 3 == 0, "Autogen", "Chemagen")}).to_csv(
    os.path.join(_aux, "qc", "dna_extraction_method.tsv"), sep="\t", index=False)
pd.DataFrame({"research_id": pid, "biosample_collection_date": t0.strftime("%Y-%m-%d")}).to_csv(
    os.path.join(_aux, "qc", "genomics_metrics.tsv"), sep="\t", index=False)
_bin = os.path.join(TMP, "bin")
os.makedirs(_bin, exist_ok=True)
with open(os.path.join(_bin, "tabix"), "w") as fh:
    fh.write('#!/bin/sh\n'
             'case "$1" in\n'
             '  -l) cat "$(dirname "$2")/../.fake/contigs" ;;\n'
             '  -H) cat "$(dirname "$2")/../.fake/header" ;;\n'
             '  *) cat "$(dirname "$1")/../.fake/records" ;;\n'
             'esac\n')
os.chmod(os.path.join(_bin, "tabix"), 0o755)
os.environ["PATH"] = _bin + os.pathsep + os.environ["PATH"]
C.CFG["mount_root"] = LA_ROOT

_found = LA.find_release()
assert _found is not None and os.path.basename(str(_found)) == "v9", f"find_release: {_found}"
assert LA.cohort_size(_found) == len(LA_SAMPLES), "cohort_size did not count sample_ids.txt"
assert list(LA.groups(_found)["code"]) == ["eas", "amr", "eur", "afr", "sas"], "ancestry order was not read"
_vcf = LA.chrom_file(_found, "chr19")
assert _vcf is not None, "chr19 has a file and an index and was not found"
assert LA.format_keys(LA.header(_vcf)) == ["GT", "AN1", "AN2"], "FORMAT keys were not read from the header"
_lines = LA.slice_region(_vcf, "chr19", 44905000, 44910000)
_calls, _skipped = LA.parse_records(_lines, LA_SAMPLES, LA.groups(_found))
assert not _skipped and len(_calls) == len(LA_SAMPLES) * len(LA_WINDOW), f"parse_records: {len(_calls)} {_skipped}"
assert set(_calls["anc_hap1"]) <= {"amr", "eur"}, "an ancestry index was not mapped to its code"
_glob = LA.global_proportions(_found, "chr19", samples=LA_SAMPLES[:5])
assert _glob is not None and len(_glob) == 5 and "amr" in _glob.columns, "global proportions were not read"
# A renamed per-haplotype field must stop the cell, not be read as something else.
_bad, _why = LA.parse_records(["chr19\t1\t.\tT\tC\t.\t.\t.\tGT:DS\t" + "\t".join(["0|1:1.0"] * 200)],
                              LA_SAMPLES, LA.groups(_found))
assert _bad.empty and _why, "a FORMAT with no ancestry field was read anyway"
# A record whose sample columns do not match the sample list is a join error, not a count of zero.
_mis, _why2 = LA.parse_records(["chr19\t1\t.\tT\tC\t.\t.\t.\tGT:AN1:AN2\t0|1:1:2\t0|1:2:2"],
                               LA_SAMPLES, LA.groups(_found))
assert _mis.empty and any("sample columns" in k for k in _why2), f"column mismatch was not caught: {_why2}"
# An explicit LA_RELEASE wins over the search, and a wrong one stops rather than being searched past.
C.CFG["la_release"] = str(_found)
assert str(LA.find_release()) == str(_found), "an explicit release path was not honoured"
assert "given by" in str(C.CFG.get("la_release_source")), "the source of the release was not recorded"
C.CFG["la_release"] = os.path.join(TMP, "nowhere")
try:
    LA.find_release()
    raise AssertionError("a release path with no ancestry_groups.tsv was accepted")
except SystemExit as _stop:
    assert "LA_RELEASE" in str(_stop), f"the stop message does not name the setting: {_stop}"
C.CFG["la_release"] = ""
assert str(LA.find_release()) == str(_found), "the search did not resume once the override was cleared"
# A mounted bucket is a gcsfuse filesystem over hundreds of thousands of per-participant files, and a recursive
# search over one walks all of them: a run stopped dead doing exactly that. The lookup is a fixed list of paths,
# so a release somewhere else must come back as not found - and be given with LA_RELEASE - rather than be hunted.
_decoy = os.path.join(TMP, "decoy_mount", "some-resource", "nowhere", "deep", "local_ancestry_inference", "v9")
os.makedirs(_decoy, exist_ok=True)
open(os.path.join(_decoy, "ancestry_groups.tsv"), "w").write("vcf_ancestry_index\tancestry_code\n0\teas\n")
C.CFG["mount_root"] = os.path.join(TMP, "decoy_mount")
assert LA.find_release() is None, "the mount was searched instead of looked up at known paths"
C.CFG["mount_root"] = LA_ROOT
assert "on the mount" in str(C.CFG.get("la_release_source")), "the mount was not recorded as the source"
print("\nlocal ancestry: the release is found on the mount or taken from LA_RELEASE, its codes, header, index and "
      "window are read, and a renamed field, a column mismatch or a wrong path stops the count instead of silently "
      "zeroing it")

fails = []
for cell in CELLS:
    # A fresh run folder per cell: nothing saved, which is what a new workspace looks like.
    run = tempfile.mkdtemp(prefix=f"{cell}_", dir=TMP)
    C.CFG.update(project="PM-STANDALONE", version="test", run_dir=run, hide_max=20,
                 cdr="testproject.C2025Q4R6", q_override=bqcheck.checked(_fake_bq),
                 wb_override=fake_wb.workspace("rows"))
    C.STATE["run"] = None
    C.STATE["failed"] = []
    CURRENT["cell"] = cell
    print(f"\n=========== {cell} ===========")
    exec(compile(open(os.path.join(ROOT, f"{cell}.py")).read(), cell, "exec"),
         {"RUN_CONTROL": RUN_CONTROL, "CODE_HASH": "test", "__name__": "__main__"})
    fails += [f"{cell}: {f}" for f in C.STATE["failed"]]

# The screening path exactly as the runner takes it: P00, P01, P02 in one run folder, then P01 again. No suite ran P01
# before 2026-12-24, so its three broken queries were first executed in the Workbench.
run = tempfile.mkdtemp(prefix="screening_", dir=TMP)
C.CFG.update(run_dir=run)
C.STATE["run"], C.STATE["failed"] = None, []
P.SRC_CACHE.clear()
for cell, tag in (("P00_probe", "P00"), ("P00R_resources", "P00R"), ("P01_extract", "P01"), ("P02_counts", "P02"), ("P01_extract", "P01 again")):
    CURRENT["cell"] = tag
    print(f"\n=========== {tag} ===========")
    exec(compile(open(os.path.join(ROOT, f"{cell}.py")).read(), cell, "exec"),
         {"RUN_CONTROL": {**RUN_CONTROL, "new_run": tag == "P00"}, "CODE_HASH": "test", "__name__": "__main__"})
fails += [f"screening: {f}" for f in C.STATE["failed"]]
again = ISSUED.get("P01 again", [])
assert not again, f"P01 queried again what it had already saved: {again}"
assert "drug exposure dates" in ISSUED["P01"] and "procedure dates" in ISSUED["P01"], "P01 skipped a table"
# The mistake this replaces: four datasets were loaded and three topics were written off because only the CDR was read.
import genocore as G  # noqa: E402
import wbres as W  # noqa: E402
assets = G.find_assets()
for a, where in (("biospecimen", "offcycle_aou_biospecimen"), ("environment", "offcycle_chel_hex"),
                 ("fitbit", "offcycle_healthkit"), ("variant_annotation", "genomics_tables"),
                 ("notes_nlp", "offcycle_nlp"), ("cognitive", "C2025Q4R6")):
    assert where in set(assets.loc[assets["asset"].eq(a), "where"]), f"{a}: {where} was loaded and not found"
assert W.find("specimen")[0]["dataset"] == "offcycle_aou_biospecimen", "the CDR table was put before the release"
shown = "".join(open(f).read() for f in glob.glob(os.path.join(run, "tables", "P00R_*.csv")))
assert "wgs_#.cram" in shown and "1234567" not in shown, "a research ID in a file name was printed"
assert "NOT READABLE" in shown, "a dataset that cannot be opened must be listed as such"
roles = C.load_state("survey_roles", internal=False)
assert not roles["question_code"].isin(["ace_8", "other_1"]).any(), "a question about something else took a role"
assert set(roles.loc[roles["role"].eq("discrim_hc"), "question_code"]) == {"sdoh_dms_1", "sdoh_dms_4"}, roles
dc = C.load_state("drug_concepts", internal=False)
assert {"insulin glargine", "certolizumab pegol"} <= set(dc["ingredient"]), "a longer RxNorm name was missed"
bqcheck.assert_masked(os.path.join(run, "tables"))

# Shapes the real CDR returned that the synthetic people did not have.
who = pd.DataFrame({"person_id": [1, 2, 3], "race_omop": ["White", "None Indicated", "Asian"],
                    "ethnicity_omop": ["Not Hispanic or Latino", "Hispanic or Latino", "PMI: Skip"]})
import designs as D  # noqa: E402
got = D.race_ethnicity_series([1, 2, 3], who).tolist()
assert got == ["White", "Hispanic or Latino", "Asian"], f"race and Hispanic origin are mislabelled: {got}"

# History is what came before the index date, and age reaches the model when it is only named as numeric.
dxs = pd.DataFrame({"person_id": [1, 2], "set_key": "dm",
                    "first_date": pd.to_datetime(["2019-01-01", "2021-01-01"])})
ppl = pd.DataFrame({"person_id": [1, 2], "birth_datetime": pd.Timestamp("1960-01-01"), "gender": "Female"})
cv = D.covariates([1, 2], ppl, dxs, index=pd.Series(pd.Timestamp("2020-01-01"), index=[1, 2]))
assert cv["hx_dm"].tolist() == [1, 0], "a diagnosis after the index date was counted as history"
assert "age" in C.design(pd.DataFrame({"age": [1., 2.], "x": [0, 1]}), ["x"], numeric=["age"])[1], "age was dropped"

# A level with a handful of people is pooled, so one gender-identity category cannot make a whole model
# not estimable (M12 applied to a nuisance dummy, which is what happened on 2026-12-24).
rare = pd.DataFrame({"sex": ["Female"] * 300 + ["Male"] * 300 + ["Gender Identity: Non Binary"] * 3,
                     "y": [0, 1] * 301 + [1], "x": [0, 1] * 301 + [0]})
terms = C.design(rare, ["sex", "x"])[1]
assert not any("Non Binary" in t for t in terms), f"a 3-person level was given its own dummy: {terms}"
# One small level pooled with nothing else is still one small level, so it joins the reference instead and the
# model carries no dummy for it at all.
assert not any(C.POOLED_LEVEL in t for t in terms), f"a 3-person level was pooled with itself: {terms}"
fit, _ = P.fit_poisson_pr(rare, "y", "x", covs=["sex"])
assert fit["status"] == "estimated", f"a rare covariate level still broke the fit: {fit}"

# Two small levels that together clear the bar DO get one shared dummy, named so the pooling is visible.
two = pd.DataFrame({"sex": ["Female"] * 300 + ["Male"] * 300 + ["A"] * 30 + ["B"] * 30,
                     "y": ([0, 1] * 150) * 2 + [0, 1] * 30, "x": ([0] * 150 + [1] * 150) * 2 + [0, 1] * 30})
pooled = C.design(two, ["sex", "x"], outcome=two["y"])[1]
assert any(C.POOLED_LEVEL in t for t in pooled), f"two small levels were not pooled into one: {pooled}"
assert not any(t.endswith("[A]") or t.endswith("[B]") for t in pooled), f"a 30-person level kept a dummy: {pooled}"

# Size is not the test: a level can clear 50 people and still separate, because what breaks a dummy is the smaller
# of its two outcome cells. Topic 21 reported all three of its fits not estimable on 2026-12-24 for exactly this,
# with a level of 60-odd people holding one event. Pooling is decided on the outcome when the fit knows it.
thin = pd.DataFrame({"sex": ["Female"] * 400 + ["Male"] * 400 + ["Gender Identity: Non Binary"] * 60,
                     "y": [0, 1] * 200 + [0, 1] * 200 + [1] + [0] * 59,
                     "x": ([0] * 200 + [1] * 200) * 2 + [0] * 60})
assert any("Non Binary" in t for t in C.design(thin, ["sex", "x"])[1]), \
    "without an outcome, a 60-person level should still get its own dummy"
tterms = C.design(thin, ["sex", "x"], outcome=thin["y"])[1]
assert not any("Non Binary" in t for t in tterms), \
    f"a level with one event in 60 people was given its own dummy: {tterms}"
tfit, _ = P.fit_poisson_pr(thin, "y", "x", covs=["sex"])
assert tfit["status"] == "estimated", f"a level with too few events still broke the fit: {tfit}"
# Follow-up drawn at random, so the Cox model is tested on the thin LEVEL and not on a time that lines up with
# the exposure: an ordered time column separates the arms by itself and would fail for a reason of its own.
tcox = C.fit_cox(thin.assign(t=np.random.default_rng(7).integers(30, 3000, len(thin)).astype(float)),
                 "t", "y", "x", covs=["sex"])
assert tcox["status"] == "estimated", f"the Cox fit still broke on a thin level: {tcox}"
print(f"thin level (60 people, 1 event): pooled, PR {tfit['PR']:.2f} and HR {tcox['HR']:.2f} both estimated")

# Counts that sit beside each other are coarsened above a thousand; small ones are left for suppress() to hide.
co = C.coarse(pd.Series([529591, 529580, 18, 1000])).tolist()
assert co == [529600, 529600, 18, 1000], f"coarse() changed the wrong counts: {co}"

# A flow step that counts a flag is not nested in the step above it, so no exclusion is printed for it.
fl = C.flow_mask([("cohort", 1000), ("still in", 900), ("has the flag", 950)])
assert list(fl["excluded"]) == ["", 100, ""], f"a negative exclusion was printed: {fl.to_dict('records')}"

# ---------------------------------------------------------------------------------------------------------------
# Topic 24's exposure is read off the protein change, so the parser is the study definition: a frameshift read as a
# missense would put people who are not at risk into the carrier group. Each case below is a spelling the CDR's
# annotation table uses.
_v24 = {}
exec(compile(open(os.path.join(ROOT, "V24_notch3_counts.py")).read().split("def p_find")[0]
             .replace("C.begin(", "pass  # C.begin("), "V24_parse", "exec"), _v24)
for _text, _want in (("p.Arg182Cys", ("R", 182, "C")), ("p.R182C", ("R", 182, "C")),
                     ("p.(Cys183Arg)", ("C", 183, "R")), ("p.Arg182Ter", ("R", 182, "*")),
                     ("p.Arg182*", ("R", 182, "*")), ("p.Cys183fs", ("C", 183, "fs")),
                     ("p.Arg182=", ("R", 182, "=")), ("c.1234+5G>A", (None, None, None))):
    assert _v24["parse_protein"](_text) == _want, f"{_text}: {_v24['parse_protein'](_text)} is not {_want}"
print("\ntopic 24's protein-change parser reads all eight spellings, frameshift and terminator included")

# ---------------------------------------------------------------------------------------------------------------
# The parked gate: one cell, four verdicts, each against a workspace listing made for it. The gate is the first
# thing run in a workspace nobody has screened, so what it does with a listing it has never seen is the whole
# point: it must not run a topic whose data is absent, and it must not write one off because the listing was
# empty or because the data sits under a name this repo does not know.
import topicmap as TM  # noqa: E402
import wbres as W  # noqa: E402

TB = ["resource", "project", "dataset", "table", "rows", "n_columns"]
FD = ["resource", "folder", "entry", "size"]


def fake_workspace(tables, folders=()):
    """A workspace listing, in the shape wbres.load() returns one."""
    t = pd.DataFrame([{"resource": r, "project": "p", "dataset": d, "table": n, "rows": 100, "n_columns": 4}
                      for r, d, n in tables], columns=TB)
    f = pd.DataFrame([{"resource": r, "folder": d, "entry": n, "size": 1} for r, d, n in folders], columns=FD)
    return lambda refresh=False: {"resources": pd.DataFrame(), "tables": t, "columns": pd.DataFrame(),
                                  "folders": f}


CDR_ONLY = [("cdr", "C2025Q4R6", "person"), ("cdr", "C2025Q4R6", "condition_occurrence")]
WORKSPACES = {
    # topic 36 needs local ancestry, WGS and a cognitive measure: all three are here under their own names
    "GO": ("36", CDR_ONLY + [("own", "aou_local_ancestry", "flare_calls"), ("cdr", "C2025Q4R6", "cb_variant_to_person"),
                             ("cdr", "C2025Q4R6", "cognitive_flanker")]),
    # topic 37 needs local ancestry and WGS: neither is here, but "admixture" is close enough to make a person look
    "INDEX": ("37", CDR_ONLY + [("own", "scratch", "admixture_runs_2026")]),
    # topic 37 again, in a workspace that holds nothing of the kind
    "DROPPED": ("37", CDR_ONLY),
    # Everything topic 36 needs is here, but local ancestry ships as per-chromosome VCFs: present, and not
    # readable by a cell that queries BigQuery. Saying GO would run it and print an empty denominator.
    "FILES_ONLY": ("36", CDR_ONLY + [("cdr", "C2025Q4R6", "cb_variant_to_person"),
                                     ("cdr", "C2025Q4R6", "cognitive_flanker")],
                   [("own", "/wgs/short_read/ancestry", "flare_local_ancestry_chr1.vcf.gz")]),
    # The same listing, for the one topic whose own cell reads those VCFs through their tabix index
    # (topicmap.READS_FILES). For 37 files are the normal case, so this must run, not stop.
    "FILES_READ": ("37", CDR_ONLY + [("cdr", "C2025Q4R6", "cb_variant_to_person")],
                   [("own", "/wgs/short_read/ancestry", "flare_local_ancestry_chr1.vcf.gz")]),
    # nothing listed at all: not an absence, a failure to look
    "INCONCLUSIVE": ("37", []),
}
gate_root = tempfile.mkdtemp(prefix="record_", dir=TMP)   # never write a verdict into the real repo
for _t in TM.FOLDERS.values():
    os.makedirs(os.path.join(gate_root, "topics", _t), exist_ok=True)
C.CFG["record_root"] = gate_root
real_load, seen = W.load, {}
for want, spec in WORKSPACES.items():
    topic, listing = spec[0], spec[1]
    folders = spec[2] if len(spec) > 2 else ()
    CURRENT["cell"] = f"P00G {want}"
    C.STATE["failed"], C.STATE["run"] = [], None
    C.CFG.update(run_dir=tempfile.mkdtemp(prefix=f"gate_{want}_", dir=TMP))
    W.load = fake_workspace(listing, folders)
    print(f"\n=========== P00G topic {topic}, a workspace that should read {want} ===========")
    exec(compile(open(os.path.join(ROOT, "P00G_parked_gate.py")).read(), "P00G_parked_gate", "exec"),
         {"RUN_CONTROL": RUN_CONTROL, "TOPIC": topic, "CODE_HASH": "test", "__name__": "__main__"})
    rec = os.path.join(gate_root, "topics", TM.FOLDERS[topic], "VERDICT.md")
    seen[want] = {"next": C.STATE.pop("run_next", None), "failed": list(C.STATE["failed"]),
                  "written": os.path.exists(rec)}
    if os.path.exists(rec):
        os.remove(rec)
W.load = real_load
assert not any(v["failed"] for v in seen.values()), f"the gate failed a part: {seen}"
assert seen["GO"]["next"] == "V36_apoe_counts", (
    f"every asset topic 36 needs was in that workspace, so the gate should have run its cell: {seen['GO']}")
assert not any(seen[k]["next"] for k in ("INDEX", "DROPPED", "INCONCLUSIVE", "FILES_ONLY")), (
    f"the gate ran a topic whose data is not in the workspace: {seen}")
assert seen["DROPPED"]["written"], "a topic with none of its data and nothing close should have been written off"
assert not seen["INDEX"]["written"], (
    "a loaded name was close to the missing asset, so this is for a person to read, not a drop")
assert not seen["INCONCLUSIVE"]["written"], (
    "the listing was empty: that is a probe that did not run, and dropping on it is the 2026-12-24 mistake again")
assert not seen["GO"]["written"]
assert not seen["FILES_ONLY"]["written"], "an asset that is here as files is not an absence and is not a drop"
assert seen["FILES_READ"]["next"] == "V37_slc16a11_counts", (
    "topic 37's cell reads the local-ancestry VCFs itself, so files-only is this topic's normal case and the gate "
    f"should have run it: {seen['FILES_READ']}")
assert not seen["FILES_READ"]["written"]
print("\nthe parked gate: GO ran the topic's cell; INDEX, INCONCLUSIVE and files-only wrote nothing; DROPPED wrote "
      "the verdict")

print("\n--- queries each cell issued on its own")
for cell in CELLS:
    labels = ISSUED.get(cell, [])
    print(f"{cell:34s} {len(labels):3d}  {', '.join(sorted(set(labels)))[:96]}")

leaked = {c: [l for l in ISSUED.get(c, []) if l in MEASUREMENT_LABELS] for c in NO_MEASUREMENT}
leaked = {c: v for c, v in leaked.items() if v}

print("\n--- results")
print(f"failed parts: {fails or 'none'}")
assert not fails, f"parts failed: {fails}"
# P00C answers from the saved resource list, so a query from it would be a bug, not a feature: it is the one cell
# that is meant to cost nothing, and the point of running it first in a new workspace.
assert not ISSUED.get("P00C_capability"), (
    f"the capability cell queried the CDR: {ISSUED.get('P00C_capability')}")
# V10 is a retired cell that only points to topics/10-zoster-phn/code/RUN_Z10.py: it must stay query-free.
assert not ISSUED.get("V10_zoster_phn"), f"the retired V10 stub queried the CDR: {ISSUED.get('V10_zoster_phn')}"
assert all(ISSUED.get(c) for c in CELLS if c not in ("P00C_capability", "V10_zoster_phn")), (
    "a cell issued no query at all, so it cannot have extracted anything")
assert not leaked, f"a cell queried the measurement table without needing it: {leaked}"
print("\nSTANDALONE OFFLINE TEST PASSED: every cell extracted what it needed with no prior state,")
print("and no cell touched the measurement table without needing it.")
