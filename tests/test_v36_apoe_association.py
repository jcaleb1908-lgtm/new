"""The V36A entrypoint, driven against a real BGZF/tabix release on local disk.

Nothing in the reader is mocked. `flare37` - the shared reader on main, which topic 37 also uses - does the real
reading of real bytes written by tests/bgzf_fixture.py: real gzip members, a real tabix index with real bins and a
real linear index, records and header lines split across blocks exactly as bgzip writes them. Only BigQuery and the
workspace resource listing are stand-ins, because this suite must not touch either.

No cloud, no Workbench, no participant data: every sample here is a number this file made up.
"""
import shutil
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
for _p in (str(HERE), str(ROOT), str(ROOT / "topics" / "37-slc16a11-pnpla3" / "code"),
           str(ROOT / "topics" / "36-apoe-local-ancestry" / "code")):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import V36A_apoe_association as V36A                                                        # noqa: E402
import apoe36 as A                                                                          # noqa: E402
import flare37 as F                                                                         # noqa: E402
from bgzf_fixture import write_release                                                       # noqa: E402

CODES = ("eas", "amr", "eur", "afr", "sas")
T1, T2 = A.APOE_SNPS[0][1], A.APOE_SNPS[1][1]


class Shown:
    """Collects what the cell would print, so a test can read the tables instead of the screen."""

    def __init__(self):
        self.tables, self.CFG = {}, {"record_root": str(ROOT)}
        self.__file__ = str(ROOT / "aou_core.py")

    def begin(self, *a, **k):
        pass

    def end(self):
        pass

    def show(self, tid, title, df, **kw):
        self.tables[str(tid)] = (title, df.copy(), kw)

    @staticmethod
    def S(name, typ, value):
        return SimpleNamespace(name=name, typ=typ, value=value, array=False)


def fake_bq(n, seed=1, education=True, charge=0.0):
    """A pmcore stand-in: the three queries the cell makes, keyed by the labels the cell passes."""
    rng = np.random.default_rng(seed)
    ids = [str(i) for i in range(n)]

    def qn(sql, prms=(), label="", max_gib=None):
        if charge:
            qn.spent += charge
            qn.calls += 1
        if "education" in label:
            return pd.DataFrame({"person_id": ids, "answer": rng.choice(["College", "High school"], n),
                                 "question": ["Highest grade"] * n, "rn": [1] * n}) if education else pd.DataFrame()
        if "Flanker score" in label:
            return pd.DataFrame({"person_id": [int(i) for i in ids],
                                 "score": rng.normal(100, 15, n), "rn": [1] * n})
        return pd.DataFrame({"person_id": [int(i) for i in ids], "birth_datetime": ["1950-01-01"] * n,
                             "gender": rng.choice(["F", "M"], n), "assessed": ["2022-01-01"] * n,
                             "score": rng.normal(100, 15, n)})

    qn.spent, qn.calls = 0.0, 0
    return SimpleNamespace(qn=qn, age_at=lambda b, w, i: pd.Series(rng.uniform(50, 85, len(i)), index=i))


def release(root, n, seed=4, targets_in_lai=True, related=("0",), wrong_alleles=False, contradict=False):
    """A synthetic release on disk. The markers that bracket the locus are what the two-file path bridges across."""
    rng = np.random.default_rng(seed)
    samples = [str(i) for i in range(n)]
    anc = rng.integers(0, 5, size=(2, n))
    e4 = rng.random((2, n)) < 0.30
    het = [f"0|1:{a}:{b}" for a, b in zip(anc[0], anc[1])]
    # rs7412 must be REF on both haplotypes beside an ALT at rs429358: ALT at both is an e1 haplotype, which the
    # caller excludes by design. A fixture that writes 0|1 there silently discards a third of the sample.
    ref = [f"0|0:{a}:{b}" for a, b in zip(anc[0], anc[1])]
    r1, a1 = ("T", "C") if not wrong_alleles else ("A", "G")
    targets = [(T1, r1, a1, "rs429358",
                [f"{int(x)}|{int(y)}:{a}:{b}" for x, y, a, b in zip(e4[0], e4[1], anc[0], anc[1])]),
               (T2, "C", "T", "rs7412", ref)]
    marks = [(T1 - 300, "A", "G", "rs_left", het), (T2 + 300, "C", "T", "rs_right", het)]
    # The phased callset carries the same alleles; its haplotype order is what the bridge has to recover.
    phased = [(p, r, al, i, [c.split(":")[0] for c in cells]) for p, r, al, i, cells in marks + targets]
    if contradict:                       # the two sides disagree about orientation, so nobody may be resolved
        phased = [(p, r, al, i, ["1|0" if p == T2 + 300 else c for c in cells])
                  for p, r, al, i, cells in phased]
    return write_release(root, samples, anc, sorted(marks + (targets if targets_in_lai else []), key=lambda x: x[0]),
                         sorted(phased, key=lambda x: x[0]), codes=CODES, related=related)


def run(root, bq, extra=None):
    C = Shown()
    W = SimpleNamespace(load=lambda: {"resources": pd.DataFrame({"uri": ["gs://a-bucket"]})})
    control = {"max_gib": 1, "mount_root": str(root)}
    control.update(extra or {})
    with patch.dict(sys.modules, {"aou_core": C, "pmcore": bq, "wbres": W}):
        V36A.run_cell(control)
    return C


def decision(C):
    return C.tables["9"][1].iloc[0]


class GatesPassTests(unittest.TestCase):
    """70,000 samples: about 49,000 aged 50 or over, which is where this adjusted design clears its power bar."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="v36a-pass-"))
        cls.C = run(release(cls.tmp, 70000), fake_bq(70000))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_every_gate_passing_reaches_the_primary_contrast(self):
        row = decision(self.C)
        self.assertTrue(row["decision"].startswith("FITTED"), self.C.tables["6"][1].to_string())
        self.assertEqual(row["error_category"], "none")
        assoc = self.C.tables["8"][1]
        self.assertEqual(assoc.loc[assoc["role"].eq("primary"), "contrast"].iloc[0], "e4 on AFR minus e4 on EUR")

    def test_the_secondaries_are_holm_adjusted_and_the_primary_is_not(self):
        assoc = self.C.tables["8"][1]
        self.assertEqual(int(assoc["role"].eq("secondary").sum()), len(A.SECONDARY))
        self.assertTrue(assoc.loc[assoc["role"].eq("secondary"), "p_holm"].notna().all())
        self.assertTrue(pd.isna(assoc.loc[assoc["role"].eq("primary"), "p_holm"]).all(),
                        "the one prespecified primary contrast is not adjusted for multiplicity")

    def test_prespecified_sensitivities_have_safe_gate_results(self):
        s = self.C.tables["10"][1]
        self.assertEqual(len(s), 5)
        self.assertEqual(s.loc[s.sensitivity.eq("relatedness flags retained"),"decision"].iloc[0], "HOLD: disclosure")
        self.assertEqual(s.loc[s.sensitivity.eq("twenty genome-wide PCs"),"decision"].iloc[0], "HOLD: additional PCs unavailable")
        self.assertEqual(s.loc[s.sensitivity.eq("no education adjustment"),"decision"].iloc[0], "FITTED sensitivity")
        self.assertNotIn("person_id",s.columns)

    def test_the_provenance_table_verifies_against_the_file_itself(self):
        prov = self.C.tables["1"][1]
        self.assertEqual(set(prov["variant"]), {"rs429358", "rs7412"})
        self.assertEqual(set(prov["agrees"]), {"yes"})
        self.assertTrue(prov["provenance"].str.contains("dbSNP").all())

    def test_the_single_file_path_was_the_one_taken(self):
        self.assertIn("local-ancestry release", self.C.tables["3"][1].iloc[0]["read_path"])

    def test_no_table_carries_a_participant_level_column(self):
        for tid, (title, df, _) in self.C.tables.items():
            cols = {str(c).lower() for c in df.columns}
            self.assertFalse(cols & {"person_id", "research_id", "sample", "sample_id", "score"},
                             f"table {tid} ({title}) carries a participant-level column: {sorted(cols)}")


class GateFailureTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="v36a-fail-"))

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_an_estimable_but_underpowered_design_is_not_the_same_as_an_inestimable_one(self):
        # Enough people to clear the endpoint floor, not enough to see the effect. The contrast is estimable and
        # the study is still unanswerable here, and the two are reported as different things.
        C = run(release(self.tmp, 5000), fake_bq(5000))
        row = decision(C)
        self.assertTrue(row["decision"].startswith("HOLD"), row["decision"])
        self.assertEqual(row["error_category"], "design_underpowered")
        self.assertEqual(C.tables["8"][1].iloc[0]["result"], "not fitted")
        self.assertNotIn("estimate_sd", C.tables["8"][1].columns,
                         "a failed gate must never be followed by an estimate")
        self.assertNotIn("10",C.tables)

    def test_too_few_people_fails_the_endpoint_gate_before_the_design_is_considered(self):
        C = run(release(self.tmp, 600), fake_bq(600))
        self.assertEqual(decision(C)["error_category"], "endpoint_qc_failed")

    def test_a_missing_education_answer_set_fails_its_own_gate(self):
        C = run(release(self.tmp, 70000), fake_bq(70000, education=False))
        self.assertEqual(decision(C)["error_category"], "covariate_qc_failed")

    def test_a_relatedness_list_in_another_id_space_stops_the_run(self):
        C = run(release(self.tmp, 5000, related=("AOU_NOT_A_PERSON",)), fake_bq(5000))
        self.assertEqual(decision(C)["error_category"], "relatedness_unresolved")

    def test_the_wrong_alleles_at_the_right_position_are_not_accepted(self):
        C = run(release(self.tmp, 5000, wrong_alleles=True), fake_bq(5000))
        self.assertIn(decision(C)["error_category"], ("target_absent", "variant_provenance_failed"))

    def test_an_unexpected_exception_is_a_bug_not_a_finding(self):
        root = release(self.tmp, 3000)
        boom = KeyError("sample 123456 of gs://bucket/secret-path")
        with patch.object(F, "ancestry_codes", side_effect=boom):
            C = run(root, fake_bq(3000))
        row = decision(C)
        self.assertEqual(row["error_category"], "internal_error")
        self.assertEqual(row["error_detail"], "KeyError")
        self.assertIn("bug", row["decision"])
        printed = " ".join(str(v) for _, df, _ in C.tables.values() for v in df.to_numpy().ravel())
        self.assertNotIn("123456", printed, "an exception message must never reach a printed table")
        self.assertNotIn("secret-path", printed)


class BridgePathTests(unittest.TestCase):
    """The two-file path: genotypes from the phased callset, ancestry bridged from FLARE's own output."""

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="v36a-bridge-"))

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_the_bridge_path_runs_on_real_bytes_and_says_so(self):
        C = run(release(self.tmp, 70000, targets_in_lai=False), fake_bq(70000))
        note = C.tables["3"][1].iloc[0]["read_path"]
        self.assertIn("bridged", note, note)
        self.assertIn("shared markers", note)
        self.assertEqual(set(C.tables["1"][1]["agrees"]), {"yes"},
                         "provenance must verify from the phased callset too")
        self.assertTrue(decision(C)["decision"].startswith("FITTED"), decision(C).to_dict())

    def test_markers_that_contradict_each_other_resolve_nobody(self):
        C = run(release(self.tmp, 70000, targets_in_lai=False, contradict=True), fake_bq(70000))
        row = decision(C)
        self.assertTrue(row["decision"].startswith("HOLD"), row["decision"])
        self.assertIn(row["error_category"], ("endpoint_qc_failed", "design_underpowered",
                                              "design_not_estimable"),
                      "contradictory orientation must leave too few resolved people to fit anything")


class RelatednessOnRealBytesTests(unittest.TestCase):
    """Related samples are actually excluded, whatever delimiter the release's manifest happens to use.

    The manifest is rewritten on disk in each format and the whole cell is run against it, so what is checked is
    the exclusion that reaches the analytic sample, not a parser in isolation.
    """

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="v36a-rel-"))
        self.root = release(self.tmp, 5000, related=("0",))
        self.manifest = next(self.root.rglob("flagged_samples.tsv"))

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _excluded(self):
        manifest = A.relatedness_state(lambda: [self.manifest.name], lambda _: self.manifest.read_bytes())
        _, count = A.apply_relatedness(*manifest, np.array([str(i) for i in range(5000)]), np.ones(5000,bool))
        return count

    def test_each_delimiter_excludes_the_same_people(self):
        for name, text in (("tab with a kinship column", "sample_id\tkinship\n0\t0.21\n1\t0.19\n"),
                           ("comma", "sample_id,kinship\n0,0.21\n1,0.19\n"),
                           ("whitespace", "sample_id kinship\n0 0.21\n1  0.19\n"),
                           ("one column", "sample_id\n0\n1\n"),
                           ("no header at all", "0\n1\n")):
            with self.subTest(layout=name):
                self.manifest.write_text(text)
                self.assertEqual(self._excluded(), 2, f"{name}: both flagged samples must be excluded")

    def test_a_manifest_that_cannot_be_read_stops_the_run_instead_of_excluding_nobody(self):
        for name, data in (("not text", b"sample_id\n\x00\x01\n"),
                           ("ragged rows", b"sample_id kinship pair\n1 2\n3 4 5 6\n")):
            with self.subTest(layout=name):
                self.manifest.write_bytes(data)
                C = run(self.root, fake_bq(5000))
                self.assertEqual(decision(C)["error_category"], "relatedness_unresolved",
                                 f"{name}: an unreadable manifest must fail closed")

    def test_a_present_and_empty_manifest_lets_the_run_say_so(self):
        self.manifest.write_text("sample_id\n")
        C = run(self.root, fake_bq(5000))
        self.assertNotIn("related_samples_excluded", C.tables["3"][1].columns)
        self.assertIn("verifiably empty", C.tables["3"][1].iloc[0]["relatedness"])
        self.assertNotEqual(decision(C)["error_category"], "relatedness_unresolved",
                            "an empty list is a fact about the release, not a failure")

    def test_a_missing_manifest_stops_the_run(self):
        self.manifest.unlink()
        self.assertEqual(decision(run(self.root, fake_bq(5000)))["error_category"], "relatedness_unresolved")


class CostTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="v36a-cost-"))

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_the_cost_line_reports_what_the_dry_runs_said(self):
        C = Shown()
        bq = fake_bq(70000)
        inner = bq.qn

        def qn(sql, prms=(), label="", max_gib=None):
            C.CFG["scan_gib"] = round(float(C.CFG.get("scan_gib", 0.0)) + 2.5, 4)
            C.CFG["scan_queries"] = int(C.CFG.get("scan_queries", 0)) + 1
            return inner(sql, prms, label, max_gib)

        bq.qn = qn
        W = SimpleNamespace(load=lambda: {"resources": pd.DataFrame({"uri": ["gs://a-bucket"]})})
        root = release(self.tmp, 70000)
        with patch.dict(sys.modules, {"aou_core": C, "pmcore": bq, "wbres": W}):
            V36A.run_cell({"max_gib": 1, "mount_root": str(root)})
        row = decision(C)
        self.assertEqual(row["queries"], 2)
        self.assertAlmostEqual(row["scanned_gib"], 5.0, places=2)
        self.assertAlmostEqual(row["list_price_usd"], round(5.0 / 1024 * V36A.TIB_USD, 2), places=2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
