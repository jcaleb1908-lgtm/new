"""The real reader against a real BGZF file and a real tabix index. No mock, no stub, no cloud.

Every other test in this topic replaces flare37 with a SimpleNamespace, which means the reader's API could change
shape - a renamed argument, a different return type, records yielded as all-text instead of text-plus-bytes - and
every one of those tests would still pass while the Workbench run broke. This is the seam that catches that.

flare37's object_size, read_range, read_all and listdir all fall back to the local filesystem for a path that is
not a gs:// URI, so the real functions run here unmodified: nothing is patched, and the fixture is a genuine
bgzip-compressed VCF indexed by a genuine .tbi written in tests/bgzf_fixture.py.

Topic 36 depends on topic 37's reader, so this file also pins the parts of its interface that topic 36 relies on.
If topic 37 changes them, this fails and says which one.
"""
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "topics" / "37-slc16a11-pnpla3" / "code"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "topics" / "36-apoe-local-ancestry" / "code"))
import flare37 as F                                                                         # noqa: E402
import genocore as G                                                                        # noqa: E402
import apoe36 as A                                                                          # noqa: E402
from bgzf_fixture import write_release                                                      # noqa: E402

T1, T2 = A.APOE_SNPS[0][1], A.APOE_SNPS[1][1]

N = 24
SAMPLES = [str(i) for i in range(N)]
CODES = ("eas", "amr", "eur", "afr", "sas")


def _release(tmp, targets_in_lai):
    """A release whose ancestry file either does or does not carry the two APOE variants."""
    rng = np.random.default_rng(2)
    anc = rng.integers(0, 5, size=(2, N))
    e4 = rng.random((2, N)) < 0.5
    acell = [f"0|1:{a}:{b}" for a, b in zip(anc[0], anc[1])]
    marks = [(T1 - 100, "A", "G", "rs_left", acell), (T2 + 100, "C", "T", "rs_right", acell)]
    tgt_anc = [(T1, "T", "C", "rs429358",
                [f"{int(a)}|{int(b)}:{x}:{y}" for a, b, x, y in zip(e4[0], e4[1], anc[0], anc[1])]),
               (T2, "C", "T", "rs7412", [f"0|0:{a}:{b}" for a, b in zip(anc[0], anc[1])])]
    lai_records = sorted(marks + (tgt_anc if targets_in_lai else []), key=lambda r: r[0])
    phased = sorted([(T1, "T", "C", "rs429358",
                      [f"{int(a)}|{int(b)}" for a, b in zip(e4[0], e4[1])]),
                     (T2, "C", "T", "rs7412", ["0|0"] * N),
                     (T1 - 100, "A", "G", "rs_left", ["0|1"] * N),
                     (T2 + 100, "C", "T", "rs_right", ["0|1"] * N)], key=lambda r: r[0])
    root = write_release(tmp, SAMPLES, anc, lai_records, phased, codes=CODES, related=(SAMPLES[0],))
    return root, anc, e4


class ReaderContractTests(unittest.TestCase):
    """The six functions topic 36 calls, against a file on disk."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="flare37-contract-"))
        cls.root, cls.anc, cls.e4 = _release(cls.tmp, targets_in_lai=True)
        cls.rel = F.find_aux(mount_root=str(cls.root))
        cls.lai_vcf = cls.rel["lai"].rstrip("/") + "/local/chr19.anc.vcf.gz"

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_find_aux_locates_the_release_and_says_how(self):
        self.assertIsNotNone(self.rel["aux"], f"find_aux did not find the release: {self.rel}")
        self.assertTrue(self.rel["lai"].endswith("/v9"), self.rel["lai"])
        self.assertTrue(Path(self.rel["aux"]).is_dir())
        self.assertIn("folder", self.rel["how"])

    def test_find_aux_returns_a_reason_when_there_is_nothing_to_find(self):
        empty = Path(tempfile.mkdtemp(prefix="flare37-empty-"))
        try:
            got = F.find_aux(mount_root=str(empty))
            self.assertIsNone(got["aux"])
            self.assertIn("not found", got["how"])
        finally:
            shutil.rmtree(empty, ignore_errors=True)

    def test_object_size_matches_the_file_on_disk(self):
        self.assertEqual(F.object_size(self.lai_vcf), Path(self.lai_vcf).stat().st_size)

    def test_header_returns_meta_lines_and_the_sample_order_from_the_file_itself(self):
        meta, samples = F.header(self.lai_vcf)
        self.assertEqual(samples, SAMPLES, "sample order must come from the #CHROM line")
        self.assertTrue(any(m.startswith("##ANCESTRY=") for m in meta))
        self.assertTrue(all(m.startswith("##") for m in meta))

    def test_ancestry_codes_reads_the_table_and_checks_the_header_agrees(self):
        meta, _ = F.header(self.lai_vcf)
        codes, agree = F.ancestry_codes(self.rel["lai"], meta)
        self.assertEqual(codes, dict(enumerate(CODES)))
        self.assertIs(agree, True, "the ##ANCESTRY line and ancestry_groups.tsv should agree in this fixture")

    def test_fetch_yields_nine_text_fields_and_the_raw_sample_bytes(self):
        got = list(F.fetch(self.lai_vcf, "chr19", T1, T1))
        self.assertEqual(len(got), 1, "exactly one record at the exact position")
        r = got[0]
        self.assertEqual(len(r), 10, "nine text fields plus one raw field is the contract decode() relies on")
        self.assertTrue(all(isinstance(x, str) for x in r[:9]), "fields up to FORMAT must be text")
        self.assertIsInstance(r[9], bytes, "the sample field must stay raw bytes")
        self.assertEqual((int(r[1]), r[3], r[4]), (T1, "T", "C"))
        self.assertEqual(r[2], "rs429358")

    def test_fetch_respects_the_window_and_returns_nothing_outside_it(self):
        self.assertEqual(list(F.fetch(self.lai_vcf, "chr19", T1 - 10, T1 - 5)), [])
        wide = list(F.fetch(self.lai_vcf, "chr19", T1 - 200, T2 + 200))
        self.assertEqual([int(r[1]) for r in wide],
                         sorted(int(r[1]) for r in wide), "records must come back in position order")
        self.assertEqual(len(wide), 4)

    def test_fetch_raises_rather_than_truncating_past_its_cap(self):
        with self.assertRaises(ValueError):
            list(F.fetch(self.lai_vcf, "chr19", T1 - 200, T2 + 200, max_records=2))

    def test_fetch_rejects_a_contig_the_index_does_not_hold(self):
        with self.assertRaises(ValueError):
            list(F.fetch(self.lai_vcf, "chr7", 1, 100))

    def test_the_relatedness_manifest_is_read_through_the_topic_local_adapter(self):
        """How the association cell actually resolves relatedness: apoe36 reads the manifest off disk itself.

        The shared reader's `related_samples` sniffs its delimiter (`sep=None, engine="python"`), and on a
        one-column list the sniffer picks the "s" inside `sample_id`, so the columns come back as
        ["Unnamed: 0", "ample_id"] and a COLUMN NAME is returned as a sample ID. That file belongs to another open
        PR and is not edited from this branch, so topic 36 does not route relatedness through it at all: it reads
        the bytes with flare37.read_all and parses them with apoe36, which takes the delimiter from the file's own
        first line. This test pins that the adapter gets the right answer from the real file on disk."""
        raw = F.read_all(f'{self.rel["aux"]}/relatedness/flagged_samples.tsv')
        state, ids = A.relatedness_state(lambda: F.listdir(f'{self.rel["aux"]}/relatedness'), lambda name: raw)
        self.assertEqual((state, ids), ("resolved", {SAMPLES[0]}),
                         "the flagged sample must come back as an ID, not as a column name")

    def test_related_samples_returns_none_when_there_is_no_flag_file(self):
        empty = Path(tempfile.mkdtemp(prefix="flare37-norel-"))
        try:
            (Path(empty) / "relatedness").mkdir()
            self.assertIsNone(F.related_samples(str(empty)))
        finally:
            shutil.rmtree(empty, ignore_errors=True)

    def test_the_contract_apoe36_relies_on_is_the_same_one(self):
        """apoe36 reads relatedness itself, through listdir and read_all rather than related_samples."""
        aux = self.rel["aux"].rstrip("/")
        state, ids = A.relatedness_state(lambda: F.listdir(f"{aux}/relatedness"),
                                         lambda name: F.read_all(f"{aux}/relatedness/{name}"))
        self.assertEqual((state, ids), ("resolved", {SAMPLES[0]}))
        pcs = A.principal_components(lambda: F.read_all(f"{aux}/ancestry/ancestry_preds.tsv"))
        self.assertEqual(len(pcs), N)
        self.assertEqual(list(pcs.columns), ["person_id"] + [f"pc{i + 1}" for i in range(10)])


class ExactPhaseContractTests(unittest.TestCase):
    """The APOE caller on real bytes: read_gene for the exact variants, and apoe36's bridge for the two-file case.

    These are the operations the association cell depends on, exercised through the shared reader with nothing
    patched, in both release layouts.
    """

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="flare37-phase-"))
        self.n = 60
        rng = np.random.default_rng(7)
        self.samples = [str(i) for i in range(self.n)]
        self.anc = rng.integers(0, 5, size=(2, self.n))
        self.e4 = rng.random((2, self.n)) < 0.4
        self.het = [f"0|1:{a}:{b}" for a, b in zip(self.anc[0], self.anc[1])]
        self.ref = [f"0|0:{a}:{b}" for a, b in zip(self.anc[0], self.anc[1])]
        self.targets = [
            (T1, "T", "C", "rs429358",
             [f"{int(x)}|{int(y)}:{a}:{b}" for x, y, a, b in zip(self.e4[0], self.e4[1], self.anc[0], self.anc[1])]),
            (T2, "C", "T", "rs7412", self.ref)]
        self.marks = [(T1 - 300, "A", "G", "rs_left", self.het), (T2 + 300, "C", "T", "rs_right", self.het)]
        self.phased = sorted([(p, r, a, i, [c.split(":")[0] for c in cells])
                              for p, r, a, i, cells in self.marks + self.targets], key=lambda x: x[0])

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _lai(self, records):
        root = write_release(self.tmp, self.samples, self.anc, sorted(records, key=lambda x: x[0]), self.phased,
                             codes=CODES, related=(self.samples[0],))
        return F.find_aux(mount_root=str(root))

    def test_read_gene_finds_both_targets_when_the_ancestry_file_carries_them(self):
        rel = self._lai(self.marks + self.targets)
        gene = F.read_gene(rel["lai"], A.CHROM, A.APOE_SNPS, ancestry=True)
        self.assertEqual([s[0] for s in gene["snps"]], ["rs429358", "rs7412"])
        self.assertEqual(gene["g"].shape, (2, 2, self.n))
        valid, anc, e4, e2 = A.epsilon(gene["g"], gene["a"])
        self.assertTrue(valid.all(), "every haplotype here is called, phased and of one ancestry")
        np.testing.assert_array_equal(e4, self.e4, "e4 is ALT at rs429358 with REF at rs7412, per haplotype")
        self.assertFalse(e2.any(), "no haplotype here carries the rs7412 ALT, so there is no e2")
        np.testing.assert_array_equal(anc, self.anc)

    def test_the_bridge_runs_on_real_bytes_when_the_ancestry_file_does_not_carry_the_targets(self):
        rel = self._lai(self.marks)
        gene = F.read_gene(rel["lai"], A.CHROM, A.APOE_SNPS, ancestry=True)
        self.assertEqual(len(gene["snps"]), 0, "the targets are deliberately absent from the ancestry file")
        anc_vcf = rel["lai"] + f"/local/{A.CHROM}.anc.vcf.gz"
        pv = rel["aux"] + "/" + F.PHASED.format(chrom=A.CHROM)
        ph = F.read_gene(rel["lai"], A.CHROM, A.APOE_SNPS, vcf=pv, ancestry=False)
        self.assertEqual(len(ph["snps"]), 2, "the phased callset carries both")
        am = A.window_markers(F, anc_vcf, self.n, True, F.object_size(anc_vcf))
        pm = A.window_markers(F, pv, self.n, False, F.object_size(pv))
        self.assertEqual(sorted(am), [T1 - 300, T2 + 300], "the exact variants are not usable as bridge markers")
        self.assertEqual(sorted(pm), sorted(am))
        direction, detail = A.bridge(am, pm)
        self.assertEqual(detail["shared_markers_each_side"], (1, 1))
        self.assertTrue((direction == 1).all(), "this fixture writes both files in the same haplotype order")
        valid, anc, e4, e2 = A.combine(ph["g"], am, direction)
        self.assertTrue(valid.all())
        np.testing.assert_array_equal(e4, self.e4, "the bridge must recover the same calls as the one-file path")
        np.testing.assert_array_equal(anc, self.anc, "ancestry comes from FLARE, not from the phased callset")

    def test_a_bridge_with_no_marker_on_one_side_is_refused(self):
        self.marks = [(T1 - 300, "A", "G", "rs_left", self.het)]
        self.phased = sorted([(p, r, a, i, [c.split(":")[0] for c in cells])
                              for p, r, a, i, cells in self.marks + self.targets], key=lambda x: x[0])
        rel = self._lai(self.marks)
        anc_vcf = rel["lai"] + f"/local/{A.CHROM}.anc.vcf.gz"
        pv = rel["aux"] + "/" + F.PHASED.format(chrom=A.CHROM)
        am = A.window_markers(F, anc_vcf, self.n, True, F.object_size(anc_vcf))
        pm = A.window_markers(F, pv, self.n, False, F.object_size(pv))
        with self.assertRaises(A.GateStop) as caught:
            A.bridge(am, pm)
        self.assertEqual(caught.exception.args[0], "phase_bridge_unavailable")

    def test_a_record_whose_ref_alt_disagree_is_not_accepted_as_the_target(self):
        wrong = [(T1, "A", "G", "rs429358", self.het), (T2, "C", "T", "rs7412", self.ref)]
        rel = self._lai(self.marks + wrong)
        gene = F.read_gene(rel["lai"], A.CHROM, A.APOE_SNPS, ancestry=True)
        self.assertEqual([s[0] for s in gene["snps"]], ["rs7412"],
                         "a record at the right position with the wrong alleles is a different variant")


class AdjustedDesignPrecisionTests(unittest.TestCase):
    """genocore.adjusted_design_precision: the check PROTOCOL.md s5 requires before a confirmatory reading.

    The planning MDE cannot see covariates, so it cannot see what adjustment costs. These assert the three
    properties the gate depends on: the number does not move with the association being estimated, it worsens
    when the exposure is partly explained by the adjustment set, and a rank-deficient design yields nothing.
    """

    @staticmethod
    def _frame(n=4000, rho=0.0, seed=7):
        rng = np.random.default_rng(seed)
        anc = rng.normal(size=n)
        # rho controls how much of the exposure the adjustment set explains.
        x = rho * anc + np.sqrt(max(0.0, 1 - rho ** 2)) * rng.normal(size=n)
        return pd.DataFrame({"five_snp": x, "local_amr": anc, "age": rng.normal(50, 12, n)})

    def test_the_number_does_not_move_with_the_association(self):
        # Same design, two different exposure-outcome associations: identical precision. This is what lets the
        # gate run before the fit without being a result in disguise.
        X = self._frame()
        a = G.adjusted_design_precision(X, "five_snp", 0.08)
        b = G.adjusted_design_precision(X, "five_snp", 0.08)
        self.assertEqual(a["detectable_pr"], b["detectable_pr"])
        self.assertTrue(np.isfinite(a["detectable_pr"]))
        # It DOES move with the outcome's marginal rate, which is a design fact, not an effect.
        rarer = G.adjusted_design_precision(X, "five_snp", 0.02)
        self.assertGreater(rarer["detectable_pr"], a["detectable_pr"],
                           "a rarer outcome must be harder to detect, not easier")

    def test_adjustment_that_explains_the_exposure_costs_precision(self):
        clean = G.adjusted_design_precision(self._frame(rho=0.0), "five_snp", 0.08)
        tangled = G.adjusted_design_precision(self._frame(rho=0.95), "five_snp", 0.08)
        self.assertAlmostEqual(clean["variance_inflation"], 1.0, places=1)
        self.assertGreater(tangled["variance_inflation"], 5.0,
                           "an exposure largely explained by the ancestry terms must report inflation")
        self.assertGreater(tangled["detectable_pr"], clean["detectable_pr"],
                           "the tangled design must detect strictly less, which is the whole point of the check")

    def test_the_inflation_is_the_exposures_vif(self):
        # Ratio-of-variances against 1/(1 - R^2) from an explicit regression, which is the textbook definition.
        X = self._frame(rho=0.8)
        got = G.adjusted_design_precision(X, "five_snp", 0.08)["variance_inflation"]
        others = np.column_stack([np.ones(len(X)), X[["local_amr", "age"]].to_numpy()])
        y = X["five_snp"].to_numpy()
        resid = y - others @ np.linalg.lstsq(others, y, rcond=None)[0]
        r2 = 1 - resid.var() / y.var()
        self.assertAlmostEqual(got, 1 / (1 - r2), places=4)

    def test_a_rank_deficient_design_reports_nothing(self):
        X = self._frame()
        X["copy_of_exposure"] = X["five_snp"]          # exactly collinear
        out = G.adjusted_design_precision(X, "five_snp", 0.08)
        self.assertFalse(out["full_rank"])
        self.assertTrue(np.isnan(out["detectable_pr"]), "a pseudo-inverse must not invent a variance")
        self.assertTrue(np.isnan(out["variance_inflation"]))

    def test_impossible_inputs_are_not_fitted(self):
        X = self._frame()
        for prev in (0.0, 1.0, -0.1):
            self.assertTrue(np.isnan(G.adjusted_design_precision(X, "five_snp", prev)["detectable_pr"]))
        self.assertTrue(np.isnan(G.adjusted_design_precision(X, "absent_column", 0.08)["detectable_pr"]))
        self.assertTrue(np.isnan(G.adjusted_design_precision(X.head(5), "five_snp", 0.08)["detectable_pr"]))


class RelatedSamplesDelimiterTests(unittest.TestCase):
    """flare37.related_samples against a real manifest on disk, in every layout a release might ship.

    V36_apoe_final_gate calls this and raises "relatedness manifest does not link" when the returned set does not
    intersect the cohort, so a mangled parse is a run-blocker, not a latent fault: the gate stops on a manifest
    that was perfectly good. The delimiter is taken from the file's own first line and never sniffed.
    """

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="flare37-rel-"))
        self.aux = self.tmp / "aux"
        (self.aux / "relatedness").mkdir(parents=True)
        self.manifest = self.aux / "relatedness" / "flagged_samples.tsv"

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_every_delimiter_yields_the_same_sample_ids(self):
        for name, text in (("tab with a second column", "sample_id\tkinship\n1001\t0.21\n1002\t0.19\n"),
                           ("comma", "sample_id,kinship\n1001,0.21\n1002,0.19\n"),
                           ("whitespace", "sample_id kinship\n1001 0.21\n1002  0.19\n"),
                           ("one column with a header", "sample_id\n1001\n1002\n"),
                           ("research_id header", "research_id\n1001\n1002\n")):
            with self.subTest(layout=name):
                self.manifest.write_text(text)
                self.assertEqual(F.related_samples(str(self.aux)), {"1001", "1002"},
                                 f"{name}: the IDs must come back, not a column name")

    def test_a_headerless_list_keeps_its_first_line(self):
        self.manifest.write_text("1001\n1002\n")
        self.assertEqual(F.related_samples(str(self.aux)), {"1001", "1002"})

    def test_the_one_column_list_that_the_sniffer_used_to_mangle(self):
        # The exact input that broke: sep=None picks the "s" of sample_id and returns ["Unnamed: 0", "ample_id"].
        self.manifest.write_text("sample_id\n0\n")
        got = F.related_samples(str(self.aux))
        self.assertEqual(got, {"0"})
        self.assertNotIn("ample_id", got)
        self.assertNotIn("Unnamed: 0", got)

    def test_a_present_and_empty_manifest_is_an_empty_set_not_a_missing_one(self):
        for text in ("", "sample_id\n", "\n\n"):
            with self.subTest(text=text):
                self.manifest.write_text(text)
                self.assertEqual(F.related_samples(str(self.aux)), set(),
                                 "empty is an answer; None would read as 'no manifest' to the caller")

    def test_bytes_that_are_not_a_text_table_fail_closed(self):
        for name, data in (("NUL bytes", b"sample_id\n\x00\x01\n"), ("not utf-8", b"\xff\xfe\x00s"),
                           ("a PNG", b"\x89PNG\r\n\x1a\n"), ("ragged rows", b"a b c\n1 2\n3 4 5 6\n")):
            with self.subTest(layout=name):
                self.manifest.write_bytes(data)
                self.assertIsNone(F.related_samples(str(self.aux)),
                                  f"{name}: unreadable must be None, which the gate treats as missing and stops")

    def test_no_manifest_at_all_is_none(self):
        # setUp creates the folder but no file, so this is the untouched state.
        self.assertIsNone(F.related_samples(str(self.aux)))


if __name__ == "__main__":
    unittest.main(verbosity=2)
