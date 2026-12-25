"""Synthetic tests for apoe36: provenance, relatedness, the QC gates, the design gate and the one model.

Run before any commit that touches this topic's code:
    python3 topics/36-apoe-local-ancestry/code/test_synthetic.py
No cloud, no Workbench, no participant data - every array here is generated in this file.
"""
import io
import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import apoe36 as A                                                                          # noqa: E402


def frame(n=6000, effect=0.0, seed=11, carriers=0.28):
    """An analytic frame with a planted ancestry-specific e4 effect, in SD units of the endpoint."""
    rng = np.random.default_rng(seed)
    anc = rng.integers(0, 5, size=(2, n))
    e4 = rng.random((2, n)) < carriers
    groups = ("eas", "amr", "eur", "afr", "sas")                # the release's own index order
    d = pd.DataFrame({"person_id": [str(i) for i in range(n)],
                      "age": rng.uniform(50, 85, n),
                      "gender": rng.choice(["F", "M"], n),
                      "education": rng.choice(["High school", "College", "Graduate", "Not answered"], n),
                      "e2": (rng.random((2, n)) < 0.08).sum(axis=0)})
    for i, g in enumerate(groups):
        d["la_" + g] = (anc == i).sum(axis=0)
        d["e4_" + g] = ((anc == i) & e4).sum(axis=0)
    for k in range(A.N_PCS):
        d[f"pc{k + 1}"] = rng.normal(size=n)
    # The endpoint: an effect carried only by e4 on an AFR background, plus covariate signal and noise.
    y = (effect * d["e4_afr"] + 0.10 * d["pc1"] - 0.004 * (d["age"] - 65) + rng.normal(size=n))
    d["score"] = y * 10.0 + 100.0                               # an arbitrary scale, to prove standardisation
    return d


class ErrorCategoryTests(unittest.TestCase):
    def test_only_allowlisted_categories_are_accepted(self):
        with self.assertRaises(ValueError):
            A.GateStop("something_descriptive_about_the_data")
        self.assertEqual(A.classify_error(A.GateStop("target_absent")), ("target_absent", ""))

    def test_an_unexpected_exception_reports_a_class_name_and_no_message(self):
        cat, detail = A.classify_error(KeyError("person 123456 is missing from the manifest"))
        self.assertEqual(cat, "internal_error")
        self.assertEqual(detail, "KeyError")
        self.assertNotIn("123456", detail)

    def test_an_exotic_exception_is_reported_as_Other(self):
        class Weird(Exception):
            pass
        self.assertEqual(A.classify_error(Weird("gs://bucket/path/to/a/file"))[1], "Other")


class ProvenanceTests(unittest.TestCase):
    @staticmethod
    def _rec(pos, rsid):
        return ["chr19", str(pos), rsid, ".", ".", ".", ".", ".", "GT", b""]

    def test_matching_ids_agree(self):
        recs = {(44908684, "T", "C"): self._rec(44908684, "rs429358"),
                (44908822, "C", "T"): self._rec(44908822, "rs7412")}
        t, bad = A.verify_variants(recs)
        self.assertFalse(bad)
        self.assertEqual(set(t["agrees"]), {"yes"})

    def test_a_file_naming_another_variant_is_a_build_mismatch(self):
        recs = {(44908684, "T", "C"): self._rec(44908684, "rs111111"),
                (44908822, "C", "T"): self._rec(44908822, "rs7412")}
        t, bad = A.verify_variants(recs)
        self.assertTrue(bad)
        self.assertEqual(t.loc[t["variant"].eq("rs429358"), "agrees"].iloc[0], "NO")

    def test_an_unnamed_record_is_allowed_because_the_key_already_matched(self):
        recs = {(44908684, "T", "C"): self._rec(44908684, "."),
                (44908822, "C", "T"): self._rec(44908822, "")}
        self.assertFalse(A.verify_variants(recs)[1])

    def test_a_missing_record_fails(self):
        self.assertTrue(A.verify_variants({})[1])

    def test_the_declared_epsilon_table_matches_the_gate(self):
        e = {r["haplotype"]: (r["rs429358"], r["rs7412"]) for r in A.EPSILON}
        self.assertEqual(e["e4"], ("C", "C"))
        self.assertEqual(e["e2"], ("T", "T"))
        self.assertEqual(e["e3"], ("T", "C"))
        self.assertEqual(e["e1"], ("C", "T"))
        # e4 is ALT at rs429358 (REF T) and REF at rs7412 (REF C): the coding the gate uses.
        p = {r["variant"]: r for r in A.PROVENANCE}
        self.assertEqual((p["rs429358"]["ref"], p["rs429358"]["alt"]), ("T", "C"))
        self.assertEqual((p["rs7412"]["ref"], p["rs7412"]["alt"]), ("C", "T"))


class RelatednessTests(unittest.TestCase):
    def test_no_folder_or_no_flag_file_is_absent_and_stops_the_run(self):
        self.assertEqual(A.relatedness_state(lambda: [], lambda n: b"")[0], "absent")
        self.assertEqual(A.relatedness_state(lambda: ["readme.txt"], lambda n: b"")[0], "absent")
        boom = A.relatedness_state(lambda: (_ for _ in ()).throw(OSError("gone")), lambda n: b"")
        self.assertEqual(boom[0], "absent")
        with self.assertRaises(A.GateStop):
            A.apply_relatedness("absent", set(), np.array(["1"]), np.array([True]))

    def test_a_present_but_empty_list_is_a_fact_about_the_release_not_a_failure(self):
        state, ids = A.relatedness_state(lambda: ["flagged.tsv"], lambda n: b"sample_id\n")
        self.assertEqual((state, ids), ("empty", set()))
        valid, dropped = A.apply_relatedness("empty", ids, np.array(["1", "2"]), np.array([True, True]))
        self.assertEqual((valid.tolist(), dropped), ([True, True], 0))

    def test_a_resolved_list_excludes_its_samples(self):
        state, ids = A.relatedness_state(lambda: ["flagged.tsv"], lambda n: b"sample_id\n7\n9\n")
        self.assertEqual((state, ids), ("resolved", {"7", "9"}))
        who = np.array(["7", "8", "9", "10"])
        valid, dropped = A.apply_relatedness(state, ids, who, np.ones(4, bool))
        self.assertEqual(valid.tolist(), [False, True, False, True])
        self.assertEqual(dropped, 2)

    def test_a_headerless_list_still_yields_its_first_column(self):
        state, ids = A.relatedness_state(lambda: ["flagged.txt"], lambda n: b"7\n9\n")
        self.assertEqual(state, "resolved")
        self.assertEqual(ids, {"7", "9"})

    def test_a_list_in_another_id_space_is_unresolved_not_an_empty_exclusion(self):
        with self.assertRaises(A.GateStop) as cm:
            A.apply_relatedness("resolved", {"AOU_A1", "AOU_A2"}, np.array(["7", "8"]), np.ones(2, bool))
        self.assertEqual(cm.exception.category, "relatedness_unresolved")


class CovariateTests(unittest.TestCase):
    def test_wide_principal_components(self):
        raw = pd.DataFrame({"research_id": ["1", "2"], "pc1": ["0.1", "0.2"], "pc2": ["-0.3", "0.4"]})
        got = A.principal_components(lambda: raw, k=2)
        self.assertEqual(list(got.columns), ["person_id", "pc1", "pc2"])
        self.assertAlmostEqual(got.loc[0, "pc2"], -0.3)

    def test_packed_principal_components(self):
        raw = pd.DataFrame({"research_id": ["1"], "pca_features": ["[0.1, -0.2, 0.3]"]})
        got = A.principal_components(lambda: raw, k=3)
        self.assertEqual(list(got.columns), ["person_id", "pc1", "pc2", "pc3"])
        self.assertAlmostEqual(got.loc[0, "pc3"], 0.3)

    def test_education_keeps_the_earliest_answer_and_keeps_skips_as_a_level(self):
        raw = pd.DataFrame({"person_id": ["1", "1", "2"], "answer": ["College", "Graduate", "PMI: Skip"],
                            "question": ["q"] * 3, "rn": [1, 2, 1]})
        got = A.education_levels(raw).set_index("person_id")["education"]
        self.assertEqual(got["1"], "College")
        self.assertEqual(got["2"], "Not answered")

    def test_covariate_gate_fails_on_thin_coverage(self):
        d = frame(3000)
        ok, _ = A.covariate_qc(d)
        self.assertTrue(ok)
        d.loc[d.index[:2000], "education"] = np.nan
        ok, t = A.covariate_qc(d)
        self.assertFalse(ok)
        self.assertIn("FAIL", set(t["verdict"]))


class EndpointTests(unittest.TestCase):
    def test_a_healthy_score_passes(self):
        self.assertTrue(A.endpoint_qc(frame(3000)["score"])[0])

    def test_a_constant_score_is_not_an_endpoint(self):
        ok, t = A.endpoint_qc(pd.Series([5.0] * 3000))
        self.assertFalse(ok)

    def test_a_short_or_non_finite_score_fails(self):
        self.assertFalse(A.endpoint_qc(pd.Series([1.0, 2.0, 3.0]))[0])
        s = frame(3000)["score"].copy()
        s.iloc[0] = np.inf
        self.assertFalse(A.endpoint_qc(s)[0])

    def test_a_heaped_score_fails(self):
        s = pd.Series([1.0] * 2000 + list(np.random.default_rng(1).normal(size=1500)))
        self.assertFalse(A.endpoint_qc(s)[0])


class DesignAndModelTests(unittest.TestCase):
    def test_the_gate_passes_a_large_balanced_design_and_reports_power(self):
        # 20,000 rows lands at 0.1003 SD, a hair OVER the ceiling: on a balanced synthetic design this adjusted
        # model needs something over 20,000 analytic rows before it can see 0.10 SD. That is recorded in
        # PROTOCOL.md because the real intersection is not far above it.
        ok, t, mde = A.design_gate(frame(40000))
        self.assertTrue(ok, t.to_string())
        self.assertLessEqual(mde, A.MDE_CEILING)
        self.assertIn("power at the plausible effect of 0.075 SD", " ".join(t["requirement"]))

    def test_the_gate_fails_a_small_sample_without_computing_anything(self):
        ok, t, mde = A.design_gate(frame(500))
        self.assertFalse(ok)
        self.assertIsNone(mde, "no MDE should be computed once a floor has already failed")

    def test_the_gate_refuses_when_a_contrast_group_has_too_few_carriers(self):
        d = frame(20000)
        d["e4_afr"] = 0
        ok, t, _ = A.design_gate(d)
        self.assertFalse(ok)

    def test_the_gate_refuses_an_inestimable_contrast(self):
        d = frame(20000)
        d["e4_afr"] = d["e4_eur"]                   # perfectly collinear: the difference is not identified
        ok, _, _ = A.design_gate(d)
        self.assertFalse(ok)

    def test_the_model_recovers_a_planted_effect_in_sd_units(self):
        # y was built with 0.2 SD per e4 allele on an AFR background, on a score scaled by 10 and shifted by 100.
        d = frame(20000, effect=0.2, seed=5)
        t, se = A.fit(d, d["score"].to_numpy(float))
        row = t.loc[t["role"].eq("primary")].iloc[0]
        # Within three standard errors of the truth: a fixed tolerance tighter than the standard error would be a
        # test of the seed, not of the estimator.
        self.assertLess(abs(row["estimate_sd"] - 0.2), 3 * se, t.to_string())
        self.assertLessEqual(row["ci95_low"], 0.2)
        self.assertGreaterEqual(row["ci95_high"], 0.2)
        self.assertGreater(se, 0)

    def test_a_null_effect_is_not_significant_and_secondaries_are_holm_adjusted(self):
        d = frame(20000, effect=0.0, seed=9)
        t, _ = A.fit(d, d["score"].to_numpy(float))
        primary = t.loc[t["role"].eq("primary")].iloc[0]
        self.assertGreater(primary["p"], 0.01)
        sec = t.loc[t["role"].eq("secondary")]
        self.assertEqual(len(sec), len(A.SECONDARY))
        self.assertTrue((sec["p_holm"] >= sec["p"]).all(), "Holm cannot make a p-value smaller")
        self.assertTrue(pd.isna(primary.get("p_holm", np.nan)), "the primary contrast is not adjusted")

    def test_estimates_are_scale_free(self):
        d = frame(8000, effect=0.15, seed=4)
        a, _ = A.fit(d, d["score"].to_numpy(float))
        b, _ = A.fit(d, d["score"].to_numpy(float) * 7.0 - 3.0)
        self.assertAlmostEqual(a.loc[0, "estimate_sd"], b.loc[0, "estimate_sd"], places=6)

    def test_the_model_refuses_a_degenerate_endpoint(self):
        d = frame(3000)
        with self.assertRaises(A.GateStop):
            A.fit(d, np.full(len(d), 4.0))

    def test_power_is_monotone_and_bounded(self):
        self.assertAlmostEqual(A.power_at(0.0, 0.01), A.ALPHA, places=3)
        self.assertGreater(A.power_at(0.2, 0.05), A.power_at(0.1, 0.05))
        self.assertLessEqual(A.power_at(10.0, 0.01), 1.0)
        self.assertEqual(A.power_at(0.1, 0.0), 0.0)


class EpsilonTests(unittest.TestCase):
    """Calling the epsilon haplotypes off read_gene's arrays. Shapes are [SNP, haplotype, sample]."""

    @staticmethod
    def _g(c, t):
        return np.array([c, t], dtype=np.int8)

    def test_the_four_haplotypes_are_called_from_the_two_alts(self):
        # haplotype columns: e3, e4, e2, e1
        g = self._g([[0, 1, 0, 1], [0, 0, 0, 0]], [[0, 0, 1, 1], [0, 0, 0, 0]])
        a = np.zeros_like(g)
        valid, anc, e4, e2 = A.epsilon(g, a)
        np.testing.assert_array_equal(e4[0], [False, True, False, False])
        np.testing.assert_array_equal(e2[0], [False, False, True, False])
        self.assertFalse(valid[3], "an e1 haplotype is excluded, not counted as e4 and e2 at once")
        np.testing.assert_array_equal(valid[:3], [True, True, True])

    def test_an_uncalled_or_unphased_genotype_invalidates_the_person_not_just_the_haplotype(self):
        g = self._g([[0, 0], [-1, 0]], [[0, 0], [0, 0]])
        valid, _, _, _ = A.epsilon(g, np.zeros_like(g))
        self.assertFalse(valid[0], "one unreadable haplotype means an unknown dose, not a dose of zero")
        self.assertTrue(valid[1])

    def test_an_ancestry_switch_between_the_two_variants_invalidates_the_haplotype(self):
        g = self._g([[0, 0], [0, 0]], [[0, 0], [0, 0]])
        a = np.array([[[3, 3], [3, 3]], [[2, 3], [3, 3]]], dtype=np.int8)   # person 0 switches on haplotype 1
        valid, _, _, _ = A.epsilon(g, a)
        np.testing.assert_array_equal(valid, [False, True])

    def test_an_uncalled_ancestry_invalidates_the_haplotype(self):
        g = self._g([[0, 0], [0, 0]], [[0, 0], [0, 0]])
        a = np.array([[[-1, 3], [3, 3]], [[-1, 3], [3, 3]]], dtype=np.int8)
        valid, _, _, _ = A.epsilon(g, a)
        np.testing.assert_array_equal(valid, [False, True])


class _Reader:
    """The smallest thing that answers fetch and calls the way flare37 does, for the filtering tests.

    The real reader is exercised against real BGZF bytes in tests/test_flare37_contract.py; what is under test
    here is apoe36's own filtering, which is about which records it is willing to use."""

    def __init__(self, records, n):
        self.records, self.n = records, n

    def fetch(self, vcf, chrom, lo, hi, size=None, max_records=200):
        got = [r for r in self.records if lo <= int(r[1]) <= hi]
        if len(got) > max_records:
            raise ValueError("denser than the cap")
        return got

    def calls(self, record, alt, n_samples, ancestry=True):
        cells = record[9].split(b"\t")
        g = np.array([[int(c.decode().split(":")[0].split("|")[k]) for c in cells] for k in (0, 1)], dtype=np.int8)
        a = np.zeros_like(g) if not ancestry else np.array(
            [[int(c.decode().split(":")[k + 1]) for c in cells] for k in (0, 1)], dtype=np.int8)
        return np.concatenate([g, a])


def _rec(pos, ref, alt, cells, fmt="GT:AN1:AN2"):
    return ["chr19", str(pos), ".", ref, alt, ".", "PASS", ".", fmt, "\t".join(cells).encode()]


class WindowMarkerTests(unittest.TestCase):
    N = 4
    CELLS = ["0|1:3:3"] * 4

    def test_the_exact_variants_are_never_used_as_bridge_markers(self):
        recs = [_rec(A.APOE_SNPS[0][1], "T", "C", self.CELLS), _rec(A.APOE_SNPS[0][1] - 50, "A", "G", self.CELLS)]
        got = A.window_markers(_Reader(recs, self.N), "v", self.N, True)
        self.assertEqual(sorted(got), [A.APOE_SNPS[0][1] - 50],
                         "a bridge built on the variant being measured would be circular")

    def test_two_records_at_one_position_leave_neither(self):
        p = A.APOE_SNPS[0][1] - 60
        got = A.window_markers(_Reader([_rec(p, "A", "G", self.CELLS), _rec(p, "A", "T", self.CELLS)], self.N),
                               "v", self.N, True)
        self.assertEqual(got, {}, "which record is the marker cannot be guessed at")

    def test_indels_and_multiallelic_records_are_left_out(self):
        p = A.APOE_SNPS[0][1] - 70
        recs = [_rec(p, "AT", "G", self.CELLS), _rec(p + 1, "A", "G,T", self.CELLS),
                _rec(p + 2, "A", "GG", self.CELLS), _rec(p + 3, "A", "G", self.CELLS)]
        got = A.window_markers(_Reader(recs, self.N), "v", self.N, True)
        self.assertEqual(sorted(got), [p + 3], "only a biallelic SNV orients a haplotype unambiguously")

    def test_a_window_denser_than_the_cap_is_refused_rather_than_truncated(self):
        recs = [_rec(A.APOE_SNPS[0][1] - 1000 + i, "A", "G", self.CELLS) for i in range(A.WINDOW_CAP + 2)]
        with self.assertRaises(ValueError):
            A.window_markers(_Reader(recs, self.N), "v", self.N, True)


class BridgeTests(unittest.TestCase):
    """Orientation across flanking markers: both sides must speak, and they must not contradict each other."""

    L, R = A.APOE_SNPS[0][1] - 300, A.APOE_SNPS[1][1] + 300

    @staticmethod
    def _m(g1, g2):
        n = len(g1)
        return (np.array(g1, dtype=np.int8), np.array(g2, dtype=np.int8),
                np.full(n, 3, dtype=np.int8), np.full(n, 3, dtype=np.int8))

    def test_matching_order_on_both_sides_keeps_the_order(self):
        am = {self.L: self._m([0, 1], [1, 0]), self.R: self._m([0, 1], [1, 0])}
        direction, detail = A.bridge(am, dict(am))
        np.testing.assert_array_equal(direction, [1, 1])
        self.assertEqual(detail["shared_markers_each_side"], (1, 1))

    def test_a_swapped_file_is_detected_as_swapped(self):
        am = {self.L: self._m([0, 1], [1, 0]), self.R: self._m([0, 1], [1, 0])}
        pm = {self.L: self._m([1, 0], [0, 1]), self.R: self._m([1, 0], [0, 1])}
        direction, _ = A.bridge(am, pm)
        np.testing.assert_array_equal(direction, [-1, -1])

    def test_sides_that_contradict_each_other_resolve_nobody(self):
        am = {self.L: self._m([0, 0], [1, 1]), self.R: self._m([0, 0], [1, 1])}
        pm = {self.L: self._m([0, 0], [1, 1]), self.R: self._m([1, 1], [0, 0])}
        direction, _ = A.bridge(am, pm)
        np.testing.assert_array_equal(direction, [0, 0], "a majority vote would invent a phase")

    def test_a_homozygous_marker_carries_no_orientation_so_one_silent_side_is_not_enough(self):
        am = {self.L: self._m([0, 0], [1, 1]), self.R: self._m([1, 1], [1, 1])}
        pm = {self.L: self._m([0, 0], [1, 1]), self.R: self._m([1, 1], [1, 1])}
        direction, _ = A.bridge(am, pm)
        np.testing.assert_array_equal(direction, [0, 0], "the right side is homozygous and says nothing")

    def test_no_shared_marker_on_one_side_is_refused(self):
        am = {self.L: self._m([0, 1], [1, 0])}
        with self.assertRaises(A.GateStop) as caught:
            A.bridge(am, dict(am))
        self.assertEqual(caught.exception.args[0], "phase_bridge_unavailable")

    def test_combine_reorders_the_phased_haplotypes_and_takes_ancestry_from_flare(self):
        am = {self.L: (np.array([0, 0], np.int8), np.array([1, 1], np.int8),
                       np.array([3, 3], np.int8), np.array([2, 2], np.int8)),
              self.R: (np.array([0, 0], np.int8), np.array([1, 1], np.int8),
                       np.array([3, 3], np.int8), np.array([2, 2], np.int8))}
        g = np.array([[[1, 1], [0, 0]], [[0, 0], [0, 0]]], dtype=np.int8)   # e4 on haplotype 1 for both people
        valid, anc, e4, e2 = A.combine(g, am, np.array([1, -1], dtype=np.int8))
        self.assertTrue(valid.all())
        np.testing.assert_array_equal(e4[:, 0], [True, False], "person 0 keeps the order it was read in")
        np.testing.assert_array_equal(e4[:, 1], [False, True], "person 1 is swapped onto FLARE's order")
        np.testing.assert_array_equal(anc, [[3, 3], [2, 2]], "ancestry is FLARE's, not the phased callset's")

    def test_an_unresolved_person_is_dropped_by_combine(self):
        am = {self.L: (np.array([0], np.int8), np.array([1], np.int8),
                       np.array([3], np.int8), np.array([3], np.int8)),
              self.R: (np.array([0], np.int8), np.array([1], np.int8),
                       np.array([3], np.int8), np.array([3], np.int8))}
        g = np.array([[[1], [0]], [[0], [0]]], dtype=np.int8)
        valid, _, _, _ = A.combine(g, am, np.array([0], dtype=np.int8))
        self.assertFalse(valid.any(), "an unknown orientation is an unknown dose")

    def test_an_ancestry_switch_across_the_window_drops_the_person(self):
        am = {self.L: (np.array([0], np.int8), np.array([1], np.int8),
                       np.array([3], np.int8), np.array([3], np.int8)),
              self.R: (np.array([0], np.int8), np.array([1], np.int8),
                       np.array([2], np.int8), np.array([3], np.int8))}
        g = np.array([[[1], [0]], [[0], [0]]], dtype=np.int8)
        valid, _, _, _ = A.combine(g, am, np.array([1], dtype=np.int8))
        self.assertFalse(valid.any(), "the nearest marker each side must agree about the locus")


class ManifestParsingTests(unittest.TestCase):
    """The relatedness manifest is parsed, never sniffed, and anything unreadable fails closed.

    This is the topic-local adapter the association cell uses in place of flare37.related_samples, which sniffs its
    delimiter and on a one-column list returns a column name as a sample ID. The adapter exists so that topic 36
    depends on nothing unmerged; the shared reader is not touched from this branch.
    """

    @staticmethod
    def _state(raw):
        return A.relatedness_state(lambda: ["flagged_samples.tsv"], lambda name: raw)

    def test_a_tab_separated_manifest_with_a_header(self):
        self.assertEqual(self._state(b"sample_id\tkinship\n0\t0.21\n1\t0.19\n"), ("resolved", {"0", "1"}))

    def test_a_comma_separated_manifest_with_a_header(self):
        self.assertEqual(self._state(b"sample_id,kinship\n0,0.21\n1,0.19\n"), ("resolved", {"0", "1"}))

    def test_a_whitespace_separated_manifest_with_a_header(self):
        # The branch that used to be wrong: with no tab and no comma this fell through to the single-column
        # reader, which would have made "sample_id kinship" one column name and then an ID in its own right.
        self.assertEqual(self._state(b"sample_id kinship\n0 0.21\n1  0.19\n"), ("resolved", {"0", "1"}))

    def test_a_single_column_list_with_a_header(self):
        self.assertEqual(self._state(b"sample_id\n0\n1\n"), ("resolved", {"0", "1"}))

    def test_a_headerless_list_keeps_its_first_line_as_an_id(self):
        state, ids = self._state(b"0\n1\n2\n")
        self.assertEqual((state, ids), ("resolved", {"0", "1", "2"}),
                         "with no header the first line is a sample ID, not a column name to discard")

    def test_the_id_column_is_found_whatever_it_is_called(self):
        for header in (b"research_id", b"person_id", b"SAMPLE_ID", b"s_sample_id"):
            with self.subTest(header=header):
                self.assertEqual(self._state(header + b"\n7\n"), ("resolved", {"7"}))

    def test_a_present_but_empty_manifest_is_empty_not_unresolved(self):
        for raw in (b"", b"sample_id\n", b"\n\n"):
            with self.subTest(raw=raw):
                self.assertEqual(self._state(raw), ("empty", set()))

    def test_bytes_that_are_not_text_fail_closed(self):
        for raw in (b"sample_id\n\x00\x01\n", b"\xff\xfe\x00s", b"\x89PNG\r\n\x1a\n"):
            with self.subTest(raw=raw[:8]):
                with self.assertRaises(A.GateStop) as caught:
                    self._state(raw)
                self.assertEqual(caught.exception.args[0], "relatedness_unresolved")

    def test_a_ragged_table_fails_closed_rather_than_reading_as_empty(self):
        # The dangerous failure is not a crash, it is a frame with no columns: relatedness_state would call that a
        # verified-empty list and the run would proceed having excluded nobody.
        with self.assertRaises(A.GateStop) as caught:
            self._state(b"sample_id kinship pair\n1 2\n3 4 5 6\n")
        self.assertEqual(caught.exception.args[0], "relatedness_unresolved")

    def test_a_manifest_that_resolves_actually_removes_those_people(self):
        who = np.array(["0", "1", "2", "3"])
        valid = np.ones(4, dtype=bool)
        kept, dropped = A.apply_relatedness("resolved", {"1", "3"}, who, valid)
        np.testing.assert_array_equal(kept, [True, False, True, False])
        self.assertEqual(dropped, 2, "the count of exclusions is reported, not assumed")

    def test_no_state_lets_the_run_proceed_without_resolving_relatedness(self):
        with self.assertRaises(A.GateStop):
            A.apply_relatedness("absent", set(), np.array(["0"]), np.ones(1, dtype=bool))
        with self.assertRaises(A.GateStop):      # non-empty manifest naming nobody in the cohort
            A.apply_relatedness("resolved", {"OTHER_SPACE"}, np.array(["0"]), np.ones(1, dtype=bool))


class AuditRegressionTests(unittest.TestCase):
    def test_all_five_prespecified_sensitivities_can_fit(self):
        d = frame(n=100000)
        rng = np.random.default_rng(2026)
        for i in range(11,21): d[f"pc{i}"] = rng.normal(size=len(d))
        primary = d.iloc[100:].copy()
        result = A.sensitivity_results(primary,d,True)
        self.assertEqual(len(result),5)
        self.assertTrue(result.decision.eq("FITTED sensitivity").all(), result.decision.tolist())
        self.assertTrue(result.estimate_sd.notna().all())
        self.assertNotIn("person_id",result.columns)

    def test_invalid_nonbinary_allele_never_becomes_ref(self):
        r = _rec(A.APOE_SNPS[0][1], "T", "C", ["0|2:3:3","0/1:3:3","0|1:3:3"])
        g1,g2,_,_ = A.strict_calls(r, 3, True)
        self.assertEqual(g1.tolist(), [-1,-1,0])
        self.assertEqual(g2.tolist(), [-1,-1,1])

    def test_pc_gap_cannot_be_renumbered(self):
        d = pd.DataFrame({"research_id":["1"],"pc1":["1"],"pc3":["2"]})
        with self.assertRaises(A.GateStop):
            A.principal_components(lambda:d,k=2)

    def test_marker_allele_metadata_tracks_the_exact_site(self):
        p = A.APOE_SNPS[0][1]-300
        keys = {}
        A.window_markers(_Reader([_rec(p,"A","G",["0|1:3:3"])],1),
                         "fake",1,True,allele_keys=keys)
        self.assertEqual(keys[p],("A","G"))

if __name__ == "__main__":
    unittest.main(verbosity=2)
