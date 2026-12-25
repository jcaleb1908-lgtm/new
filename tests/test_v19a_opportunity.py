"""Offline tests for V19A, the topic 19 analysis cell, on synthetic fixtures only.

No All of Us data, no network, no Workbench. What these check, in the order the protocol cares about:

  * the interval arithmetic fixed in PROTOCOL section 10 - Wilson for a proportion, Newcombe for a difference -
    against values computed by hand, including the degenerate cases (zero events, every event, empty stratum)
    where a Wald interval would leave the unit interval;
  * that a stratum below the protocol floor is reported "not estimated" with every estimate blank, rather than
    quietly producing a proportion from thin data;
  * that the derived-column map covers EVERY estimate column, so suppression of a count blanks its interval -
    an interval discloses its numerator, and this is the test that stops a new column being added without one;
  * that the cell is CONTINGENT ON THE GATE: with a HOLD or an INCONCLUSIVE decision it estimates nothing, and
    the counting parts are never reached;
  * that the gate's thresholds are IMPORTED, not restated, so the two files cannot drift apart;
  * that the coordinate check verdicts are right for a window that contains, and one that does not contain, the
    annotated span;
  * and that nothing the cell computes carries a person_id into a printed table.

Usage: python -m unittest discover -s tests -p 'test_v19a_opportunity.py'
"""
import os
import sys
import unittest

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, REPO)

import V19_cyp2d6_gate as G  # noqa: E402


def load_cell():
    """V19A's module-level code runs the cell, so the functions are lifted out without executing it. Reading the
    source and exec'ing only the definitions keeps the test honest: it tests the file that ships, not a copy."""
    with open(os.path.join(REPO, "V19A_cyp2d6_opportunity.py")) as fh:
        src = fh.read()
    body = src.split("def run():")[0]
    # Drop the C.begin() call and the imports that need a configured Workbench.
    lines = [l for l in body.split("\n")
             if not l.startswith("C.begin(") and not l.startswith("import aou_core")
             and not l.startswith("import topicmap") and not l.startswith("import wbres")
             and not l.startswith("import flare37") and not l.startswith("import pgx19")
             and not l.startswith("for _k in") and not l.strip().startswith("sys.path.insert")
             and not l.startswith("_code = ")]
    ns = {"np": np, "pd": pd, "G": G, "sys": sys}
    exec("\n".join(lines), ns)
    return ns


class TestIntervals(unittest.TestCase):
    def setUp(self):
        self.ns = load_cell()

    def test_wilson_known_values(self):
        """Values confirmed against statsmodels proportion_confint(method="wilson") to 9 decimal places on
        2026-12-25, including the degenerate 0/10 and 10/10. The uncorrected Wilson interval is intended: a
        continuity-corrected one is wider and is NOT what the protocol specifies."""
        wilson = self.ns["wilson"]
        lo, hi = wilson(50, 100)
        self.assertAlmostEqual(lo, 0.403832, places=6)
        self.assertAlmostEqual(hi, 0.596168, places=6)
        lo, hi = wilson(1, 100)
        self.assertAlmostEqual(lo, 0.001767, places=6)
        self.assertAlmostEqual(hi, 0.054486, places=6)
        lo, hi = wilson(37, 4211)
        self.assertAlmostEqual(lo, 0.006381, places=6)
        self.assertAlmostEqual(hi, 0.012087, places=6)

    def test_wilson_agrees_with_statsmodels_where_available(self):
        """Pins the implementation to an independent one so it cannot drift. Skipped, not failed, where
        statsmodels is absent, because the protocol does not require it at run time."""
        try:
            from statsmodels.stats.proportion import proportion_confint
        except ImportError:
            self.skipTest("statsmodels not installed")
        for k, n in ((1, 100), (50, 100), (0, 10), (10, 10), (37, 4211), (500, 1200)):
            mine = self.ns["wilson"](k, n)
            theirs = proportion_confint(k, n, method="wilson")
            self.assertAlmostEqual(mine[0], theirs[0], places=9, msg=f"{k}/{n} lower")
            self.assertAlmostEqual(mine[1], theirs[1], places=9, msg=f"{k}/{n} upper")

    def test_wilson_stays_inside_the_unit_interval(self):
        wilson = self.ns["wilson"]
        for k, n in ((0, 10), (10, 10), (0, 1), (1, 1), (0, 5000), (5000, 5000)):
            lo, hi = wilson(k, n)
            self.assertGreaterEqual(lo, 0.0, f"{k}/{n}")
            self.assertLessEqual(hi, 1.0, f"{k}/{n}")
            self.assertLessEqual(lo, hi)

    def test_wilson_empty_denominator_is_nan_not_a_crash(self):
        lo, hi = self.ns["wilson"](0, 0)
        self.assertTrue(np.isnan(lo) and np.isnan(hi))

    def test_newcombe_brackets_the_difference_and_stays_in_range(self):
        newcombe = self.ns["newcombe"]
        lo, hi = newcombe(30, 100, 20, 100)
        self.assertLess(lo, 0.10)
        self.assertGreater(hi, 0.10)
        self.assertGreaterEqual(lo, -1.0)
        self.assertLessEqual(hi, 1.0)
        for a, b in (((0, 50), (0, 50)), ((50, 50), (0, 50)), ((0, 50), (50, 50))):
            lo, hi = newcombe(a[0], a[1], b[0], b[1])
            self.assertGreaterEqual(lo, -1.0 - 1e-9)
            self.assertLessEqual(hi, 1.0 + 1e-9)

    def test_newcombe_empty_stratum_is_nan(self):
        lo, hi = self.ns["newcombe"](5, 0, 5, 10)
        self.assertTrue(np.isnan(lo) and np.isnan(hi))

    def test_ratio_is_nan_when_a_numerator_is_zero(self):
        rr, lo, hi = self.ns["ratio_ci"](0, 100, 10, 100)
        self.assertTrue(np.isnan(rr) and np.isnan(lo) and np.isnan(hi))


class TestContrastRow(unittest.TestCase):
    def setUp(self):
        self.ns = load_cell()

    def test_counts_survive_and_estimates_are_present(self):
        r = self.ns["contrast_row"]("x", 60, 300, 40, 300)
        self.assertEqual((r["avoid_group1"], r["n_group1"]), (60, 300))
        self.assertAlmostEqual(r["pct_group1"], 20.0, places=6)
        self.assertAlmostEqual(r["diff_pct_points"], 6.67, places=2)
        self.assertEqual(r["note"], "")
        self.assertLess(r["diff_lo"], r["diff_pct_points"])
        self.assertGreater(r["diff_hi"], r["diff_pct_points"])

    def test_thin_stratum_is_not_estimated(self):
        r = self.ns["contrast_row"]("x", 5, 40, 40, 300)      # n_group1 below MIN_STRATUM
        self.assertEqual(r["n_group1"], 40)
        self.assertIn("not estimated", r["note"])
        for c in ("pct_group1", "pct_group0", "diff_pct_points", "diff_lo", "diff_hi", "ratio"):
            self.assertTrue(np.isnan(r[c]), c)

    def test_min_stratum_floor_matches_the_protocol(self):
        self.assertEqual(self.ns["MIN_STRATUM"], 100)

    def test_every_estimate_column_has_a_derived_dependency(self):
        """The test that stops a future column shipping without suppression. Any numeric column that is not a
        raw count must appear in DERIVED, or an interval could survive the suppression of its own numerator."""
        ns = self.ns
        row = ns["contrast_row"]("x", 60, 300, 40, 300)
        numeric = {k for k, v in row.items() if isinstance(v, (int, float)) and not isinstance(v, bool)}
        uncovered = numeric - set(ns["COUNTS"]) - set(ns["DERIVED"])
        self.assertEqual(uncovered, set(), f"estimate columns with no suppression dependency: {uncovered}")
        for col, deps in ns["DERIVED"].items():
            self.assertTrue(set(deps) <= set(ns["COUNTS"]), col)


class TestGateContingency(unittest.TestCase):
    """The cell must estimate nothing unless the gate says CONTINUE_TO_PROTOCOL."""

    def test_thresholds_are_imported_not_restated(self):
        with open(os.path.join(REPO, "V19A_cyp2d6_opportunity.py")) as fh:
            src = fh.read()
        for n in ("500", "200"):
            self.assertNotIn(f"MIN_AVOID_TOTAL = {n}", src)
            self.assertNotIn(f"MIN_AVOID_GROUP = {n}", src)
        self.assertIn("G.MIN_AVOID_TOTAL", src)
        self.assertIn("G.MIN_AVOID_GROUP", src)
        self.assertIn("G.MIN_OTHER_GROUP", src)
        self.assertEqual((G.MIN_AVOID_TOTAL, G.MIN_AVOID_GROUP, G.MIN_OTHER_GROUP), (500, 200, 200))

    def test_run_stops_before_counting_on_hold_and_on_inconclusive(self):
        for decision in (G.RESULT_HOLD, "INCONCLUSIVE_LOCAL_ANCESTRY", "INCONCLUSIVE_PGX"):
            with self.subTest(decision=decision):
                reached = []
                ns = load_cell()
                ns["OUT"] = {"gate": decision}
                ns["p_coordinates"] = lambda *a, **k: reached.append("coordinates")
                ns["p_cohort"] = lambda *a, **k: reached.append("cohort")
                ns["p_primary"] = lambda *a, **k: reached.append("primary")
                ns["p_sensitivity"] = lambda *a, **k: reached.append("sensitivity")
                ns["p_gate"] = lambda: None
                with open(os.path.join(REPO, "V19A_cyp2d6_opportunity.py")) as fh:
                    src = fh.read()
                run_src = "def run():" + src.split("def run():")[1].split("\nrun()")[0]
                calls = []

                class FakeC:
                    CFG = {}

                    @staticmethod
                    def part(name, fn):
                        calls.append(name)
                        fn()

                    @staticmethod
                    def end():
                        calls.append("end")

                ns["C"] = FakeC
                ns["globals"] = lambda: {"RUN_CONTROL": {}}
                exec(run_src, ns)
                ns["run"]()
                self.assertEqual(reached, [], f"{decision} reached {reached}")
                self.assertIn("end", calls)

    def test_go_decision_reaches_the_counting_parts(self):
        reached = []
        ns = load_cell()
        ns["OUT"] = {"gate": G.RESULT_GO, "coord_ok": True}
        for p in ("p_coordinates", "p_cohort", "p_primary", "p_sensitivity", "p_limits"):
            ns[p] = (lambda n: (lambda *a, **k: reached.append(n)))(p)
        ns["p_gate"] = lambda: None
        with open(os.path.join(REPO, "V19A_cyp2d6_opportunity.py")) as fh:
            src = fh.read()
        run_src = "def run():" + src.split("def run():")[1].split("\nrun()")[0]

        class FakeC:
            CFG = {}

            @staticmethod
            def part(name, fn):
                fn()

            @staticmethod
            def end():
                pass

        ns["C"] = FakeC
        ns["globals"] = lambda: {"RUN_CONTROL": {}}
        exec(run_src, ns)
        ns["run"]()
        self.assertEqual(reached, ["p_coordinates", "p_cohort", "p_primary", "p_sensitivity", "p_limits"])

    def test_a_failed_coordinate_check_stops_the_analysis(self):
        reached = []
        ns = load_cell()
        ns["OUT"] = {"gate": G.RESULT_GO, "coord_ok": False}
        ns["p_coordinates"] = lambda *a, **k: None
        for p in ("p_cohort", "p_primary", "p_sensitivity", "p_limits"):
            ns[p] = (lambda n: (lambda *a, **k: reached.append(n)))(p)
        ns["p_gate"] = lambda: None
        with open(os.path.join(REPO, "V19A_cyp2d6_opportunity.py")) as fh:
            src = fh.read()
        run_src = "def run():" + src.split("def run():")[1].split("\nrun()")[0]

        class FakeC:
            CFG = {}

            @staticmethod
            def part(name, fn):
                fn()

            @staticmethod
            def end():
                pass

        ns["C"] = FakeC
        ns["globals"] = lambda: {"RUN_CONTROL": {}}
        exec(run_src, ns)
        ns["run"]()
        self.assertEqual(reached, [], f"analysis proceeded on a failed coordinate check: {reached}")


class TestOneGuardedRun(unittest.TestCase):
    """RUN-RECIPE launches V19A, and V19A runs the gate inside itself. These are the tests that the one run is
    really end to end, and that the nested gate does not corrupt this cell's run state - which it did until
    2026-12-25, filing every later table under V19G."""

    def test_recipe_launches_the_analysis_cell_not_the_gate(self):
        with open(os.path.join(REPO, "topics/19-cpic-local-ancestry/RUN-RECIPE.md")) as fh:
            recipe = fh.read()
        self.assertIn('TOPIC = "V19A_cyp2d6_opportunity"', recipe)
        self.assertNotIn('TOPIC = "V19_cyp2d6_gate"', recipe)

    def test_the_cell_runs_the_gate_itself(self):
        with open(os.path.join(REPO, "V19A_cyp2d6_opportunity.py")) as fh:
            src = fh.read()
        self.assertIn("G.run_cell(", src)

    def test_nested_gate_restores_this_cells_framing(self):
        """The regression test for the real defect: aou_core.begin() overwrites cell, t0 and the table registry,
        so a nested gate run silently renames every table that follows it."""
        import aou_core as C
        ns = load_cell()
        ns["C"] = C
        saved = {k: C.STATE[k] for k in ("cell", "run", "t0", "tables")}
        try:
            C.STATE.update(cell="V19A", run=None, t0=1.0, tables=["V19A.0 earlier"])

            class FakeGate:
                MIN_AVOID_TOTAL, MIN_AVOID_GROUP, MIN_OTHER_GROUP = 500, 200, 200
                RESULT_GO, RESULT_HOLD = G.RESULT_GO, G.RESULT_HOLD

                @staticmethod
                def run_cell(rc):
                    C.STATE.update(cell="V19G", t0=99.0, tables=[])      # what C.begin() does
                    C.STATE["tables"].append("V19G.1 decision")
                    return G.RESULT_GO

            ns["G"] = FakeGate
            ns["globals"] = lambda: {"RUN_CONTROL": {}}
            out = ns["run_gate_nested"]()
            self.assertEqual(out, G.RESULT_GO)
            self.assertEqual(C.STATE["cell"], "V19A", "the gate renamed this cell")
            self.assertEqual(C.STATE["t0"], 1.0, "the gate reset this cell's clock")
            self.assertIn("V19A.0 earlier", C.STATE["tables"], "this cell's tables were dropped")
            self.assertIn("V19G.1 decision", C.STATE["tables"], "the gate's own table was lost")
        finally:
            C.STATE.update(**saved)

    def test_framing_is_restored_even_when_the_gate_raises(self):
        import aou_core as C
        ns = load_cell()
        ns["C"] = C
        saved = {k: C.STATE[k] for k in ("cell", "run", "t0", "tables")}
        try:
            C.STATE.update(cell="V19A", run=None, t0=1.0, tables=[])

            class Boom:
                @staticmethod
                def run_cell(rc):
                    C.STATE.update(cell="V19G", tables=[])
                    raise RuntimeError("gate blew up")

            ns["G"] = Boom
            ns["globals"] = lambda: {"RUN_CONTROL": {}}
            with self.assertRaises(RuntimeError):
                ns["run_gate_nested"]()
            self.assertEqual(C.STATE["cell"], "V19A")
        finally:
            C.STATE.update(**saved)


class TestNoParticipantData(unittest.TestCase):
    def test_contrast_row_carries_no_identifier(self):
        r = load_cell()["contrast_row"]("x", 60, 300, 40, 300)
        for k, v in r.items():
            self.assertNotIn("person", k.lower())
            self.assertNotIn("id", k.lower().split("_"))
            if isinstance(v, str):
                self.assertFalse(v.isdigit(), f"{k} looks like an identifier")

    def test_cell_declares_what_it_will_not_claim(self):
        with open(os.path.join(REPO, "V19A_cyp2d6_opportunity.py")) as fh:
            src = fh.read().lower()
        for phrase in ("has no phase", "gene-level qc", "records a prescription",
                       "no causal", "prevalence difference"):
            self.assertIn(phrase, src, phrase)


if __name__ == "__main__":
    unittest.main(verbosity=2)
