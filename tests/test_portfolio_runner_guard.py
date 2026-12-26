"""Synthetic-only main runner preflight. Old stages/IDs must stop before importing any Workbench helpers."""
from pathlib import Path
import re
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
SRC = (ROOT / "RUN_PM_IN_WORKBENCH.py").read_text()

class Guard(unittest.TestCase):
    def stop(self, **kw):
        kw.setdefault("REPO", str(ROOT))
        with self.assertRaises(SystemExit) as err:
            exec(compile(SRC, "RUN_PM_IN_WORKBENCH.py", "exec"), kw)
        self.assertIn("STOPPED", str(err.exception))
    def test_retired(self):
        for stage, topic in [("probe",""), ("counts",""), ("extract",""), ("parked","01"),
                             ("topic","17"), ("topic","V25_ibd_delay"), ("topic","V23_penetrance_counts"),
                             ("topic","03"), ("topic","V36_apoe_counts")]:
            self.stop(STAGE=stage, TOPIC=topic)
    def test_current_needs_scope(self):
        self.stop(STAGE="topic", TOPIC="V19A_cyp2d6_opportunity")
        self.stop(STAGE="topic", TOPIC="V36A_apoe_association", NOTEBOOK="synthetic")
    def test_the_runner_and_design37_name_the_same_version(self):
        """The runner repeats the version string literally; design37 defines it. They have to agree.

        RUN_PM_IN_WORKBENCH.py refuses an unreviewed topic-37 run before sys.path reaches the topic's code, so it
        cannot import DRAFT_VERSION there and carries its own copy. Bump one without the other and the failure is
        a confusing half-refusal: the runner accepts the string, then the cell's reviewer_approved rejects it and
        the fit is skipped with every data gate passing. This fails loudly instead.
        """
        sys.path.insert(0, str(ROOT / "topics" / "37-slc16a11-pnpla3" / "code"))
        import design37
        found = re.findall(r'V37_PROTOCOL_VERSION"\) != "([^"]+)"', SRC)
        self.assertEqual(len(found), 1, f"expected exactly one version literal in the runner, found {found}")
        self.assertEqual(found[0], design37.DRAFT_VERSION,
                         "the runner's version literal and design37.DRAFT_VERSION have drifted apart")
        guide = (ROOT / "topics" / "37-slc16a11-pnpla3" / "RUN-GUIDE.md").read_text()
        self.assertIn(design37.DRAFT_VERSION, guide, "RUN-GUIDE.md names a different version than the code enforces")
        proto = (ROOT / "topics" / "37-slc16a11-pnpla3" / "PROTOCOL.md").read_text()
        self.assertIn(design37.DRAFT_VERSION, proto.split("\n")[2],
                      "PROTOCOL.md's header does not carry the version the code enforces")

    def test_37_unreviewed(self):
        self.stop(STAGE="topic", TOPIC="V37_slc16a11_counts", NOTEBOOK="synthetic", OUT_DIR="/tmp",
                  V37_PROTOCOL_VERSION="bad", V37_INVESTIGATOR_REVIEWED=True)

if __name__ == "__main__":
    unittest.main()
