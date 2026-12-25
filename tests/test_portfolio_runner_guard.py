"""Synthetic-only main runner preflight. Old stages/IDs must stop before importing any Workbench helpers."""
from pathlib import Path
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
    def test_37_unreviewed(self):
        self.stop(STAGE="topic", TOPIC="V37_slc16a11_counts", NOTEBOOK="synthetic", OUT_DIR="/tmp",
                  V37_PROTOCOL_VERSION="bad", V37_INVESTIGATOR_REVIEWED=True)

if __name__ == "__main__":
    unittest.main()
