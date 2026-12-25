"""Synthetic tests only. Run: python tests/test_v19_cyp2d6_gate.py"""
from pathlib import Path
from types import SimpleNamespace
import contextlib
import io
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import V19_cyp2d6_gate as V


def pgx(rows):
    return pd.DataFrame(rows, columns=["person_id", "gene", "genotype", "phenotype",
                                      "activity_score", "copy_number", "cyrius_filter"])


def rec(pos, samples):
    return [V.CHROM, str(pos), ".", "A", "C", ".", ".", ".", "GT:AN1:AN2",
            b"\t".join(s.encode() for s in samples)]


class FakeFlare:
    codes = {0:"eur", 1:"afr", 2:"amr", 3:"eas", 4:"sas"}
    def __init__(self, records, header=None, agree=True):
        self.records = records
        self.samples = header if header is not None else ["fakeA", "fakeB", "fakeC"]
        self.agree = agree
    def object_size(self, _): return 10
    def header(self, *_): return [], self.samples
    def ancestry_codes(self, *_): return self.codes, self.agree
    def fetch(self, *_args, **_kwargs): return iter(self.records)


class TestGate(unittest.TestCase):
    def test_cpicscore_and_coherence(self):
        self.assertEqual([V.score_code(i) for i in [0, 0.25, 1, 1.25, 2.25, 3]],
                         ["PM","IM","IM","NM","NM","UM"])
        for x in [None, "NA", -1, np.inf, np.nan]:
            self.assertIsNone(V.score_code(x))
        self.assertEqual(V.phenotype_code("CYP2D6 ultra-rapid metabolizer"), "UM")
        self.assertIsNone(V.phenotype_code("possible poor metabolizer"))
        t = pgx([
            ("fakeA","CYP2D6","synthetic","Poor Metabolizer",0,0,"PASS"),
            ("fakeB","CYP2D6","synthetic","ultrarapid metabolizer",3,3,"PASS"),
            ("fakeC","CYP2D6","synthetic","normal metabolizer",2,2,"PASS"),
            ("fakeD","CYP2D6","synthetic","poor metabolizer",2,2,"PASS"),
            ("fakeE","CYP2D6","synthetic","normal metabolizer",2,2,"FAIL"),
            ("fakeF","CYP2D6","synthetic","indeterminate",2,2,"PASS"),
            ("fakeG","CYP2D6","synthetic","normal metabolizer",2,1.5,"PASS"),
            ("fakeH","CYP2D6","unknown","normal metabolizer",2,2,"PASS"),
        ])
        self.assertEqual(V.eligible_calls(t).to_dict("records"), [
            {"person_id":"fakeA","avoid":True},
            {"person_id":"fakeB","avoid":True},
            {"person_id":"fakeC","avoid":False}])
        with self.assertRaises(ValueError):
            V.eligible_calls(pd.concat([t, t.iloc[:1]], ignore_index=True))

    def test_marker_strict(self):
        result=V.local_pairs(rec(V.START, ["0|1:0:1","1|1:1:0","0/1:1:1","0|2:1:1",
                                               "0|0:5:1","0|1:.:1"]), 6, {0,1,2,3,4})
        self.assertEqual(result.tolist(), [[0,1],[0,1],[-1,-1],[-1,-1],[-1,-1],[-1,-1]])
        with self.assertRaises(ValueError):
            V.local_pairs(rec(V.START, ["0|1:0:1"]), 2, {0,1,2,3,4})

    def test_local_ancestry_locus_and_flanks(self):
        r = [
            rec(V.START-100, ["0|1:0:1","0|0:0:0","0|0:0:2"]),
            rec(V.START+10, ["1|0:1:0","0|0:0:0","0|0:0:3"]),
            rec(V.END+100, ["1|1:0:1","0|0:0:0","0|0:0:2"])
        ]
        self.assertEqual(V.local_ancestry(FakeFlare(r), {"lai":"fake"}).to_dict("records"),
                         [{"person_id":"fakeA","afr_copy":1},{"person_id":"fakeB","afr_copy":0}])
        for broken in [FakeFlare(r[:2]), FakeFlare(r, agree=False), FakeFlare(r+[r[1]]),
                       FakeFlare(r, header=["fakeA","fakeA","fakeC"])]:
            with self.assertRaises(ValueError):
                V.local_ancestry(broken, {"lai":"fake"})

    def test_gate_only_categorical(self):
        # Four disjoint synthetic cells. Row labels, cell counts, and IDs are not returned.
        calls, la = [], []
        j = 0
        for afr, avoid, n in [(0,True,250),(1,True,250),(0,False,300),(2,False,300)]:
            for _ in range(n):
                who=f"synthetic_{j}"
                calls.append((who,avoid)); la.append((who,afr)); j += 1
        calls=pd.DataFrame(calls, columns=["person_id","avoid"])
        la=pd.DataFrame(la, columns=["person_id","afr_copy"])
        ids=set(calls.person_id)
        self.assertEqual(V.gate(calls,la,ids),V.RESULT_GO)
        self.assertEqual(V.gate(calls,la,set()),V.RESULT_HOLD)
        self.assertEqual(V.gate(calls,la,ids-{"synthetic_2"}),V.RESULT_HOLD)
        with self.assertRaises(pd.errors.MergeError):
            V.gate(calls,pd.concat([la,la.iloc[:1]], ignore_index=True),ids)

    def test_release_and_query_helpers(self):
        aux="gs://synthetic/v9/wgs/short_read/snpindel/aux"
        f=SimpleNamespace(find_aux=lambda uris: {"aux":aux,"lai":aux+"/local_ancestry_inference/v9"})
        w=SimpleNamespace(load=lambda: {"resources":pd.DataFrame({"uri":["gs://synthetic"]})})
        cfg=SimpleNamespace(CFG={"cdr":"example.C2025Q4R6"})
        self.assertEqual(V.release_info(cfg,w,f)["root"],"gs://synthetic/v9")
        cfg.CFG["cdr"]="example.C2024Q1R1"
        with self.assertRaises(ValueError): V.release_info(cfg,w,f)
        qlog=[]
        def query(sql,p,label,max_gib):
            qlog.append((sql,p,label,max_gib))
            if "ingredient roots" in label:
                return pd.DataFrame({"concept_id":[1,2],"ingredient":["codeine","tramadol"]})
            return pd.DataFrame({"person_id":["fakeA","fakeA","fakeB"]})
        c=SimpleNamespace(q=query,A=lambda *a:a)
        self.assertEqual(V.observed_opioid_ids(c,17),{"fakeA","fakeB"})
        self.assertEqual(len(qlog),2)
        self.assertTrue(all(x[-1]==17 for x in qlog))
        self.assertIn("@roots",qlog[-1][0])

    def test_entrypoint_does_not_log_ids(self):
        # Mock exact helper boundary, not the implementation. Only result category
        # leaves V19, even if an in-Workbench helper prints participant IDs or raises.
        aux="gs://synthetic/v9/wgs/short_read/snpindel/aux"
        seen=[]
        def show(*args,**kwargs):
            seen.append(args[2].to_dict("records"))
        def query(sql,_p,label,**kw):
            print("synthetic-private-id")
            if "ingredient roots" in label:
                return pd.DataFrame({"concept_id":[1,2],"ingredient":["codeine","tramadol"]})
            return pd.DataFrame({"person_id":["fakeA","fakeB"]})
        core=SimpleNamespace(CFG={"cdr":"example.C2025Q4R6","record_root":"/tmp"},
                             begin=lambda *a: None,show=show,end=lambda: None,
                             q=query,A=lambda *a:a)
        wb=SimpleNamespace(load=lambda: {"resources":pd.DataFrame({"uri":["gs://synthetic"]})})
        tm=SimpleNamespace(FOLDERS={"19":"fake19","37":"fake37"})
        q=SimpleNamespace(
            catalogue=lambda root:pd.DataFrame({"gene":["CYP2D6"],"folder":["high_concordance"],"uri":["synthetic"]}),
            read_calls=lambda uri:pgx([("fakeA","CYP2D6","synthetic","poor metabolizer",0,0,"PASS"),
                                      ("fakeB","CYP2D6","synthetic","normal metabolizer",2,2,"PASS")]))
        markers=[rec(x,["0|1:0:1","0|1:0:0","0|1:2:2"]) for x in
                 [V.START-100,V.START+10,V.END+100]]
        fr=FakeFlare(markers)
        fr.find_aux=lambda uris: {"aux":aux,"lai":aux+"/local_ancestry_inference/v9"}
        out=io.StringIO()
        with patch.dict(sys.modules, {"aou_core":core,"wbres":wb,"topicmap":tm,
                                     "pgx19":q,"flare37":fr}), contextlib.redirect_stdout(out):
            result=V.run_cell({"max_gib":12})
        self.assertEqual(result,V.RESULT_HOLD)
        self.assertEqual(seen,[[{"decision":V.RESULT_HOLD}]])
        self.assertNotIn("synthetic-private-id",out.getvalue())
        # Failure details must be non-data-specific; no exception message in output.
        def raise_private(_):
            raise ValueError("synthetic-private-id")
        q.read_calls=raise_private
        out=io.StringIO()
        seen.clear()
        with patch.dict(sys.modules, {"aou_core":core,"wbres":wb,"topicmap":tm,
                                     "pgx19":q,"flare37":fr}), contextlib.redirect_stdout(out):
            result=V.run_cell({"max_gib":12})
        self.assertEqual(result,"INCONCLUSIVE_PGX")
        self.assertEqual(seen,[[{"decision":"INCONCLUSIVE_PGX"}]])
        self.assertNotIn("synthetic-private-id",out.getvalue())


if __name__ == "__main__":
    unittest.main()
