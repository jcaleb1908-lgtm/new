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
    def fetch(self, vcf, chrom, beg, end, size=None, max_records=200):
        return (r for r in self.records if beg <= int(r[1]) <= end)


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
        primary, body = V.local_ancestry_frames(FakeFlare(r), {"lai":"fake"})
        self.assertEqual(set(primary.person_id), {"fakeA", "fakeB"})
        self.assertEqual(set(body.person_id), {"fakeA", "fakeB", "fakeC"})
        # The strict cohort is nested in S6, without a second marker read.
        self.assertEqual(body.loc[body.person_id.eq("fakeC"), "afr_copy"].iloc[0], 0)
        # A switch in the gene body is excluded in BOTH strict and body-only rules.
        body_switch = rec(V.START+20, ["0|1:0:1","0|0:0:2","0|0:0:3"])
        strict, relaxed = V.local_ancestry_frames(FakeFlare(r+[body_switch]), {"lai":"fake"})
        self.assertNotIn("fakeB", set(strict.person_id))
        self.assertNotIn("fakeB", set(relaxed.person_id))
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

    def test_opioid_sensitivity_query_and_validation(self):
        rows = pd.DataFrame({
            "person_id": ["fakeA", "fakeB", "fakeC"],
            "index_date": ["2014-12-31", "2015-01-01", "2024-01-01"],
            "has_codeine": [True, False, True], "has_tramadol": [False, True, True],
            "distinct_visit_dates": [1, 2, 0],
            "codeine_concepts": [3]*3, "tramadol_concepts": [4]*3,
            "codeine_used": [2]*3, "tramadol_used": [2]*3})
        queries = []
        def query(sql,p,label,max_gib):
            queries.append((sql,p,label,max_gib))
            if "ingredient roots" in label:
                return pd.DataFrame({"concept_id":[1,2],"ingredient":["codeine","tramadol"]})
            return rows.copy()
        c = SimpleNamespace(q=query,S=lambda *args:args)
        r, coverage = V.observed_opioid_records(c, 17)
        self.assertEqual(len(queries), 2)
        self.assertTrue(all(x[-1] == 17 for x in queries))
        self.assertIn("MIN(rx_date)", queries[-1][0])
        self.assertIn("COUNT(DISTINCT v.visit_start_date)", queries[-1][0])
        self.assertIn("DATE '2025-01-01'", queries[-1][0])
        self.assertEqual(coverage["codeine_used"], 2)
        self.assertEqual(r.index_date.min(), pd.Timestamp("2014-12-31"))
        self.assertEqual(r.distinct_visit_dates.tolist(), [1, 2, 0])
        self.assertFalse(r.loc[r.person_id.eq("fakeC"), "has_codeine"].empty)
        self.assertFalse("codeine_used" in r.columns)
        rows.loc[1, "person_id"] = "fakeA"
        with self.assertRaisesRegex(ValueError, "nonunique opioid key"):
            V.observed_opioid_records(c, 17)

    def test_actual_sql_on_synthetic_omop(self):
        try:
            import duckdb
            import sqlglot
        except ImportError:
            self.skipTest("optional DuckDB/sqlglot SQL harness unavailable")
        db = duckdb.connect()
        db.execute("CREATE SCHEMA synthetic")
        db.execute("""CREATE TABLE synthetic.concept(concept_id INTEGER, concept_name VARCHAR,
                   vocabulary_id VARCHAR, concept_class_id VARCHAR, standard_concept VARCHAR, invalid_reason VARCHAR)""")
        db.execute("""INSERT INTO synthetic.concept VALUES
          (10,'codeine','RxNorm','Ingredient','S',NULL),(20,'tramadol','RxNorm','Ingredient','S',NULL)""")
        db.execute("CREATE TABLE synthetic.concept_ancestor(ancestor_concept_id INTEGER, descendant_concept_id INTEGER)")
        db.execute("INSERT INTO synthetic.concept_ancestor VALUES (10,101),(10,102),(20,102),(20,201)")
        db.execute("CREATE TABLE synthetic.drug_exposure(person_id INTEGER,drug_concept_id INTEGER,drug_exposure_start_date DATE)")
        db.execute("""INSERT INTO synthetic.drug_exposure VALUES
          (1,101,'2014-12-31'),(1,101,'2014-12-31'),(1,10,'2015-01-01'),
          (2,102,'2015-01-01'),(3,201,'2019-01-01'),(3,101,'2025-02-01'),
          (4,999,'2019-01-01'),(5,101,NULL),(6,201,'2026-01-01')""")
        db.execute("CREATE TABLE synthetic.visit_occurrence(person_id INTEGER, visit_start_date DATE)")
        db.execute("""INSERT INTO synthetic.visit_occurrence VALUES
          (1,'2014-12-30'),(1,'2014-12-30'),(1,'2015-01-01'),(2,'2015-01-01'),(2,'2026-05-01')""")
        def q(sql, params, label, max_gib):
            sql = sql.replace("{CDR}", "synthetic")
            for name, typ, value in params:
                sql = sql.replace("@" + name, str(value))
            transpiled = sqlglot.transpile(sql, read="bigquery", write="duckdb")[0]
            return db.execute(transpiled).df()
        try:
            c = SimpleNamespace(q=q, S=lambda *args:args)
            got, cov = V.observed_opioid_records(c, 10)
            got = got.set_index("person_id")
            self.assertEqual(set(got.index), {"1","2","3"})
            self.assertEqual(got.loc["1", "index_date"], pd.Timestamp("2014-12-31"))
            self.assertEqual(got.distinct_visit_dates.to_dict(), {"1":2,"2":1,"3":0})
            self.assertEqual(got.has_codeine.to_dict(), {"1":True,"2":True,"3":False})
            self.assertEqual(got.has_tramadol.to_dict(), {"1":False,"2":True,"3":True})
            self.assertEqual(cov, {"codeine_concepts":3,"tramadol_concepts":3,
                                  "codeine_used":3,"tramadol_used":2})
        finally:
            db.close()

    def test_gate_private_inputs_once_on_go(self):
        calls, ancestry, raw = [], [], []
        for group, avoid, n in [(0,True,250),(1,True,250),(0,False,270),(2,False,270)]:
            for j in range(n):
                who = "synth-%d" % len(calls)
                calls.append((who,avoid)); ancestry.append((who,group))
                raw.append((who,"CYP2D6","synthetic","poor metabolizer" if avoid else
                            "normal metabolizer",0 if avoid else 2,2,"PASS"))
        raw = pgx(raw)
        la = pd.DataFrame(ancestry, columns=["person_id","afr_copy"])
        records = pd.DataFrame({"person_id":la.person_id})
        cov = {"codeine_concepts":2,"tramadol_concepts":2,"codeine_used":2,"tramadol_used":1}
        core = SimpleNamespace(CFG={"cdr":"example.C2025Q4R6","record_root":"/tmp"},
                               begin=lambda *a:None,show=lambda *a,**kw:None,end=lambda:None)
        q = SimpleNamespace(catalogue=lambda root:pd.DataFrame({"gene":["CYP2D6"],"folder":["high_concordance"],
                                                                "uri":["synthetic"]}),
                            read_calls=lambda uri:raw)
        modules={"aou_core":core,"wbres":SimpleNamespace(),"topicmap":SimpleNamespace(FOLDERS={"19":"fake19","37":"fake37"}),
                 "pgx19":q,"flare37":SimpleNamespace()}
        inp = {}
        with (patch.dict(sys.modules,modules), patch.object(V,"release_info",return_value={"root":"fake"}),
              patch.object(V,"local_ancestry_frames",return_value=(la,la.copy())) as la_call,
              patch.object(V,"observed_opioid_records",return_value=(records,cov)) as rx_call):
            self.assertEqual(V.run_cell(_analysis_inputs=inp),V.RESULT_GO)
            la_call.assert_called_once()
            rx_call.assert_called_once()
        self.assertEqual(set(inp),{"calls","la","body","records","coverage"})
        self.assertIn("pheno",inp["calls"])
        with (patch.dict(sys.modules,modules), patch.object(V,"release_info",return_value={"root":"fake"}),
              patch.object(V,"local_ancestry_frames",return_value=(la.head(1),la.copy())),
              patch.object(V,"observed_opioid_records",return_value=(records,cov))):
            self.assertEqual(V.run_cell(_analysis_inputs=inp),V.RESULT_HOLD)
        self.assertEqual(inp,{})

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
