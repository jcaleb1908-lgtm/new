"""Offline tests for V36F (synthetic arrays only, no cloud or participant data)."""
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import V36_apoe_final_gate as V

class FeasibilityGateTests(unittest.TestCase):
    def test_decode_rejects_unphased_missing_multiallelic(self):
        r = ["chr19", "44908684", "rs429358", "T", "C", ".", ".", ".",
             "GT:AN1:AN2", b"0|1:0:1\t1/0:0:1\t0|2:1:1\t.|1:1:0"]
        g, _ = V.decode(r, 4, True)
        self.assertEqual(g.tolist(), [[0, -1, -1, -1], [1, -1, -1, -1]])

    def test_exact_read_and_duplicate_rejection(self):
        r = ["chr19", str(V.T1[0]), "rs429358", "T", "C", ".", ".", ".",
             "GT:AN1:AN2", b"0|1:0:1"]
        wrong = r.copy()
        wrong[4] = "G"
        seen = []
        def fetch(path, chrom, lo, hi, **kwargs):
            seen.append((chrom, lo, hi))
            if lo == V.T1[0]:
                return [wrong, r]
            return []
        f = SimpleNamespace(fetch=fetch)
        self.assertEqual(set(V.read_exact(f, "example", 1, True, V.TARGETS)), {V.T1})
        self.assertTrue(all(lo == hi for _, lo, hi in seen))
        f.fetch = lambda *a, **k: [r,r]
        self.assertFalse(V.read_exact(f, "example", 1, True, [V.T1]))

    def test_bridge_matches_swaps_and_rejects_conflict(self):
        left, right = (44908000,"A","C"), (44909000,"C","T")
        ga = np.array([[0,0,0,0],[1,1,0,1]])
        aa = np.array([[0,0,0,0],[1,1,0,1]])
        pl, pr = np.array([[0,1,0,0],[1,0,0,1]]), np.array([[0,1,0,1],[1,0,0,0]])
        p1 = np.array([[1,1,1,1],[0,0,0,0]])
        p2 = np.zeros_like(p1)
        L = {left:(ga,aa),right:(ga,aa)}
        P = {left:(pl,None),right:(pr,None),V.T1:(p1,None),V.T2:(p2,None)}
        valid,anc,e4,e2 = V.infer(L,P,[0,1])
        self.assertEqual(valid.tolist(), [True,True,True,False])
        self.assertEqual(anc[:,1].tolist(), [1,0])
        self.assertEqual(e4[:,0].tolist(), [True,False])
        L2 = {V.T1:(p1,aa),V.T2:(p2,aa.copy())}
        L2[V.T2][1][:,3] = [1,0]
        self.assertEqual(V.infer(L2,{},[0,1])[0].tolist(), [True,True,True,False])

    def test_design_gate(self):
        rng = np.random.default_rng(42)
        n = 30000
        anc = rng.integers(0,5,size=(2,n))
        e4 = rng.random((2,n)) < .3
        d = pd.DataFrame(dict(age=rng.uniform(50,80,n),gender=rng.choice(["F","M"],n),
                              e2=(rng.random((2,n))<.1).sum(axis=0)))
        for i,c in enumerate(V.GROUPS):
            d["la_"+c]=(anc==i).sum(axis=0)
            d["e4_"+c]=((anc==i)&e4).sum(axis=0)
        self.assertTrue(V.mde_gate(d).startswith("PASS"))
        d["e4_afr"] = 0
        self.assertTrue(V.mde_gate(d).startswith("HOLD"))

    def test_entrypoint_uses_mocked_workbench_and_emits_status_only(self):
        n=4000
        rng=np.random.default_rng(12)
        sample=[str(i) for i in range(n+1)]
        # Synthetic extra sample links to the mock unrelated filter.
        anc=rng.integers(0,5,size=(2,n+1)); e4=rng.random((2,n+1))<.3
        g1=e4.astype(int); g2=np.zeros_like(g1)
        def rec(k, g):
            raw="\t".join(f"{g[0,i]}|{g[1,i]}:{anc[0,i]}:{anc[1,i]}" for i in range(len(sample))).encode()
            return ["chr19",str(k[0]),".",k[1],k[2],".",".",".","GT:AN1:AN2",raw]
        result=[]
        C=SimpleNamespace(CFG={},__file__="/mock/aou_core.py",
            begin=lambda *a: None, show=lambda _id,_title,df,**kw: result.append(df.copy()), end=lambda: None)
        P=SimpleNamespace(qn=lambda *a,**kw: pd.DataFrame({"person_id":range(n),"birth_datetime":["1950-01-01"]*n,
                         "gender":rng.choice(["F","M"],n),"assessed":["2022-01-01"]*n}),
                         age_at=lambda b,w,i:pd.Series(rng.uniform(50,80,n),index=i))
        W=SimpleNamespace(load=lambda: {"resources":pd.DataFrame({"uri":["gs://mock"]})})
        F=SimpleNamespace(find_aux=lambda **kw:{"lai":"gs://mock/local_ancestry_inference/v9","aux":"gs://mock"},
                         object_size=lambda p:100,header=lambda p,s:([],sample),
                         ancestry_codes=lambda *a:(dict(enumerate(V.GROUPS)),True),
                         fetch=lambda p,c,lo,hi,**kw:[rec(k,g) for k,g in [(V.T1,g1),(V.T2,g2)] if lo==hi==k[0]],
                         related_samples=lambda p:{sample[-1]})
        with patch.dict(sys.modules, {"aou_core":C,"pmcore":P,"wbres":W,"flare37":F}):
            V.run_cell({"max_gib":1})
        self.assertEqual(len(result),1)
        self.assertEqual(list(result[0].columns),["status","method"])
        self.assertTrue(result[0].iloc[0].status.startswith(("HOLD","PASS")))
        self.assertNotIn("person_id",result[0].columns)

if __name__=="__main__":
    unittest.main()
