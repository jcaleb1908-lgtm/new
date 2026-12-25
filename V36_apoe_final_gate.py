"""Preliminary APOE ε4 local-ancestry feasibility gate (CDR v9).

Use the project runner with TOPIC='V36_apoe_final_gate'. This cell fits no
association, uses only indexed target/nearby-marker reads, and emits one
categorical status. Participant arrays never leave the Workbench.
"""
from pathlib import Path
import sys
import contextlib
import io
import numpy as np
import pandas as pd

T1 = (44908684, "T", "C")  # GRCh38 rs429358
T2 = (44908822, "C", "T")  # GRCh38 rs7412
TARGETS = (T1, T2)
GROUPS = ("afr", "amr", "eas", "eur", "sas")
FLANK = 2500
MAX_FLANK_RECORDS = 64
MARKERS_PER_SIDE = 12
# Single primary contrast, 80% power; preliminary unit residual-SD design diagnostic.
Z_SUM = 1.95996398454 + 0.84162123357

def decode(record, n, ancestry):
    keys = record[8].split(":")
    ix = [keys.index(k) for k in (("GT", "AN1", "AN2") if ancestry else ("GT",))]
    raw = np.asarray(record[9].split(b"\t"), dtype=object)
    if len(raw) != n:
        raise ValueError("sample/header mismatch")
    code, distinct = pd.factorize(raw)
    t = np.full((len(distinct), 4), -1, dtype=np.int16)
    for i, cell in enumerate(distinct):
        p = cell.decode().split(":")
        if len(p) <= max(ix):
            continue
        gt = p[ix[0]].split("|")
        if len(gt) == 2 and set(gt) <= {"0", "1"}:
            t[i, :2] = list(map(int, gt))
        if ancestry:
            for k in (1, 2):
                if p[ix[k]].isdigit():
                    t[i, k + 1] = int(p[ix[k]])
    x = t[code].T
    return x[:2], x[2:] if ancestry else None

def rec_key(r):
    p, ref, alt = int(r[1]), r[3], r[4]
    return (p, ref, alt) if len(ref) == len(alt) == 1 and ref in "ACGT" and alt in "ACGT" else None

def read_exact(F, path, n, ancestry, keys, size=None):
    """Exact bp, exact biallelic REF/ALT, no duplicated records."""
    out = {}
    for k in keys:
        pos = k[0]
        matches = [r for r in F.fetch(path, "chr19", pos, pos, size=size, max_records=16)
                   if rec_key(r) == k]
        if len(matches) == 1:
            out[k] = decode(matches[0], n, ancestry)
    return out

def read_bridge(F, path, n, size):
    """Bounded local marker window; keep nearest distinct SNPs on each side."""
    records, duplicate = {}, set()
    for r in F.fetch(path, "chr19", T1[0] - FLANK, T2[0] + FLANK,
                     size=size, max_records=MAX_FLANK_RECORDS):
        k = rec_key(r)
        if k is None or T1[0] <= k[0] <= T2[0]:
            continue
        if k in records:
            duplicate.add(k)
        else:
            records[k] = decode(r, n, True)
    for k in duplicate:
        records.pop(k, None)
    left = sorted(k for k in records if k[0] < T1[0])[-MARKERS_PER_SIDE:]
    right = sorted(k for k in records if k[0] > T2[0])[:MARKERS_PER_SIDE]
    if not left or not right:
        raise ValueError("no bracketing ancestry marker")
    return {k: records[k] for k in left + right}

def infer(L, P, valid_codes):
    if all(k in L for k in TARGETS):
        g1, a1 = L[T1]
        g2, a2 = L[T2]
        anc = a1.copy()
        good = (a1 == a2).all(axis=0)
    else:
        if not all(k in P for k in TARGETS):
            raise ValueError("target genotype missing")
        left = [k for k in L if k[0] < T1[0]]
        right = [k for k in L if k[0] > T2[0]]
        if not left or not right:
            raise ValueError("missing ancestry flanks")
        lk, rk = max(left), min(right)
        anc = L[lk][1].copy()
        n = anc.shape[1]
        good = (L[rk][1] == anc).all(axis=0)
        same_left = np.zeros(n, bool)
        same_right = np.zeros(n, bool)
        swap_left = np.zeros(n, bool)
        swap_right = np.zeros(n, bool)
        same = np.zeros(n, bool)
        swap = np.zeros(n, bool)
        for k in L.keys() & P.keys():
            if k[0] < T1[0] or k[0] > T2[0]:
                # An informative marker must itself have the same local ancestry
                # vector as the closest bracketing marker.
                lg, la = L[k]
                pg, _ = P[k]
                both = (lg >= 0).all(axis=0) & (pg >= 0).all(axis=0)
                good &= ~both | (lg.sum(axis=0) == pg.sum(axis=0))
                het = both & (lg.sum(axis=0) == 1) & (pg.sum(axis=0) == 1)
                consistent = (la == anc).all(axis=0)
                s = het & consistent & (lg == pg).all(axis=0)
                w = het & consistent & (lg == pg[::-1]).all(axis=0)
                same |= s
                swap |= w
                if k[0] < T1[0]:
                    same_left |= s
                    swap_left |= w
                if k[0] > T2[0]:
                    same_right |= s
                    swap_right |= w
        hom = anc[0] == anc[1]
        as_is = same_left & same_right & ~swap
        flipped = swap_left & swap_right & ~same
        # If both local ancestry copies are the same, swapping phase cannot
        # change their ancestry assignment. Genotype still must be phased.
        good &= hom | as_is | flipped
        good &= ~(same & swap)
        anc[:, flipped] = anc[::-1, flipped]
        g1, g2 = P[T1][0], P[T2][0]
    good &= np.isin(anc, list(valid_codes)).all(axis=0)
    good &= (g1 >= 0).all(axis=0) & (g2 >= 0).all(axis=0)
    # Ordered alleles at rs429358/rs7412: ε2 T/T, ε3 T/C, ε4 C/C, ε1 C/T.
    e4 = (g1 == 1) & (g2 == 0)
    e2 = (g1 == 0) & (g2 == 1)
    e1 = (g1 == 1) & (g2 == 1)
    good &= ~e1.any(axis=0)
    return good, anc, e4, e2

def mde_gate(d):
    """Do not expose exact counts, regression quantities, or MDE values."""
    if len(d) < 2000 or any(int((d["e4_" + g] > 0).sum()) <= 20 for g in ("afr", "eur")):
        return "HOLD: insufficient analytic support"
    age = d.age.to_numpy(float)
    age = (age - age.mean()) / max(age.std(), 1.)
    cols = [np.ones(len(d)), age, age**2, d.e2.to_numpy(float)]
    cols += [d["la_" + g].to_numpy(float) for g in GROUPS if g != "eur"]
    ec = {}
    for g in GROUPS:
        name = "e4_" + g
        x = d[name].to_numpy(float)
        if x.std() > 0:
            ec[name] = len(cols)
            cols.append(x)
    cols += list(pd.get_dummies(d.gender, drop_first=True, dtype=float).to_numpy().T)
    if "e4_afr" not in ec or "e4_eur" not in ec:
        return "HOLD: contrast not estimable"
    x = np.column_stack(cols)
    if not np.isfinite(x).all():
        return "HOLD: contrast not estimable"
    c = np.zeros(x.shape[1])
    c[ec["e4_afr"]] = 1
    c[ec["e4_eur"]] = -1
    _, s, vt = np.linalg.svd(x, full_matrices=False)
    keep = s > s.max() * max(x.shape) * np.finfo(float).eps
    v = vt[keep]
    if not np.allclose(c, v.T @ (v @ c), atol=1e-8, rtol=1e-6):
        return "HOLD: contrast not estimable"
    mde = Z_SUM * np.sqrt(np.sum(((v @ c) / s[keep])**2))
    return ("PASS: proceed to phenotype/covariate QC gate" if mde <= .10
            else "HOLD: preliminary detectable contrast exceeds 0.10 SD")

def cohort_query(P, max_gib):
    """First finite, dated Flanker score per person; not diagnosis or association."""
    sql = """WITH sittings AS (
      SELECT PERSON_ID, SITTING_ID, MIN(TEST_START_DATE_TIME) AS assessed
      FROM `{CDR}.ds_flanker_metadata`
      WHERE TEST_START_DATE_TIME IS NOT NULL GROUP BY 1,2
    ), valid AS (
      SELECT DISTINCT PERSON_ID,SITTING_ID
      FROM `{CDR}.ds_flanker_outcomes`
      WHERE SAFE_CAST(SCORE AS FLOAT64) IS NOT NULL
        AND NOT IS_NAN(SAFE_CAST(SCORE AS FLOAT64))
        AND NOT IS_INF(SAFE_CAST(SCORE AS FLOAT64))
    ), first_task AS (
      SELECT s.PERSON_ID,s.assessed FROM sittings s JOIN valid v USING(PERSON_ID,SITTING_ID)
      QUALIFY ROW_NUMBER() OVER(PARTITION BY s.PERSON_ID ORDER BY s.assessed,s.SITTING_ID)=1
    )
    SELECT p.person_id,p.birth_datetime,p.gender_concept_id AS gender,t.assessed
    FROM `{CDR}.person` p JOIN first_task t ON p.person_id=t.PERSON_ID"""
    # The generic SQL helper prints row counts; keep even these diagnostic logs internal.
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        d = P.qn(sql, [], "dated finite Flanker cohort", max_gib=max_gib)
    d["age"] = P.age_at(d.birth_datetime, d.assessed, d.index)
    d = d.loc[d.age.ge(50) & d.gender.notna()].copy()
    ids = pd.to_numeric(d.person_id, errors="coerce")
    if ids.isna().any() or (ids % 1 != 0).any():
        raise ValueError("invalid cohort key")
    d["person_id"] = ids.astype("int64").astype(str)
    if d.person_id.duplicated().any():
        raise ValueError("nonunique cohort key")
    return d[["person_id", "age", "gender"]]

def run_cell(run_control):
    import aou_core as C
    import pmcore as P
    import wbres as W
    sys.path.insert(0, str(Path(C.CFG.get("record_root") or Path(C.__file__).resolve().parent)
                     / "topics" / "37-slc16a11-pnpla3" / "code"))
    import flare37 as F
    C.begin("V36F", "APOE local-ancestry preliminary feasibility")
    result = {"status": "INCONCLUSIVE", "method": ""}
    stage = "release discovery"
    try:
        uris = [u for u in W.load()["resources"].get("uri", pd.Series(dtype=str)).astype(str)
                if u.startswith("gs://")]
        rel = F.find_aux(uris=uris)
        if not rel.get("lai") or not rel.get("aux"):
            raise ValueError("release unresolved")
        if not rel["lai"].rstrip("/").endswith("/v9"):
            raise ValueError("expected local ancestry release v9")
        stage = "indexed target extraction"
        lai = rel["lai"].rstrip("/") + "/local/chr19.anc.vcf.gz"
        size = F.object_size(lai)
        meta, samples = F.header(lai, size)
        codes, agree = F.ancestry_codes(rel["lai"], meta)
        if agree is not True or set(codes.values()) != set(GROUPS) or len(set(samples)) != len(samples):
            raise ValueError("ancestry mapping or key failed")
        L = read_exact(F, lai, len(samples), True, TARGETS, size)
        if all(k in L for k in TARGETS):
            who = np.asarray(samples)
            phased = {}
            result["method"] = "both exact phased targets in local ancestry release"
        else:
            pv = rel["aux"].rstrip("/") + "/" + F.PHASED.format(chrom="chr19")
            psize = F.object_size(pv)
            _, psamples = F.header(pv, psize)
            if len(set(psamples)) != len(psamples):
                raise ValueError("nonunique phase key")
            phased = read_exact(F, pv, len(psamples), False, TARGETS, psize)
            if not all(k in phased for k in TARGETS):
                raise ValueError("exact target absent")
            stage = "bounded phase bridge"
            L = read_bridge(F, lai, len(samples), size)
            phased.update(read_exact(F, pv, len(psamples), False, L.keys(), psize))
            who, il, ip = np.intersect1d(samples, psamples, return_indices=True)
            L = {k: (g[:, il], a[:, il]) for k, (g, a) in L.items()}
            phased = {k: (g[:, ip], None) for k, (g, _) in phased.items()}
            result["method"] = "exact phased targets plus bounded per-sample bridge"
        valid, anc, e4, e2 = infer(L, phased, codes)
        stage = "relatedness QC"
        related = F.related_samples(rel["aux"])
        if related is None or not related:
            raise ValueError("missing or empty relatedness manifest")
        related = {str(v).strip() for v in related}
        if not set(who).intersection(related):
            raise ValueError("relatedness manifest does not link")
        valid &= ~np.isin(who, list(related))
        stage = "cognitive cohort"
        cohort = cohort_query(P, run_control.get("max_gib", 120))
        stage = "design gate"
        frame = pd.DataFrame({"person_id": who[valid], "e2": e2[:, valid].sum(axis=0)})
        for i, g in codes.items():
            frame["la_" + g] = (anc[:, valid] == i).sum(axis=0)
            frame["e4_" + g] = ((anc[:, valid] == i) & e4[:, valid]).sum(axis=0)
        d = cohort.merge(frame, on="person_id", validate="one_to_one")
        result["status"] = mde_gate(d)
    except Exception:
        result["status"] = "INCONCLUSIVE: " + stage
    C.show("1", "APOE e4 preliminary decision", pd.DataFrame([result]), counts=[],
           note="Categorical decision only; unit residual-SD design diagnostic, age/gender/local ancestry and E2 adjusted. No association fitted. Full phenotype QC, education, genome-wide PCs, relatedness audit and final protocol/power still required.")
    C.end()

if __name__ == "__main__":
    run_cell(globals().get("RUN_CONTROL", {}))
