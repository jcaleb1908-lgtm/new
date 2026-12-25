"""Topic 36: the prospective association run for ancestry-specific APOE e4 effects on Flanker.

ONE entrypoint. It verifies the variants against their declared provenance, reads phased genotypes and local
ancestry, resolves relatedness, builds the cohort, runs four prespecified gates, and fits the one prespecified
model ONLY if every gate passes. A failed gate skips the association automatically: there is no path through this
cell in which a weak design is answered with an estimate.

    REPO = "/home/jupyter/repos/new"; BUCKET = ""; OUT_DIR = "/home/jupyter"; CDR = ""; MAX_GIB = 120
    STAGE = "topic"; TOPIC = "V36A_apoe_association"; NOTEBOOK = "v36a"; REFRESH = False
    exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())

Everything the run decides is in topics/36-apoe-local-ancestry/PROTOCOL.md, written before the data was seen. The
thresholds are constants in apoe36.py so that a diff shows any change to them. No threshold in this file may be
changed in response to a result.

Participant arrays never leave the Workbench and are never written to a run folder. Only the masked tables are.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TIB_USD = 6.25          # BigQuery on-demand list price per TiB, the figure this repo quotes elsewhere


def _topic_code(C):
    root = Path(C.CFG.get("record_root") or Path(C.__file__).resolve().parent)
    for p in (root / "topics" / "36-apoe-local-ancestry" / "code",
              root / "topics" / "37-slc16a11-pnpla3" / "code"):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))
    return root


COHORT_SQL = """SELECT p.person_id,
                       p.birth_datetime,
                       c.concept_name AS gender,
                       MIN(m.TEST_START_DATE_TIME) AS assessed
                FROM `{CDR}.person` p
                JOIN `{CDR}.ds_flanker_metadata` m ON m.PERSON_ID = p.person_id
                LEFT JOIN `{CDR}.concept` c ON c.concept_id = p.sex_at_birth_concept_id
                WHERE m.TEST_START_DATE_TIME IS NOT NULL
                GROUP BY p.person_id, p.birth_datetime, c.concept_name"""


def cohort_query(P, max_gib, min_age):
    """One row per person whose FIRST Flanker sitting was at or after `min_age`, with age and reported sex.

    The age is taken at the sitting, not today: an age-qualified score is a score taken at that age. Anyone whose
    sex at birth is not recorded is dropped here rather than carried as a missing covariate, because sex is in the
    adjusted model and a missing level would quietly become its own stratum."""
    d = P.qn(COHORT_SQL, [], "age-qualified cognitive cohort", max_gib=max_gib)
    d["person_id"] = d["person_id"].astype("int64").astype(str)
    d["age"] = P.age_at(d["birth_datetime"], d["assessed"], d.index)
    d = d.loc[d["age"].ge(min_age) & d["gender"].notna(), ["person_id", "age", "gender"]]
    return d.reset_index(drop=True)


def run_cell(run_control):
    import aou_core as C
    import pmcore as P
    import wbres as W

    _topic_code(C)
    import apoe36 as A
    import flare37 as F

    C.begin("V36A", "APOE e4 by local ancestry on Flanker: the prospective run")
    C.CFG["scan_gib"] = 0.0
    C.CFG["scan_queries"] = 0
    out = {"decision": "INCONCLUSIVE", "error_category": "", "error_detail": "", "stopped_at": ""}
    gates, assoc, prov, vat, rel_note, read_note, n_related = [], None, None, None, "", "", 0
    try:
        # ---------------------------------------------------------------- 1. the release, and the exact variants
        uris = [u for u in W.load()["resources"].get("uri", pd.Series(dtype=str)).astype(str)
                if u.startswith("gs://")]
        # The mount root is overridable so that this cell can be driven against a release on local disk in the
        # offline tests, and so that a workspace that mounts its buckets somewhere else can still be read.
        rel = F.find_aux(mount_root=run_control.get("mount_root", "~/workspace"), uris=uris)
        if not rel.get("lai") or not rel.get("aux"):
            raise A.GateStop("release_unresolved")
        if not rel["lai"].rstrip("/").endswith("/v9"):
            raise A.GateStop("release_unresolved")
        lai_dir, aux = rel["lai"].rstrip("/"), rel["aux"].rstrip("/")
        anc_vcf = f"{lai_dir}/local/{A.CHROM}.anc.vcf.gz"
        size = F.object_size(anc_vcf)
        meta, samples = F.header(anc_vcf, size)
        codes, agree = F.ancestry_codes(lai_dir, meta)
        if agree is not True or set(codes.values()) != set(A.GROUPS):
            raise A.GateStop("ancestry_mapping_failed")
        if len(set(samples)) != len(samples):
            raise A.GateStop("sample_key_failed")

        # The exact-SNP check runs here, inside the guarded run, instead of being a separate thing to remember.
        # Records are matched on (position, REF, ALT) and then checked against the ID the file itself carries.
        raw_at = {}
        for p in A.PROVENANCE:
            hits = [r for r in F.fetch(anc_vcf, p["contig"], p["position"], p["position"], size=size,
                                       max_records=16) if A.rec_key(r) == (p["position"], p["ref"], p["alt"])]
            if len(hits) == 1:
                raw_at[(p["position"], p["ref"], p["alt"])] = hits[0]

        # read_gene is the shared reader on main: it matches a variant on exact position, exact REF and exact ALT
        # membership and refuses an unphased genotype. Both release layouts go through it.
        gene = F.read_gene(lai_dir, A.CHROM, A.APOE_SNPS, ancestry=True)
        if len(gene["snps"]) == len(A.APOE_SNPS):
            who = np.asarray(samples)
            valid, anc, e4, e2 = A.epsilon(gene["g"], gene["a"])
            read_note = "both variants carry ancestry and phased genotype in the local-ancestry release"
        else:
            pv = f"{aux}/" + F.PHASED.format(chrom=A.CHROM)
            psize = F.object_size(pv)
            _, psamples = F.header(pv, psize)
            if len(set(psamples)) != len(psamples):
                raise A.GateStop("sample_key_failed")
            ph = F.read_gene(lai_dir, A.CHROM, A.APOE_SNPS, vcf=pv, ancestry=False)
            if len(ph["snps"]) != len(A.APOE_SNPS):
                raise A.GateStop("target_absent")
            for p in A.PROVENANCE:
                k = (p["position"], p["ref"], p["alt"])
                if k not in raw_at:
                    hits = [r for r in F.fetch(pv, p["contig"], p["position"], p["position"], size=psize,
                                               max_records=16) if A.rec_key(r) == k]
                    if len(hits) == 1:
                        raw_at[k] = hits[0]
            try:
                anc_marks = A.window_markers(F, anc_vcf, len(samples), True, size)
                ph_marks = A.window_markers(F, pv, len(psamples), False, psize)
            except ValueError:
                raise A.GateStop("phase_bridge_unavailable") from None
            who, il, ip = np.intersect1d(samples, psamples, return_indices=True)
            anc_marks = {q: tuple(x[il] for x in val) for q, val in anc_marks.items()}
            ph_marks = {q: tuple(x[ip] for x in val) for q, val in ph_marks.items()}
            direction, bridge_detail = A.bridge(anc_marks, ph_marks)
            valid, anc, e4, e2 = A.combine(ph["g"][:, :, ip], anc_marks, direction)
            left, right = bridge_detail["shared_markers_each_side"]
            read_note = ("phased genotype from the v9 callset, local ancestry bridged across flanking markers on "
                         f"both sides ({left} shared markers left of the locus, {right} right)")
        prov, bad = A.verify_variants(raw_at)
        if bad:
            raise A.GateStop("variant_provenance_failed")
        # A reader for the release's own variant annotation, when this workspace has one. The annotation ships
        # with a .tbi beside it, so this is a range read rather than a scan; where flare37 has no reader for it,
        # the second opinion is simply not printed and nothing changes.
        vat = A.vat_check(lambda contig, pos: F.vat_rows(aux, contig, pos)) if hasattr(F, "vat_rows") else None

        # ---------------------------------------------------------------------------- 2. relatedness, resolved
        aux = rel["aux"].rstrip("/")
        state, rel_ids = A.relatedness_state(lambda: F.listdir(f"{aux}/relatedness"),
                                            lambda name: F.read_all(f"{aux}/relatedness/{name}"))
        valid, n_related = A.apply_relatedness(state, rel_ids, who, valid)
        rel_note = {"empty": "the release's relatedness list is present and verifiably empty: nobody to exclude",
                    "resolved": "flagged related samples excluded"}[state]

        # ----------------------------------------------------------------------------- 3. the cohort and its QC
        try:
            cohort = cohort_query(P, run_control.get("max_gib", 120), A.MIN_AGE)
            score = P.qn("""SELECT o.PERSON_ID AS person_id,
                                   SAFE_CAST(o.SCORE AS FLOAT64) AS score,
                                   ROW_NUMBER() OVER (PARTITION BY o.PERSON_ID
                                                      ORDER BY m.TEST_START_DATE_TIME, o.SITTING_ID) AS rn
                            FROM `{CDR}.ds_flanker_outcomes` o
                            JOIN `{CDR}.ds_flanker_metadata` m USING (PERSON_ID, SITTING_ID)
                            WHERE SAFE_CAST(o.SCORE AS FLOAT64) IS NOT NULL
                              AND NOT IS_NAN(SAFE_CAST(o.SCORE AS FLOAT64))
                              AND NOT IS_INF(SAFE_CAST(o.SCORE AS FLOAT64))
                              AND m.TEST_START_DATE_TIME IS NOT NULL""",
                         [], "first valid Flanker score", max_gib=run_control.get("max_gib", 120))
            edu = P.qn(A.EDUCATION_SQL, [C.S("rx", "STRING", A.EDUCATION_RX)],
                       "education level, resolved by question name", max_gib=run_control.get("max_gib", 120))
        except A.GateStop:
            raise
        except Exception:
            raise A.GateStop("cohort_query_failed") from None
        score = score.loc[pd.to_numeric(score["rn"], errors="coerce").eq(1),
                          ["person_id", "score"]].copy()
        score["person_id"] = score["person_id"].astype("int64").astype(str)
        pcs = A.principal_components(lambda: F.read_all(f"{aux}/ancestry/ancestry_preds.tsv"))
        edu = A.education_levels(edu)
        edu["person_id"] = edu["person_id"].astype(str)

        frame = pd.DataFrame({"person_id": who[valid], "e2": e2[:, valid].sum(axis=0)})
        for i, g in codes.items():
            frame["la_" + g] = (anc[:, valid] == i).sum(axis=0)
            frame["e4_" + g] = ((anc[:, valid] == i) & e4[:, valid]).sum(axis=0)
        d = (cohort.merge(frame, on="person_id", validate="one_to_one")
                   .merge(score, on="person_id", how="inner", validate="one_to_one")
                   .merge(edu, on="person_id", how="left", validate="one_to_one")
                   .merge(pcs, on="person_id", how="left", validate="one_to_one"))

        ok_end, t_end = A.endpoint_qc(d["score"])
        gates.append(("endpoint", ok_end, t_end))
        if not ok_end:
            raise A.GateStop("endpoint_qc_failed")
        ok_cov, t_cov = A.covariate_qc(d)
        gates.append(("covariate", ok_cov, t_cov))
        if not ok_cov:
            raise A.GateStop("covariate_qc_failed")
        d = d.dropna(subset=["education"] + [f"pc{i + 1}" for i in range(A.N_PCS) if f"pc{i + 1}" in d.columns])

        # ------------------------------------------------------------------------- 4. the design and power gate
        ok_design, t_design, mde = A.design_gate(d)
        gates.append(("design", ok_design, t_design))
        if not ok_design:
            out["decision"] = "HOLD: the adjusted design cannot see the prespecified effect"
            raise A.GateStop(A.design_failure_category(t_design))

        # ---------------------------------------------- 5. the association, reached only with every gate passed
        assoc, se = A.fit(d, d["score"].to_numpy(float))
        out["decision"] = "FITTED: every prespecified gate passed and the primary contrast was estimated"
    except A.GateStop as stop:
        out["error_category"], out["error_detail"] = A.classify_error(stop)
        out["stopped_at"] = out["error_category"]
        if not out["decision"].startswith("HOLD"):
            out["decision"] = "HOLD: a prespecified gate failed, so no association was fitted"
    except Exception as exc:                                  # noqa: BLE001 - category only, never the message
        out["error_category"], out["error_detail"] = A.classify_error(exc)
        out["stopped_at"] = "internal_error"
        out["decision"] = "INCONCLUSIVE: this cell has a bug, which is not a finding about the data"

    # ------------------------------------------------------------------------------------------ the tables
    if prov is not None:
        C.show("1", "The two variants, against their declared provenance", prov, counts=[],
               note="Each record was matched on position and on its own REF and ALT before anything was read off "
                    "it. 'id_in_the_file' is what the release itself calls that record: a file that names "
                    "something else at these coordinates is a build mismatch, and the run stops. The provenance "
                    "column is where the declared value came from, not what this file says.")
    if vat is not None and len(vat):
        C.show("2", "Second opinion from the release's variant annotation", vat, counts=[],
               note="Optional. A workspace that cannot read the annotation reports that and changes nothing.")
    C.show("3", "How the genotypes and ancestry were read, and relatedness", pd.DataFrame([{
        "read_path": read_note or "not reached",
        "relatedness": rel_note or "not reached",
        "related_samples_excluded": n_related}]), counts=["related_samples_excluded"],
        note="A relatedness list that is present and empty is a fact about the release. A list that cannot be "
             "found, or that names nobody in this cohort, is a fact about the workspace and stops the run: "
             "excluding nobody and calling it relatedness QC would be a false claim.")
    for i, (name, ok, t) in enumerate(gates):
        C.show(str(4 + i), f"Gate {i + 1} of {len(gates)}: {name}", t,
               counts=[c for c in ("value",) if c in t.columns and t.get("is_count", pd.Series(dtype=bool)).any()],
               note="Prespecified in PROTOCOL.md before the data was seen. A FAIL here skips the association; it "
                    "never loosens the rule.")
    if assoc is not None:
        C.show("8", "The primary contrast, and the secondary ones beside it", assoc, counts=[],
               note="Estimates are in SD units of the Flanker score, standardised inside the analytic sample, so "
                    "they are directly comparable to the gate's detectable difference and to the published "
                    "effect of 0.05 to 0.10 SD. Standard errors are HC3 robust. The primary contrast is one test "
                    "and is not adjusted; the three secondary contrasts are Holm-adjusted among themselves and "
                    "cannot be promoted to primary, whatever they show.")
    else:
        C.show("8", "The primary contrast", pd.DataFrame([{"result": "not fitted", "because": out["stopped_at"]}]),
               counts=[], note="No association was fitted, by design: a gate failed and this cell has no path "
                               "from a failed gate to an estimate.")
    gib = float(C.CFG.get("scan_gib", 0.0))
    C.show("9", "What this run scanned, and what it decided", pd.DataFrame([{
        "queries": int(C.CFG.get("scan_queries", 0)),
        "scanned_gib": round(gib, 2),
        "list_price_usd": round(gib / 1024.0 * TIB_USD, 2),
        "decision": out["decision"],
        "error_category": out["error_category"] or "none",
        "error_detail": out["error_detail"] or "none"}]), counts=[],
        note="The scan figure is each query's own dry run, summed: it is the bill, not an estimate, and it is "
             f"reported here rather than left in a log line. USD at the on-demand list price of {TIB_USD} per "
             "TiB, before the monthly free tier. 'error_category' is one of a fixed allowlist and 'error_detail' "
             "is at most an exception class name: no message, path, row or identifier is printed. "
             "'internal_error' means this code has a bug and is not a finding about the data.")
    C.end()


if __name__ == "__main__":
    run_cell(globals().get("RUN_CONTROL", {}))
