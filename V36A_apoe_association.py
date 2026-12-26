"""Topic 36: the prospective association run for ancestry-specific APOE e4 effects on Flanker.

ONE entrypoint. It verifies the variants against their declared provenance, reads phased genotypes and local
ancestry, resolves relatedness, builds the cohort, runs four prespecified gates, and fits the one prespecified
model ONLY if every gate passes. A failed gate skips the association automatically: there is no path through this
cell in which a weak design is answered with an estimate.

Run it in topic 36's own workspace (aou-36-apoe-local-ancestry), from a fresh clone of reviewed main, with that
workspace's own bucket or app directory - never another project's checkout, bucket or CDR. The full sequence,
including what to verify before the cell, is topics/36-apoe-local-ancestry/RUN-GUIDE.md.

    REPO = "/home/jupyter/repos/<fresh clone>"; BUCKET = "<this workspace's bucket>"; OUT_DIR = ""
    CDR = ""; MAX_GIB = 120
    STAGE = "topic"; TOPIC = "V36A_apoe_association"; NOTEBOOK = "<fresh name>"; REFRESH = False
    V36_PROTOCOL_VERSION = ""        # Jonathan sets these two from PROTOCOL.md section 8; the runner stops
    V36_INVESTIGATOR_REVIEWED = False   # before any query while they are unset.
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


COHORT_SQL = """SELECT p.person_id, p.birth_datetime, c.concept_name AS gender,
                      m.TEST_START_DATE_TIME AS assessed, SAFE_CAST(o.SCORE AS FLOAT64) AS score
               FROM `{CDR}.person` p
               JOIN `{CDR}.ds_flanker_metadata` m ON m.PERSON_ID = p.person_id
               JOIN `{CDR}.ds_flanker_outcomes` o ON o.PERSON_ID=m.PERSON_ID AND o.SITTING_ID=m.SITTING_ID
               LEFT JOIN `{CDR}.concept` c ON c.concept_id=p.sex_at_birth_concept_id
               WHERE m.TEST_START_DATE_TIME IS NOT NULL AND p.birth_datetime IS NOT NULL
                 AND DATE(m.TEST_START_DATE_TIME) >= DATE_ADD(DATE(p.birth_datetime), INTERVAL @minimum YEAR)
                 AND SAFE_CAST(o.SCORE AS FLOAT64) IS NOT NULL
                 AND NOT IS_NAN(SAFE_CAST(o.SCORE AS FLOAT64)) AND NOT IS_INF(SAFE_CAST(o.SCORE AS FLOAT64))
               QUALIFY ROW_NUMBER() OVER(PARTITION BY p.person_id ORDER BY m.TEST_START_DATE_TIME,
                  o.SITTING_ID, SAFE_CAST(o.SCORE AS FLOAT64)) = 1"""


def cohort_query(P, C, max_gib, min_age):
    """The score and date come from the identical first age-eligible valid sitting."""
    d = P.qn(COHORT_SQL, [C.S("minimum","INT64",min_age)], "age-qualified cognitive cohort", max_gib=max_gib)
    d["person_id"] = d["person_id"].astype("int64").astype(str)
    d["age"] = P.age_at(d["birth_datetime"], d["assessed"], d.index)
    d = d.loc[d["age"].ge(min_age) & d["gender"].notna(), ["person_id","age","gender","assessed","score"]]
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
    sensitivities = None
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

        def decode_targets(records, n, ancestry):
            out = [A.strict_calls(records[(p["position"],p["ref"],p["alt"])], n, ancestry)
                   for p in A.PROVENANCE]
            return np.asarray([x[:2] for x in out]), np.asarray([x[2:] for x in out])

        if len(raw_at) == len(A.PROVENANCE):
            who = np.asarray(samples)
            g, a = decode_targets(raw_at, len(samples), True)
            valid, anc, e4, e2 = A.epsilon(g, a)
            read_note = "both variants carry ancestry and phased genotype in the local-ancestry release"
        else:
            pv = f"{aux}/" + F.PHASED.format(chrom=A.CHROM)
            psize = F.object_size(pv)
            _, psamples = F.header(pv, psize)
            if len(set(psamples)) != len(psamples):
                raise A.GateStop("sample_key_failed")
            # Verify both genotypes in the file actually used, not merely those absent from FLARE.
            raw_at = {}
            for p in A.PROVENANCE:
                k = (p["position"],p["ref"],p["alt"])
                hits = [r for r in F.fetch(pv,p["contig"],p["position"],p["position"],size=psize,
                                         max_records=16) if A.rec_key(r)==k]
                if len(hits) != 1:
                    raise A.GateStop("target_absent")
                raw_at[k] = hits[0]
            g, _ = decode_targets(raw_at, len(psamples), False)
            try:
                ak, pk = {}, {}
                anc_marks = A.window_markers(F, anc_vcf, len(samples), True, size, allele_keys=ak)
                ph_marks = A.window_markers(F, pv, len(psamples), False, psize, allele_keys=pk)
                ph_marks = {p: x for p,x in ph_marks.items() if pk.get(p)==ak.get(p)}
            except ValueError:
                raise A.GateStop("phase_bridge_unavailable") from None
            who, il, ip = np.intersect1d(samples, psamples, return_indices=True)
            anc_marks = {q: tuple(x[il] for x in val) for q, val in anc_marks.items()}
            ph_marks = {q: tuple(x[ip] for x in val) for q, val in ph_marks.items()}
            direction, bridge_detail = A.bridge(anc_marks, ph_marks)
            valid, anc, e4, e2 = A.combine(g[:, :, ip], anc_marks, direction)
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
        pre_related = valid.copy()
        valid, n_related = A.apply_relatedness(state, rel_ids, who, valid)
        rel_note = {"empty": "the release's relatedness list is present and verifiably empty: nobody to exclude",
                    "resolved": "flagged related samples excluded"}[state]

        # ----------------------------------------------------------------------------- 3. the cohort and its QC
        try:
            cohort = cohort_query(P, C, run_control.get("max_gib", 120), A.MIN_AGE)
            edu = P.qn(A.EDUCATION_SQL, [C.S("rx", "STRING", A.EDUCATION_RX)],
                       "education level, resolved by question name", max_gib=run_control.get("max_gib", 120))
        except A.GateStop:
            raise
        except Exception:
            raise A.GateStop("cohort_query_failed") from None
        pc_raw = F.read_all(f"{aux}/ancestry/ancestry_preds.tsv")
        pcs = A.principal_components(lambda: pc_raw)
        pcs20_available = False
        try:
            # Preserve primary PC completeness; additional-PC absence must not change it.
            pcs20 = A.principal_components(lambda: pc_raw, k=20, drop_missing=False)
            pcs = pcs.merge(pcs20[["person_id"]+[f"pc{i}" for i in range(11,21)]], on="person_id",
                            how="left", validate="one_to_one")
            pcs20_available = True
        except A.GateStop:
            pass
        edu = A.education_levels(edu)
        edu["person_id"] = edu["person_id"].astype(str)

        frame = pd.DataFrame({"person_id": who[pre_related], "e2": e2[:, pre_related].sum(axis=0),
                              "related_flag": ~valid[pre_related]})
        for i, g in codes.items():
            frame["la_" + g] = (anc[:, pre_related] == i).sum(axis=0)
            frame["e4_" + g] = ((anc[:, pre_related] == i) & e4[:, pre_related]).sum(axis=0)
        all_rows = (cohort.merge(frame, on="person_id", validate="one_to_one")
                   .merge(edu, on="person_id", how="left", validate="one_to_one")
                   .merge(pcs, on="person_id", how="left", validate="one_to_one"))
        d = all_rows.loc[~all_rows.related_flag].copy()

        ok_end, t_end = A.endpoint_qc(d["score"])
        gates.append(("endpoint", ok_end, t_end))
        if not ok_end:
            raise A.GateStop("endpoint_qc_failed")
        ok_cov, t_cov = A.covariate_qc(d)
        gates.append(("covariate", ok_cov, t_cov))
        if not ok_cov:
            raise A.GateStop("covariate_qc_failed")
        d = d.dropna(subset=["education"] + [f"pc{i + 1}" for i in range(A.N_PCS)])
        # The gate and fit must use the same valid endpoint and complete cases.
        if not A.endpoint_qc(d["score"])[0]:
            raise A.GateStop("endpoint_qc_failed")
        if not all(d[f"pc{i+1}"].nunique() > 1 for i in range(A.N_PCS)):
            raise A.GateStop("covariate_qc_failed")

        # ------------------------------------------------------------------------- 4. the design and power gate
        ok_design, t_design, mde = A.design_gate(d)
        gates.append(("design", ok_design, t_design))
        if not ok_design:
            out["decision"] = "HOLD: the adjusted design cannot see the prespecified effect"
            raise A.GateStop(A.design_failure_category(t_design))

        # ---------------------------------------------- 5. the association, reached only with every gate passed
        assoc, se = A.fit(d, d["score"].to_numpy(float))
        out["decision"] = "FITTED: every prespecified gate passed and the primary contrast was estimated"
        sensitivities = A.sensitivity_results(d, all_rows, pcs20_available)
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
        "relatedness_check": "completed" if rel_note else "not reached"}]), counts=[],
        note="A relatedness list that is present and empty is a fact about the release. A list that cannot be "
             "found, or that names nobody in this cohort, is a fact about the workspace and stops the run: "
             "excluding nobody and calling it relatedness QC would be a false claim.")
    for i, (name, ok, t) in enumerate(gates):
        # Gate verdicts only: a coverage percentage combined with sample counts
        # could reveal a small complementary cell; never expose participant counts.
        t = t.copy()
        if "value" in t.columns and "is_count" in t.columns:
            # Keep design quantities only at coarse precision; count rows are blank.
            t["design_value"] = pd.to_numeric(t["value"], errors="coerce").where(~t["is_count"]).round(2)
        t = t.drop(columns=["value", "is_count", "share_present"], errors="ignore")
        C.show(str(4 + i), f"Gate {i + 1} of {len(gates)}: {name}", t,
               counts=[],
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
    if sensitivities is not None:
        C.show("9", "Prespecified primary-contrast sensitivity analyses", sensitivities, counts=[],
               note="Each sensitivity independently clears its endpoint, covariate, design and power checks; "
                    "small sample changes suppress the whole sensitivity. Effects are SD units in each analytic "
                    "sample. Relatedness-retained HC3 is descriptive, not kinship-adjusted; none changes primary.")
    gib = float(C.CFG.get("scan_gib", 0.0))
    C.show("10", "What this run scanned, and what it decided", pd.DataFrame([{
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
