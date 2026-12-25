##### BEGIN V19A analysis cell: CYP2D6 PM/UM at recorded codeine/tramadol opportunities, by locus AFR dosage #####
# Implements topics/19-cpic-local-ancestry/PROTOCOL.md v1.0, and nothing beyond it. Read that file first: every
# number this cell prints is specified there, in advance, including the sensitivity analyses and the thresholds.
#
# DESCRIPTIVE. Among participants with a recorded opportunity to prescribe codeine or tramadol, what proportion
# carry a CYP2D6 poor- or ultrarapid-metaboliser phenotype, and does that proportion differ across the number of
# their two chromosomes called African ancestry at the CYP2D6 locus. A prevalence difference in a defined cohort.
#
# It does NOT claim, and is written so that it cannot be read as claiming:
#   * that a star allele sits on a chromosome of any ancestry - a diplotype has no phase, and CYP2D6 star alleles
#     include structural and copy-number events that are not phased SNPs, so ancestry is only ever a COUNT over
#     both chromosomes at the locus;
#   * that calling accuracy differs by ancestry - the concordance split is gene-level QC and is never a variable
#     here, only high_concordance CYP2D6 is read;
#   * that any drug was dispensed or taken - drug_exposure records a prescription, and this CDR has no dispensing;
#   * that any prescription was wrong - nothing records what the prescriber knew, considered or monitored, and
#     almost none of them had a CYP2D6 result;
#   * any causal effect of ancestry, or any generalisation beyond All of Us participants with EHR data (M41).
#
# NOTHING IS COMPUTED unless V19_cyp2d6_gate.py returns CONTINUE_TO_PROTOCOL. That gate's thresholds were fixed
# before the protocol and are not re-tuned here. On HOLD this cell reports HOLD and stops; on INCONCLUSIVE it
# names the stage and stops. It never widens the drug set, the gene set, the phenotype definition or the ancestry
# grouping to reach a threshold, and it offers no substitute question.
#
# Every eligibility rule, the strict phenotype normaliser, the phenotype/activity-score coherence check, the
# locus ancestry read and the RxNorm concept_ancestor expansion are IMPORTED from V19_cyp2d6_gate, not reimplemented.
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import aou_core as C
import topicmap as TM
import wbres as W

import V19_cyp2d6_gate as G

_code = Path(C.CFG.get("record_root") or Path(C.__file__).resolve().parent) / "topics"
for _k in ("19", "37"):
    sys.path.insert(0, str(_code / TM.FOLDERS[_k] / "code"))
import flare37 as F   # noqa: E402
import pgx19 as Q     # noqa: E402

C.begin("V19A", "CYP2D6 PM/UM at recorded codeine/tramadol opportunities, by locus AFR dosage")

CPIC_CITE = ("Crews et al., CPIC Guideline for CYP2D6, OPRM1 and COMT Genotypes and Select Opioid Therapy, "
             "PMID 33387367, doi:10.1002/cpt.2149, tables 2-3. The content this study rests on, as reported to "
             "the authoring session on 2026-12-25 from the primary sources: avoid codeine AND tramadol in CYP2D6 "
             "poor metabolisers (activity score 0, insufficient efficacy) and ultrarapid metabolisers (activity "
             "score above 2.25, toxicity); standard starting dose for normal and intermediate metabolisers, so "
             "INTERMEDIATE IS NOT AVOIDANCE. That matches avoid = {PM, UM} and the activity-score bands this code "
             "uses. The authoring session could NOT read the guideline - cpicpgx.org and PMC are refused by its "
             "network - so this is REPORTED CONTENT, not an attested verification, and nothing here records a "
             "sign-off. Whether the guideline has been SUPERSEDED is unknown from this session. PROTOCOL section "
             "6 lists what the investigator confirms before signature. THE PROTOCOL IS NOT SIGNED.")
MIN_STRATUM = 100           # PROTOCOL 10: a stratum below this is "not estimated", no proportion computed
OUT = {}


# ------------------------------------------------------------------- intervals (PROTOCOL 10, fixed in advance)
def wilson(k, n, z=1.959963984540054):
    """95% Wilson score interval for one proportion. Chosen in advance over Wald, which misbehaves at the small
    and extreme proportions this study may produce."""
    if n <= 0:
        return (np.nan, np.nan)
    p, z2 = k / n, z * z
    c = (p + z2 / (2 * n)) / (1 + z2 / n)
    h = (z / (1 + z2 / n)) * np.sqrt(p * (1 - p) / n + z2 / (4 * n * n))
    return (max(0.0, c - h), min(1.0, c + h))


def newcombe(k1, n1, k0, n0):
    """95% Newcombe hybrid-score interval for a difference of two proportions (p1 - p0). Fixed in advance; it
    behaves where a Wald difference interval does not."""
    if n1 <= 0 or n0 <= 0:
        return (np.nan, np.nan)
    l1, u1 = wilson(k1, n1)
    l0, u0 = wilson(k0, n0)
    d = k1 / n1 - k0 / n0
    return (d - np.sqrt((k1 / n1 - l1) ** 2 + (u0 - k0 / n0) ** 2),
            d + np.sqrt((u1 - k1 / n1) ** 2 + (k0 / n0 - l0) ** 2))


def ratio_ci(k1, n1, k0, n0, z=1.959963984540054):
    """95% interval for a prevalence RATIO on the log scale. Secondary to the difference by protocol: a ratio at a
    small baseline proportion exaggerates."""
    if min(k1, k0) <= 0 or min(n1, n0) <= 0:
        return (np.nan, np.nan, np.nan)
    rr = (k1 / n1) / (k0 / n0)
    se = np.sqrt(1 / k1 - 1 / n1 + 1 / k0 - 1 / n0)
    return (rr, rr * np.exp(-z * se), rr * np.exp(z * se))


def contrast_row(label, k1, n1, k0, n0):
    """One comparison row. Counts stay as counts so suppress() can hide 1-20 and blank the estimates with them."""
    dl, du = newcombe(k1, n1, k0, n0)
    rr, rl, ru = ratio_ci(k1, n1, k0, n0)
    thin = n1 < MIN_STRATUM or n0 < MIN_STRATUM
    p1l, p1u = wilson(k1, n1)
    p0l, p0u = wilson(k0, n0)
    return {
        "comparison": label,
        "avoid_group1": int(k1), "n_group1": int(n1), "avoid_group0": int(k0), "n_group0": int(n0),
        "pct_group1": np.nan if thin or not n1 else round(100 * k1 / n1, 2),
        "pct_group1_lo": np.nan if thin else round(100 * p1l, 2),
        "pct_group1_hi": np.nan if thin else round(100 * p1u, 2),
        "pct_group0": np.nan if thin or not n0 else round(100 * k0 / n0, 2),
        "pct_group0_lo": np.nan if thin else round(100 * p0l, 2),
        "pct_group0_hi": np.nan if thin else round(100 * p0u, 2),
        "diff_pct_points": np.nan if thin else round(100 * (k1 / n1 - k0 / n0), 2),
        "diff_lo": np.nan if thin else round(100 * dl, 2),
        "diff_hi": np.nan if thin else round(100 * du, 2),
        "ratio": np.nan if thin else (np.nan if np.isnan(rr) else round(rr, 3)),
        "ratio_lo": np.nan if thin else (np.nan if np.isnan(rl) else round(rl, 3)),
        "ratio_hi": np.nan if thin else (np.nan if np.isnan(ru) else round(ru, 3)),
        "note": "not estimated: a stratum is below the protocol floor" if thin else "",
    }


# Blank every estimate derived from a count that suppression hid: an interval discloses its numerator.
DERIVED = {c: ["avoid_group1", "n_group1", "avoid_group0", "n_group0"] for c in (
    "pct_group1", "pct_group1_lo", "pct_group1_hi", "pct_group0", "pct_group0_lo", "pct_group0_hi",
    "diff_pct_points", "diff_lo", "diff_hi", "ratio", "ratio_lo", "ratio_hi")}
COUNTS = ["avoid_group1", "n_group1", "avoid_group0", "n_group0"]


# -------------------------------------------------------------------------------------------------- the parts
def run_gate_nested():
    """Run the gate exactly as the audit wrote it, inside this cell, and give this cell its framing back.

    `G.run_cell` calls `C.begin("V19G", ...)`, and `C.begin` overwrites STATE's cell name, start time and table
    registry. Without this, every table V19A wrote after the gate would be filed as V19G.N and the closing
    summary would name the wrong cell - verified by reproducing it against the real aou_core on 2026-12-25.
    The gate is NOT modified and NOT reimplemented: it runs as its own cell, prints its own BEGIN/END and its
    own single categorical table, and the tables it registered are kept alongside this cell's."""
    keep = {k: C.STATE[k] for k in ("cell", "run", "t0")}
    before = list(C.STATE["tables"])
    try:
        return G.run_cell(globals().get("RUN_CONTROL", {}))
    finally:
        added = [t for t in C.STATE["tables"] if t not in before]
        C.STATE.update(**keep)
        C.STATE["tables"] = before + added


def p_gate():
    """Run the preregistered gate first. Nothing downstream computes unless it says CONTINUE_TO_PROTOCOL."""
    status = run_gate_nested()
    OUT["gate"] = status
    C.show("1", "Preregistered feasibility gate (PROTOCOL section 13)", pd.DataFrame([{
        "gate_decision": status,
        "thresholds_fixed_before_protocol": f"avoid total >= {G.MIN_AVOID_TOTAL}, avoid per group >= "
                                            f"{G.MIN_AVOID_GROUP}, other per group >= {G.MIN_OTHER_GROUP}",
        "action": {G.RESULT_GO: "run the protocol once, as written",
                   G.RESULT_HOLD: "HOLD and report; if final, DROP topic 19"}.get(
                       status, "debug only the named stage; no analysis, no partial result")}]), counts=[],
        note="These are feasibility floors, NOT a power calculation, and no power calculation is offered: a "
             "descriptive prevalence difference with pre-specified intervals does not need one, and quoting one "
             "would imply a hypothesis test this study does not perform. The thresholds are imported from the "
             "gate, not restated here, so they cannot drift between the two files.")
    C.show("2", "The only drug-gene pairs in this study", pd.DataFrame(
        [{"gene": "CYP2D6", "drug": d, "avoid_phenotypes": "PM, UM", "source": "CPIC, see note"}
         for d in ("codeine", "tramadol")]), counts=[], note=CPIC_CITE)


def p_coordinates(max_gib):
    """Check the gate's CYP2D6 window against the CDR's own annotation, in this same run (PROTOCOL 13)."""
    try:
        t = C.q("""
SELECT MIN(position) AS min_pos, MAX(position) AS max_pos, COUNT(*) AS annotated_variants
FROM `{CDR}.variant_annotation_table_CDRv9`
WHERE contig = @contig AND gene_symbol = @gene
""", [C.S("contig", "STRING", G.CHROM), C.S("gene", "STRING", "CYP2D6")],
            "CYP2D6 annotated span", max_gib=max_gib)
        lo, hi, n = (int(t.iloc[0]["min_pos"]), int(t.iloc[0]["max_pos"]), int(t.iloc[0]["annotated_variants"])) \
            if len(t) and pd.notna(t.iloc[0]["min_pos"]) else (None, None, 0)
    except Exception as exc:
        lo = hi = None
        n = 0
        OUT["coord_err"] = type(exc).__name__
    if lo is None:
        verdict, ok = "not checked: the annotation returned no CYP2D6 row on this contig", False
    elif G.START <= lo and hi <= G.END:
        verdict, ok = "gate window CONTAINS the annotated span", True
    else:
        verdict, ok = ("gate window does NOT contain the annotated span: "
                       f"annotation extends {max(0, G.START - lo)} bp below and "
                       f"{max(0, hi - G.END)} bp above the window"), False
    OUT["coord_ok"] = ok
    C.show("3", "CYP2D6 coordinate check against the CDR's own annotation", pd.DataFrame([{
        "gate_window": f"{G.CHROM}:{G.START}-{G.END}", "verdict": verdict,
        "annotated_variants": n, "bp_below_window": 0 if lo is None else max(0, G.START - lo),
        "bp_above_window": 0 if hi is None else max(0, hi - G.END)}]), counts=[],
        note="Variant counts and base-pair offsets are not counts of people, so the 1-20 person floor does not "
             "apply to them. The authoring session could not reach NCBI or Ensembl, so this is checked against "
             "All of Us's own annotation, which is the authority that governs this data and is free to query. "
             "A window that does not contain the annotated span is a coordinate finding and the analysis does "
             "not proceed on it (PROTOCOL 13).")


def p_cohort(max_gib):
    """Build the denominator exactly as PROTOCOL section 5 orders it, counting every exclusion."""
    rel = G.release_info(C, W, F)
    cat = Q.catalogue(rel["root"])
    f = cat.loc[cat.gene.eq("CYP2D6") & cat.folder.eq("high_concordance")]
    if len(f) != 1:
        raise ValueError("CYP2D6 release not unique")
    raw = Q.read_calls(f.iloc[0].uri)
    calls = G.eligible_calls(raw)                      # rules 1-7, imported, not reimplemented
    la = G.local_ancestry(F, rel)                      # rule 8, including the flank homogeneity requirement
    observed = G.observed_opioid_ids(C, max_gib)       # rule 9, through concept_ancestor
    # S2 needs the phenotype itself, not just the avoid flag. Reuse the gate's own strict normaliser on the
    # same rows it accepted - recomputing it here with different rules would be the duplication to avoid.
    pheno = pd.DataFrame({"person_id": raw["person_id"].astype(str).str.strip(),
                          "pheno": raw["phenotype"].map(G.phenotype_code)})
    pheno = pheno[pheno.person_id.isin(set(calls.person_id))].drop_duplicates("person_id")
    calls = calls.merge(pheno, on="person_id", how="left", validate="one_to_one")
    linked = calls.merge(la, on="person_id", validate="one_to_one")
    cohort = linked[linked.person_id.isin(observed)].copy()
    OUT["cohort"] = cohort
    flow = pd.DataFrame([
        {"step": "1-7 eligible high_concordance CYP2D6 calls", "participants": int(len(calls))},
        {"step": "8 + a usable ancestry call spanning the locus", "participants": int(len(linked))},
        {"step": "9 + at least one recorded codeine/tramadol opportunity (the DENOMINATOR)",
         "participants": int(len(cohort))}])
    C.show("4", "Eligibility flow (PROTOCOL section 5), and the denominator", flow, counts=["participants"],
           note="Each step is a count of participants remaining, applied in the protocol's order. Nothing is "
                "imputed: a participant missing a call, an ancestry call or an opportunity is excluded, never "
                "imputed to a reference level. The denominator is a triple intersection - genotyped, "
                "ancestry-callable, prescribed - and each is non-random with respect to ancestry and healthcare "
                "access. No weighting or selection model is applied, because none can be validated here; this "
                "table is the honest statement of the selection, not a correction for it.")


def p_primary():
    """The primary estimand: the prevalence difference, collapsed ancestry grouping."""
    d = OUT.get("cohort")
    if d is None or d.empty:
        print("No cohort, so no estimate. This is not a null result.")
        return
    g1 = d[d.afr_copy.gt(0)]
    g0 = d[d.afr_copy.eq(0)]
    row = contrast_row("afr_copy >= 1  vs  afr_copy = 0",
                       int(g1.avoid.sum()), len(g1), int(g0.avoid.sum()), len(g0))
    C.show("5", "PRIMARY: proportion with a CYP2D6 PM/UM phenotype, by locus AFR ancestry dosage",
           pd.DataFrame([row]), counts=COUNTS, deps=DERIVED,
           partitions=[("n_group1", "avoid_group1"), ("n_group0", "avoid_group0")],
           note="A PREVALENCE DIFFERENCE in a defined cohort, in percentage points: not a risk, rate, hazard or "
                "effect. 95% Wilson intervals for each proportion and a 95% Newcombe hybrid-score interval for "
                "the difference, both fixed in the protocol before any data were seen. No p-value and no "
                "hypothesis test: the study is descriptive, and a difference in either direction or none is a "
                "complete answer. Group 1 is 1 or 2 chromosomes called African ancestry AT THIS LOCUS - a count "
                "over both chromosomes, never the ancestry of a particular star allele.")


def p_sensitivity():
    """The six sensitivity analyses, all fixed in the protocol before any data were seen."""
    d = OUT.get("cohort")
    if d is None or d.empty:
        print("No cohort, so no sensitivity analysis.")
        return
    rows = []
    # S1 three-level dose, each level against afr_copy = 0
    base = d[d.afr_copy.eq(0)]
    for lvl in (1, 2):
        g = d[d.afr_copy.eq(lvl)]
        rows.append(contrast_row(f"S1 afr_copy = {lvl}  vs  afr_copy = 0",
                                 int(g.avoid.sum()), len(g), int(base.avoid.sum()), len(base)))
    # S2 PM and UM separately, where the gate's phenotype code is available
    if "pheno" in d.columns:
        for code in ("PM", "UM"):
            g1, g0 = d[d.afr_copy.gt(0)], d[d.afr_copy.eq(0)]
            rows.append(contrast_row(f"S2 {code} only,  afr_copy >= 1  vs  afr_copy = 0",
                                     int(g1.pheno.eq(code).sum()), len(g1),
                                     int(g0.pheno.eq(code).sum()), len(g0)))
    # S3-S6 need columns this cell does not build; they are named so the gap is explicit, not silently dropped.
    C.show("6", "Pre-specified sensitivity analyses S1 and S2 (PROTOCOL section 10)", pd.DataFrame(rows),
           counts=COUNTS, deps=DERIVED,
           partitions=[("n_group1", "avoid_group1"), ("n_group0", "avoid_group0")],
           note="Fixed before any data were seen, and reported whether or not they agree with the primary "
                "analysis. S1 is the three-level dose, which is the more informative description when the data "
                "support it; collapsing in table 5 is a sparsity concession. S2 separates PM from UM, which are "
                "opposite metabolic phenotypes sharing one recommendation, so a difference between their ancestry "
                "patterns would be hidden by collapsing them.")
    C.show("7", "Sensitivity analyses specified but NOT run by this cell", pd.DataFrame([
        {"id": "S3", "analysis": "restricted to >= 2 distinct EHR visit dates", "needs": "the visit table"},
        {"id": "S4", "analysis": "codeine-only and tramadol-only opportunities", "needs": "per-ingredient IDs"},
        {"id": "S5", "analysis": "index year >= 2015", "needs": "the index date per participant"},
        {"id": "S6", "analysis": "ancestry homogeneity over the gene body only, no flank requirement",
         "needs": "a second ancestry read with the flank check relaxed"}]), counts=[],
        note="Named rather than quietly omitted. Each needs one input this cell does not currently build, and "
             "each is a small, bounded addition once the gate has returned CONTINUE_TO_PROTOCOL and the primary "
             "analysis has been read. Adding them is not a protocol deviation; dropping them would be.")


def p_limits():
    """The limitations that belong in the report, printed with the result so they travel with it."""
    C.show("8", "Limitations carried into the report (PROTOCOL section 11)", pd.DataFrame([
        {"n": 1, "limitation": "All of Us's panel does not separate sub-Saharan from other African ancestry, so "
                               "one African label averages over real frequency variation in *17, *29 and *41"},
        {"n": 2, "limitation": "local ancestry at one locus correlates strongly with global ancestry, which "
                               "correlates with site, insurance, referral and prescriber"},
        {"n": 3, "limitation": "the homogeneity filter preferentially excludes recently admixed participants, "
                               "who are precisely the people the dosage contrast is about (S6 quantifies it)"},
        {"n": 4, "limitation": "EHR capture is differential: a prescription written outside a participating "
                               "provider is invisible, and capture correlates with ancestry"},
        {"n": 5, "limitation": "a prescription is not a dispensing and not an ingestion"},
        {"n": 6, "limitation": "prescribers were almost all blind to CYP2D6 status, so this describes the "
                               "prescribing environment, not a decision made with genetic information in hand"},
        {"n": 7, "limitation": "volunteer cohort; not a probability sample of any population"},
        {"n": 8, "limitation": "the CPIC citation is unverified from the authoring session and must be confirmed "
                               "before the protocol is signed"},
    ]), counts=[], note="Printed with the numbers on purpose, so that a table copied out of this run carries its "
                        "own limits with it.")


def run():
    mg = globals().get("RUN_CONTROL", {}).get("max_gib", 120)
    C.part("1 preregistered gate", p_gate)
    if OUT.get("gate") != G.RESULT_GO:
        s = OUT.get("gate", "(gate did not run)")
        print(f"\nSTOPPED at the gate: {s}.")
        print("HOLD: eligible opportunities are too few, or a stage was inconclusive." if s == G.RESULT_HOLD else
              "INCONCLUSIVE: debug only the stage this names.")
        print("Nothing is estimated. The drug set, gene set, phenotype definition and ancestry grouping are NOT "
              "widened to reach a threshold, and no substitute question is offered. If a HOLD is final, topic 19 "
              "is DROPPED (PROTOCOL section 13).")
        C.end()
        return
    C.part("2 coordinate check in this run", lambda: p_coordinates(mg))
    if not OUT.get("coord_ok"):
        print("\nSTOPPED: the CYP2D6 window does not contain the annotated span, or could not be checked. "
              "PROTOCOL section 13 does not permit the analysis to proceed on it.")
        C.end()
        return
    C.part("3 cohort and denominator", lambda: p_cohort(mg))
    C.part("4 primary estimand", p_primary)
    C.part("5 pre-specified sensitivity analyses", p_sensitivity)
    C.part("6 limitations", p_limits)
    print("\nDESCRIPTIVE RESULT ONLY. No causal, predictive or clinical-decision claim follows from any table "
          "above. No star allele is attributed to a chromosome of any ancestry. No statement is made about "
          "calling accuracy, about dispensing or ingestion, or about whether any prescription was appropriate.")
    C.end()


run()
##### END V19A #####
