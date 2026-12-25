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
import numpy as np
import pandas as pd

import aou_core as C
import V19_cyp2d6_gate as G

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
        return G.run_cell(globals().get("RUN_CONTROL", {}), _analysis_inputs=OUT.setdefault("inputs", {}))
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
    """Use exactly the gate's validated in-memory inputs; no second genomic or EHR extraction."""
    inp = OUT.get("inputs", {})
    if not {"calls", "la", "body", "records", "coverage"}.issubset(inp):
        raise RuntimeError("validated gate inputs are missing")
    calls, la, records = inp["calls"], inp["la"], inp["records"]
    linked = calls.merge(la, on="person_id", validate="one_to_one")
    cohort = linked.merge(records, on="person_id", validate="one_to_one")
    body = calls.merge(inp["body"], on="person_id", validate="one_to_one").merge(
        records, on="person_id", validate="one_to_one")
    if cohort.empty or not set(cohort.person_id).issubset(set(body.person_id)):
        raise RuntimeError("strict cohort/body sensitivity mismatch")
    # Guard against an accidental mismatch between gate and actual estimator.
    if G.gate(calls, la, set(records.person_id)) != G.RESULT_GO:
        raise RuntimeError("analysis inputs no longer satisfy preliminary gate")
    OUT["cohort"], OUT["body_cohort"] = cohort, body
    OUT["universe"] = pd.Index(calls.person_id)
    labels = ("1-7 eligible high_concordance CYP2D6 calls",
              "8 + a usable ancestry call spanning the locus",
              "9 + at least one recorded codeine/tramadol opportunity (the DENOMINATOR)")
    flow = []
    for label, d in zip(labels, (calls, linked, cohort)):
        flow.append({"step": label, "participants": len(d)})
        OUT.setdefault("members", {})[("flow", label)] = set(d.person_id)
    OUT["flow"] = flow
    OUT["coverage"] = inp["coverage"]
    # No raw cohort files or participant rows are written to disk. Release
    # tables are built after ALL analyses, using the same membership universe.
    OUT.pop("inputs", None)


def add_contrast(label, g1, g0, event="avoid"):
    """Unmasked internal arithmetic and identifying membership sets for the final audit only."""
    row = contrast_row(label, int(g1[event].sum()), len(g1), int(g0[event].sum()), len(g0))
    members = OUT.setdefault("members", {})
    for name, d in (("group1", g1), ("group0", g0)):
        members[(label, "n_" + name)] = set(d.person_id)
        members[(label, "avoid_" + name)] = set(d.loc[d[event].astype(bool), "person_id"])
    return row


def collapsed(label, d, event="avoid"):
    return add_contrast(label, d[d.afr_copy.gt(0)], d[d.afr_copy.eq(0)], event=event)


def p_primary():
    """Calculate the primary estimand internally; release happens only after all sensitivities."""
    d = OUT.get("cohort")
    if d is None or d.empty:
        raise RuntimeError("no eligible analysis cohort")
    OUT["primary"] = collapsed("afr_copy >= 1  vs  afr_copy = 0", d)


def p_sensitivity():
    """All six prespecified sensitivities, without any result-based selection or extra data fetch."""
    d, body = OUT.get("cohort"), OUT.get("body_cohort")
    need = {"pheno", "index_date", "has_codeine", "has_tramadol", "distinct_visit_dates"}
    if d is None or d.empty or body is None or not need.issubset(d.columns):
        raise RuntimeError("prespecified sensitivity inputs are missing")
    rows = []
    base = d[d.afr_copy.eq(0)]
    for lvl in (1, 2):
        rows.append(add_contrast(f"S1 afr_copy = {lvl}  vs  afr_copy = 0", d[d.afr_copy.eq(lvl)], base))
    for code in ("PM", "UM"):
        rows.append(collapsed(f"S2 {code} only,  afr_copy >= 1  vs  afr_copy = 0",
                              d.assign(phenotype_event=d.pheno.eq(code)), event="phenotype_event"))
    rows.append(collapsed("S3 at least two distinct EHR visit dates", d[d.distinct_visit_dates.ge(2)]))
    rows.append(collapsed("S4 codeine only", d[d.has_codeine & ~d.has_tramadol]))
    rows.append(collapsed("S4 tramadol only", d[d.has_tramadol & ~d.has_codeine]))
    rows.append(collapsed("S5 earliest qualifying prescription in 2015 or later",
                          d[d.index_date.ge(pd.Timestamp("2015-01-01"))]))
    rows.append(collapsed("S6 body-only ancestry homogeneity, no flank requirement", body))
    OUT["sensitivity"] = rows


def mask_release(flow, primary, sensitivity, members, universe, core):
    """Joint disclosure gate across actual overlapping eligibility/contrast cells.

    All calculations and membership sets stay in memory. The shared linear-span
    checker detects derivable small membership atoms across the flow and every
    contrast (including PM/UM and mutually-exclusive ingredient analyses).
    Any hidden source count blanks all dependent estimates for that comparison.
    Row-level suppression still runs when the tables are saved; this does not
    replace Jonathan's final approval of cross-table/figure/text release.
    """
    masks = {key: universe.isin(ids) for key, ids in members.items()}
    hidden, counts = core.leak_hidden(masks, np.ones(len(universe), dtype=bool))
    # A small difference between nested released counts can span more than one
    # membership atom. Check those direct subtraction pairs explicitly as well.
    keys = list(members)
    for small in keys:
        for large in keys:
            if (small not in hidden and large not in hidden
                    and 1 <= counts[large] - counts[small] <= core.hide_max()
                    and members[small].issubset(members[large])):
                hidden.add(small)
    flow = [dict(row) for row in flow]
    rows = [dict(primary), *map(dict, sensitivity)]
    for row in flow:
        key = ("flow", row["step"])
        if counts[key] != row["participants"]:
            raise RuntimeError("flow membership count mismatch")
        if key in hidden:
            row["participants"] = np.nan
    for row in rows:
        label = row["comparison"]
        withheld = False
        for col in COUNTS:
            key = (label, col)
            if counts[key] != row[col]:
                raise RuntimeError("contrast membership count mismatch")
            if key in hidden:
                row[col] = np.nan
                withheld = True
        if withheld:
            for col in DERIVED:
                row[col] = np.nan
            row["note"] = "withheld by joint disclosure review"
    return pd.DataFrame(flow), pd.DataFrame(rows[:1]), pd.DataFrame(rows[1:])


def p_release():
    """One release pass after the fixed analysis, not during its development or computation."""
    if not {"flow", "primary", "sensitivity", "members", "universe", "coverage"}.issubset(OUT):
        raise RuntimeError("analysis incomplete; no numeric release")
    flow, primary, sens = mask_release(OUT["flow"], OUT["primary"], OUT["sensitivity"],
                                      OUT["members"], OUT["universe"], C)
    C.show("4", "Eligibility flow (PROTOCOL section 5), and the denominator", flow, counts=["participants"],
           note="The denominator is the triple intersection of genotyped, ancestry-callable and prescribed. "
                "No imputation or selection weighting. A blank is withheld by joint disclosure review.")
    C.show("5", "PRIMARY: proportion with a CYP2D6 PM/UM phenotype, by locus AFR ancestry dosage",
           primary, counts=COUNTS, deps=DERIVED,
           partitions=[("n_group1", "avoid_group1"), ("n_group0", "avoid_group0")],
           note="A descriptive PREVALENCE DIFFERENCE in percentage points, not a risk or causal effect. "
                "95% Wilson group intervals, Newcombe hybrid-score difference interval. No p-value. "
                "Group 1 is one or two African-ancestry chromosomes AT THIS LOCUS, not the ancestry of a star allele.")
    C.show("6", "All prespecified sensitivity analyses S1-S6 (PROTOCOL section 10)", sens,
           counts=COUNTS, deps=DERIVED,
           partitions=[("n_group1", "avoid_group1"), ("n_group0", "avoid_group0")],
           note="All comparisons fixed in advance, regardless of whether they agree with the primary. "
                "S4 excludes people with both ingredients; S5 uses the first recorded qualifying start. "
                "S6 reuses the same markers but drops the flank requirement. "
                "Sparse comparisons are not estimated; blank cells can be withheld by joint disclosure review.")
    cov = OUT["coverage"]
    C.show("7", "RxNorm expansion and observed concept coverage", pd.DataFrame([
        {"ingredient": drug, "expanded_concepts": cov[drug+"_concepts"], "observed_concepts": cov[drug+"_used"]}
        for drug in ("codeine", "tramadol")]), counts=[],
        note="These are concept counts, not people or prescriptions. Both roots and their descendants are included.")
    # The release artifact has no person-level identifiers. All other internal
    # inputs remain in the Workbench; don't print or save the membership sets.
    for key in ("members", "universe", "cohort", "body_cohort"):
        OUT.pop(key, None)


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
    if getattr(C, "STATE", {}).get("failed"):
        print("STOPPED: cohort incomplete; no numeric release. Debug inside the Workbench.")
        C.end()
        return
    C.part("4 primary estimand", p_primary)
    C.part("5 pre-specified sensitivity analyses", p_sensitivity)
    if getattr(C, "STATE", {}).get("failed") or not {"primary", "sensitivity"}.issubset(OUT):
        print("STOPPED: analysis incomplete; no numeric release. Debug inside the Workbench.")
        C.end()
        return
    C.part("6 final joint disclosure review", p_release)
    C.part("7 limitations", p_limits)
    print("\nDESCRIPTIVE RESULT ONLY. No causal, predictive or clinical-decision claim follows from any table "
          "above. No star allele is attributed to a chromosome of any ancestry. No statement is made about "
          "calling accuracy, about dispensing or ingestion, or about whether any prescription was appropriate.")
    C.end()


run()
##### END V19A #####
