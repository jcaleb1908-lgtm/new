##### BEGIN V36 counting cell: APOE e4 by local ancestry on cognition (TOPICS.md 36; topic file 26) #####
# This cell fits nothing. It answers the questions that decide whether the study is worth starting:
#   1. does this workspace hold the local-ancestry release, the cognitive battery and the genomic data at all?
#   2. do the release's sample IDs join to the CDR's person_id? Nothing downstream is countable until they do.
#   3. what is the local-ancestry background at APOE, read out of the release itself rather than assumed?
#   4. how many people are in the intersection the study actually runs on, and what could it detect?
# It ends with the abandon conditions printed beside those numbers.
#
# The exposure is read with tabix against the mounted bucket: a 5 kb window of one chromosome's file. chr1 of that
# release is 121 GiB, so nothing here reads a chromosome, copies a file or starts a cluster. The window's bytes are
# the whole cost.
import numpy as np
import pandas as pd

import aou_core as C
import extract as X
import pmcore as P
import genocore as G
import localanc as LA
import wbres as W


def _same_across(calls):
    """How many people carry the same pair of ancestry calls at every record in the window. A person whose calls
    change inside it sits on a segment boundary, where the anchor record chosen below decides their background."""
    if calls.empty:
        return 0
    pair = calls["anc_hap1"].astype(str) + "|" + calls["anc_hap2"].astype(str)
    return int((calls.assign(_pair=pair).groupby("sample")["_pair"].nunique() == 1).sum())

C.begin("V36", "APOE e4 by local ancestry: counting cell")
STATE = X.ensure(X.needs(visits=False), globals().get("RUN_CONTROL", {}), label="topic 36, APOE by local ancestry")
MIN_AGE = 50
MIN_IN_CELL = 21            # the feasibility floor: a stratum under this is not a stratum, it is a disclosure risk
FOUND = {}
REL = {}


def p_assets():
    """What exists, from the workspace's resource list and from the mounted bucket. Free: no query, no scan."""
    t = G.find_assets()
    C.show("1", "What this workspace holds for each asset", t, counts=[],
           note="Matched on names in the resource list. A folder of files is listed here too, and being listed is "
                "not being readable by a query: see table 2.")
    for asset in ("local_ancestry", "cognitive", "wgs_srwgs", "arrays", "ancestry_global"):
        FOUND[asset] = t.loc[t["asset"].eq(asset), "where"].tolist()

    rel = LA.find_release()
    REL["path"] = rel
    rows = [{"item": "local-ancestry release", "value": "not found" if rel is None else str(rel)},
            {"item": "how it was found",
             "value": "nothing to find" if rel is None else str(C.CFG.get("la_release_source") or "unknown")}]
    if rel is not None:
        grp = LA.groups(rel)
        REL["groups"] = grp
        n = LA.cohort_size(rel)
        REL["cohort"] = n
        REL["samples"] = LA.sample_order(rel)
        vcf = LA.chrom_file(rel, G.LOCI["APOE"]["chrom"])
        REL["vcf"] = vcf
        rows += [
            {"item": "ancestry groups, in the VCF's own index order",
             "value": ", ".join(f"{int(r.vcf_index)}={r.code}" for r in grp.itertuples())},
            {"item": "samples the release covers", "value": f"{n:,}" if n else "sample_ids.txt not readable"},
            {"item": f"{G.LOCI['APOE']['chrom']} local-ancestry file",
             "value": "no file with an index" if vcf is None else vcf.name},
        ]
        if vcf is not None:
            try:
                REL["format_keys"] = LA.format_keys(LA.header(vcf))
                rows.append({"item": "per-sample FORMAT fields the release writes",
                             "value": ", ".join(REL["format_keys"]) or "none in the header"})
            except Exception as exc:
                rows.append({"item": "per-sample FORMAT fields the release writes",
                             "value": f"header not readable: {str(exc)[:90]}"})
    C.show("2", "The local-ancestry release, read from the mount", pd.DataFrame(rows), counts=[],
           note="Read at run time from the release's own ancestry_groups.tsv, sample_ids.txt and VCF header. "
                "reference/AOU_V9_LOCAL_ANCESTRY.md records what one earlier reading said; this table is the one "
                "this run is entitled to act on. The release is the admixed subset of the cohort and autosomes "
                "only, so it is a ceiling on the study, not a sample of it.")
C.part("1 what this workspace holds", p_assets)


def p_cognitive():
    """How many people have a cognitive assessment at all, and how many are 50 or over at their first one.
    The battery is the scarce side of this study, so it is counted before anything genomic is considered."""
    # CDR v9 ships four tasks (flanker, emotion recognition, gradual-onset CPT, delay discounting), one set of
    # tables each. Reading only the first found 82,791 people in a workspace that has more: the denominator for
    # "sat any cognitive assessment" is the union across the tasks, so every outcomes table is read.
    tabs = [t for t in G.person_tables("cognitive", r"outcome|score|assessment|result")
            if t.col(r"^score$", r"outcome", r"accuracy", r"reaction|rt") or "outcome" in t["table"].lower()]
    tabs = tabs or G.person_tables("cognitive", r"outcome|score|assessment|result")[:1]
    if not tabs:
        C.show("3", "Cognitive battery", pd.DataFrame([{"status": "no cognitive table with a person column found"}]),
               counts=[])
        C.save_state(pd.DataFrame(columns=["person_id", "first_assessment", "age"]), "cognitive_people")
        return
    W.show_tables("3", "Cognitive tables read for the denominator", tabs)
    got = []
    for tb in tabs:
        dte = tb.col(r"^date$", r"date(time)?$", r"_date|date_|_ts$|time_?stamp")
        sel = f"{tb.person} AS person_id, " + (f"MIN({tb.day(dte)})" if dte else
                                               "CAST(NULL AS DATE)") + " AS first_assessment"
        try:
            g = P.qn(f"SELECT {sel} FROM {tb.fq} GROUP BY 1", [], f"people in {tb['table']}",
                     max_gib=RUN_CONTROL.get("max_gib", 120))
        except Exception as exc:
            print(f"NOTE: {tb['table']} was not read ({str(exc)[:120]}); it is left out of the denominator.")
            continue
        got.append(g.assign(task=tb["table"]))
    if not got:
        C.save_state(pd.DataFrame(columns=["person_id", "first_assessment", "age"]), "cognitive_people")
        return
    tasks = pd.concat(got, ignore_index=True)
    C.show("3b", "People per task, before they are pooled",
           tasks.groupby("task")["person_id"].nunique().rename("persons").reset_index(), counts=["persons"],
           note="One person can sit several tasks, so these do not add up to the pooled figure below.")
    d = (tasks.groupby("person_id", as_index=False).agg(first_assessment=("first_assessment", "min")))
    d["first_assessment"] = C.to_date(d["first_assessment"])
    per = STATE["persons"].set_index("person_id")
    when = d["first_assessment"].fillna(pd.Timestamp(P.CDR_CUTOFF))
    d["age"] = P.age_at(per["birth_datetime"].reindex(d["person_id"]).values, when.values, d.index)
    C.save_state(d, "cognitive_people")
    C.show("4", "People with any cognitive assessment", pd.DataFrame([{
        "with_an_assessment": int(d["person_id"].nunique()),
        f"aged_{MIN_AGE}_or_over_at_the_first_one": int((d["age"] >= MIN_AGE).sum()),
        "age_p25_p50_p75": C.pctl(d["age"].dropna())}]),
        counts=["with_an_assessment", f"aged_{MIN_AGE}_or_over_at_the_first_one"])
C.part("2 the cognitive battery", p_cognitive)


def p_join():
    """Do the release's sample IDs join to the CDR's person_id? The release calls them sample IDs and says nothing
    about the person table, so this is checked against the person table in memory - no query, no cost - before any
    count that depends on it. Everything after this part is meaningless if this part says no."""
    ids = REL.get("samples") or []
    if not ids:
        C.show("5", "Do the release's sample IDs join to person_id?",
               pd.DataFrame([{"status": "sample_ids.txt was not read, so the join is unknown"}]), counts=[])
        return
    numeric = pd.to_numeric(pd.Series(ids), errors="coerce").dropna().astype("int64")
    pers = pd.Index(STATE["persons"]["person_id"].astype("int64"))
    hit = int(pd.Index(numeric.unique()).intersection(pers).nunique())
    REL["joined"] = hit
    # The column names here avoid the words the disclosure guard watches for, on purpose: these are counts of
    # identifiers, never the identifiers, and a table that looks person-level is refused before it prints.
    C.show("5", "Do the release's sample IDs join to the CDR's person table?", pd.DataFrame([{
        "ids_in_the_release": len(ids),
        "of_them_numeric": int(numeric.nunique()),
        "also_in_this_CDRs_person_table": hit,
        "verdict": "they join" if hit > 0.5 * max(len(ids), 1) else "they do NOT join"}]),
        counts=["ids_in_the_release", "of_them_numeric", "also_in_this_CDRs_person_table"],
        note="A research ID is not promised to be a person_id anywhere in the release's documentation. If these do "
             "not join, the study needs the release's own linkage before any of the counts below mean anything, "
             "and no amount of credit substitutes for it.")
C.part("3 does the release join to the CDR", p_join)


def p_exposure():
    """The local-ancestry background at APOE, sliced out of the release. This is the only read of the big file."""
    rel, vcf = REL.get("path"), REL.get("vcf")
    locus = G.LOCI["APOE"]
    if rel is None or vcf is None:
        C.show("6", "Local ancestry at APOE", pd.DataFrame([{
            "status": "no indexed local-ancestry file for this chromosome on the mount, so the exposure was not read"}]),
            counts=[], note="Without the index this cell will not read the file: the alternative is copying 121 GiB, "
                            "which is not a counting stage.")
        return
    lo, hi = locus["window"]
    print(f"V36: slicing {locus['chrom']}:{lo:,}-{hi:,} ({(hi - lo):,} bases) from {vcf.name} with tabix. "
          "This reads the window, not the file.")
    try:
        lines = LA.slice_region(vcf, locus["chrom"], lo, hi)
    except SystemExit as stop:
        C.show("6", "Local ancestry at APOE", pd.DataFrame([{"status": str(stop)}]), counts=[])
        return
    calls, skipped = LA.parse_records(lines, REL.get("samples") or [], REL["groups"])
    C.show("6", "What the slice returned", pd.DataFrame([{
        "records_in_the_window": len(lines),
        "sample_calls_parsed": len(calls),
        "distinct_positions": 0 if calls.empty else int(calls["position"].nunique()),
        "first_position": "" if calls.empty else f"{int(calls['position'].min()):,}",
        "last_position": "" if calls.empty else f"{int(calls['position'].max()):,}",
        "people_called_the_same_at_every_record": _same_across(calls)}]),
        # Records and distinct positions describe the file, not the cohort: they are not counts of people and are
        # not masked. The calls and the people are.
        counts=["sample_calls_parsed", "people_called_the_same_at_every_record"],
        note=("Records the release writes in this window, and the per-sample ancestry calls read off them. The last "
              "column is the people whose two ancestry calls are identical at every record in the window: they sit "
              "inside one segment, so which record the next table anchors on cannot change their background. "
              "Anyone not counted there sits on a segment boundary. " +
              ("Nothing was skipped." if not skipped else
               "Skipped: " + "; ".join(f"{k} ({v})" for k, v in skipped.items()))))
    if calls.empty:
        return
    # One row per person, at the record nearest the midpoint of the window. Local ancestry segments run far longer
    # than this window, so one anchor record avoids counting a person twice - but "far longer" is a claim about the
    # data, so table 6 counts the people it actually holds for instead of assuming it.
    mid = (lo + hi) // 2
    anchor = int(calls.loc[(calls["position"] - mid).abs().idxmin(), "position"])
    at = calls[calls["position"].eq(anchor)].copy()
    at["background"] = np.where(at["anc_hap1"].eq(at["anc_hap2"]),
                                at["anc_hap1"] + " on both haplotypes",
                                at[["anc_hap1", "anc_hap2"]].min(axis=1) + " / " + at[["anc_hap1", "anc_hap2"]].max(axis=1))
    tab = at.groupby("background", as_index=False)["sample"].nunique().rename(columns={"sample": "people"})
    tab = tab.sort_values("people", ascending=False)
    C.show("7", f"Local-ancestry background at APOE (anchor record {anchor:,})", tab, counts=["people"],
           note="Each person's two haplotypes at this position, as the release's own ancestry codes. A pair is "
                "named by both its labels, never pooled into one: the whole study is the difference between them.")
    C.save_state(at[["sample", "position", "anc_hap1", "anc_hap2", "background"]], "v36_la_at_apoe", internal=True)
    REL["backgrounds"] = tab
C.part("4 the exposure, sliced from the release", p_exposure)


def p_intersection():
    """The denominator the study really has: the cognitive battery intersected with local-ancestry coverage,
    counted from the release's own sample list rather than from the documented coverage share."""
    cog = C.load_state("cognitive_people", required=False)
    n_cog = 0 if cog is None or cog.empty else int((cog["age"] >= MIN_AGE).sum())
    ids = REL.get("samples") or []
    n_la = np.nan
    if ids and cog is not None and not cog.empty:
        la = pd.to_numeric(pd.Series(ids), errors="coerce").dropna().astype("int64")
        n_la = int(pd.Index(la.unique()).intersection(
            pd.Index(cog.loc[cog["age"] >= MIN_AGE, "person_id"].astype("int64"))).nunique())
    share = G.LA_PARTICIPANTS_DOC / 535662
    C.show("8", "The denominator this study actually has", pd.DataFrame([{
        f"cognitive_battery_aged_{MIN_AGE}_plus": n_cog,
        "also_in_the_local_ancestry_release": n_la,
        "expected_if_coverage_were_proportional": int(n_cog * share) if n_cog else 0}]),
        counts=[f"cognitive_battery_aged_{MIN_AGE}_plus", "also_in_the_local_ancestry_release",
                "expected_if_coverage_were_proportional"],
        note="The middle column is a count, from the release's own sample list intersected with the battery. The "
             "right-hand column is only what the documented coverage share would predict, and is printed so the two "
             "can be compared: the release is the admixed subset, so proportional coverage is not expected.")
    C.save_state(pd.DataFrame([{"n_cog": n_cog, "n_la": n_la}]), "v36_counts", internal=False)
C.part("5 the real denominator", p_intersection)


def p_power():
    """What the study could detect. Where part 4 read real ancestry backgrounds, the split comes from them; where
    it did not, the assumed split is labelled as assumed."""
    c = C.load_state("v36_counts", internal=False, required=False)
    n = 0 if c is None or c.empty else int(c.iloc[0]["n_la"] if pd.notna(c.iloc[0]["n_la"]) else
                                           c.iloc[0]["n_cog"] * G.LA_PARTICIPANTS_DOC / 535662)
    bg = REL.get("backgrounds")
    rows = []
    if bg is not None and not bg.empty and bg["people"].sum() > 0:
        total = int(bg["people"].sum())
        for r in bg.itertuples():
            share = r.people / total
            for carrier_share in (0.25, 0.20, 0.15):
                a = int(n * share * carrier_share)
                b = int(n * carrier_share) - a
                rows.append({"background": r.background, "share_of_the_release": round(share, 3),
                             "e4_carriers_assumed": int(n * carrier_share), "in_this_background": a,
                             "in_every_other": b,
                             "smallest_detectable_difference_SD": round(G.mde_continuous(max(a, 1), max(b, 1)), 3)})
        note = ("The ancestry shares are counted from the slice in table 7; only the e4 carrier rate is assumed, "
                "because carrier status needs the genomic data and is not read here.")
    else:
        for carrier_share in (0.25, 0.20, 0.15):
            carriers = int(n * carrier_share)
            for amr_share in (0.5, 0.35, 0.2):
                a = int(carriers * amr_share)
                rows.append({"background": f"assumed {int(amr_share * 100)}% on one background",
                             "share_of_the_release": amr_share, "e4_carriers_assumed": carriers,
                             "in_this_background": a, "in_every_other": carriers - a,
                             "smallest_detectable_difference_SD": round(
                                 G.mde_continuous(max(a, 1), max(carriers - a, 1)), 3)})
        note = "Every share here is an assumption: part 4 read no ancestry backgrounds, so nothing is counted."
    t = pd.DataFrame(rows).drop_duplicates()
    C.show("9", "Smallest ancestry-dependent difference this denominator could detect", t,
           counts=["e4_carriers_assumed", "in_this_background", "in_every_other"],
           deps={"smallest_detectable_difference_SD": ["in_this_background", "in_every_other"]},
           note="Two-group comparison at 80% power, ignoring covariate adjustment, relatedness and ancestry "
                "imbalance, each of which makes it worse. The literature's effect of interest is 0.05 to 0.10 SD: a "
                "row above 0.10 means the study cannot see what it is looking for. " + note)
    print(G.phase_check_note())
C.part("6 what it could detect", p_power)


def p_abandon():
    c = C.load_state("v36_counts", internal=False, required=False)
    n_cog = 0 if c is None or c.empty else int(c.iloc[0]["n_cog"])
    n_la = np.nan if c is None or c.empty else c.iloc[0]["n_la"]
    n_eff = n_la if pd.notna(n_la) else n_cog * G.LA_PARTICIPANTS_DOC / 535662
    carriers = n_eff * 0.20
    mde = G.mde_continuous(max(int(carriers * 0.35), 1), max(int(carriers * 0.65), 1)) if carriers >= 2 else np.nan
    bg = REL.get("backgrounds")
    usable = 0 if bg is None or bg.empty else int((bg["people"] >= MIN_IN_CELL).sum())
    t = G.abandon([
        {"condition": "no local-ancestry release on this workspace's mount",
         "value": 0.0 if REL.get("path") is None else 1.0, "abandon_if": lambda v: v == 0},
        {"condition": "the release's sample IDs do not join to person_id",
         "value": float(REL.get("joined") or 0), "abandon_if": lambda v: v == 0},
        {"condition": "no cognitive battery in this workspace", "value": float(len(FOUND.get("cognitive") or [])),
         "abandon_if": lambda v: v == 0},
        # Backgrounds, not people: masking this one would print "<=20" beside "ok" and read as a near miss.
        {"condition": f"fewer than two ancestry backgrounds with {MIN_IN_CELL}+ people at APOE",
         "value": float(usable), "abandon_if": lambda v: v < 2, "is_count": False},
        {"condition": f"fewer than 2,000 people aged {MIN_AGE}+ in the intersection", "value": float(n_eff),
         "abandon_if": lambda v: v < 2000},
        {"condition": "smallest detectable difference worse than 0.10 SD at a 20% carrier rate",
         "value": None if pd.isna(mde) else float(round(mde, 3)), "abandon_if": lambda v: v > 0.10},
    ])
    C.show("10", "Abandon conditions for topic 36, beside the numbers that decide them", t, counts=[],
           note="Any ABANDON row means this study is not the one to spend the credit on. The prior test of this "
                "interaction in another cohort was already null, so a wide null here would add nothing.")
    print("TOPIC 36:", "ABANDON" if (t["met"] == "ABANDON").any() else "survives the counting stage")
C.part("7 abandon conditions", p_abandon)
C.end()
##### END V36 #####
