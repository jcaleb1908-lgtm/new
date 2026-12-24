##### BEGIN V36 counting cell: APOE e4 by local ancestry on cognition (TOPICS.md 36; topic file 26) #####
# This cell fits nothing. It answers the three questions that decide whether the study is worth starting:
#   1. does this CDR hold the precomputed local ancestry, the cognitive battery and the genomic data at all?
#   2. how many people are in the intersection that the study actually runs on?
#   3. what is the smallest ancestry-dependent effect that intersection could detect?
# It ends with the abandon conditions printed beside those numbers. Carrier counts by haplotype ancestry need the
# genomic data itself, which is Hail work: this cell says what it would cost and does not pretend to count it.
import numpy as np
import pandas as pd

import aou_core as C
import extract as X
import pmcore as P
import genocore as G
import wbres as W

C.begin("V36", "APOE e4 by local ancestry: counting cell")
# This cell only counts, so all it needs from the CDR is the person table. ensure() reuses it where a previous
# run already saved it, so in the screening workspace it queries nothing.
STATE = X.ensure(X.needs(visits=False), globals().get("RUN_CONTROL", {}), label="topic 36, APOE by local ancestry")
MIN_AGE = 50
FOUND = {}


def p_assets():
    """What exists, from the workspace's resource list. Free."""
    t = G.find_assets()
    C.show("1", "What this workspace holds for each asset", t, counts=[],
           note="Precomputed local ancestry was added to CDR v9 Controlled Tier in November 2026 (FLARE, one ancestry "
                f"label per haplotype, reference groups {', '.join(G.LA_REFERENCE_GROUPS)}, autosomes only), and the "
                "documentation puts its coverage at 329,756 of the 535,662 participants with short-read WGS. The "
                "format it ships in is not confirmed in the public documentation, so this table is how we find out.")
    for asset in ("local_ancestry", "cognitive", "wgs_srwgs", "arrays"):
        FOUND[asset] = t.loc[t["asset"].eq(asset), "where"].tolist()
    missing = [a for a in ("local_ancestry", "cognitive") if not FOUND.get(a)]
    if missing:
        print("NOTE: no dataset name matched:", ", ".join(missing),
              "- check the CDR v9 Data Dictionary before concluding it is absent; a name need not contain the word.")
C.part("1 what this CDR holds", p_assets)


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


def p_intersection():
    """The denominator the study really has: the cognitive battery intersected with local-ancestry coverage. The
    documented coverage is a subset of short-read WGS, so this is counted, never assumed."""
    cog = C.load_state("cognitive_people", required=False)
    n_cog = 0 if cog is None or cog.empty else int((cog["age"] >= MIN_AGE).sum())
    n_la = np.nan
    tb = G.person_table("local_ancestry", r"particip|sample|manifest|person")
    if tb and cog is not None and not cog.empty:
        man = P.qn(f"SELECT DISTINCT {tb.person} AS person_id FROM {tb.fq}", [],
                   "local ancestry participants", max_gib=RUN_CONTROL.get("max_gib", 120))
        n_la = int(pd.Index(man["person_id"]).intersection(
            pd.Index(cog.loc[cog["age"] >= MIN_AGE, "person_id"])).nunique())
    share = (G.LA_PARTICIPANTS_DOC / 535662)
    C.show("5", "The denominator this study actually has", pd.DataFrame([{
        f"cognitive_battery_aged_{MIN_AGE}_plus": n_cog,
        "also_in_local_ancestry": n_la,
        "if_not_countable_expected_share": round(share, 3),
        "expected_if_coverage_is_proportional": int(n_cog * share) if n_cog else 0}]),
        counts=[f"cognitive_battery_aged_{MIN_AGE}_plus", "also_in_local_ancestry",
                "expected_if_coverage_is_proportional"],
        note="The expected figure applies the documented coverage (329,756 of 535,662) to the cognitive count. It is "
             "an assumption, not a measurement: coverage need not be proportional across the battery.")
    C.save_state(pd.DataFrame([{"n_cog": n_cog, "n_la": n_la}]), "v36_counts", internal=False)
C.part("3 the real denominator", p_intersection)


def p_power():
    """What the study could detect, before any of it is built. The spec's own power figures are optimistic, so this
    prints the ceiling and says so."""
    c = C.load_state("v36_counts", internal=False, required=False)
    n = 0 if c is None or c.empty else int(c.iloc[0]["n_la"] if pd.notna(c.iloc[0]["n_la"]) else
                                           c.iloc[0]["n_cog"] * G.LA_PARTICIPANTS_DOC / 535662)
    rows = []
    for carrier_share in (0.25, 0.20, 0.15):
        carriers = int(n * carrier_share)
        for amr_share in (0.5, 0.35, 0.2):           # share of e4-bearing haplotypes on an AMR-ancestry background
            a = int(carriers * amr_share)
            b = carriers - a
            rows.append({"e4_carriers_assumed": carriers, "on_AMR_haplotype": a, "on_other_haplotype": b,
                         "smallest_detectable_difference_SD": round(G.mde_continuous(max(a, 1), max(b, 1)), 3)})
    t = pd.DataFrame(rows).drop_duplicates()
    C.show("6", "Smallest ancestry-dependent difference this denominator could detect", t,
           counts=["e4_carriers_assumed", "on_AMR_haplotype", "on_other_haplotype"],
           deps={"smallest_detectable_difference_SD": ["on_AMR_haplotype", "on_other_haplotype"]},
           note="Two-group comparison at 80% power, ignoring covariate adjustment, relatedness and ancestry "
                "imbalance, each of which makes it worse. The literature's effect of interest is 0.05 to 0.10 SD: a "
                "row above 0.10 means the study cannot see what it is looking for. The carrier shares are "
                "assumptions, not counts: counting them needs the genomic data itself.")
    print(G.phase_check_note())
C.part("4 what it could detect", p_power)


def p_abandon():
    c = C.load_state("v36_counts", internal=False, required=False)
    n_cog = 0 if c is None or c.empty else int(c.iloc[0]["n_cog"])
    n_la = np.nan if c is None or c.empty else c.iloc[0]["n_la"]
    n_eff = n_la if pd.notna(n_la) else n_cog * G.LA_PARTICIPANTS_DOC / 535662
    carriers = n_eff * 0.20
    mde = G.mde_continuous(max(int(carriers * 0.35), 1), max(int(carriers * 0.65), 1)) if carriers >= 2 else np.nan
    t = G.abandon([
        {"condition": "no local-ancestry data in this workspace", "value": float(len(FOUND.get("local_ancestry") or [])),
         "abandon_if": lambda v: v == 0},
        {"condition": "no cognitive battery in this workspace", "value": float(len(FOUND.get("cognitive") or [])),
         "abandon_if": lambda v: v == 0},
        {"condition": f"fewer than 2,000 people aged {MIN_AGE}+ in the intersection", "value": float(n_eff),
         "abandon_if": lambda v: v < 2000},
        {"condition": "smallest detectable difference worse than 0.10 SD at a 20% carrier rate",
         "value": None if pd.isna(mde) else float(round(mde, 3)), "abandon_if": lambda v: v > 0.10},
    ])
    C.show("7", "Abandon conditions for topic 36, beside the numbers that decide them", t, counts=[],
           note="Any ABANDON row means this study is not the one to spend the credit on. The prior test of this "
                "interaction in another cohort was already null, so a wide null here would add nothing.")
    print("TOPIC 36:", "ABANDON" if (t["met"] == "ABANDON").any() else "survives the counting stage")
C.part("5 abandon conditions", p_abandon)
C.end()
##### END V36 #####
