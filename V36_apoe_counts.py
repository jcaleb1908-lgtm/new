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

C.begin("V36", "APOE e4 by local ancestry: counting cell")
PROJECT = (C.CFG.get("cdr") or ".").split(".")[0]
# This cell only counts, so all it needs from the CDR is the person table. ensure() reuses it where a previous
# run already saved it, so in the screening workspace it queries nothing.
STATE = X.ensure(X.needs(visits=False), globals().get("RUN_CONTROL", {}), label="topic 36, APOE by local ancestry")
MIN_AGE = 50
FOUND = {}


def p_assets():
    """What exists. Free: INFORMATION_SCHEMA scans no data."""
    if not PROJECT:
        raise SystemExit("STOPPED: CFG['cdr'] is not set, so the project cannot be searched.")
    t = G.find_assets(PROJECT)
    C.show("1", "Datasets in this project and the assets they look like", t, counts=[],
           note="Precomputed local ancestry was added to CDR v9 Controlled Tier in November 2026 (FLARE, one ancestry "
                f"label per haplotype, reference groups {', '.join(G.LA_REFERENCE_GROUPS)}, autosomes only), and the "
                "documentation puts its coverage at 329,756 of the 535,662 participants with short-read WGS. The "
                "format it ships in is not confirmed in the public documentation, so this table is how we find out.")
    for asset in ("local_ancestry", "cognitive", "wgs_srwgs", "arrays"):
        ds = t.loc[t["matches"].str.contains(asset, na=False), "dataset"].tolist()
        FOUND[asset] = ds
        if ds:
            tabs = G.list_tables(PROJECT, ds[0])
            C.show(f"2_{asset}", f"Tables in {ds[0]} ({asset})", tabs.head(50), counts=[])
    missing = [a for a in ("local_ancestry", "cognitive") if not FOUND.get(a)]
    if missing:
        print("NOTE: no dataset name matched:", ", ".join(missing),
              "- check the CDR v9 Data Dictionary before concluding it is absent; a name need not contain the word.")
C.part("1 what this CDR holds", p_assets)


def p_cognitive():
    """How many people have a cognitive assessment at all, and how many are 50 or over at their first one.
    The battery is the scarce side of this study, so it is counted before anything genomic is considered."""
    ds = FOUND.get("cognitive") or []
    if not ds:
        C.show("3", "Cognitive battery", pd.DataFrame([{"status": "no cognitive dataset found by name"}]), counts=[])
        C.save_state(pd.DataFrame(columns=["person_id", "first_assessment"]), "cognitive_people")
        return
    tabs = G.list_tables(PROJECT, ds[0])
    name = tabs["table_name"].astype(str)
    pick = name[name.str.contains(r"cognit|mind|toolbox|score|assessment", case=False, regex=True)].tolist() or \
        name.tolist()
    if not pick:
        C.show("3", "Cognitive battery", pd.DataFrame([{"status": f"{ds[0]} holds no tables"}]), counts=[])
        return
    tb = pick[0]
    cols = C.q(f"SELECT column_name FROM `{PROJECT}`.`{ds[0]}`.INFORMATION_SCHEMA.COLUMNS "
               f"WHERE table_name = '{tb}'", [], f"columns of {tb}")
    lc = cols["column_name"].astype(str).str.lower().tolist()
    pid = next((c for c in lc if c == "person_id" or c.endswith("person_id") or c == "research_id"), None)
    dte = next((c for c in lc if "date" in c or "datetime" in c), None)
    C.show("3", f"Columns of {ds[0]}.{tb}", pd.DataFrame({"column_name": lc}), counts=[])
    if not pid:
        print("NOTE: no person_id column; the cognitive table cannot be joined and topic 36 cannot run.")
        return
    sel = f"{pid} AS person_id" + (f", MIN(CAST({dte} AS DATE)) AS first_assessment" if dte else
                                   ", CAST(NULL AS DATE) AS first_assessment")
    d = P.qn(f"SELECT {sel} FROM `{PROJECT}`.`{ds[0]}`.`{tb}` GROUP BY 1", [], "people with a cognitive assessment",
             max_gib=RUN_CONTROL.get("max_gib", 120))
    d["first_assessment"] = C.to_date(d["first_assessment"])
    per = STATE["persons"].set_index("person_id")
    when = d["first_assessment"].fillna(pd.Timestamp(P.CDR_CUTOFF))
    d["age"] = P.age_at(per["birth_datetime"].reindex(d["person_id"]).values, when.values, d.index)
    C.save_state(d, "cognitive_people")
    C.show("4", "People with a cognitive assessment", pd.DataFrame([{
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
    ds = FOUND.get("local_ancestry") or []
    n_la = np.nan
    if ds:
        tabs = G.list_tables(PROJECT, ds[0])
        name = tabs["table_name"].astype(str)
        pick = name[name.str.contains(r"particip|sample|manifest|person", case=False, regex=True)].tolist()
        if pick:
            cols = C.q(f"SELECT column_name FROM `{PROJECT}`.`{ds[0]}`.INFORMATION_SCHEMA.COLUMNS "
                       f"WHERE table_name = '{pick[0]}'", [], "local ancestry manifest columns")
            lc = cols["column_name"].astype(str).str.lower().tolist()
            pid = next((c for c in lc if c == "person_id" or c.endswith("person_id") or c == "research_id"), None)
            if pid and cog is not None and not cog.empty:
                man = P.qn(f"SELECT DISTINCT {pid} AS person_id FROM `{PROJECT}`.`{ds[0]}`.`{pick[0]}`", [],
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
        {"condition": "no local-ancestry dataset in this CDR", "value": float(len(FOUND.get("local_ancestry") or [])),
         "abandon_if": lambda v: v == 0},
        {"condition": "no cognitive battery in this CDR", "value": float(len(FOUND.get("cognitive") or [])),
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
