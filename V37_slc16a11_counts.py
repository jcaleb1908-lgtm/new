##### BEGIN V37 counting cell: SLC16A11 and PNPLA3 on liver disease (TOPICS.md 37; topic file 27) #####
# This cell fits nothing either. The only incrementally novel part of this study is the association between the
# SLC16A11 risk haplotype and documented liver disease CONDITIONAL on PNPLA3: the SLC16A11-diabetes and
# PNPLA3-liver associations are both established, one of them already in All of Us, so they are validation rather
# than findings. This cell counts the cases that conditional analysis would run on, states what haplotype
# reconstruction still needs, and prints the abandon conditions.
import numpy as np
import pandas as pd

import aou_core as C
import extract as X
import pmcore as P
import genocore as G

C.begin("V37", "SLC16A11 and PNPLA3 on liver disease: counting cell")
PROJECT = (C.CFG.get("cdr") or ".").split(".")[0]
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["liver_dx", "cirrhosis", "dm"])
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 37, SLC16A11")
DX = STATE["dx"]
FOUND = {}


def p_assets():
    t = G.find_assets(PROJECT)
    C.show("1", "Datasets in this project and the assets they look like", t, counts=[])
    for asset in ("local_ancestry", "wgs_srwgs", "arrays", "variant_annotation"):
        FOUND[asset] = t.loc[t["matches"].str.contains(asset, na=False), "dataset"].tolist()
    C.show("2", "The loci this study rests on", pd.DataFrame([
        {"gene": g, "chromosome": v["chrom"], "build": v["build"], "what it needs": v["note"]}
        for g, v in G.LOCI.items() if g in ("SLC16A11", "PNPLA3")]), counts=[],
        note="SLC16A11 is a five-SNP haplotype, so dosage alone is not enough: the reconstruction needs phase, and "
             "the local-ancestry adjustment needs the ancestry of the same haplotype. Global ancestry is acceptable "
             "for exploratory replication only, never for the primary analysis.")
C.part("1 what this CDR holds", p_assets)


def p_cases():
    """The outcome side, from the extraction P01 already made: no new query. Liver disease is the primary outcome and
    diabetes the secondary replication one."""
    def people(key):
        g = DX.loc[DX["set_key"].eq(key)]
        if g.empty:
            return pd.Index([])
        gap = (g["last_date"] - g["first_date"]).dt.days.fillna(0)
        n = pd.to_numeric(g["n_records"], errors="coerce").fillna(1)
        return pd.Index(g.loc[(gap >= 30) & (n >= 2), "person_id"].unique())

    liver = people("liver_dx").union(people("cirrhosis"))
    cirr = people("cirrhosis")
    dm = people("dm")
    rows = [{"outcome": "any documented liver disease (two codes 30+ days apart)", "cases": int(len(liver))},
            {"outcome": "cirrhosis or its complications", "cases": int(len(cirr))},
            {"outcome": "type 2 diabetes (secondary, replication)", "cases": int(len(dm))},
            {"outcome": "liver disease and diabetes together", "cases": int(len(liver.intersection(dm)))}]
    C.show("3", "Cases available for the conditional analysis", pd.DataFrame(rows), counts=["cases"],
           note="These are EHR-documented cases, not biopsy-confirmed disease. The same two-codes rule is used for "
                "every outcome so that ascertainment does not differ between them.")
    C.save_state(pd.DataFrame([{"liver": len(liver), "cirrhosis": len(cirr), "dm": len(dm)}]), "v37_counts",
                 internal=False)
C.part("2 the cases", p_cases)


def p_coverage():
    """How many of those cases could have a haplotype and a local-ancestry call at all. Counted where a participant
    manifest exists, and otherwise projected from the documented coverage and said to be a projection."""
    c = C.load_state("v37_counts", internal=False)
    n_liver = int(c.iloc[0]["liver"])
    covered = np.nan
    ds = FOUND.get("local_ancestry") or []
    if ds:
        tabs = G.list_tables(PROJECT, ds[0])
        name = tabs["table_name"].astype(str)
        pick = name[name.str.contains(r"particip|sample|manifest|person", case=False, regex=True)].tolist()
        if pick:
            cols = C.q(f"SELECT column_name FROM `{PROJECT}`.`{ds[0]}`.INFORMATION_SCHEMA.COLUMNS "
                       f"WHERE table_name = '{pick[0]}'", [], "manifest columns")
            lc = cols["column_name"].astype(str).str.lower().tolist()
            pid = next((x for x in lc if x == "person_id" or x.endswith("person_id") or x == "research_id"), None)
            if pid:
                man = P.qn(f"SELECT DISTINCT {pid} AS person_id FROM `{PROJECT}`.`{ds[0]}`.`{pick[0]}`", [],
                           "local ancestry participants", max_gib=RUN_CONTROL.get("max_gib", 120))
                liver_ids = DX.loc[DX["set_key"].isin(["liver_dx", "cirrhosis"]), "person_id"].unique()
                covered = int(pd.Index(man["person_id"]).intersection(pd.Index(liver_ids)).nunique())
    share = G.LA_PARTICIPANTS_DOC / 535662
    C.show("4", "Liver-disease cases with a local-ancestry call", pd.DataFrame([{
        "liver_cases": n_liver, "with_local_ancestry": covered,
        "projected_if_coverage_is_proportional": int(n_liver * share)}]),
        counts=["liver_cases", "with_local_ancestry", "projected_if_coverage_is_proportional"],
        note="The projection applies the documented coverage (329,756 of 535,662 with short-read WGS) to the case "
             "count. Short-read WGS is itself a subset of the cohort, so the projection is an upper bound.")
C.part("3 coverage", p_coverage)


def p_power():
    """The smallest conditional odds ratio this many cases could detect, at a range of haplotype frequencies."""
    c = C.load_state("v37_counts", internal=False)
    n_liver = int(c.iloc[0]["liver"])
    share = G.LA_PARTICIPANTS_DOC / 535662
    cases = int(n_liver * share)
    rows = []
    for controls_per_case in (4, 10):
        n = cases * (1 + controls_per_case)
        for hap_freq in (0.20, 0.10, 0.05):
            rows.append({"cases": cases, "controls_per_case": controls_per_case, "haplotype_frequency": hap_freq,
                         "smallest_detectable_OR": round(G.mde_odds_ratio(n, cases / max(n, 1), hap_freq), 2)})
    C.show("5", "Smallest conditional odds ratio this study could detect", pd.DataFrame(rows), counts=["cases"],
           deps={"smallest_detectable_OR": ["cases"]},
           note="Large-sample approximation at 80% power, ignoring the conditioning on PNPLA3 and on local ancestry. "
                "Local ancestry is strongly associated with SLC16A11 haplotype frequency, so the real figure is "
                "worse than every row here. The published SLC16A11 effects on diabetes are around 1.2 to 1.3, and a "
                "conditional hepatic effect would plausibly be smaller.")
C.part("4 what it could detect", p_power)


def p_abandon():
    c = C.load_state("v37_counts", internal=False)
    n_liver = int(c.iloc[0]["liver"])
    share = G.LA_PARTICIPANTS_DOC / 535662
    cases = n_liver * share
    mde = G.mde_odds_ratio(cases * 11, 1 / 11, 0.10) if cases >= 10 else np.nan
    t = G.abandon([
        {"condition": "no local-ancestry dataset in this CDR (global ancestry cannot stand in for the primary analysis)",
         "value": float(len(FOUND.get("local_ancestry") or [])), "abandon_if": lambda v: v == 0},
        {"condition": "no short-read WGS or variant data in this CDR",
         "value": float(len(FOUND.get("wgs_srwgs") or []) + len(FOUND.get("arrays") or [])),
         "abandon_if": lambda v: v == 0},
        {"condition": "fewer than 1,000 documented liver-disease cases with a likely ancestry call",
         "value": float(round(cases)), "abandon_if": lambda v: v < 1000},
        {"condition": "smallest detectable conditional odds ratio above 1.35 at a 10% haplotype frequency",
         "value": None if pd.isna(mde) else float(round(mde, 2)), "abandon_if": lambda v: v > 1.35},
    ])
    C.show("6", "Abandon conditions for topic 37, beside the numbers that decide them", t, counts=[],
           note="If the conditional hepatic association cannot be estimated informatively, what is left is two "
                "replications, one of them already published in All of Us, which is not a paper. The counting stage "
                "is what keeps that from being discovered after the credit is spent.")
    print("TOPIC 37:", "ABANDON" if (t["met"] == "ABANDON").any() else "survives the counting stage")
    print(G.phase_check_note())
C.part("5 abandon conditions", p_abandon)
C.end()
##### END V37 #####
