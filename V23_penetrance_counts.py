##### BEGIN V23 counting cell: genotype-first TTR, LDLR and APOB penetrance (TOPICS.md 23) #####
# Clean design, heavy compute. The question is simple and worth asking: among people who carry a pathogenic
# variant, how many actually develop the disease, when they were not ascertained through a clinic?
#
# Two things decide whether it is startable, and neither needs genomics money to check. First, whether the variant
# annotation table exists here at all, because LDLR familial hypercholesterolaemia is hundreds of variants and a
# position list will not do. Second, how many outcome events the EHR side holds. This cell checks both.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import genocore as G
import extract as X
import pmcore as P

C.begin("V23", "Genotype-first penetrance: counting cell")
PROJECT = (C.CFG.get("cdr") or ".").split(".")[0]
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["hf", "cvd", "stroke"],
                 labs=["ldl"])
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 23, genotype-first penetrance")
DX, LABS = STATE["dx"], STATE["labs"]
OUT = {}


def p_assets():
    t = G.find_assets(PROJECT)
    C.show("1", "Datasets in this project and the assets they look like", t, counts=[])
    OUT["has_vat"] = bool(t["matches"].str.contains("variant_annotation", na=False).any())
    OUT["has_wgs"] = bool(t["matches"].str.contains("wgs_srwgs", na=False).any())
    C.show("2", "The loci this study rests on", pd.DataFrame([
        dict(locus=k, **{kk: vv for kk, vv in v.items()})
        for k, v in G.LOCI.items() if k in ("TTR", "LDLR", "APOB")]), counts=[],
        note="TTR V122I and APOB R3527Q are single variants and can be read from positions. LDLR cannot: without "
             "an annotation table, the familial hypercholesterolaemia arm is not defensible and should be "
             "dropped rather than approximated.")
C.part("1 assets and loci", p_assets)


def p_outcomes():
    rows = []
    for key, label in (("hf", "heart failure, for the TTR arm"),
                       ("cvd", "cardiovascular disease, for the lipid arms"),
                       ("stroke", "cerebrovascular events")):
        rows.append({"outcome": label, "people_with_the_code": int(len(D._first(DX, key)))})
    if LABS is not None and len(LABS):
        key = "set_key" if "set_key" in LABS.columns else "lab"
        ldl = LABS.loc[LABS[key].astype(str) == "ldl"]
        high = ldl.groupby("person_id")["v"].max().ge(190).sum() if len(ldl) else 0
        rows.append({"outcome": "LDL cholesterol at or above 190 mg/dL, the phenotypic screen",
                     "people_with_the_code": int(high)})
    C.show("3", "The outcome side, counted without touching genomics", pd.DataFrame(rows),
           counts=["people_with_the_code"],
           note="Penetrance needs the outcome to be well captured in people who were never referred for it, which "
                "is exactly where EHR capture is weakest. A low count here is a real finding about the design, "
                "not a technical problem.")
    OUT["hf"] = int(len(D._first(DX, "hf")))
C.part("2 outcome counts", p_outcomes)


def p_abandon():
    hf = OUT.get("hf", 0)
    # TTR V122I carrier frequency is roughly 3 to 4 percent among people of West African ancestry, so the carrier
    # count depends entirely on who is sequenced here. 1 percent of the whole cohort is a generous placeholder.
    mde = G.mde_odds_ratio(n_total=max(hf * 20, 10), case_fraction=0.05, exposure_fraction=0.01)
    t = G.abandon([
        {"condition": "fewer than 1,000 heart-failure codes for the TTR arm", "value": hf,
         "abandon_if": lambda v: v < 1000},
        {"condition": "no variant annotation table, which drops the LDLR arm",
         "value": 0 if OUT.get("has_vat") else 1, "abandon_if": lambda v: v > 0},
        {"condition": "no short-read WGS or variant table at all",
         "value": 0 if OUT.get("has_wgs") else 1, "abandon_if": lambda v: v > 0},
        {"condition": "smallest detectable odds ratio above 2.0 at a 1 percent carrier frequency",
         "value": None if pd.isna(mde) else float(round(mde, 2)), "abandon_if": lambda v: v > 2.0},
    ])
    C.show("4", "Abandon conditions for topic 23, beside the numbers that decide them", t, counts=[],
           note="A penetrance estimate is a proportion, so it needs carriers rather than a contrast, and the odds "
                "ratio row is only a guard against the study collapsing into an association test. If the LDLR "
                "arm drops, TTR V122I alone is still a publishable question and is the cheaper study.")
    print("TOPIC 23:", "ABANDON" if (t["met"] == "ABANDON").any() else "survives the counting stage")
    print(G.phase_check_note())
C.part("3 abandon conditions", p_abandon)
C.end()
##### END V23 #####
