##### BEGIN V15 counting cell: sickle cell trait, cerebrovascular events and cognition (TOPICS.md 15) #####
# Strong science, and the kit's own read was "wrong week": this is genotype-first, so it needs the variant table
# or short-read WGS, and that means Hail on Dataproc rather than the ordinary app. This cell spends nothing on
# genomics. It counts what the outcome side would have, finds whether the genomic assets are even present, and
# prints the conditions that would make the study not worth starting.
#
# One thing to get right before anyone writes code against rs334: heterozygotes have sickle cell TRAIT and
# homozygotes have sickle cell DISEASE. They are different cohorts with different risks, and a carrier flag that
# does not read zygosity silently mixes them.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import genocore as G
import extract as X
import pmcore as P

C.begin("V15", "Sickle cell trait: counting cell")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["stroke", "ckd"])
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 15, sickle cell trait")
DX = STATE["dx"]
OUT = {}


def p_assets():
    t = G.find_assets()
    C.show("1", "What this workspace holds for each asset", t, counts=[])
    OUT["has_wgs"] = G.has(t, "wgs_srwgs")
    OUT["has_cog"] = G.has(t, "cognitive")
    C.show("2", "The loci this study rests on", pd.DataFrame([
        dict(locus=k, **{kk: vv for kk, vv in v.items()})
        for k, v in G.LOCI.items() if k in ("HBB", "APOL1")]), counts=[],
        note="Zygosity at rs334 is the whole exposure definition: heterozygous is trait, homozygous is disease.")
C.part("1 assets and loci", p_assets)


def p_outcomes():
    stroke = D._first(DX, "stroke")
    ckd = D._first(DX, "ckd")
    # "present" is a yes or a no, not a count of people. Written as 1 it was suppressed as if it were one person,
    # so the two rows that say whether the genomic data is here both read "<=20" on 2026-12-24.
    rows = [{"measure": "people with a cerebrovascular code", "value": int(len(stroke)), "present": ""},
            {"measure": "people with a chronic kidney disease code", "value": int(len(ckd)), "present": ""},
            {"measure": "short-read WGS or a variant table in this project", "value": np.nan,
             "present": "yes" if OUT.get("has_wgs") else "no"},
            {"measure": "a cognitive assessment dataset", "value": np.nan,
             "present": "yes" if OUT.get("has_cog") else "no"}]
    C.show("3", "The outcome side, counted without touching genomics", pd.DataFrame(rows), counts=["value"])
    OUT["stroke"] = int(len(stroke))
C.part("2 outcome counts", p_outcomes)


def p_abandon():
    n = OUT.get("stroke", 0)
    # Trait frequency is about 8 percent among people of African ancestry and far lower elsewhere; this uses the
    # whole cerebrovascular count with a deliberately generous 3 percent, so the figure is a ceiling.
    mde = G.mde_odds_ratio(n_total=max(n * 10, 10), case_fraction=0.1, exposure_fraction=0.03)
    t = G.abandon([
        {"condition": "fewer than 500 cerebrovascular events to work with", "value": n,
         "abandon_if": lambda v: v < 500},
        {"condition": "no short-read WGS or variant table in this project",
         "value": 0 if OUT.get("has_wgs") else 1, "abandon_if": lambda v: v > 0},
        {"condition": "smallest detectable odds ratio above 1.5 at a 3 percent trait frequency",
         "value": None if pd.isna(mde) else float(round(mde, 2)), "abandon_if": lambda v: v > 1.5},
    ])
    C.show("4", "Abandon conditions for topic 15, beside the numbers that decide them", t, counts=[],
           note="The cognitive arm is not costed here: it needs the assessment tables to exist first, which "
                "table 3 reports. Hail on Dataproc is the expensive environment, so this topic should not be "
                "started until the counts above are known.")
    print("TOPIC 15:", "ABANDON" if (t["met"] == "ABANDON").any() else "survives the counting stage")
C.part("3 abandon conditions", p_abandon)
C.end()
##### END V15 #####
