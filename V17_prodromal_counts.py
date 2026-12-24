##### BEGIN V17 counting cell: digital phenotyping of prodromal Parkinson's and Alzheimer's (TOPICS.md 17) #####
# This topic used to be half built. The Fitbit cells it leaned on were removed from the repo on 2026-12-24 at
# Jonathan's request, with the rest of that study, so nothing is built for it now and this cell says so rather
# than implying otherwise.
#
# A sibling topic, Fitbit measures around GLP-1 initiation, was dropped as already published. So the literature
# has to be checked again before any of this is rebuilt: the wearable-prodrome space moves fast.
#
# What this cell does: find whether wearable tables exist here at all, count the people who have both a wearable
# record and a later diagnosis, and print the conditions that would make it not worth rebuilding.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import genocore as G
import extract as X
import pmcore as P

C.begin("V17", "Prodromal Parkinson's and Alzheimer's: counting cell")
PROJECT = (C.CFG.get("cdr") or ".").split(".")[0]
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["parkinson", "dementia", "alzheimer"])
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 17, prodromal phenotyping")
DX = STATE["dx"]
OUT = {}


def p_assets():
    t = G.find_assets(PROJECT)
    C.show("1", "Datasets in this project and the assets they look like", t, counts=[])
    OUT["has_fitbit"] = bool(t["matches"].str.contains("fitbit", na=False).any())
    OUT["has_cog"] = bool(t["matches"].str.contains("cognitive", na=False).any())
    C.show("2", "What this topic needs before any of it is rebuilt", pd.DataFrame([
        {"needed": "wearable tables in this CDR", "present": bool(OUT["has_fitbit"]),
         "note": "unconfirmed in the kit's data facts, which is why this is checked and not assumed"},
        {"needed": "a daily exposure cell: sleep onset variability, duration, steps, lowest resting heart rate",
         "present": False, "note": "removed with the Fitbit study; has to be written again"},
        {"needed": "a fresh novelty check", "present": False,
         "note": "a sibling wearable topic was already dropped as published"},
    ]), counts=[])
C.part("1 assets", p_assets)


def p_counts():
    rows = []
    for key, label in (("parkinson", "Parkinson's disease"), ("dementia", "dementia or mild cognitive impairment"),
                       ("alzheimer", "Alzheimer's disease")):
        first = D._first(DX, key)
        rows.append({"diagnosis": label, "people_with_the_code": int(len(first))})
    C.show("3", "The diagnosis side, counted without touching the wearable tables", pd.DataFrame(rows),
           counts=["people_with_the_code"],
           note="The study needs people who have BOTH a diagnosis and wearable data recorded in the years before "
                "it. That intersection cannot be counted until the wearable tables are confirmed, and it is "
                "always far smaller than either side.")
    OUT["pd"] = int(len(D._first(DX, "parkinson")))
    OUT["dem"] = int(len(D._any_first(DX, ["dementia", "alzheimer"])))
C.part("2 diagnosis counts", p_counts)


def p_abandon():
    t = G.abandon([
        {"condition": "no wearable tables in this project", "value": 0 if OUT.get("has_fitbit") else 1,
         "abandon_if": lambda v: v > 0},
        {"condition": "fewer than 400 Parkinson's codes", "value": OUT.get("pd", 0),
         "abandon_if": lambda v: v < 400},
        {"condition": "fewer than 1,000 dementia codes", "value": OUT.get("dem", 0),
         "abandon_if": lambda v: v < 1000},
    ])
    C.show("4", "Abandon conditions for topic 17, beside the numbers that decide them", t, counts=[],
           note="These are the diagnosis counts before any wearable restriction. Wearable participation is a "
                "small and unrepresentative slice of the cohort, so if a row is already near its threshold here, "
                "the intersection will not survive.")
    print("TOPIC 17:", "ABANDON" if (t["met"] == "ABANDON").any() else "survives the counting stage")
C.part("3 abandon conditions", p_abandon)
C.end()
##### END V17 #####
