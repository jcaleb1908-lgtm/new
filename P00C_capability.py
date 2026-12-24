##### BEGIN P00C: what THIS workspace can run, from what is loaded in it #####
# Free. It queries nothing: it reads the resource probe P00R saved (and runs that probe if this workspace has none
# yet), matches the loaded datasets, tables and folders against the assets each topic needs, and prints one row per
# topic saying runnable, blocked or needs-a-check, with the missing asset named.
#
# This exists because of 2026-12-24: four topics were written off as impossible in a workspace that had their data
# loaded the whole time, under dataset names nobody had listed. The probe fixed the listing; this cell is the part
# that turns the listing into a decision, so opening a new workspace starts with one free cell instead of a guess.
import numpy as np
import pandas as pd

import aou_core as C
import genocore as G
import wbres as W

C.begin("P00C", "what this workspace can run")

# What each topic needs beyond the CDR's own clinical tables. An empty tuple means the OMOP tables and nothing else:
# those topics run anywhere the CDR is loaded. The asset names are genocore.ASSETS, which is also what finds them.
NEEDS = {
    "01": ((), "cholecystectomy pathways"),
    "02": ((), "post-operative opioids (counting cell)"),
    "03": ((), "functional neurological disorder (counting cell)"),
    "05": ((), "multiple sclerosis and cardiometabolic burden"),
    "09": ((), "FIB-4 care gap"),
    "10": ((), "zoster antiviral timing and PHN"),
    "11": ((), "derm biologics and neuropathy"),
    "21": ((), "GLP-1 vs SGLT2 target trial"),
    "25": ((), "IBD diagnostic delay"),
    "26": ((), "SGLT2 vs DPP-4 target trial"),
    "27": ((), "discrimination and measured control"),
    "29": ((), "normal-weight central obesity"),
    "17": (("fitbit",), "wearables before a first diagnosis"),
    "34": (("biospecimen",), "biospecimen representation"),
    "23": (("variant_annotation", "wgs_srwgs"), "TTR, LDLR and APOB penetrance"),
    "24": (("variant_annotation", "wgs_srwgs"), "NOTCH3 penetrance (no cell yet: variant curation first)"),
    "15": (("wgs_srwgs", "variant_annotation"), "sickle cell trait (needs zygosity at rs334, not carrier status)"),
    "19": (("wgs_srwgs", "local_ancestry"), "CPIC mismatch by local ancestry (no cell yet)"),
    "36": (("local_ancestry", "wgs_srwgs", "cognitive"), "APOE e4 effect modification by local ancestry"),
    "37": (("local_ancestry", "wgs_srwgs"), "SLC16A11 and liver disease, conditional on PNPLA3"),
    "20": (("wgs_srwgs",), "mitochondrial DNA and microvascular disease (no cell yet; needs an mtDNA table)"),
}
# A topic needs more than a loaded table: these are the things only a bigger machine or more curation can give.
BEYOND_BIGQUERY = {
    "15": "zygosity per person at rs334: the annotation table counts carriers, it does not say who is homozygous",
    "19": "star alleles, CYP2D6 copy number included: Hail on Dataproc",
    "20": "heteroplasmy fraction from the sequence data: Hail on Dataproc",
    "24": "cysteine-altering EGFr-domain curation of every NOTCH3 variant",
    "36": "APOE's two SNPs phased with each other and with the ancestry call: the annotation table gives neither",
    "37": "phase across five SNPs, which cb_variant_to_person does not carry",
}
OUT = {}


def p_assets():
    """Every asset this workspace holds, from the resource list rather than from the CDR alone."""
    a = G.find_assets()
    OUT["assets"] = a
    present = sorted(set(a["asset"])) if len(a) else []
    rows = [{"asset": k, "present": "yes" if k in present else "no",
             "where": ", ".join(sorted(set(a.loc[a["asset"].eq(k), "where"].astype(str)))[:3]) if k in present else ""}
            for k in G.ASSETS]
    C.show("1", "Assets loaded in this workspace", pd.DataFrame(rows), counts=[],
           note="Matched on resource, dataset, table and folder names (genocore.ASSETS). A 'no' here means nothing "
                "loaded has a name like it, which is not the same as the programme not having it: it may need "
                "adding to this workspace from the data collections.")
C.part("1 assets", p_assets)


def p_person_linked():
    """The asset tables that carry a person column, which is what a topic can actually join to the EHR."""
    tabs = [t for name in ("local_ancestry", "wgs_srwgs", "variant_annotation", "cognitive", "fitbit",
                           "biospecimen", "long_read") for t in W.find(G.ASSETS[name]) if t.person]
    seen, keep = set(), []
    for t in tabs:
        if t.label not in seen:
            seen.add(t.label)
            keep.append(t)
    W.show_tables("2", "Asset tables with a person column", sorted(keep, key=lambda t: -int(t["rows"] or 0))[:40],
                  note="A table with no person column can still be useful (the variant annotation table is one row "
                       "per variant), but nothing joins to a participant without one.")
    # The one fact that decides the genotype-first topics cheaply: is the variant-to-person table filled in?
    v2p = [t for t in W.find(r"variant_?to_?person|person_?variant|carrier")]
    rows = [{"table": t.label, "rows": int(t["rows"] or 0),
             "usable": "yes" if int(t["rows"] or 0) > 0 else "empty in this CDR"} for t in v2p]
    C.show("3", "Does this CDR link variants to people?", pd.DataFrame(rows or [{"table": "(none loaded)"}]),
           counts=["rows"],
           note="An empty cb_variant_to_person is the difference between counting carriers and knowing who they "
                "are. Filled, the genotype-first topics run in BigQuery; empty, they need Hail.")
    OUT["v2p"] = bool(rows) and any(r["rows"] > 0 for r in rows)
C.part("2 what joins to a person", p_person_linked)


def p_topics():
    """One row per topic: runnable here, or blocked on a named asset."""
    a = OUT.get("assets", pd.DataFrame(columns=["asset"]))
    present = set(a["asset"]) if len(a) else set()
    rows = []
    for topic, (needs, what) in NEEDS.items():
        missing = [n for n in needs if n not in present]
        rows.append({"topic": topic, "question": what,
                     "needs": ", ".join(needs) or "the CDR's clinical tables only",
                     "missing_here": ", ".join(missing),
                     # "Runnable" has to mean runnable in BigQuery from this repo. A topic whose data is all
                     # here but whose exposure needs Hail or curation is not runnable, and saying so is the whole
                     # job of this table.
                     "verdict": ("BLOCKED: " + ", ".join(missing)) if missing else
                                ("data is here, the exposure is not: see and_also_needs"
                                 if topic in BEYOND_BIGQUERY else "runnable here"),
                     "and_also_needs": BEYOND_BIGQUERY.get(topic, "")})
    t = pd.DataFrame(rows).sort_values(["verdict", "topic"])
    C.show("4", "What this workspace can run, topic by topic", t, counts=[], max_rows=60,
           note="'Runnable here' means the data a topic needs is loaded, not that the topic is worth doing: its "
                "VERDICT.md says that, and its own cell prints the feasibility gate. 'and_also_needs' is what no "
                "amount of loading fixes.")
    ok = sorted(r["topic"] for r in rows if r["verdict"] == "runnable here")
    print(f"P00C: runnable here, today, from this repo: {', '.join(ok)}")
    print("P00C: blocked for want of data: " + (", ".join(f"{r['topic']} ({r['missing_here']})" for r in rows
                                                          if r["missing_here"]) or "nothing"))
    print("P00C: data here but needs more than BigQuery: " + (", ".join(
        f"{r['topic']} ({BEYOND_BIGQUERY[r['topic']]})" for r in rows
        if not r["missing_here"] and r["topic"] in BEYOND_BIGQUERY) or "nothing"))
C.part("3 topic by topic", p_topics)
C.end()
##### END P00C #####
