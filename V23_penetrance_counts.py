##### BEGIN V23 counting cell: genotype-first TTR, LDLR and APOB (TOPICS.md 23) #####
# Among people who carry a pathogenic variant, how many have the disease, or its early signs, in their record?
#
# Two tables could answer the counting stage without Hail, and this cell looks for both. The variant annotation table
# is one row per variant and transcript: it says which variants are pathogenic and how many participants carry each, but
# not who. The Cohort Builder's variant-to-person table, if this CDR has filled it, says who. With only the first, the
# overlap with the EHR is a projection and is labelled as one.
import re

import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import genocore as G
import pmcore as P
import wbres as W

C.begin("V23", "Genotype-first TTR, LDLR and APOB: counting cell")
STATE = X.ensure(X.needs(dx=["hf", "cvd", "amyloidosis", "carpal_tunnel", "fh"], labs=["ldl"]),
                 globals().get("RUN_CONTROL", {}), label="topic 23, genotype-first")
DX, LABS, VIS = STATE["dx"], STATE["labs"], STATE["visits"]
MG = globals().get("RUN_CONTROL", {}).get("max_gib", 120)
GENES = ["TTR", "LDLR", "APOB"]
# Two single variants with a study of their own: rs number, and the protein change its row must show (M1).
NAMED = {"TTR V142I (older name V122I)": ("TTR", "rs76992529", r"val142ile|v142i"),
         "APOB R3527Q": ("APOB", "rs5742904", r"arg3527gln|r3527q")}
MIN_CARRIERS = 300        # with this many, a proportion near 10 percent has a 95% interval of about 3.4 points each way
OUT = {}


def p_find():
    """The annotation table and the person-level table, by name and by the columns they hold."""
    ann = [t for t in W.find(G.ASSETS["variant_annotation"]) if t.col(r"^gene_?symbol$", r"gene.*symbol", r"^genes?$")]
    per = [t for t in W.find(r"variant_?to_?person|person_?variant|carrier")
           if t.col(r"^vid$", r"variant_?id") and t.col(r"person_?ids?$")]
    W.show_tables("1", "Loaded tables that annotate variants, or link them to people", ann + per)
    OUT["ann"], OUT["per"] = (ann or [None])[0], (per or [None])[0]
    if OUT["ann"] is None:
        print("NOTE: no variant annotation table with a gene column is readable in BigQuery here. If it is loaded as a "
              "file, P00R table 6 shows it; that route needs a different reader.")
    else:
        W.show_columns("2", OUT["ann"])
    if OUT["per"] is not None:
        W.show_columns("2b", OUT["per"])
C.part("1 the variant tables", p_find)


def p_variants():
    """Pathogenic and likely pathogenic variants in the three genes, and how many participants carry each."""
    t = OUT.get("ann")
    if t is None:
        return
    c = {"vid": t.col(r"^vid$", r"variant_?id"), "gene": t.col(r"^gene_?symbol$", r"gene.*symbol", r"^genes?$"),
         "rsid": t.col(r"rs_?id"), "clinvar": t.col(r"clinvar.*class", r"clinvar.*signif", r"clinical_?signif"),
         "protein": t.col(r"^aa_?change$", r"protein_?change|hgvsp"),
         "n_all": t.col(r"^gvs_all_sc$", r"all_sc$"), "ac_all": t.col(r"^gvs_all_ac$", r"all_ac$"),
         "n_afr": t.col(r"^gvs_afr_sc$"), "ac_afr": t.col(r"^gvs_afr_ac$")}
    print("columns used:", ", ".join(f"{k}={v}" for k, v in c.items()))
    if not (c["vid"] and c["clinvar"] and (c["n_all"] or c["ac_all"])):
        raise SystemExit("STOPPED (reported): the annotation table has no column recognised as the variant ID, the "
                         "ClinVar class or a participant count. Read table 2 and correct the patterns here.")
    # A count of participants when there is one; otherwise alternate alleles, which count a homozygote twice.
    n, afr = c["n_all"] or c["ac_all"], c["n_afr"] if c["n_all"] else c["ac_afr"]
    OUT["unit"] = "participants" if c["n_all"] else "alternate alleles"
    txt = lambda k: f"MAX(TO_JSON_STRING({c[k]}))" if c[k] else "CAST(NULL AS STRING)"  # noqa: E731
    v = P.qn(f"SELECT {c['vid']} AS vid, MAX(CAST({c['gene']} AS STRING)) AS gene, {txt('rsid')} AS rsid, "
             f"{txt('clinvar')} AS clinvar, " +
             (f"STRING_AGG(DISTINCT TO_JSON_STRING({c['protein']}), ' ' LIMIT 8)" if c["protein"] else
              "CAST(NULL AS STRING)") + " AS protein, "
             f"MAX(SAFE_CAST({n} AS INT64)) AS carriers, " +
             (f"MAX(SAFE_CAST({afr} AS INT64))" if afr else "CAST(NULL AS INT64)") + " AS carriers_afr "
             f"FROM {t.fq} WHERE CAST({c['gene']} AS STRING) IN UNNEST(@genes) GROUP BY 1",
             [C.A("genes", "STRING", GENES)], "variants in TTR, LDLR and APOB", max_gib=MG)
    if v.empty:
        raise SystemExit("STOPPED (reported): no row for TTR, LDLR or APOB. The gene column holds something else.")
    for k in ("carriers", "carriers_afr"):
        v[k] = pd.to_numeric(v[k], errors="coerce").fillna(0)
    cl = v["clinvar"].astype(str).str.lower()
    v["plp"] = cl.str.contains("pathogenic") & ~cl.str.contains("conflict|benign|uncertain")
    v["named"] = ""
    checks = []
    for name, (gene, rs, prot) in NAMED.items():
        hit = v["gene"].eq(gene) & v["rsid"].astype(str).str.contains(rf"{rs}(?![0-9])", regex=True)
        ok = hit & (v["protein"].astype(str).str.contains(prot, case=False, regex=True) if c["protein"] else True)
        v.loc[ok, "named"] = name
        checks.append({"variant": name, "rs_number": rs, "rs_number_found": "yes" if hit.any() else "NO",
                       "protein_change_confirmed": "yes" if ok.any() and c["protein"] else
                       "no protein column" if ok.any() else "NO"})
    C.show("3", "Were the two named variants found, by rs number and protein change?", pd.DataFrame(checks), counts=[])
    C.save_state(v.loc[v["plp"] | v["named"].ne("")], "v23_variants")
    OUT["v"] = v
    rows = []
    for gene in GENES:
        g = v.loc[v["gene"].eq(gene) & v["plp"]]
        one = float(g.loc[g["named"].ne(""), "carriers"].sum())
        rows.append({"gene": gene, "pathogenic_variants_listed": len(g), "carriers_all": g["carriers"].sum(),
                     "carriers_of_the_named_variant": one, "carriers_of_the_others": g["carriers"].sum() - one,
                     "carriers_african_ancestry": g["carriers_afr"].sum()})
    C.show("4", f"Carriers of pathogenic or likely pathogenic variants ({OUT['unit']})", pd.DataFrame(rows),
           counts=["carriers_all", "carriers_of_the_named_variant", "carriers_of_the_others",
                   "carriers_african_ancestry"],
           partitions=[("carriers_all", "carriers_of_the_named_variant", "carriers_of_the_others"),
                       ("carriers_all", "carriers_african_ancestry")],
           note="ClinVar pathogenic or likely pathogenic, with conflicting and uncertain left out. The sum counts "
                "someone with two such variants twice. A variant ClinVar has not classified is missed, so LDLR is a "
                "floor. A site with 50 or more different alternate alleles is not in the table at all.")
C.part("2 pathogenic variants", p_variants)


def _nested(shown, *others):
    """A count to print beside others that contain it, or are inside it. Hidden when it differs from any by 1 to 20."""
    return np.nan if any(1 <= abs(shown - o) <= C.hide_max() for o in others) else shown


def _arm(v, name):
    return v.loc[v["named"].eq("TTR V142I (older name V122I)")] if name == "TTR V142I" else \
        v.loc[v["gene"].isin(["LDLR", "APOB"]) & v["plp"]]


def p_people():
    """Who the carriers are, when the CDR says, and what their records hold."""
    v, t = OUT.get("v"), OUT.get("per")
    if v is None:
        return
    ehr = pd.Index(VIS.loc[pd.to_numeric(VIS["n_visits"], errors="coerce").fillna(0) >= 1, "person_id"])
    share = len(ehr) / max(STATE["persons"]["person_id"].nunique(), 1)
    who = None
    if t is not None:
        vid, pc = t.col(r"^vid$", r"variant_?id"), t.col(r"person_?ids?$")
        # The person list can be a plain ARRAY (type ends in []), or - when the table was written from Parquet, as
        # cb_variant_to_person in CDR v9 is - a RECORD holding `list`, each element holding `element`. Reading the
        # RECORD as if it were a column of people is what made this part fail on 2026-12-24, which left tables 5 and
        # 6 with nothing in them and the topic undecided.
        nested = f"{pc}.list.element" in t["columns"]
        src = (f"p AS person_id FROM {t.fq} t, UNNEST(t.{pc}) AS p" if t["columns"][pc].endswith("[]") else
               f"p.element AS person_id FROM {t.fq} t, UNNEST(t.{pc}.list) AS p" if nested else
               f"t.{pc} AS person_id FROM {t.fq} t")
        ids = sorted(set(pd.concat([_arm(v, a) for a in ("TTR V142I", "FH")])["vid"].astype(str)))
        try:
            who = P.qn(f"SELECT CAST(t.{vid} AS STRING) AS vid, " + src +
                       f" WHERE CAST(t.{vid} AS STRING) IN UNNEST(@vids)",
                       [C.A("vids", "STRING", ids)], "carriers by person", max_gib=MG)
        except Exception as exc:
            print(f"NOTE: the person-level table was not read: {str(exc)[:160]}. Raise MAX_GIB only after reading that "
                  "size: BigQuery bills about USD 6.25 per TiB.")
        if who is not None and who.empty:
            print("NOTE: none of the variant IDs is in the person-level table. The two tables may write the ID "
                  "differently, so this is not evidence of zero carriers.")
            who = None
    ldl = LABS.loc[LABS["lab"].astype(str).eq("ldl")].groupby("person_id")["v"].max()
    signs = {"TTR V142I": [("heart_failure", D._first(DX, "hf").index),
                           ("amyloidosis", D._first(DX, "amyloidosis").index),
                           ("carpal_tunnel", D._first(DX, "carpal_tunnel").index)],
             "FH": [("cardiovascular_disease", D._first(DX, "cvd").index), ("fh_code", D._first(DX, "fh").index),
                    ("ldl_190_or_more", ldl.index[ldl.ge(190)])]}
    rows = []
    for arm in ("TTR V142I", "FH"):
        a = _arm(v, arm)
        if not len(a):
            print(f"NOTE: {arm}: no variant was found in the annotation table. That is a failed lookup, not zero "
                  "carriers, so the arm is left undecided. Read table 3.")
            continue
        if who is not None:
            ppl = pd.Index(who.loc[who["vid"].isin(a["vid"].astype(str)), "person_id"].unique())
            seen = ppl.intersection(ehr)
            OUT[arm] = (len(seen), len(seen.intersection(signs[arm][0][1])), "counted")
            rows += [{"arm": arm, "measure": "carriers", "persons": _nested(len(ppl), len(seen))},
                     {"arm": arm, "measure": "carriers with an EHR visit", "persons": len(seen)}]
            rows += [{"arm": arm, "measure": f"of those, {k}",
                      "persons": _nested(len(seen.intersection(ix)), len(seen))} for k, ix in signs[arm]]
            if arm == "TTR V142I":
                hf, amy = seen.intersection(signs[arm][0][1]), seen.intersection(signs[arm][1][1])
                rows.append({"arm": arm, "measure": "heart failure and also an amyloidosis code",
                             "persons": _nested(len(hf.intersection(amy)), len(hf), len(amy))})
        else:
            n = int(a["carriers"].sum() * share)
            OUT[arm] = (n, np.nan, "projected")
            rows.append({"arm": arm, "measure": "carriers with an EHR visit, PROJECTED", "persons": n})
    C.show("5", "Carriers and their records", pd.DataFrame(rows), counts=["persons"],
           note=("Counted person by person." if who is not None else
                 f"PROJECTED: carriers times the {100 * share:.0f} percent of all participants who have an EHR visit. No "
                 "person-level genotype was read, so nothing here says how many carriers have the disease.") +
                " An empty cell differs from a row it sits inside by 1 to 20 people.")
C.part("3 the carriers", p_people)


def p_abandon():
    rows = [{"condition": "no variant annotation table readable in BigQuery", "value": float(OUT.get("ann") is None),
             "abandon_if": lambda x: x > 0}]
    for arm in ("TTR V142I", "FH"):
        n, ev, how = OUT.get(arm, (np.nan, np.nan, "not reached"))
        rows.append({"condition": f"{arm}: fewer than {MIN_CARRIERS} carriers with EHR data ({how})", "value": n,
                     "abandon_if": lambda x: x < MIN_CARRIERS})
        rows.append({"condition": f"{arm}: fewer than 50 carriers with the main outcome", "value": ev,
                     "abandon_if": lambda x: x < 50})
    t = G.abandon(rows)
    C.show("6", "Abandon conditions for topic 23, beside the numbers that decide them", t, counts=[],
           note="An empty value was not counted, and is not a pass. FH penetrance in All of Us is reported as already "
                "published, and V142I with heart failure was studied in a pooled analysis that included All of Us "
                "(PMID 39520444). What is left open is recognition: how often carriers with heart failure or carpal "
                "tunnel syndrome have an amyloidosis diagnosis at all.")
    if OUT.get("ann") is None:
        print("TOPIC 23: STOP - carriers cannot be counted in BigQuery here.")
        return
    for arm in ("TTR V142I", "FH"):
        m = t.loc[t["condition"].str.startswith(arm + ":")]
        how = OUT.get(arm, (0, 0, "not reached"))[2]
        print(f"TOPIC 23, {arm}:", "ABANDON" if m["met"].eq("ABANDON").any() else
              f"NOT DECIDED: carriers {how}, not counted" if m["met"].eq("").any() else
              "survives the counting stage")
C.part("4 abandon conditions", p_abandon)
C.end()
##### END V23 #####
