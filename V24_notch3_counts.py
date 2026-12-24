##### BEGIN V24 counting cell: genotype-first NOTCH3, the CADASIL recognition gap (TOPICS.md 24) #####
# Among carriers of a cysteine-altering NOTCH3 variant in an EGF-like repeat domain, how many have any stroke,
# migraine, white-matter-disease or vascular-dementia code at all? Population carrier rates are far above clinical
# CADASIL, so the gap between carrying and being recognised is the finding, not the risk ratio.
#
# This cell reads the same two tables as V23 and needs no Hail. What it needs that V23 does not is curation: the
# exposure is "cysteine-altering, inside an EGFr domain", and both halves of that are read off the protein change
# and a domain table, never off a ClinVar label. The domain boundaries come from reference/NOTCH3_EGFr.tsv, which
# carries its own citation; this cell will not guess them and stops when that file is missing.
#
# Three classes are counted separately and must not be pooled:
#   cysteine-altering inside an EGFr domain  - the CADASIL exposure
#   cysteine-altering outside those domains, and non-cysteine missense inside them - neither is the exposure
#   truncating (stop gained, frameshift)     - NOTCH3 loss of function does NOT cause CADASIL, and pooling it in
#                                              would dilute the carrier group with people who are not at risk
import re
from pathlib import Path

import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import genocore as G
import pmcore as P
import wbres as W

C.begin("V24", "Genotype-first NOTCH3 (CADASIL): counting cell")
STATE = X.ensure(X.needs(dx=["stroke", "migraine", "white_matter", "dementia", "htn"]),
                 globals().get("RUN_CONTROL", {}), label="topic 24, NOTCH3 recognition")
DX, VIS = STATE["dx"], STATE["visits"]
MG = globals().get("RUN_CONTROL", {}).get("max_gib", 120)
GENE = "NOTCH3"
REF_FILE = Path(C.__file__).resolve().parent / "reference" / "NOTCH3_EGFr.tsv"
MIN_CARRIERS = 300        # as in V23: at this size a proportion near 10 percent is known to about 3.4 points
MIN_EVENTS = 50
# Three-letter and one-letter amino acid codes, so that p.Arg182Cys and p.R182C read the same.
AA3 = ("Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val Ter Sec Xaa").split()
AA1 = list("ARNDCQEGHILKMFPSTWYVUUX")
OUT = {}


def _aa(tok):
    """One amino acid, from either spelling. Returns the one-letter code, or '' when it is not an amino acid."""
    tok = (tok or "").strip()
    if len(tok) == 1 and tok.upper() in set(AA1):
        return tok.upper()
    for three, one in zip(AA3, AA1):
        if tok.lower() == three.lower():
            return one
    return ""


_PROT = re.compile(r"p\.?\(?([A-Za-z]{1,3})([0-9]{1,5})([A-Za-z]{1,3}|\*|=)", re.I)


def parse_protein(s):
    """(reference aa, position, alternate aa) from an HGVS protein change, or (None, None, None).

    Handles p.Arg182Cys, p.R182C, p.(Cys183Arg) and the terminators p.Arg182* / p.Arg182Ter. A frameshift or a
    synonymous change returns its position with an alternate of 'fs' or '=', which the classifier needs in order
    to keep them out of the exposure rather than silently treating them as missense."""
    if not isinstance(s, str):
        return None, None, None
    m = _PROT.search(s)
    if not m:
        return None, None, None
    ref, pos, alt = _aa(m.group(1)), int(m.group(2)), m.group(3)
    if not ref:
        return None, None, None
    # What follows the residue number decides, not the three letters the pattern happened to capture: p.Cys183fs
    # captures "fs" there and would read as an unparseable missense, which is how a frameshift ends up counted
    # among the variants this cell could not classify instead of among the truncating ones.
    tail = s[m.end(2):].strip()
    if re.match(r"fs", tail, re.I):
        return ref, pos, "fs"
    if re.match(r"(\*|Ter|X)(?![a-rt-z])", tail, re.I):
        return ref, pos, "*"
    if tail.startswith("="):
        return ref, pos, "="
    return ref, pos, _aa(alt) or None


def p_find():
    """The annotation table and the person-level table: the same two V23 uses."""
    ann = [t for t in W.find(G.ASSETS["variant_annotation"]) if t.col(r"^gene_?symbol$", r"gene.*symbol", r"^genes?$")]
    per = [t for t in W.find(r"variant_?to_?person|person_?variant|carrier")
           if t.col(r"^vid$", r"variant_?id") and t.col(r"person_?ids?$")]
    W.show_tables("1", "Loaded tables that annotate variants, or link them to people", ann + per)
    OUT["ann"], OUT["per"] = (ann or [None])[0], (per or [None])[0]
    if OUT["ann"] is None:
        print("NOTE: no variant annotation table with a gene column is readable in BigQuery here. P00R table 6 shows "
              "whether it is loaded as a file instead; that route needs a different reader.")
    else:
        W.show_columns("2", OUT["ann"])
C.part("1 the variant tables", p_find)


def p_domains():
    """The curated EGF-like repeat boundaries. Without them there is no exposure definition, so the cell stops."""
    if not REF_FILE.exists():
        raise SystemExit(
            f"STOPPED (reported): {REF_FILE} is missing. The exposure is 'cysteine-altering inside an EGFr domain', "
            "and the domain boundaries have to come from a published reference, not from this code. Pull the repo "
            "again, or write the file with one row per EGF-like repeat (number, start, end) and its citation.")
    d = pd.read_csv(REF_FILE, sep="\t", comment="#")
    need = {"egfr", "start_aa", "end_aa"}
    if not need.issubset(d.columns) or not len(d):
        raise SystemExit(f"STOPPED (reported): {REF_FILE} needs the columns {sorted(need)} and at least one row; "
                         f"it has {list(d.columns)} and {len(d)} rows.")
    for c in ("egfr", "start_aa", "end_aa"):
        d[c] = pd.to_numeric(d[c], errors="coerce").astype("Int64")
    d = d.dropna(subset=["egfr", "start_aa", "end_aa"]).sort_values("egfr")
    bad = d.loc[d["end_aa"] < d["start_aa"]]
    if len(bad):
        raise SystemExit(f"STOPPED (reported): {len(bad)} row(s) of {REF_FILE} end before they start.")
    OUT["dom"] = d
    src = ""
    with REF_FILE.open() as fh:
        src = " ".join(l.lstrip("# ").strip() for l in fh if l.startswith("#"))[:300]
    C.show("3", "The curated EGF-like repeat domains of NOTCH3", d, counts=[], max_rows=40,
           note=f"Read from {REF_FILE.name}, not from this cell. Provenance: {src or 'none recorded in the file'}")


C.part("2 the curated domains", p_domains)


def _in_egfr(pos):
    d = OUT["dom"]
    hit = d.loc[d["start_aa"].le(pos) & d["end_aa"].ge(pos), "egfr"]
    return int(hit.iloc[0]) if len(hit) else 0


def p_variants():
    """Every NOTCH3 variant the annotation table lists, classified by what it does to a cysteine and where."""
    t = OUT.get("ann")
    if t is None or "dom" not in OUT:
        return
    c = {"vid": t.col(r"^vid$", r"variant_?id"), "gene": t.col(r"^gene_?symbol$", r"gene.*symbol", r"^genes?$"),
         "rsid": t.col(r"rs_?id"), "clinvar": t.col(r"clinvar.*class", r"clinvar.*signif", r"clinical_?signif"),
         "protein": t.col(r"^aa_?change$", r"protein_?change|hgvsp"),
         "cons": t.col(r"consequence", r"^effect$", r"variant_?class"),
         "n_all": t.col(r"^gvs_all_sc$", r"all_sc$"), "ac_all": t.col(r"^gvs_all_ac$", r"all_ac$")}
    print("columns used:", ", ".join(f"{k}={v}" for k, v in c.items()))
    if not (c["vid"] and c["protein"] and (c["n_all"] or c["ac_all"])):
        raise SystemExit("STOPPED (reported): this topic needs the variant ID, the protein change and a participant "
                         "count. The protein change is the exposure definition, so without it there is nothing to "
                         "classify. Read table 2 and correct the patterns here.")
    n = c["n_all"] or c["ac_all"]
    OUT["unit"] = "participants" if c["n_all"] else "alternate alleles"
    txt = lambda k: f"STRING_AGG(DISTINCT TO_JSON_STRING({c[k]}), ' ' LIMIT 8)" if c[k] else "CAST(NULL AS STRING)"  # noqa: E731
    v = P.qn(f"SELECT {c['vid']} AS vid, {txt('protein')} AS protein, {txt('rsid')} AS rsid, "
             f"{txt('clinvar')} AS clinvar, {txt('cons')} AS consequence, "
             f"MAX(SAFE_CAST({n} AS INT64)) AS carriers "
             f"FROM {t.fq} WHERE CAST({c['gene']} AS STRING) = @gene GROUP BY 1",
             [C.A("gene", "STRING", GENE)], "NOTCH3 variants", max_gib=MG)
    if v.empty:
        raise SystemExit("STOPPED (reported): the annotation table lists no NOTCH3 row. The gene column holds "
                         "something else, or this gene is spelled differently here.")
    v["carriers"] = pd.to_numeric(v["carriers"], errors="coerce").fillna(0)
    parsed = v["protein"].map(parse_protein)
    v["ref_aa"] = [p[0] for p in parsed]
    v["pos"] = pd.Series([p[1] for p in parsed], index=v.index, dtype="Int64")
    v["alt_aa"] = [p[2] for p in parsed]
    v["egfr"] = [(_in_egfr(int(p)) if pd.notna(p) else 0) for p in v["pos"]]
    missense = v["alt_aa"].isin(set(AA1)) & v["ref_aa"].notna()
    cys = missense & ((v["ref_aa"].eq("C") & v["alt_aa"].ne("C")) | (v["alt_aa"].eq("C") & v["ref_aa"].ne("C")))
    trunc = v["alt_aa"].isin(["*", "fs"])

    def _class(i):
        if trunc[i]:
            return "truncating: not CADASIL"
        if not missense[i]:
            return "not classifiable from the protein change"
        if cys[i] and v["egfr"][i]:
            return "cysteine-altering in an EGFr domain"
        if cys[i]:
            return "cysteine-altering outside the EGFr domains"
        return "missense, no cysteine change"

    v["class"] = [_class(i) for i in v.index]
    v["egfr_group"] = np.where(v["egfr"].between(1, 6), "EGFr 1-6", np.where(v["egfr"].ge(7), "EGFr 7-34", ""))
    OUT["v"] = v
    C.save_state(v.loc[v["class"].eq("cysteine-altering in an EGFr domain")], "v24_variants")
    g = (v.groupby("class").agg(variants=("vid", "nunique"), carriers=("carriers", "sum")).reset_index()
         .sort_values("carriers", ascending=False))
    C.show("4", f"Every NOTCH3 variant listed here, by what it does ({OUT['unit']})", g, counts=["carriers"],
           note="The exposure is the first row only. Truncating variants are kept apart because NOTCH3 loss of "
                "function does not cause CADASIL: pooling them would fill the carrier group with people who are not "
                "at risk. 'Not classifiable' is a protein change this cell could not read, not a variant with no "
                "effect - its count is the size of what is being left out.")
    ex = v.loc[v["class"].eq("cysteine-altering in an EGFr domain")]
    if len(ex):
        by = (ex.groupby("egfr_group").agg(variants=("vid", "nunique"), carriers=("carriers", "sum")).reset_index())
        C.show("5", "The exposure, split by where in the repeat array it sits", by, counts=["carriers"],
               note="The two groups are reported to differ in penetrance, with the 7-34 group common in population "
                    "databases and rarely clinical. The boundary is the reference file's, not this cell's; whether "
                    "the split holds here is one of the things this study would measure.")
    OUT["carriers_listed"] = float(ex["carriers"].sum())
C.part("3 NOTCH3 variants", p_variants)


def _nested(shown, other):
    """A count printed beside one that contains it. Hidden when the two differ by 1 to 20."""
    return np.nan if 1 <= abs(shown - other) <= C.hide_max() else shown


def p_people():
    """The carriers themselves, and whether anything in their record names what they carry."""
    v, t = OUT.get("v"), OUT.get("per")
    if v is None:
        return
    ehr = pd.Index(VIS.loc[pd.to_numeric(VIS["n_visits"], errors="coerce").fillna(0) >= 1, "person_id"])
    share = len(ehr) / max(STATE["persons"]["person_id"].nunique(), 1)
    ex = v.loc[v["class"].eq("cysteine-altering in an EGFr domain")]
    if not len(ex):
        print("TOPIC 24: no NOTCH3 variant here is cysteine-altering inside an EGFr domain. Read table 4: if "
              "'not classifiable' holds most of the variants, this is a parsing failure, not an absence.")
        return
    who = None
    if t is not None:
        vid, pc = t.col(r"^vid$", r"variant_?id"), t.col(r"person_?ids?$")
        # The person list is a plain ARRAY in some builds and a Parquet RECORD holding `list`/`element` in others.
        # Reading the RECORD as a column of people is what emptied V23's tables 5 and 6 on 2026-12-24.
        nested = f"{pc}.list.element" in t["columns"]
        src = (f"p AS person_id FROM {t.fq} t, UNNEST(t.{pc}) AS p" if t["columns"][pc].endswith("[]") else
               f"p.element AS person_id FROM {t.fq} t, UNNEST(t.{pc}.list) AS p" if nested else
               f"t.{pc} AS person_id FROM {t.fq} t")
        ids = sorted(set(ex["vid"].astype(str)))
        try:
            who = P.qn(f"SELECT CAST(t.{vid} AS STRING) AS vid, " + src +
                       f" WHERE CAST(t.{vid} AS STRING) IN UNNEST(@vids)",
                       [C.A("vids", "STRING", ids)], "NOTCH3 carriers by person", max_gib=MG)
        except Exception as exc:
            print(f"NOTE: the person-level table was not read: {str(exc)[:160]}. Raise MAX_GIB only after reading "
                  "that size: BigQuery bills about USD 6.25 per TiB.")
        if who is not None and who.empty:
            print("NOTE: none of these variant IDs is in the person-level table. The two tables may write the ID "
                  "differently, so this is not evidence of zero carriers.")
            who = None
    codes = [("any stroke", D._first(DX, "stroke").index), ("migraine", D._first(DX, "migraine").index),
             ("white matter disease", D._first(DX, "white_matter").index),
             ("dementia, any kind", D._first(DX, "dementia").index),
             ("hypertension", D._first(DX, "htn").index)]
    rows = []
    if who is None:
        n = int(OUT.get("carriers_listed", 0) * share)
        OUT["counted"] = (n, np.nan, "projected")
        rows.append({"group": "all carriers", "measure": "carriers with an EHR visit, PROJECTED", "persons": n})
    else:
        groups = {"all carriers": ex, "EGFr 1-6": ex.loc[ex["egfr_group"].eq("EGFr 1-6")],
                  "EGFr 7-34": ex.loc[ex["egfr_group"].eq("EGFr 7-34")]}
        first = None
        for label, a in groups.items():
            if not len(a):
                continue
            ppl = pd.Index(who.loc[who["vid"].isin(a["vid"].astype(str)), "person_id"].unique())
            seen = ppl.intersection(ehr)
            recognised = pd.Index([])
            for _, ix in codes[:4]:
                recognised = recognised.union(seen.intersection(ix))
            rows.append({"group": label, "measure": "carriers with an EHR visit", "persons": len(seen)})
            rows += [{"group": label, "measure": f"of those, {k}", "persons": _nested(len(seen.intersection(ix)),
                                                                                      len(seen))}
                     for k, ix in codes]
            rows.append({"group": label, "measure": "of those, any of the four neurological codes",
                         "persons": _nested(len(recognised), len(seen))})
            rows.append({"group": label, "measure": "of those, none of the four",
                         "persons": _nested(len(seen) - len(recognised), len(seen))})
            if first is None:
                first = (len(seen), len(recognised), "counted")
        OUT["counted"] = first or (0, 0, "counted")
    C.show("6", "Carriers of the exposure, and what their records hold", pd.DataFrame(rows), counts=["persons"],
           note=("Counted person by person. The last two rows are the recognition gap itself: how many carriers "
                 "have any of stroke, migraine, white-matter disease or dementia, and how many have none."
                 if who is not None else
                 f"PROJECTED: listed carriers times the {100 * share:.0f} percent of participants with an EHR visit. "
                 "No person-level genotype was read, so nothing here says how many carriers have anything at all.") +
                " An empty cell differs from the row it sits inside by 1 to 20 people. A code is not a diagnosis "
                "made because of the genotype: nobody in this CDR was told what they carry.")
C.part("4 the carriers", p_people)


def p_abandon():
    n, ev, how = OUT.get("counted", (np.nan, np.nan, "not reached"))
    rows = [{"condition": "no variant annotation table readable in BigQuery", "value": float(OUT.get("ann") is None),
             "abandon_if": lambda x: x > 0},
            {"condition": "no protein change could be classified", "value": float(OUT.get("carriers_listed", 0) <= 0),
             "abandon_if": lambda x: x > 0},
            {"condition": f"fewer than {MIN_CARRIERS} carriers with EHR data ({how})", "value": n,
             "abandon_if": lambda x: x < MIN_CARRIERS},
            {"condition": f"fewer than {MIN_EVENTS} carriers with any of the four codes", "value": ev,
             "abandon_if": lambda x: x < MIN_EVENTS}]
    t = G.abandon(rows)
    C.show("7", "Abandon conditions for topic 24, beside the numbers that decide them", t, counts=[],
           note="An empty value was not counted, and is not a pass. The finding this topic is after is the share of "
                "carriers with no neurological code at all, so a low event count does not kill it - it is the "
                "result. What kills it is too few carriers to put an interval around that share.")
    if OUT.get("ann") is None or OUT.get("carriers_listed", 0) <= 0:
        print("TOPIC 24: STOP - the exposure could not be built here.")
        return
    print("TOPIC 24:", "ABANDON" if t["met"].eq("ABANDON").any() else
          f"NOT DECIDED: carriers {how}, not counted" if t["met"].eq("").any() else
          "survives the counting stage")
C.part("5 abandon conditions", p_abandon)
C.end()
##### END V24 #####
