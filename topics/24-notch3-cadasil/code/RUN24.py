"""RUN24.py - topic 24, the whole study in one bounded run. The only file to start in the Workbench.

The one notebook cell that starts it is in RUN-GUIDE.md, and only there.

It asks one question: of the people who carry a cysteine-altering NOTCH3 variant AND already have a compatible
cerebrovascular or small-vessel record, with at least a year of observation after CADASIL got its own code, how many
have CADASIL recorded? PROTOCOL-NOTCH3-2026-12-25.md is the design; nothing here may differ from it.

First a free check of the setup: which tables, and the list of participants to leave out. A setup problem stops the
cell before the paid scan and is not a result. Then four gates run in order and the first failure ends the run with its
reason. Nothing is estimated before all four pass. Then two phases. ANALYSIS works with complete numbers and keeps them in internal_unmasked/, which never leaves.
RELEASE renders the masked tables, figure and sentence into a holding folder, reviews them together, and only if
nothing is wrong copies them to release/. If the review fails, release/ stays empty.
"""
import contextlib
import hashlib
import io
import json
import os
import re
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(globals().get("REPO", Path.home() / "repos" / "new24-clean"))
HERE = REPO / "topics" / "24-notch3-cadasil" / "code"
for _p in (str(REPO), str(HERE)):
    if _p in sys.path:
        sys.path.remove(_p)
    sys.path.insert(0, _p)
for _m in ("notch3core", "aou_core", "pmcore", "wbres"):      # a git pull must reach a running kernel
    if not globals().get("KEEP_MODULES"):
        sys.modules.pop(_m, None)
import aou_core as C  # noqa: E402
import notch3core as N  # noqa: E402
import pmcore as P  # noqa: E402
import wbres as W  # noqa: E402

CDR = globals().get("CDR", "")       # resolve the v9 dataset in this workspace, never another workspace default
BUCKET = globals().get("BUCKET", "ruti_runs")
OUT_DIR = globals().get("OUT_DIR", "")                              # only for a workspace with no bucket of its own
MAX_GIB = globals().get("MAX_GIB", 600)       # refused above this, per query. 600 GiB is about USD 3.70 at list price

# Where the list of faulty samples is: CDR v9 Known Issue 8, named in the v9 Data Dictionary. A table ("dataset.table")
# or a file ("gs://..." or a path). Required. The two table settings are needed only when more than one table matches.
EXCLUDE = str(globals().get("EXCLUDE", "")).strip()
ANNOTATION_TABLE = str(globals().get("ANNOTATION_TABLE", "")).strip()
LINKAGE_TABLE = str(globals().get("LINKAGE_TABLE", "")).strip()

# Say True only if no topic 24 output from an earlier run was ever copied out of the Workbench.
EARLIER_NEVER_LEFT = bool(globals().get("EARLIER_NEVER_LEFT", False))

# ---------------------------------------------------------------- the design, fixed 2026-12-25, amended 2026-12-26, before any count
VERSION = "NOTCH3-RECOGNITION-2026.12.26"
ERA = "2018-10-01"                 # ICD-10-CM I67.850 took effect with FY2019
CUTOFF = P.CDR_CUTOFF              # v9 data end
MIN_OBS_DAYS = 365
CLAIM = 0.5                        # the prespecified claim: fewer than half are recorded
ATTRIBUTABLE_LOW = 1 / 3           # lower limit of the share of carriers' strokes due to the variant: (OR-1)/OR at the
                                   # lower 95% limit of UK Biobank's OR, 1.50 (Cho 2021). Protocol section 9
MASK = 20
MIN_DENOMINATOR = N.min_denominator(CLAIM, MASK)       # 56
MIN_REF_SHARE = 0.99               # and each variant that disagrees is refused by itself
MIN_REF_POSITIONS = 100            # distinct residues that must agree with the canonical protein
LINK_FOUND, LINK_LOW, LINK_HIGH = 0.95, 0.90, 1.10
CADASIL_CODE = "I67.850"
CADASIL_NAME = r"cerebral autosomal dominant arteriopathy with subcortical infarcts and leu[ck]oencephalopathy|\bcadasil\b"
CADASIL_NOT = r"type 2|family|history of|suspect|recessive|carrier|screen|at risk|htra1"
# Compatible phenotype, by source code. Migraine and haemorrhage are left to a sensitivity analysis: neither is
# specific, and migraine alone would fill the denominator with people nobody would test.
FAMILIES = {
    "ischaemic": r"^(I63|I69\.3|Z86\.73|G45\.[01289]|433\.[0-9]1|434\.[0-9]1|435|V12\.54)",
    "vascular_dementia": r"^(F01|290\.4)",
    "white_matter": r"^(I67\.3|R90\.82)",
    "broad_only": r"^(G43\.1|346\.0|I61|431)",
}
CORE = ["ischaemic", "vascular_dementia", "white_matter"]
STD_INTENT = {
    "ischaemic": r"infarct|ischa?emi|stroke|cerebrovascular accident",
    "vascular_dementia": r"vascular dementia|multi-?infarct|arteriosclerotic dementia",
    "white_matter": r"leu[ck]oencephalopathy|white matter",
    "broad_only": r"migraine with aura|intracerebral ha?emorrhage|cerebral ha?emorrhage",
}


class Stop(Exception):
    """A gate that did not pass. Carries the decision and one plain sentence, never a count of 1-20."""


class Setup(Exception):
    """Something to fix in the workspace or the cell before the run. Never a result, and never a reason to drop."""


CONCEPT_SQL = """SELECT concept_id, concept_name, vocabulary_id, concept_code, standard_concept
FROM `{CDR}.concept`
WHERE (vocabulary_id IN ('ICD9CM', 'ICD10CM') AND REGEXP_CONTAINS(concept_code, @code_rx))
   OR (vocabulary_id = 'SNOMED' AND REGEXP_CONTAINS(LOWER(concept_name), @name_rx))"""
MAPS_SQL = """SELECT r.concept_id_1 AS source_id, c.concept_id, c.concept_name, c.vocabulary_id, c.concept_code
FROM `{CDR}.concept_relationship` r JOIN `{CDR}.concept` c ON c.concept_id = r.concept_id_2
WHERE r.relationship_id = 'Maps to' AND c.standard_concept = 'S' AND r.concept_id_1 IN UNNEST(@ids)"""
# Diagnoses sit in condition_occurrence, and history codes such as Z86.73 usually in observation.
RECORD_SQL = """SELECT x.person_id, x.cid, x.scid, COALESCE(s.vocabulary_id, '') AS source_vocabulary,
       MIN(x.d) AS first_date, MAX(x.d) AS last_date
FROM (
  SELECT person_id, condition_concept_id AS cid, condition_source_concept_id AS scid, condition_start_date AS d
  FROM `{CDR}.condition_occurrence`
  WHERE condition_concept_id IN UNNEST(@std) OR condition_source_concept_id IN UNNEST(@src)
  UNION ALL
  SELECT person_id, observation_concept_id AS cid, observation_source_concept_id AS scid, observation_date AS d
  FROM `{CDR}.observation`
  WHERE observation_concept_id IN UNNEST(@std) OR observation_source_concept_id IN UNNEST(@src)
) x LEFT JOIN `{CDR}.concept` s ON s.concept_id = x.scid
WHERE x.d <= @cutoff
GROUP BY 1, 2, 3, 4"""
VISIT_SQL = """SELECT v.person_id, MIN(v.visit_start_date) AS first_visit, MAX(v.visit_start_date) AS last_visit
FROM `{CDR}.visit_occurrence` v
{SRC_JOIN}
WHERE REGEXP_CONTAINS(COALESCE({SRC_EXPR}, ''), @ehr_rx) AND v.visit_start_date BETWEEN @era AND @cutoff
GROUP BY 1"""

G = {}            # what the gates hand on
DECISION = {"value": "", "why": "", "reading": ""}
CHECKS = []
HELD = []         # (table id, title, frame, its count columns, note): nothing is printed until the release review
PRIMARY = "P  carriers with a compatible record"


def check(gate, what, ok, detail=""):
    CHECKS.append({"gate": gate, "check": what, "result": "PASS" if ok else "FAIL", "detail": detail})
    return ok


def show(tid, title, df, people=(), note=None):
    """Hold one masked table for the release review."""
    N.assert_safe(df, people)
    HELD.append((tid, title, df.reset_index(drop=True), list(people), note))


def is_variant(d, v):
    return d["ref"].eq(v[0]) & d["pos"].eq(v[1]) & d["alt"].eq(v[2])


def ask(sql, prms, label):
    return P.qn(sql, prms, label, max_gib=MAX_GIB)


# ------------------------------------------------------------------------------- the setup, before anything is paid
def pick(found, choice, setting, what):
    """The one table to use. Several matches are never resolved by guessing."""
    found = {t.fq.strip("`"): t for t in found}
    names = sorted(found)
    if choice:
        want = choice.replace("`", "").split(".")
        found = {k: t for k, t in found.items() if k.split(".")[-len(want):] == want}
    if len(found) == 1:
        return next(iter(found.values()))
    if not names:
        raise Setup(f"no {what} is linked to this workspace. Add it under Resources")
    raise Setup(f"{'no' if choice and not found else 'more than one'} {what} matches. Set {setting} to one of: "
                + ", ".join(names))


def annotation_table():
    t = pick([t for t in W.find(r"((?<![a-z])vat(?![a-z])|variant_?annotation|annotation_table)")
              if t.col(r"^gene_?symbol$") and t.col(r"^transcript$", r"^transcript_?id$", r"^feature$")
              and t.col(r"^aa_?change$", r"protein_?change|hgvsp") and t.col(r"^vid$", r"^variant_?id$")],
             ANNOTATION_TABLE, "ANNOTATION_TABLE", "table with gene, transcript, protein change and variant ID")
    if not (t.col(r"consequence") and t.col(r"^gvs_all_sc$", r"all_sc$")):
        raise Setup("the annotation table has no consequence or no participant-count column")
    return t


def linkage_table():
    return pick([t for t in W.find(r"variant_?to_?person|person_?variant") if t.col(r"^vid$", r"variant_?id")
                 and t.col(r"person_?ids?$")], LINKAGE_TABLE, "LINKAGE_TABLE", "variant-to-person table")


def excluded_people():
    """The participants All of Us says to remove. The list is checked and used, never printed or saved."""
    if not EXCLUDE:
        raise Setup("EXCLUDE is not set. Give the table or file that lists the samples in CDR v9 Known Issue 8; the v9 "
                    "Data Dictionary names it")
    try:
        if EXCLUDE.startswith("gs://"):
            proj = os.environ.get("GOOGLE_CLOUD_PROJECT") or os.environ.get("GOOGLE_PROJECT")
            values = N.parse_ids(W._run(["gcloud", "storage", "cat", "--range=0-100000", EXCLUDE]
                                        + ([f"--billing-project={proj}"] if proj else [])))
        elif "/" in EXCLUDE:
            with open(Path(EXCLUDE).expanduser(), encoding="utf-8") as f:
                values = N.parse_ids(f.read(100_000))
        else:
            name = re.escape(EXCLUDE.replace("`", "").split(".")[-1])
            t = pick(W.find(rf"\|{name}$"), EXCLUDE, "EXCLUDE", "table of that name")
            col = t.col(N.ID_COLUMN)
            if not col:
                raise Setup("the EXCLUDE table has no participant ID column")
            values = ask(f"SELECT DISTINCT CAST({col} AS STRING) AS listed FROM {t.fq} LIMIT 1000", [],
                         "samples to leave out")["listed"]
    except Setup:
        raise
    except Exception as exc:
        raise Setup(f"the EXCLUDE list could not be read ({type(exc).__name__})")
    ids = N.faulty_ids(values)
    if ids is None:
        raise Setup("the EXCLUDE list does not hold exactly the number of participant IDs that Known Issue 8 describes")
    here = ask("SELECT COUNT(DISTINCT person_id) AS n FROM `{CDR}.person` WHERE person_id IN UNNEST(@ids)",
               [C.A("ids", "INT64", ids)], "the samples to leave out are in this release")
    if int(here["n"].iloc[0]) != len(ids):
        raise Setup("the EXCLUDE list holds IDs that are not in this release, so it is probably another list")
    return pd.Index(ids)


def prepare():
    """Free apart from two very small queries. Every problem is reported at once, so one more visit fixes them all."""
    wrong = []
    for key, fn in (("annotation", annotation_table), ("linkage", linkage_table), ("excluded", excluded_people)):
        try:
            G[key] = fn()
        except Setup as s:
            wrong.append(str(s))
        except Exception as exc:
            wrong.append(f"the workspace's tables could not be listed ({type(exc).__name__})")
    if wrong:
        raise SystemExit("STOPPED in the setup, before the paid scan. This is not a result. To fix:\n  - "
                         + "\n  - ".join(dict.fromkeys(wrong)))
    check("0 setup", "one annotation table and one variant-to-person table", True)
    check("0 setup", "the samples in CDR v9 Known Issue 8 are left out of every step", True)


def keep(d):
    """Drop the listed participants. Used on every table of people, so they are in no numerator and no denominator."""
    return d.loc[~d["person_id"].isin(G["excluded"])]


# ----------------------------------------------------------------------------------------- gate 1: the transcript
def gate_transcript():
    """The annotation table must carry an accepted version of the MANE transcript, and its residues must be the canonical protein's."""
    seq, dom = N.load_reference()
    G.update(seq=seq, dom=dom)
    t = G["annotation"]
    c = dict(vid=t.col(r"^vid$", r"^variant_?id$"), gene=t.col(r"^gene_?symbol$"),
             tx=t.col(r"^transcript$", r"^transcript_?id$", r"^feature$"),
             protein=t.col(r"^aa_?change$", r"protein_?change|hgvsp"), cons=t.col(r"^consequence$", r"consequence"),
             n=t.col(r"^gvs_all_sc$", r"all_sc$"))

    def text(k):
        ty = str(t["columns"][c[k]])
        return (f"ARRAY_TO_STRING(ARRAY(SELECT CAST(z AS STRING) FROM UNNEST({c[k]}) AS z), ' ')"
                if ty.endswith("[]") else f"CAST({c[k]} AS STRING)")

    # One row per variant and transcript. Never STRING_AGG across transcripts: that is what broke the legacy cell.
    v = ask(f"SELECT DISTINCT {c['vid']} AS vid, {c['tx']} AS tx, {text('protein')} AS protein, "
            f"{text('cons')} AS consequence, SAFE_CAST({c['n']} AS INT64) AS listed FROM {t.fq} "
            f"WHERE {c['gene']} = @gene AND (STARTS_WITH({c['tx']}, 'ENST00000263388') "
            f"OR STARTS_WITH({c['tx']}, 'NM_000435'))",
            [C.S("gene", "STRING", N.GENE)], "NOTCH3 on the MANE transcript")
    v["status"] = v["tx"].map(N.transcript_status)
    seen = ", ".join(sorted(set(v["tx"].astype(str)))) or "none"
    v = v.loc[v["status"].eq("accepted")]       # no version, or another one, does not establish the numbering
    if not check("1 transcript", "transcript ENST00000263388.7 or .6 (same coding sequence), or NM_000435.3", len(v) > 0,
                 f"found: {seen}"):
        raise Stop("STOP: the annotation table does not carry an accepted version of the MANE transcript of NOTCH3")
    # Keep every accepted alias: one source may omit an otherwise valid
    # variant. curate() reconciles biologically identical annotations and
    # refuses contradictions; no variant is counted twice.
    vid_fields = v["vid"].astype(str).str.extract(r"^(?:chr)?19-([1-9][0-9]*)-([ACGT]+)-([ACGT]+)$")
    bad_vid = vid_fields.isna().any(axis=1) | vid_fields[1].eq(vid_fields[2])
    if not check("1 transcript", "variant IDs read chromosome 19-position-ref-alt", not bad_vid.any()):
        raise Stop("STOP: some NOTCH3 variant IDs are not on chromosome 19 or are written differently")
    cur = N.curate(v, dom, seq)
    share, positions = N.reference_agreement(cur, seq)
    if not check("1 transcript", f"at least {MIN_REF_SHARE:.0%} of missense reference residues equal Q9UM47-1, over at least "
                 f"{MIN_REF_POSITIONS} residues", share >= MIN_REF_SHARE and positions >= MIN_REF_POSITIONS,
                 f"{100 * share:.1f}% agree over {positions:,} residues"):
        raise Stop("STOP: the protein changes are not numbered on canonical Q9UM47-1")
    ex = cur.loc[cur["class"].eq(N.EXPOSURE)]
    pc = is_variant(ex, N.POSITIVE_CONTROL).any()
    if not check("1 transcript", "positive control p.Arg1231Cys is in the exposure", bool(pc)):
        raise Stop("STOP: the commonest published variant is missing, so the extraction is not complete")
    # Linkage uses the annotation counts for the exact accepted transcript.
    # Missing/conflicting counts for an exposure variant cannot be ignored.
    counts = v.loc[v["vid"].isin(cur.loc[cur["class"].isin([N.EXPOSURE, N.LINKER]), "vid"]),
                   ["vid", "listed"]]
    numeric = pd.to_numeric(counts["listed"], errors="coerce")
    ok_counts = (numeric.notna().all() and numeric.ge(0).all() and numeric.mod(1).eq(0).all()
                 and counts.assign(listed=numeric).groupby("vid")["listed"].nunique().le(1).all())
    if not check("1 transcript", "valid and consistent listed counts for eligible variants", bool(ok_counts)):
        raise Stop("STOP: the annotation counts are missing, invalid or contradictory")
    G.update(cur=cur, listed=v.groupby("vid")["listed"].max())
    k = cur["class"].value_counts()
    number = {x: "0" if not k.get(x, 0) else f"<={MASK}" if k[x] <= MASK else f"{int(k[x]):,}" for x in N.CLASSES}
    show("2", "Every NOTCH3 variant on the MANE transcript, by class",
         pd.DataFrame({"class": N.CLASSES, "distinct variants": [number[x] for x in N.CLASSES]}),
         note="Distinct variants, not people; 1-20 shown as <=20 all the same. The first row is the exposure: a cysteine gained or lost inside one of "
              "the 34 EGF-like repeats, plus p.Arg544Cys. Refused rows are never guessed at.")


# -------------------------------------------------------------------------------------------- gate 2: the carriers
def gate_linkage():
    """Carriers must be readable person by person, and agree with the counts the annotation table itself lists."""
    cur, listed = G["cur"], G["listed"]
    want = cur.loc[cur["class"].isin([N.EXPOSURE, N.LINKER])].copy()
    t = G["linkage"]
    vid, pc = t.col(r"^vid$", r"variant_?id"), t.col(r"person_?ids?$")
    # The person list is an ARRAY in some builds and a RECORD holding list/element in v9 (topic 23, 2026-12-24).
    if t["columns"][pc].endswith("[]"):
        src = f"SELECT t.{vid} AS vid, p AS person_id FROM {t.fq} t, UNNEST(t.{pc}) AS p"
    elif f"{pc}.list.element" in t["columns"]:
        src = f"SELECT t.{vid} AS vid, p.element AS person_id FROM {t.fq} t, UNNEST(t.{pc}.list) AS p"
    else:
        src = f"SELECT t.{vid} AS vid, t.{pc} AS person_id FROM {t.fq} t"
    who = ask(f"{src} WHERE t.{vid} IN UNNEST(@vids)", [C.A("vids", "STRING", sorted(want["vid"].astype(str)))],
              "NOTCH3 carriers by person")
    ids = pd.to_numeric(who["person_id"], errors="coerce")
    if not check("2 linkage", "participant keys are valid positive integers",
                 bool(ids.notna().all() and ids.gt(0).all() and ids.mod(1).eq(0).all())):
        raise Stop("STOP: variant-to-person linkage contains invalid participant keys")
    who["person_id"] = ids.astype("int64")
    who = who.drop_duplicates(["vid", "person_id"])
    got = who.groupby("vid")["person_id"].nunique()

    def linkage_ok(variants):
        exp = listed.reindex(variants["vid"]).astype(float)
        linked = got.reindex(exp.index).fillna(0)
        if (exp.eq(0) & linked.gt(0)).any():
            return False, False
        exp = exp[exp > 0]
        if not len(exp):
            return False, False
        found = float(exp.index.isin(got.index).mean())
        ratio = float(got.reindex(exp.index).fillna(0).sum() / exp.sum())
        return found >= LINK_FOUND, LINK_LOW <= ratio <= LINK_HIGH

    # The pre-specified gate belongs to the primary exposure, not a mixture of
    # exposure and linker-only variants. Linker coverage may not rescue failed
    # primary linkage. Record it separately for S7.
    exposure = want.loc[want["class"].eq(N.EXPOSURE)]
    a0, b0 = linkage_ok(exposure)
    a = check("2 linkage", f"at least {LINK_FOUND:.0%} of listed exposure variants are linked to people", a0)
    b = check("2 linkage", f"linked exposure carriers are {LINK_LOW:.0%}-{LINK_HIGH:.0%} of listed carriers", b0)
    if not (a and b):
        raise Stop("STOP: carriers in the person table do not match the annotation table's own counts")
    linkers = want.loc[want["class"].eq(N.LINKER)]
    positive_linkers = listed.reindex(linkers["vid"]).gt(0).any()
    # No listed linker carriers implies no added population, not a failure.
    # If linker coverage is incomplete, S7 is explicitly unavailable instead
    # of silently classifying a partially linked group.
    G["linker_ok"] = (all(linkage_ok(linkers)) if positive_linkers
                      else not got.reindex(linkers["vid"]).fillna(0).gt(0).any())
    # The two tables were compared as released; only then are the faulty samples dropped.
    G["who"] = keep(who).merge(want[["vid", "class", "ref", "pos", "alt", "tier"]], on="vid")


# ------------------------------------------------------------------------------------- gate 3: the diagnosis exists
def gate_diagnosis():
    """I67.850 and any SNOMED concept are accepted by name, and must be in use in this release."""
    code_rx = "|".join([r"^I67\.850$"] + list(FAMILIES.values()))
    con = ask(CONCEPT_SQL, [C.S("code_rx", "STRING", code_rx),
                            C.S("name_rx", "STRING", CADASIL_NAME)], "concepts")
    name, voc = con["concept_name"].astype(str).str.lower(), con["vocabulary_id"].astype(str)
    named = name.str.contains(CADASIL_NAME) & ~name.str.contains(CADASIL_NOT)
    icd = con.loc[voc.eq("ICD10CM") & con["concept_code"].eq(CADASIL_CODE) & named]
    if not check("3 diagnosis", "ICD-10-CM I67.850 exists and is named CADASIL", len(icd) == 1):
        raise Stop("STOP: I67.850 is not in this release's vocabulary under the expected name")
    sno = con.loc[voc.eq("SNOMED") & named]
    check("3 diagnosis", "SNOMED concept named CADASIL (used when present, not required)", True,
          f"{len(sno)} accepted by name")
    src = {int(icd["concept_id"].iloc[0]): "cadasil"}
    codes = con.loc[voc.isin(["ICD9CM", "ICD10CM"])]
    for fam, rx in FAMILIES.items():
        src.update({int(i): fam for i in codes.loc[codes["concept_code"].astype(str).str.contains(rx), "concept_id"]})
    maps = ask(MAPS_SQL, [C.A("ids", "INT64", sorted(src))], "standard concepts the codes map to")
    sno_src = {int(i): "cadasil" for i in sno["concept_id"]}
    std, refused = {int(i): "cadasil" for i in sno.loc[sno["standard_concept"].eq("S"), "concept_id"]}, []
    for sid, cid, nm in zip(maps["source_id"], maps["concept_id"], maps["concept_name"]):
        fam = src[int(sid)]
        if int(cid) in std or fam == "cadasil":          # a broad mapping of I67.850 is never taken as CADASIL
            continue
        if re.search(STD_INTENT[fam], str(nm), re.I):
            std[int(cid)] = fam
        else:
            refused.append(str(nm))
    glossary = pd.concat([
        con.loc[con["concept_id"].isin(src)].assign(set=lambda d: d["concept_id"].map(src)),
        sno.assign(set="cadasil"), maps.loc[maps["concept_id"].isin(std)].drop_duplicates("concept_id")
        .assign(set=lambda d: d["concept_id"].map(std))])[["set", "vocabulary_id", "concept_code", "concept_name"]]
    show("4", "Every concept in every definition", glossary.drop_duplicates().sort_values(list(glossary.columns)),
         note=f"No counts. {len(set(refused))} standard concept(s) that a code maps to were refused because their "
              "names do not say what the code says; such records still count through the source code.")
    cut = C.S("cutoff", "DATE", CUTOFF)
    rec = ask(RECORD_SQL, [C.A("std", "INT64", sorted(std)),
                           C.A("src", "INT64", sorted(set(src) | set(sno_src))), cut], "diagnosis records")
    rec = keep(rec).copy()
    # A record that came with an ICD code is judged by that code. The standard concept speaks only for the rest.
    by_src = rec["scid"].map(lambda x: src.get(int(x)) if pd.notna(x) else None)
    is_icd = rec["source_vocabulary"].isin(["ICD9CM", "ICD10CM"])
    by_std = rec["cid"].map(lambda x: std.get(int(x)) if pd.notna(x) else None)
    by_sno_src = rec["scid"].map(lambda x: sno_src.get(int(x)) if pd.notna(x) else None)
    # A qualifying named SNOMED source is evidence in its own right. Otherwise
    # use the standard concept only without an ICD source. An out-of-scope ICD
    # code must never become CADASIL merely because its standard mapping says so.
    rec["set"] = by_src.where(is_icd, by_sno_src.combine_first(by_std))
    rec["by_code"] = by_src.eq("cadasil")
    rec = rec.dropna(subset=["set"])
    for k in ("first_date", "last_date"):
        rec[k] = C.to_date(rec[k])
    dx = rec.loc[rec["set"].eq("cadasil")]
    if not check("3 diagnosis", "more than 20 people anywhere in the release have CADASIL recorded",
                 dx["person_id"].nunique() > MASK):
        raise Stop("STOP: CADASIL is hardly recorded in this release at all, so its absence in carriers says nothing")
    G.update(rec=rec, cadasil=pd.Index(dx["person_id"].unique()),
             cadasil_code=pd.Index(dx.loc[dx["by_code"], "person_id"].unique()))


# ----------------------------------------------------------------------------------------- the cohort, one builder
def first_of(families, twice=False):
    """person_id -> first compatible date. twice: only people with records on two different dates."""
    r = G["rec"].loc[G["rec"]["set"].isin(families)]
    g = r.groupby("person_id").agg(a=("first_date", "min"), z=("last_date", "max"))
    return (g.loc[g["z"].gt(g["a"])] if twice else g)["a"]


def observed(start, days=MIN_OBS_DAYS):
    """People with an EHR visit on or after `start` + days. `start` is never earlier than the code's first day."""
    v = G["visits"]
    s = start.reindex(v.index).dropna().clip(lower=pd.Timestamp(ERA))
    return s.index[(v.loc[s.index, "last_visit"] - s).dt.days.ge(days)]


# --------------------------------------------------------------------------------------- gate 4: the denominator
def gate_denominator():
    """Enough carriers with the disease and the time to have had it named."""
    v = ask(P.with_src(VISIT_SQL, "visit_occurrence", "v"),
            [C.S("ehr_rx", "STRING", r"^EHR site"), C.S("era", "DATE", ERA), C.S("cutoff", "DATE", CUTOFF)],
            "EHR visits since the code began")
    if not check("4 denominator", "EHR visits since October 2018 are readable", len(v) > 0):
        raise Stop("STOP: no EHR visit was returned, so observation cannot be judged")
    for k in ("first_visit", "last_visit"):
        v[k] = C.to_date(v[k])
    G["visits"] = v = keep(v).set_index("person_id")
    who = G["who"]
    ex = pd.Index(who.loc[who["class"].eq(N.EXPOSURE), "person_id"].unique())
    first = first_of(CORE)
    obs_all = observed(v["first_visit"])
    obs_sym = observed(first)
    pop = ex.intersection(obs_sym)
    G.update(ex=ex, first=first, obs_all=obs_all, obs_sym=obs_sym, pop=pop)
    # Gate output is categorical; do not bypass the joined ledger with a
    # denominator in prose, especially if the analysis later fails.
    if not check("4 denominator", f"at least {MIN_DENOMINATOR} carriers with a compatible record and a year of "
                 "observation", len(pop) >= MIN_DENOMINATOR):
        raise Stop(f"STOP: fewer than {MIN_DENOMINATOR} observed carriers have a compatible record. Even a masked "
                   "numerator could then not show that fewer than half are recorded. Drop the topic")


# ------------------------------------------------------------------------------------------------- the analysis
def sensitivity_sets():
    """name -> denominator. Each changes ONE thing about the primary denominator."""
    who, first = G["who"], G["first"]
    ex, pop = G["ex"], G["pop"]
    e = who.loc[who["class"].eq(N.EXPOSURE)]
    founder = is_variant(e, N.POSITIVE_CONTROL) | is_variant(e, N.EAST_ASIAN_FOUNDER)
    birth = G["person"]["birth"]
    age = (first.reindex(pop).clip(lower=pd.Timestamp(ERA)) - birth.reindex(pop)).dt.days / 365.25
    age = age.where(age.ge(0))  # an impossible negative age is missing, not young
    return {
        "S1 two years of observation": ex.intersection(observed(first, 730)),
        "S2 any later visit, no minimum": ex.intersection(observed(first, 1)),
        "S3 compatible records on two dates": ex.intersection(observed(first_of(CORE, twice=True))),
        "S4 vascular dementia or white-matter record": ex.intersection(observed(first_of(CORE[1:]))),
        "S5 adding migraine with aura and haemorrhage": ex.intersection(observed(first_of(list(FAMILIES)))),
        "S6 without p.Arg1231Cys or p.Arg544Cys": pop.difference(e.loc[founder, "person_id"]),
        "S7 adding cysteine changes between repeats":
            pd.Index(who["person_id"].unique()).intersection(G["obs_sym"]) if G.get("linker_ok") else None,
        "S8 under 65 when both could be recorded": age.index[age.lt(65)],
    }


def fetch_context():
    """The person table, and who was sequenced. Read only after every gate has passed."""
    p = ask(P.PERSON_SQL, [], "person table")
    p["birth"] = C.to_date(p["birth_datetime"])
    G["person"] = keep(p).set_index("person_id")
    if not G["person"].index.is_unique or not G["pop"].isin(G["person"].index).all():
        raise RuntimeError("primary population does not link uniquely to person records")
    cb = [t for t in W.find(r"\|cb_search_person$") if t.col(r"^has_whole_genome_variant$")]
    G["wgs"] = None
    if cb:
        w = ask(f"SELECT person_id FROM {cb[0].fq} WHERE CAST({cb[0].col('^has_whole_genome_variant$')} AS STRING) "
                "IN ('1', 'true')", [], "participants with a genome")
        G["wgs"] = pd.Index(keep(w)["person_id"].unique()) if len(w) else None


def analyse():
    """Registers every set in priority order, resolves disclosure once, then prints."""
    ex, pop, obs_all, obs_sym, wgs = (G[k] for k in ("ex", "pop", "obs_all", "obs_sym", "wgs"))
    dx, person = G["cadasil"], G["person"]
    who = G["who"].loc[G["who"]["class"].eq(N.EXPOSURE)]
    common = pop.intersection(who.loc[is_variant(who, N.POSITIVE_CONTROL), "person_id"])
    rows = [("primary", PRIMARY, pop, dx),
            ("secondary", "F1 of P: carriers of p.Arg1231Cys", common, dx),
            ("secondary", "F2 of P: carriers of any other variant", pop.difference(common), dx),
            ("secondary", "Q1 all observed carriers", ex.intersection(obs_all), dx)]
    if wgs is not None:
        if G.get("linker_ok"):
            rows.append(("secondary", "Q2 non-carriers with a compatible record", wgs.difference(G["who"]["person_id"])
                         .intersection(obs_sym), dx))
        rows.append(("secondary", "Q3 people with CADASIL recorded who carry the exposure", dx.intersection(wgs), ex))
    high = pd.Index(who.loc[who["tier"].eq("high"), "person_id"].unique())
    rows += [("secondary", "Q4 high-risk repeats, compatible record", pop.intersection(high), dx),
             ("secondary", "Q5 all other repeats, compatible record", pop.difference(high), dx)]
    s_sets = sensitivity_sets()
    rows += [("sensitivity", k, v, dx) for k, v in s_sets.items() if v is not None]
    rows += [("sensitivity", "S9 numerator from I67.850 alone", pop, G["cadasil_code"])]

    everyone = pd.Index(np.unique(np.concatenate([np.asarray(x, dtype="int64") for x in
                        [person.index, ex, dx, G["rec"]["person_id"].unique(), G["who"]["person_id"].unique()]
                        + ([wgs] if wgs is not None else [])])))
    L = N.Ledger(everyone, MASK)
    for _, name, den, num in rows:
        if name.startswith("S9"):
            L.add(name + "|num", den.intersection(num))
            continue
        L.add(name + "|den", den)
        L.add(name + "|num", den.intersection(num))
    flow = [("carriers of the exposure", ex),
            ("with an EHR visit since October 2018", ex.intersection(G["visits"].index)),
            ("with a year of observation after the first of those visits", ex.intersection(obs_all)),
            ("carriers with a compatible record at any time", ex.intersection(G["first"].index)),
            ("and a year of observation after it: the primary denominator", pop)]
    for k, s in flow:
        L.add("flow|" + k, s)
    d = person.reindex(pop)
    index_date = G["first"].reindex(pop).clip(lower=pd.Timestamp(ERA))
    d["age"] = (index_date - d["birth"]).dt.days / 365.25
    d["age"] = d["age"].where(d["age"].ge(0))
    d["years"] = (G["visits"]["last_visit"].reindex(pop) - index_date).dt.days / 365.25
    race = P.race_ethnicity(person.loc[person.index.isin(pop)].reset_index()).set_index("person_id")
    lv = race["race"].where(race["race"].isin(["White", "Black or African American", "Asian", "Not reported"]),
                            "Another or more than one")
    d["race"] = lv.reindex(pop)
    d["sex"] = d["gender"].where(d["gender"].isin(["Female", "Male"]), "Another or not reported")
    d["ethnicity"] = race["hispanic"].reindex(pop)
    d["age group"] = np.where(d["age"].lt(65), "under 65", "65 or older")
    d.loc[d["age"].isna(), "age group"] = "not known"
    levels = [(v, lev) for v in ("age group", "sex", "race", "ethnicity") for lev in sorted(d[v].dropna().unique())]
    for v, lev in levels:
        L.add(f"t1|{v}|{lev}", d.index[d[v].eq(lev)])
    L.resolve()
    G["ledger"], G["frame"] = L, d

    show("6", "Who is in the denominator", pd.DataFrame(
        [{"step": k, "people": L.text("flow|" + k)} for k, _ in flow]), ["people"],
        note="The fourth row is not nested in the third: it starts again from all carriers. 'withheld' means another "
             "printed number would let this one, or a group of 20 or fewer, be worked out.")
    out = []
    for role, name, den, _ in rows:
        key = PRIMARY if name.startswith("S9") else name
        out.append({"role": role, "analysis": name, **L.proportion(name + "|num", key + "|den")})
    if wgs is None:
        out.append({"role": "secondary", "analysis": "Q2, Q3 (need the sequenced denominator)", "numerator": "not run",
                    "denominator": "not run", "percent": "", "ci95": "", "result": "no sequencing flag was found"})
    elif not G.get("linker_ok"):
        out.append({"role": "secondary", "analysis": "Q2 non-carriers with a compatible record",
                    "numerator": "not run", "denominator": "not run", "percent": "", "ci95": "",
                    "result": "linker-only carrier exclusion could not be verified"})
    if s_sets["S7 adding cysteine changes between repeats"] is None:
        out.append({"role": "sensitivity", "analysis": "S7 adding cysteine changes between repeats",
                    "numerator": "not run", "denominator": "not run", "percent": "", "ci95": "",
                    "result": "linker-only carrier linkage incomplete"})
    est = pd.DataFrame(out)
    show("7", "Share with CADASIL recorded", est, ["numerator", "denominator"],
         note="Primary: P, one test, no multiplicity adjustment. All other rows are descriptive and unadjusted. P pools "
              "variants as participants carry them, so read it with F1 and F2. Recorded is not diagnosed, and an absent "
              "record is not a missed diagnosis or absent disease. A bound "
              "is computed as if the hidden numerator were 20, so it cannot reveal the number. Q3 is read the other "
              "way round: the share of recorded diagnoses backed by a carried variant.")
    t1 = [{"characteristic": v, "level": lev, "people": L.text(f"t1|{v}|{lev}")} for v, lev in levels]
    show("8", "The primary denominator", pd.DataFrame(t1), ["people"],
         note=f"Age at the later of the first compatible record and October 2018: {C.pctl(d['age'])}. Years of "
              f"observation after it: {C.pctl(d['years'])} (p25 / p50 / p75). Race and ethnicity are self-reported "
              "social categories, not ancestry.")
    upper = N.cp(max(L.n(PRIMARY + "|num"), MASK), len(pop))[1]
    if not est.iloc[0]["ci95"]:
        DECISION.update(value="COMPLETE: primary not reportable", why="see the primary row of table 7",
                        reading="none")
    elif upper < CLAIM:
        DECISION.update(value="COMPLETE: claim supported",
                        why="fewer than half of observed carriers with a compatible record have CADASIL recorded")
    else:
        DECISION.update(value="COMPLETE: claim not supported", why="the upper limit of the primary row reaches one half")
    if est.iloc[0]["ci95"]:
        DECISION["reading"] = (
            "below a third: fewer than even the low estimate of features due to the variant"
            if upper < ATTRIBUTABLE_LOW else "a third or more cannot be excluded: could fit full recording of the disease "
            "that is due to the variant")
    G["sentence"] = sentence(est.iloc[0], len(common) > len(pop) / 2 if L.visible(rows[1][1] + "|den") else None)
    d["not p.Arg1231Cys"] = (~d.index.isin(common)).astype(float)
    model(L, d, pop.intersection(dx))
    G["est"] = est
    G["released"] = {k: L.text(k) for k in L.order if L.visible(k)}
    internal("estimates", pd.DataFrame([{"analysis": n_, "numerator": len(a.intersection(b)), "denominator": len(a),
             **dict(zip(("low", "high"), N.cp(len(a.intersection(b)), len(a)) if len(a) else (np.nan, np.nan)))}
             for _, n_, a, b in rows]))
    internal("counts", pd.DataFrame([{"set": k, "people": L.n(k), "released as": L.text(k)} for k in L.order]))


def internal(name, df):
    """Complete numbers, for the investigator inside the Workbench only."""
    f = G["run"] / "internal_unmasked" / f"{name}_INTERNAL.csv"
    f.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(f, index=False)


def sentence(r, dominated):
    """The draft results sentence, built from the masked row and nothing else."""
    if not r["ci95"]:
        return "The primary proportion cannot be reported under the disclosure rules."
    if r["result"] == "exact":
        got = f"{r['numerator']} ({r['percent']}%; 95% CI {r['ci95']}) had"
    elif r["ci95"].startswith("below"):
        got = f"20 or fewer (upper 95% limit at most {r['ci95'].split()[-1]}) had"
    else:
        got = f"all but 20 or fewer (lower 95% limit at least {r['ci95'].split()[-1]}) had"
    tail = "" if dominated is None else " p.Arg1231Cys accounted for more than half of them." if dominated else \
        " No more than half of them carried p.Arg1231Cys."
    return (f"Of {r['denominator']} carriers with a compatible record and at least a year of observation, {got} CADASIL "
            f"recorded by 1 January 2025.{tail}")


def model(L, d, recorded):
    """Supporting model: check the actual complete-case sample, fit internally, then review disclosure."""
    num, need = PRIMARY + "|num", 10 * 4
    sex = d["sex"].map({"Female": 1.0, "Male": 0.0})
    X = pd.DataFrame({"age, per 10 years": d["age"] / 10, "female": sex,
                      "observation, per year": d["years"],
                      "variant other than p.Arg1231Cys": d["not p.Arg1231Cys"]}).astype(float)
    y = pd.Series(X.index.isin(recorded), index=X.index).astype(float)
    ok = X.notna().all(axis=1) & np.isfinite(X).all(axis=1)
    x, n = int(y.loc[ok].sum()), int(ok.sum())
    if min(x, n - x) < need:
        show("9", "Correlates of a recorded diagnosis", pd.DataFrame([{"model": "modified Poisson", "status":
             "not fitted: complete-case event/non-event support below the prespecified floor"}]))
        return
    import statsmodels.api as sm
    Z = sm.add_constant(X.loc[ok] - X.loc[ok].mean(), has_constant="add")
    cond = float(np.linalg.cond(Z))
    if not np.isfinite(cond) or np.linalg.matrix_rank(Z) != Z.shape[1]:
        show("9", "Correlates of a recorded diagnosis", pd.DataFrame([{"model": "modified Poisson", "status":
             "not estimable: rank-deficient design"}]))
        return
    try:
        f = sm.GLM(y[ok], Z, family=sm.families.Poisson()).fit(cov_type="HC1")
        good = bool(f.converged) and np.isfinite(f.bse).all() and f.params.drop("const").abs().max() < 10
        over = float((f.fittedvalues > 1).mean())
    except Exception as exc:
        good, over = False, np.nan
        print(f"model not estimable: {type(exc).__name__}")
    if not good:
        show("9", "Correlates of a recorded diagnosis",
             pd.DataFrame([{"model": "modified Poisson", "status": "not estimable: diagnostics failed"}]))
        return
    ci = np.exp(f.conf_int())
    model_rows = pd.DataFrame([{"term": k, "prevalence ratio": float(np.exp(f.params[k])),
                                "lo95": float(ci.loc[k, 0]), "hi95": float(ci.loc[k, 1])}
                               for k in X.columns])
    internal("model", model_rows)
    # Disclosure review is distinct from statistical support. A valid fit stays
    # inside even when the release ledger hides the primary event count or a
    # binary predictor/outcome cell has insufficient disclosure support.
    small = False
    for k in ("female", "variant other than p.Arg1231Cys"):
        tab = pd.crosstab(X.loc[ok, k], y.loc[ok]).reindex(index=[0.0, 1.0], columns=[0.0, 1.0], fill_value=0)
        small = small or bool(tab.le(MASK).any().any())
    if not L.visible(num) or small:
        show("9", "Correlates of a recorded diagnosis", pd.DataFrame([{"model": "modified Poisson", "status":
             "estimated internally; withheld by disclosure review"}]))
        return
    show("9", "Correlates of a recorded diagnosis", pd.DataFrame(
         [{"term": k, "prevalence ratio": f"{np.exp(f.params[k]):.2f}", "ci95": f"{ci.loc[k, 0]:.2f}-{ci.loc[k, 1]:.2f}"}
          for k in X.columns]), note=f"Modified Poisson, HC1 errors, complete cases. Converged; condition number "
                                     f"{cond:.0f}; fitted values above 1: {'none' if over == 0 else 'some'}. "
                                     "Associations with being recorded, not causes of it.")


def figure(est, path):
    """One figure, drawn from the masked table and nothing else. Returns what it drew, for the release review."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    e = est.loc[est["ci95"].ne("")].iloc[::-1].reset_index(drop=True)
    if not len(e):
        return None
    fig, ax = plt.subplots(figsize=(8, 0.42 * len(e) + 1.3))
    for i, r in e.iterrows():
        v = [float(z) for z in re.findall(r"[0-9.]+", r["ci95"])]
        lo, hi = (0, v[0]) if r["ci95"].startswith("below") else (v[0], 100) if r["ci95"].startswith("above") else v
        exact = r["result"] == "exact"
        ax.plot([lo, hi], [i, i], color="#1f4e79", lw=2.4 if exact else 6, alpha=1 if exact else 0.35,
                solid_capstyle="butt")
        if exact:
            ax.plot(float(r["percent"]), i, "o", color="#1f4e79", ms=6)
    ax.axvline(100 * CLAIM, color="#888888", lw=1, ls="--")
    ax.set_yticks(range(len(e)), e["analysis"], fontsize=8)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share with CADASIL recorded, % (thin bar: 95% CI; wide pale bar: range allowed by masking)", fontsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return list(e[["analysis", "percent", "ci95"]].itertuples(index=False, name=None))


# ------------------------------------------------------------------------------------------------- the release
def earlier_releases():
    """Counts printed by earlier runs of this file, and whether the withdrawn cell left any output beside them."""
    base = G["run"].parent
    old = [json.loads(f.read_text()) for f in sorted(base.glob("*/internal_unmasked/released_INTERNAL.json"))]
    old = [x for x in old if x]  # a categorical STOP is not a previous numerical release
    legacy = [f for f in base.parent.glob("topic24*/**/ALL_TABLES.txt") if base not in f.parents]
    return ([], False, True) if EARLIER_NEVER_LEFT else (old, bool(legacy), bool(old))


def release():
    """Render, review everything together, and only then let anything reach release/. Any doubt keeps it empty."""
    run, hold = G["run"], G["run"] / "internal_unmasked" / "holding"
    out = run / "release"
    order = {"0": 0, "10": 1}
    if out.exists():
        print("RELEASE BLOCKED. This run already has a release directory; do not replace it.")
        return ["existing release directory"]
    cdr_before_render = C.CFG["cdr"]
    try:
        # A repeat of release() after an attestation can reuse the internal
        # analysis without a second paid execution. The holding area belongs
        # solely to this run and is regenerated, not appended to.
        if hold.exists():
            shutil.rmtree(hold)
        C.CFG["run_dir"] = str(hold)
        C.CFG["cdr"] = "C2025Q4R6"  # the public release version, not the workspace's private project name
        with contextlib.redirect_stdout(io.StringIO()):
            C.begin("V24R", "NOTCH3: is CADASIL recorded in carriers who have the disease?")
            for tid, title, df, _, note in sorted(HELD, key=lambda h: order.get(h[0], 1 + int(h[0]))):
                C.show(tid, title, df, counts=[], note=note, max_rows=200)
        plotted = figure(G["est"], hold / "tables" / "FIG1_recorded_share.png") if "est" in G else None
        text = (hold / "tables" / "ALL_TABLES.txt").read_text()
        tables = {tid: pd.read_csv(hold / "tables" / f"V24R_{tid}.csv", dtype=str, keep_default_na=False)
                  for tid, *_ in HELD}
        old, legacy, history_known = earlier_releases()
        now = G.get("released", {})
        expected = {h[0]: h[2] for h in HELD}
        bad = N.release_problems(text, tables, G.get("ledger"), {h[0]: h[3] for h in HELD}, plotted,
                                 G.get("sentence", ""), old, now, expected=expected)
        if now and not history_known:
            bad.append("earlier export history is unconfirmed; the investigator must confirm it before release")
        if legacy and now:
            bad.append("output of the withdrawn V24 cell is in this bucket and could be subtracted from this one")
    except Exception as exc:
        bad = [f"the review itself failed ({type(exc).__name__})"]
    finally:
        C.CFG["run_dir"] = str(run)
        C.CFG["cdr"] = cdr_before_render
    if bad:
        print("\nRELEASE BLOCKED. Nothing may be copied out of this run. Reasons:\n  - " + "\n  - ".join(bad))
        return bad
    try:
        out.mkdir(parents=True, exist_ok=False)
        shutil.copy(hold / "tables" / "ALL_TABLES.txt", out)
        if plotted:
            shutil.copy(hold / "tables" / "FIG1_recorded_share.png", out)
        (run / "internal_unmasked" / "released_INTERNAL.json").write_text(json.dumps(now))
    except Exception as exc:
        if out.exists():
            shutil.rmtree(out, ignore_errors=True)
        print(f"RELEASE BLOCKED. Writing the reviewed release failed ({type(exc).__name__}); copy nothing.")
        return ["release write failed"]
    print(text)
    print("Release review passed. Read the files below yourself; copying them out is your decision.")
    for f in sorted(out.iterdir()):
        print(f"  {f}")
    print("Nothing else leaves the Workbench: internal_unmasked/ holds complete numbers.")
    return []


# ------------------------------------------------------------------------------------------------------ the run
def resolve_cdr():
    """Use the exact v9 Controlled Tier dataset linked in this workspace."""
    if C.CFG.get("q_override"):  # only the offline synthetic test harness
        if not re.fullmatch(r"[^.]+\.C2025Q4R6", CDR):
            raise SystemExit("STOPPED before any query: synthetic v9 CDR not specified")
        return CDR
    C.CFG["cdr"] = ""           # do not let list_resources append an old runner's CDR
    try:
        r = W.list_resources()
        candidates = {f"{p}.{d}" for p, d in zip(r["project"], r["dataset"])
                      if pd.notna(p) and str(p) and d == "C2025Q4R6"}
    except Exception:
        raise SystemExit("STOPPED before any query: could not resolve the workspace's v9 CDR")
    if CDR:
        if CDR not in candidates:
            raise SystemExit("STOPPED before any query: supplied CDR is not the linked v9 dataset")
        return CDR
    if len(candidates) != 1:
        raise SystemExit("STOPPED before any query: one unambiguous linked v9 CDR is required")
    return next(iter(candidates))


def set_up():
    code = hashlib.sha256(b"".join(f.read_bytes() for f in sorted(HERE.rglob("*"))
                                   if f.suffix in (".py", ".tsv", ".fasta"))).hexdigest()[:12]
    C.CFG.update(project="NOTCH3-24", version=VERSION, hide_max=MASK, footnote_extra=f"code {code}", cdr=resolve_cdr())
    if not C.CFG.get("run_dir"):
        base = C.bucket_mount(BUCKET) if BUCKET else Path(OUT_DIR).expanduser() if OUT_DIR else None
        if base is None:
            raise SystemExit(f"STOPPED before any query: bucket {BUCKET or '(none)'} is not mounted. Run "
                             "`wb resource mount`, or set BUCKET = \"\" and OUT_DIR to a folder on the app disk.")
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        C.CFG.update(run_dir=str(base / "new_runs" / "topic24_recognition" / stamp), state_dir=None)
    C.STATE.update(run=None, failed=[], cell="V24R", tables=[])
    G["run"] = C.run_dir()


def main():
    set_up()
    if not C.bq_preflight():
        raise SystemExit("STOPPED before any query: BigQuery is not ready. The line above says what to do.")
    prepare()
    step = "start"
    try:
        for step, fn in [("gate 1", gate_transcript), ("gate 2", gate_linkage), ("gate 3", gate_diagnosis),
                         ("gate 4", gate_denominator)]:
            fn()
            print(f"{step}: passed")
        step = "context"
        fetch_context()
        step = "analysis"
        analyse()
    except Stop as s:
        DECISION.update(value=str(s).split(":")[0], why=str(s).split(": ", 1)[1])
    except Exception as exc:
        # The message can quote a query or a value, so only its kind goes into the file that leaves.
        for k in ("est", "sentence", "ledger"):                  # a half-made analysis is not a result
            G.pop(k, None)
        G["released"] = {}  # no numerical release if the analysis was incomplete
        HELD[:] = [h for h in HELD if h[0] in ("2", "4")]
        DECISION.update(value=f"ERROR in {step}", reading="", why=f"{type(exc).__name__}. Not a result. Nothing below was decided")
        print(f"\nFAILED in {step}: {type(exc).__name__}: {str(exc)[:400]}\nThis message stays in the notebook.")
    show("1", "Gates", pd.DataFrame(CHECKS) if CHECKS else pd.DataFrame([{"gate": "none reached"}]))
    show("0", "DECISION", pd.DataFrame([DECISION]).rename(columns={"value": "decision"}))
    if G.get("sentence"):
        show("10", "Draft results sentence", pd.DataFrame([{"text": G["sentence"]}]))
    G["blocked"] = release()
    return DECISION


if not globals().get("NO_RUN"):
    main()
