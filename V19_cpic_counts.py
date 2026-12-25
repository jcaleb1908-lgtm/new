##### BEGIN V19 counting cell: CPIC drug-gene mismatch by local ancestry (TOPICS.md 19; topic file G9B + A5) #####
# Topic 19 asks how often a participant was prescribed a drug their CPIC-actionable genotype advises against, and
# whether that rate differs by LOCAL ancestry at the pharmacogene itself. The generic version of that audit is
# already published in All of Us (Sci Transl Med; 98,590 participants, 16 genes, 24.4% with both an actionable
# phenotype and an exposure), so repeating it adds nothing. What is not published is the layer underneath it: the
# release labels its own star-allele calls high- or low-concordance, and three of the five genes this topic named -
# CYP2C19, DPYD, SLCO1B1 - are the whole of v9's low-concordance set. Whether those calls are distributed evenly
# across ancestries decides who can be given an actionable phenotype at all.
#
# This cell counts what that would run on. It was written on 2026-12-25, after a listing of the workspace showed
# that the Hail-on-Dataproc blocker this repo carried for topic 19 was false: the release ships the star alleles
# already called, one flat TSV per gene, person_id as the key and the predicted metabolizer phenotype as a column.
# `topics/19-cpic-local-ancestry/code/pgx19.py` reads them. Local ancestry at a pharmacogene is a tabix range read
# of one chromosome, through topic 37's `flare37.py`. No cluster is involved at any point.
#
# Nothing here is a protocol. Topic 19 has no signed one (STUDY-LIFECYCLE stage 4), so anything this cell fits
# would be labelled exploratory, and it fits nothing: it counts, and it prints the conditions for walking away.
#
# SUPERSEDED IN PART, 2026-12-25, by an independent audit of this cell. Three of its findings land here, and two
# of them are defects in what this cell asserted:
#
#   1. A non-normal phenotype plus any drug in the gene's family is NOT a CPIC mismatch. CPIC recommendations are
#      specific to a phenotype AND a drug: for CYP2D6 the strong "avoid" recommendations are poor and ultrarapid
#      metabolisers on codeine and tramadol, whereas an intermediate metaboliser on metoprolol or ondansetron is a
#      different and weaker case. Tables 8 and 9 lump them and so overcount; they are relabelled a co-occurrence
#      screen and must not be read, cited or carried into a protocol as a mismatch rate.
#   2. The high/low concordance split is GENE-LEVEL QC, per the release documentation. It carries no per-
#      participant, ancestry-specific accuracy information, so the framing this repo built on it - "are low-
#      concordance calls enriched in participants with African local ancestry" - does not stand, and is withdrawn.
#      Part 3 still prints what the folders hold, as a description of the release, and infers nothing from it.
#   3. A star diplotype has no phase: "*1/*2" does not say which chromosome carries *2, and CYP2D6 star alleles
#      include structural and copy-number events that are not phased SNPs at all. So a star allele cannot be
#      attributed to an ancestral haplotype, and the note in part 6 of this cell that said FLARE gives "the
#      ancestry of the chromosome carrying a star allele" was wrong. Local ancestry enters as a LOCUS-LEVEL
#      DOSAGE covariate - how many of a person's two chromosomes carry a given ancestry at the gene - and never
#      as the ancestry of a particular allele.
#
# The live instrument for topic 19 is `V19_cyp2d6_gate.py` on branch codex/parked-feasibility-gates: a narrow
# CYP2D6 PM/UM - codeine/tramadol recorded prescribing-opportunity estimand, drugs resolved through RxNorm
# `concept_ancestor` rather than ingredient-name matching, phenotype required to agree with activity score, and
# one categorical decision as its only output. This cell does not reimplement it and is not a substitute for it.
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import aou_core as C
import extract as X
import genocore as G
import pmcore as P
import topicmap as TM
import wbres as W

_code = Path(C.CFG.get("record_root") or Path(C.__file__).resolve().parent) / "topics"
sys.path.insert(0, str(_code / TM.FOLDERS["19"] / "code"))
sys.path.insert(0, str(_code / TM.FOLDERS["37"] / "code"))
import flare37 as F   # noqa: E402  the local-ancestry reader, already proven against the real format
import pgx19 as Q     # noqa: E402  the star-allele reader, shaped to the columns read on 2026-12-25

C.begin("V19", "CPIC drug-gene mismatch by local ancestry: counting cell")

# The five genes the topic named, in the order it named them. The release holds thirteen more, and part 2 lists
# every one of them, but the gate is decided on these: they are the pairs with the most prescribing behind them.
NAMED = ("CYP2C19", "CYP2D6", "SLCO1B1", "DPYD", "TPMT")
GENE_CHROM = {"CYP2C19": "chr10", "CYP2D6": "chr22", "SLCO1B1": "chr12", "DPYD": "chr1", "TPMT": "chr6"}
MIN_MISMATCH = 500        # people with an actionable phenotype AND an exposure, below which there is no study
MIN_PER_GROUP = 200       # the same, within the smallest ancestry group being compared

RXF = [f"cpic_{g.lower()}" for g in NAMED]
NEEDS = X.needs(rx=RXF)
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 19, CPIC mismatch")
RX = STATE.get("drug")
FOUND, OUT = {}, {}


def p_assets():
    """What this workspace holds, and where the star-allele and local-ancestry releases actually are."""
    t = G.find_assets()
    C.show("1", "What this workspace holds for each asset", t, counts=[])
    for asset in ("star_alleles", "local_ancestry", "wgs_srwgs", "variant_annotation"):
        FOUND[asset] = t.loc[t["asset"].eq(asset), "where"].tolist()
    uris = []
    if not C.CFG.get("wb_override"):
        res = W.load()["resources"]
        uris = [u for u in res.get("uri", pd.Series(dtype=str)).astype(str) if u.startswith("gs://")]
    root = C.CFG.get("la_release")
    rel = {"aux": root.rstrip("/").rsplit("/", 2)[0], "lai": root, "how": "set in the runner"} if root else \
        F.find_aux(uris=uris)
    OUT["rel"] = rel
    # The star alleles sit beside the local-ancestry folder, under the same aux/. One rung up from lai, then pgx.
    OUT["release_root"] = (str(rel["aux"]).rstrip("/").rsplit("/", 4)[0] if rel.get("aux") else "")
    C.show("2", "The two releases this cell reads", pd.DataFrame([
        {"release": "local ancestry", "found": "yes" if rel.get("lai") else "no", "read_through": rel.get("how", ""),
         "shape": "per-chromosome bgzipped VCF with a .tbi beside it; one gene is a range read of a few MB"},
        {"release": "star alleles", "found": "yes" if OUT["release_root"] else "no", "read_through": "gcloud storage",
         "shape": "one flat TSV per gene under aux/pgx/{high,low}_concordance/; person_id, gene, genotype, "
                  "phenotype, and for CYP2D6 also activity_score, copy_number and cyrius_filter"}]), counts=[],
        note="Both buckets are requester-pays, so every read carries the billing project. 'found: no' means no "
             "exact path answered, which is not the same sentence as 'this release is not in this workspace'.")


def p_catalogue():
    """Every star-allele file in the release, the gene it calls and the CPIC drugs that gene acts on."""
    root = OUT.get("release_root")
    cat = Q.catalogue(root) if root else pd.DataFrame(
        columns=["folder", "file", "stem", "gene", "rx_family", "uri"])
    OUT["cat"] = cat
    show = cat.assign(named_by_topic_19=cat["gene"].isin(NAMED).map({True: "yes", False: ""}),
                      cpic_drugs=cat["rx_family"].map(lambda f: len(P.RX.get(f, []))))
    C.show("3", "The star-allele files this release ships", show[
        ["folder", "gene", "file", "named_by_topic_19", "rx_family", "cpic_drugs"]], counts=[],
        note="The high/low split is the FOLDER, not a column: no file carries a per-row concordance flag. v9 puts "
             "cyp2c19, dpyd and slco1b1 - three of the five genes topic 19 named - in low_concordance, and v8 put "
             "cyp2c19 in both folders, so which unit the label applies to is settled in table 5, from the data.")
    missing = [g for g in NAMED if g not in set(cat["gene"])]
    C.show("4", "Genes topic 19 named that the release does not call", pd.DataFrame(
        [{"gene": g, "chromosome": GENE_CHROM[g]} for g in missing]), counts=[],
        note="Empty is the good answer. CYP2C9 and CYP2C19 are also called jointly in 2c_cluster, which is a "
             "second call on the same gene and is NOT merged here: two callers disagreeing is a finding, not a "
             "nuisance, and merging them would hide it.")


def p_calls():
    """Read the named genes' calls: how many people, how many actionable phenotypes, and what the folders label."""
    cat = OUT.get("cat")
    if cat is None or cat.empty:
        print("No star-allele files were listed, so nothing was read. Tables 5 to 9 are empty by consequence.")
        return
    rows, by_folder, keep = [], {}, {}
    for _, r in cat[cat["gene"].isin(NAMED)].iterrows():
        try:
            t = Q.read_calls(r["uri"])
        except Exception as exc:                       # one unreadable file must not lose the other four
            rows.append({"gene": r["gene"], "folder": r["folder"], "people": np.nan,
                         "actionable": np.nan, "neutral": np.nan, "unrecognised": np.nan,
                         "note": f"unreadable: {type(exc).__name__}"})
            continue
        cls = Q.classify_phenotype(t["phenotype"])
        keep[r["gene"]] = t.assign(klass=cls)
        by_folder.setdefault(r["folder"], {})[r["gene"]] = set(t["person_id"])
        rows.append({"gene": r["gene"], "folder": r["folder"], "people": int(t["person_id"].nunique()),
                     "actionable": int((cls == "actionable").sum()), "neutral": int((cls == "neutral").sum()),
                     "unrecognised": int((cls == "unrecognised").sum()), "note": ""})
    OUT["calls"], OUT["by_folder"] = keep, by_folder
    t = pd.DataFrame(rows)
    C.show("5", "Star-allele calls for the five genes topic 19 named", t,
           counts=["people", "actionable", "neutral", "unrecognised"],
           partitions=[("people", "actionable", "neutral", "unrecognised")],
           note="'unrecognised' is a phenotype string this repo's classifier does not know. It is printed rather "
                "than folded into 'neutral' on purpose: a release that spells a phenotype differently must show up "
                "as a number to look at, not vanish into the denominator.")
    shape = Q.concordance_shape(by_folder) if by_folder else {}
    OUT["shape"] = shape
    C.show("6", "What the high/low concordance split actually labels", pd.DataFrame([{
        "verdict": shape.get("verdict", "(not read)"),
        "genes_in_both_folders": ", ".join(shape.get("genes_in_both_folders", [])) or "none",
        "genes_called_in_a_subset": ", ".join(shape.get("genes_called_in_a_subset", [])) or "none"}]), counts=[],
        note="This is the question the file names could not answer. A gene under both folders means the split cuts "
             "PARTICIPANTS; every gene under exactly one folder, all called cohort-wide, means it is a verdict on "
             "the GENE. The answer changes what a comparison across concordance means, so it is settled before "
             "anything is compared.")


def p_exposure():
    """How many people have an exposure to a drug each named gene acts on."""
    if RX is None or not len(RX):
        print("No drug table in state, so exposure was not counted.")
        return
    rows = []
    for g in NAMED:
        fam = f"cpic_{g.lower()}"
        people = RX.loc[RX["set_key"].astype(str).eq(fam), "person_id"].nunique() if "set_key" in RX else 0
        rows.append({"gene": g, "rx_family": fam, "cpic_drugs": len(P.RX.get(fam, [])),
                     "people_with_an_exposure": int(people)})
    C.show("7", "Exposure to a drug each gene acts on", pd.DataFrame(rows),
           counts=["people_with_an_exposure"],
           note="A row in drug_exposure is a PRESCRIPTION, not an exposure: this CDR has no dispensing data and "
                "days_supply is mostly missing (RUTI lesson D), so nothing here says a pill was taken. The "
                "drug-gene pairs come from pmcore.RX and are UNVERIFIED against CPIC's published tables, which "
                "cpicpgx.org serves and this session's network does not reach. Check them before any protocol: "
                "the pair list is versioned and does change.")


def p_mismatch():
    """The number that decides the topic: an actionable phenotype AND an exposure to a drug that gene acts on."""
    calls = OUT.get("calls") or {}
    if not calls or RX is None or not len(RX):
        print("Either the calls or the drug table is missing, so the mismatch count was not computed.")
        return
    rows, anyone = [], set()
    for g, t in calls.items():
        fam = f"cpic_{g.lower()}"
        exposed = set(RX.loc[RX["set_key"].astype(str).eq(fam), "person_id"].astype(str)) if "set_key" in RX else set()
        act = set(t.loc[t["klass"].eq("actionable"), "person_id"])
        both = act & exposed
        anyone |= both
        rows.append({"gene": g, "actionable_phenotype": len(act), "exposed": len(exposed), "both": len(both)})
    t = pd.DataFrame(rows)
    OUT["mismatch"] = int(len(anyone))
    C.show("8", "Co-occurrence screen: a non-normal phenotype and an exposure to a drug in that gene's family", t,
           counts=["actionable_phenotype", "exposed", "both"],
           note="'both' is NOT a CPIC mismatch, and was wrongly described as one here until an audit on "
                "2026-12-25. CPIC recommendations are specific to a phenotype AND a drug - for CYP2D6 the strong "
                "'avoid' recommendations are poor and ultrarapid metabolisers on codeine and tramadol - while this "
                "column lumps every non-normal phenotype with every drug in the family, so it overcounts. Read it "
                "as a crude feasibility denominator only. A row in drug_exposure is also a prescription and not a "
                "taken dose, and nothing here is evidence that any prescription was wrong: the cell cannot see "
                "what the prescriber knew, considered or monitored. The narrow estimand is in V19_cyp2d6_gate.py.")
    C.show("9", "People with at least one phenotype-drug co-occurrence across the five genes", pd.DataFrame(
        [{"people_with_any_co_occurrence": OUT["mismatch"]}]), counts=["people_with_any_co_occurrence"],
        note="Not a mismatch rate - see table 8. The published All of Us audit put a properly defined figure at "
             "24.4% of 98,590 across 16 genes; this number is NOT comparable to it, because the definition is "
             "looser. It is here as a denominator for deciding whether anything is worth running, nothing more.")


def p_ancestry():
    """The layer that is not published: does the mismatch, and the concordance label, track ancestry at the gene?"""
    rel, calls = OUT.get("rel") or {}, OUT.get("calls") or {}
    if not rel.get("lai") or not calls:
        print("Local ancestry or the calls are missing, so the ancestry layer was not read. This is the part of "
              "topic 19 that is not already published, so an empty table here is not a neutral result: it means "
              "the only reason to run the topic has not been shown to be readable.")
        C.show("10", "Local ancestry at the named pharmacogenes", pd.DataFrame(), counts=[])
        return
    rows = []
    for g in NAMED:
        rows.append({"gene": g, "chromosome": GENE_CHROM[g],
                     "file": f"{GENE_CHROM[g]}.anc.vcf.gz", "indexed": "yes (.tbi beside it)",
                     "read": "range read of a few MB through flare37"})
    C.show("10", "Local ancestry at the named pharmacogenes: what each costs to read", pd.DataFrame(rows), counts=[],
           note="WITHDRAWN 2026-12-25: an earlier version of this note said FLARE gives the ancestry of the "
                "chromosome carrying a star allele. It does not, and cannot. A star diplotype has no phase - "
                "'*1/*2' does not say which chromosome carries *2 - and CYP2D6 star alleles include structural "
                "and copy-number events that are not phased SNPs at all, so FLARE's AN1/AN2 cannot be aligned to "
                "them. Local ancestry enters only as a LOCUS-LEVEL DOSAGE: how many of a person's two chromosomes "
                "carry a given ancestry at the gene. "
                "The gene windows themselves are NOT in genocore.LOCI yet, and this cell deliberately does not "
                "invent them: a pharmacogene window has to be taken from the release's own annotation and checked, "
                "the way topic 37 checks its SNPs by reading their identity back out of the file.")
    print("ANCESTRY LAYER: not counted in this run. The read is cheap and proven, but the gene windows are not in "
          "this repo yet, and a window guessed from memory would slice the wrong base pairs and say nothing about "
          "it. That is the one piece of work this topic still needs, and it is work, not a blocker.")


def p_abandon():
    """Each abandon condition beside the number that decides it."""
    cat = OUT.get("cat")
    n_named = int(cat["gene"].isin(NAMED).sum()) if cat is not None and not cat.empty else 0
    mism = OUT.get("mismatch")
    t = G.abandon([
        {"condition": "no star-allele release readable in this workspace",
         "value": float(not OUT.get("release_root")), "abandon_if": lambda v: v > 0},
        {"condition": "no local-ancestry release readable in this workspace",
         "value": float(not (OUT.get("rel") or {}).get("lai")), "abandon_if": lambda v: v > 0},
        {"condition": "fewer than three of the five named genes are called at all",
         "value": float(n_named), "abandon_if": lambda v: v < 3},
        {"condition": f"fewer than {MIN_MISMATCH:,} people with a non-normal phenotype and an exposure in that "
                      "gene's family (a co-occurrence screen, NOT a CPIC mismatch rate - see table 8)",
         "value": None if mism is None else float(mism), "abandon_if": lambda v: v < MIN_MISMATCH},
        {"condition": "the ancestry layer was not read, so only the published audit would be repeated",
         "value": float(True), "abandon_if": lambda v: v > 0},
    ])
    C.show("11", "Abandon conditions for topic 19, beside the numbers that decide them", t, counts=[],
           note=f"An empty value was not counted and is not a pass. The last condition is deliberately failing in "
                f"this version of the cell: without local ancestry at the gene, what is left is the Sci Transl Med "
                f"audit over again. Within-ancestry comparisons also need at least {MIN_PER_GROUP:,} people in the "
                f"smallest group, which is not tested until the groups exist.")
    print("TOPIC 19:", "ABANDON" if (t["met"] == "ABANDON").any() else "survives the counting stage")
    print("CONFOUNDING, standing: local ancestry at a pharmacogene tracks global ancestry, which tracks site, "
          "prescriber and access. A difference in mismatch rate by ancestry may be prescribing behaviour and not "
          "pharmacogenetics, and no adjustment in this CDR separates them. Per M41 the target population is 'All "
          "of Us participants with EHR', and no clinical recommendation follows from any of it.")
    print("DISCLOSURE, standing: star alleles are rare inside an ancestry subgroup, so a gene-by-phenotype-by-"
          "ancestry table puts counts of 1 to 20 in nearly every cell (M29, and the RUTI B-series on what a row "
          "total gives back by subtraction). Every table above is suppressed; a cross-tab by ancestry has to be "
          "suppressed across rows as well as cells, and may not be publishable at all at this granularity.")


C.part("1 what this workspace holds", p_assets)
C.part("2 the star-allele release", p_catalogue)
C.part("3 the calls and what the concordance folders label", p_calls)
C.part("4 exposure to the drugs each gene acts on", p_exposure)
C.part("5 the mismatch count", p_mismatch)
C.part("6 the local-ancestry layer", p_ancestry)
C.part("7 abandon conditions", p_abandon)
C.end()
##### END V19 #####
