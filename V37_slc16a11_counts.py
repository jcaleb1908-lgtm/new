##### BEGIN V37 counting cell: SLC16A11 and PNPLA3 on liver disease (TOPICS.md 37; topic file 27) #####
# The only incrementally novel part of this study is the association between the SLC16A11 risk haplotype and
# documented liver disease CONDITIONAL on PNPLA3: the SLC16A11-diabetes and PNPLA3-liver associations are both
# established, one of them already in All of Us, so they are validation rather than findings.
#
# This cell counts what that conditional analysis would run on, and - new on 2026-12-25 - it reads the exposure
# itself. Topic 37 was parked because the five-SNP haplotype needs PHASE, which `cb_variant_to_person` does not
# carry, and because the ancestry adjustment needs a local-ancestry call on the same haplotype. CDR v9 ships both in
# one place: FLARE's output VCF holds the phased genotype and the ancestry of each haplotype in the same record, so
# haplotype 1 of the genotype and haplotype 1 of the ancestry are the same chromosome by construction. The files are
# tens of GB each with a tabix index beside them, and SLC16A11 is 1.2 kb of chromosome 17, so the exposure is a range
# read of a few MB: no Hail, no Dataproc, no copy. `topics/37-slc16a11-pnpla3/code/flare37.py` does the reading.
#
# It still fits nothing unless the counts clear the gate, and what it then fits is labelled exploratory, because
# topic 37 has no signed protocol (STUDY-LIFECYCLE stage 4).
import io
import re
import subprocess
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

# flare37 lives in the topic's own folder, beside the test that proves it reads the real formats.
sys.path.insert(0, str(Path(C.CFG.get("record_root") or Path(C.__file__).resolve().parent)
                       / "topics" / TM.FOLDERS["37"] / "code"))
import flare37 as F  # noqa: E402
import design37 as D37  # noqa: E402

C.begin("V37", "SLC16A11 and PNPLA3 on liver disease: counting cell")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs()
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 37, SLC16A11")
VIS = STATE["visits"]
MG = globals().get("RUN_CONTROL", {}).get("max_gib", 120)
MIN_CARRIER_CASES = 50
MIN_CASES = 1000          # documented liver-disease cases with an ancestry call, below which there is no study
MIN_EVENTS_PER_PARAM = 5  # M13: events per fitted parameter, below which nothing is fitted
# The adjusted-design precision check PROTOCOL.md s5 requires before any confirmatory reading of a fit. The bound
# is the SAME 1.35 the planning gate already uses: the protocol agreed that figure as the smallest effect worth
# calling detectable, and this applies it to the design that will actually be fitted instead of to a hypothetical
# one with ten controls per case and 10% exposure. The bound is inherited rather than chosen here, so no threshold
# was picked with a result in view.
#
# Note what the synthetic runs showed about the two numbers (2026-12-26): the adjusted figure came out BELOW the
# planning one on both fixtures (1.232 against 1.304, and 1.716 against 1.953). The planning formula is not simply
# optimistic - it answers a question about a different, hypothetical study, so its error has no known sign, and
# neither gate substitutes for the other. Both are required.
MAX_DETECTABLE_PR_ADJUSTED = 1.35
MAX_VARIANCE_INFLATION = 10.0   # conventional severe-collinearity cut; the exposure's VIF against the adjustment set
FOUND, OUT = {}, {}

# ------------------------------------------------------------------- the prespecified analysis plan
# Written down here, printed in part 2 before any count is read, and ITERATED by the fitting part. The analyses a
# study reports are fixed before its results are seen or they are not prespecified at all, and a plan that lives
# in a constant cannot be widened once the numbers are in: adding a row is a diff, not a judgement call.
#
# `family` decides the multiplicity correction. The primary question is one test at the conventional level; every
# other inferential test shares a Bonferroni correction, negative controls included - a control that is read as
# evidence when it comes out null is a hypothesis, so it is counted as one.
POPULATION = (
    "Participants in the v9 phased callset AND the FLARE local-ancestry release (the putatively admixed subset), "
    "with both SLC16A11 haplotypes called at all five SNPs, PNPLA3 rs738409 called, per-sample phase continuity on "
    "both flanks, a complete genome-wide ancestry record, age at cutoff, and at least one EHR visit. Excluding release-flagged related samples. No ancestry group is excluded: local ancestry is a covariate, not a filter.")
PLAN = (
    {"key": "primary", "outcome": "liver", "exposure": "five_snp", "subset": "all", "family": "primary",
     "label": "PRIMARY: documented liver disease per SLC16A11 risk haplotype, conditional on PNPLA3"},
    {"key": "pnpla3_non", "outcome": "liver", "exposure": "five_snp", "subset": "pnpla3 == 0",
     "family": "secondary", "label": "within PNPLA3 rs738409 non-carriers"},
    {"key": "pnpla3_car", "outcome": "liver", "exposure": "five_snp", "subset": "pnpla3 >= 1",
     "family": "secondary", "label": "within PNPLA3 rs738409 carriers"},
    {"key": "neg_hap", "outcome": "liver", "exposure": "two_snp", "subset": "all", "family": "negative_control",
     "label": "NEGATIVE CONTROL: the African two-SNP haplotype, which shares two alleles and no risk-specific one"},
    {"key": "sens_t2d", "outcome": "diabetes", "exposure": "five_snp", "subset": "all", "family": "sensitivity",
     "label": "SENSITIVITY: type 2 diabetes, the published association, as a positive control"},
    {"key": "sens_cirr", "outcome": "cirrhosis", "exposure": "five_snp", "subset": "all", "family": "sensitivity",
     "label": "SENSITIVITY: cirrhosis and its complications, the severe end of the same outcome"})
def why(exc):
    """A failure's type and a FIXED reason, never the exception's own text.

    An exception message carries whatever the library put in it: a gs:// URI, a local path, a sample identifier,
    a slice of a VCF record. None of that belongs in a file that leaves the Workbench, and a reader needs the
    category rather than the string. Anything unrecognised reports its type alone."""
    t, m = type(exc).__name__, str(exc)
    for probe, said in (("more than", "the window held more records than the cap allows"),
                        ("not in the index", "that chromosome is not in the file's index"),
                        ("FORMAT", "the file's FORMAT does not carry the fields this cell needs"),
                        ("sample columns", "the record's sample columns do not match the header"),
                        ("no principal-component", "the genome-wide file has no principal-component column"),
                        ("cannot be called from a subset", "the file does not hold all five SNPs")):
        if probe in m:
            return f"{t}: {said}"
    if isinstance(exc, (OSError, subprocess.SubprocessError)):
        return f"{t}: the file could not be read"
    return f"{t}: unexpected, type only (the message is withheld: it can carry a path or an identifier)"


ALPHA = 0.05
N_CORRECTED = sum(1 for x in PLAN if x["family"] != "primary")


def p_assets():
    """What this workspace holds, and where the local-ancestry release actually is."""
    t = G.find_assets()
    C.show("1", "What this workspace holds for each asset", t, counts=[])
    for asset in ("local_ancestry", "wgs_srwgs", "arrays", "variant_annotation"):
        FOUND[asset] = t.loc[t["asset"].eq(asset), "where"].tolist()
    # A release keeps nothing near the top of its bucket: in CDR v9 the local-ancestry files sit six rungs down,
    # under wgs/short_read/snpindel/aux/, and the asset folder nests the release version again. Four probe runs
    # read "not here" on 2026-12-24 by stopping one rung short, so this looks at exact paths and proves the answer
    # by READING the release's own ancestry table, not by listing a folder name.
    uris = []
    if not C.CFG.get("wb_override"):          # the offline suites list invented buckets; asking Google is pointless
        res = W.load()["resources"]
        uris = [u for u in res.get("uri", pd.Series(dtype=str)).astype(str) if u.startswith("gs://")]
    root = C.CFG.get("la_release")
    # rsplit, not Path: PurePath collapses the "//" of a gs:// URI into "gs:/" and the path stops being readable.
    rel = {"aux": root.rstrip("/").rsplit("/", 2)[0], "lai": root, "how": "set in the runner"} if root else \
        F.find_aux(uris=uris)
    OUT["rel"] = rel
    C.show("2", "The local-ancestry release this cell will read", pd.DataFrame([{
        "found": "yes" if rel["lai"] else "no", "read_through": rel["how"],
        "folder": (str(rel["lai"]).split("/")[-3] + "/" + "/".join(str(rel["lai"]).split("/")[-2:]))
                  if rel["lai"] else ""}]), counts=[],
        note="The release is per-chromosome bgzipped VCFs with a tabix index. Indexed, so one gene is a range read "
             "of a few MB rather than a whole chromosome; the bucket is requester-pays, so every read carries the "
             "billing project. 'found: no' means no exact path held a readable ancestry_groups.tsv, which is not "
             "the same sentence as 'this release is not in this workspace'.")
    C.show("3", "The loci this study rests on", pd.DataFrame(
        [{"gene": g, "chromosome": v["chrom"], "build": v["build"], "what it needs": v["note"]}
         for g, v in G.LOCI.items() if g in ("SLC16A11", "PNPLA3")]), counts=[],
        note="SLC16A11 is a five-SNP haplotype, so dosage alone is not enough: the reconstruction needs phase, and "
             "the local-ancestry adjustment needs the ancestry of the same haplotype. Both come from the same FLARE "
             "record. Global ancestry is acceptable as a covariate, never as the haplotype's ancestry.")
C.part("1 what this CDR holds", p_assets)


def p_plan():
    """The analysis plan, printed before any count in this cell is read.

    This part computes nothing. It exists so that the population, the outcomes, the covariates and the exact list
    of analyses are on the page above the results rather than below them: a reader can check that what was fitted
    is what was declared, and nothing here can be chosen once the numbers are visible."""
    C.show("A1", "Prespecified population", pd.DataFrame([{"population": POPULATION}]), counts=[],
           note="Every criterion is applied in part 5 and counted there, so the funnel in table 9 is this "
                "definition in numbers. A participant failing any one of them is outside the study, not a missing "
                "value inside it.")
    C.show("A2", "Prespecified outcomes, with their timing and event requirement", pd.DataFrame([
        {"outcome": "broad documented liver disease", "role": "primary",
         "definition": "two or more distinct qualifying code dates at least 30 days apart, from the liver-disease or cirrhosis "
                       "concept sets, through the fixed CDR reference cutoff",
         "timing": "recorded through the fixed CDR reference cutoff; germline exposure, no landmark",
         "event_requirement": f"at least {MIN_CASES:,} cases in the analysed population, and at least "
                              f"{MIN_EVENTS_PER_PARAM} events per fitted parameter"},
        {"outcome": "cirrhosis and its complications", "role": "sensitivity",
         "definition": "the same rule, cirrhosis concept set only",
         "timing": "as above", "event_requirement": "as above"},
        {"outcome": "type 2 diabetes", "role": "sensitivity (positive control)",
         "definition": "the same rule, type 2 diabetes concept set",
         "timing": "as above", "event_requirement": "as above"}]), counts=[],
        note="One rule for every outcome, so ascertainment cannot differ between them. These are EHR-documented diagnoses, not biopsy or imaging confirmation; the primary outcome is broad liver disease, not a validated MASLD phenotype. The exposure is germline and fixed at conception, so there is no "
             "exposure-time window to define and no immortal-time bias to avoid; the only timing requirement is "
             "that the outcome is ascertained in a period the participant was observed, which the EHR-visit "
             "criterion enforces.")
    C.show("A3", "Prespecified covariates", pd.DataFrame([
        {"covariate": "age at CDR cutoff", "why": "liver disease accumulates with age"},
        {"covariate": "recorded gender (person.gender_concept_id)", "why": "prevalence and ascertainment both differ"},
        {"covariate": "PNPLA3 rs738409 dosage", "why": "the conditioning variable: the question is what the "
                                                       "haplotype adds once this is held fixed"},
        {"covariate": "local ancestry of the two SLC16A11 haplotypes", "why": "the risk haplotype is carried on one "
                                                                             "ancestral background; this is the "
                                                                             "confounder the topic exists to handle"},
        {"covariate": "genome-wide ancestry principal components", "why": "population structure beyond the locus. "
                                                                          "PCs, not the mean of the study's own "
                                                                          "chromosomes, which would contain the "
                                                                          "exposure"}]), counts=[],
        note="Compositional covariates (the local counts, and admixture proportions where PCs are unavailable) "
             "enter with one category dropped as the reference, because they sum to a constant and a model "
             "holding all of them is singular. Principal components are not compositional and all of them enter.")
    C.show("A4", "Prespecified analyses, and the multiplicity correction", pd.DataFrame([
        {"order": i + 1, "analysis": x["label"], "outcome": x["outcome"], "exposure": x["exposure"],
         "population": x["subset"], "family": x["family"],
         "alpha": ALPHA if x["family"] == "primary" else round(ALPHA / N_CORRECTED, 5)}
        for i, x in enumerate(PLAN)]), counts=[],
        note=f"The primary question is one test at alpha {ALPHA}. The other {N_CORRECTED} inferential tests share "
             f"a Bonferroni correction, alpha {ALPHA / N_CORRECTED:.5f} each - negative controls included, because "
             "a control that would be read as evidence if it came out null is a hypothesis. The fitting part "
             "iterates this table; it cannot fit an analysis that is not in it, and adding one is a change to the "
             "code rather than a decision taken after seeing a result.")
C.part("2 the prespecified analysis plan", p_plan)


def p_cases():
    """Topic-specific condition-only-ascertainment; never reuse the broad shared DX cache."""
    if not OUT.get("genes"):
        return
    DX = D37.strict_dx(C, P, MG)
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
    OUT["liver"], OUT["cirr"], OUT["dm"] = liver, cirr, dm
    rows = [{"outcome": "any documented liver disease (distinct code dates 30+ days apart)", "cases": int(len(liver))},
            {"outcome": "cirrhosis or its complications", "cases": int(len(cirr))},
            {"outcome": "type 2 diabetes (secondary, replication)", "cases": int(len(dm))},
            {"outcome": "liver disease and diabetes together", "cases": int(len(liver.intersection(dm)))}]
    C.show("4", "Cases available for the conditional analysis", pd.DataFrame(rows), counts=["cases"],
           note="These are EHR-documented cases, not biopsy-confirmed disease. The same two-codes rule is used for "
                "every outcome so that ascertainment does not differ between them.")
    C.save_state(pd.DataFrame([{"liver": len(liver), "cirrhosis": len(cirr), "dm": len(dm)}]), "v37_counts")


def p_read():
    """The exposure, read out of the release's own files: the five SLC16A11 SNPs and PNPLA3 rs738409, with the
    ancestry of each haplotype. A few MB of range reads, and the only part of this study that touches genomic data."""
    rel = OUT.get("rel") or {}
    if not rel.get("lai"):
        print("TOPIC 37: the local-ancestry release was not found, so the exposure cannot be read. Table 2 says "
              "which paths were tried; every later table in this cell is about the outcome side only.")
        return
    # Two files, each for what it actually holds. The FLARE release carries only the markers FLARE modelled - in
    # workspace 37 that was 4 sites across SLC16A11's 1.2 kb, with P443T, G340S and rs738409 absent, which left the
    # PNPLA3 column of the funnel at zero. The genotypes therefore come from the v9 phased callset in the same aux
    # folder, which is full density and phased, and FLARE is read only for the ancestry of each haplotype.
    flare, phased = {}, {}
    for gene, chrom, snps in (("SLC16A11", "chr17", F.SLC16A11), ("PNPLA3", "chr22", F.PNPLA3)):
        pv = f"{rel['aux']}/{F.PHASED.format(chrom=chrom)}"
        try:                        # per_site: five point lookups, because this callset is full density
            phased[gene] = F.read_gene(rel["lai"], chrom, snps, vcf=pv, ancestry=False, per_site=True)
        except (OSError, ValueError) as exc:
            phased[gene] = {"error": why(exc)}
        if gene == "SLC16A11":                      # ancestry is a property of the chr17 haplotype; chr22 needs none
            flare[gene] = F.read_gene(rel["lai"], chrom, snps)
    OUT["flare"], OUT["phased"] = flare, phased
    rows = []
    for gene, chrom, snps in (("SLC16A11", "chr17", F.SLC16A11), ("PNPLA3", "chr22", F.PNPLA3)):
        gp, gf = phased.get(gene) or {}, flare.get(gene) or {}
        for rs, pos, ref, alt, prot, special in snps:
            rows.append({"gene": gene, "chromosome": chrom, "rs_number": rs, "position_GRCh38": pos,
                         "reference_and_risk_allele": f"{ref}>{alt}", "protein_change": prot,
                         "tells_the_risk_haplotype_apart": "yes" if special else "no (shared with the African one)",
                         "in_the_phased_callset": gp.get("status", {}).get(
                             rs, f"not read: {gp['error']}" if gp.get("error") else "not read"),  # sanitised at source
                         "in_the_FLARE_release": gf.get("status", {}).get(
                             rs, "not read for this gene" if not gf else "not read")})
    C.show("5", "Each variant, in each file, as their own records confirm it or do not", pd.DataFrame(rows),
           counts=[],
           note="Read back from each VCF's records, not taken from the coordinates written in this repo: a position "
                "is only accepted when the record at it carries the reference and risk alleles this table names. The "
                "genotypes come from the phased callset column; the FLARE column is there to show which sites the "
                "two files share, because those sites are what the haplotype alignment in table 6b is proved on. "
                "The positions were checked against gnomAD v4.1 (2026-12-24); the protein numbering is the one the "
                "diabetes literature uses, and gnomAD's current transcript numbers these residues 24 lower.")
    a = flare["SLC16A11"]
    C.show("6", "What the release says about itself, where this cell can check it", pd.DataFrame([{
        "ancestry_codes_in_vcf_order": ", ".join(f"{i}={c}" for i, c in sorted(a["codes"].items())),
        "vcf_header_agrees_with_ancestry_groups_tsv": {True: "yes", False: "NO", None: "no ##ANCESTRY line"}[
            a["codes_agree"]],
        "samples_in_the_chr17_file": len(a["samples"])}]),
        counts=["samples_in_the_chr17_file"],
        note="The ancestry codes are read from ancestry_groups.tsv at run time and checked against the "
                        "VCF's own ##ANCESTRY line: these indices are what FLARE's AN1 and AN2 hold, and reading "
                        "them in the wrong order would relabel every ancestry silently. The sample count is the "
                        "admixed subset of v9, not the CDR's cohort, and it is the ceiling on this study.")

    # What each file actually returned, BEFORE the gate reads it. Table 6b can only report 0 shared sites when a
    # read failed, which is not the same finding as two files that phased differently, and the difference decides
    # whether topic 37 is over or merely mis-read. Workspace 37, 2026-12-25: the chr17 window read raised, p_read
    # caught it into {"error": ...}, and every SNP printed absent with the reason three tables further down, where
    # the gate had already returned. So it is printed here, where it is read.
    rows = []
    for name, gene_d in (("FLARE local ancestry", flare.get("SLC16A11") or {}),
                         ("v9 phased callset, chr17", phased.get("SLC16A11") or {}),
                         ("v9 phased callset, chr22", phased.get("PNPLA3") or {})):
        rows.append({"file": name,
                     "records_read_at_this_gene": "" if "error" in gene_d else gene_d.get("sites_in_window", ""),
                     "of_this_study_s_SNPs_found": "" if "error" in gene_d else len(gene_d.get("snps", ())),
                     "the_read_failed_with": gene_d.get("error", "")})
    C.show("6a", "What each file returned at these positions", pd.DataFrame(rows), counts=[],
           note="A blank count beside a failure means nothing was read, not that nothing is there. The phased "
                "callset is read one position at a time: its records carry a field per sample, so the window that "
                "spans SLC16A11's five SNPs is cheap in a thinned file and hundreds of megabytes in this one.")

    # ---- the one thing that makes the two files usable together ----------------------------------------------
    # FLARE's AN1/AN2 describe ITS haplotype 1 and 2. Nothing in either file promises that the phased callset
    # ordered the same person's haplotypes the same way, and if it did not, every ancestry would be attached to the
    # wrong chromosome - silently, because both files are internally consistent. So it is proved here, at the sites
    # the two files share, before any ancestry is carried across, and the study stops if it fails.
    gp = phased.get("SLC16A11") or {}
    al = {"share_as_is": float("nan"), "share_if_swapped": float("nan"), "sites": 0, "people": 0, "informative": 0}
    if gp.get("snps") and a.get("snps"):
        both = [x[0] for x in a["snps"] if x[0] in {y[0] for y in gp["snps"]}]
        who, i_f, i_p = np.intersect1d(a["samples"], gp["samples"], return_indices=True)
        if both and len(who):
            fi = [i for i, x in enumerate(a["snps"]) if x[0] in both]
            pi = [i for i, x in enumerate(gp["snps"]) if x[0] in both]
            gf_, gp_ = a["g"][np.ix_(fi)][:, :, i_f], gp["g"][np.ix_(pi)][:, :, i_p]
            # Only a HETEROZYGOUS site says anything about orientation. A homozygote reads the same whichever way
            # round the two haplotypes are written, so pooling them inflates agreement towards 1 and a file that was
            # phased independently would still score well above 0.5 (the synthetic swapped case scored 0.673 on
            # pooled genotypes, and 0.5 of that was homozygotes agreeing with themselves).
            seen = (gf_ >= 0) & (gp_ >= 0)
            het = (gf_[:, 0, :] != gf_[:, 1, :])[:, None, :] & (gp_[:, 0, :] != gp_[:, 1, :])[:, None, :]
            # Only reference-against-risk genotypes compare across files. Code 2 is "some other ALT", and two
            # files can split a multi-allelic site differently, so a 2 in each need not be the same allele.
            inf = seen & het & (gf_ <= 1) & (gp_ <= 1)
            al = {"sites": len(both), "people": int(len(who)), "informative": int(inf.sum() // 2),
                  "share_as_is": float((gf_[inf] == gp_[inf]).mean()) if inf.any() else float("nan"),
                  "share_if_swapped": float((gf_[inf] == gp_[:, ::-1][inf]).mean()) if inf.any() else float("nan")}
    OUT["align"] = al
    ok = al["informative"] > 0 and al["share_as_is"] >= 0.99
    C.show("6b", "Are the two files' haplotypes the same chromosome? Checked where they overlap", pd.DataFrame([{
        "sites_in_both_files": al["sites"], "people_in_both_files": al["people"],
        "informative_heterozygous_haplotype_pairs": al["informative"],
        "haplotypes_agree_as_they_stand": "" if al["sites"] == 0 else f"{al['share_as_is']:.4f}",
        "haplotypes_agree_if_1_and_2_are_swapped": "" if al["sites"] == 0 else f"{al['share_if_swapped']:.4f}",
        "ancestry_can_be_carried_onto_the_phased_haplotype": "yes" if ok else "NO"}]),
        counts=["people_in_both_files", "informative_heterozygous_haplotype_pairs"],
        deps={"haplotypes_agree_as_they_stand":
              ["people_in_both_files", "informative_heterozygous_haplotype_pairs"],
              "haplotypes_agree_if_1_and_2_are_swapped":
              ["people_in_both_files", "informative_heterozygous_haplotype_pairs"]},
        note="FLARE needs phased input and this callset is the obvious candidate for it, but 'obvious' is not "
             "evidence: the genotypes at the shared sites are compared haplotype by haplotype, on the people both "
             "files hold, and ONLY where both files call that person heterozygous - a homozygote reads the same "
             "whichever way round the haplotypes are written, so counting it would inflate the agreement. Near 1 "
             "means the same chromosome is haplotype 1 in both and the ancestry call belongs to "
             "the haplotype this cell builds. Near 0.5 would mean the two files phased independently, in which case "
             "a per-haplotype ancestry adjustment is not available at all and this study stops here - it would not "
             "be wrong by a little, it would be attaching ancestry at random. No table below is written unless this "
             "says yes.")
    if not ok:
        print("TOPIC 37 STOPS: " + ("no shared site is heterozygous in both files, so nothing in them carries "
                                    "phase information and the orientation cannot be checked at all. "
                                    if al["sites"] and not al["informative"] else "")
              + ("the two files share no site here, so there was nothing to align: table 6a says "
                                    "what each file returned, and whether a read failed. This is not a finding about "
                                    "phasing." if al["sites"] == 0 else
                                    "the phased callset's haplotypes do not line up with FLARE's (table 6b), so the "
                                    "ancestry of a haplotype cannot be known.")
              + " Nothing below this point is counted.")
        OUT["genes"] = {}
        return

    # ---- per-sample phase continuity, on both sides of the gene ------------------------------------------
    # Table 6b is one number over everybody: it says the two files agree ON AVERAGE, which a file that is
    # correctly phased for most people and switched for some would also say. The claim here is per person - THIS
    # participant's risk allele sits on THIS participant's ancestry - so continuity is required per sample, and on
    # BOTH flanks, because a phase switch inside the gene would leave each flank agreeing with itself.
    pv17 = f"{rel['aux']}/{F.PHASED.format(chrom='chr17')}"
    lo, hi = min(p_[1] for p_ in F.SLC16A11), max(p_[1] for p_ in F.SLC16A11)
    cont, cont_err = None, ""
    try:
        up_pos, dn_pos = F.flank_positions(rel["lai"], "chr17", lo, hi)
        up = F.phase_agreement(rel["lai"], pv17, "chr17", up_pos, a["samples"], gp["samples"])
        dn = F.phase_agreement(rel["lai"], pv17, "chr17", dn_pos, a["samples"], gp["samples"])
        cont = (up, dn)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        cont_err = why(exc)

    if cont is None:
        C.show("6d", "Per-sample phase continuity across both flanks", pd.DataFrame([{
            "status": "NOT CHECKED", "because": cont_err}]), counts=[],   # cont_err is why(exc), not str(exc)
            note="Fail closed: without continuity on both flanks this cell cannot say that a given person's risk "
                 "allele and their ancestry call describe the same chromosome, so nothing is counted.")
        print(f"TOPIC 37 STOPS: phase continuity could not be checked ({cont_err}).")
        OUT["genes"] = {}
        return
    up, dn = cont
    # Unanimous on each flank, and evidence required on each: a sample with no informative marker on one side is
    # dropped, not assumed good.
    pass_up = (up["seen"] >= 1) & (up["agree"] == up["seen"])
    pass_dn = (dn["seen"] >= 1) & (dn["agree"] == dn["seen"])
    keep_s = pass_up & pass_dn
    OUT["continuity"] = {"markers_upstream": up["markers_used"], "markers_downstream": dn["markers_used"],
                         "kept": int(keep_s.sum()), "of": int(len(keep_s))}
    C.show("6d", "Per-sample phase continuity across both flanks", pd.DataFrame([
        {"side": "upstream of SLC16A11", "markers_compared": up["markers_used"],
         "people_with_an_informative_marker": int((up["seen"] >= 1).sum()),
         "people_agreeing_at_every_one": int(pass_up.sum())},
        {"side": "downstream of SLC16A11", "markers_compared": dn["markers_used"],
         "people_with_an_informative_marker": int((dn["seen"] >= 1).sum()),
         "people_agreeing_at_every_one": int(pass_dn.sum())},
        {"side": "both sides, and these are the people analysed", "markers_compared": "",
         "people_with_an_informative_marker": "",
         "people_agreeing_at_every_one": int(keep_s.sum())}]),
        counts=["people_with_an_informative_marker", "people_agreeing_at_every_one"],
        note="A marker counts for a person only where both files call them heterozygous on the same REF and the "
             "same single ALT. Agreement on one flank and not the other is a phase switch across the gene, which "
             "is exactly the case a pooled figure hides. People without an informative marker on either side are "
             "dropped rather than assumed aligned.")
    if not keep_s.any():
        print("TOPIC 37 STOPS: no participant has phase continuity on both flanks, so no per-haplotype ancestry "
              "can be attached to anyone. Nothing below this point is counted.")
        OUT["genes"] = {}
        return

    # The analysis axis is the people both files hold AND who passed continuity: genotypes from the phased
    # callset, ancestry from FLARE.
    who, i_f, i_p = np.intersect1d(a["samples"], gp["samples"], return_indices=True)
    ok_s = np.isin(who, up["samples"][keep_s])
    who, i_f, i_p = who[ok_s], i_f[ok_s], i_p[ok_s]
    anc = a["a"][0][:, i_f]                                   # ancestry per haplotype, at the gene
    hide = (a["a"][:, :, i_f] != a["a"][0][:, i_f]).any(axis=0) | (a["a"][:, :, i_f] < 0).any(axis=0)
    anc = np.where(hide, -1, anc).astype(np.int8)             # an ancestry switch inside the gene hides that
    g17 = gp["g"][:, :, i_p]                                  # haplotype, as it did when FLARE supplied both
    OUT["genes"] = {
        "SLC16A11": {"samples": who, "codes": a["codes"], "codes_agree": a["codes_agree"],
                     "sites_in_window": gp["sites_in_window"], "snps": gp["snps"], "g": g17,
                     "a": np.repeat(anc[None, :, :], len(gp["snps"]), axis=0)},
        "PNPLA3": None}
    p22 = phased.get("PNPLA3") or {}
    if p22.get("snps"):
        _, j_who, j_p = np.intersect1d(who, p22["samples"], return_indices=True)
        keep = np.full(len(who), -1, dtype=np.int64)
        keep[j_who] = j_p
        take = np.where(keep >= 0, keep, 0)
        d = D37.pnpla3_dosage(p22["g"][0][:, take])
        bad = (d < 0) | (keep < 0)
        OUT["genes"]["PNPLA3"] = {"samples": who, "dosage": np.where(bad, -1, d).astype(np.int8),
                                  "snps": p22["snps"]}
    C.show("6c", "Where each side of the exposure was read", pd.DataFrame([
        {"what": "SLC16A11 genotypes and phase", "file": "phasing/chr17.aou.v9.phased.filtered.vcf.bgz",
         "samples": int(len(gp["samples"])), "sites_in_the_window": int(gp["sites_in_window"])},
        {"what": "PNPLA3 rs738409 genotype", "file": "phasing/chr22.aou.v9.phased.filtered.vcf.bgz",
         "samples": int(len(p22.get("samples", ()))), "sites_in_the_window": int(p22.get("sites_in_window", 0))},
        {"what": "local ancestry of each haplotype", "file": "local_ancestry_inference/v9/local/chr17.anc.vcf.gz",
         "samples": int(len(a["samples"])), "sites_in_the_window": int(a["sites_in_window"])},
        {"what": "people this study can use", "file": "the three above, joined on sample ID",
         "samples": int(len(who)), "sites_in_the_window": 0}]), counts=["samples"],
        note="The phased callset is all of v9; FLARE covers the putatively admixed subset only. The last row is the "
             "intersection, and it is the denominator of every table below: a person with no local-ancestry call "
             "cannot enter an analysis whose whole point is the ancestry of the risk haplotype.")
C.part("3 reading the loci", p_read)
C.part("4 the cases", p_cases)


def read_relatedness_manifest(aux):
    """A release flag list is mandatory, not inferred from an arbitrary file or column.

    A readable header-only manifest is valid (no samples flagged); a missing, ambiguous, malformed,
    or headerless file is not. IDs must be numeric like the release sample axis used by this cell.
    Distinguish empty from unavailable and never print IDs or paths.
    """
    try:
        files = [x for x in F.listdir(f"{aux}/relatedness")
                 if re.search(r"flag.*\.(tsv|csv|txt)$", x, re.I)]
        if len(files) != 1:
            return None
        raw = F.read_all(f"{aux}/relatedness/{files[0]}")
        first = raw.decode("utf-8-sig").splitlines()[0]
        sep = "\t" if "\t" in first else "," if "," in first else r"\s+"
        t = pd.read_csv(io.BytesIO(raw), sep=sep, dtype=str, encoding="utf-8-sig")
        cols = [c for c in t if str(c).strip().lower() in
                {"sample_id", "sample", "research_id", "person_id", "s"}]
        if len(cols) != 1:
            return None
        ids = t[cols[0]].astype("string").str.strip()
        if ids.isna().any() or not ids.str.fullmatch(r"[0-9]+").all():
            return None
        return set(ids.astype(str))
    except (OSError, ValueError, IndexError, UnicodeError, subprocess.SubprocessError):
        return None


def ancestry_complete(d):
    """Finite complete genome-wide records; admixture must be a valid composition."""
    pc = [c for c in d if c.startswith("genome_pc")]
    admix = [c for c in d if c.startswith("genome_admix")]
    if not (bool(pc) ^ bool(admix)):
        return pd.Series(False, index=d.index)
    block = d[pc or admix].apply(pd.to_numeric, errors="coerce")
    ok = pd.Series(np.isfinite(block.to_numpy(dtype=float)).all(axis=1), index=d.index)
    if admix:
        ok &= block.ge(0).all(axis=1) & block.le(1).all(axis=1)
        ok &= np.isclose(block.sum(axis=1), 1.0, atol=0.001, rtol=0)
    return ok


def analysis_mask(d):
    """Exactly the analysis denominator used by both the funnel and every model."""
    return ((d["called"] == 2) & d["local_complete"] & d["pnpla3_called"] & d["ehr"] & d["unrelated"]
            & d["local_complete"] & d["genome_complete"] & d["age_complete"]).fillna(False)


def ancestry_terms(a):
    """Drop one separately chosen reference from each varying compositional block."""
    terms, refs = [], {}
    for label, prefix in (("local", "local_"), ("genome_admix", "genome_admix")):
        varying = [c for c in a if c.startswith(prefix) and c != "local_complete" and a[c].nunique() > 1]
        if varying:
            # Prefer European local ancestry when it varies; otherwise take the most prevalent
            # varying component, with a deterministic name tie-breaker. ADMIX columns are numbered:
            # do not infer which population each number names or reuse the local reference.
            ref = "local_eur" if label == "local" and "local_eur" in varying else sorted(
                varying, key=lambda c: (-float(a[c].mean()), c))[0]
            refs[label] = ref
            terms.extend(c for c in varying if c != ref)
    terms.extend(c for c in a if c.startswith("genome_pc") and a[c].nunique() > 1)
    return terms, refs


def p_frame():
    """One row per person: the haplotypes they carry, the ancestry those haplotypes sit on, their PNPLA3 dosage and
    their outcomes. The join from the release's sample IDs to `person_id` is proved here, not assumed: the release
    calls them sample IDs and says nothing about the CDR's person table."""
    genes = OUT.get("genes")
    if not genes or not all(k in OUT for k in ("liver", "cirr", "dm")):
        return
    a, p = genes["SLC16A11"], genes["PNPLA3"]
    # classify refuses a partial haplotype rather than labelling one, so this is a stop, not a crash: a count
    # printed as `five_snp` off three of the five SNPs is worse than no count at all, because nothing downstream
    # would carry the asterisk.
    try:
        kind, anc, diag = F.classify(a)
    except ValueError as exc:
        # Named from this cell's own constants, not from the exception: rs numbers are public, but a message is
        # whatever the raising code chose to put in it and this one is printed into a file that leaves the
        # Workbench.
        have = {x[0] for x in a.get("snps", ())}
        gone = ", ".join(x[0] for x in F.SLC16A11 if x[0] not in have)
        C.show("7", "The five-SNP risk haplotype cannot be called", pd.DataFrame([{
            "status": "STOPPED", "snps_held_of_five": len(have), "snps_absent": gone,
            "because": why(exc)}]), counts=[],
            note="Table 5 says, SNP by SNP, which positions the phased callset holds and with which alleles. Topic "
                 "37 rests on the five-SNP haplotype; a subset of it is a different variant with a different "
                 "frequency in every ancestry, and calling one by the other's name is the mistake this refuses.")
        print("TOPIC 37 STOPS: the phased callset does not hold all five SLC16A11 SNPs, so the risk haplotype "
              "cannot be called and a partial pattern will not be labelled as it. Table 5 says which positions "
              "are missing and why.")
        return
    OUT["diag"] = diag
    codes = a["codes"]
    k = pd.DataFrame(kind, columns=["hap1", "hap2"])
    anc_code = pd.DataFrame(anc, columns=["anc1", "anc2"]).apply(lambda col: col.map(codes).fillna(""))

    # Haplotypes, by what they are and the ancestry they sit on. Counted over haplotypes, not people.
    hp = pd.DataFrame({"kind": pd.concat([k["hap1"], k["hap2"]], ignore_index=True),
                       "ancestry": pd.concat([anc_code["anc1"], anc_code["anc2"]], ignore_index=True)})
    t = (hp.groupby(["kind", "ancestry"]).size().rename("haplotypes").reset_index()
         .pivot(index="kind", columns="ancestry", values="haplotypes").fillna(0).astype(int).reset_index())
    C.show("7", "Every haplotype at SLC16A11, by what it carries and the ancestry it sits on", t,
           counts=[c for c in t.columns if c != "kind"],
           note="Two haplotypes per person in the admixed subset. 'five_snp' is the risk haplotype; 'two_snp' is the "
                "common haplotype that carries D127G and L187L and neither of the three SNPs specific to the risk "
                "one - in real phased data (HGDP and 1000 Genomes) that pattern is about 40 percent of African "
                "haplotypes against 25 percent five-SNP in American ones, so calling them together would invent the "
                "exposure. 'missing' is a missing or unphased genotype, or an ancestry that changes inside the "
                "1.2 kb of the gene; those haplotypes are left out rather than counted as "
                "reference.")

    ids = pd.Series(a["samples"], dtype=str)
    person = pd.to_numeric(ids, errors="coerce")
    cdr_ids = pd.Index(STATE["persons"]["person_id"].astype("int64"))
    joined = person.notna() & person.fillna(-1).astype("int64").isin(cdr_ids)
    # Both genes now sit on one sample axis, built in part 3 by intersecting the three files on sample ID, so this
    # is a check that the construction held rather than a check on the files' column order.
    same_people = bool(p is not None and len(p["samples"]) == len(ids)
                       and (pd.Series(p["samples"], dtype=str) == ids).all())
    C.show("8", "Do the release's sample IDs reach the CDR's person table?", pd.DataFrame([{
        "sample_ids_in_the_file": len(ids), "numeric_and_present_in_the_person_table": int(joined.sum()),
        "share": round(float(joined.mean()), 3),
        "chr17_and_chr22_are_on_one_sample_axis": "yes" if same_people else "NO"}]),
        counts=["sample_ids_in_the_file", "numeric_and_present_in_the_person_table"],
        note="A sample ID that is not a person_id of this CDR cannot be given an outcome, so this share is the "
             "study's real ceiling. The sample count here is the intersection from table 6c, not the whole phased "
             "callset. The two chromosomes are matched on sample ID in part 3, never on column position, because a "
             "position match would hand people someone else's genotype with nothing in the output to show it.")
    if not joined.any():
        print("TOPIC 37: no sample ID in the release matches a person_id in this CDR. That is a failed join, not "
              "zero coverage: read table 8 before anything else.")
        return
    if not same_people:
        print("NOTE: PNPLA3 is not on the same sample axis as SLC16A11, so nothing is conditioned on it; table 8 "
              "says so and the conditional tables below will be empty.")

    hap = pd.DataFrame({"person_id": person.where(joined).astype("Int64"),
                        "five_snp": (k == "five_snp").sum(axis=1).astype("Int8"),
                        "two_snp": (k == "two_snp").sum(axis=1).astype("Int8"),
                        "called": (k != "missing").sum(axis=1).astype("Int8")})
    # The ancestry of the chromosome that carries the risk allele - the claim this study is about - and, for
    # everyone, how many of their two SLC16A11 haplotypes are of each ancestry.
    for code in sorted(set(codes.values())):
        hap[f"local_{code}"] = ((anc_code.to_numpy() == code) & (k.to_numpy() != "missing")).sum(axis=1).astype("int8")
    hap["local_complete"] = hap.filter(regex=r"^local_").sum(axis=1).eq(2)
    risk = np.where(k["hap1"].eq("five_snp"), anc_code["anc1"],
                    np.where(k["hap2"].eq("five_snp"), anc_code["anc2"], ""))
    hap["risk_haplotype_ancestry"] = risk
    # PNPLA3 dosage, matched to the SLC16A11 columns BY SAMPLE ID, never by column position: table 8 reports
    # whether the two files agree on order, and if they ever did not, matching by position would hand people
    # someone else's genotype with nothing in the output to show it.
    if p is not None and same_people:
        dose = pd.Series(p["dosage"])                      # built on this same axis in part 3; -1 means not called
        hap["pnpla3"] = dose.where(dose >= 0).astype("Int8").values
        hap["pnpla3_called"] = (dose >= 0).to_numpy(dtype=bool)
    else:
        hap["pnpla3"] = pd.array([pd.NA] * len(ids), dtype="Int8")
        hap["pnpla3_called"] = False
        print("NOTE: rs738409 was not read from the phased chr22 callset with the alleles table 5 names, so "
              "nothing can be conditioned on it. This is the gap that the FLARE release alone left: its thinned "
              "marker set does not carry rs738409 at all.")

    d = hap.loc[joined].copy()
    d["sample_id"] = ids[joined].values            # the release's own ID, for the relatedness list below
    d["person_id"] = d["person_id"].astype("int64")
    per = STATE["persons"].drop_duplicates("person_id").set_index("person_id")
    d["recorded_gender"] = per["gender"].reindex(d["person_id"]).fillna("Not reported").values
    for label, vec in D37.gender_terms(d["recorded_gender"]).items():
        d[label] = vec
    d["age"] = P.age_at(per["birth_datetime"].reindex(d["person_id"]).values,
                        np.repeat(np.datetime64(P.CDR_CUTOFF), len(d)), d.index)
    v = VIS.drop_duplicates("person_id").set_index("person_id")
    d["n_visits"] = pd.to_numeric(pd.Series(v["n_visits"].reindex(d["person_id"]).values),
                                  errors="coerce").fillna(0).values
    d["ehr"] = d["n_visits"] >= 1
    for name, idx in (("liver", OUT["liver"]), ("cirrhosis", OUT["cirr"]), ("diabetes", OUT["dm"])):
        d[name] = d["person_id"].isin(idx).astype(int)
    # A GENOME-WIDE ancestry covariate, beside the local call and never instead of it. Not the mean of this
    # study's own two chromosomes, which is what this cell used to adjust on: that weights chr22 like chr17 and
    # puts part of the exposure into the covariate, since SLC16A11 is on chr17.
    OUT["genome_ancestry_read"] = False
    try:
        gl, gl_src = F.genome_ancestry(OUT["rel"]["aux"])
        gl.index = gl.index.astype(str)
        gl.columns = [str(c).strip().lower().replace(" ", "").replace("_", "") for c in gl]
        gl.columns = [c.replace("pca", "pc", 1) if c.startswith("pca") else c for c in gl]
        if not gl.index.is_unique or not gl.columns.is_unique or not len(gl.columns):
            raise ValueError("invalid genome-wide ancestry schema")
        if not (all(re.fullmatch(r"pc[0-9]+", c) for c in gl)
                or all(re.fullmatch(r"admix[0-9]+", c) for c in gl)):
            raise ValueError("invalid genome-wide ancestry covariate columns")
        for col in gl.columns:
            d[f"genome_{col}"] = pd.to_numeric(pd.Series(gl[col].reindex(ids[joined].values).values),
                                               errors="coerce").values
        OUT["genome_ancestry_read"] = True
        OUT["genome_ancestry_source"] = ("principal components" if all(c.startswith("pc") for c in gl)
                                         else "admixture proportions")
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        OUT["genome_ancestry_source"] = "not read"
        print(f"NOTE: genome-wide ancestry could not be validated ({why(exc)}); no model will be fitted.")
    d["genome_complete"] = ancestry_complete(d)
    d["age_complete"] = pd.Series(np.isfinite(pd.to_numeric(d["age"], errors="coerce").astype(float)),
                                    index=d.index)
    # A genuine release flag list is an eligibility condition, not an optional filter.
    rel_ids = read_relatedness_manifest(OUT["rel"]["aux"])
    # A nonempty list wholly foreign to the dense release is not valid relatedness evidence.
    release_ids = set(map(str, OUT.get("phased", {}).get("SLC16A11", {}).get("samples", ())))
    if rel_ids and not (rel_ids & release_ids):
        rel_ids = None
    OUT["relatedness_read"] = rel_ids is not None
    d["unrelated"] = False if rel_ids is None else ~d["sample_id"].astype(str).isin(rel_ids)
    C.show("9a", "Selection and relatedness QC", pd.DataFrame([
        {"check": "related samples flagged by the release",
         "result": "no validated list, so the analysis stops" if rel_ids is None else
                   "flagged samples dropped from every analysis",
         "people_removed": 0 if rel_ids is None else int((~d["unrelated"]).sum())},
        {"check": "participants in the phased callset but not in FLARE",
         "result": "outside the population by definition: FLARE covers the admixed subset only",
         "people_removed": ""},
        {"check": "phase continuity on both flanks",
         # Categorical, like every other `result` here: the counts are in `people_removed`, which is declared.
         "result": ("kept only where continuity held on both sides"
                    if OUT.get("continuity", {}).get("kept") else "nobody had continuity on both sides"),
         "people_removed": max(0, OUT.get("continuity", {}).get("of", 0)
                               - OUT.get("continuity", {}).get("kept", 0))}]),
        counts=["people_removed"],
        note="A missing or invalid release list fails closed: no participant is eligible and no model is fitted.")

    # ---- missingness, on the population's own criteria ---------------------------------------------------
    crit = [("both SLC16A11 haplotypes called at all five SNPs", d["called"] == 2),
            ("PNPLA3 rs738409 called", d["pnpla3_called"].astype(bool)),
            ("two valid local ancestry calls", d["local_complete"]),
            ("at least one EHR visit", d["ehr"]),
            ("complete genome-wide ancestry record", d["genome_complete"]),
            ("age at the CDR cutoff available", d["age_complete"]),
            ("unrelated", d["unrelated"])]
    C.show("9b", "Missingness against each criterion of the prespecified population", pd.DataFrame([
        {"criterion": name, "people_meeting_it": int(m.sum()),
         "people_not_meeting_it": int((~m).sum()),
         "pct_missing": round(100 * float((~m).mean()), 2) if len(d) else np.nan} for name, m in crit]),
        counts=["people_meeting_it", "people_not_meeting_it"],
        deps={"pct_missing": ["people_meeting_it", "people_not_meeting_it"]},
        note="Each row is counted against the whole joined frame, so the rows are not a funnel and do not multiply. "
             "A criterion missing for most of the frame is a selection problem rather than a nuisance: the "
             "analysed population is whoever meets all of them, and table 9 is that intersection.")

    C.save_state(d, "v37_frame")
    OUT["d"] = d
    keep = analysis_mask(d)
    cov = pd.DataFrame([{
        "people_joined_to_the_CDR": len(d),
        "with_both_SLC16A11_haplotypes_called": int((d["called"] == 2).sum()),
        "and_two_valid_local_ancestry_calls": int(((d["called"] == 2) & d["local_complete"]).sum()),
        "and_PNPLA3_called": int(((d["called"] == 2) & d["local_complete"] & d["pnpla3_called"]).sum()),
        "and_an_EHR_visit": int(((d["called"] == 2) & d["local_complete"] & d["pnpla3_called"] & d["ehr"]).sum()),
        "and_complete_genome_ancestry": int(((d["called"] == 2) & d["local_complete"] & d["pnpla3_called"] & d["ehr"] & d["genome_complete"]).sum()),
        "and_age_available": int(((d["called"] == 2) & d["local_complete"] & d["pnpla3_called"] & d["ehr"] & d["genome_complete"] & d["age_complete"]).sum()),
        "and_unrelated": int(keep.sum()),
        "of_those_with_liver_disease": int(d.loc[keep, "liver"].sum())}])
    C.show("9", "From the release's samples to the people this study can analyse", cov, counts=list(cov.columns),
           note="Each column is a subset of the one before it. The last is the case count the conditional analysis "
                "actually has, and it is what the abandon conditions are read against.")
C.part("5 the people", p_frame)


def p_conditional():
    """The conditional comparison itself, as counts: liver disease by risk-haplotype dosage WITHIN strata of PNPLA3.
    Counts first, because a fitted number below the gate is noise with a confidence interval around it."""
    d = OUT.get("d")
    if d is None or d.empty:
        return
    a = d.loc[analysis_mask(d)].copy()
    OUT["a"] = a
    if a.empty:
        return
    rows = []
    for pn in (0, 1, 2):
        for hd in (0, 1, 2):
            g = a.loc[a["pnpla3"].eq(pn) & a["five_snp"].eq(hd)]
            rows.append({"pnpla3_rs738409_G_dosage": pn, "slc16a11_risk_haplotypes": hd, "persons": len(g),
                         "liver_disease": int(g["liver"].sum()), "cirrhosis": int(g["cirrhosis"].sum()),
                         "diabetes": int(g["diabetes"].sum()),
                         "liver_pct": round(100 * g["liver"].mean(), 2) if len(g) else np.nan})
    t = pd.DataFrame(rows)
    C.show("10", "Liver disease by risk-haplotype dosage, within each PNPLA3 genotype", t,
           counts=["persons", "liver_disease", "cirrhosis", "diabetes"],
           deps={"liver_pct": ["persons", "liver_disease"]},
           note="This table is the study: the question is whether the risk haplotype adds anything to liver disease "
                "once PNPLA3 is held fixed, so the comparison lives inside a row block, never across one. Percentages "
                "are blanked wherever a count behind them is hidden.")
    neg = (a.groupby("two_snp")
           .agg(persons=("liver", "size"), liver_disease=("liver", "sum")).reset_index()
           .rename(columns={"two_snp": "african_two_snp_haplotypes"}))
    neg["liver_pct"] = (100 * neg["liver_disease"] / neg["persons"]).round(2)
    C.show("11", "The same, for the haplotype that shares two alleles and none of the risk-specific ones",
           neg, counts=["persons", "liver_disease"], deps={"liver_pct": ["persons", "liver_disease"]},
           note="A negative control for the haplotype call itself. If liver disease tracks this haplotype as "
                "strongly as the risk one, what the exposure is picking up is ancestry or the two shared alleles, "
                "not SLC16A11.")
    car = a.loc[a["five_snp"].ge(1) & a["risk_haplotype_ancestry"].ne("")]
    if len(car):
        rh = (car.groupby("risk_haplotype_ancestry")
              .agg(carriers=("liver", "size"), liver_disease=("liver", "sum")).reset_index())
        rh["liver_pct"] = (100 * rh["liver_disease"] / rh["carriers"]).round(2)
        C.show("12", "Carriers by the ancestry of the chromosome that carries the risk haplotype", rh,
               counts=["carriers", "liver_disease"], deps={"liver_pct": ["carriers", "liver_disease"]},
               note="Exploratory, and the reason this topic needed local ancestry rather than global: the ancestry "
                    "here is of the same chromosome as the risk allele, read from the same FLARE record, so it "
                    "cannot be out of phase with it. Carriers of two risk haplotypes are counted under the first.")

    # What the ADJUSTED design can reach, from the design that will actually be fitted. Printed here, above the
    # gates in table 15 that read it, for the same reason table 6a sits above its gate: a reader has to be able to
    # see the number that decided a STOP. Nothing here is a fitted effect - the variance uses the outcome's
    # marginal rate under the null, so it cannot move with the association being estimated.
    a = OUT.get("a")
    prec = {"detectable_pr": float("nan"), "variance_inflation": float("nan"), "full_rank": False,
            "rank": 0, "terms": 0}
    # Computed once, here, and read by the gates in part 7, so the table and the gate cannot disagree about it.
    n_cases = int(a["liver"].sum()) if a is not None and not a.empty else 0
    OUT["mde_planning"] = G.mde_odds_ratio(n_cases * 11, 1 / 11, 0.10) if n_cases >= 10 else float("nan")
    if a is not None and not a.empty:
        anc_p, _ = ancestry_terms(a)
        nn_p = [c for c in ["age", "pnpla3"] + anc_p + D37.gender_design_terms(a) if a[c].nunique() > 1]
        dsn, _ = C.design(a, ["five_snp"], numeric=nn_p, outcome=a["liver"])
        prec = G.adjusted_design_precision(dsn, "five_snp", float(a["liver"].mean()))
    OUT["precision"] = prec
    C.show("12a", "What the adjusted design can detect, and what the adjustment costs", pd.DataFrame([{
        "terms_in_the_model": prec.get("terms", 0),
        "design_is_full_rank": "yes" if prec.get("full_rank") else "NO",
        "detectable_PR_adjusted": prec.get("detectable_pr", float("nan")),
        "detectable_PR_planning_only": OUT.get("mde_planning", float("nan")),
        "variance_inflation_from_adjustment": prec.get("variance_inflation", float("nan")),
        "exposed_participants": int(a["five_snp"].ge(1).sum()) if a is not None and not a.empty else 0}]),
        counts=["exposed_participants"],
        note="`detectable_PR_adjusted` is the smallest prevalence ratio this design could find at 80% power and "
             "nominal 95%, computed from the real design matrix with the outcome's marginal rate - not from the "
             "estimated association, which is why it can gate a fit without being moved by one. "
             "`detectable_PR_planning_only` is the older approximation. It is shown only for comparison, and it is "
             "NOT a bound in either direction: it ignores the covariates this question exists to adjust for, which "
             "flatters it, but it also fixes N at eleven times the case count and exposure at 10%, which on a cohort "
             "with commoner exposure understates what the study can do. Either error can dominate, so the planning "
             "figure can sit on either side of the honest one and no reading of it is safe. That is the reason this "
             "row exists, rather than merely that the old number was optimistic. "
             "`variance_inflation_from_adjustment` is the exposure's "
             "VIF against the adjustment set: a risk haplotype whose frequency tracks local ancestry is partly "
             f"explained by the ancestry terms, and above {MAX_VARIANCE_INFLATION:g} the two cannot be separated in "
             "this population. Both are prespecified gates in table 15 and neither may be relaxed after it is read.")
C.part("6 the conditional counts", p_conditional)


def prefit_gates():
    """Evaluate every prerequisite from actual eligible people BEFORE calling any model."""
    a = OUT.get("a")
    counted = a is not None and not a.empty
    cases = int(a["liver"].sum()) if counted else 0
    carriers = int(a.loc[a["five_snp"].ge(1), "liver"].sum()) if counted else 0
    # Part 6 computed and printed both of these in table 12a; read them rather than repeat the formulae. The
    # fallback keeps this function callable on its own, which the tests rely on.
    prec = OUT.get("precision") or {}
    mde = OUT.get("mde_planning")
    if mde is None:
        mde = G.mde_odds_ratio(cases * 11, 1 / 11, 0.10) if cases >= 10 else np.nan
    phased = OUT.get("phased") or {}
    snps_p = phased.get("SLC16A11") or {}
    snps_22 = phased.get("PNPLA3") or {}
    al = OUT.get("align") or {}
    cont = OUT.get("continuity") or {}
    n_five = len({x[0] for x in snps_p.get("snps", ())} & {y[0] for y in F.SLC16A11})
    anc, _ = ancestry_terms(a) if counted else ([], {})
    if counted:
        numeric = [c for c in ["age", "pnpla3"] + anc + D37.gender_design_terms(a) if a[c].nunique() > 1]
        enough_params = P.feasibility_gate(a, "liver", "five_snp",
                                           n_params=len(numeric) + 2) == "ok"
    else:
        enough_params = False
    return [
        ("investigator reviewed current draft for conditional exploratory fit",
         D37.reviewer_approved(globals().get("RUN_CONTROL", {})),
         "explicit version and review required; no numeric release approval"),
        ("local-ancestry release readable", bool((OUT.get("rel") or {}).get("lai")), "release found"),
        ("short-read WGS or variant data available", bool(FOUND.get("wgs_srwgs") or FOUND.get("arrays")),
         "asset listed"),
        ("all five SLC16A11 SNPs in the phased callset", n_five == len(F.SLC16A11), "exact sites required"),
        ("PNPLA3 rs738409 in the phased callset",
         bool({x[0] for x in snps_22.get("snps", ())} & {"rs738409"}), "exact site required"),
        ("haplotype orientation agrees (table 6b)", bool(al.get("informative")) and al.get("share_as_is", 0) >= 0.99,
         "informative marker agreement required"),
        ("per-sample phase continuity on both flanks (table 6d)", bool(cont.get("kept")),
         "per-person continuity required"),
        ("genome-wide ancestry linked", bool(OUT.get("genome_ancestry_read")) and counted,
         OUT.get("genome_ancestry_source", "not read")),
        ("relatedness filter applied", bool(OUT.get("relatedness_read")), "validated flag list required"),
        (f"at least {MIN_CASES:,} cases with an ancestry call", counted and cases >= MIN_CASES,
         "actual complete and unrelated cohort only"),
        (f"at least {MIN_CARRIER_CASES} liver cases with the risk haplotype", counted and carriers >= MIN_CARRIER_CASES,
         "actual complete and unrelated cohort only"),
        ("smallest detectable conditional odds ratio at most 1.35", bool(np.isfinite(mde) and mde <= 1.35),
         "prespecified planning approximation"),
        ("primary exposure and events per parameter adequate", enough_params, "actual analytical cohort only"),
        (f"adjusted design detects a PR of {MAX_DETECTABLE_PR_ADJUSTED} or smaller (table 12a)",
         bool(np.isfinite(prec.get("detectable_pr", np.nan))
              and prec["detectable_pr"] <= MAX_DETECTABLE_PR_ADJUSTED),
         "real design matrix, not the planning approximation"),
        (f"exposure separable from the adjustment set, VIF at most {MAX_VARIANCE_INFLATION:g} (table 12a)",
         bool(np.isfinite(prec.get("variance_inflation", np.nan))
              and prec["variance_inflation"] <= MAX_VARIANCE_INFLATION),
         "haplotype frequency tracks local ancestry; an inseparable pair is a stop"),
    ]


def p_fit():
    """Exploratory models only after every prespecified gate passes on the actual analysis population."""
    gates = prefit_gates()
    OUT["prefit_gates"] = gates
    if not all(ok for _, ok, _ in gates) or C.STATE.get("failed"):
        C.show("13", "Prespecified analyses not fitted", pd.DataFrame([
            {"analysis": x["label"], "outcome": x["outcome"], "family": x["family"],
             "alpha": ALPHA if x["family"] == "primary" else ALPHA / N_CORRECTED,
             "status": "not fitted: prefit gate STOP"} for x in PLAN]), counts=[],
             note="No model was called. See table 15; failure or missing information is a stop, not a model result.")
        return
    a = OUT["a"]
    covs = []  # numeric, outcome-independent gender indicators are included in nn below
    rows = []
    for spec in PLAN:                       # the prespecified table, in its prespecified order
        sub = a if spec["subset"] == "all" else a.query(spec["subset"])
        out, x = spec["outcome"], spec["exposure"]
        alpha = ALPHA if spec["family"] == "primary" else ALPHA / N_CORRECTED
        # Inside a PNPLA3 stratum the dosage is constant or near it, so it cannot also be a covariate there.
        anc, refs = ancestry_terms(sub)
        nn = [c for c in ["age", "pnpla3"] + anc + D37.gender_design_terms(sub) if sub[c].nunique() > 1
              and not (spec["subset"].startswith("pnpla3") and c == "pnpla3")]
        # Prevent an absent exposure from being reported as the intercept by fit_poisson_pr.
        # The PNPLA3 carrier stratum has variable dosage (1 or 2); keep dosage there as planned.
        if spec["subset"] == "pnpla3 >= 1" and sub["pnpla3"].nunique() > 1:
            nn.append("pnpla3")
        row = {"analysis": spec["label"], "outcome": out, "family": spec["family"], "alpha": round(alpha, 5)}
        # `family` is carried through to table 15, which has to find the primary row without matching on its label.
        why = (P.feasibility_gate(sub, out, x, n_params=len(nn) + 2) if len(sub) and sub[x].nunique() > 1
               else "no exposure variation or empty population")
        if why != "ok":
            rows.append({**row, "n": len(sub), "events": int(sub[out].sum()) if len(sub) else 0,
                         "status": f"not fitted: {why}"})
            continue
        # Use the same design as the fitter; check rank before fitting rather than trusting a pseudo-inverse.
        design, _ = C.design(sub, covs + [x], numeric=nn, outcome=sub[out])
        design = design.loc[:, design.nunique() > 1]
        matrix = np.column_stack([np.ones(len(design)), design.to_numpy(dtype=float)])
        if not np.isfinite(matrix).all() or np.linalg.matrix_rank(matrix) < matrix.shape[1]:
            rows.append({**row, "status": "not fitted: rank deficient design"})
            continue
        crude, _ = P.fit_poisson_pr(sub, out, x, covs=(), numeric=())
        adj, sheet = P.fit_poisson_pr(sub, out, x, covs=covs, numeric=nn)
        p_val = adj.get("p")
        if adj.get("status") == "estimated" and (adj.get("term") != x or adj.get("n") != len(sub)
                or not all(np.isfinite(adj.get(k, np.nan)) for k in ("PR", "lo", "hi", "p"))):
            adj["status"] = "not_estimable:wrong term, denominator or nonfinite estimate"
        est_ok = adj.get("status") == "estimated"
        # Explicit complementary cells protect table 13 estimates. Keep raw diagnostics INTERNAL.
        exposed = sub[x].gt(0)
        ep = int((exposed & sub[out].eq(1)).sum())
        en = int((exposed & sub[out].eq(0)).sum())
        up = int((~exposed & sub[out].eq(1)).sum())
        un = int((~exposed & sub[out].eq(0)).sum())
        rows.append({**row, "n": adj.get("n"), "events": adj.get("events"),
                     "n_exposed": int(exposed.sum()), "exposed_events": ep, "exposed_nonevents": en,
                     "unexposed_events": up, "unexposed_nonevents": un,
                     "PR_crude": crude.get("PR") if crude.get("status") == "estimated" and est_ok else None,
                     "PR_adjusted": adj.get("PR") if est_ok else None, "lo": adj.get("lo") if est_ok else None,
                     "hi": adj.get("hi") if est_ok else None, "p": p_val if est_ok else None, "status": adj.get("status"),
                     "passes_its_alpha": ("" if p_val is None or not est_ok
                                          else "yes" if p_val < alpha else "no"),
                     "model_qc": ("divergence flag" if sheet["divergent"].any() else "no divergence flag") if len(sheet) else "",
                     "local_reference": refs.get("local", ""), "global_reference": refs.get("genome_admix", "")})
    C.show("13", "The prespecified analyses, in the order table A4 declares them", pd.DataFrame(rows),
           counts=["n", "events", "n_exposed", "exposed_events", "exposed_nonevents",
                   "unexposed_events", "unexposed_nonevents"],
           partitions=[("n", "exposed_events", "exposed_nonevents", "unexposed_events", "unexposed_nonevents"),
                       ("events", "exposed_events", "unexposed_events"),
                       ("n_exposed", "exposed_events", "exposed_nonevents")],
           deps={k: ["n", "events", "n_exposed", "exposed_events", "exposed_nonevents",
                     "unexposed_events", "unexposed_nonevents"]
                 for k in ("PR_crude", "PR_adjusted", "lo", "hi", "p", "passes_its_alpha")},
           cross=True,
           note="Modified Poisson with robust variance (M20), adjusted for recorded gender, age, PNPLA3 dosage, the local "
                "ancestry of the SLC16A11 haplotypes and genome-wide ancestry"
                ", with separate varying references for local and ADMIX compositions"
                + f". `alpha` is this row's prespecified threshold: {ALPHA} for the primary question and "
                f"{ALPHA / N_CORRECTED:.5f} for each of the {N_CORRECTED} corrected tests. Read `status` before "
                "any estimate (M12). The two PNPLA3 rows belong beside each other - the question is what the "
                "haplotype adds once PNPLA3 is fixed - and the negative control belongs beside the primary: if "
                "liver disease tracks the African two-SNP haplotype as strongly, the exposure is reading ancestry "
                "or the two shared alleles rather than SLC16A11. EXPLORATORY until a PI signs the protocol: these "
                "are numbers to decide with, not to report.")
    OUT["fitted"] = rows
C.part("7 the prespecified analyses", p_fit)


def p_abandon():
    gates = OUT.get("prefit_gates") or prefit_gates()
    fitted = OUT.get("fitted") or []
    primary = next((r for r in fitted if r.get("family") == "primary"), {})
    a = OUT.get("a")
    counted = a is not None and not a.empty
    al = OUT.get("align") or {}
    prefit_ok = all(ok for _, ok, _ in gates) and not C.STATE.get("failed")
    # Do not publish an exact or projected case count or invertible MDE in a mixed-metric gate table.
    C.show("14", "Abandon conditions for topic 37", pd.DataFrame([
        {"condition": name, "met": "ok" if ok else "ABANDON"}
        for name, ok, _ in gates]), counts=[],
        note="Only actual unrelated, complete-case participants are used. Thresholds and pass/stop are categorical; "
             "exact supporting counts are retained only in the protected analysis state.")
    gates = gates + [("no failed parts", not bool(C.STATE.get("failed")), "no failed prerequisite"),
                     ("the primary analysis was estimable", prefit_ok and primary.get("status") == "estimated",
                      "estimated" if primary.get("status") == "estimated" else "not estimated")]
    go = all(ok for _, ok, _ in gates)
    C.show("15", "Stop or go: every gate", pd.DataFrame(
        [{"gate": name, "verdict": "pass" if ok else "STOP", "detail": det}
         for name, ok, det in gates]
        + [{"gate": "OVERALL", "verdict": "GO" if go else "STOP",
            "detail": "every gate passed" if go else
                      "stopped at: " + "; ".join(n for n, ok, _ in gates if not ok)}]),
        counts=[],
        note="Unknown or missing prerequisites fail closed. A STOP means no usable primary result. No exact "
             "gate counts are given in this table; read the protected state for diagnostics.")
    OUT["go"] = go

    print("TOPIC 37:", "GO: investigator-reviewed exploratory model; final protocol and numeric release still blocked" if go else "STOP")
    print("TOPIC 37: INTERNAL REVIEW ONLY. No numeric egress authorized by this entrypoint.")
    if counted:
        # No counts and no share in this sentence: both live in table 6b, where they are declared and masked.
        # Printed text goes into ALL_TABLES.txt exactly as written and no suppression rule can reach it.
        print("PHASE ALIGNMENT: measured, not assumed. The genotypes come from the v9 phased callset and the "
              f"ancestry from FLARE, so haplotype 1 of the one has to be haplotype 1 of the other. At the "
              f"{al.get('sites', 0)} site(s) the two files share, table 6b compares them haplotype by haplotype on "
              "the markers heterozygous in both, and nothing was counted unless they agreed at 0.99 or better. "
              "Table 6d then requires that agreement per participant, on both flanks. Read both there: the "
              "figures are counts and are suppressed, so they are not repeated here. Haplotypes whose ancestry "
              "changes inside the gene are reported in table 7 and left out.")
    else:
        print(G.phase_check_note())
C.part("8 stop or go", p_abandon)
C.end()
##### END V37 #####
