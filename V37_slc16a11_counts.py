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

C.begin("V37", "SLC16A11 and PNPLA3 on liver disease: counting cell")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["liver_dx", "cirrhosis", "dm"])
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 37, SLC16A11")
DX, VIS = STATE["dx"], STATE["visits"]
MG = globals().get("RUN_CONTROL", {}).get("max_gib", 120)
MIN_CASES = 1000          # documented liver-disease cases with an ancestry call, below which there is no study
FOUND, OUT = {}, {}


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
    OUT["liver"], OUT["cirr"], OUT["dm"] = liver, cirr, dm
    rows = [{"outcome": "any documented liver disease (two codes 30+ days apart)", "cases": int(len(liver))},
            {"outcome": "cirrhosis or its complications", "cases": int(len(cirr))},
            {"outcome": "type 2 diabetes (secondary, replication)", "cases": int(len(dm))},
            {"outcome": "liver disease and diabetes together", "cases": int(len(liver.intersection(dm)))}]
    C.show("4", "Cases available for the conditional analysis", pd.DataFrame(rows), counts=["cases"],
           note="These are EHR-documented cases, not biopsy-confirmed disease. The same two-codes rule is used for "
                "every outcome so that ascertainment does not differ between them.")
    C.save_state(pd.DataFrame([{"liver": len(liver), "cirrhosis": len(cirr), "dm": len(dm)}]), "v37_counts",
                 internal=False)
C.part("2 the cases", p_cases)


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
            phased[gene] = {"error": f"{type(exc).__name__}: {exc}"}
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
                             rs, f"not read: {gp['error']}" if gp.get("error") else "not read"),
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
        "samples_in_the_chr17_file": len(a["samples"]),
        "ancestry_codes_in_vcf_order": ", ".join(f"{i}={c}" for i, c in sorted(a["codes"].items())),
        "vcf_header_agrees_with_ancestry_groups_tsv": {True: "yes", False: "NO", None: "no ##ANCESTRY line"}[
            a["codes_agree"]],
        }]),
        counts=[], note="The ancestry codes are read from ancestry_groups.tsv at run time and checked against the "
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
            inf = seen & het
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
        "ancestry_can_be_carried_onto_the_phased_haplotype": "yes" if ok else "NO"}]), counts=[],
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

    # The analysis axis is the people both files hold: genotypes from the phased callset, ancestry from FLARE.
    who, i_f, i_p = np.intersect1d(a["samples"], gp["samples"], return_indices=True)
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
        d = p22["g"][0][:, take].sum(axis=0).astype(np.int16)  # rs738409 dosage, 0-2
        bad = (p22["g"][0][:, take] < 0).any(axis=0) | (keep < 0)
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
         "samples": int(len(who)), "sites_in_the_window": 0}]), counts=[],
        note="The phased callset is all of v9; FLARE covers the putatively admixed subset only. The last row is the "
             "intersection, and it is the denominator of every table below: a person with no local-ancestry call "
             "cannot enter an analysis whose whole point is the ancestry of the risk haplotype.")
C.part("3 reading the loci", p_read)


def p_frame():
    """One row per person: the haplotypes they carry, the ancestry those haplotypes sit on, their PNPLA3 dosage and
    their outcomes. The join from the release's sample IDs to `person_id` is proved here, not assumed: the release
    calls them sample IDs and says nothing about the CDR's person table."""
    genes = OUT.get("genes")
    if not genes:
        return
    a, p = genes["SLC16A11"], genes["PNPLA3"]
    # classify refuses a partial haplotype rather than labelling one, so this is a stop, not a crash: a count
    # printed as `five_snp` off three of the five SNPs is worse than no count at all, because nothing downstream
    # would carry the asterisk.
    try:
        kind, anc, diag = F.classify(a)
    except ValueError as exc:
        C.show("7", "The five-SNP risk haplotype cannot be called", pd.DataFrame([{
            "status": "STOPPED", "because": str(exc)}]), counts=[],
            note="Table 5 says, SNP by SNP, which positions the phased callset holds and with which alleles. Topic "
                 "37 rests on the five-SNP haplotype; a subset of it is a different variant with a different "
                 "frequency in every ancestry, and calling one by the other's name is the mistake this refuses.")
        print(f"TOPIC 37 STOPS: {exc}")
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
                f"1.2 kb of the gene: {diag['missing_or_unphased']:,} and "
                f"{diag['ancestry_switch_inside_gene']:,} haplotypes respectively, left out rather than counted as "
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
        hap[f"local_{code}"] = ((anc_code == code) & (k != "missing")).sum(axis=1).astype("Int8")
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
    d["person_id"] = d["person_id"].astype("int64")
    per = STATE["persons"].drop_duplicates("person_id").set_index("person_id")
    d["sex"] = per["gender"].reindex(d["person_id"]).fillna("Not reported").values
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
    try:
        gl, gl_src = F.genome_ancestry(OUT["rel"]["aux"])
        gl.index = gl.index.astype(str)
        for col in gl.columns:
            d[f"genome_{col}"] = pd.to_numeric(pd.Series(gl[col].reindex(ids[joined].values).values),
                                               errors="coerce").values
        OUT["genome_ancestry_source"] = gl_src
        print(f"genome-wide ancestry covariate: {gl_src}")
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as exc:
        OUT["genome_ancestry_source"] = f"not read ({type(exc).__name__}: {str(exc)[:120]})"
        print(f"NOTE: the genome-wide ancestry files were not read ({type(exc).__name__}: {str(exc)[:120]}), so the "
              "models below adjust for the local call only.")
    C.save_state(d, "v37_frame")
    OUT["d"] = d
    cov = pd.DataFrame([{
        "people_joined_to_the_CDR": len(d),
        "with_both_SLC16A11_haplotypes_called": int((d["called"] == 2).sum()),
        "and_PNPLA3_called": int(((d["called"] == 2) & d["pnpla3_called"]).sum()),
        "and_an_EHR_visit": int(((d["called"] == 2) & d["pnpla3_called"] & d["ehr"]).sum()),
        "of_those_with_liver_disease": int(d.loc[(d["called"] == 2) & d["pnpla3_called"] & d["ehr"], "liver"].sum())}])
    C.show("9", "From the release's samples to the people this study can analyse", cov, counts=list(cov.columns),
           note="Each column is a subset of the one before it. The last is the case count the conditional analysis "
                "actually has, and it is what the abandon conditions are read against.")
C.part("4 the people", p_frame)


def p_conditional():
    """The conditional comparison itself, as counts: liver disease by risk-haplotype dosage WITHIN strata of PNPLA3.
    Counts first, because a fitted number below the gate is noise with a confidence interval around it."""
    d = OUT.get("d")
    if d is None or d.empty:
        return
    a = d.loc[(d["called"] == 2) & d["pnpla3_called"] & d["ehr"]].copy()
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
C.part("5 the conditional counts", p_conditional)


def p_fit():
    """One exploratory model, only if the counts clear the gate: the prevalence ratio of liver disease per risk
    haplotype, conditional on PNPLA3 and adjusted for ancestry. Exploratory because topic 37 has no signed protocol."""
    a = OUT.get("a")
    if a is None or a.empty:
        return
    covs = ["sex"]
    # Compositional covariates need a reference dropped: the local counts sum to 2 and admixture proportions to 1,
    # so with a constant in the model every term diverges and M12 condemns the whole fit. PRINCIPAL COMPONENTS are
    # not compositional - they sum to nothing - so dropping one of those would throw away a real covariate, and the
    # genome-wide columns are only treated as a set when they are admixture proportions.
    comp = [c for c in a.columns if c.startswith("local_") or c.startswith("genome_admix")]
    ref = "eur" if any(c in ("genome_admixeur", "local_eur") for c in a.columns) else \
        (a[comp].mean().idxmax().split("_", 1)[1] if comp else "")
    anc = [c for c in comp if not c.endswith(f"_{ref}")] + [c for c in a.columns if c.startswith("genome_pc")]
    numeric = [c for c in ["age", "pnpla3"] + anc if c in a.columns and a[c].notna().any() and a[c].nunique() > 1]
    OUT["ancestry_reference"] = ref
    gate = P.feasibility_gate(a, "liver", "five_snp", n_params=len(numeric) + 3)
    if gate != "ok":
        C.show("13", "The conditional model", pd.DataFrame([{"analysis": "liver disease per risk haplotype",
                                                            "status": gate}]), counts=[],
               note="Nothing was fitted: fewer than 21 exposed, or fewer than five outcomes per parameter (M13).")
        return
    rows = []
    for label, sub, x in (("all, per risk haplotype", a, "five_snp"),
                          ("PNPLA3 non-carriers only", a.loc[a["pnpla3"].eq(0)], "five_snp"),
                          ("PNPLA3 carriers only", a.loc[a["pnpla3"].ge(1)], "five_snp"),
                          ("negative control: the African two-SNP haplotype", a, "two_snp")):
        if len(sub) < 100:
            continue
        nn = [c for c in numeric if not (label.startswith("PNPLA3") and c == "pnpla3")]
        crude, _ = P.fit_poisson_pr(sub, "liver", x, covs=(), numeric=())
        adj, sheet = P.fit_poisson_pr(sub, "liver", x, covs=covs, numeric=nn)
        rows.append({"analysis": label, "n": adj.get("n"), "events": adj.get("events"),
                     "PR_crude": crude.get("PR"), "PR_adjusted": adj.get("PR"), "lo": adj.get("lo"),
                     "hi": adj.get("hi"), "p": adj.get("p"), "status": adj.get("status"),
                     "divergent_count": int(sheet["divergent"].sum()) if len(sheet) else None})
    C.show("13", "Prevalence ratio of liver disease per SLC16A11 risk haplotype (EXPLORATORY)", pd.DataFrame(rows),
           counts=["n", "events"],
           note="Modified Poisson with robust variance (M20), adjusted for sex, age, PNPLA3 dosage, the local "
                "ancestry of the SLC16A11 haplotypes and the global proportions of the two chromosomes read, each "
                f"set against {OUT.get('ancestry_reference') or 'its reference'} ancestry because the five "
                "proportions sum to a constant and a model holding all five of them is singular. "
                "EXPLORATORY: topic 37 has no PI-signed protocol, so these are numbers to decide with, not to "
                "report. Read `status` before any of them (M12), and the two PNPLA3 rows beside each other: the "
                "question is whether the haplotype adds anything once PNPLA3 is fixed.")
    OUT["fitted"] = rows
C.part("6 one exploratory model", p_fit)


def p_abandon():
    c = C.load_state("v37_counts", internal=False)
    n_liver = int(c.iloc[0]["liver"])
    a = OUT.get("a")
    counted = a is not None and not a.empty
    cases = int(a["liver"].sum()) if counted else n_liver * (G.LA_PARTICIPANTS_DOC / 535662)
    carriers = int(a.loc[a["five_snp"].ge(1), "liver"].sum()) if counted else np.nan
    mde = G.mde_odds_ratio(cases * 11, 1 / 11, 0.10) if cases >= 10 else np.nan
    snps = OUT.get("genes", {}).get("SLC16A11", {}).get("snps", [])
    t = G.abandon([
        {"condition": "no local-ancestry release readable in this workspace",
         "value": float(not (OUT.get("rel") or {}).get("lai")), "abandon_if": lambda v: v > 0},
        {"condition": "no short-read WGS or variant data in this CDR",
         "value": float(len(FOUND.get("wgs_srwgs") or []) + len(FOUND.get("arrays") or [])),
         "abandon_if": lambda v: v == 0},
        {"condition": "none of the three SNPs that tell the risk haplotype from the African one is in the file",
         "value": float(sum(1 for s in snps if s[5])) if OUT.get("genes") else None,
         "abandon_if": lambda v: v == 0},
        {"condition": f"fewer than {MIN_CASES:,} liver-disease cases with an ancestry call"
                      + ("" if counted else " (projected from the documented coverage, not counted)"),
         "value": float(round(cases)), "abandon_if": lambda v: v < MIN_CASES},
        {"condition": "fewer than 50 liver-disease cases carrying the risk haplotype", "value": carriers,
         "abandon_if": lambda v: v < 50},
        {"condition": "smallest detectable conditional odds ratio above 1.35 at a 10% haplotype frequency",
         "value": None if pd.isna(mde) else float(round(mde, 2)), "abandon_if": lambda v: v > 1.35},
    ])
    C.show("14", "Abandon conditions for topic 37, beside the numbers that decide them", t, counts=[],
           note="If the conditional hepatic association cannot be estimated informatively, what is left is two "
                "replications, one of them already published in All of Us, which is not a paper. An empty value was "
                "not counted and is not a pass. The published SLC16A11 effects on diabetes are around 1.2 to 1.3, "
                "and a conditional hepatic effect would plausibly be smaller.")
    print("TOPIC 37:", "ABANDON" if (t["met"] == "ABANDON").any() else
          "NOT DECIDED: the exposure was not read, so no condition about it was tested" if not counted else
          "survives the counting stage")
    if counted:
        al = OUT.get("align") or {}
        print("PHASE ALIGNMENT: measured, not assumed. The genotypes come from the v9 phased callset and the "
              "ancestry from FLARE, so haplotype 1 of the one has to be haplotype 1 of the other. Table 6b compares "
              f"them at the {al.get('sites', 0)} site(s) both files hold, across {al.get('people', 0):,} people: "
              f"they agree {al.get('share_as_is', float('nan')):.4f} as they stand. Nothing was counted unless that "
              "reached 0.99. Haplotypes whose ancestry changes inside the gene are reported in table 7 and left "
              "out, which is the only part of this that could still go wrong silently.")
    else:
        print(G.phase_check_note())
C.part("7 abandon conditions", p_abandon)
C.end()
##### END V37 #####
