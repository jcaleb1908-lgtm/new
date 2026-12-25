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
    genes = {}
    for gene, chrom, snps in (("SLC16A11", "chr17", F.SLC16A11), ("PNPLA3", "chr22", F.PNPLA3)):
        genes[gene] = F.read_gene(rel["lai"], chrom, snps)
    OUT["genes"] = genes
    rows = []
    for gene, chrom, snps in (("SLC16A11", "chr17", F.SLC16A11), ("PNPLA3", "chr22", F.PNPLA3)):
        got = {s[0] for s in genes[gene]["snps"]}
        for rs, pos, ref, alt, prot, special in snps:
            rows.append({"gene": gene, "chromosome": chrom, "rs_number": rs, "position_GRCh38": pos,
                         "reference_and_risk_allele": f"{ref}>{alt}", "protein_change": prot,
                         "tells_the_risk_haplotype_apart": "yes" if special else "no (shared with the African one)",
                         "in_the_file_with_these_alleles": "yes" if rs in got else "NO"})
    C.show("5", "Each variant, as the release's own records confirm it or do not", pd.DataFrame(rows), counts=[],
           note="Read back from the VCF's records, not taken from the coordinates written in this repo: a position "
                "is only accepted when the record at it carries the reference and risk alleles this table names. "
                "The positions were checked against gnomAD v4.1 (2026-12-24); the protein numbering is the one the "
                "diabetes literature uses, and gnomAD's current transcript numbers these residues 24 lower.")
    a = genes["SLC16A11"]
    C.show("6", "What the release says about itself, where this cell can check it", pd.DataFrame([{
        "samples_in_the_chr17_file": len(a["samples"]),
        "ancestry_codes_in_vcf_order": ", ".join(f"{i}={c}" for i, c in sorted(a["codes"].items())),
        "vcf_header_agrees_with_ancestry_groups_tsv": {True: "yes", False: "NO", None: "no ##ANCESTRY line"}[
            a["codes_agree"]],
        "sites_read_in_the_SLC16A11_window": a["sites_in_window"]}]),
        counts=[], note="The ancestry codes are read from ancestry_groups.tsv at run time and checked against the "
                        "VCF's own ##ANCESTRY line: these indices are what FLARE's AN1 and AN2 hold, and reading "
                        "them in the wrong order would relabel every ancestry silently. The sample count is the "
                        "admixed subset of v9, not the CDR's cohort, and it is the ceiling on this study.")
C.part("3 reading the loci", p_read)


def p_frame():
    """One row per person: the haplotypes they carry, the ancestry those haplotypes sit on, their PNPLA3 dosage and
    their outcomes. The join from the release's sample IDs to `person_id` is proved here, not assumed: the release
    calls them sample IDs and says nothing about the CDR's person table."""
    genes = OUT.get("genes")
    if not genes:
        return
    a, p = genes["SLC16A11"], genes["PNPLA3"]
    kind, anc, diag = F.classify(a)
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
    same_people = (pd.Series(p["samples"], dtype=str) == ids).all() if len(p["samples"]) == len(ids) else False
    C.show("8", "Do the release's sample IDs reach the CDR's person table?", pd.DataFrame([{
        "sample_ids_in_the_file": len(ids), "numeric_and_present_in_the_person_table": int(joined.sum()),
        "share": round(float(joined.mean()), 3),
        "chr17_and_chr22_files_hold_the_same_samples_in_the_same_order": "yes" if same_people else "NO"}]),
        counts=["sample_ids_in_the_file", "numeric_and_present_in_the_person_table"],
        note="A sample ID that is not a person_id of this CDR cannot be given an outcome, so this share is the "
             "study's real ceiling. The two chromosomes are checked against each other because the genotype at "
             "PNPLA3 is matched to the haplotype at SLC16A11 by column position.")
    if not joined.any():
        print("TOPIC 37: no sample ID in the release matches a person_id in this CDR. That is a failed join, not "
              "zero coverage: read table 8 before anything else.")
        return
    if not same_people:
        print("NOTE: the two chromosomes' files do not hold the same samples in the same order, so PNPLA3 is matched "
              "by sample ID rather than by column.")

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
    if len(p["g"]):
        pn = pd.DataFrame({"dose": (p["g"][0] == 1).sum(axis=0), "called": (p["g"][0] >= 0).all(axis=0)},
                          index=pd.Series(p["samples"], dtype=str)).reindex(ids.values)
        hap["pnpla3"] = pd.to_numeric(pd.Series(pn["dose"].values), errors="coerce").astype("Int8").values
        hap["pnpla3_called"] = pn["called"].fillna(False).to_numpy(dtype=bool)
    else:
        hap["pnpla3"] = pd.array([pd.NA] * len(ids), dtype="Int8")
        hap["pnpla3_called"] = False
        print("NOTE: rs738409 is not in the chr22 file with the alleles table 5 names, so PNPLA3 could not be read "
              "and nothing can be conditioned on it.")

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
    # Global ancestry proportions, as covariates: 3 MB per chromosome, and only the two chromosomes this study
    # reads. They are NOT a substitute for the local call - they go in the model beside it.
    try:
        gl = F.global_ancestry(OUT["rel"]["lai"], chroms=(17, 22))
        gl.index = gl.index.astype(str)
        for col in gl.columns:
            d[f"global_{col}"] = pd.to_numeric(pd.Series(gl[col].reindex(ids[joined].values).values),
                                               errors="coerce").values
    except (OSError, ValueError, KeyError) as exc:
        print(f"NOTE: the global-ancestry files were not read ({type(exc).__name__}: {str(exc)[:120]}), so the "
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
    # The five ancestry proportions sum to 1, and the five local counts to 2, so putting all of them in a model
    # that has a constant makes it singular: every term comes back diverged and M12 then condemns the whole fit.
    # One ancestry is the reference in each set - European, or the commonest when the release names no eur - and
    # the rest are read against it. (Found by running this cell on synthetic data, 2026-12-25.)
    ref = "eur" if any(c == "global_eur" or c == "local_eur" for c in a.columns) else \
        (a.filter(like="global_").mean().idxmax().split("_", 1)[1] if len(a.filter(like="global_").columns) else "")
    anc = [c for c in a.columns if (c.startswith("local_") or c.startswith("global_"))
           and not c.endswith(f"_{ref}")]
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
        print("PHASE ALIGNMENT: satisfied by construction. FLARE writes the phased genotype (GT) and the ancestry of "
              "each haplotype (AN1, AN2) in the same record, so haplotype 1 of the genotype and haplotype 1 of the "
              "ancestry are the same chromosome. Haplotypes whose ancestry changes inside the gene are reported in "
              "table 7 and left out, which is the only part of this that could go wrong silently.")
    else:
        print(G.phase_check_note())
C.part("7 abandon conditions", p_abandon)
C.end()
##### END V37 #####
