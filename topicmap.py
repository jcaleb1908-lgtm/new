"""topicmap.py - which cell belongs to which topic, and what each topic needs beyond the CDR's clinical tables.

One source of truth for three readers: the runner (which cell to execute), `P00C_capability.py` (what a workspace
can run) and `P00G_parked_gate.py` (whether a parked topic's own workspace has what it was waiting for). These
used to be three lists in three files, which is how a topic ends up runnable in one table and blocked in another.

This is historical resource/cell metadata, with current no-run holds in ON_HOLD. See the dated run queue and
portfolio archive for scientific dispositions. Loaded assets do not authorize a run.
"""

# The cell that IS each topic. The key is what goes in TOPIC.
TOPIC_CELLS = {
    "01": "V01_cholecystectomy",        "02": "V02_postop_opioid_counts",
    "03": "V03_fnd_counts",             "05": "V05_ms_cardiometabolic",
    "09": "V09_fib4_gap",               "10": "V10_zoster_phn",
    "11": "V11_derm_neuropathy",
    "17": "V17_prodromal_counts",       "21": "V21_glp1_vs_sglt2",
    "23": "V23_penetrance_counts",      "25": "V25_ibd_delay",
    "26": "V26_sglt2_vs_dpp4",          "27": "V27_discrimination",
    "19": "V19_cpic_counts",
    "20": "V20_mtdna_counts",           "24": "V24_notch3_counts",
    "29": "V29_central_obesity",        "34": "V34_biospecimen",
    "36": "V36_apoe_counts",            "37": "V37_slc16a11_counts",
}

# Topic -> (assets it needs, one line on what it asks). An empty tuple means the OMOP clinical tables and nothing
# else: those topics run in any workspace that has the CDR. Asset names are the keys of genocore.ASSETS, which is
# also what finds them in a workspace's resource list.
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
    "24": (("variant_annotation", "wgs_srwgs"), "NOTCH3 (CADASIL) recognition gap, the same two tables as 23"),
    "19": (("wgs_srwgs", "local_ancestry", "star_alleles"), "CPIC mismatch by local ancestry (no cell yet)"),
    "20": (("wgs_srwgs", "mtdna"), "mitochondrial haplogroup and diabetic microvascular disease"),
    "36": (("local_ancestry", "wgs_srwgs", "cognitive"), "APOE e4 effect modification by local ancestry"),
    "37": (("local_ancestry", "wgs_srwgs"), "SLC16A11 and liver disease, conditional on PNPLA3"),
}

# What no amount of loading fixes: a topic can have every asset listed above and still not be answerable in
# BigQuery from this repo.
BEYOND_BIGQUERY = {
    # Topic 19 was here until 2026-12-25, as "star alleles, CYP2D6 copy number included: Hail on Dataproc".
    # A listing of its own workspace killed that: the release has already done the calling, and ships it as one
    # flat TSV per gene under snpindel/aux/pgx/{high,low}_concordance/ - cyp2d6_cohort_foxtrot_results.tsv among
    # them, so copy number was handled upstream. Nothing about this topic needs a cluster. What is left to settle
    # is scientific, not infrastructural, and is written up in topics/19-cpic-local-ancestry/VERDICT.md.
    "20": "a per-person haplogroup table among the release's files (V20 looks); if there is only a Hail table, a "
          "cluster",
    "36": "APOE's two SNPs phased with each other and with the ancestry call: the annotation table gives neither",
}

# Topics whose cell reads the asset as FILES and does not need it in BigQuery. For every other topic a files-only
# asset is INDEX, because a counting cell that queries BigQuery would print an empty denominator, which reads as
# "nobody" instead of "not readable from here". Topic 37 reads the local-ancestry VCFs itself, through their tabix
# index (topics/37-slc16a11-pnpla3/code/flare37.py), so for 37 files-only is the normal case and not a blocker.
READS_FILES = {"37": ("local_ancestry",), "19": ("local_ancestry", "star_alleles")}

# The topics waiting on a workspace other than RUTI, and the folder each one's record lives in.
PARKED = ("19", "20", "24", "36", "37")
# Cells the runner refuses to start, and why. The code stays; only Jonathan's decision takes a line out.
ON_HOLD = {
    "V20_mtdna_counts": "topic 20's haplogroup study is DROPPED on novelty (Zhou 2026) and is not to be rerun or "
                        "modelled",
    "V24_notch3_counts": "this cell read frameshifts as missense and is withdrawn. Topic 24 runs from "
                         "topics/24-notch3-cadasil/code/RUN24.py; its RUN-GUIDE.md has the one cell",
    "V20B_mtcn_counts": "the copy-number replacement for topic 20 is NOT APPROVED and waits for Jonathan's separate "
                        "approval",
}
# Portfolio decision registry, 2026-12-25. These are dispositions, not availability tests.
# Keep the historical metadata/cells for synthetic tests and PR integration. The shared runner
# resolves both a topic number and a direct legacy cell name through this hold table before work.
ON_HOLD.update({
    "15": "CLOSED: sickle cell trait already removed from the working tree",
    "V15_sickle_trait_counts": "CLOSED: sickle cell trait literature overlap",
    **{t: "DROPPED: historical screening exclusion" for t in (
        "04", "06", "07", "08", "12", "13", "14", "16", "18", "22", "28", "30", "31", "32", "33", "35")},
    "V01_cholecystectomy": "PARKED: original question superseded; replacement protocol not approved",
    "V02_postop_opioid_counts": "DROPPED: direct cohort/estimand overlap",
    "V05_ms_cardiometabolic": "DROPPED: original framing superseded",
    "V09_fib4_gap": "DROPPED: direct published overlap",
    "V11_derm_neuropathy": "DROPPED: invalid cohort phenotype and overlap",
    "V17_prodromal_counts": "DROPPED: longitudinal power/measurement requirements",
    "V21_glp1_vs_sglt2": "DROPPED: both outcome comparisons covered",
    "V23_penetrance_counts": "DROPPED: prior publication and nonidentifiable comparison",
    "V25_ibd_delay": "DROPPED: recorded pathway measurement and differential ascertainment",
    "V26_sglt2_vs_dpp4": "DROPPED: direct active-comparator publication",
    "V27_discrimination": "DROPPED: same cohort and both disease-control measures covered",
    "V29_central_obesity": "DROPPED: same-release and pooled-cohort overlap",
})

FOLDERS = {
    "01": "01-cholecystectomy-pathways",      "02": "02-persistent-postop-opioid",
    "03": "03-fnd-diagnostic-odyssey",        "05": "05-ms-cardiometabolic",
    "09": "09-fib4-fibrosis",                 "10": "10-zoster-phn",
    "11": "11-psoriasis-neuropathy",
    "17": "17-prodromal-digital",             "19": "19-cpic-local-ancestry",
    "20": "20-mtdna-microvascular",           "21": "21-glp1-vs-sglt2-target-trial",
    "23": "23-ttr-fh-penetrance",             "24": "24-notch3-cadasil",
    "25": "25-ibd-diagnostic-delay",          "26": "26-sglt2-vs-dpp4-target-trial",
    "27": "27-discrimination-control",        "29": "29-normal-weight-central-obesity",
    "34": "34-biospecimen-equity",            "36": "36-apoe-local-ancestry",
    "37": "37-slc16a11-pnpla3",
}

# Loose words to search dataset, table and folder names with when an asset is NOT found by its own pattern. These
# are deliberately wider than genocore.ASSETS: the point is to catch an asset loaded under a name nobody guessed,
# which is exactly how four topics were written off on 2026-12-24 in a workspace that held their data. A hit here
# is not the asset - it is a reason for a person to look before anything is dropped.
KEYWORDS = {
    "local_ancestry": ("flare", "ancestry", "haplotype", "admix", "lai_"),
    "wgs_srwgs": ("wgs", "variant", "genom", "vds", "hail", "vcf", "cram", "sequenc", "allele"),
    "variant_annotation": ("vat", "annotat", "clinvar", "consequence", "transcript"),
    "star_alleles": ("star", "pharmacogen", "pgx", "cyp", "allele", "drug_gene", "diplotype"),
    "mtdna": ("mtdna", "mito", "heteroplasm", "chrm", "chr_m"),
    "cognitive": ("cognit", "flanker", "toolbox", "mind", "reaction", "memory", "dccs"),
    "fitbit": ("fitbit", "healthkit", "wearable", "activity", "sleep", "heart_rate", "step", "device"),
    "biospecimen": ("biospec", "specimen", "sample", "aliquot", "plasma", "serum", "inventory"),
    "arrays": ("array", "genotyp", "plink", "idat", "microarray"),
    "ancestry_global": ("ancestry", "pca", "principal_component", "eigen"),
    "environment": ("chel", "clad", "hex", "environment", "pollut", "heat"),
    "notes_nlp": ("note", "nlp", "concept_text"),
    "long_read": ("long_read", "longread", "lrwgs", "pacbio", "nanopore", "imputation"),
}
