"""genocore.py - shared discovery and power helpers for the two genetic candidates (TOPICS.md 36 and 37).

Neither cell fits a model. Each one counts what can be counted cheaply, says what cannot be counted without Hail, and
prints the condition under which the study should be abandoned. Nothing here assumes a table name: the All of Us
documentation confirms that precomputed local ancestry was added to CDR v9 Controlled Tier in November 2026 (FLARE,
one ancestry label per haplotype, five reference groups, autosomes only), but not the format it ships in, so the cells
look for it and report what they find.

Upload next to aou_core.py and pmcore.py.
"""
import numpy as np
import pandas as pd

import aou_core as C

# What each study needs, and how to recognise it in a table or dataset name.
ASSETS = {
    "local_ancestry": r"(flare|local_?ancestry|\blai\b|ancestry_?call|haplotype)",
    "wgs_srwgs": r"(srwgs|wgs|genomic|variant|vds|hail|matrixtable)",
    "variant_annotation": r"(vat|variant_annotation|annotation_table)",
    "arrays": r"(array|genotyp|plink|idat)",
    "cognitive": r"(cognit|mind|toolbox|nih_?tb|reaction|flanker|dccs|picture_?seq|processing_?speed)",
    "ancestry_global": r"(ancestry_?pred|global_?ancestry|pca|principal_?component)",
    "fitbit": r"(fitbit|activity_?summary|heart_?rate|sleep_?daily|steps_?intraday|wearable)",
}
# The loci each study rests on, written once here so the extraction and the manuscript cannot disagree.
LOCI = {
    "APOE":      dict(chrom="chr19", build="GRCh38", note="rs429358 and rs7412 define e2/e3/e4; both must be phased "
                                                          "with each other and with the local-ancestry call"),
    "SLC16A11":  dict(chrom="chr17", build="GRCh38", note="the five-SNP risk haplotype; haplotype reconstruction "
                                                          "needs phase, not just dosage"),
    "PNPLA3":    dict(chrom="chr22", build="GRCh38", note="rs738409 I148M"),
    "HBB":       dict(chrom="chr11", build="GRCh38", note="rs334 defines sickle cell trait in heterozygotes; "
                                                          "homozygotes have sickle cell disease and are a "
                                                          "different cohort, so zygosity has to be read, not "
                                                          "carrier status"),
    "APOL1":     dict(chrom="chr22", build="GRCh38", note="G1 (rs73885319, rs60910145) and G2 (rs71785313); the "
                                                          "risk model is two risk alleles, so G1 and G2 must be "
                                                          "phased against each other"),
    "TTR":       dict(chrom="chr18", build="GRCh38", note="V122I (rs76992529) is the common variant; other "
                                                          "pathogenic TTR variants need the annotation table"),
    "LDLR":      dict(chrom="chr19", build="GRCh38", note="familial hypercholesterolaemia: hundreds of variants, "
                                                          "so this needs ClinVar-style annotation and not a "
                                                          "position list"),
    "APOB":      dict(chrom="chr2", build="GRCh38", note="R3527Q is the common familial-defective variant"),
}
LA_PARTICIPANTS_DOC = 329756        # documented coverage of the precomputed local ancestry, of 535,662 with srWGS
LA_REFERENCE_GROUPS = ("AFR", "AMR", "EAS", "EUR", "SAS")


def find_assets(project, extra_datasets=()):
    """List the project's datasets and tables and label the ones that match each asset. INFORMATION_SCHEMA scans no
    data, so this costs nothing and is the honest first step: it answers what exists rather than assuming it."""
    ds = C.q(f"SELECT schema_name FROM `{project}`.INFORMATION_SCHEMA.SCHEMATA", [], "project datasets")
    names = ds["schema_name"].astype(str).tolist() if "schema_name" in ds.columns else []
    rows = []
    for d in sorted(set(list(names) + list(extra_datasets))):
        hit = [a for a, rx in ASSETS.items() if pd.Series([d]).str.contains(rx, case=False, regex=True).iloc[0]]
        rows.append({"dataset": d, "matches": ", ".join(hit) or ""})
    return pd.DataFrame(rows)


def list_tables(project, dataset):
    """Tables and their row counts in one dataset, from INFORMATION_SCHEMA (still free)."""
    try:
        return C.q(f"SELECT table_name, row_count FROM `{project}`.`{dataset}`.__TABLES_SUMMARY__", [],
                   f"tables in {dataset}")
    except Exception:
        return C.q(f"SELECT table_name FROM `{project}`.`{dataset}`.INFORMATION_SCHEMA.TABLES", [],
                   f"tables in {dataset}")


def mde_continuous(n_group_a, n_group_b, alpha_z=1.96, power_z=0.84):
    """Smallest difference in outcome standard deviations that two groups of this size could detect at 80% power.
    This is the simple two-group formula: it ignores covariate adjustment, relatedness and ancestry imbalance, each of
    which makes the real figure worse, so read it as a ceiling on what the study could find, never as its power."""
    if min(n_group_a, n_group_b) < 2:
        return np.nan
    return float((alpha_z + power_z) * np.sqrt(1.0 / n_group_a + 1.0 / n_group_b))


def mde_odds_ratio(n_total, case_fraction, exposure_fraction, alpha_z=1.96, power_z=0.84):
    """Smallest odds ratio detectable at 80% power, from the usual large-sample approximation
    Var(log OR) = 1 / (N * P(1-P) * p(1-p)). Conditioning on another variant and on local ancestry, which is itself
    strongly associated with haplotype frequency, both inflate that variance, so this is again a ceiling."""
    P, p = float(case_fraction), float(exposure_fraction)
    if not (0 < P < 1) or not (0 < p < 1) or n_total < 10:
        return np.nan
    se = np.sqrt(1.0 / (n_total * P * (1 - P) * p * (1 - p)))
    return float(np.exp((alpha_z + power_z) * se))


def phase_check_note():
    """The one technical risk that would not be visible in the output, written where the code can print it."""
    return ("PHASE ALIGNMENT: the claim is about the ancestry of the chromosome that carries the risk allele, so the "
            "phase of the variant call and the phase of the local-ancestry call must refer to the same haplotype. If "
            "they do not, the result is meaningless and nothing in the output would show it. The extraction must "
            "check, on the same participants, that haplotype 1 of the variant call and haplotype 1 of the ancestry "
            "call come from the same phase set, and report the share where they cannot be aligned.")


def abandon(rows):
    """Print each abandon condition beside the number that decides it, so the morning needs no judgement call."""
    t = pd.DataFrame(rows)
    t["met"] = t.apply(lambda r: "" if pd.isna(r["value"]) else ("ABANDON" if r["abandon_if"](r["value"]) else "ok"),
                       axis=1)
    return t.drop(columns="abandon_if")
