"""genocore.py - shared asset discovery and power helpers for the genotype-first topics (15, 23, 24, and P00C).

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
import wbres as W

# What each study needs, and how to recognise it in a table or dataset name.
ASSETS = {
    "local_ancestry": r"(flare|local_?ancestry|\blai\b|ancestry_?call|haplotype)",
    "wgs_srwgs": r"(srwgs|wgs|genomic|variant|vds|hail|matrixtable)",
    "variant_annotation": r"((?<![a-z])vat(?![a-z])|variant_?annotation|annotation_table)",
    "arrays": r"(array|genotyp|plink|idat)",
    # CDR v9 ships four tasks, each as <task>, ds_<task>_metadata, ds_<task>_outcomes and ds_<task>_trial_data.
    # Matching only "flanker" found one of them and undercounted the battery by everyone who sat another.
    "cognitive": r"(cognit|mind|toolbox|nih_?tb|reaction|flanker|emorecog|gradcpt|delaydiscount|dccs|"
                 r"picture_?seq|processing_?speed)",
    "ancestry_global": r"(ancestry_?pred|global_?ancestry|pca|principal_?component)",
    "fitbit": r"(fitbit|healthkit|activity_?summary|heart_?rate|sleep_?(daily|level)|steps_?intraday|wearable)",
    "biospecimen": r"(biospec|specimen)",
    "environment": r"(chel|clad|hexagon|environmental)",
    "notes_nlp": r"(note_?nlp|offcycle_?nlp|(?<![a-z])nlp(?![a-z]))",
    "long_read": r"(long_?-?reads?|lrwgs|imputation)",
    "mtdna": r"(mt_?dna|mitochondri|heteroplasm|chr_?m(?![a-z]))",
    "star_alleles": r"(star_?allele|pharmacogen|\bpgx\b|diplotype|cyp2[cd][0-9])",
}
# The loci each study rests on, written once here so the extraction and the manuscript cannot disagree.
LOCI = {
    # The window is what a tabix slice asks for, and it is deliberately the gene plus a little, not a region: a
    # wider window is a bigger read for no more information. The positions are the GRCh38 coordinates this repo
    # works from and are unverified against the CDR itself, so a cell slices the window and then reads the
    # variant's identity back out of the file's own records rather than trusting these numbers.
    "APOE":      dict(chrom="chr19", build="GRCh38", window=(44905000, 44910000),
                      snps={"rs429358": 44908684, "rs7412": 44908822},
                      note="rs429358 and rs7412 define e2/e3/e4; both must be phased "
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


def find_assets():
    """Where each asset is in this workspace: one row per dataset or folder that holds it, with the names that
    matched. Reads the workspace's resource list (wbres), so a separately loaded dataset counts, and matches table
    names too, because the cognitive and wearable tables sit inside the CDR under names of their own."""
    d = W.load()
    t, f = d["tables"], d["folders"]
    rows = []
    for asset, rx in ASSETS.items():
        text = t["resource"].astype(str) + "|" + t["dataset"].astype(str) + "|" + t["table"].astype(str)
        hit = t.loc[text.str.contains(rx, case=False, regex=True)] if len(t) else t
        for (res, ds), g in hit.groupby(["resource", "dataset"]):
            rows.append({"asset": asset, "resource": res, "kind": "table", "where": ds, "names": _some(g["table"])})
        text = f["resource"].astype(str) + "|" + f["folder"].astype(str) + "|" + f["entry"].astype(str)
        hit = f.loc[text.str.contains(rx, case=False, regex=True)] if len(f) else f
        for res, g in hit.groupby("resource"):
            rows.append({"asset": asset, "resource": res, "kind": "file", "where": _some(g["folder"], 3),
                         "names": _some(g["entry"])})
    return pd.DataFrame(rows, columns=["asset", "resource", "kind", "where", "names"])


def _some(s, k=6):
    u = sorted(set(s.astype(str)))
    return ", ".join(u[:k]) + (f" and {len(u) - k} more" if len(u) > k else "")


def has(assets, name, kind=None):
    return bool((assets["asset"].eq(name) & (assets["kind"].eq(kind) if kind else True)).any())


def person_table(name, prefer=r"."):
    """The table to read for one asset: it needs a person column, and `prefer` breaks ties. None when there is none."""
    return (person_tables(name, prefer) or [None])[0]


def person_tables(name, prefer=r"."):
    """Every table that could serve one asset, the `prefer` matches first. An asset that ships as several tables -
    the four cognitive tasks of CDR v9 - is counted across all of them or its denominator is one task's."""
    c = [t for t in W.find(ASSETS[name]) if t.person]
    best = [t for t in c if pd.Series([t["table"]]).str.contains(prefer, case=False, regex=True).iloc[0]]
    return best + [t for t in c if t not in best]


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


def adjusted_design_precision(X, exposure, prevalence, alpha_z=1.96, power_z=0.84):
    """The precision the ADJUSTED design can actually reach for one exposure term, read off the design itself.

    `mde_odds_ratio` above answers a planning question: how small an effect could a study of this SIZE find, if
    exposure were 10% and there were ten controls per case. It knows nothing about the covariates that will sit
    beside the exposure, so it cannot see the two things that actually cost a conditional genotype study its
    precision: a haplotype whose frequency tracks the local ancestry being adjusted for, and a second locus put in
    the same model on purpose. Both inflate Var(beta_exposure) without changing N, so the planning number stays
    optimistic however the cohort turns out, and a gate built on it can pass a design that cannot answer anything.

    For a log-link GLM the information is X'WX with W = diag(mu). Before fitting, mu is unknown, but under the null
    the fitted mean is the outcome's marginal rate, so W = prevalence * I gives a design-based variance that does
    NOT depend on the exposure-outcome association being estimated:

        Var(beta_x) = [(X'X)^-1]_xx / prevalence

    That independence is the point. This is a property of the design matrix and the outcome's overall rate, so it
    can be required BEFORE a fit and cannot be moved by what the fit returns.

    Returns the detectable prevalence ratio at the given power, `variance_inflation` (what the adjustment costs:
    Var(beta_x) adjusted over the same quantity with the covariates removed, which is the exposure column's VIF
    against every other term), and the design's rank. A rank-deficient design has no finite variance for the term,
    so its numbers come back NaN rather than from a pseudo-inverse that would invent one.
    """
    X = pd.DataFrame(X).astype(float)
    blank = {"detectable_pr": float("nan"), "variance_inflation": float("nan"),
             "rank": 0, "terms": int(X.shape[1]) + 1, "full_rank": False}
    if exposure not in X.columns or not 0.0 < float(prevalence) < 1.0 or len(X) < 10:
        return blank
    A = np.column_stack([np.ones(len(X)), X.to_numpy()])
    ix = (["(intercept)"] + list(X.columns)).index(exposure)
    rank = int(np.linalg.matrix_rank(A))
    out = {**blank, "rank": rank, "terms": int(A.shape[1]), "full_rank": rank == A.shape[1]}
    if not out["full_rank"]:
        return out
    try:
        var_adj = float(np.linalg.inv(A.T @ A)[ix, ix]) / float(prevalence)
        # The same term with the adjustment set taken away: what it would cost on its own. The ratio of the two is
        # exactly 1/(1 - R^2) of the exposure on the other terms, so no second regression is needed.
        B = np.column_stack([np.ones(len(X)), X[exposure].to_numpy()])
        var_crude = float(np.linalg.inv(B.T @ B)[1, 1]) / float(prevalence)
    except np.linalg.LinAlgError:
        return out
    if not (var_adj > 0 and var_crude > 0 and np.isfinite(var_adj) and np.isfinite(var_crude)):
        return out
    out["detectable_pr"] = float(np.exp((alpha_z + power_z) * np.sqrt(var_adj)))
    out["variance_inflation"] = var_adj / var_crude
    return out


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
    # A condition that starts with "no " is a yes-or-no question; every other value can be a count of people, and
    # this table is printed without a counts column, so 1 to 20 is hidden here.
    t["value"] = [("" if pd.isna(v) else "yes" if m == "ABANDON" else "no") if str(c).startswith("no ") else
                  ("<=20" if pd.notna(v) and float(v).is_integer() and C._small(v) else v)
                  for c, v, m in zip(t["condition"], t["value"], t["met"])]
    return t.drop(columns="abandon_if")
