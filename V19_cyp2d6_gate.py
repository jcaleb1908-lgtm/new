"""Topic 19 preliminary feasibility: CYP2D6 and recorded codeine/tramadol exposure.

This is a read-only, in-Workbench gate, not a prescribing-quality or causal study.
CPIC opioid guideline tables 2/3: https://doi.org/10.1002/cpt.2149.
Reference gene: NCBI Gene 1565, primary GRCh38.p14 chromosome 22 (NC_000022.11).
Ancestry is a locus-level covariate, not the ancestry of a star allele: this
does not phase structural/copy-number variants with FLARE. No participant rows,
numeric counts, genotype/diplotype frequencies or estimates are printed or saved.
Only a categorical result is eligible for review before any export.
"""
import contextlib
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# 1-based inclusive NCBI primary assembly gene body, not CYP2D7 or patch loci.
CHROM, START, END = "chr22", 42126499, 42130810
FLANK_MAX = 10000
MIN_AVOID_TOTAL, MIN_AVOID_GROUP, MIN_OTHER_GROUP = 500, 200, 200
GROUPS = ("afr", "amr", "eas", "eur", "sas")
PHENOTYPES = {"poor metabolizer": "PM", "intermediate metabolizer": "IM",
              "normal metabolizer": "NM", "ultrarapid metabolizer": "UM",
              "ultra rapid metabolizer": "UM"}
RESULT_GO = "CONTINUE_TO_PROTOCOL"
RESULT_HOLD = "HOLD_PRELIMINARY_GATE"


def phenotype_code(value):
    """Strict normalized exact match; anything unknown is not a comparator."""
    txt = re.sub(r"[_-]+", " ", str(value).lower().strip())
    txt = re.sub(r"^cyp2d6\s+", "", txt)
    return PHENOTYPES.get(re.sub(r"\s+", " ", txt))


def score_code(value):
    """CPIC consensus CYP2D6 activity-score boundaries."""
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(v) or v < 0:
        return None
    return "PM" if v == 0 else "IM" if v < 1.25 else "NM" if v <= 2.25 else "UM"


def eligible_calls(t):
    """One valid call/person; restrict PASS and phenotype-score coherence.
    An unavailable, discordant or indeterminate call is ineligible, not neutral.
    CYP2D6 copy number may be zero; reject invalid or noninteger values.
    """
    need = {"person_id", "gene", "genotype", "phenotype",
            "activity_score", "copy_number", "cyrius_filter"}
    if not need.issubset(t.columns):
        raise ValueError("PGx schema")
    d = t.copy()
    d["person_id"] = d.person_id.astype(str).str.strip()
    if d.person_id.eq("").any() or d.person_id.duplicated().any():
        raise ValueError("nonunique PGx key")
    code = d.phenotype.map(phenotype_code)
    as_code = d.activity_score.map(score_code)
    cn = pd.to_numeric(d.copy_number, errors="coerce")
    geno = d.genotype.astype(str).str.strip().str.lower()
    ok = (d.gene.astype(str).str.strip().str.upper().eq("CYP2D6")
          & d.cyrius_filter.astype(str).str.strip().str.upper().eq("PASS")
          & code.notna() & code.eq(as_code)
          & np.isfinite(cn) & cn.ge(0) & cn.mod(1).eq(0)
          & ~geno.isin({"", "unknown", "na", "n/a", "none", "nan", ".", "indeterminate"}))
    return pd.DataFrame({"person_id": d.loc[ok, "person_id"],
                         "avoid": code.loc[ok].isin({"PM", "UM"})}).reset_index(drop=True)


def local_pairs(record, n_samples, valid_codes):
    """Decode only phased biallelic SNP marker genotypes with two valid LA calls.
    Returns sorted ancestry pairs; invalid samples are encoded as (-1,-1).
    No phase of CYP2D6 star alleles is asserted.
    """
    if len(record[3]) != 1 or len(record[4]) != 1 or record[3] not in "ACGT" or record[4] not in "ACGT":
        raise ValueError("marker must be biallelic SNP")
    fmt = record[8].split(":")
    if not all(k in fmt for k in ("GT", "AN1", "AN2")):
        raise ValueError("ancestry format")
    ig, i1, i2 = (fmt.index(k) for k in ("GT", "AN1", "AN2"))
    raw = record[9].split(b"\t")
    if len(raw) != n_samples:
        raise ValueError("sample header length")
    ix, cells = pd.factorize(np.array(raw, dtype=object))
    mapped = np.full((len(cells), 2), -1, dtype=np.int16)
    for j, cell in enumerate(cells):
        p = cell.decode().rstrip("\r").split(":")
        if len(p) <= max(ig, i1, i2) or not re.fullmatch(r"[01]\|[01]", p[ig]):
            continue
        if not p[i1].isdigit() or not p[i2].isdigit():
            continue
        a, b = int(p[i1]), int(p[i2])
        if a in valid_codes and b in valid_codes:
            mapped[j] = sorted((a, b))
    return mapped[ix]


def local_ancestry(F, rel):
    """Require distinct bracketing markers within 10kb of gene bounds.
    Compare both ancestry labels, not just AFR dose, throughout the gene
    and at both flanks. Require at least one marker inside the gene.
    """
    vcf = f"{rel['lai']}/local/{CHROM}.anc.vcf.gz"
    size = F.object_size(vcf)
    meta, samples = F.header(vcf, size)
    codes, agree = F.ancestry_codes(rel["lai"], meta)
    if (agree is not True or len(codes) != len(GROUPS)
            or set(codes.values()) != set(GROUPS) or
            len(set(samples)) != len(samples) or any(not str(s).strip() for s in samples)):
        raise ValueError("ancestry mapping or sample header")
    afr = next(k for k, v in codes.items() if v == "afr")
    # Decode only the nearest flank on each side and all markers in gene body.
    # No whole-chromosome extraction; the bounded reader refuses large windows.
    left = right = None
    body_ref = None
    body_ok = np.ones(len(samples), dtype=bool)
    seen_pos = set()
    for r in F.fetch(vcf, CHROM, START-FLANK_MAX, END+FLANK_MAX, size, max_records=200):
        if len(r[3]) != 1 or len(r[4]) != 1 or r[3] not in "ACGT" or r[4] not in "ACGT":
            continue
        pos = int(r[1])
        if pos in seen_pos:
            raise ValueError("ambiguous marker position")
        seen_pos.add(pos)
        if pos < START:
            if left is None or pos > int(left[1]):
                left = r
        elif pos > END:
            if right is None or pos < int(right[1]):
                right = r
        else:
            pairs = local_pairs(r, len(samples), set(codes))
            if body_ref is None:
                body_ref = pairs
            body_ok &= (pairs >= 0).all(axis=1) & (pairs == body_ref).all(axis=1)
    if left is None or right is None or body_ref is None:
        raise ValueError("missing locus or separate flanking markers")
    l = local_pairs(left, len(samples), set(codes))
    r = local_pairs(right, len(samples), set(codes))
    good = body_ok & (l >= 0).all(axis=1) & (r >= 0).all(axis=1)
    good &= (l == r).all(axis=1) & (l == body_ref).all(axis=1)
    dose = (l == afr).sum(axis=1)
    return pd.DataFrame({"person_id": np.array(samples, dtype=str)[good],
                         "afr_copy": dose[good]})


def gate(calls, la, observed_ids):
    """Categorical decision on one disjoint 2x2, never disclose its cells.
    Group 1 combines one and two local-AFR ancestry copies to reduce sparsity.
    No thresholds are interpreted as a formal power analysis.
    """
    d = calls.merge(la, on="person_id", validate="one_to_one")
    d = d[d.person_id.isin(observed_ids)]
    if not len(d):
        return RESULT_HOLD
    # All missing/invalid calls excluded upstream. Force groups explicitly.
    if not d.afr_copy.isin({0, 1, 2}).all() or not d.avoid.isin({True, False}).all():
        raise ValueError("invalid analysis values")
    counts = pd.crosstab(d.afr_copy.gt(0), d.avoid).reindex(
        index=[False, True], columns=[False, True], fill_value=0)
    passed = (counts[True].sum() >= MIN_AVOID_TOTAL
              and counts[True].min() >= MIN_AVOID_GROUP
              and counts[False].min() >= MIN_OTHER_GROUP)
    return RESULT_GO if passed else RESULT_HOLD


def release_info(C, W, F):
    if not str(C.CFG.get("cdr", "")).endswith(".C2025Q4R6"):
        raise ValueError("CDR not v9")
    uri = [u for u in W.load()["resources"].get("uri", pd.Series(dtype=str))
           .astype(str) if u.startswith("gs://")]
    explicit = str(C.CFG.get("la_release") or "").rstrip("/")
    rel = ({"lai": explicit, "aux": explicit.rsplit("/", 2)[0]}
           if explicit else F.find_aux(uris=uri))
    suffix = "/wgs/short_read/snpindel/aux"
    aux = str(rel.get("aux") or "").rstrip("/")
    lai = str(rel.get("lai") or "").rstrip("/")
    if not aux.endswith(suffix) or lai != aux + "/local_ancestry_inference/v9":
        raise ValueError("v9 release not resolved")
    root = aux[:-len(suffix)]
    # GCS paths explicitly name v9; mounts may use a meaningful v9 resource alias.
    direct_v9 = root.endswith("/v9")
    mount_v9 = (root.startswith(str(Path.home() / "workspace") + "/")
                and re.search(r"[-_]v9$", Path(root).name, re.I) is not None)
    if not (direct_v9 or mount_v9):
        raise ValueError("release root cannot be verified as v9")
    return {"aux": aux, "lai": lai, "root": root}


def observed_opioid_ids(C, max_gib):
    """Resolve both RxNorm ingredients explicitly in current CDR.
    Return unique IDs for recorded codeine or tramadol (alone or in descendant products).
    This is exposure documentation, not dispensing, adherence, indication or a known prescribing decision.
    """
    roots = C.q("""
SELECT concept_id, LOWER(concept_name) AS ingredient
FROM `{CDR}.concept`
WHERE vocabulary_id = 'RxNorm' AND concept_class_id = 'Ingredient'
  AND standard_concept = 'S' AND invalid_reason IS NULL
  AND LOWER(concept_name) IN ('codeine','tramadol')
""", [], "CYP2D6 opioid ingredient roots", max_gib=max_gib)
    if (set(roots.ingredient) != {"codeine", "tramadol"}
            or roots.ingredient.duplicated().any() or roots.concept_id.duplicated().any()):
        raise ValueError("ingredient roots unresolved")
    rx = C.q("""
WITH drug_set AS (
  SELECT DISTINCT descendant_concept_id AS concept_id
  FROM `{CDR}.concept_ancestor`
  WHERE ancestor_concept_id IN UNNEST(@roots)
  UNION DISTINCT SELECT root AS concept_id FROM UNNEST(@roots) root
)
SELECT DISTINCT CAST(d.person_id AS STRING) AS person_id
FROM `{CDR}.drug_exposure` d JOIN drug_set k ON k.concept_id=d.drug_concept_id
WHERE d.person_id IS NOT NULL AND d.drug_exposure_start_date IS NOT NULL
""", [C.A("roots", "INT64", roots.concept_id.tolist())],
        "CYP2D6 opioid recorded exposure", max_gib=max_gib)
    return set(rx.person_id.astype(str).str.strip())


def run_cell(run_control=None):
    """Return only a fixed categorical result; no row-level output or count logs.
    Uses the same repo readers as V19/V37. All work is performed inside Workbench.
    """
    import aou_core as C
    import wbres as W
    import topicmap as TM

    root = Path(C.CFG.get("record_root") or Path(C.__file__).resolve().parent) / "topics"
    for key in ("19", "37"):
        sys.path.insert(0, str(root / TM.FOLDERS[key] / "code"))
    import pgx19 as Q
    import flare37 as F

    C.begin("V19G", "CYP2D6–codeine/tramadol categorical feasibility")
    stage = "RELEASE"
    status = "INCONCLUSIVE_RELEASE"
    try:
        max_gib = (run_control or {}).get("max_gib", 120)
        # Discard console data-dependent logs from helper queries. On failure
        # do not print raw exceptions, traceback locals, or identifiers.
        with open(os.devnull, "w") as sink, contextlib.redirect_stdout(sink), contextlib.redirect_stderr(sink):
            rel = release_info(C, W, F)
            stage = "PGX"
            cat = Q.catalogue(rel["root"])
            f = cat.loc[(cat.gene == "CYP2D6") & (cat.folder == "high_concordance")]
            if len(f) != 1:
                raise ValueError("CYP2D6 release not unique")
            calls = eligible_calls(Q.read_calls(f.iloc[0].uri))
            stage = "LOCAL_ANCESTRY"
            la = local_ancestry(F, rel)
            stage = "RECORDED_OPIOID"
            observed = observed_opioid_ids(C, max_gib)
            stage = "LINKAGE"
            status = gate(calls, la, observed)
    except Exception:
        status = "INCONCLUSIVE_" + stage
    C.show("1", "CYP2D6 opioid local ancestry feasibility", pd.DataFrame([{"decision": status}]),
           counts=[], note=("Categorical preliminary count gate only. PM/UM grouped; locus-level AFR copy grouping. "
                            "No raw counts or associations. This does not establish genotyping accuracy, star-allele "
                            "ancestry, inappropriate prescribing, treatment outcomes, or causal effects."))
    C.end()
    return status


if __name__ == "__main__":
    run_cell(globals().get("RUN_CONTROL", {}))
