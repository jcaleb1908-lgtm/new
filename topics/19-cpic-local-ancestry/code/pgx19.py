"""pgx19.py - reads the All of Us v9 star-allele release, which is flat TSVs, not a Hail table.

The repo spent a release believing topic 19 needed Hail on Dataproc for CYP2D6 copy number. It does not. The
programme has already done the calling and ships the result as one TSV per gene under

    <release>/wgs/short_read/snpindel/aux/pgx/{high_concordance,low_concordance}/<gene>_cohort_results.tsv

with these columns, read off the real files on 2026-12-25:

    person_id, gene, genotype, phenotype                      every gene
    + activity_score, copy_number, cyrius_filter              CYP2D6 only (cyp2d6_cohort_foxtrot_results.tsv)

Three things follow, and each one removes work this topic was assumed to need:

1. The key is `person_id`, the CDR's own key, so the calls join straight to `drug_exposure` with no ID crosswalk.
2. `phenotype` is the PREDICTED METABOLIZER PHENOTYPE, already translated from the diplotype. No CPIC
   diplotype-to-phenotype table has to be implemented, and no activity-score arithmetic except where the release
   itself provides it.
3. CYP2D6 ships `copy_number` and `cyrius_filter`, so the structural variation that was the stated reason for a
   cluster is a column.

The high/low split is a property of the FOLDER, not a column: no file carries a per-row concordance flag. Which
unit it labels - the gene, or the participants within a gene - the file names cannot say, because v8 lists
cyp2c19 under BOTH folders while v9 lists it only under low. `concordance_shape()` decides it from the data.

RESOLVED, 2026-12-25, by an independent audit citing the release documentation: the split is GENE-LEVEL QC. It
says nothing about how accurate a given participant's call is, and nothing about accuracy by ancestry. So
`concordance_shape()` only confirms the release's own shape; no inference about ancestry-specific calling
accuracy may be drawn from which folder a gene sits in. The repo did draw one, and it is withdrawn.

Participant-level throughout. person_id stays in memory and is never printed or written from here.
"""
import io
import os
import subprocess

import pandas as pd

REL = ("wgs", "short_read", "snpindel", "aux")
PGX = "pgx"
FOLDERS = ("high_concordance", "low_concordance")

# The gene a file names, and the CPIC drug family in pmcore.RX that pairs with it. The file stem is not always the
# gene: v9 renamed CYP2D6's to cyp2d6_cohort_foxtrot_results.tsv, and 2c_cluster is CYP2C9 and CYP2C19 together.
GENE_OF = {
    "2c_cluster": "CYP2C_CLUSTER", "abcg2": "ABCG2", "cacna1s": "CACNA1S", "cftr": "CFTR", "cyp2b6": "CYP2B6",
    "cyp2c19": "CYP2C19", "cyp2c9": "CYP2C9", "cyp2d6": "CYP2D6", "cyp3a5": "CYP3A5", "cyp4f2": "CYP4F2",
    "dpyd": "DPYD", "g6pd": "G6PD", "nudt15": "NUDT15", "ryr1": "RYR1", "slco1b1": "SLCO1B1", "tpmt": "TPMT",
    "ugt1a1": "UGT1A1", "vkorc1": "VKORC1",
}
RX_OF = {g: f"cpic_{s}" for s, g in GENE_OF.items() if s != "2c_cluster"}

# Phenotype strings CPIC treats as carrying a prescribing action. Matched case-insensitively as substrings,
# because the release's spelling is not fixed across genes ("Poor Metabolizer", "poor_metabolizer", "Poor
# Function"). "Normal", "indeterminate" and an empty string are never actionable; an unrecognised value is
# counted separately rather than silently folded into either side.
# NOT a CPIC actionability test (audit, 2026-12-25). It is a loose "is this phenotype non-normal" screen: it
# matches substrings, lumps poor with intermediate with ultrarapid, and knows nothing about WHICH drug the
# recommendation attaches to. CPIC acts on a phenotype AND a drug together. Anything that needs real actionability
# uses the strict exact-match normaliser and the phenotype/activity-score coherence check in V19_cyp2d6_gate.py.
ACTIONABLE_RX = (r"poor|intermediate|rapid|ultrarapid|ultra-rapid|ultra_rapid|decreased|increased|"
                 r"deficien|possible.?decreased|malignant.?hyperthermia|uncertain.?suscept")
NEUTRAL_RX = r"normal|extensive|favorable|indeterminate|^n/?a$|^unknown$|^$"


def _project():
    p = os.environ.get("GOOGLE_CLOUD_PROJECT") or os.environ.get("GOOGLE_PROJECT")
    if p:
        return p
    r = subprocess.run(["gcloud", "config", "get-value", "project"], capture_output=True, text=True, timeout=60)
    return r.stdout.strip()


def _cat(uri, timeout=900):
    """Whole object as bytes. These TSVs are one row per participant per gene, so a few hundred MB at most, which
    is why this reads them whole where flare37 range-reads. The bucket is requester-pays, so the billing project
    goes on every call: without it the answer is `Bucket is a requester pays bucket but no user project provided`,
    which is not a permission problem."""
    if not str(uri).startswith("gs://"):
        return open(uri, "rb").read()
    proj = _project()
    r = subprocess.run(["gcloud", "storage", "cat", uri] + ([f"--billing-project={proj}"] if proj else []),
                       capture_output=True, timeout=timeout)
    if r.returncode != 0:
        raise OSError("gcloud storage cat: " + r.stderr.decode(errors="ignore").strip()[-200:])
    return r.stdout


def _ls(uri, timeout=300):
    """Immediate children of a prefix, names only."""
    if not str(uri).startswith("gs://"):
        return sorted(os.listdir(uri)) if os.path.isdir(uri) else []
    proj = _project()
    r = subprocess.run(["gcloud", "storage", "ls", uri.rstrip("/") + "/"] +
                       ([f"--billing-project={proj}"] if proj else []),
                       capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        return []
    return sorted(x.rstrip("/").rsplit("/", 1)[-1] for x in r.stdout.split() if x.strip())


def pgx_root(release_root):
    """The pgx folder under a release root such as gs://<bucket>/v9. rsplit, not Path: PurePath collapses the
    '//' of a gs:// URI into 'gs:/' and the path stops being readable (flare37, same trap)."""
    return "/".join([str(release_root).rstrip("/"), *REL, PGX])


def catalogue(release_root):
    """One row per star-allele file actually in the release: folder, file, the gene it calls, the CPIC drug family
    it pairs with. Reads the bucket; invents nothing."""
    root, rows = pgx_root(release_root), []
    for folder in FOLDERS:
        for name in _ls(f"{root}/{folder}"):
            if not name.endswith(".tsv"):
                continue
            stem = name[:-len(".tsv")].replace("_cohort_foxtrot_results", "").replace("_cohort_results", "")
            gene = GENE_OF.get(stem, stem.upper())
            rows.append({"folder": folder, "file": name, "stem": stem, "gene": gene,
                         "rx_family": RX_OF.get(gene, ""), "uri": f"{root}/{folder}/{name}"})
    return pd.DataFrame(rows, columns=["folder", "file", "stem", "gene", "rx_family", "uri"])


def read_calls(uri):
    """One star-allele file as a frame, with person_id as a string and the optional CYP2D6 columns kept when they
    are there. Participant-level: the caller must not print it."""
    t = pd.read_csv(io.BytesIO(_cat(uri)), sep="\t", dtype=str, keep_default_na=False)
    t.columns = [c.strip().lower() for c in t.columns]
    if "person_id" not in t.columns:                     # research_id is the same key under an older name
        for alt in ("research_id", "sample_id", "s"):
            if alt in t.columns:
                t = t.rename(columns={alt: "person_id"})
                break
    for c in ("person_id", "gene", "genotype", "phenotype"):
        if c not in t.columns:
            t[c] = ""
    t["person_id"] = t["person_id"].astype(str).str.strip()
    return t[t["person_id"].ne("")]


def classify_phenotype(s):
    """actionable / neutral / unrecognised, per CPIC's sense of a phenotype that changes prescribing. Unrecognised
    is its own answer on purpose: a release that spells a phenotype in a way this does not know must show up as a
    number to look at, not disappear into 'normal'."""
    v = s.astype(str).str.strip().str.lower()
    out = pd.Series("unrecognised", index=v.index, dtype=object)
    out[v.str.contains(NEUTRAL_RX, regex=True, na=False)] = "neutral"
    out[v.str.contains(ACTIONABLE_RX, regex=True, na=False)] = "actionable"
    return out


def concordance_shape(by_folder):
    """Is the high/low split a verdict on the GENE or on the PARTICIPANT?

    `by_folder` is {folder: {gene: set-of-person_id}} - or {folder: {gene: n_people}} when only sizes are known.
    A gene listed in both folders means the split cuts participants. A gene in one folder whose row count is far
    below the cohort means the file holds a subset, so the other participants' calls for that gene are somewhere
    else or nowhere. Returns the verdict and the evidence for it, never a guess."""
    genes = {g for d in by_folder.values() for g in d}
    both = sorted(g for g in genes if sum(g in d for d in by_folder.values()) > 1)
    sizes = {g: max((len(d[g]) if hasattr(d[g], "__len__") else int(d[g])) for d in by_folder.values() if g in d)
             for g in genes}
    top = max(sizes.values()) if sizes else 0
    # "Far below" is deliberately generous: a gene called in under half of the best-covered gene's participants is
    # a subset, not a cohort-wide call.
    partial = sorted(g for g, n in sizes.items() if top and n < 0.5 * top)
    verdict = ("per participant: a gene appears under both folders" if both else
               "per gene, with gaps: every gene is in one folder, but some are called in far fewer people"
               if partial else
               "per gene: every gene sits in exactly one folder and all are called cohort-wide")
    return {"verdict": verdict, "genes_in_both_folders": both, "genes_called_in_a_subset": partial,
            "largest_gene_n": top}
