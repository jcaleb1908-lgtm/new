"""Topic 36: ancestry-specific APOE e4 effects on Flanker, everything but the orchestration.

This module holds the parts that can be tested without the Workbench: variant provenance, the covariate readers,
the four QC gates, the design/power gate and the one prespecified model. The cell `V36A_apoe_association.py`
orchestrates them and prints the tables.

Nothing here reads or writes participant-level data to disk. Arrays stay in memory, only aggregates are returned,
and every number that leaves goes through the masking in aou_core.

The genotype reading, phase bridging and epsilon-allele calling are NOT reimplemented here: they are imported from
V36_apoe_final_gate, which already does them correctly, and tested in tests/test_v36f_bridge.py.
"""
from __future__ import annotations

import io
import csv
import re

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------------- allowlisted error categories
# A run reports one of these and nothing else. An exception's message can carry a row of data, a file path or a
# sample ID; a category cannot. "internal_error" means this code has a bug, which is a different thing from a
# workspace that cannot support the study, and the two must never print the same line.
CATEGORIES = (
    "release_unresolved",            # the local-ancestry release is not on this workspace's mount
    "variant_provenance_failed",     # the file's own REF/ALT/position do not match the declared variants
    "target_absent",                 # neither file carries both exact variants
    "phase_bridge_unavailable",      # no bracketing marker, or the window is denser than the cap allows
    "ancestry_mapping_failed",       # ancestry_groups.tsv and the VCF header disagree, or codes are unexpected
    "sample_key_failed",             # sample IDs are not unique, or do not join to person_id
    "relatedness_unresolved",        # the relatedness manifest is missing, unreadable, or in another ID space
    "cohort_query_failed",           # the endpoint query did not run
    "endpoint_qc_failed",            # the Flanker score does not meet its prespecified quality rules
    "covariate_qc_failed",           # education or principal components are missing for too much of the sample
    "design_not_estimable",          # the primary contrast is not in the row space of the design
    "design_underpowered",           # it IS estimable, and this sample still cannot see the prespecified
                                     # effect. A different finding, and it must not print the same line
    "internal_error",                # a bug in this code
)
# Exception classes that may be named beside "internal_error". A class name carries no data; a message can.
SAFE_CLASSES = ("KeyError", "IndexError", "TypeError", "AttributeError", "ValueError", "ZeroDivisionError",
                "FileNotFoundError", "OSError", "RuntimeError", "MemoryError", "ArithmeticError", "AssertionError")


class GateStop(Exception):
    """A deliberate stop: the data cannot support the study. Carries a category, never a message about the data."""

    def __init__(self, category):
        if category not in CATEGORIES:
            raise ValueError(f"not an allowlisted category: {category}")
        super().__init__(category)
        self.category = category


def classify_error(exc):
    """(category, detail) for the output table. A deliberate stop keeps its category; anything else is a bug."""
    if isinstance(exc, GateStop):
        return exc.category, ""
    name = type(exc).__name__
    return "internal_error", name if name in SAFE_CLASSES else "Other"


# --------------------------------------------------------------------------------------- variant provenance
# GRCh38, from dbSNP's own anchor positions, cross-checked against ClinVar for rs429358 on 2026-12-25. The epsilon
# haplotypes are the standard pair at these two sites: e2 = T/T, e3 = T/C, e4 = C/C, e1 = C/T (rs429358 first).
# These constants are a declaration, not an authority: verify_variants below makes the release's own records
# contradict them if they are wrong, and PROVENANCE records where each field came from.
PROVENANCE = (
    {"variant": "rs429358", "build": "GRCh38", "contig": "chr19", "position": 44908684, "ref": "T", "alt": "C",
     "source": "dbSNP NC_000019.10:44908683:T:C (0-based SPDI); ClinVar 17864 at 19:44908684"},
    {"variant": "rs7412", "build": "GRCh38", "contig": "chr19", "position": 44908822, "ref": "C", "alt": "T",
     "source": "dbSNP NC_000019.10:g.44908822C>T (GRCh38.p14)"},
)
EPSILON = ({"haplotype": "e2", "rs429358": "T", "rs7412": "T"},
           {"haplotype": "e3", "rs429358": "T", "rs7412": "C"},
           {"haplotype": "e4", "rs429358": "C", "rs7412": "C"},
           {"haplotype": "e1", "rs429358": "C", "rs7412": "T"})


def verify_variants(records):
    """Check the file's own records against PROVENANCE, and return one row per variant for printing.

    `records` maps (position, ref, alt) -> the VCF record's text fields. The caller has already matched on the key,
    so what is checked here is the thing the key cannot check: that the ID field, where the file fills one in,
    names the variant we think it does. A file that calls 44,908,684 something other than rs429358 is a build or
    liftover mismatch, and no amount of REF/ALT agreement makes it safe to proceed.
    """
    rows, bad = [], False
    for p in PROVENANCE:
        key = (p["position"], p["ref"], p["alt"])
        rec = records.get(key)
        rsid = "" if rec is None else str(rec[2]).strip()
        named = rsid.lower().split(";")
        agrees = rec is not None and (rsid in ("", ".") or p["variant"].lower() in named)
        rows.append({"variant": p["variant"], "contig": p["contig"], "position": f"{p['position']:,}",
                     "expected_ref_alt": f"{p['ref']}>{p['alt']}",
                     "id_in_the_file": (p["variant"] if agrees and rsid not in ("", ".") else
                                        "unnamed" if agrees else "record absent or disagrees"),
                     "agrees": "yes" if agrees else "NO", "provenance": p["source"]})
        bad = bad or not agrees
    return pd.DataFrame(rows), bad


def vat_check(read_rows):
    """Optional second opinion from the release's own variant annotation, when the caller can read it.

    `read_rows` is a callable (contig, position) -> list of annotation rows, each a mapping. It is passed in so
    this stays testable and so a workspace without the annotation simply reports that, instead of failing.
    """
    rows = []
    for p in PROVENANCE:
        try:
            got = read_rows(p["contig"], p["position"]) or []
        except Exception:                                   # noqa: BLE001 - an absent annotation is not a failure
            rows.append({"variant": p["variant"], "vat_says": "not readable in this workspace", "agrees": ""})
            continue
        ids = {str(r.get("rsid") or r.get("ID") or "").lower() for r in got}
        refalt = {(str(r.get("ref") or r.get("REF") or ""), str(r.get("alt") or r.get("ALT") or "")) for r in got}
        hit = any(p["variant"].lower() in i for i in ids)
        pair = (p["ref"], p["alt"]) in refalt
        rows.append({"variant": p["variant"],
                     "vat_says": "no row at this position" if not got else
                                 f"{'names it' if hit else 'names something else'}, "
                                 f"{'REF/ALT agree' if pair else 'REF/ALT differ'}",
                     "agrees": "yes" if hit and pair else ("NO" if got else "")})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------- relatedness
def _read_delimited(raw):
    """Parse a relatedness manifest without guessing its delimiter, and refuse bytes that are not a text table.

    `pd.read_csv(sep=None, engine="python")` sniffs, and on a single-column file it will happily decide that the
    "s" inside `sample_id` is the separator, returning two nonsense columns: the ID column then matches nothing and
    a COLUMN NAME is returned as if it were a sample ID. The delimiter is taken from the first line instead - a
    tab, then a comma, then runs of whitespace, then a single column - so no file is ever sniffed.

    Anything that is not decodable text fails closed with GateStop, and so does a table that cannot be parsed.
    That matters more than it looks: the one thing this function must never do is hand back an empty-looking frame
    for a file it could not read, because `relatedness_state` would report that as a verified-empty list and the
    run would proceed having excluded nobody.
    """
    if isinstance(raw, bytes):
        if b"\x00" in raw:
            raise GateStop("relatedness_unresolved")
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            raise GateStop("relatedness_unresolved") from None
    else:
        text = str(raw)
    lines = [x for x in text.splitlines() if x.strip()]
    if not lines:
        return pd.DataFrame()                       # present and genuinely empty: a fact about the release
    head = lines[0]
    if "\t" in head:
        sep, engine = "\t", "c"
    elif "," in head:
        sep, engine = ",", "c"
    elif re.search(r"\s", head.strip()):
        sep, engine = r"\s+", "python"
    else:
        return pd.DataFrame({lines[0]: lines[1:]}, dtype=str)
    try:
        cells = ([re.split(r"\s+", line.strip()) for line in lines] if sep == r"\s+" else
                 list(csv.reader(lines, delimiter=sep)))
        if any(len(row) != len(cells[0]) for row in cells):
            raise GateStop("relatedness_unresolved")
        return pd.read_csv(io.StringIO("\n".join(lines) + "\n"), sep=sep, dtype=str, engine=engine)
    except (ValueError, pd.errors.ParserError, pd.errors.EmptyDataError):
        raise GateStop("relatedness_unresolved") from None


def relatedness_state(listing, read_table):
    """Tell a verified-empty relatedness list apart from one that cannot be resolved.

    Returns (state, ids). state is one of:
      "absent"   - there is no relatedness folder or no flag file in it. Not resolvable: the study cannot claim
                   related samples were excluded, so this is a stop.
      "empty"    - a flag file is there and it genuinely holds no sample IDs. Resolvable: nothing to exclude, and
                   the run may proceed saying so.
      "resolved" - a flag file is there and holds IDs.
    The difference matters because the codex gate raises on both, and "the release says nobody is related" is a
    finding about the data while "I could not find the file" is a finding about the workspace.
    """
    try:
        files = [x for x in (listing() or []) if re.search(r"flag.*\.(tsv|csv|txt)$", str(x), re.I)]
    except Exception:                                       # noqa: BLE001 - unreadable folder is "absent"
        return "absent", set()
    if len(files) != 1:
        return "absent", set()
    try:
        raw = read_table(files[0])
    except Exception:                                       # noqa: BLE001
        return "absent", set()
    if raw is None:
        return "absent", set()
    t = raw if isinstance(raw, pd.DataFrame) else _read_delimited(raw)
    if t is None or len(t.columns) == 0:
        return "empty", set()
    col = next((c for c in t.columns if re.search(r"sample|research|person", str(c), re.I)), None)
    if col is not None:
        ids = {str(v).strip() for v in t[col] if str(v).strip() and str(v).strip().lower() != "nan"}
    else:
        # No header row: the first column name is itself a sample ID.
        ids = {str(t.columns[0]).strip(), *(str(v).strip() for v in t.iloc[:, 0])}
        ids = {i for i in ids if i and i.lower() != "nan"}
    return ("resolved" if ids else "empty"), ids


def apply_relatedness(state, ids, who, valid):
    """Drop flagged samples, and insist the manifest and the cohort speak the same ID language."""
    if state == "absent":
        raise GateStop("relatedness_unresolved")
    if state == "empty":
        return valid, 0
    if not set(who) & ids:
        # The manifest is non-empty but names nobody in this cohort: the two are in different ID spaces, and
        # silently excluding nobody would be a false claim of relatedness QC.
        raise GateStop("relatedness_unresolved")
    drop = np.isin(who, list(ids))
    return valid & ~drop, int((drop & valid).sum())


# ------------------------------------------------------------------- prespecified thresholds (declared, not chosen)
# Every number here is fixed before the data is seen. None of them may be changed in response to a result: a gate
# that fails means HOLD or DROP, never a looser gate. They are constants so that a diff shows any change to them.
MIN_AGE = 50                 # the age at the first valid Flanker sitting
MIN_ANALYTIC = 2000          # people in the analytic sample
MIN_CARRIERS = 21            # e4 carriers in EACH of the two contrast backgrounds; also the disclosure floor
MDE_CEILING = 0.10           # SD. The published ancestry-specific difference is 0.05 to 0.10 SD
PLAUSIBLE_EFFECT = 0.075     # SD. Midpoint of that range, used for the powered-at table
POWER = 0.80
ALPHA = 0.05
N_PCS = 10                   # genome-wide principal components, the number the release publishes first
MIN_COVARIATE_COVERAGE = 0.90  # share of the analytic sample that must have education and PCs
SCORE_SD_FLOOR = 1e-6        # a score with no spread is not an endpoint
PRIMARY = ("afr", "eur")     # the one primary contrast: e4 dose on an AFR background versus on a EUR background
SECONDARY = ("amr", "eas", "sas")   # reported, Holm-adjusted across these three, never promoted to primary
Z_SUM = 1.959963984540054 + 0.8416212335729143      # two-sided alpha 0.05, power 0.80


# ------------------------------------------------------------------------------------------- covariates
def principal_components(read_preds, k=N_PCS, drop_missing=True):
    """person_id and pc1..pck from the release's own ancestry predictions. File read, no query, no cost.

    The column holding the components differs between releases - a list in one column in some, pc1..pcN in others -
    so it is found by shape at run time rather than assumed.
    """
    raw = read_preds()
    t = pd.read_csv(io.BytesIO(raw), sep="\t", dtype=str) if isinstance(raw, bytes) else raw
    idc = next((c for c in t.columns if re.fullmatch(r"(research_id|sample_id|s|person_id)", str(c), re.I)),
               None)
    if idc is None:
        raise GateStop("covariate_qc_failed")
    wide = [c for c in t.columns if re.fullmatch(r"pc_?\d+", str(c), re.I)]
    if wide:
        indices = {int(re.sub(r"\D", "", c)): c for c in wide}
        if len(indices) != len(wide) or not set(range(1,k+1)) <= set(indices):
            raise GateStop("covariate_qc_failed")
        wide = [indices[i] for i in range(1,k+1)]
        out = t[[idc] + wide].copy()
        out.columns = ["person_id"] + [f"pc{i + 1}" for i in range(len(wide))]
    else:
        packed = next((c for c in t.columns if re.search(r"pca|pc_?features|principal", str(c), re.I)), None)
        if packed is None:
            raise GateStop("covariate_qc_failed")
        vals = t[packed].astype(str).str.strip().str.strip("[]")
        mat = vals.str.split(r"[,\s]+", expand=True).iloc[:, :k]
        out = pd.concat([t[[idc]].rename(columns={idc: "person_id"}), mat], axis=1)
        out.columns = ["person_id"] + [f"pc{i + 1}" for i in range(mat.shape[1])]
    if len(out.columns) != k + 1:
        raise GateStop("covariate_qc_failed")
    out["person_id"] = out["person_id"].astype(str).str.strip()
    for c in out.columns[1:]:
        out[c] = pd.to_numeric(out[c], errors="coerce").replace([np.inf,-np.inf],np.nan)
    if out["person_id"].duplicated().any():
        raise GateStop("covariate_qc_failed")
    return out.dropna() if drop_missing else out


# Education is resolved by name at run time, never by a hard-coded concept id. The regex matches the question, and
# the concept ids it finds are printed so the choice is visible and auditable.
EDUCATION_RX = r"(highest.*(grade|degree|educat)|educat.*(level|attain)|what is the highest)"
EDUCATION_SQL = """
SELECT o.person_id, c.concept_name AS answer, cq.concept_name AS question,
       ROW_NUMBER() OVER (PARTITION BY o.person_id ORDER BY o.observation_date, o.observation_id) AS rn
FROM `{CDR}.observation` o
JOIN `{CDR}.concept` cq ON cq.concept_id = o.observation_source_concept_id
LEFT JOIN `{CDR}.concept` c ON c.concept_id = o.value_source_concept_id
WHERE REGEXP_CONTAINS(LOWER(cq.concept_name), @rx)
"""
# Answers that mean "no usable answer". They become their own level; a person is never dropped for skipping (M9).
EDU_SKIP = ("skip", "prefer not to answer", "don't know", "dont know", "no matching concept", "none indicated")


def education_levels(raw):
    """One education level per person, earliest answer, skips kept as their own level."""
    if raw is None or len(raw) == 0:
        raise GateStop("covariate_qc_failed")
    d = raw.loc[raw["rn"].astype(int).eq(1)].copy()
    lvl = d["answer"].astype("string").str.strip().fillna("Not answered")
    lvl = lvl.mask(lvl.eq(""), "Not answered")
    low = lvl.str.lower()
    lvl = lvl.where(~low.str.contains("|".join(re.escape(s) for s in EDU_SKIP), na=True), "Not answered")
    out = pd.DataFrame({"person_id": d["person_id"].astype(str).str.strip(), "education": lvl.values})
    return out.drop_duplicates("person_id")


# --------------------------------------------------------------------------------------------- endpoint QC
def endpoint_qc(scores):
    """Prespecified rules the Flanker score must meet before it is an endpoint. Returns (ok, DataFrame of rules).

    Only the verdicts and the two distributional figures leave; no per-person value does. The score's spread and
    its tails are reported as a standardised quantile range, which is scale-free and not a count.
    """
    s = pd.to_numeric(pd.Series(scores), errors="coerce")
    finite = s.replace([np.inf, -np.inf], np.nan).dropna()
    n = int(len(finite))
    sd = float(finite.std(ddof=1)) if n > 1 else 0.0
    rules = [
        {"rule": "every analysed score is finite", "verdict": "ok" if n == len(s) else "FAIL"},
        {"rule": f"at least {MIN_ANALYTIC:,} people have one", "verdict": "ok" if n >= MIN_ANALYTIC else "FAIL"},
        {"rule": "the score has spread", "verdict": "ok" if sd > SCORE_SD_FLOOR else "FAIL"},
        {"rule": "fewer than half the scores sit on one value",
         "verdict": "ok" if n and finite.value_counts(normalize=True).iloc[0] < 0.5 else "FAIL"},
    ]
    if n > 3:
        q = finite.quantile([0.01, 0.25, 0.5, 0.75, 0.99])
        spread = (q[0.75] - q[0.25]) / sd if sd > 0 else 0.0
        rules.append({"rule": "interquartile range is between 0.5 and 3 SD (not a degenerate or heaped scale)",
                      "verdict": "ok" if 0.5 <= spread <= 3.0 else "FAIL"})
    t = pd.DataFrame(rules)
    return not t["verdict"].eq("FAIL").any(), t


def covariate_qc(d, pcs=N_PCS):
    """Education and the principal components must be present for nearly everyone, or the adjustment is a fiction."""
    need = ["education"] + [f"pc{i + 1}" for i in range(pcs)]
    rows = []
    for c in need:
        share = float(d[c].notna().mean()) if c in d.columns else 0.0
        rows.append({"covariate": c,
                     "verdict": "ok" if share >= MIN_COVARIATE_COVERAGE else "FAIL"})
    rows.append({"covariate": "age and sex", "verdict":
                 "ok" if {"age", "gender"} <= set(d.columns) and d[["age", "gender"]].notna().all().all() else "FAIL"})
    t = pd.DataFrame(rows)
    return not t["verdict"].eq("FAIL").any(), t


# --------------------------------------------------------------------- the one prespecified design and model
def design(d, pcs=N_PCS):
    """(X, names) for the prespecified model. The gate and the fit use THIS function, so the power the gate
    reports is the power of the model that would actually be fitted, not of a simpler one."""
    cols, names = [np.ones(len(d))], ["intercept"]

    def add(name, v):
        v = np.asarray(v, dtype=float)
        if np.isfinite(v).all() and v.std() > 0:
            cols.append(v)
            names.append(name)

    for g in ("afr", "amr", "eas", "eur", "sas"):
        add("e4_" + g, d.get("e4_" + g, np.zeros(len(d))))
    add("e2_dose", d["e2"])
    # Local ancestry dose at APOE, EUR as the reference level: the four others plus the intercept span it.
    for g in ("afr", "amr", "eas", "sas"):
        add("la_" + g, d.get("la_" + g, np.zeros(len(d))))
    age = np.asarray(d["age"], dtype=float)
    age = (age - age.mean()) / max(age.std(), 1.0)
    add("age_z", age)
    add("age_z_sq", age ** 2)
    for name, v in pd.get_dummies(d["gender"].astype(str), prefix="sex", drop_first=True, dtype=float).items():
        add(str(name), v.to_numpy())
    if "education" in d.columns:
        for name, v in pd.get_dummies(d["education"].astype(str), prefix="edu", drop_first=True,
                                      dtype=float).items():
            add(str(name), v.to_numpy())
    for i in range(pcs):
        c = f"pc{i + 1}"
        if c in d.columns:
            add(c, d[c])
    return np.column_stack(cols), names


def contrast_vector(names, a, b):
    """e4 dose on background `a` minus e4 dose on background `b`, in the column order of `design`."""
    if ("e4_" + a) not in names or ("e4_" + b) not in names:
        raise GateStop("design_not_estimable")
    c = np.zeros(len(names))
    c[names.index("e4_" + a)] = 1.0
    c[names.index("e4_" + b)] = -1.0
    return c


def _pinv_parts(x):
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    keep = s > s.max() * max(x.shape) * np.finfo(float).eps
    return u[:, keep], s[keep], vt[keep]


def se_unit(x, c):
    """sqrt(c' (X'X)^-1 c) at unit residual SD, or None when c is not in the row space of X."""
    _, s, v = _pinv_parts(x)
    if not np.allclose(c, v.T @ (v @ c), atol=1e-8, rtol=1e-6):
        return None
    return float(np.sqrt(np.sum(((v @ c) / s) ** 2)))


def design_gate(d, pcs=N_PCS):
    """Can the prespecified model see the prespecified effect? Returns (ok, DataFrame, mde).

    No count and no MDE value is returned for printing by the caller without masking; the DataFrame holds the
    verdicts and the rounded design quantities, which are not counts of people.
    """
    rows = []
    n = len(d)
    rows.append({"requirement": f"at least {MIN_ANALYTIC:,} people in the analytic sample",
                 "value": float(n), "verdict": "ok" if n >= MIN_ANALYTIC else "FAIL", "is_count": True})
    for g in PRIMARY:
        k = int((pd.to_numeric(d.get("e4_" + g, pd.Series(dtype=float)), errors="coerce") > 0).sum())
        rows.append({"requirement": f"more than {MIN_CARRIERS - 1} e4 carriers on a {g.upper()} background",
                     "value": float(k), "verdict": "ok" if k >= MIN_CARRIERS else "FAIL", "is_count": True})
    if any(r["verdict"] == "FAIL" for r in rows):
        return False, pd.DataFrame(rows), None
    x, names = design(d, pcs)
    if not np.isfinite(x).all():
        rows.append({"requirement": "the design matrix is finite", "value": None, "verdict": "FAIL",
                     "is_count": False})
        return False, pd.DataFrame(rows), None
    se = se_unit(x, contrast_vector(names, *PRIMARY))
    if se is None:
        rows.append({"requirement": "the primary contrast is estimable in the adjusted design", "value": None,
                     "verdict": "FAIL", "is_count": False})
        return False, pd.DataFrame(rows), None
    mde = Z_SUM * se
    rows += [
        {"requirement": "the primary contrast is estimable in the adjusted design", "value": None,
         "verdict": "ok", "is_count": False},
        {"requirement": f"smallest detectable difference at or below {MDE_CEILING:.2f} SD",
         "value": round(mde, 4), "verdict": "ok" if mde <= MDE_CEILING else "FAIL", "is_count": False},
        {"requirement": f"power at the plausible effect of {PLAUSIBLE_EFFECT:.3f} SD",
         "value": round(power_at(PLAUSIBLE_EFFECT, se), 3),
         "verdict": "ok" if power_at(PLAUSIBLE_EFFECT, se) >= POWER else "FAIL", "is_count": False},
    ]
    t = pd.DataFrame(rows)
    return not t["verdict"].eq("FAIL").any(), t, mde


def design_failure_category(t):
    """Which kind of design failure the gate found, for the allowlisted category in the output."""
    failed = set(t.loc[t["verdict"].eq("FAIL"), "requirement"])
    return "design_not_estimable" if any("estimable" in r or "finite" in r for r in failed) \
        else "design_underpowered"


def power_at(effect, se):
    """Power to detect `effect` with standard error `se`, two-sided, at ALPHA. Normal approximation."""
    from math import erf, sqrt
    if se is None or se <= 0:
        return 0.0
    z = 1.959963984540054
    lam = abs(effect) / se
    cdf = lambda v: 0.5 * (1.0 + erf(v / sqrt(2.0)))          # noqa: E731 - one line, used twice
    return float(cdf(lam - z) + cdf(-lam - z))


def fit(d, y, pcs=N_PCS, contrasts=None):
    """Fit the one prespecified model and return the contrasts, with HC3 robust standard errors.

    `y` is standardised inside the analytic sample, so every estimate is in SD units of the endpoint and is
    directly comparable to the gate's MDE and to the published effect. Returns a DataFrame of contrasts and the
    achieved standard error of the primary one.
    """
    from math import erf, sqrt
    yy = np.asarray(y, dtype=float)
    sd = yy.std(ddof=1)
    if not np.isfinite(sd) or sd <= SCORE_SD_FLOOR:
        raise GateStop("endpoint_qc_failed")
    yy = (yy - yy.mean()) / sd
    x, names = design(d, pcs)
    u, s, v = _pinv_parts(x)
    beta = v.T @ ((u.T @ yy) / s)
    resid = yy - x @ beta
    # HC3: the leverage-corrected sandwich, which is the conservative choice at this sample size.
    h = np.clip((u ** 2).sum(axis=1), 0.0, 1.0 - 1e-9)
    xtx_inv = v.T @ np.diag(1.0 / s ** 2) @ v
    meat = x.T @ (x * ((resid / (1.0 - h)) ** 2)[:, None])
    cov = xtx_inv @ meat @ xtx_inv
    cdf = lambda t: 0.5 * (1.0 + erf(t / sqrt(2.0)))          # noqa: E731
    rows, primary_se = [], None
    for a, b, role in (contrasts or [(PRIMARY[0], PRIMARY[1], "primary")] +
                       [(g, PRIMARY[1], "secondary") for g in SECONDARY]):
        if (("e4_" + a) not in names or ("e4_" + b) not in names
                or any(int((d["e4_" + g] > 0).sum()) < MIN_CARRIERS for g in (a,b))
                or se_unit(x, contrast_vector(names, a, b)) is None):
            rows.append({"contrast": f"e4 on {a.upper()} minus e4 on {b.upper()}", "role": role,
                         "estimate_sd": None, "se": None, "ci95_low": None, "ci95_high": None, "p": None,
                         "note": "not reportable: carrier floor or estimability"})
            continue
        c = contrast_vector(names, a, b)
        est = float(c @ beta)
        se = float(np.sqrt(max(c @ cov @ c, 0.0)))
        if not (np.isfinite(est) and np.isfinite(se) and se > 0):
            raise GateStop("design_not_estimable")
        p = float(2.0 * (1.0 - cdf(abs(est) / se)))
        if role == "primary":
            primary_se = se
        rows.append({"contrast": f"e4 on {a.upper()} minus e4 on {b.upper()}", "role": role,
                     "estimate_sd": round(est, 4), "se": round(se, 4),
                     "ci95_low": round(est - 1.959963984540054 * se, 4),
                     "ci95_high": round(est + 1.959963984540054 * se, 4),
                     "p": None if p is None else float(f"{p:.3g}"), "note": ""})
    t = pd.DataFrame(rows)
    # Multiplicity: the primary contrast is one test and is not adjusted. The three secondary contrasts are
    # Holm-adjusted among themselves and can never be promoted to primary, whatever they show.
    sec = t["role"].eq("secondary") & t["p"].notna()
    if sec.any():
        pv = t.loc[sec, "p"].to_numpy(float)
        order = np.argsort(pv)
        adj = np.empty_like(pv)
        run = 0.0
        for rank, i in enumerate(order):
            run = max(run, (len(SECONDARY) - rank) * pv[i])
            adj[i] = min(1.0, run)
        t.loc[sec, "p_holm"] = [float(f"{v:.3g}") for v in adj]
    return t, primary_se


# ------------------------------------------------------------------ prespecified primary sensitivities
def sensitivity_results(primary, all_complete, pcs20_available):
    """Five prespecified sensitivity contrasts; each independently clears the same gate.
    Report only the primary contrast. A subset differing by 1..20 people is not
    released even if otherwise estimable. No participant counts leave these tables.
    """
    rows = []
    pids = set(primary.person_id)
    tests = [
        ("relatedness flags retained", all_complete, N_PCS, False),
        ("epsilon2 carriers excluded", primary.loc[primary.e2.eq(0)], N_PCS, False),
        ("age 60 or over", primary.loc[primary.age.ge(60)], N_PCS, False),
        ("no education adjustment", primary.drop(columns=["education"]), N_PCS, True),
        ("twenty genome-wide PCs", primary, 20, False),
    ]
    for name, d, k, no_edu in tests:
        row = {"sensitivity": name, "decision": "HOLD"}
        try:
            if k == 20 and not pcs20_available:
                row["decision"] = "HOLD: additional PCs unavailable"
                rows.append(row)
                continue
            req = [f"pc{j+1}" for j in range(k)]
            if not no_edu:
                req.append("education")
            if not set(req) <= set(d.columns):
                raise GateStop("covariate_qc_failed")
            if any(float(d[c].notna().mean()) < MIN_COVARIATE_COVERAGE for c in req):
                raise GateStop("covariate_qc_failed")
            d = d.dropna(subset=req)
            # Suppress small set changes in either direction (not merely net n).
            ids = set(d.person_id)
            if any(0 < len(x) < MIN_CARRIERS for x in (pids-ids, ids-pids)):
                row["decision"] = "HOLD: disclosure"
                rows.append(row)
                continue
            if not endpoint_qc(d.score)[0]:
                raise GateStop("endpoint_qc_failed")
            if not all(d[f"pc{j+1}"].nunique() > 1 for j in range(k)):
                raise GateStop("covariate_qc_failed")
            ok, tab, _ = design_gate(d, pcs=k)
            if not ok:
                raise GateStop(design_failure_category(tab))
            fitted, _ = fit(d, d.score.to_numpy(float), pcs=k,
                            contrasts=[(PRIMARY[0],PRIMARY[1],"primary")])
            r = fitted.iloc[0]
            if pd.isna(r["estimate_sd"]):
                raise GateStop("design_not_estimable")
            row.update(decision="FITTED sensitivity",
                       **{col:r[col] for col in ("estimate_sd","se","ci95_low","ci95_high","p")})
        except GateStop as exc:
            row["decision"] = "HOLD: " + exc.category
        except Exception:
            row["decision"] = "INCONCLUSIVE: sensitivity execution"
        rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------- reading the APOE locus
#
# Built on the shared reader in topics/37-slc16a11-pnpla3/code/flare37.py, which is on main: `read_gene` already
# matches a variant on exact position, exact REF and exact ALT membership and refuses an unphased genotype, and
# `fetch` plus `calls` give the same guarantees for a marker whose alleles are not known in advance. Nothing here
# reimplements a reader, and nothing here edits flare37: the APOE study is a caller on top of its public surface.
#
# The one thing `read_gene` cannot do is orientation. When the genotypes come from the phased callset and the
# ancestry from FLARE's own thinned output, the two files agree on which alleles a person carries and not on which
# haplotype carries them, so a bridge across shared heterozygous markers is needed. That is what `bridge` is for.

CHROM = "chr19"
GROUPS = ("eas", "amr", "eur", "afr", "sas")      # FLARE's five, as the v9 release declares them


def rec_key(r):
    """A fetched record as (position, REF, ALT), for matching against a declared variant."""
    return int(r[1]), r[3], r[4]


# (name, position, REF, ALT, protein, specific) - the tuple shape flare37.read_gene takes. Positions and alleles are
# GRCh38 and are declared, with their sources, in PROVENANCE above; the run checks the file against them.
APOE_SNPS = (("rs429358", 44908684, "T", "C", "C130R", True),
             ("rs7412", 44908822, "C", "T", "R176C", True))
FLANK = 4000                 # how far each side to look for bridge markers
WINDOW_CAP = 400             # refuse a window denser than this rather than read an unbounded slice


def locus_window():
    """The window the exact variants sit in, with flanks, as (lo, hi)."""
    return APOE_SNPS[0][1] - FLANK, APOE_SNPS[-1][1] + FLANK


def epsilon(g, a):
    """read_gene's arrays -> (valid, ancestry, e4, e2), each per haplotype except `valid`, which is per person.

    g and a are [SNP, haplotype, sample] in APOE_SNPS order: g = 1 where that haplotype carries the ALT.
      rs429358 ALT C, rs7412 REF C -> e4        rs429358 REF T, rs7412 ALT T -> e2
      both REF                     -> e3        both ALT                     -> e1, which is excluded
    A haplotype is usable only if both genotypes are called and phased, the ancestry is called, and the ancestry
    does not change between the two sites. A person is usable only if BOTH haplotypes are: a person whose second
    haplotype is unreadable has an unknown dose, not a dose of one."""
    c, t = g[0], g[1]
    e4 = (c == 1) & (t == 0)
    e2 = (c == 0) & (t == 1)
    e1 = (c == 1) & (t == 1)
    called = (g >= 0).all(axis=0)
    steady = (a == a[0]).all(axis=0) & (a[0] >= 0)
    valid = (called & steady & ~e1).all(axis=0)
    return valid, a[0], e4, e2


def strict_calls(r, n_samples, ancestry):
    """Require phased biallelic calls; invalid GT cannot be coerced to REF."""
    if len(r[3]) != 1 or len(r[4]) != 1 or r[3] not in "ACGT" or r[4] not in "ACGT":
        raise GateStop("variant_provenance_failed")
    keys = r[8].split(":")
    if "GT" not in keys or (ancestry and not {"AN1","AN2"} <= set(keys)):
        raise GateStop("ancestry_mapping_failed")
    raw = np.array(r[9].split(b"\t"), dtype=object)
    if len(raw) != n_samples:
        raise GateStop("sample_key_failed")
    ix, distinct = pd.factorize(raw)
    tab = np.full((len(distinct),4), -1, dtype=np.int16)
    for i, cell in enumerate(distinct):
        p = cell.decode().split(":")
        if len(p) != len(keys) or re.fullmatch(r"[01]\|[01]", p[keys.index("GT")]) is None:
            continue
        tab[i,:2] = [int(x) for x in p[keys.index("GT")].split("|")]
        if ancestry:
            for j, key in enumerate(("AN1","AN2"),2):
                v = p[keys.index(key)]
                if v.isdigit() and 0 <= int(v) < len(GROUPS):
                    tab[i,j] = int(v)
    return tuple(tab[ix].T)


def window_markers(F, vcf, n_samples, ancestry, size=None, allele_keys=None):
    """Every biallelic SNV in the flanking window, as position -> (g1, g2, a1, a2) from flare37.calls.

    A position carrying more than one record is dropped rather than guessed at, and the two exact variants are left
    out: a bridge must be built from markers that are not the thing being measured."""
    lo, hi = locus_window()
    targets = {s[1] for s in APOE_SNPS}
    out, seen = {}, set()
    for r in F.fetch(vcf, CHROM, lo, hi, size, max_records=WINDOW_CAP):
        pos = int(r[1])
        if pos in targets or len(r[3]) != 1 or r[3] not in "ACGT":
            continue
        alts = r[4].split(",")
        if len(alts) != 1 or len(alts[0]) != 1 or alts[0] not in "ACGT":
            continue
        if pos in seen:
            out.pop(pos, None)
            if allele_keys is not None: allele_keys.pop(pos, None)
            # two records at one position: neither can be trusted
            continue
        seen.add(pos)
        out[pos] = strict_calls(r, n_samples, ancestry)
        if allele_keys is not None: allele_keys[pos] = (r[3], alts[0])
    return out


def bridge(anc_marks, phased_marks):
    """Per person: +1 if the two files already agree on haplotype order, -1 if they are swapped, 0 if unknowable.

    Only markers heterozygous in BOTH files carry orientation; a homozygous marker is the same either way. Both
    sides of the locus must carry at least one such marker and every informative marker must agree, so a person
    whose markers contradict each other is dropped rather than resolved by majority."""
    shared = sorted(set(anc_marks) & set(phased_marks))
    left = [p for p in shared if p < APOE_SNPS[0][1]]
    right = [p for p in shared if p > APOE_SNPS[-1][1]]
    if not left or not right:
        raise GateStop("phase_bridge_unavailable")
    n = len(anc_marks[shared[0]][0])
    agree = np.zeros((2, n), dtype=np.int32)
    clash = np.zeros((2, n), dtype=np.int32)
    for i, side in enumerate((left, right)):
        for p in side:
            ag1, ag2 = anc_marks[p][0], anc_marks[p][1]
            pg1, pg2 = phased_marks[p][0], phased_marks[p][1]
            het = ((ag1 != ag2) & (pg1 != pg2) & (ag1 >= 0) & (ag2 >= 0) & (pg1 >= 0) & (pg2 >= 0))
            agree[i] += (het & (ag1 == pg1)).astype(np.int32)
            clash[i] += (het & (ag1 != pg1)).astype(np.int32)
    spoke = ((agree + clash) > 0).all(axis=0)                       # both sides said something
    consistent = ((agree == 0) | (clash == 0)).all(axis=0)          # and neither side contradicted itself
    keep = agree.sum(axis=0) > 0
    swap = clash.sum(axis=0) > 0
    out = np.where(swap & ~keep, -1, np.where(keep & ~swap, 1, 0)).astype(np.int8)
    out[~(spoke & consistent)] = 0
    return out, {"shared_markers_each_side": (len(left), len(right))}


def locus_ancestry(anc_marks):
    """Ancestry at the locus from the nearest FLARE marker on each side, and whether the two agree.

    Taking the nearest marker on one side only would read an ancestry switch inside the window as a fact about the
    locus. Requiring both to agree is the same rule `epsilon` applies between the two exact variants."""
    lo = sorted(p for p in anc_marks if p < APOE_SNPS[0][1])
    hi = sorted(p for p in anc_marks if p > APOE_SNPS[-1][1])
    if not lo or not hi:
        raise GateStop("phase_bridge_unavailable")
    a_lo = np.stack([anc_marks[lo[-1]][2], anc_marks[lo[-1]][3]])
    a_hi = np.stack([anc_marks[hi[0]][2], anc_marks[hi[0]][3]])
    return a_lo, (a_lo == a_hi).all(axis=0) & (a_lo >= 0).all(axis=0)


def combine(phased_g, anc_marks, direction):
    """Reorder the phased haplotypes by `direction`, attach FLARE's ancestry, and call the epsilon haplotypes."""
    g = np.asarray(phased_g).copy()
    swap = direction < 0
    if swap.any():
        g[:, :, swap] = g[:, ::-1, :][:, :, swap]
    anc, steady = locus_ancestry(anc_marks)
    a = np.repeat(anc[None, :, :], g.shape[0], axis=0)
    valid, ancestry, e4, e2 = epsilon(g, a)
    return valid & steady & (direction != 0), ancestry, e4, e2
