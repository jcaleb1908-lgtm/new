"""notch3core.py - topic 24's rules with no BigQuery in them: the reference protein, the strict variant parser, the
exposure classes, the reportable-proportion rule and the disclosure ledger. Everything here runs offline and is tested
by test_synthetic.py. RUN24.py is the only file that queries anything.
"""
import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

REF = Path(__file__).resolve().parent / "ref"
GENE = "NOTCH3"
# MANE Select is .7 (UniProt Q9UM47, entry version 238). Version .6 of the same transcript is in GENCODE 27: its 33
# coding segments have the same GRCh38 coordinates and it has the same protein accession, ENSP00000263388.1, so every
# amino acid has the same number. Accepted by the amendment of 2026-12-26, protocol section 14. No other version is.
ACCEPTED_TX = {"ENST00000263388": {"ENST00000263388.7", "ENST00000263388.6"}, "NM_000435": {"NM_000435.3"}}
MANE_PROTEINS = {"ENSP00000263388": "ENSP00000263388.1", "NP_000426": "NP_000426.2"}
PROTEIN_LENGTH = 2321
PROTEIN_SHA256 = "de1abe5d688aabf4a87f460e9042587a2b972609f005b01d860b95e1ad1b70a1"
# p.Arg544Cys is an established CADASIL founder variant in East Asia, and residue 544 is the single residue between
# EGFr 13 (ends 543) and EGFr 14 (starts 545): Leiden's work calls it "domain 13.5". A rule that asks only "inside a
# domain?" drops it, and with it much of the East Asian carrier group. It is the only exception, named in advance.
LINKER_EXCEPTIONS = {("R", 544, "C")}
POSITIVE_CONTROL = ("R", 1231, "C")     # 84 of the 131 carriers in Geisinger's cohort (Hack 2020): it can be the study
EAST_ASIAN_FOUNDER = ("R", 544, "C")

AA = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G", His="H", Ile="I", Leu="L", Lys="K",
          Met="M", Phe="F", Pro="P", Ser="S", Thr="T", Trp="W", Tyr="Y", Val="V")
_MISSENSE = re.compile(r"(?:([A-Z]{2,4}_?[0-9]+(?:\.[0-9]+)?):)?p\.(?:\(([A-Z][a-z]{2})([0-9]+)([A-Z][a-z]{2})\)|"
                       r"([A-Z][a-z]{2})([0-9]+)([A-Z][a-z]{2}))")
_MISSENSE_1 = re.compile(r"p\.\(?([ACDEFGHIKLMNPQRSTVWY])([0-9]+)([ACDEFGHIKLMNPQRSTVWY])\)?")
# Consequence terms that contradict "one amino acid replaced by another".
_NOT_MISSENSE = {"frameshift_variant", "stop_gained", "stop_lost", "start_lost", "splice_acceptor_variant",
                 "splice_donor_variant", "inframe_insertion", "inframe_deletion", "protein_altering_variant",
                 "transcript_ablation"}
EXPOSURE = "cysteine-altering, EGFr"
LINKER = "cysteine-altering, between EGFr"
CLASSES = [EXPOSURE, LINKER, "cysteine-altering, outside the EGFr array", "other missense", "frameshift", "stop gained",
           "synonymous", "other protein change", "no protein change", "refused: several annotations",
           "refused: another protein", "refused: consequence contradicts missense",
           "refused: reference residue is not the canonical one"]


# ------------------------------------------------------------------------------------------------- the reference
def load_reference():
    """The canonical protein and the domain table, each checked against itself. A wrong or edited file stops here."""
    lines = (REF / "Q9UM47.fasta").read_text().splitlines()
    seq = "".join(x.strip() for x in lines if not x.startswith(">"))
    if len(seq) != PROTEIN_LENGTH or hashlib.sha256(seq.encode()).hexdigest() != PROTEIN_SHA256:
        raise ValueError("the reference protein file is not canonical Q9UM47-1 (length or SHA-256 differs)")
    dom = pd.read_csv(REF / "egfr_domains.tsv", sep="\t", comment="#")
    if list(dom["egfr"]) != list(range(1, 35)) or not dom["start_aa"].iloc[1:].gt(dom["end_aa"].iloc[:-1].values).all():
        raise ValueError("the domain table is not 34 ordered, non-overlapping repeats")
    # Biology checks the coordinates: an EGF-like repeat has six cysteines. A table shifted by one residue fails.
    if any(seq[a - 1:b].count("C") != 6 for a, b in zip(dom["start_aa"], dom["end_aa"])):
        raise ValueError("a repeat does not hold exactly six cysteines: the domain table is on another numbering")
    return seq, dom


# ------------------------------------------------------------------------------ participants to leave out of everything
LISTED_FAULTY = 7       # CDR v9 Known Issue 8: All of Us asks that this many participants be removed from any analysis
ID_COLUMN = r"^(research_id|person_id|participant_id|sample_id|sample|s)$"


def parse_ids(text):
    """The ID column of a small CSV, TSV or one-column file, as text. Empty when it is unclear which column that is."""
    rows = [[c.strip().strip('"\'') for c in re.split(r"[,\t]", x)] for x in str(text).lstrip("\ufeff").splitlines()
            if x.strip()]
    if not rows:
        return []
    named = [i for i, c in enumerate(rows[0]) if re.match(ID_COLUMN, c, re.I)]
    if len(named) == 1:
        return [r[named[0]] if len(r) > named[0] else "" for r in rows[1:]]
    return [r[0] for r in rows] if not named and all(len(r) == 1 for r in rows) else []


def faulty_ids(values):
    """The listed IDs as integers, or None unless they are exactly the number of people All of Us describes."""
    s = {re.sub(r"\.0$", "", str(v).strip()) for v in values}
    good = len(s) == LISTED_FAULTY and all(re.fullmatch(r"[1-9][0-9]{0,17}", x) for x in s)
    return sorted(int(x) for x in s) if good else None


# ---------------------------------------------------------------------------------------------- transcript, protein
def transcript_status(tx):
    """'accepted', 'unversioned', 'other version' or 'other transcript' for one annotation-table transcript ID."""
    base, _, ver = str(tx or "").strip().partition(".")
    if base not in ACCEPTED_TX:
        return "other transcript"
    return "unversioned" if not ver else "accepted" if f"{base}.{ver}" in ACCEPTED_TX[base] else "other version"


def parse_protein(text):
    """(class, ref, position, alt) from ONE HGVS protein annotation, strictly.

    Only a complete match of "p.Xxx123Yyy", optionally in brackets and prefixed by its protein accession, is a
    missense. The legacy V24 cell searched inside the string, so p.Arg182CysfsTer5 read as Arg182Cys and a
    frameshift entered the exposure; and it searched several transcripts joined together, taking the first."""
    s = str(text or "").strip()
    if s in ("", "nan", "None", "null"):
        return "no protein change", None, None, None
    if s.count("p.") > 1 or re.search(r"[;,|&\s\[\]]", s):
        return "refused: several annotations", None, None, None
    body = s.split("p.", 1)[1] if "p." in s else ""
    if "fs" in body:
        return "frameshift", None, None, None
    if "=" in body:
        return "synonymous", None, None, None
    if re.fullmatch(r"\(?[A-Z]([a-z]{2})?[0-9]+(Ter|\*|X)\)?", body):
        return "stop gained", None, None, None
    one = _MISSENSE_1.fullmatch(s)
    if one:
        r, p, a = one.groups()
        return ("synonymous", None, None, None) if r == a else ("missense", r, int(p), a)
    m = _MISSENSE.fullmatch(s)
    if not m:
        return "other protein change" if body else "no protein change", None, None, None
    acc, ref, pos, alt = m.group(1), m.group(2) or m.group(5), m.group(3) or m.group(6), m.group(4) or m.group(7)
    if acc:
        base, _, version = acc.partition(".")
        if base not in MANE_PROTEINS or (version and acc != MANE_PROTEINS[base]):
            return "refused: another protein", None, None, None
    if ref not in AA or alt not in AA:
        return "other protein change", None, None, None
    if ref == alt:
        return "synonymous", None, None, None
    return "missense", AA[ref], int(pos), AA[alt]


def egfr_of(pos, dom):
    hit = dom.loc[dom["start_aa"].le(pos) & dom["end_aa"].ge(pos)]
    return (int(hit["egfr"].iloc[0]), hit["risk_tier"].iloc[0]) if len(hit) else (0, "")


def curate(raw, dom, seq):
    """raw: vid, protein, consequence, on the MANE transcript only. One row per variant, with its class.

    Two rows for one variant that disagree are refused, not resolved: there is no rule for which one is right."""
    rows = []
    for vid, g in raw.groupby("vid", sort=True):
        # The exact MANE Ensembl and RefSeq transcripts encode the same protein.
        # Compare their parsed annotation, not the accession prefix string.
        # A genuinely contradictory or missing annotation is still refused.
        parsed = {parse_protein(x) for x in g["protein"].fillna("")}
        cls, ref, pos, alt = (next(iter(parsed)) if len(parsed) == 1 else
                               ("refused: several annotations", None, None, None))
        terms = {t for x in g["consequence"].dropna() for t in re.split(r"[^a-z0-9_]+", str(x).lower()) if t}
        egfr, tier = 0, ""
        if cls == "missense" and (terms & _NOT_MISSENSE or "missense_variant" not in terms):
            cls = "refused: consequence contradicts missense"
        elif cls == "missense":
            egfr, tier = egfr_of(pos, dom)
            if not 1 <= pos <= len(seq) or seq[pos - 1] != ref:
                cls = "refused: reference residue is not the canonical one"
            elif (ref == "C") == (alt == "C"):
                cls = "other missense"
            elif egfr or (ref, pos, alt) in LINKER_EXCEPTIONS:
                cls = EXPOSURE
            elif dom["start_aa"].min() <= pos <= dom["end_aa"].max():
                cls = LINKER
            else:
                cls = "cysteine-altering, outside the EGFr array"
        rows.append((vid, cls, ref, pos, alt, egfr, tier))
    return pd.DataFrame(rows, columns=["vid", "class", "ref", "pos", "alt", "egfr", "tier"])


def reference_agreement(v, seq):
    """(share of parsed missense whose reference residue is the canonical protein's, distinct positions checked).
    Another isoform or a shift by one residue agrees at about one position in ten, so this separates cleanly."""
    m = v.loc[v["ref"].notna()]
    # One residue position contributes once. Repeated alternate variants at one
    # position must not dominate the reference-alignment gate.
    ok = pd.Series([1 <= int(p) <= len(seq) and seq[int(p) - 1] == r
                    for p, r in zip(m["pos"], m["ref"])], index=m.index, dtype=bool)
    agreement = ok.groupby(m["pos"]).all()
    return (float(agreement.mean()) if len(agreement) else 0.0), len(agreement)


# ------------------------------------------------------------------------------------------------- the estimate
def cp(x, n, level=0.95):
    """Clopper-Pearson interval."""
    a = (1 - level) / 2
    return (0.0 if x == 0 else float(beta.ppf(a, x, n - x + 1)),
            1.0 if x == n else float(beta.ppf(1 - a, x + 1, n - x)))


def min_denominator(claim=0.5, mask=20):
    """The smallest denominator at which a masked numerator (<=20) still proves 'fewer than `claim`'."""
    n = mask + 1
    while cp(mask, n)[1] >= claim:
        n += 1
    return n


# ------------------------------------------------------------------------------------------------- disclosure
class Ledger:
    """Every count of people that may be printed, in one place, as person sets.

    Counts are published in priority order. One is withheld when printing it would let a reader compute, by adding
    and subtracting printed counts, any number of 1-20 people: a set, an overlap or difference of two sets, or a
    single membership pattern. 0-20 prints as one band, because a printed zero beside a band says which it is."""

    def __init__(self, people, mask=20):
        self.ix = pd.Index(pd.unique(pd.Series(list(people))))
        self.mask, self.sets, self.order, self.shown = mask, {}, [], None

    def add(self, key, people):
        if key in self.sets:
            raise KeyError(f"{key} registered twice")
        people = pd.Index(people)
        if len(people.difference(self.ix)):
            raise ValueError(f"{key} holds people outside the ledger's universe")
        self.sets[key] = self.ix.isin(people)
        self.order.append(key)
        self.shown = None

    def n(self, key):
        """The true count. For gates and models inside the Workbench; never printed."""
        return int(self.sets[key].sum())

    def resolve(self):
        M = np.vstack([self.sets[k] for k in self.order]).astype(np.uint8)
        pat, size = np.unique(M, axis=1, return_counts=True)
        pat = pat.astype(float)
        keep = pat.any(axis=0)
        pat, size = pat[:, keep], size[keep].astype(float)
        T = [np.eye(len(size))]
        for i in range(len(pat)):
            T += [pat[i][None, :], pat[i] * pat, pat[i] * (1 - pat), (1 - pat[i]) * pat]
        T = np.unique(np.vstack(T), axis=0)
        k = T @ size
        T = T[(k >= 1) & (k <= self.mask)]
        norm = np.linalg.norm(T, axis=1)
        self.shown, vis = {}, []
        for i, key in enumerate(self.order):
            c = pat[i] @ size
            if c <= self.mask:
                self.shown[key] = f"<={self.mask}"
                continue
            trial = vis + [pat[i]]
            _, sv, vt = np.linalg.svd(np.vstack(trial), full_matrices=False)
            Q = vt[sv > 1e-9 * sv.max()]
            leak = len(T) and (np.linalg.norm(T - (T @ Q.T) @ Q, axis=1) < 1e-7 * np.maximum(norm, 1)).any()
            self.shown[key] = "withheld" if leak else f"{int(c):,}"
            if not leak:
                vis = trial
        return self.shown

    def text(self, key):
        return (self.shown or self.resolve())[key]

    def visible(self, key):
        return self.text(key)[0].isdigit()

    def proportion(self, num, den):
        """One reportable row. The recorded and the unrecorded side must both exceed 20 for an exact proportion;
        otherwise a bound that is the same whatever the hidden number is."""
        n, x = self.n(den), self.n(num)
        row = dict(numerator=self.text(num), denominator=self.text(den), percent="", ci95="", result="")
        if (self.sets[num] & ~self.sets[den]).any():
            raise ValueError(f"{num} is not nested in {den}")
        if not self.visible(den) or n <= 2 * self.mask:
            row["result"] = "not reported: denominator too small or withheld"
        elif x <= self.mask:
            row.update(ci95=f"below {100 * cp(self.mask, n)[1]:.1f}%",
                       result="bound: holds for every numerator from 0 to 20")
        elif n - x <= self.mask:
            row.update(numerator="withheld", ci95=f"above {100 * cp(n - self.mask, n)[0]:.1f}%",
                       result="bound: holds for every complement from 0 to 20")
        elif not self.visible(num):
            row["result"] = "not reported: withheld, another count would become computable"
        else:
            lo, hi = cp(x, n)
            row.update(percent=f"{100 * x / n:.1f}", ci95=f"{100 * lo:.1f}-{100 * hi:.1f}", result="exact")
        return row


def recoverable(L, prime=2_147_483_629):
    """Can the printed counts of ledger L be combined into any number of 1-20 people? Exact elimination in whole
    numbers modulo a prime: a second method, independent of the floating-point one that decided what to print."""
    vis = [i for i, k in enumerate(L.order) if L.visible(k)]
    pat, size = np.unique(np.vstack([L.sets[k] for k in L.order]).astype(np.int64), axis=1, return_counts=True)
    A, piv, row = pat[vis].copy() % prime, [], 0
    for c in range(A.shape[1]):
        hit = np.flatnonzero(A[row:, c]) if row < len(A) else []
        if not len(hit):
            continue
        A[[row, row + hit[0]]] = A[[row + hit[0], row]]
        A[row] = A[row] * pow(int(A[row, c]), -1, prime) % prime
        for k in np.flatnonzero(A[:, c]):
            if k != row:
                A[k] = (A[k] - A[k, c] * A[row]) % prime
        piv.append(c)
        row += 1
    T = np.vstack([np.vstack([p[None, :], p * pat, p * (1 - pat)]) for p in pat] + [np.eye(len(size), dtype=np.int64)])
    k = T @ size
    left = np.unique(T[(k >= 1) & (k <= L.mask)], axis=0) % prime
    for q, c in enumerate(piv):
        left = (left - left[:, [c]] * A[q]) % prime
    return bool(len(left)) and bool((left == 0).all(axis=1).any())


# ------------------------------------------------------------------------------------- the final release review
def _number(v):
    return int(v.replace(",", "")) if re.fullmatch(r"[0-9][0-9,]*", v) else None


def row_is_safe(r, mask=20):
    """Recompute one row of the estimates from its own printed text. A masked side may show only the common bound."""
    x, n, pct, ci = _number(r["numerator"]), _number(r["denominator"]), r["percent"], r["ci95"]
    if not pct and not ci:
        return True
    if n is None or n <= 2 * mask:
        return False
    if x is None:
        want = f"above {100 * cp(n - mask, n)[0]:.1f}%" if r["numerator"] == "withheld" else \
            f"below {100 * cp(mask, n)[1]:.1f}%"
        return not pct and ci == want
    lo, hi = cp(x, n)
    return mask < x < n - mask and pct == f"{100 * x / n:.1f}" and ci == f"{100 * lo:.1f}-{100 * hi:.1f}"


SMALL = re.compile(r"(?<![<=0-9,.])\b(?:[0-9]|1[0-9]|20) (?:people|persons|participants|carriers|individuals)\b")
PRIVATE = re.compile(r"person_id|research_id|/home/|gs://|Traceback|\bError:|[\w.+-]+@[\w-]+\.\w+", re.I)


def release_problems(text, tables, ledger, people, plotted, sentence, before, now, expected=None):
    """Review everything that would leave, together. Returns plain categories, never a value; empty means it may go.

    text: the rendered file. tables: tid -> the frame as rendered. people: tid -> its count columns. plotted: what the
    figure drew. sentence: the draft prose. before / now: counts released by earlier runs, and by this one."""
    bad = []
    if len(re.findall(r"^--- ", text, re.M)) != len(tables):
        bad.append("a table in the file was not reviewed")
    if PRIVATE.search(text):
        bad.append("an identifier, a path or an error message is in the text")
    if SMALL.search(text.replace("more than 20 people", "")):
        bad.append("a small count is written out in words")
    allowed = set(now.values())
    for tid, cols in people.items():
        # Bind counts to the exact reviewed cell, not merely to some allowed
        # count elsewhere in the ledger. The render must not transpose values.
        if expected is not None:
            for c in cols:
                if tables[tid][c].astype(str).tolist() != expected[tid][c].astype(str).tolist():
                    bad.append("a rendered count differs from its reviewed cell")
        for v in (str(v) for c in cols for v in tables[tid][c]):
            if not SAFE_TEXT.fullmatch(v) and not ((_number(v) or 0) > 20 and v in allowed):
                bad.append("a count of people was not cleared by the ledger")
    est = tables.get("7")
    if est is not None:
        rows = est.to_dict("records")
        if not all(row_is_safe(r) for r in rows):
            bad.append("a percentage or interval depends on a hidden count")
        drawn = [(r["analysis"], r["percent"], r["ci95"]) for r in rows if r["ci95"]]
        if plotted is not None and sorted(plotted) != sorted(drawn):
            bad.append("the figure does not equal the reviewed table")
        shown = " ".join(rows[0][c] for c in ("numerator", "denominator", "percent", "ci95"))
        fixed = {"95", "1", "2025", "20", "1231"}
        if not set(re.findall(r"[0-9][0-9,.]*[0-9]|[0-9]", sentence)) <= \
                fixed | set(re.findall(r"[0-9][0-9,.]*[0-9]|[0-9]", shown)):
            bad.append("the prose holds a number the table does not")
    elif plotted is not None or sentence:
        bad.append("a figure or prose exists without its table")
    if ledger is not None and recoverable(ledger):
        bad.append("printed counts can be combined into a small one")
    for old in before:
        if now and any(now.get(k) != v for k, v in old.items()):
            bad.append("an earlier release printed different counts, and the two could be subtracted")
    return sorted(set(bad))


SAFE_TEXT = re.compile(r"(<=20|withheld|not run|)")


def assert_safe(df, cols):
    """The last check before a table is written: a count column holds only a band, a word, or a number above 20."""
    for c in cols:
        for v in df[c].astype(str):
            if SAFE_TEXT.fullmatch(v) or (re.fullmatch(r"[0-9][0-9,]*", v) and int(v.replace(",", "")) > 20):
                continue
            raise RuntimeError(f"disclosure check: column {c} holds a value that may not be printed")
