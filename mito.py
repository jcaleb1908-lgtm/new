"""Reading the All of Us v9 mitochondrial release without a cluster.

The release keeps mitochondrial calls in <bucket>/v9/wgs/short_read/snpindel/aux/mitochondria/. The first real run
(2026-12-25) found filtered_annotated/aou_filtered_metadata.tsv (one row per person: haplogroup, mito_cn, contamination,
a NUMT false-positive tier) and an indexed VCF, plus two Hail tables. It came with no readme, so nothing here assumes a
file name: a per-person table is recognised by its header. A Hail MatrixTable is reported and left alone, because
reading one is a cluster job.

Sample IDs are participant-level. They stay in memory; only counts leave the cell, through aou_core's masking.
"""
import gzip
import os
import re
import shutil
from collections import deque
from pathlib import Path

import pandas as pd

import aou_core as C
import localanc as LA
import wbres as W

WANT = {"mito": r"^(mitochondria|mitochondrial|mito|mtdna)$", "ancestry": r"^(ancestry|ancestries)$",
        "relatedness": r"^relatedness$", "qc": r"^qc$"}
HAIL_RX = r"\.(mt|ht|vds)$"
TABLE_RX = r"\.(tsv|csv|txt)(\.(gz|bgz))?$"
VCF_RX = r"\.vcf\.(gz|bgz)$"
ID_RX = r"^(research_id|person_id|participant_id|sample_id|sample|s|entity:.*id)$"
HAP_RX = r"haplo_?(group|type)|^hap$|^hg$"
CN_RX = r"(copy_?number|mt_?dna_?cn|^mt_?cn$|^mito_?cn$|^cn$)"
MASK_RX = r"(?<![\d,.])\d{7,}(?![\d,])"     # a bare number as long as a research ID


def find_dirs(mount_root=None):
    """{'mito', 'ancestry', 'relatedness', 'qc': Path} on the mounted buckets, all four from ONE release: the last three
    are taken only from the folder that holds the mitochondrial release. The bucket keeps v7, v8 and v9 side by side,
    and the first real run paired v9 haplogroups with v7 ancestry, which silently dropped more than half the people.
    Breadth first, and it only enters folders wbres.DEEPER_RX names: ~/workspace mounts millions of files, so an
    ungated walk can take hours."""
    root = Path(os.path.expanduser(str(mount_root or C.CFG.get("mount_root") or LA.MOUNT_ROOT)))
    if not root.is_dir():
        return {}
    todo = deque((p, 1) for p in sorted(root.iterdir()) if p.is_dir())
    while todo:
        d, level = todo.popleft()
        try:
            subs = sorted(e.name for e in os.scandir(d) if e.is_dir())
        except OSError:
            continue
        if any(re.match(WANT["mito"], n, re.I) for n in subs):
            return {k: d / next(n for n in subs if re.match(rx, n, re.I)) for k, rx in WANT.items()
                    if any(re.match(rx, n, re.I) for n in subs)}
        todo.extend((d / n, level + 1) for n in subs if level < W.DEEP_DEPTH and re.match(W.DEEPER_RX, n, re.I))
    return {}


def listing(folder, depth=4, cap=2000):
    """[(relative path, kind, bytes)]. Hail tables are named and not entered: they are thousands of part files."""
    rows, todo = [], deque([(Path(folder), 1)])
    while todo and len(rows) < cap:
        d, level = todo.popleft()
        for e in sorted(os.scandir(d), key=lambda e: e.name):
            rel = str(Path(e.path).relative_to(folder))
            if e.is_dir():
                hail = bool(re.search(HAIL_RX, e.name, re.I))
                rows.append((rel, "Hail table (needs a cluster)" if hail else "folder", None))
                if not hail and level < depth:
                    todo.append((Path(e.path), level + 1))
            else:
                rows.append((rel, "file", e.stat().st_size))
    return rows


def docs(folder, files, max_lines=200):
    """The release's own readme text, with any bare number long enough to be a research ID masked."""
    out = []
    for rel, kind, size in files:
        if kind == "file" and re.search(r"(readme|\.md$)", rel, re.I) and (size or 0) < 500_000:
            text = (Path(folder) / rel).read_text(errors="ignore").splitlines()
            out += [{"file": rel, "text": re.sub(MASK_RX, "#", ln.rstrip())} for ln in text if ln.strip()]
    return out[:max_lines]


def _first_line(path):
    with (gzip.open(path, "rt", errors="ignore") if re.search(r"\.(gz|bgz)$", str(path)) else
          open(path, errors="ignore")) as fh:
        return fh.readline().rstrip("\r\n")


def _sep(line):
    return "\t" if "\t" in line or "," not in line else ","


def _read(path, **kw):
    comp = "gzip" if re.search(r"\.(gz|bgz)$", str(path)) else None
    return pd.read_csv(str(path), sep=_sep(_first_line(path)), compression=comp, dtype=str, **kw)


def headers(folder, files):
    """[(relative path, [columns])] of every delimited file. Reads one line of each and no data row."""
    out = []
    for rel, kind, _ in files:
        if kind != "file" or not re.search(TABLE_RX, rel, re.I) or re.search(r"readme", rel, re.I):
            continue
        try:
            line = _first_line(Path(folder) / rel)
        except OSError as exc:
            out.append((rel, [f"(not readable: {type(exc).__name__})"]))
            continue
        out.append((rel, line.split(_sep(line))))
    return out


def pick(cols, rx):
    return next((c for c in cols if re.search(rx, str(c).strip().lstrip("#"), re.I)), None)


def person_file(heads):
    """(relative path, id column, haplogroup column) of the per-person haplogroup table, or None."""
    for rel, cols in heads:
        i, h = pick(cols, ID_RX), pick(cols, HAP_RX)
        if i and h:
            return rel, i, h
    return None


def read_people(folder, rel, id_col, columns):
    """One row per numeric sample ID. `columns` is {new name: column in the file}; absent ones are skipped."""
    use = {v: k for k, v in columns.items() if v}
    d = _read(Path(folder) / rel, usecols=[id_col] + list(use)).rename(columns=use)
    n_rows = len(d)
    d["person_id"] = pd.to_numeric(d.pop(id_col), errors="coerce")
    d = d.dropna(subset=["person_id"]).astype({"person_id": "int64"}).drop_duplicates("person_id")
    return d.reset_index(drop=True), n_rows


def small_table(folder, value_rx, name):
    """person_id and one value column out of the first table in `folder` that has both (ancestry)."""
    if folder is None:
        return None
    for rel, cols in headers(folder, listing(folder, depth=2)):
        i, v = pick(cols, ID_RX), pick(cols, value_rx)
        if i and v and i != v:
            return read_people(folder, rel, i, {name: v})[0]
    return None


KIT_RX = r"(auto-?gen|chem[aeo]-?gen)"


def extraction_method(qc):
    """(person_id and method, [what each column of the file looked like]). The first real run picked a column by its
    name and got one with too many values to be a label, so this looks at the values: a column that names a kit wins,
    then one with 2 to 12 distinct values and a likely name. The method is None when no column qualifies."""
    seen, best = [], None
    for rel, cols in headers(qc, listing(qc, depth=2)) if qc is not None else []:
        if not re.search(r"extraction", rel, re.I):
            continue
        i = pick(cols, ID_RX)
        bare = i is None and str(cols[0]).strip().isdigit()          # a file with no header line
        if i is None and not bare:
            seen.append({"file": rel, "column": "(no column recognised as the sample ID)", "distinct_values": None})
            continue
        d = _read(Path(qc) / rel, **({"header": None} if bare else {}))
        d.columns = [str(c) for c in d.columns]
        i = "0" if bare else i
        d["person_id"] = pd.to_numeric(d[i], errors="coerce")
        d = d.dropna(subset=["person_id"]).astype({"person_id": "int64"}).drop_duplicates("person_id")
        for c in [c for c in d.columns if c not in (i, "person_id")]:
            kit = d[c].astype(str).str.extract(KIT_RX, flags=re.I)[0].str.capitalize()
            n = int(d[c].nunique())
            score = 3 if kit.notna().mean() > 0.5 else 0 if not 2 <= n <= 12 else \
                2 if re.search(r"method|extract|chemistry|kit|protocol", c, re.I) else 0
            seen.append({"file": rel, "column": c, "distinct_values": n})
            if score and (best is None or score > best[0]):
                best = (score, d[["person_id"]].assign(method=kit if score == 3 else d[c]))
    return (None if best is None else best[1]), seen


def major(h):
    """Macro-haplogroup of a PhyloTree label: L0-L6 keep their digit, HV is not H, everything else is its letter."""
    h = re.sub(r"[^A-Za-z0-9]", "", str(h or "")) if pd.notna(h) else ""
    if re.match(r"^HV", h):
        return "HV"
    if re.match(r"^L[0-6]", h):
        return h[:2]
    return h[0] if re.match(r"^[A-Z]([0-9]|$)", h) else "unassigned"


# ------------------------------------------------------------------------------------------- one variant, by index
def indexed_vcf(folder, files):
    """The first bgzipped VCF that has an index beside it."""
    names = {rel for rel, kind, _ in files if kind == "file"}
    for rel in sorted(names):
        if re.search(VCF_RX, rel, re.I) and (rel + ".tbi" in names or rel + ".csi" in names):
            return Path(folder) / rel
    return None


def _tabix(vcf, pos):
    """(sample IDs, records at one mitochondrial position), with tabix, or pysam where tabix is not installed."""
    rx = r"^(chr)?(m|mt)$"
    if shutil.which("tabix"):
        contig = next((c for c in LA.contigs(vcf) if re.match(rx, c, re.I)), None)
        head = LA._run(["tabix", "-H", str(vcf)]).splitlines()
        recs = LA._run(["tabix", str(vcf), f"{contig}:{pos}-{pos}"]).splitlines() if contig else []
    else:
        import pysam
        with pysam.TabixFile(str(vcf)) as t:
            contig = next((c for c in t.contigs if re.match(rx, c, re.I)), None)
            head = list(t.header)
            recs = list(t.fetch(contig, pos - 1, pos)) if contig else []
    cols = next((ln for ln in reversed(head) if ln.startswith("#CHROM")), "").split("\t")
    return cols[9:], recs


def carriers(vcf, pos, alt):
    """(person_id, level) for everyone with a non-zero level of one allele. Level is the heteroplasmy fraction the
    record carries; a record with none raises, because a genotype alone cannot say how much of the mtDNA is mutant."""
    samples, recs = _tabix(vcf, pos)
    rows = []
    for ln in recs:
        f = ln.rstrip("\n").split("\t")
        alts = f[4].split(",")
        if int(f[1]) != pos or alt not in alts:
            continue
        keys = f[8].split(":")
        k = next((x for x in ("HL", "VAF", "AF") if x in keys), None)
        if k is None:
            raise ValueError(f"FORMAT {f[8]} carries no heteroplasmy fraction (HL, VAF or AF)")
        if len(f) - 9 != len(samples):
            raise ValueError(f"{len(f) - 9} sample columns against {len(samples)} names in the header")
        i, a = keys.index(k), alts.index(alt)
        for s, cell in zip(samples, f[9:]):
            v = cell.split(":")
            x = v[i].split(",") if len(v) > i else []
            x = pd.to_numeric(x[a] if len(x) == len(alts) else (x[0] if x else None), errors="coerce")
            if pd.notna(x) and x > 0:
                rows.append((s, float(x)))
    d = pd.DataFrame(rows, columns=["person_id", "level"])
    d["person_id"] = pd.to_numeric(d["person_id"], errors="coerce")
    return d.dropna().astype({"person_id": "int64"})
