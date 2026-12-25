"""Reading All of Us v9 local ancestry without a cluster.

The release ships per-chromosome bgzipped VCFs of FLARE calls - chr1 alone is 121 GiB - next to a tabix index of
about 110 KB. The index is the whole reason a counting cell can touch this at all: a gene's window is a few thousand
bases of tens of millions, so a range query reads that window's bytes instead of the file. Nothing here copies,
downloads or scans a whole chromosome, and nothing here needs Hail or Dataproc.

The release's own `readme.txt` and `ancestry_groups.tsv` are read at run time. Their contents are not hard-coded:
`reference/AOU_V9_LOCAL_ANCESTRY.md` records what one reading said, as a record, and this module trusts the files.

Sample IDs are participant-level data. They stay in memory, are never written to a run folder, and are never
printed. Only counts leave this module, and they go through aou_core's masking like every other count.
"""
import gzip
import io
import os
import re
import shutil
import subprocess
from pathlib import Path

import pandas as pd

import aou_core as C

# The folder a release keeps its local ancestry in, and the two subfolders inside it. Matched, not assumed: the
# release nests its own version inside the asset folder, so the version directory is found rather than named.
RELEASE_DIR = "local_ancestry_inference"
MOUNT_ROOT = "~/workspace"          # where Workbench mounts a bucket resource, one directory per resource id
# Where a release keeps its auxiliary data, relative to a mounted resource. These are looked up directly, one
# `exists()` each, and NEVER searched for: a mounted bucket is a gcsfuse filesystem over hundreds of thousands of
# per-participant files, and a recursive glob over one walks all of them. An earlier version of this module did
# exactly that and a run stopped dead on 2026-12-25 while it tried. If the release moves, add its path here or
# pass LA_RELEASE: both are cheap, and neither walks anything.
AUX_PATHS = ("wgs/short_read/snpindel/aux", "v9/wgs/short_read/snpindel/aux", "v8/wgs/short_read/snpindel/aux",
             "v7/wgs/short_read/snpindel/aux", "wgs/short_read/aux", "aux", "")
TABIX_MISSING = ("tabix is not on PATH. It ships with htslib; in a Workbench terminal `pip install pysam` also "
                 "provides `tabix` under the same environment. Without it this cell cannot slice the VCF, and the "
                 "study's exposure cannot be read without copying 121 GiB, which it must not do.")


def _run(cmd, timeout=300):
    """A metadata or range command, with its stderr kept for the message. Patched in tests."""
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError(f"{cmd[0]} failed: {(r.stderr or r.stdout).strip()[:300]}")
    return r.stdout


def find_release(mount_root=MOUNT_ROOT):
    """The local-ancestry release as a mounted folder, or None. Returns the version directory itself - the one that
    holds local/, global/, ancestry_groups.tsv and sample_ids.txt - because the release nests its version again.

    A path given by the notebook (LA_RELEASE, which the runner puts in CFG) wins over the search, so a release in a
    place this code does not know about can still be read without editing the repo. A given path that does not hold
    ancestry_groups.tsv is a mistake worth stopping on, not something to quietly search past."""
    given = str(C.CFG.get("la_release") or "").strip()
    if given:
        p = Path(os.path.expanduser(given))
        if not (p / "ancestry_groups.tsv").exists():
            raise SystemExit(f"STOPPED: LA_RELEASE is {p}, which holds no ancestry_groups.tsv. Point it at the "
                             "version directory of the release - the folder with local/, global/, sample_ids.txt "
                             "and ancestry_groups.tsv in it - or set it to \"\" and let the search find it.")
        C.CFG["la_release_source"] = "given by LA_RELEASE"
        return p
    root = Path(os.path.expanduser(str(C.CFG.get("mount_root") or mount_root)))
    if not root.is_dir():
        return None
    for resource in sorted(p for p in root.iterdir() if p.is_dir()):
        for rel in AUX_PATHS:
            asset = (resource / rel / RELEASE_DIR) if rel else (resource / RELEASE_DIR)
            # Some layouts keep the files directly in the asset folder, with no version directory below it.
            if (asset / "ancestry_groups.tsv").exists():
                C.CFG["la_release_source"] = f"{resource.name}/{rel}, with no version directory" if rel else \
                    f"{resource.name}, with no version directory"
                return asset
            if not asset.is_dir():
                continue
            # One level of version directory, listed - not walked. A release nests its own version here.
            for ver in sorted((p for p in asset.iterdir() if p.is_dir()), reverse=True):
                if (ver / "ancestry_groups.tsv").exists():
                    C.CFG["la_release_source"] = f"{resource.name}/{rel}/{RELEASE_DIR}/{ver.name} on the mount"
                    return ver
    return None


def groups(release):
    """The ancestry codes in the order the VCF uses them, read from the release's own table. The index column is
    what FLARE's per-haplotype fields hold, so the mapping has to come from here and never from a constant."""
    t = pd.read_csv(Path(release) / "ancestry_groups.tsv", sep="\t", dtype=str).fillna("")
    idx = [c for c in t.columns if re.search(r"index", c, re.I)]
    code = [c for c in t.columns if re.search(r"code", c, re.I)]
    name = [c for c in t.columns if re.search(r"name|label|descr", c, re.I)]
    if not (idx and code):
        raise SystemExit(f"STOPPED: {release}/ancestry_groups.tsv has columns {list(t.columns)}, with no index and "
                         "code column to read the ancestry order from.")
    t = t.rename(columns={idx[0]: "vcf_index", code[0]: "code"})
    t["vcf_index"] = pd.to_numeric(t["vcf_index"], errors="coerce").astype("Int64")
    t["name"] = t[name[0]] if name else t["code"]
    return t[["vcf_index", "code", "name"]].dropna(subset=["vcf_index"]).sort_values("vcf_index")


def cohort_size(release):
    """How many samples the release covers, counted from sample_ids.txt. The IDs themselves are not returned: a
    count is all any table of ours prints, and the file is participant-level."""
    p = Path(release) / "sample_ids.txt"
    if not p.exists():
        return None
    n = 0
    with io.open(p, "r", errors="ignore") as fh:
        for line in fh:
            if line.strip():
                n += 1
    return n


def sample_order(release):
    """The sample IDs, in file order, for joining a slice's columns to people. Kept in memory only."""
    p = Path(release) / "sample_ids.txt"
    if not p.exists():
        return []
    with io.open(p, "r", errors="ignore") as fh:
        return [ln.strip() for ln in fh if ln.strip()]


def chrom_file(release, contig):
    """The local-ancestry VCF for one chromosome, and its index, whichever spelling the release uses for the
    chromosome. None when the file or its index is absent - without the index this module will not read the file."""
    d = Path(release) / "local"
    if not d.is_dir():
        return None
    want = re.sub(r"^chr", "", str(contig), flags=re.I)
    for f in sorted(d.glob("*.vcf.gz")) + sorted(d.glob("*.vcf.bgz")):
        stem = re.sub(r"^chr", "", f.name.split(".")[0], flags=re.I)
        if stem.lower() == want.lower():
            return f if (f.with_suffix(f.suffix + ".tbi").exists() or
                         f.with_suffix(f.suffix + ".csi").exists()) else None
    return None


def contigs(vcf):
    """The chromosome names the index itself holds, so a region is asked for in the file's own spelling."""
    return [c.strip() for c in _run(["tabix", "-l", str(vcf)]).splitlines() if c.strip()]


def slice_region(vcf, contig, start, end, max_records=5000):
    """The VCF records over one window, as text lines. This is the only read of the big file, and it reads the
    window's bytes. A window wider than a gene is a mistake, not an optimisation, so the record count is capped."""
    if shutil.which("tabix") is None:
        raise SystemExit(f"STOPPED: {TABIX_MISSING}")
    names = contigs(vcf)
    spelled = next((c for c in names if re.sub(r"^chr", "", c, flags=re.I).lower() ==
                    re.sub(r"^chr", "", str(contig), flags=re.I).lower()), None)
    if spelled is None:
        raise SystemExit(f"STOPPED: the index of {Path(vcf).name} holds {names[:5]} and nothing matching {contig}.")
    out = _run(["tabix", str(vcf), f"{spelled}:{int(start)}-{int(end)}"]).splitlines()
    if len(out) > max_records:
        raise SystemExit(f"STOPPED: {spelled}:{start}-{end} returned {len(out)} records, over the {max_records} cap. "
                         "Narrow the window: this cell reads a gene, not a region.")
    return out


def header(vcf, lines=400):
    """The VCF's own header, for the FORMAT keys. Read from the file's start, not guessed."""
    return [ln for ln in _run(["tabix", "-H", str(vcf)]).splitlines()][:lines]


def format_keys(head):
    """Which per-sample FORMAT fields this release writes, from its header's ##FORMAT lines."""
    return [m.group(1) for ln in head for m in [re.search(r"##FORMAT=<ID=([A-Za-z0-9_.]+)", ln)] if m]


def _hap_fields(fmt_keys):
    """The two per-haplotype ancestry fields, whatever they are called. FLARE writes AN1 and AN2; the pair is read
    off the record's own FORMAT string so a renamed field stops the cell instead of being silently misread."""
    a = [k for k in fmt_keys if re.fullmatch(r"AN1|ANC1|LA1|HAP1", k, re.I)]
    b = [k for k in fmt_keys if re.fullmatch(r"AN2|ANC2|LA2|HAP2", k, re.I)]
    return (a[0] if a else None), (b[0] if b else None)


def parse_records(lines, samples, group_table, want_positions=None):
    """One row per (sample, record) with the ancestry call on each haplotype, as codes.

    `lines` are tabix's VCF records, `samples` the sample IDs in column order. The FORMAT column of each record
    says where the per-haplotype ancestry sits; this never assumes a field order. Records whose FORMAT carries no
    recognisable pair are returned with a reason instead of a call, so the cell can print why rather than count
    zero.
    """
    code = {int(r.vcf_index): str(r.code) for r in group_table.itertuples()}
    rows, skipped = [], {}
    for ln in lines:
        if not ln or ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 10:
            skipped["record has no sample columns"] = skipped.get("record has no sample columns", 0) + 1
            continue
        chrom, pos, vid, ref, alt, _qual, _flt, _info, fmt = f[:9]
        if want_positions and int(pos) not in set(int(p) for p in want_positions):
            continue
        keys = fmt.split(":")
        k1, k2 = _hap_fields(keys)
        if not (k1 and k2):
            skipped[f"FORMAT {fmt} carries no per-haplotype ancestry field"] = \
                skipped.get(f"FORMAT {fmt} carries no per-haplotype ancestry field", 0) + 1
            continue
        i1, i2 = keys.index(k1), keys.index(k2)
        gt_i = keys.index("GT") if "GT" in keys else None
        calls = f[9:]
        if samples and len(calls) != len(samples):
            skipped[f"{len(calls)} sample columns against {len(samples)} sample IDs"] = \
                skipped.get(f"{len(calls)} sample columns against {len(samples)} sample IDs", 0) + 1
            continue
        for j, cell in enumerate(calls):
            parts = cell.split(":")
            if len(parts) <= max(i1, i2):
                continue
            try:
                a1, a2 = int(parts[i1]), int(parts[i2])
            except ValueError:
                continue
            rows.append({"sample": samples[j] if samples else str(j), "contig": chrom, "position": int(pos),
                         "variant": vid, "ref": ref, "alt": alt,
                         "genotype": parts[gt_i] if gt_i is not None and len(parts) > gt_i else "",
                         "anc_hap1": code.get(a1, f"index {a1}"), "anc_hap2": code.get(a2, f"index {a2}")})
    return pd.DataFrame(rows, columns=["sample", "contig", "position", "variant", "ref", "alt", "genotype",
                                       "anc_hap1", "anc_hap2"]), skipped


def global_proportions(release, contig, samples=None):
    """One chromosome's global ancestry proportions, one row per sample. 3 MB gzipped, so this one is read whole."""
    d = Path(release) / "global"
    want = re.sub(r"^chr", "", str(contig), flags=re.I)
    hit = next((f for f in sorted(d.glob("*.gz"))
                if re.sub(r"^chr", "", f.name.split(".")[0], flags=re.I).lower() == want.lower()), None) \
        if d.is_dir() else None
    if hit is None:
        return None
    with gzip.open(hit, "rt", errors="ignore") as fh:
        t = pd.read_csv(fh, sep="\t")
    first = t.columns[0]
    t = t.rename(columns={first: "sample"})
    t["sample"] = t["sample"].astype(str)
    return t[t["sample"].isin(set(map(str, samples)))] if samples is not None else t
