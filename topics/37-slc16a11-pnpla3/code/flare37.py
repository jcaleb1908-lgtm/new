"""flare37.py - reads the All of Us v9 local-ancestry files at two genes, without Hail, a cluster, tabix or pysam.

The release is one bgzipped VCF per chromosome (tens of GB) with a .tbi index beside it. The index says which bytes
hold a window, so one gene costs a few MB. FLARE writes the PHASED genotype and the ancestry of each haplotype in the
same record (GT, AN1, AN2; https://github.com/browning-lab/flare), so haplotype 1 of the genotype and haplotype 1 of
the ancestry are the same chromosome by construction. That is the alignment topic 37 was parked for.

Two ways to the bytes, tried in this order: the bucket mounted under ~/workspace, then `gcloud storage cat --range`
with the billing project (the bucket is requester-pays).

Sample IDs are participant-level. They stay in memory and are never printed from here.
"""
import io
import os
import re
import struct
import subprocess
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

# The real path in CDR v9, read off the bucket on 2026-12-24. The release nests its own version folder below it.
REL = ("wgs", "short_read", "snpindel", "aux")
LAI = "local_ancestry_inference"
# The v9 phased callset, in the same `aux` folder as the local-ancestry release: full density where FLARE's own
# output is thinned to its markers, and phased, which is what the five-SNP haplotype needs.
PHASED = "phasing/{chrom}.aou.v9.phased.filtered.vcf.bgz"
BLOCK = 4 * 1024 * 1024

# GRCh38, checked against gnomAD v4.1 on 2026-12-24 (position, alleles and protein change). The risk allele is ALT in
# all six. Protein positions follow the T2D literature (V113I ...); gnomAD's current transcript numbers them 24 lower.
SLC16A11 = [  # rs number, position, ref, risk allele, protein change, only on the five-SNP haplotype?
    ("rs75493593", 7041768, "G", "T", "P443T", True),
    ("rs75418188", 7042164, "C", "T", "G340S", True),
    ("rs13342232", 7042621, "A", "G", "L187L", False),
    ("rs13342692", 7042968, "T", "C", "D127G", False),
    ("rs117767867", 7043011, "C", "T", "V113I", True)]
PNPLA3 = [("rs738409", 43928847, "C", "G", "I148M", True)]


# ------------------------------------------------------------------------------------------------- bytes
def _gcloud(args, timeout=600):
    """One `gcloud storage` call. The data bucket is requester-pays, so every call carries the billing project:
    without it the answer is `Bucket is a requester pays bucket but no user project provided`, which is not a
    permission problem (RUTI, 2026-12-24)."""
    proj = os.environ.get("GOOGLE_CLOUD_PROJECT") or os.environ.get("GOOGLE_PROJECT")
    if not proj:
        r = subprocess.run(["gcloud", "config", "get-value", "project"], capture_output=True, text=True, timeout=60)
        proj = r.stdout.strip()
    r = subprocess.run(["gcloud", "storage", *args] + ([f"--billing-project={proj}"] if proj else []),
                       capture_output=True, timeout=timeout)
    if r.returncode != 0:
        raise OSError("gcloud storage: " + r.stderr.decode(errors="ignore").strip()[-200:])
    return r.stdout


def object_size(path):
    """Size in bytes. A read past the end of an object is an error, not an empty answer, so the end is known
    before anything is read (found against a real 17 GB VCF: HTTP 416 on the last window of the chromosome)."""
    if not str(path).startswith("gs://"):
        return os.path.getsize(path)
    out = _gcloud(["ls", "-l", str(path)]).decode(errors="ignore")
    m = re.search(r"^\s*(\d+)\s", out, re.M)
    if not m:
        raise OSError(f"no size in `gcloud storage ls -l` for {path}: {out.strip()[:120]}")
    return int(m.group(1))


def read_range(path, start, length):
    """`length` bytes from `start`, or fewer at the end of the object."""
    if str(path).startswith("gs://"):
        return _gcloud(["cat", f"--range={start}-{start + length - 1}", str(path)])
    with open(path, "rb") as fh:
        fh.seek(start)
        return fh.read(length)


def read_all(path):
    if str(path).startswith("gs://"):
        return _gcloud(["cat", str(path)])
    return Path(path).read_bytes()


def listdir(path):
    if str(path).startswith("gs://"):
        out = _gcloud(["ls", str(path).rstrip("/") + "/"]).decode().split()
        return sorted(x.rstrip("/").split("/")[-1] for x in out if x.rstrip("/") != str(path).rstrip("/"))
    return sorted(os.listdir(path))


def _bases(mount_root, uris):
    """Candidate bases, nearest first: every mounted bucket and every gs:// resource, then ONE rung inside each.

    That rung is not hypothetical. A workspace can reference the release as a GCS_BUCKET resource, in which case
    both its mount and its uri are the BUCKET ROOT and the release sits under a version folder - the v9 release is
    at `<bucket>/v9/wgs/short_read/snpindel/aux/...`, one rung below where a resource pointing at `v9/` would put
    it (workspace 37, 2026-12-25: `ls ~/workspace/vwb-aou-datasets-controlled-v9/wgs/...` is No such file or
    directory while the same path under `gs://vwb-aou-datasets-controlled/v9/` lists the chromosomes).

    One listdir per base and nothing recursive: `~/workspace` holds the data buckets, and walking one takes hours.
    """
    root = Path(mount_root).expanduser()
    bases = [str(p) for p in sorted(root.iterdir()) if p.is_dir()] if root.is_dir() else []
    bases += [str(u).rstrip("/") for u in uris if str(u).startswith("gs://")]
    for base in list(bases):
        try:                                   # a folder name, not a file: the release's rungs carry no extension
            bases += [f"{base}/{k}" for k in listdir(base) if "." not in k][:25]
        except (OSError, subprocess.SubprocessError):
            continue
    return bases


def find_aux(mount_root="~/workspace", uris=()):
    """The release's `aux` folder and its local-ancestry version folder: a mounted path when the bucket is mounted,
    otherwise a gs:// path. Only exact paths are tried, one per candidate base - a mount is never walked."""
    tried = []
    for base in _bases(mount_root, uris):
        # A resource can point at the release root, at v9/, or deeper, so each remaining tail is tried once.
        for k in range(len(REL) + 1):
            aux = "/".join([base, *REL[k:]])
            tried.append(aux)
            try:
                versions = listdir(f"{aux}/{LAI}")
            except (OSError, subprocess.SubprocessError):
                continue
            for v in reversed(versions):                 # the release nests its own version folder again
                lai = f"{aux}/{LAI}/{v}"
                try:
                    # Proved by reading, not by listing: a mount can list and still refuse to read, and that
                    # difference decides whether this cell can run at all.
                    if "." not in v and b"vcf_ancestry_index" in read_all(f"{lai}/ancestry_groups.tsv")[:200]:
                        return {"aux": aux, "lai": lai,
                                "how": "mounted folder" if not base.startswith("gs://") else
                                       "gcloud storage, through the bucket"}
                except (OSError, ValueError, subprocess.SubprocessError):
                    continue
    return {"aux": None, "lai": None, "how": f"not found under {len(tried)} exact paths"}


# ------------------------------------------------------------------------------------------------- bgzip and tabix
def _members(path, coffset, size=None):
    """Decompressed BGZF blocks from a compressed offset, in order, stopping at the end of the object."""
    end = object_size(path) if size is None else size
    buf, at = b"", coffset
    while True:
        while len(buf) < 18 or len(buf) < _bsize(buf):
            if at >= end:
                if buf:
                    raise ValueError(f"{str(path).split('/')[-1]}: the object ends inside a compressed block")
                return
            more = read_range(path, at, min(BLOCK, end - at))
            if not more:
                return
            at += len(more)
            buf += more
        view, pos = memoryview(buf), 0
        while len(buf) - pos >= 18:
            n = _bsize(view[pos:pos + 64])
            if len(buf) - pos < n:
                break
            xlen = struct.unpack_from("<H", view, pos + 10)[0]
            yield zlib.decompress(view[pos + 12 + xlen:pos + n - 8], -15)
            pos += n
        buf = bytes(view[pos:])


def _bsize(b):
    """Size of the BGZF block that starts at b[0], from its BC extra field."""
    if bytes(b[:4]) != b"\x1f\x8b\x08\x04":
        raise ValueError("not a bgzip block: the index and the file do not belong together")
    xlen = struct.unpack_from("<H", b, 10)[0]
    p = 12
    while p + 4 <= 12 + xlen:
        si, slen = bytes(b[p:p + 2]), struct.unpack_from("<H", b, p + 2)[0]
        if si == b"BC":
            return struct.unpack_from("<H", b, p + 4)[0] + 1
        p += 4 + slen
    raise ValueError("a gzip file without bgzip blocks: it cannot be read by position")


def _lines(path, voffset=0, size=None):
    """Complete text lines from a BGZF virtual offset."""
    skip, part = voffset & 0xFFFF, []
    for block in _members(path, voffset >> 16, size):
        block, skip = block[skip:], 0
        pieces = block.split(b"\n")
        part.append(pieces[0])
        for nxt in pieces[1:]:
            yield b"".join(part)
            part = [nxt]
    if part and any(part):
        yield b"".join(part)


def _tbi(path):
    raw = read_all(path)
    b = b"".join(_gunzip_all(raw))
    if b[:4] != b"TBI\x01":
        raise ValueError(f"{Path(str(path)).name} is not a tabix index")
    n_ref, *_rest, l_nm = struct.unpack_from("<8i", b, 4)
    names = b[36:36 + l_nm].split(b"\0")[:n_ref]
    p, out = 36 + l_nm, {}
    for name in names:
        bins, (n_bin,) = {}, struct.unpack_from("<i", b, p)
        p += 4
        for _ in range(n_bin):
            bin_no, n_chunk = struct.unpack_from("<Ii", b, p)
            p += 8
            bins[bin_no] = struct.unpack_from(f"<{2 * n_chunk}Q", b, p)[::2]      # chunk starts are all we need
            p += 16 * n_chunk
        (n_intv,) = struct.unpack_from("<i", b, p)
        lin = struct.unpack_from(f"<{n_intv}Q", b, p + 4)
        p += 4 + 8 * n_intv
        out[name.decode()] = (bins, lin)
    return out


def _gunzip_all(raw):
    while raw:
        d = zlib.decompressobj(31)
        yield d.decompress(raw)
        raw = d.unused_data


def _start(index, beg0, end0):
    """The virtual offset to start reading from for a 0-based half-open window, or None when nothing overlaps it."""
    bins, lin = index
    want = [0]
    for first, shift in ((1, 26), (9, 23), (73, 20), (585, 17), (4681, 14)):
        want += range(first + (beg0 >> shift), first + ((end0 - 1) >> shift) + 1)
    starts = [s for w in want for s in bins.get(w, ())]
    if not starts or not lin:
        return None
    floor = lin[min(beg0 >> 14, len(lin) - 1)]
    # A bin's first chunk can begin long before the window; the linear index says where the window's records begin.
    return max(min(starts), floor)


def header(vcf, size=None):
    """(meta lines, sample IDs). The #CHROM line of the file itself gives the column order: sample_ids.txt has the
    same people but nothing promises the same order, and a wrong order would give everyone someone else's genotype."""
    meta = []
    for ln in _lines(vcf, 0, size):
        if ln.startswith(b"#CHROM"):
            return meta, ln.decode().split("\t")[9:]
        if not ln.startswith(b"##"):
            break
        meta.append(ln.decode(errors="ignore"))
    raise ValueError("no #CHROM line in the VCF header")


def fetch(vcf, chrom, beg, end, size=None, max_records=200):
    """VCF records with beg <= POS <= end, each as its text fields up to FORMAT plus the raw sample bytes.

    A record of this release is one line per 329,756 samples, so a window wider than a gene is a memory problem
    rather than a saving: `max_records` stops it instead of filling the kernel."""
    idx = _tbi(f"{vcf}.tbi")
    name = next((n for n in idx if n.lower().removeprefix("chr") == chrom.lower().removeprefix("chr")), None)
    if name is None:
        raise ValueError(f"{chrom} is not in the index, which holds {sorted(idx)[:4]}")
    at = _start(idx[name], beg - 1, end)
    if at is None:
        return
    size = object_size(vcf) if size is None else size
    seen = 0
    for ln in _lines(vcf, at, size):
        f = ln.split(b"\t", 9)
        if len(f) < 8 or f[0].decode() != name or int(f[1]) > end:
            return
        if int(f[1]) >= beg:
            seen += 1
            if seen > max_records:
                raise ValueError(f"{name}:{beg}-{end} holds more than {max_records} records. Narrow the window: "
                                 "this reads a gene, not a region.")
            yield [x.decode() for x in f[:9]] + [f[9] if len(f) > 9 else b""]


def gt_pairs(record, n_samples):
    """A bi-allelic record -> int8 [2, n_samples] of 0/1 per haplotype, -1 where missing, unphased or not 0/1.

    For flanking markers there is no risk allele to name, so this reads the genotype as the file writes it. A
    record with more than one ALT returns all -1: two files can split a multi-allelic site differently, and an
    allele index does not mean the same thing in both."""
    keys = record[8].split(":")
    if "GT" not in keys:
        return np.full((2, n_samples), -1, dtype=np.int8)
    ig = keys.index("GT")
    out = np.full((2, n_samples), -1, dtype=np.int8)
    if "," in record[4]:
        return out
    code, uniq = pd.factorize(np.array(record[9].split(b"\t"), dtype=object))
    if len(code) != n_samples:
        raise ValueError(f"{len(code):,} sample columns against {n_samples:,} names in the header")
    table = np.full((len(uniq), 2), -1, dtype=np.int8)
    for j, cell in enumerate(uniq):
        gt = cell.decode().rstrip("\r").split(":")[ig].split("|")
        if len(gt) == 2 and set(gt) <= {"0", "1"}:
            table[j, 0], table[j, 1] = int(gt[0]), int(gt[1])
    return table[code].T


def flank_positions(lai, chrom, lo, hi, width=200_000, n=6, max_records=900):
    """Up to n FLARE marker positions on EACH side of (lo, hi), nearest the gene first.

    The flanks are where per-sample phase continuity is tested. FLARE's own file is thinned, so a 200 kb window
    holds tens of markers rather than thousands, and only their positions are taken here - the genotypes are read
    one position at a time, from both files, by `phase_agreement`."""
    vcf = f"{lai}/local/{chrom}.anc.vcf.gz"
    size = object_size(vcf)
    up = [int(r[1]) for r in fetch(vcf, chrom, max(1, lo - width), lo - 1, size, max_records=max_records)]
    dn = [int(r[1]) for r in fetch(vcf, chrom, hi + 1, hi + width, size, max_records=max_records)]
    return sorted(up)[-n:], sorted(dn)[:n]


def phase_agreement(lai, phased_vcf, chrom, positions, samples_f=None, samples_p=None):
    """Per-sample agreement between the two files' haplotype 1, at the given positions, one point lookup each.

    A position counts for a sample only where BOTH files call it heterozygous 0/1 on the same REF and the same
    single ALT: a homozygote reads the same whichever way round the haplotypes are written, and a multi-allelic
    split is not comparable between files. Returns the FLARE sample order with per-sample agree and seen counts,
    so the caller can judge each sample instead of pooling everyone into one number."""
    fv = f"{lai}/local/{chrom}.anc.vcf.gz"
    sz_f, sz_p = object_size(fv), object_size(phased_vcf)
    sf = np.array(header(fv, sz_f)[1]) if samples_f is None else np.asarray(samples_f)
    sp = np.array(header(phased_vcf, sz_p)[1]) if samples_p is None else np.asarray(samples_p)
    who, i_f, i_p = np.intersect1d(sf, sp, return_indices=True)
    agree = np.zeros(len(who), dtype=np.int32)
    seen = np.zeros(len(who), dtype=np.int32)
    used = 0
    for pos in positions:
        rf = next(iter(fetch(fv, chrom, pos, pos, sz_f, max_records=4)), None)
        rp = next(iter(fetch(phased_vcf, chrom, pos, pos, sz_p, max_records=4)), None)
        if rf is None or rp is None or rf[3] != rp[3] or rf[4] != rp[4] or "," in rf[4]:
            continue
        gf, gp = gt_pairs(rf, len(sf))[:, i_f], gt_pairs(rp, len(sp))[:, i_p]
        het = (gf[0] != gf[1]) & (gf >= 0).all(axis=0) & (gp[0] != gp[1]) & (gp >= 0).all(axis=0)
        seen += het
        agree += het & (gf[0] == gp[0])
        used += 1
    return {"samples": who, "agree": agree, "seen": seen, "markers_used": used,
            "markers_offered": len(list(positions))}


# ------------------------------------------------------------------------------------------------- FLARE records
def ancestry_codes(lai, meta):
    """{index: code} from ancestry_groups.tsv, and whether the VCF header's own ##ANCESTRY line agrees with it."""
    t = pd.read_csv(io.BytesIO(read_all(f"{lai}/ancestry_groups.tsv")), sep="\t", dtype=str)
    codes = {int(i): c.strip().lower() for i, c in zip(t["vcf_ancestry_index"], t["ancestry_code"])}
    ln = next((m for m in meta if m.startswith("##ANCESTRY=")), None)
    if ln is None:
        return codes, None
    head = {int(i): c.lower() for c, i in re.findall(r"([A-Za-z_]+)=(\d+)", ln.split("<", 1)[-1])}
    return codes, head == codes


def calls(record, alt, n_samples, ancestry=True):
    """One record -> int8 arrays g1, g2 (1 = the wanted ALT, 0 = the REFERENCE allele, 2 = SOME OTHER ALT, -1 =
    missing or unphased) and
    a1, a2 (ancestry index, -1 = none). Few distinct cells exist, so each distinct text is parsed once.

    `ancestry=False` reads a plain phased callset, which carries GT and no ancestry: a1 and a2 come back 0, which
    classify() reads as one ancestry throughout and therefore never hides a haplotype for an ancestry it never had.
    Phase is still required - an unphased GT is -1 either way, because a haplotype cannot be built from one."""
    keys = record[8].split(":")
    miss = [k for k in ("GT", "AN1", "AN2")[:3 if ancestry else 1] if k not in keys]
    if miss:
        raise ValueError(f"FORMAT is {record[8]}: {', '.join(miss)} absent, so this is not "
                         + ("FLARE's documented output" if ancestry else "a callset this cell can read"))
    ig = keys.index("GT")
    i1, i2 = (keys.index("AN1"), keys.index("AN2")) if ancestry else (-1, -1)
    want = str(record[4].split(",").index(alt) + 1)
    code, uniq = pd.factorize(np.array(record[9].split(b"\t"), dtype=object))
    if len(code) != n_samples:
        raise ValueError(f"{len(code):,} sample columns against {n_samples:,} names in the header")
    table = np.full((len(uniq), 4), -1 if ancestry else 0, dtype=np.int8)
    table[:, :2] = -1
    for j, cell in enumerate(uniq):
        p = cell.decode().rstrip("\r").split(":")
        gt = p[ig].split("|")
        if len(gt) == 2 and "." not in gt:
            # Three states, not two. A haplotype carrying a third allele is NOT the reference haplotype, and
            # collapsing it to 0 would let `classify` call it `reference` and put it in the unexposed group.
            for col, al in ((0, gt[0]), (1, gt[1])):
                table[j, col] = 0 if al == "0" else (1 if al == want else 2)
        for col, i in ((2, i1), (3, i2)):
            if 0 <= i < len(p) and p[i].isdigit():
                table[j, col] = int(p[i])
    return table[code].T


def read_gene(lai, chrom, snps, vcf=None, ancestry=True, per_site=False, max_records=200):
    """Everything the study needs at one gene: which SNPs the file holds, and per sample the risk allele and the
    ancestry on each of the two haplotypes at each SNP. Arrays are [SNP, haplotype, sample].

    `vcf` reads some other phased file instead of the release's own, and `ancestry=False` says that file carries no
    AN1/AN2. That is how this study gets its genotypes: the FLARE release holds only the markers FLARE modelled - in
    v9 that is 4 sites across SLC16A11's 1.2 kb, with P443T, G340S and rs738409 absent (workspace 37, 2026-12-25) -
    so the genotypes come from `phased/chrN.aou.v9.phased.filtered.vcf.bgz` and only the ancestry from FLARE.

    `per_site` reads each SNP's own position instead of one window spanning them all, and a dense file needs it.
    SLC16A11's five SNPs span 1,244 bp; in a thinned FLARE file that window is 4 records, but in the full-density
    phased callset it is hundreds, every one of them a line per 329,756 samples. One window would either breach
    `max_records` or pull ~160 MB to use five records of it (workspace 37, 2026-12-25: the window read raised, the
    cell caught it, and all five SNPs reported absent). Five point lookups read five records' bytes."""
    vcf = vcf or f"{lai}/local/{chrom}.anc.vcf.gz"
    size = object_size(vcf)
    meta, samples = header(vcf, size)
    codes, agree = ancestry_codes(lai, meta) if ancestry else ({}, None)
    pos = {s[1]: s for s in snps}
    found, g, a, sites = {}, [], [], 0
    status = {s[0]: "position not in the file" for s in snps}
    windows = [(p, p) for p in sorted(pos)] if per_site else [(min(pos), max(pos))]
    for beg, end in windows:
        for r in fetch(vcf, chrom, beg, end, size, max_records=max_records):
            sites += 1
            s = pos.get(int(r[1]))
            if s is None or s[0] in found:
                continue
            # A position that is in the file with other alleles is a different answer from a position that is not
            # in the file at all: the first can be a multi-allelic split or the wrong build, the second cannot.
            if r[3] != s[2]:
                status[s[0]] = f"position present, REF is {r[3]} and this study needs {s[2]}"
                continue
            if s[3] not in r[4].split(","):
                status[s[0]] = f"position present, {s[3]} is not among ALT ({r[4]})"
                continue
            status[s[0]] = "read"
            g1, g2, a1, a2 = calls(r, s[3], len(samples), ancestry=ancestry)
            found[s[0]] = len(g)
            g.append((g1, g2))
            a.append((a1, a2))
    return {"samples": np.array(samples), "codes": codes, "codes_agree": agree, "sites_in_window": sites,
            "status": status,
            "snps": [s for s in snps if s[0] in found],
            "g": np.array([g[found[s[0]]] for s in snps if s[0] in found], dtype=np.int8),
            "a": np.array([a[found[s[0]]] for s in snps if s[0] in found], dtype=np.int8)}


def classify(gene, want=None):
    """SLC16A11 haplotypes, one row per sample and two columns each: kind and ancestry index.

    five_snp   the risk allele at every SNP the file holds, at least one of which must be specific to the haplotype
    two_snp    risk alleles at D127G and L187L only: the common African haplotype, not the diabetes one
    reference  no risk allele
    other      any other pattern
    missing    a missing or unphased genotype, or an ancestry that changes inside the gene (1.2 kb)"""
    # All five, or nothing. `g` holds only the SNPs the file HAS, so `(g == 1).all()` over a subset would label a
    # three-SNP pattern `five_snp` and no later table would show it was a proxy (workspace 37, 2026-12-25: the FLARE
    # release holds three of the five, and the count printed as five_snp was V113I plus the two shared SNPs).
    want = [s[0] for s in (want if want is not None else SLC16A11)]
    have = [s[0] for s in gene["snps"]]
    miss = [rs for rs in want if rs not in have]
    if miss:
        raise ValueError(f"{len(have)} of the {len(want)} SLC16A11 SNPs are in the file: {', '.join(miss)} absent. "
                         "The five-SNP risk haplotype cannot be called from a subset, and a partial pattern must "
                         "not be labelled as it.")
    special = np.array([s[5] for s in gene["snps"]])
    g, a = gene["g"], gene["a"]
    kind = np.full(g.shape[1:], "other", dtype=object)
    kind[(g == 1).all(axis=0)] = "five_snp"
    if (~special).any():
        kind[(g[~special] == 1).all(axis=0) & (g[special] == 0).all(axis=0)] = "two_snp"
    kind[(g == 0).all(axis=0)] = "reference"
    switch = (a != a[0]).any(axis=0)
    gap = (g < 0).any(axis=0) | (a < 0).any(axis=0)
    kind[gap | switch] = "missing"
    return kind.T, a[0].T, {"haplotypes": int(kind.size), "missing_or_unphased": int(gap.sum()),
                            "ancestry_switch_inside_gene": int((switch & ~gap).sum())}


def genome_ancestry(aux):
    """A GENOME-WIDE ancestry covariate, one row per sample, with the file it came from.

    Not `global_ancestry` below, which averages per-chromosome FLARE proportions: that mean weights every
    chromosome alike however long it is, and when the caller passes the study's own chromosomes it puts part of the
    exposure into the covariate (workspace 37 was adjusting on the mean of chr17 and chr22, and SLC16A11 is chr17).

    Two genome-wide files sit in the same `aux` folder. `ancestry/ancestry_preds.tsv` carries the principal
    components, which is the standard covariate; `admixture_estimates/aou_admixture_estimates_rye_v9.Q` with its
    `.fam` carries genome-wide admixture proportions. Columns are read from the file's own header rather than
    assumed, and the chosen ones are reported, because this cell has never seen either file."""
    try:
        raw = read_all(f"{aux}/ancestry/ancestry_preds.tsv")
    except (OSError, subprocess.SubprocessError) as exc:
        preds = None
        # The TYPE only. This string is returned to the caller and ends up in printed output, and an exception
        # message from a storage client carries the URI it failed on.
        why = f"{type(exc).__name__} reading ancestry_preds.tsv"
    else:
        preds, why = pd.read_csv(io.BytesIO(raw), sep="\t", dtype=str), ""
    if preds is not None and len(preds.columns):
        ident = next((c for c in preds.columns if c.lower() in
                      ("research_id", "s", "sample_id", "person_id", "sample")), preds.columns[0])
        pcs = [c for c in preds.columns if re.fullmatch(r"(pc|pca_?)[_ ]?\d+", c.strip().lower())]
        if not pcs:                      # the release packs them into one list-valued column in some versions
            packed = next((c for c in preds.columns if "pca" in c.lower() or "pc_features" in c.lower()), None)
            if packed is not None:
                wide = preds[packed].str.strip("[] \t").str.split(r"[,\s]+", expand=True).astype(float)
                wide.columns = [f"pc{i + 1}" for i in range(wide.shape[1])]
                out = pd.concat([preds[[ident]], wide], axis=1).set_index(ident)
                return out, f"ancestry_preds.tsv, {packed} unpacked into {wide.shape[1]} PCs"
        if pcs:
            return preds[[ident] + pcs].set_index(ident).astype(float), f"ancestry_preds.tsv, {len(pcs)} PCs"
        why = "ancestry_preds.tsv has no principal-component column"

    q = pd.read_csv(io.BytesIO(read_all(f"{aux}/admixture_estimates/aou_admixture_estimates_rye_v9.Q")),
                    sep=r"\s+", header=None)
    fam = pd.read_csv(io.BytesIO(read_all(f"{aux}/admixture_estimates/aou_admixture_estimates_rye_v9.fam")),
                      sep=r"\s+", header=None, dtype=str)
    q.index = fam[1].values if fam.shape[1] > 1 else fam[0].values
    q.columns = [f"admix{i + 1}" for i in range(q.shape[1])]
    return q, f"rye admixture estimates, {q.shape[1]} components ({why})"


def global_ancestry(lai, chroms=range(1, 23)):
    """Mean ancestry proportions over the chromosomes, one row per sample (about 3 MB per chromosome).

    NOT a genome-wide estimate: every chromosome counts alike however long it is. `genome_ancestry` above is the
    covariate; this stays for describing the release itself, never for adjustment."""
    total, n = None, 0
    for c in chroms:
        t = pd.read_csv(io.BytesIO(read_all(f"{lai}/global/chr{c}.global.anc.gz")), sep="\t", compression="gzip",
                        dtype={0: str})
        t = t.set_index(t.columns[0]).astype(float)
        t.columns = [x.lower() for x in t.columns]
        total, n = t if total is None else total.add(t), n + 1
    return total / n


def related_samples(aux):
    """Sample IDs the release flags as related, or None when no such list is there."""
    try:
        f = [x for x in listdir(f"{aux}/relatedness") if re.search(r"flag.*\.(tsv|csv|txt)$", x, re.I)]
        if not f:
            return None
        # The delimiter comes from the file's own first line, never from sniffing. `sep=None` with the python
        # engine guesses, and on a one-column list it decides the "s" inside `sample_id` is the separator: the
        # columns come back as ["Unnamed: 0", "ample_id"], neither matches the test below, and the headerless
        # branch then returns a COLUMN NAME as if it were a sample ID. The caller cannot tell that from a real
        # answer - V36_apoe_final_gate raises "relatedness manifest does not link" and the run stops on a manifest
        # that was perfectly good. Demonstrated against a real file in tests/test_flare37_contract.py.
        raw = read_all(f"{aux}/relatedness/{f[0]}")
        if b"\x00" in raw:
            return None                                   # not a text table: say so rather than guess
        lines = [x for x in raw.decode("utf-8").splitlines() if x.strip()]
        if not lines:
            return set()                                  # present and empty is an answer, not a failure
        head = lines[0]
        sep = "\t" if "\t" in head else ("," if "," in head else (r"\s+" if re.search(r"\s", head.strip()) else None))
        t = (pd.DataFrame({lines[0]: lines[1:]}, dtype=str) if sep is None else
             pd.read_csv(io.StringIO("\n".join(lines) + "\n"), sep=sep, dtype=str,
                         engine="python" if sep == r"\s+" else "c"))
    except (OSError, ValueError, UnicodeDecodeError, subprocess.SubprocessError, pd.errors.ParserError):
        return None
    if len(t.columns) == 0:
        return set()
    col = next((c for c in t.columns if re.search(r"sample|research|person", str(c), re.I)), None)
    # A list without a header row has a sample ID where the column name should be.
    return set(t[col]) if col else {str(t.columns[0]), *t.iloc[:, 0]}
