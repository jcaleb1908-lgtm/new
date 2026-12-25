"""A real BGZF file and a real tabix index, written with nothing but the standard library.

The point is that the contract test reads a genuine bgzip-compressed VCF through a genuine .tbi, using flare37's
own block reader and index parser, rather than a stub that agrees with whatever the caller expects. If flare37's
reader changes shape, or if a BGZF or tabix detail is got wrong, the test that uses this fails.

pysam would do all of this, but a test that must always run cannot acquire a dependency to run. BGZF is gzip with
a BC extra field carrying the block size, and the tabix index is the documented binning scheme plus a linear
index, so both fit in a page of code.
"""
import gzip
import struct
import zlib
from pathlib import Path

EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def bgzf_block(payload):
    """One BGZF block: a gzip member whose extra field states its own compressed length."""
    co = zlib.compressobj(6, zlib.DEFLATED, -15)
    body = co.compress(payload) + co.flush()
    total = len(body) + 26                      # 12 header + 6 extra + body + 8 trailer
    if total > 0xFFFF:
        raise ValueError("payload too large for one block; split it")
    return (b"\x1f\x8b\x08\x04" + struct.pack("<IBB", 0, 0, 0xFF) + struct.pack("<H", 6)
            + b"BC" + struct.pack("<HH", 2, total - 1)
            + body + struct.pack("<II", zlib.crc32(payload) & 0xFFFFFFFF, len(payload)))


def reg2bin(beg, end):
    """The tabix bin for a 0-based half-open interval, as the index format defines it."""
    end -= 1
    for shift, first in ((14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)):
        if beg >> shift == end >> shift:
            return first + (beg >> shift)
    return 0


# Deflate can expand incompressible input, so the cap leaves room under the 65,535-byte block ceiling.
CHUNK = 48 * 1024


def write_bgzf_vcf(path, header_lines, records):
    """Write a BGZF VCF and its .tbi. `records` are (pos, text_line) with text_line already tab-joined.

    The header goes in its own block and each record starts a new block, so the index points at real block
    boundaries and the reader has to walk several members rather than one convenient blob. A record too long for
    one block - which is what a line carrying tens of thousands of samples is - is split across consecutive
    blocks, exactly as bgzip writes it, so the reader must stitch members back together to see one record.
    """
    path = Path(path)
    blocks, voffsets = [], []
    coffset = 0
    head = ("\n".join(header_lines) + "\n").encode()
    for i in range(0, len(head), CHUNK):       # the #CHROM line alone exceeds a block once samples are numerous
        blk = bgzf_block(head[i:i + CHUNK])
        blocks.append(blk)
        coffset += len(blk)
    for pos, line in records:
        payload = (line + "\n").encode()
        voffsets.append((pos, coffset << 16))           # the record begins at the start of its first block
        for i in range(0, len(payload), CHUNK):
            blk = bgzf_block(payload[i:i + CHUNK])
            blocks.append(blk)
            coffset += len(blk)
    blocks.append(EOF_BLOCK)
    path.write_bytes(b"".join(blocks))

    contig = records[0][1].split("\t")[0] if records else "chr19"
    bins = {}
    for pos, vo in voffsets:
        bins.setdefault(reg2bin(pos - 1, pos), []).append(vo)
    n_intv = (max((p for p, _ in voffsets), default=1) >> 14) + 1
    first_vo = voffsets[0][1] if voffsets else 0
    lin = [first_vo] * n_intv                   # every window starts at or after the first record's block

    name = contig.encode() + b"\0"
    out = b"TBI\x01" + struct.pack("<8i", 1, 2, 1, 2, 0, ord("#"), 0, len(name)) + name
    out += struct.pack("<i", len(bins))
    for bin_no, starts in sorted(bins.items()):
        out += struct.pack("<Ii", bin_no, len(starts))
        for s in starts:
            out += struct.pack("<QQ", s, s + (1 << 16))     # chunk end is not read back; one block is enough
    out += struct.pack("<i", n_intv) + b"".join(struct.pack("<Q", v) for v in lin)
    Path(str(path) + ".tbi").write_bytes(gzip.compress(out))
    return path


def write_release(root, samples, anc, lai_records, phased_records, codes=("eas", "amr", "eur", "afr", "sas"),
                  related=("0",), version="v9", resource="vwb-aou-datasets-controlled-v9"):
    """A whole synthetic release on disk, laid out exactly as find_aux expects to find one.

    `lai_records` and `phased_records` are (pos, ref, alt, [per-sample cell]) tuples. Returns the mount root.
    """
    root = Path(root)
    aux = root / resource / "wgs" / "short_read" / "snpindel" / "aux"
    lai = aux / "local_ancestry_inference" / version
    (lai / "local").mkdir(parents=True, exist_ok=True)
    (aux / "phasing").mkdir(parents=True, exist_ok=True)
    (aux / "relatedness").mkdir(parents=True, exist_ok=True)
    (aux / "ancestry").mkdir(parents=True, exist_ok=True)

    (lai / "ancestry_groups.tsv").write_text(
        "vcf_ancestry_index\tancestry_code\n" + "".join(f"{i}\t{c}\n" for i, c in enumerate(codes)))
    (lai / "sample_ids.txt").write_text("".join(s + "\n" for s in samples))
    (aux / "relatedness" / "flagged_samples.tsv").write_text(
        "sample_id\n" + "".join(s + "\n" for s in related))
    (aux / "ancestry" / "ancestry_preds.tsv").write_text(
        "research_id\tpca_features\n" + "".join(
            f"{s}\t[{', '.join(f'{(hash((s, k)) % 1000) / 1000 - 0.5:.3f}' for k in range(10))}]\n"
            for s in samples))

    ancestry_meta = "##ANCESTRY=<" + ",".join(f"{c}={i}" for i, c in enumerate(codes)) + ">"
    chrom_cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)

    def lines(recs, fmt):
        return [(pos, "\t".join(["chr19", str(pos), rsid, ref, alt, ".", "PASS", ".", fmt, *cells]))
                for pos, ref, alt, rsid, cells in recs]

    write_bgzf_vcf(lai / "local" / "chr19.anc.vcf.gz",
                   ["##fileformat=VCFv4.2", ancestry_meta,
                    '##FORMAT=<ID=AN1,Number=1,Type=Integer,Description="ancestry of haplotype 1">', chrom_cols],
                   lines(lai_records, "GT:AN1:AN2"))
    write_bgzf_vcf(aux / "phasing" / "chr19.aou.v9.phased.filtered.vcf.bgz",
                   ["##fileformat=VCFv4.2", chrom_cols], lines(phased_records, "GT"))
    return root
