"""Offline test for topic 37: the local-ancestry reader and the haplotype caller, on synthetic files.

No All of Us data, and no network. The fixture is a bgzipped VCF with a real tabix index, both written here by
hand, because the point is that `flare37` reads the real formats rather than a mock of them. What the suite checks:

  * the index finds a window, and only the records inside it (every window of the fixture, against a plain scan);
  * a record's FORMAT is read by name, so AN1/AN2 in an unusual column order still give the right ancestry;
  * the five-SNP risk haplotype is told apart from the African two-SNP haplotype, which shares two of its alleles;
  * missing, unphased and ancestry-switching haplotypes are counted out rather than counted as reference;
  * the frequencies the caller reports on a panel of known composition are the ones that panel was built with;
  * and then the whole V37 cell, run against that release with a synthetic CDR behind it, so that every part of
    it has executed at least once before it is pasted into a Workbench - the join to `person_id`, the conditional
    tables and the exploratory fit included - and no table it writes holds a count of 1 to 20.

The real reader was also checked against pysam on gnomAD v4.1 (a 17 GB bgzipped VCF, public, no participant data):
the same records for the SLC16A11 window, the PNPLA3 site, an empty window and the end of chr17. That comparison
needs the network and pysam, so it is not part of this suite; `tests/real_pysam_check.py` holds it.

Usage: python topics/37-slc16a11-pnpla3/code/test_synthetic.py
"""
import io
import os
import re
import struct
import shutil
import sys
import tempfile
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flare37 as F  # noqa: E402

# Numeric, because the release's sample IDs have to reach `person_id`, and the cell proves that join.
SAMPLES = [str(1_000_000 + i) for i in range(600)]
CHROM = "chr17"


# ------------------------------------------------------------------------------------------------- the fixture
def check_strict_design():
    import duckdb
    import pandas as pd
    import design37 as D
    assert not D.reviewer_approved({})
    assert not D.reviewer_approved({"v37_protocol_version": D.DRAFT_VERSION, "v37_investigator_reviewed": "yes"})
    assert not D.reviewer_approved({"v37_protocol_version": "wrong", "v37_investigator_reviewed": True})
    assert D.reviewer_approved({"v37_protocol_version": D.DRAFT_VERSION, "v37_investigator_reviewed": True})
    assert D.pnpla3_dosage(np.array([[0,1,1,2,0,-1],[0,0,1,0,2,1]])).tolist() == [0,1,2,-1,-1,-1]
    vals = pd.Series(["Female", "Male", "Nonbinary", "Not reported"])
    frame = pd.DataFrame(D.gender_terms(vals))
    assert frame.sum(axis=1).eq(1).all()
    assert D.gender_design_terms(frame) == D.GENDER_TERMS[1:]
    # Execute the actual query on an invented OMOP fixture; translate identifier/regex spelling only.
    con = duckdb.connect()
    con.execute("CREATE TABLE concept(concept_id INTEGER, concept_code VARCHAR, vocabulary_id VARCHAR, domain_id VARCHAR)")
    con.executemany("INSERT INTO concept VALUES (?,?,?,?)", [
        (1,"E11.9","ICD10CM","Condition"), (2,"E10.9","ICD10CM","Condition"),
        (3,"250.02","ICD9CM","Condition"), (4,"250.03","ICD9CM","Condition"),
        (5,"K70.3","ICD10CM","Condition"), (6,"K76.0","ICD10CM","Condition"),
        (7,"E11.9","ICD10CM","Observation")])
    con.execute("CREATE TABLE condition_occurrence(person_id INTEGER,condition_source_concept_id INTEGER,condition_start_date DATE)")
    rows = [(i,i,"2020-01-01") for i in range(1,8)] + [(i,i,"2020-03-01") for i in range(1,8)]
    rows += [(8,1,"2024-12-01"),(8,1,"2025-03-01"),(9,1,"2020-01-01"),(9,1,"2020-01-01")]
    con.executemany("INSERT INTO condition_occurrence VALUES (?,?,?)", rows)
    sql = D.STRICT_SQL.replace("`{CDR}.", "").replace("`","").replace("REGEXP_CONTAINS","regexp_matches")
    for key, val in {"liver":D.LIVER,"cirrhosis":D.CIRRHOSIS,"t2d":D.T2D}.items():
        sql = sql.replace("@"+key,"'"+val+"'")
    sql = sql.replace("@cutoff","DATE '2025-01-01'")
    d = con.execute(sql).df()
    cases = d.loc[(d.n_records>=2) & ((d.last_date-d.first_date).dt.days>=30)]
    assert set(cases.loc[cases.set_key=="dm","person_id"]) == {1,3}
    assert set(cases.loc[cases.set_key=="liver_dx","person_id"]) == {5,6}
    assert set(cases.loc[cases.set_key=="cirrhosis","person_id"]) == {5}
    assert not set(cases.person_id) & {2,4,7,8,9}
    print("strict phenotype, cutoff, duplicate-day, alternative-ALT and gender grouping checks passed")


check_strict_design()

def bgzf(blocks):
    """Concatenated BGZF members, and the virtual offset of each block."""
    out, offsets = bytearray(), []
    for payload in blocks:
        offsets.append(len(out) << 16)
        body = zlib.compressobj(6, zlib.DEFLATED, -15).compress(payload)
        body += zlib.compressobj(6, zlib.DEFLATED, -15).flush()
        d = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = d.compress(payload) + d.flush()
        size = len(body) + 25 + 1
        out += (b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", size - 1) + body
                + struct.pack("<II", zlib.crc32(payload), len(payload)))
    out += bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")   # the EOF marker
    return bytes(out), offsets


def reg2bin(beg, end):
    """The smallest bin that fully contains a 0-based half-open interval (the SAM/tabix formula)."""
    end -= 1
    for first, shift in ((4681, 14), (585, 17), (73, 20), (9, 23), (1, 26)):
        if beg >> shift == end >> shift:
            return first + (beg >> shift)
    return 0


def tbi(name, records):
    """A tabix index for one chromosome: records is [(pos, virtual offset of its block)]."""
    bins, lin = {}, []
    for pos, voff in records:
        bins.setdefault(reg2bin(pos - 1, pos), []).append(voff)
        k = (pos - 1) >> 14
        while len(lin) <= k:
            lin.append(voff)
    body = struct.pack("<8i", 1, 2, 1, 2, 0, ord("#"), 0, len(name) + 1) + name.encode() + b"\0"
    body += struct.pack("<i", len(bins))
    for b, chunks in bins.items():
        body += struct.pack("<Ii", b, len(chunks))
        for c in chunks:
            body += struct.pack("<QQ", c, c + (1 << 16))
    body += struct.pack("<i", len(lin)) + b"".join(struct.pack("<Q", v) for v in lin)
    gz = zlib.compressobj(6, zlib.DEFLATED, 31)
    return b"TBI\x01", gz.compress(b"TBI\x01" + body) + gz.flush()


# ------------------------------------------------------------------------------------------------- truth
def panel():
    """Haplotypes of known composition, two per sample: the pattern at the five SNPs and its ancestry index.

    Patterns are in the file's own order, which is by position: P443T, G340S, L187L, D127G, V113I.
    five_snp   1,1,1,1,1   the diabetes risk haplotype
    two_snp    0,0,1,1,0   the common African haplotype: L187L and D127G, which it shares with the risk one
    other      0,0,1,0,0   L187L alone
    """
    want = {"five_snp": (1, 1, 1, 1, 1), "two_snp": (0, 0, 1, 1, 0), "reference": (0, 0, 0, 0, 0),
            "other": (0, 0, 1, 0, 0)}
    rng = np.random.default_rng(37)
    kinds = (["five_snp"] * 150 + ["two_snp"] * 240 + ["reference"] * 760 + ["other"] * 30
             + ["missing_gt"] * 8 + ["unphased"] * 4 + ["switch"] * 8)
    anc = {"five_snp": 1, "two_snp": 3}            # 1 = amr, 3 = afr in the fixture's ancestry_groups.tsv
    out = []
    for k in kinds:
        out.append((k, want.get(k, (0, 0, 0, 0, 0)), anc.get(k, int(rng.integers(0, 5)))))
    out = out * ((2 * len(SAMPLES) + len(out) - 1) // len(out))
    rng.shuffle(out)
    return out[:2 * len(SAMPLES)]


def write_global(d, chroms=(17, 22)):
    """The release's global-ancestry files: one gzipped TSV per chromosome, one row per sample."""
    import gzip
    rng = np.random.default_rng(11)
    os.makedirs(os.path.join(d, "global"), exist_ok=True)
    for c in chroms:
        w = rng.dirichlet([0.4, 2.0, 1.2, 1.0, 0.3], len(SAMPLES))
        with gzip.open(os.path.join(d, "global", f"chr{c}.global.anc.gz"), "wt") as fh:
            fh.write("SAMPLE\teas\tamr\teur\tafr\tsas\n")
            for s, row in zip(SAMPLES, w):
                fh.write(s + "\t" + "\t".join(f"{x:.4f}" for x in row) + "\n")


def write_relatedness(aux, n_flagged=30):
    """The release's flagged-related-samples list, so the selection filter has something to apply."""
    os.makedirs(os.path.join(aux, "relatedness"), exist_ok=True)
    with open(os.path.join(aux, "relatedness", "relatedness_flagged_samples.tsv"), "w") as fh:
        fh.write("sample_id\n")
        for sm in SAMPLES[:n_flagged]:
            fh.write(sm + "\n")
    return set(SAMPLES[:n_flagged])


def write_genome_ancestry(aux, preds=True):
    """The two genome-wide files that sit beside the release: the PC table and the rye admixture estimates.

    `preds=False` leaves out ancestry_preds.tsv, so the reader has to fall back to the `.Q`/`.fam` pair."""
    rng = np.random.default_rng(23)
    os.makedirs(os.path.join(aux, "ancestry"), exist_ok=True)
    os.makedirs(os.path.join(aux, "admixture_estimates"), exist_ok=True)
    if preds:
        with open(os.path.join(aux, "ancestry", "ancestry_preds.tsv"), "w") as fh:
            fh.write("research_id\tancestry_pred\tpc1\tpc2\tpc3\n")
            for sm in SAMPLES:
                fh.write(f"{sm}\tamr\t" + "\t".join(f"{x:.5f}" for x in rng.normal(0, 1, 3)) + "\n")
    w = rng.dirichlet([0.4, 2.0, 1.2, 1.0, 0.3], len(SAMPLES))
    with open(os.path.join(aux, "admixture_estimates", "aou_admixture_estimates_rye_v9.Q"), "w") as fh:
        for row in w:
            fh.write(" ".join(f"{x:.6f}" for x in row) + "\n")
    with open(os.path.join(aux, "admixture_estimates", "aou_admixture_estimates_rye_v9.fam"), "w") as fh:
        for sm in SAMPLES:
            fh.write(f"0 {sm} 0 0 0 -9\n")


def genome_ancestry(aux):
    """The covariate must be genome-wide, and it must say which file it came from."""
    write_genome_ancestry(aux)
    pcs, src = F.genome_ancestry(aux)
    assert list(pcs.columns) == ["pc1", "pc2", "pc3"], f"the PC table was not read as PCs: {list(pcs.columns)}"
    assert len(pcs) == len(SAMPLES) and "ancestry_preds" in src, src
    assert set(pcs.index.astype(str)) == set(SAMPLES), "the PC table is not indexed by sample"

    os.remove(os.path.join(aux, "ancestry", "ancestry_preds.tsv"))
    q, src = F.genome_ancestry(aux)
    assert list(q.columns) == [f"admix{i}" for i in range(1, 6)], f"the rye fallback gave {list(q.columns)}"
    assert "rye" in src and len(q) == len(SAMPLES), src
    assert abs(float(q.sum(axis=1).mean()) - 1.0) < 1e-6, "admixture proportions do not sum to 1"
    write_genome_ancestry(aux)                                  # put the preferred file back for the cell runs
    print(f"  genome-wide ancestry: PCs preferred, rye admixture as the fallback, each naming its file")


# Phase-informative markers either side of SLC16A11, written identically into both files. Each is heterozygous
# for every sample with the ALT on haplotype 1, so an aligned pair of files agrees at all of them and a swapped
# pair disagrees at all of them - which is what per-sample continuity across both flanks is reading.
FLANK_UP, FLANK_DOWN = (6_980_000, 7_020_000), (7_120_000, 7_180_000)


def flank_rows(fmt, swap=False, sides=(FLANK_UP, FLANK_DOWN), n_cols=None):
    """VCF rows for the flank markers, in whichever FORMAT the file uses."""
    out = []
    for side in sides:
        for pos in side:
            gt = "0|1" if swap else "1|0"
            cell = f"{gt}:2:2" if fmt.startswith("GT") else gt
            out.append((pos, "\t".join([CHROM, str(pos), f"f{pos}", "A", "C", ".", "PASS", ".", fmt]
                                        + [cell] * (n_cols or len(SAMPLES)))))
    return out


def write_fixture(d, haps, snps, extra_sites=(7041000, 7042500, 7043500), drop=(), flanks=True):
    """A FLARE-shaped VCF: the five SLC16A11 sites, some neighbours, and a record whose FORMAT is in another order.

    `drop` leaves those rs numbers out, which is how the real release behaves: FLARE writes only the markers it
    modelled, so in v9 P443T, G340S and rs738409 are simply not in the file."""
    meta = ["##fileformat=VCFv4.2", '##ANCESTRY=<eas=0,amr=1,eur=2,afr=3,sas=4>',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=AN1,Number=1,Type=Integer,Description="ancestry of haplotype 1">',
            '##FORMAT=<ID=AN2,Number=1,Type=Integer,Description="ancestry of haplotype 2">']
    head = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + SAMPLES)
    rows = []
    for i, (rs, pos, ref, alt, _p, _s) in enumerate(snps):
        if rs in drop:
            continue
        cells = []
        for j in range(len(SAMPLES)):
            (k1, g1, a1), (k2, g2, a2) = haps[2 * j], haps[2 * j + 1]
            g1, g2 = g1[i], g2[i]
            a1 = (a1 + 1) % 5 if k1 == "switch" and i >= 2 else a1
            a2 = (a2 + 1) % 5 if k2 == "switch" and i >= 2 else a2
            gt = (".|." if "missing_gt" in (k1, k2) else f"{g1}/{g2}" if "unphased" in (k1, k2) else f"{g1}|{g2}")
            # Every other record writes AN1 and AN2 before GT: the reader reads FORMAT by name, not by position.
            cells.append(f"{gt}:{a1}:{a2}" if i % 2 == 0 else f"{a1}:{a2}:{gt}")
        fmt = "GT:AN1:AN2" if i % 2 == 0 else "AN1:AN2:GT"
        rows.append((pos, "\t".join([CHROM, str(pos), rs, ref, alt, ".", "PASS", ".", fmt] + cells)))
    for pos in extra_sites:
        rows.append((pos, "\t".join([CHROM, str(pos), f"x{pos}", "A", "C", ".", "PASS", ".", "GT:AN1:AN2"]
                                    + ["0|0:2:2"] * len(SAMPLES))))
    if flanks and snps is F.SLC16A11:
        rows += flank_rows("GT:AN1:AN2")
    rows.sort()
    # One writer for both chromosomes: which one follows from the SNP list it was given.
    chrom = CHROM if snps is F.SLC16A11 else "chr22"
    rows = [(q, ln.replace(CHROM + "\t", chrom + "\t", 1)) for q, ln in rows]
    blocks = [("\n".join(meta + [head]) + "\n").encode()] + [(r[1] + "\n").encode() for r in rows]
    data, offs = bgzf(blocks)
    path = os.path.join(d, "local", f"{chrom}.anc.vcf.gz")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(data)
    _magic, idx = tbi(chrom, [(r[0], o) for r, o in zip(rows, offs[1:])])
    with open(path + ".tbi", "wb") as fh:
        fh.write(idx)
    with open(os.path.join(d, "ancestry_groups.tsv"), "w") as fh:
        fh.write("vcf_ancestry_index\tancestry_code\tname\n0\teas\tEast Asian\n1\tamr\tAdmixed American\n"
                 "2\teur\tEuropean\n3\tafr\tAfrican\n4\tsas\tSouth Asian\n")
    with open(os.path.join(d, "sample_ids.txt"), "w") as fh:
        fh.write("\n".join(SAMPLES) + "\n")
    return path, [r[0] for r in rows]


def write_phased(aux, haps, snps, swap=False, filler=0, drop=(), wrong_ref=(), flanks=True,
                 flank_sides=(FLANK_UP, FLANK_DOWN), samples=None):
    """The v9 phased callset's shape: GT and no ancestry fields, every site, in `aux/phasing/`. The haplotypes are
    written in the SAME order as the FLARE fixture, because that is what the real files should do and what table 6b
    exists to prove; `swap_phase` below writes the other order to show the check can fail."""
    chrom = CHROM if snps is F.SLC16A11 else "chr22"
    cols = list(SAMPLES if samples is None else samples)
    keep_j = [SAMPLES.index(x) for x in cols]
    meta = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    head = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + cols)
    rows = []
    for i, (rs, pos, ref, alt, _p, _s) in enumerate(snps):
        if rs in drop:                      # the position is simply not in this file
            continue
        if rs in wrong_ref:                 # the position is here, carrying alleles this study cannot use
            ref = "A" if ref != "A" else "G"
        cells = []
        for j in keep_j:
            (k1, g1, _a1), (k2, g2, _a2) = haps[2 * j], haps[2 * j + 1]
            g1, g2 = (g2[i], g1[i]) if swap else (g1[i], g2[i])
            cells.append(".|." if "missing_gt" in (k1, k2) else
                         f"{g1}/{g2}" if "unphased" in (k1, k2) else f"{g1}|{g2}")
        rows.append((pos, "\t".join([chrom, str(pos), rs, ref, alt, ".", "PASS", ".", "GT"] + cells)))
    if flanks and snps is F.SLC16A11:
        rows += flank_rows("GT", swap=swap, sides=flank_sides, n_cols=len(cols))
    # `filler` records between the study's own SNPs, which is what a full-density callset looks like: none of them
    # is wanted, but a window spanning the five SNPs has to read every one of them.
    taken = {p for p, _ in rows}
    gene = {p for p in taken if min(x[1] for x in snps) <= p <= max(x[1] for x in snps)}
    spare = [p for p in range(min(gene) + 1, max(gene)) if p not in taken][:filler] if gene else []
    flat = "\t".join("0|0" for _ in cols)
    for p in spare:
        rows.append((p, "\t".join([chrom, str(p), f"filler{p}", "A", "C", ".", "PASS", ".", "GT"]) + "\t" + flat))
    rows.sort()
    blocks = [("\n".join(meta + [head]) + "\n").encode()] + [(r[1] + "\n").encode() for r in rows]
    data, offs = bgzf(blocks)
    path = os.path.join(aux, "phasing", f"{chrom}.aou.v9.phased.filtered.vcf.bgz")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(data)
    _magic, idx = tbi(chrom, [(r[0], o) for r, o in zip(rows, offs[1:])])
    with open(path + ".tbi", "wb") as fh:
        fh.write(idx)
    return path


# ------------------------------------------------------------------------------------------------- the checks
def discovery(release):
    """find_aux against the two layouts a workspace actually ships, with the release's files already written at
    `release`. Nothing here reaches the network: both bases are directories on this disk."""
    for shape, tail in (("a resource pointing AT the release version folder", ""),
                        # Workspace 37, 2026-12-25: `vwb-aou-datasets-controlled-v9` is a GCS_BUCKET resource, so
                        # the mount is the bucket root and every rung below sits one deeper.
                        ("a GCS_BUCKET resource, so the mount is the bucket root", "v9")):
        mount_root = tempfile.mkdtemp(prefix=f"wsp_{len(tail)}_")
        with open(os.path.join(mount_root, "README.md"), "w") as fh:
            fh.write("the workspace's own readme, a FILE beside the mounts\n")
        deep = os.path.join(mount_root, "vwb-aou-datasets-controlled-v9", tail,
                            "wgs", "short_read", "snpindel", "aux", "local_ancestry_inference", "v9")
        os.makedirs(os.path.dirname(deep), exist_ok=True)
        shutil.copytree(release, deep)
        got = F.find_aux(mount_root=mount_root, uris=())
        assert got["lai"] and os.path.isdir(got["lai"]), f"{shape}: the release was not found ({got['how']})"
        assert os.path.samefile(got["lai"], deep), f"{shape}: found {got['lai']}, not {deep}"
        assert got["how"] == "mounted folder", f"{shape}: read through {got['how']}"
        assert got["aux"].endswith("snpindel/aux"), f"{shape}: aux is {got['aux']}"

    # A workspace with mounts but no release is "not found", never a wrong hit, and never an exception.
    empty = tempfile.mkdtemp(prefix="wsp_bare_")
    os.makedirs(os.path.join(empty, "some-other-bucket", "cram"), exist_ok=True)
    miss = F.find_aux(mount_root=empty, uris=())
    assert miss["lai"] is None and "not found under" in miss["how"], miss
    # And a mount_root that does not exist at all is the same answer, not a crash.
    assert F.find_aux(mount_root=os.path.join(empty, "nope"), uris=())["lai"] is None


def contract(release):
    """The reader's public shape, asserted rather than assumed.

    Two topics now read this release through two different modules, and a convergence of the two is on the cards.
    These are the names and keys the V37 cell depends on: a refactor that renames one of them should fail here
    rather than in a Workbench run, where the cost of finding out is a person's afternoon."""
    import inspect
    for name, params in (("read_gene", ("lai", "chrom", "snps", "vcf", "ancestry", "per_site", "max_records")),
                         ("phase_agreement", ("lai", "phased_vcf", "chrom", "positions")),
                         ("flank_positions", ("lai", "chrom", "lo", "hi")),
                         ("genome_ancestry", ("aux",)),
                         ("classify", ("gene", "want")),
                         ("fetch", ("vcf", "chrom", "beg", "end")),
                         ("calls", ("record", "alt", "n_samples", "ancestry")),
                         ("gt_pairs", ("record", "n_samples"))):
        fn = getattr(F, name, None)
        assert callable(fn), f"flare37.{name} is gone, and the V37 cell calls it"
        sig = list(inspect.signature(fn).parameters)
        for arg in params:
            assert arg in sig, f"flare37.{name} no longer takes {arg}: {sig}"
    g = F.read_gene(release, CHROM, F.SLC16A11)
    for key in ("samples", "codes", "codes_agree", "sites_in_window", "status", "snps", "g", "a"):
        assert key in g, f"read_gene no longer returns {key}"
    assert set(g["status"]) == {x[0] for x in F.SLC16A11}, "status does not cover every SNP asked for"
    assert g["g"].ndim == 3 and g["g"].shape[1] == 2, f"genotypes are not [SNP, haplotype, sample]: {g['g'].shape}"
    assert F.PHASED.format(chrom="chr17").endswith(".vcf.bgz"), F.PHASED
    print("  reader contract: every name, argument and returned key the cell depends on is present")


def continuity(release, haps):
    """Per-sample phase continuity, on each flank separately, which is what a pooled figure cannot give.

    Three cases: both files aligned, so every informative marker agrees; the phased file swapped, so every one
    disagrees; and a flank with no shared marker at all, where the answer must be "no evidence" rather than a
    silent pass. The last is the one that matters - a sample with nothing to check on one side is dropped."""
    aux = os.path.dirname(os.path.dirname(release))
    up_pos, dn_pos = F.flank_positions(release, CHROM, min(x[1] for x in F.SLC16A11),
                                       max(x[1] for x in F.SLC16A11))
    assert up_pos and dn_pos, f"the fixture has no flanking markers to test with: {up_pos}, {dn_pos}"

    write_phased(aux, haps, F.SLC16A11)
    vcf = os.path.join(aux, "phasing", f"{CHROM}.aou.v9.phased.filtered.vcf.bgz")
    up = F.phase_agreement(release, vcf, CHROM, up_pos)
    dn = F.phase_agreement(release, vcf, CHROM, dn_pos)
    assert up["markers_used"] and dn["markers_used"], f"no marker compared: {up}, {dn}"
    assert (up["agree"] == up["seen"]).all() and (up["seen"] >= 1).all(), "aligned files disagree upstream"
    assert (dn["agree"] == dn["seen"]).all() and (dn["seen"] >= 1).all(), "aligned files disagree downstream"

    write_phased(aux, haps, F.SLC16A11, swap=True)
    sw = F.phase_agreement(release, vcf, CHROM, up_pos)
    assert sw["seen"].sum() and not sw["agree"].sum(), \
        f"a swapped file still agreed on {int(sw['agree'].sum())} of {int(sw['seen'].sum())} markers"

    # A flank the phased file does not cover: no marker is comparable, so nobody has evidence on that side.
    write_phased(aux, haps, F.SLC16A11, flank_sides=(FLANK_UP,))
    none = F.phase_agreement(release, vcf, CHROM, dn_pos)
    assert none["markers_used"] == 0 and none["seen"].sum() == 0, \
        f"a flank with no shared marker reported {none['markers_used']} markers and {int(none['seen'].sum())} seen"
    print("  phase continuity: aligned agrees on both flanks, swapped agrees on none, an uncovered flank "
          "reports no evidence")
    write_phased(aux, haps, F.SLC16A11)


def status(release, haps):
    """Absent, present-with-other-alleles and read-failed are three different answers, and the cell reports which.

    The real run could not tell them apart: every SNP printed NO, whether the file lacked the position, held it
    with other alleles, or had not been read at all. A position present under a different REF is a split
    multi-allelic or the wrong build and is worth chasing; a position that is not there is not."""
    aux = os.path.dirname(os.path.dirname(release))
    write_phased(aux, haps, F.SLC16A11, drop=("rs75493593",), wrong_ref=("rs75418188",))
    vcf = os.path.join(aux, "phasing", f"{CHROM}.aou.v9.phased.filtered.vcf.bgz")
    st = F.read_gene(release, CHROM, F.SLC16A11, vcf=vcf, ancestry=False, per_site=True)["status"]

    assert st["rs75493593"] == "position not in the file", st["rs75493593"]
    assert st["rs75418188"].startswith("position present, REF is"), st["rs75418188"]
    assert "REF is A" in st["rs75418188"] and "needs C" in st["rs75418188"], \
        f"the mismatch does not name both the file's REF and the one this study needs: {st['rs75418188']}"
    for rs in ("rs13342232", "rs13342692", "rs117767867"):
        assert st[rs] == "read", f"{rs}: {st[rs]}"
    print("  per-SNP status: absent, present-with-other-alleles and read are reported apart")
    write_phased(aux, haps, F.SLC16A11)


def dense(release, haps):
    """A full-density phased callset, which is the shape of the real one and the shape that broke the run.

    Five SNPs over 1,244 bp with 250 records between them: one window spanning them breaches fetch's record cap,
    and each SNP's own position is a single record. Workspace 37, 2026-12-25: the cell read one window, fetch
    raised as designed, p_read caught it, every SNP reported absent, and table 6b reported 0 shared sites - which
    reads as 'the files phased differently' and is nothing of the kind. per_site is what this proves."""
    aux = os.path.dirname(os.path.dirname(release))
    write_phased(aux, haps, F.SLC16A11, filler=250)
    vcf = os.path.join(aux, "phasing", f"{CHROM}.aou.v9.phased.filtered.vcf.bgz")

    try:
        F.read_gene(release, CHROM, F.SLC16A11, vcf=vcf, ancestry=False)
    except ValueError as exc:
        assert "more than 200 records" in str(exc), f"the window failed for the wrong reason: {exc}"
    else:
        raise AssertionError("a window over a dense callset read 255 records under a 200 cap")

    g = F.read_gene(release, CHROM, F.SLC16A11, vcf=vcf, ancestry=False, per_site=True)
    assert [x[0] for x in g["snps"]] == [x[0] for x in F.SLC16A11], \
        f"per_site missed a SNP the file holds: {[x[0] for x in g['snps']]}"
    assert g["sites_in_window"] == len(F.SLC16A11), \
        f"per_site read {g['sites_in_window']} records for five positions, so it is still reading a window"
    print(f"  dense callset: one window raises over the cap, five point lookups read {g['sites_in_window']} records")
    write_phased(aux, haps, F.SLC16A11)                       # back to the plain fixture for the cell runs


def cell(release, haps, swap=False, overlap=None, sufficient=False, ancestry="pc", related=True,
         missing_genome=0, malformed_related=False, low_carrier_cases=False, reviewed=True,
         collinear_ancestry=False):
    """The V37 cell itself, against that release and a synthetic CDR. BigQuery is mocked; nothing here is real.

    `swap` writes the phased callset with each person's two haplotypes the other way round, which is the failure
    the ancestry transfer has to catch: both files stay internally consistent, so nothing but table 6b's comparison
    would notice that every ancestry had been attached to the wrong chromosome."""
    root = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))     # the repo
    sys.path[:0] = [root, os.path.join(root, "tests")]
    import aou_core as C
    import bqcheck
    import fake_wb
    import pandas as pd
    import pmcore as P
    from unittest.mock import patch

    # PNPLA3 on chr22, and the global-ancestry files, so every part of the cell has something to read. The FLARE
    # fixture is thinned exactly as the real release is - P443T, G340S and rs738409 absent - and the phased callset
    # beside it carries every site, which is the arrangement the cell is now built for.
    aux = os.path.dirname(os.path.dirname(release))
    # PNPLA3 is a SEPARATE locus, so it gets its own genotypes. Reusing the SLC16A11 haplotype array made the
    # rs738409 dosage a deterministic function of the exposure, which is collinear with it: the conditional model -
    # the whole point of this topic - came back singular and was never actually exercised by the suite.
    r22 = np.random.default_rng(822)
    haps22 = [(k, (int(r22.integers(0, 2)),), a) for k, _g, a in haps]
    write_fixture(release, haps22, F.PNPLA3, extra_sites=(), drop=("rs738409",))
    write_phased(aux, haps, F.SLC16A11, swap=swap, samples=overlap)
    write_phased(aux, haps22, F.PNPLA3)
    write_global(release)
    write_genome_ancestry(aux, preds=ancestry == "pc")
    preds = os.path.join(aux, "ancestry", "ancestry_preds.tsv")
    if ancestry != "pc" and os.path.exists(preds):
        os.remove(preds)
    if ancestry == "none":
        for f in ("aou_admixture_estimates_rye_v9.Q", "aou_admixture_estimates_rye_v9.fam"):
            os.remove(os.path.join(aux, "admixture_estimates", f))
    if missing_genome:
        with open(preds) as f:
            lines = f.readlines()
        with open(preds, "w") as f:
            f.writelines([lines[0]] + lines[1 + missing_genome:])
    flagged = write_relatedness(aux)
    manifest = os.path.join(aux, "relatedness", "relatedness_flagged_samples.tsv")
    if not related:
        os.remove(manifest)
    elif malformed_related:
        with open(manifest, "w") as f:
            f.write("ambiguous_header\n" + "\n".join(sorted(flagged)) + "\n")

    n = len(SAMPLES)
    pid = np.array([int(s) for s in SAMPLES])
    rng = np.random.default_rng(3)
    t0 = pd.Timestamp("2018-01-01") + pd.to_timedelta(rng.integers(0, 900, n), "D")
    persons = pd.DataFrame({"person_id": pid, "birth_datetime": pd.Timestamp("1965-01-01"),
                            "gender": rng.choice(["Female", "Male"], n),
                            "race_omop": "White", "ethnicity_omop": "Hispanic or Latino"})
    # Liver disease in a third of them, with two codes far enough apart to meet the cell's rule.
    liver = rng.random(n) < (0.65 if low_carrier_cases else 0.33)
    cirr = rng.random(n) < 0.08
    if low_carrier_cases:
        risk = np.array([k == "five_snp" for k, _, _ in haps]).reshape(n, 2).any(axis=1)
        liver &= ~risk
        cirr &= ~risk
    dx = pd.concat([pd.DataFrame({"person_id": pid[liver], "set_key": "liver_dx", "first_date": t0[liver],
                                  "last_date": t0[liver] + pd.Timedelta(days=200), "n_records": 4}),
                    pd.DataFrame({"person_id": pid[cirr], "set_key": "cirrhosis",
                                  "first_date": pd.Timestamp("2019-01-01"),
                                  "last_date": pd.Timestamp("2020-01-01"), "n_records": 3}),
                    pd.DataFrame({"person_id": pid[rng.random(n) < 0.25], "set_key": "dm",
                                  "first_date": pd.Timestamp("2019-01-01"),
                                  "last_date": pd.Timestamp("2020-06-01"), "n_records": 5})], ignore_index=True)
    visits = pd.DataFrame({"person_id": pid, "first_visit": t0 - pd.Timedelta(days=900), "last_visit": t0,
                           "n_visits": rng.integers(1, 40, n), "n_visits_ref_year": 2})
    run = tempfile.mkdtemp(prefix="v37_cell_")
    C.CFG.update(project="TOPIC37", version="test", run_dir=run, hide_max=20, cdr="testproject.C2025Q4R6",
                 la_release=release, record_root=root, wb_override=fake_wb.workspace("flags"),
                 q_override=bqcheck.checked(lambda sql, params, label: dx.copy() if label == "topic37 strict condition dates" else fake_wb.answer(label, params, pid, t0, rng)))
    C.STATE["run"], C.STATE["failed"] = None, []
    for name, df in (("persons", persons), ("dx", dx), ("visits", visits),
                     ("enroll", pd.DataFrame({"person_id": pid, "primary_consent_date": t0})),
                     ("death", pd.DataFrame(columns=["person_id", "death_date"]))):
        C.save_state(df, name)
    C.save_state(pd.DataFrame({"set_key": ["liver_dx", "cirrhosis", "dm"]}), "dx_keys", internal=False)
    import design37 as D
    control = {"new_run": False, "max_gib": 1}
    # This attestation is synthetic only; real investigators provide their own in the notebook.
    if reviewed:
        control.update(v37_protocol_version=D.DRAFT_VERSION, v37_investigator_reviewed=True)
    ns = {"RUN_CONTROL": control, "CODE_HASH": "test", "__name__": "__main__"}
    with patch.object(P, "fit_poisson_pr", wraps=P.fit_poisson_pr) as fit:
        exec(compile(open(os.path.join(root, "V37_slc16a11_counts.py")).read(), "V37", "exec"), ns)
        should_fit = (reviewed and sufficient and related and not malformed_related and ancestry != "none"
                      and not swap and overlap is None and not low_carrier_cases and not collinear_ancestry)
        assert bool(fit.call_count) == should_fit, "fit called despite a failed prerequisite or never called after GO"
    if not swap and overlap is None and missing_genome:
        d = ns["OUT"]["d"]
        actual = ns["OUT"]["a"]
        assert not d.loc[d["sample_id"].isin(SAMPLES[:missing_genome]), "genome_complete"].any()
        assert not actual["sample_id"].isin(SAMPLES[:missing_genome]).any(), "missing ancestry leaked into analysis"
    assert not C.STATE["failed"], f"the cell failed a part: {C.STATE['failed']}"
    if not related or malformed_related or ancestry == "none":
        assert not ns["OUT"]["go"]
        assert ns["OUT"].get("a") is None or ns["OUT"]["a"].empty
        return
    tables = os.path.join(run, "tables")
    got = sorted(f for f in os.listdir(tables) if f.startswith("V37_"))
    if overlap is not None:
        # ADVERSARIAL: the two files share only a handful of people, so every person count in the overlap tables
        # is a small count. None of them may be printed, the ratios that rest on them must be blanked, and the
        # cell must stop. This is the case where a figure written into prose instead of a declared column, or a
        # share left beside a hidden denominator, would disclose the overlap exactly.
        six = pd.read_csv(os.path.join(tables, "V37_6b.csv")).iloc[0]
        assert str(six["people_in_both_files"]) == "<=20", \
            f"an overlap of {len(overlap)} people was printed exactly: {six['people_in_both_files']}"
        assert str(six["informative_heterozygous_haplotype_pairs"]) == "<=20", \
            f"the informative-pair count was printed exactly: {six['informative_heterozygous_haplotype_pairs']}"
        for col in ("haplotypes_agree_as_they_stand", "haplotypes_agree_if_1_and_2_are_swapped"):
            assert str(six[col]).strip() in ("", "nan"), \
                f"{col} survived beside a suppressed denominator: {six[col]!r}"
        # And nowhere in any table does the exact overlap appear as a number.
        for f in got:
            body = open(os.path.join(tables, f)).read()
            # A reference to another table ("table 12a") is a cross-reference, not a count, and the gate labels
            # carry them. The exclusion is deliberately narrow - only a number directly preceded by "table " is
            # let through - so a disclosed count in a column or in prose ("12 of 600") still fails here.
            assert not re.search(rf"(?<!table )(?<![\d.]){len(overlap)}(?![\d.])", body), \
                f"{f} contains the exact overlap {len(overlap)}"
        fifteen = pd.read_csv(os.path.join(tables, "V37_15.csv"))
        assert fifteen.iloc[-1]["verdict"] == "STOP", "a handful of shared people reached GO"
        print(f"  adversarial small overlap: counts suppressed, dependent shares blanked, verdict "
              f"{fifteen.iloc[-1]['verdict']}")
        return
    if swap:
        # The gate must stop the cell: table 6b written and saying no, and nothing that depends on ancestry after it.
        six = pd.read_csv(os.path.join(tables, "V37_6b.csv"))
        assert six.iloc[0]["ancestry_can_be_carried_onto_the_phased_haplotype"] == "NO", six.to_dict("records")
        # On informative heterozygous markers a swapped file scores ~0, not ~0.5: every such marker disagrees both
        # ways round. Pooling homozygotes used to put this at 0.673, which is a long way from a clear refusal, so
        # the bound is tight on purpose - a regression towards 0.5 would mean homozygotes are being counted again.
        assert float(six.iloc[0]["haplotypes_agree_as_they_stand"]) < 0.05, six.to_dict("records")
        assert float(six.iloc[0]["haplotypes_agree_if_1_and_2_are_swapped"]) > 0.95, \
            f"the swapped fixture should agree almost perfectly the other way round: {six.to_dict('records')}"
        assert int(six.iloc[0]["informative_heterozygous_haplotype_pairs"]) > 0, \
            "no informative marker was found, so the agreement figure means nothing"
        fifteen = pd.read_csv(os.path.join(tables, "V37_15.csv"))
        assert fifteen.iloc[-1]["verdict"] == "STOP", f"the summary says GO on a swapped file: {fifteen.iloc[-1]}"
        for t in ("V37_9.csv", "V37_10.csv"):
            assert t not in got, f"{t} was written although the haplotypes do not line up: {got}"
        print(f"topic 37 gate: swapped phase caught, agreement "
              f"{float(six.iloc[0]['haplotypes_agree_as_they_stand']):.3f}, {len(got)} tables and then it stopped")
        return
    for t in ("V37_A1.csv", "V37_A2.csv", "V37_A3.csv", "V37_A4.csv", "V37_5.csv", "V37_6.csv", "V37_6b.csv",
              "V37_6d.csv", "V37_7.csv", "V37_8.csv", "V37_9.csv", "V37_9a.csv", "V37_9b.csv", "V37_10.csv",
              "V37_11.csv", "V37_13.csv", "V37_14.csv", "V37_15.csv"):
        assert t in got, f"{t} was not written: the cell stopped before it ({got})"
    # The gates split into two kinds on this fixture, and the split is the point. Everything about whether the
    # DATA can answer the question must pass; the gates about whether there is ENOUGH data must stop, because 600
    # synthetic people cannot reach 1,000 cases and are not meant to. A fixture that reached GO would mean the
    # power gates had stopped biting.
    fifteen = pd.read_csv(os.path.join(tables, "V37_15.csv")).set_index("gate")
    integrity = ["local-ancestry release readable", "all five SLC16A11 SNPs in the phased callset",
                 "PNPLA3 rs738409 in the phased callset", "haplotype orientation agrees (table 6b)",
                 "per-sample phase continuity on both flanks (table 6d)", "genome-wide ancestry linked",
                 "relatedness filter applied"]
    for g in integrity:
        assert fifteen.loc[g, "verdict"] == "pass", f"{g}: {fifteen.loc[g].to_dict()}"
    assert fifteen.loc[f"at least {1000:,} cases with an ancestry call", "verdict"] == ("pass" if sufficient else "STOP")
    if collinear_ancestry:
        # Either the design loses rank (no precision can be computed at all) or the inflation is reported and
        # breaches the bound. Both are a STOP; which one happens depends on how exactly the two coincide.
        twelve_a = pd.read_csv(os.path.join(tables, "V37_12a.csv")).iloc[0]
        vif = pd.to_numeric(pd.Series([twelve_a["variance_inflation_from_adjustment"]]), errors="coerce").iloc[0]
        assert str(twelve_a["design_is_full_rank"]) == "NO" or not (vif <= 10), \
            f"an exposure identical to its ancestry term was reported as separable: {twelve_a.to_dict()}"
        assert fifteen.loc["exposure separable from the adjustment set, VIF at most 10 (table 12a)",
                           "verdict"] == "STOP"
        assert fifteen.iloc[-1]["verdict"] == "STOP"
        assert ns["OUT"].get("fitted") is None, "a model was fitted on a design whose exposure is its covariate"
        return
    if low_carrier_cases:
        assert fifteen.loc["at least 50 liver cases with the risk haplotype", "verdict"] == "STOP"
        assert fifteen.iloc[-1]["verdict"] == "STOP"
        assert ns["OUT"].get("fitted") is None
        return
    assert fifteen.loc["investigator reviewed current draft for conditional exploratory fit","verdict"] == ("pass" if reviewed else "STOP")
    assert fifteen.iloc[-1]["verdict"] == ("GO" if sufficient and reviewed else "STOP"), fifteen.to_dict("index")
    if not reviewed:
        assert ns["OUT"].get("fitted") is None
        return

    # The relatedness filter removed exactly the flagged samples, and they are out of the analysed set.
    nine_a = pd.read_csv(os.path.join(tables, "V37_9a.csv"))
    removed = nine_a.loc[nine_a["check"].str.startswith("related"), "people_removed"].iloc[0]
    assert int(float(str(removed).replace("<=20", "0"))) == len(flagged), \
        f"{removed} removed against {len(flagged)} flagged"
    # Table 13 is the plan, fitted: every analysis it declares and no analysis it does not.
    thirteen = pd.read_csv(os.path.join(tables, "V37_13.csv"))
    plan = pd.read_csv(os.path.join(tables, "V37_A4.csv"))
    assert len(thirteen) == len(plan), \
        f"table 13 fitted {len(thirteen)} analyses against the {len(plan)} table A4 declares"
    assert list(thirteen["analysis"]) == list(plan["analysis"]), \
        "table 13 is not the plan in the plan's own order, so something was added or reordered after the fact"
    assert set(thirteen["family"]) == {"primary", "secondary", "negative_control", "sensitivity"}, \
        f"the fitted families do not match the plan: {sorted(set(thirteen['family']))}"
    assert thirteen["alpha"].nunique() == 2, "the multiplicity correction is not reaching the fitted table"
    # The join, the conditional table and the fit all have to have run on numbers, not on an empty frame.
    nine = pd.read_csv(os.path.join(tables, "V37_9.csv"))
    assert int(str(nine.iloc[0]["people_joined_to_the_CDR"]).replace("<=20", "0")) == n, nine.to_dict("records")
    ten = pd.read_csv(os.path.join(tables, "V37_10.csv"))
    assert len(ten) == 9 and ten["liver_disease"].astype(str).ne("").all(), ten.to_dict("records")
    thirteen = pd.read_csv(os.path.join(tables, "V37_13.csv"))
    primary = thirteen.loc[thirteen["family"].eq("primary")].iloc[0]
    if sufficient:
        assert primary["status"] == "estimated", primary.to_dict()
        assert primary["local_reference"].startswith("local_")
        a = ns["OUT"]["a"]
        assert a.filter(regex=r"^local_").drop(columns="local_complete").sum(axis=1).eq(2).all()
        assert a.filter(regex=r"^local_").drop(columns="local_complete").nunique().gt(1).any()
        if ancestry == "admix":
            assert primary["global_reference"].startswith("genome_admix")
        else:
            assert pd.isna(primary["global_reference"]) or primary["global_reference"] == ""
    else:
        assert thirteen["status"].eq("not fitted: prefit gate STOP").all(), thirteen.to_dict("records")
    bqcheck.assert_masked(tables)
    frame = C.load_state("v37_frame")
    assert {"five_snp", "two_snp", "pnpla3", "risk_haplotype_ancestry", "liver"} <= set(frame.columns), frame.columns
    assert frame["pnpla3"].notna().any(), "PNPLA3 was read as missing for everyone"
    print(f"topic 37 cell: {len(got)} tables written, join {int(nine.iloc[0]['people_joined_to_the_CDR']):,} people, "
          f"{len(thirteen)} exploratory models, none of them on a hidden count")


def main():
    # Nested as the real release is, so that the folder two rungs up is the `aux` that holds `phasing/` beside it.
    d = os.path.join(tempfile.mkdtemp(prefix="flare37_"), "local_ancestry_inference", "v9")
    os.makedirs(d)
    haps = panel()
    vcf, positions = write_fixture(d, haps, F.SLC16A11)
    size = F.object_size(vcf)

    meta, samples = F.header(vcf, size)
    assert samples == SAMPLES, "the sample columns are not the ones the header names"
    codes, agree = F.ancestry_codes(d, meta)
    assert codes[1] == "amr" and codes[3] == "afr", codes
    assert agree is True, "the VCF's own ##ANCESTRY line disagrees with ancestry_groups.tsv and was not flagged"

    # Every window of the fixture, against a plain scan of it: the index must find exactly the records inside.
    scan = sorted(positions)
    for beg in range(min(scan) - 2000, max(scan) + 2000, 137):
        for width in (0, 350, 4000):
            got = [int(r[1]) for r in F.fetch(vcf, CHROM, beg, beg + width, size, max_records=50)]
            want = [p for p in scan if beg <= p <= beg + width]
            assert got == want, f"window {beg}-{beg + width}: {got} is not {want}"
    # The index spells the chromosome one way; a caller may spell it the other. Both must find the same records.
    assert ([int(r[1]) for r in F.fetch(vcf, "17", min(positions), max(positions), size, max_records=50)]
            == [int(r[1]) for r in F.fetch(vcf, CHROM, min(positions), max(positions), size, max_records=50)])

    gene = F.read_gene(d, CHROM, F.SLC16A11)
    assert [s[0] for s in gene["snps"]] == [s[0] for s in F.SLC16A11], \
        f"the window did not hold all five SNPs: {[s[0] for s in gene['snps']]}"
    assert gene["sites_in_window"] > len(F.SLC16A11), "the neighbouring sites were not read at all"

    kind, anc, diag = F.classify(gene)
    k = kind.reshape(-1)
    # What the panel says each haplotype is, under the rules the caller follows: a missing or unphased GT is one
    # cell of the VCF and hides BOTH haplotypes of that person; an ancestry that changes inside the gene hides the
    # one haplotype it changed on.
    truth = np.array([h[0] for h in haps])
    hidden = np.isin(truth, ["missing_gt", "unphased"]).reshape(-1, 2).any(axis=1).repeat(2)
    expect = np.where(hidden | np.isin(truth, ["switch"]), "missing", truth)
    for name in ("five_snp", "two_snp", "reference", "other", "missing"):
        want, got = int((expect == name).sum()), int((k == name).sum())
        assert got == want, f"{name}: {got} haplotypes called, {want} built into the panel"
    assert diag["missing_or_unphased"] == int(hidden.sum()), diag
    assert diag["ancestry_switch_inside_gene"] == int(((truth == "switch") & ~hidden).sum()), diag
    amr = anc.reshape(-1)[k == "five_snp"]
    assert (amr == 1).all(), "the risk haplotype's ancestry was not read from the same haplotype as its alleles"

    # The two-SNP haplotype shares D127G and L187L with the risk haplotype: a caller that ignored the three
    # haplotype-specific SNPs would report every one of them as a carrier haplotype. In real phased data (HGDP and
    # 1000 Genomes, gnomAD's panel, read on 2026-12-24) that pattern is 40 percent of African haplotypes against
    # 0.15 percent five-SNP, so the two are not a detail: confusing them would invent the whole exposure.
    shared = int((k == "five_snp").sum()) + int((k == "two_snp").sum())
    assert int((k == "five_snp").sum()) < shared / 2, "the shared-allele haplotype is being called as risk"

    # Without the haplotype-specific SNPs the caller must refuse rather than guess.
    thin = dict(gene)
    keep = [i for i, s in enumerate(gene["snps"]) if not s[5]]
    thin["snps"] = [gene["snps"][i] for i in keep]
    thin["g"], thin["a"] = gene["g"][keep], gene["a"][keep]
    try:
        F.classify(thin)
        raise AssertionError("classify() called haplotypes with only the two shared SNPs in the file")
    except ValueError as exc:
        assert "rs117767867" in str(exc) and "cannot be called from a subset" in str(exc), exc

    # Four of the five is still not the five-SNP haplotype. This is the case the real run produced and the one a
    # permissive classify would mislabel: every SNP it CAN see carries the risk allele, so `(g == 1).all()` is true
    # over the subset and the count comes out as `five_snp` with nothing to show it was a proxy.
    for drop_one in range(len(gene["snps"])):
        keep = [i for i in range(len(gene["snps"])) if i != drop_one]
        part = dict(gene, snps=[gene["snps"][i] for i in keep],
                    g=gene["g"][keep], a=gene["a"][keep])
        try:
            F.classify(part)
            raise AssertionError(f"classify() called the haplotype with {gene['snps'][drop_one][0]} missing")
        except ValueError as exc:
            assert gene["snps"][drop_one][0] in str(exc), exc
    print(f"  classify: refuses every 4-of-5 subset, naming the missing SNP")

    # A FORMAT without AN1/AN2 is not FLARE output, and saying so beats reading some other field as ancestry.
    try:
        F.calls(["chr17", "7041768", "x", "G", "T", ".", ".", ".", "GT:DS"], "T", 1)
        raise AssertionError("a FORMAT with no ancestry fields was accepted")
    except ValueError as exc:
        assert "AN1" in str(exc), exc

    discovery(d)
    contract(d)
    genome_ancestry(os.path.dirname(os.path.dirname(d)))
    status(d, haps)
    continuity(d, haps)
    dense(d, haps)
    cell(d, haps, overlap=SAMPLES[:12])
    cell(d, haps)
    # The same study, with the phased callset's haplotypes the other way round: the gate has to catch it.
    swapped = os.path.join(tempfile.mkdtemp(prefix="flare37_swap_"), "local_ancestry_inference", "v9")
    os.makedirs(swapped)
    write_fixture(swapped, haps, F.SLC16A11)
    cell(swapped, haps, swap=True)
    # Large synthetic fixture clears the actual liver case and carrier case thresholds. Both distinct
    # compositional reference blocks are exercised by the ADMIX fallback.
    original = SAMPLES[:]
    try:
        SAMPLES[:] = [str(2_000_000 + i) for i in range(3600)]
        big = os.path.join(tempfile.mkdtemp(prefix="flare37_big_"), "local_ancestry_inference", "v9")
        os.makedirs(big)
        big_haps = panel()
        write_fixture(big, big_haps, F.SLC16A11)
        cell(big, big_haps, sufficient=True, reviewed=False)
        cell(big, big_haps, sufficient=True, missing_genome=40)
        cell(big, big_haps, sufficient=True, ancestry="admix")
        cell(big, big_haps, sufficient=True, low_carrier_cases=True)
        cell(big, big_haps, sufficient=True, ancestry="none")
        cell(big, big_haps, sufficient=True, related=False)
        cell(big, big_haps, sufficient=True, malformed_related=True)
        # A release whose local ancestry IS the exposure. Every risk haplotype already sits on amr in this panel,
        # so taking amr away from every other haplotype makes the local-ancestry count equal the risk dosage. That
        # is this design's real hazard - a haplotype that arose on one background, adjusted for that background -
        # and on real data it is a matter of degree rather than an identity. The ancestry has to be written into
        # the FLARE fixture itself: the phased callset carries genotypes only, so rewriting the panel inside the
        # cell changed nothing and the gate passed a design whose exposure was its own covariate.
        coll_haps = [(k, g, (a if k == "five_snp" else (2 if a == 1 else a))) for k, g, a in big_haps]
        coll = os.path.join(tempfile.mkdtemp(prefix="flare37_coll_"), "local_ancestry_inference", "v9")
        os.makedirs(coll)
        write_fixture(coll, coll_haps, F.SLC16A11)
        cell(coll, coll_haps, sufficient=True, collinear_ancestry=True)
    finally:
        SAMPLES[:] = original
    print(f"topic 37 reader: {len(scan)} records, {len(SAMPLES)} samples, "
          f"{int((k == 'five_snp').sum())} risk haplotypes, {int((k == 'two_snp').sum())} African two-SNP, "
          f"{diag['missing_or_unphased']} missing or unphased, "
          f"{diag['ancestry_switch_inside_gene']} ancestry switches - all as built")
    print("OK")


if __name__ == "__main__":
    main()
