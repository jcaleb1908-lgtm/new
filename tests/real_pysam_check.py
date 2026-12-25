"""Check topic 37's VCF reader against pysam on a real bgzipped VCF. Needs the network and pysam, so it is NOT part
of the offline suites: run it by hand when flare37.py's BGZF or tabix code changes.

    pip install pysam && python3 tests/real_pysam_check.py

What it does: reads the SLC16A11 window, the PNPLA3 site, a window at the very end of chr17 (the case that used to
return HTTP 416) and an empty window from gnomAD v4.1 - a public 17 GB file, no participant data and no All of Us
credentials - with flare37's own reader, then with pysam, and compares the records. The reader's Google Storage
helpers are swapped for plain HTTPS range requests here, because the gnomAD release is served over https and the
point of the check is the parsing, not gcloud.

Expected, as of 2026-12-24:

    chr17 7041768 7043011   mine 316  pysam 316  SAME       (the five SLC16A11 SNPs' window)
    chr22 43928847 43928847 mine 2    pysam 2    SAME       (rs738409, two records at that position)
    chr17 83200000 83257441 mine ValueError  pysam 16199  CAPPED  (the last 57 kb: more than max_records, and
                                                                    the reader refuses rather than truncate)
    chr17 1 2000            mine 0    pysam 0    SAME       (before the first record)

Any DIFFERENT line is a bug in flare37, not in the expectation.
"""
import sys
import time
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "topics" / "37-slc16a11-pnpla3" / "code"))
import flare37 as F  # noqa: E402

try:
    import pysam
except ImportError:
    sys.exit("pysam is not installed: pip install pysam, then run this again")

BASE = ("https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/"
        "gnomad.genomes.v4.1.sites.%s.vcf.bgz")
CASES = [("chr17", 7041768, 7043011, "the five SLC16A11 SNPs"),
         ("chr22", 43928847, 43928847, "rs738409 (PNPLA3 I148M)"),
         ("chr17", 83200000, 83257441, "the last 57 kb of chr17, past the final record"),
         ("chr17", 1, 2000, "before the first record")]
CAP = 5000

read = [0]


def _range(path, start, length):
    req = urllib.request.Request(path, headers={"Range": f"bytes={start}-{start + length - 1}"})
    data = urllib.request.urlopen(req).read()
    read[0] += len(data)
    return data


F.read_range = _range
F.read_all = lambda path: urllib.request.urlopen(path).read()
F.object_size = lambda path: int(urllib.request.urlopen(
    urllib.request.Request(path, method="HEAD")).headers["Content-Length"])
F.BLOCK = 1 << 20          # 1 MiB: gnomAD's blocks are dense and the whole point is to read as little as possible

bad = 0
for chrom, start, end, what in CASES:
    read[0], clock = 0, time.time()
    url = BASE % chrom
    refused = ""
    try:
        mine = [(r[0], int(r[1]), r[3], r[4]) for r in F.fetch(url, chrom, start, end, max_records=CAP)]
    except ValueError as exc:            # the cap refuses the window rather than truncate it, which is the design:
        mine, refused = [], str(exc)     # a silently short answer would read as "this gene has fewer variants"
    except Exception as exc:                                  # noqa: BLE001 - the comparison is the report
        mine, refused = [], f"{type(exc).__name__}: {exc}"
    ref = [(r.chrom, r.pos, r.ref, ",".join(r.alts or ".")) for r in pysam.VariantFile(url).fetch(chrom, start - 1, end)
           if start <= r.pos <= end]
    if refused:
        verdict = "CAPPED" if len(ref) > CAP and "more than" in refused else "DIFFERENT"
    else:
        verdict = "DIFFERENT" if len(ref) > CAP else ("SAME" if mine == ref else "DIFFERENT")
    bad += verdict == "DIFFERENT"
    print(f"{chrom}:{start}-{end}  mine {refused or len(mine)}  pysam {len(ref)}  {verdict}"
          f"   [{read[0] / 1e6:.1f} MB, {time.time() - clock:.0f} s]  {what}")

print("OK" if not bad else f"{bad} case(s) DIFFERENT: flare37 does not read this file the way pysam does")
sys.exit(1 if bad else 0)
