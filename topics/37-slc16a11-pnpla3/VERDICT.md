# VERDICT — SLC16A11 and PNPLA3 on type 2 diabetes and MASLD
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Yes. Large Hispanic/Latino WGS cohort, well-captured T2D, lab-backed MASLD, no scarce modality.
IS IT WORTH IT: Probably, if framed as SLC16A11's independent contribution after conditioning on PNPLA3.
WHY: Both models kept it, and it is the only candidate with no modality bottleneck at all. The risk is that it is a dressed-up replication rather than a new question.
NEXT: Third job, and possibly the safest of the three to actually finish.

CODE: `V37_slc16a11_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "37"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and decided: **ABANDON.** No local-ancestry dataset, and global ancestry cannot stand in for the
primary analysis. The case side is ample: 33,312 people have two liver-disease codes 30 or more days apart, 7,563
have cirrhosis or its complications, and 14,292 have liver disease and diabetes together. SLC16A11 also needs phase
for its five-SNP haplotype, which `cb_variant_to_person` does not carry. What is left without local ancestry is two
replications, one of them already published in All of Us.

## Unparked for the genomics workspace, 2026-12-25

The ABANDON above was right for RUTI and is **not** a drop. Two things changed:

1. **The asset exists, and not as a workspace upload.** The v9 FLARE local-ancestry release sits in the shared
   Controlled Tier data bucket, `gs://vwb-aou-datasets-controlled/v9/wgs/short_read/snpindel/aux/
   local_ancestry_inference/v9/`, as `local/chr1..chr22.anc.vcf.gz` with `.tbi` indexes, `global/chrN.global.anc.gz`,
   `sample_ids.txt` and `ancestry_groups.tsv`. chr17 (SLC16A11) and chr22 (PNPLA3) are both there. It covers 329,756
   putatively admixed samples, not the whole 747,029-person CDR, so the denominator for this topic is that release,
   and the funnel has to show it. Whether *this* workspace has the bucket attached is the one open question, and it
   is a free check: step 1 of the run. `reference/AOU_V9_LOCAL_ANCESTRY.md` has the layout, the ancestry codes and
   the cohort size, read off the release's own `readme.txt`; it also records that the bucket comes as a REFERENCED
   workspace resource mounted at `~/workspace/vwb-aou-datasets-controlled-v9`. `find_aux` tries the mounts before
   any `gs://` path, so where that mount exists the cell finds the release itself and makes no requester-pays call.
2. **Phase is no longer missing.** FLARE's output VCF carries the phased input genotypes *and* the per-haplotype
   ancestry calls (`AN1`/`AN2`) in the same record, so GT and ancestry are on the same chromosome by construction -
   the thing `cb_variant_to_person` cannot give. `code/flare37.py` reads those files directly through their tabix
   index with HTTP range requests: no Hail, no Dataproc, no pysam, no copy of a 121 GiB file. A gene window is a few
   MB and a few seconds.

So the cell is now counts **and** genomics: five-SNP haplotype per person, conditional on PNPLA3 rs738409, with the
local ancestry of the risk haplotype itself. `classify` is not decoration - in the phased HGDP+1000G panel the
five-SNP haplotype is 25.2% of AMR haplotypes but the two-SNP (D127G+L187L only) pattern is 39.7% of AFR ones, so a
caller that ignored the three haplotype-specific SNPs would invent the exposure in African-ancestry haplotypes. Table
11 keeps that pattern as the negative control.

Tested offline against a hand-built BGZF+tabix fixture (`code/test_synthetic.py`), and the reader checked against
pysam on a real 17 GB public gnomAD VCF (`tests/real_pysam_check.py`): same records, same counts, and the
end-of-chromosome window that used to return HTTP 416 now reads clean. Still never run against All of Us data.
