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
