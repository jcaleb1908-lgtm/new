# VERDICT — APOE e4 by local ancestry on continuous cognition
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Both models say yes, but ChatGPT rates it CONDITIONAL with substantial risk of being underpowered.
IS IT WORTH IT: Yes if it is powered.
WHY: The strongest signal of the night: the only two topics both models independently kept are this and 27. But a prior HCHS/SOL interaction test was null, so this may be powered only to produce another null. It also depends entirely on whether precomputed local ancestry is usable at a single locus.
NEXT: Second job. Settle the local ancestry question first, then the interaction-stratum counts.

CODE: `V36_apoe_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "36"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and decided: **ABANDON.** No local-ancestry asset is loaded in this workspace, and the whole design is
an interaction with it. Everything else is here: 66,610 people have a cognitive assessment, 48,442 of them were 50
or over at the first one, and the flanker tables carry per-sitting scores. If the documented coverage were
proportional, the intersection would be about 29,800 people, which would be enough for a 0.076 SD difference - the
literature's effect of interest is 0.05 to 0.10 SD, so the design was marginal even before the asset turned out to
be missing. Revivable if local ancestry is added to the Controlled Tier workspace.

## The data is here, and it is readable, 2026-12-24

The workspace holds the local-ancestry release: `wgs/short_read/snpindel/aux/local_ancestry_inference/v9/`, nine
rungs below the bucket root. Four probe runs read INDEX before anything looked that deep; the walk now does.

What the release is, from its own `readme.txt`: FLARE calls for the **putatively admixed subset of 329,756
samples** of v9, autosomes only, five reference groups in a fixed index order (`0 eas, 1 amr, 2 eur, 3 afr,
4 sas`). That subset, not the CDR's 747,029, is the ceiling on this study.

What makes it affordable: `local/chrN.anc.vcf.gz` is 121 GiB for chr1, and beside each one is a tabix index of
about 110 KB. APOE's window on chr19 is 5 kb, so the exposure is a range query reading that window's bytes - no
Hail, no Dataproc, no copy. The bucket mounts at `~/workspace/<resource-id>`, so the slice runs through the mount.

`V36_apoe_counts.py` now reads it: it finds the release on the mount, reads the ancestry codes and FORMAT keys from
the release's own files, checks that the sample IDs join to `person_id` before counting anything that depends on
them, slices the APOE window, and reports the ancestry background of each person's two haplotypes at the anchor
record - never pooled, because the difference between them is the study. `localanc.py` holds the reading; the
offline suite runs it against a release of the same shape with a `tabix` on PATH.

Still unread, and the next thing after the counts: `aux/phasing/`. The claim is about the ancestry of the
chromosome carrying e4, so the variant call and the ancestry call have to refer to the same haplotype, and nothing
in the output shows it when they do not.

## It ran, and it is feasible, 2026-12-25

The cell ran end to end in the topic-36 workspace and every abandon condition came back ok. No counts are repeated
here: they are in that run's masked `ALL_TABLES.txt`, which is where a count of people belongs.

What the run established, beyond the counts:

- The release's sample IDs **join to `person_id`** for every sample it covers. This was the study's single point of
  failure and it is no longer open: without it none of the counting meant anything.
- The APOE window holds **six records**, and effectively everyone in the release carries the same pair of ancestry
  calls at all six. Local-ancestry segments run far longer than five kilobases, which was always the assumption; it
  is now a measured fact for this locus, so anchoring the background on one record is sound.
- **Eleven ancestry backgrounds** clear 21 people at APOE. Four are large enough to carry a comparison: both
  haplotypes European, both African, African/European and American/European. The remaining seven are real but too
  small to answer anything on their own.
- Smallest detectable ancestry-dependent difference, at 80% power and a 25% carrier rate: **0.067 SD** for the
  European background, **0.090** for African, **0.102** for African/European, **0.110** for American/European. The
  effect the literature reports is 0.05 to 0.10 SD. So the two homozygous backgrounds are inside the window, the
  admixed pair comparisons sit on its edge, and every figure gets worse once covariates, relatedness and ancestry
  imbalance are taken into account. This study can see a difference at the top of the published range, not a
  small one.
- The cognitive battery's participants are covered by the release at a **lower rate than the sequenced cohort as a
  whole**. The release is the admixed subset by design, so the battery skews away from it. That is a limitation to
  state in any write-up, not a bug.

### What is still unread, and must be before any association is fitted

1. **`aux/phasing/`.** The ancestry call and the variant call have to refer to the same haplotype. Nothing in this
   run establishes that they do.
2. **APOE carrier status itself.** Table 9's carrier rate is assumed, not read. The variant annotation ships as
   `vat_complete.bgz.tsv.gz` with a `.tbi`, so reading it is a range query rather than a scan of the 5.57-billion-row
   BigQuery table - which is the difference between a few cents and the whole remaining budget.
