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
