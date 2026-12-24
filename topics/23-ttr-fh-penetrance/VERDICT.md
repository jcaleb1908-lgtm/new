# Verdict: topic 23 - genotype-first TTR V142I (V122I), LDLR and APOB

**Verdict: COUNT IT, reshaped to recognition. No Hail needed for the counting stage.** Rewritten 2026-12-24: it was
parked because it seemed to need Hail. The variant annotation table for CDR v9 is loaded (`variant_annotation_table_CDRv9`),
and it gives carriers per variant. The CDR also lists `cb_variant_to_person`, which would say who they are if it is
filled; that is not confirmed.
**The question left open:** of TTR V142I carriers with heart failure or carpal tunnel syndrome, how many have an
amyloidosis diagnosis at all?
**Not new:** FH penetrance in All of Us is reported as published, and V142I with heart failure was studied in a pooled
analysis that included All of Us ([PMID 39520444](https://pubmed.ncbi.nlm.nih.gov/39520444/)). A plain penetrance paper is out.
**What can kill it:** fewer than 300 carriers with EHR data, fewer than 50 with heart failure, or
`cb_variant_to_person` empty. In the last case carriers are only projected, the cell prints NOT DECIDED, and the topic
goes back to needing Hail.
**Limit:** heart failure codes cannot separate amyloid cardiomyopathy from other causes, and there is no imaging.

CODE: `V23_penetrance_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "23"`. It counts, prints the condition for
abandoning the topic, and fits nothing. Tested offline only, on synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran in part. The annotation side worked: both named variants were confirmed by rs number and protein
change, TTR has thousands of carriers of pathogenic or likely pathogenic variants (nearly all of them V142I, and
most on African-ancestry chromosomes), LDLR about a thousand across 215 variants, and APOB several hundred. The
carrier-by-person part failed, which left tables 5 and 6 empty and the topic undecided: `cb_variant_to_person` is
populated, but its person list is a RECORD holding `list`/`element` rather than a plain array, so the query was
malformed. Fixed. **Re-run for tables 5 and 6**, which are the ones that answer the question — how often carriers
with heart failure or carpal tunnel syndrome have an amyloidosis diagnosis at all.
