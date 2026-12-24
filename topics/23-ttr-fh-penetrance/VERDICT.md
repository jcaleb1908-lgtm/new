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

## Second run, 2026-12-24 (fixed code, CDR v9 `C2025Q4R6`, UTI workspace)

**Tables 5 and 6 came back, and this is now the lead topic.** The nested person list is read correctly, every
abandon condition passes, and no Hail was needed.

- **TTR V142I**: 3,941 carriers, 2,572 with an EHR visit, 315 with a heart-failure code, 282 with carpal tunnel,
  and **62 with any amyloidosis code at all**. Of the 315 with heart failure, 44 also have an amyloidosis code.
- **Familial hypercholesterolaemia** (LDLR 215 pathogenic variants, APOB 53): 1,665 carriers, 1,056 with an EHR
  visit, 331 with cardiovascular disease, 217 with LDL at or above 190, and **90 with an FH code**.
- Both named variants were confirmed by rs number and protein change. LDLR has no single named variant, which is
  why its "carriers of the named variant" column is zero and its 1,038 carriers are spread over 215 variants.

Penetrance itself is published for FH, and V142I with heart failure was covered in a pooled analysis that
included All of Us (PMID 39520444). What this run shows is **recognition**: most carriers who have the disease
coded do not have the diagnosis that explains it. That is the study, it is large, and it costs one more query.
