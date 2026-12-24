# Verdict: topic 24 - genotype-first NOTCH3 (CADASIL) penetrance, stroke and migraine

**Verdict: PARKED, and the cheapest of the four to revive.** Written 2026-12-24, after the UTI run. Source: the topic
file (`G9C + A10`, split from topic 23 by organ system). No count has been run for it, and no cell is written.

**The question:** among carriers of cysteine-altering NOTCH3 variants in EGF-like repeat domains, how many have any
stroke, migraine with aura or white-matter-disease code at all - the recognition question, not the risk question.
Population carrier rates are far higher than clinical CADASIL, so the gap between carrying and being diagnosed is
the finding.

**What it needs, and what the UTI workspace has:** exactly what topic 23 uses - the variant annotation table (loaded,
5.57 billion rows) and `cb_variant_to_person` (loaded, 1.6 billion rows). **No Hail is needed.** What it also needs,
and 23 does not, is variant curation: the exposure is "cysteine-altering, in an EGFr domain", which means reading
the protein change and the exon for every NOTCH3 variant rather than trusting a ClinVar label. That curation is the
study, and it is why this was split off rather than bolted onto 23.

**What to do first:** re-run `V23_penetrance_counts.py` with the fixed carrier query (`2a97c50`). If its tables 5 and
6 come back, the same route answers this topic, and a `V24` cell is a copy of V23 with a curated variant list in
place of the ClinVar filter.

**Binding constraint if it does run:** EGFr-domain boundaries and cysteine positions have to come from a published
reference, not from a regular expression over the protein-change string.

CODE: none yet. It waits on V23's tables 5 and 6.
