# Verdict: topic 34 - biospecimen representation cascade

**Verdict: RUN IT FIRST. The data are loaded.** Rewritten 2026-12-24: the earlier verdict called the table
unconfirmed because the probe only looked inside the CDR. The release is a dataset of its own in the workspace,
`C_V9_R3_aou_biospecimen`; official pages name the table `aou_sample_biospecimen` and list plasma, serum, genomic DNA
and collection dates ([support article](https://support.researchallofus.org/hc/en-us/articles/46911660573716), read as
search excerpts only).
**The question:** do the people with usable plasma or serum still look like the disease cohort they came from?
**What can kill it:** nearly everyone in the cohort has a specimen (the cell says "operations check only"), or the
specimen subset has the same composition (a null result, with the pre-diagnostic window left to report).
**Size:** unknown until the run. Official pages disagree (375,000+ with serum, 594,000+ participants in all), so
neither figure goes in a manuscript.
**Worth publishing:** yes, as a biobank-methods and equity paper. No earlier All of Us audit was found.
**Corrected in the cell:** the old version would have picked the CDR's own `specimen` table and its
`specimen_type_concept_id`, matched no plasma or serum, and reported a wrong "no specimens" answer.

CODE: `V34_biospecimen.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "34"`. It counts, prints the condition for
abandoning the topic, and fits one gated prevalence-ratio model. Tested offline only, on synthetic data.
