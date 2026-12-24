# Verdict: topic 34 - biospecimen representation cascade

**Verdict: DO, and it is the lead study.** No prior All of Us availability audit was found (ChatGPT's novelty search,
unverified by me). The sharp question is not how many specimens exist but whether demographic representation
deteriorates from an EHR-defined disease cohort to the subset of it with usable plasma or serum.
**Binding constraint:** the biospecimen table itself. The dataset `C_V9_R3_aou_biospecimen` is listed on the official
Data Dictionaries page, but the table inside it is unconfirmed: `aou_sample_biospecimen` appears only as a v8
spreadsheet title, and that sheet's own Table Name column reads `participant_sample_availability`. `V34_biospecimen.py`
discovers the dataset, table and columns at run time and handles both shapes, so the morning run settles it for free.
**Analytic N [estimate]:** unknown until the run. v8 is documented at 370,000+ participants with samples, another
official page says 594,000+; the two disagree, so neither goes in a manuscript. Of ~2,500-5,000 lupus and ~2,000-3,000
Parkinson's cases [ChatGPT's guess], the usable-specimen subset has to stay above 21 per stratum to be shown at all.
**Worth publishing:** yes, as biobank-methods and research-equity work, with the pre-diagnostic window (topic 23) as
its second aim rather than a paper of its own. Every number is a masked count, so it needs almost no BigQuery.

CODE: `V34_biospecimen.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "34"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.
