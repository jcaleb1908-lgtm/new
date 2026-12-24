# Verdict: topic 18 - heat and PM2.5 as triggers of asthma, COPD and stroke visits

**Verdict: PROBABLY STOP as a trigger study, for a different reason than before.** Written 2026-12-24. The first read
said the CHEL linkage was not in this CDR. It is loaded (`C_v9_R2_clad_chel_hex_offcycle`), but everything found about
it describes area indicators for whole years (2022 and 2024), and a trigger study needs a value for each day.
**What decides it:** the cell reads the time column. A date column with 300 or more distinct dates means the
case-crossover can be written; anything less prints STOP.
**What is left after a STOP:** long-term area exposure and new asthma or COPD. That is countable, and is a weaker
question: the exposure is the area's, two time points cannot show change, and similar All of Us work exists for PM2.5
by three-digit ZIP and cardiovascular disease ([PMID 39158908](https://pubmed.ncbi.nlm.nih.gov/39158908/)).
**Another route, not built:** daily temperature and PM2.5 joined from outside by three-digit ZIP and date, as a
2026 preprint did ([arXiv 2607.22640](https://arxiv.org/abs/2607.22640)). It needs an outside file and a coarse area.

CODE: `V18_environment_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "18"`. It counts, prints the condition for
abandoning the topic, and fits nothing. Tested offline only, on synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and decided: **STOP as a trigger study.** The CHEL linkage is loaded. Its two area tables hold 929
rows each, one per hex area, for whole years (2022 and 2024), and the location history holds 685,767 rows with 94
distinct dates. A case-crossover needs a value per day; this has one per release. What is left is long-term area
exposure: 347,136 linked people with an EHR record, among them 13,270 asthma and 10,406 COPD cases first coded after
enrolment, which is the weaker question this verdict already described.
