# Verdict: topic 17 - wearables before a Parkinson's or dementia diagnosis

**Verdict: RUN THE COUNT, expect Parkinson's to be thin.** Rewritten 2026-12-24. Two sources are loaded: the CDR's own
Fitbit tables (activity, sleep, heart rate) and the separate HealthKit release `C_V9_R6_offcycle_healthkit` (activity,
heart rate and device; no sleep; about 20,000 people by the programme's newsletter). The Fitbit tables do more for this
topic, because they are larger and reach further back.
**The question:** how many people had at least 30 days of wear between 5 and 1 years before their first code?
**What can kill it:** fewer than 50 such people for a diagnosis (ABANDON); 50 to 99 supports a description only.
**Limits:** the first code is not the onset, device owners are not typical participants, and wear can stop because of
the illness itself.
**Worth publishing:** medium. No All of Us wearable study of Parkinson's was found; UK Biobank has done it with
research accelerometers, so the new part would be years of consumer-device data in a more diverse cohort.
**Corrected in the cell:** the old version searched dataset names for "fitbit" and would have printed ABANDON.

CODE: `V17_prodromal_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "17"`. It counts, prints the condition for
abandoning the topic, and fits nothing. Tested offline only, on synthetic data.
