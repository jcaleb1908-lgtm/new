# Verdict: topic 10 - zoster, antivirals and vaccination equity

**Verdict: DROP the vaccination half.** A 2023 claims study of 4.12 million people covers recombinant zoster vaccine
coverage, and All of Us captures only vaccines given inside contributing systems, so any uptake figure is a floor.
**Binding constraint:** ascertainment of vaccination, and of antiviral timing within 72 hours from prescription records.
**Analytic N [estimate]:** 5,000-15,000 zoster cases [guess]; `P02_counts.py` prints the antiviral-within-3-days count.
**Worth publishing:** low. The antiviral-timing and PHN half could stand alone if the counts are strong.

CODE: `V10_zoster_phn.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "10"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.
