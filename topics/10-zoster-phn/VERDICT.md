# Verdict: topic 10 - zoster, antivirals and vaccination equity

**Current decision (2026-12-25): GO, conditional, for one narrow question.** Does recorded systemic antiviral treatment from 1
day before to 3 days after a first zoster code differ by race and ethnicity? Protocol `PROTOCOL.md`, code `code/RUN_Z10.py`, how
to run `README.md`. Novelty is narrow (`literature/NOVELTY.md`). Not run yet. Postherpetic neuralgia is descriptive only.

**The numbers below from 2026-12-24 must not be cited.** That cell used each person's first antiviral *ever*, so people treated
years earlier for herpes simplex were counted as untreated. `V10_zoster_phn.py` is retired and now only points here.

---

*Earlier record, kept as written:*

**Verdict: DROP the vaccination half.** A 2023 claims study of 4.12 million people covers recombinant zoster vaccine
coverage, and All of Us captures only vaccines given inside contributing systems, so any uptake figure is a floor.
**Binding constraint:** ascertainment of vaccination, and of antiviral timing within 72 hours from prescription records.
**Analytic N [estimate]:** 5,000-15,000 zoster cases [guess]; `P02_counts.py` prints the antiviral-within-3-days count.
**Worth publishing:** low. The antiviral-timing and PHN half could stand alone if the counts are strong.

CODE: `V10_zoster_phn.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "10"` in RUN_PM_IN_WORKBENCH.py. It is a full analysis: it prints its own feasibility gate first and fits nothing unless that gate passes. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran. 17,706 people have a zoster code, 7,454 have an antiviral within three days, and about 500 have
postherpetic neuralgia coded between 30 and 365 days afterwards. Black and Hispanic participants are treated early
about 9 percent less often than White participants, adjusted. Early treatment is associated with MORE postherpetic
neuralgia (ratio about 1.5), which is confounding by how fast someone sought care, not an effect: the people who
present within 72 hours are the people whose pain was worst. **Still a go** for the treatment-timing half; the PHN
half is a cautionary analysis at best, and should be written as one.
