# Fitbit × neurology — All of Us (Controlled Tier)

Stage: concept + code, before any real-data run. No participant data in this repo, ever: run folders (`runs/`) and every `*_INTERNAL*` file stay in the Workbench (`.gitignore` blocks them).

## Topics
| Cell | Question | Design | Exposure | Outcome |
|---|---|---|---|---|
| T1 | Does irregular or late sleep come before new migraine? | landmark cohort, Cox, lag 182 d (0, 365) | sleep-onset SD, traditional-onset share, duration, deep % | first migraine code (tier 2: second code or code + triptan/CGRP drug) |
| T2 | Do Fitbit measures drift in the 4 years before a Parkinson's diagnosis? | matched case-control (1:4, sex, birth year ±2), mixed models | monthly steps, lowest daily HR, sleep, onset SD, MVPA | first G20/332.0 code |
| T3 | Do sleep, heart rate and steps predict MCI/dementia (age ≥ 50)? | landmark cohort, Cox, lag 730 d (365, 1095) | onset SD, duration, deep %, lowest daily HR, steps | first dementia/MCI code or dementia drug |
| T4 | In type 2 diabetes, do more steps protect against neuropathy? | landmark cohort, Cox, lag 365 d (0, 730) | steps, MVPA, sedentary time | first E11.4x/E10.4x/250.6x/357.2 code |
| T5 | Does activity recovery after a first stroke predict recurrence or depression? | landmark at month 6 after stroke, Cox if ≥ 100 events | post-stroke steps (adjusted for pre), post/pre ratio | stroke code after month 6; incident depression |

## Run order in the Workbench (one folder, one run)
| Step | File | BigQuery | Output |
|---|---|---|---|
| 0 | `aou_core.py`, `fitneuro.py`, `landmark.py` | — | helpers |
| 1 | `F00_feasibility.py` | summary tables | masked counts per topic — **check before going on** |
| 2 | `F01_fitbit_exposures.py` | once | `state/fb_month_INTERNAL.parquet` |
| 3 | `F02_covariates_outcomes.py` | once | demo, dx, rx, visits, bmi, enroll, death state |
| 4 | `T1_migraine.py` … `T5_stroke.py` | none | masked tables in `runs/<run>/tables/ALL_TABLES.txt` |

```
%run F00_feasibility.py      # paste ALL_TABLES.txt to Claude before continuing
%run F01_fitbit_exposures.py
%run F02_covariates_outcomes.py
%run T1_migraine.py
%run T2_parkinson.py
%run T3_dementia.py
%run T4_neuropathy.py
%run T5_stroke.py
```
Set `C.CFG["cdr"]` by hand if `WORKSPACE_CDR` is empty (Workbench 2.0; see 8-AllOfUs `WORKBENCH-2.0-GUIDE.md`). Every query prints its scan size first and refuses above `MAX_GIB`. Intraday tables are not used.

## Definitions (shared)
- Valid day: ≥ 600 heart-rate minutes (sum of `minute_in_zone`). Valid night: main sleep 180–960 min asleep.
- Index: last day of the month in which a person reaches 180 valid days. Exposure window: first valid month to index month.
- "Resting HR" here is the lowest daily heart rate (`min_heart_rate`), a proxy, not Fitbit's resting HR.
- Sleep onset from `sleep_level.start_datetime` (time zone as stored; not checked).
- Code lists: `fitneuro.DX` / `fitneuro.RX` (source-code regexes). **Not yet validated** against published definitions.

## Known gaps handled here, not in the kit
`aou_core.py` is the 8-AllOfUs kit copy (commit 55676af), unchanged. Its `q()` does not normalize BigQuery nullable dtypes and `death_dates()` stops on duplicate primary death records, so `fitneuro.qn()` normalizes every result and `fitneuro.death_dates_earliest()` keeps the earliest primary date. Percentiles and medians of groups of ≤ 20 are blanked (`fitneuro.pctl_safe`). Constant covariates are dropped per model and listed in `dropped_constant`.

## Tests
`python tests/run_offline.py` runs every cell on synthetic data with BigQuery mocked (nullable dtypes, duplicate death rows) and planted effects. On 2026-12-24 all parts ran; the planted effects came back in the right direction (migraine HR 1.40 vs 1.49 planted; neuropathy HR 0.79 vs 0.78; Parkinson's step decline −528/y vs −600/y planted). Nothing has run on the real CDR.

## Open before results are used
1. F00 counts decide which topics stay.
2. Code lists checked against validated definitions (with PMIDs).
3. AL1–AL12 limitations paragraph per topic; site (`src_id`) sensitivity (AL7) not yet coded.
4. Protocol + IRB (lifecycle stages 3–4) before any manuscript.
