# Verdict: topic 17 - wearables before a first dementia diagnosis

**Verdict: DROPPED on power. Do not build or run it.** Decided 2026-12-25 by the Claude Code workstream under the
delegated brief; Jonathan can overrule it. The question is still open in All of Us, but too few people wore a device
long enough before a first dementia code to answer it. `topicmap.ON_HOLD` makes the runner refuse the old counting
cell. No analysis code was written, and no wearable result was seen before deciding.

**The question tested here:** in the years before a first recorded dementia diagnosis, do a person's own daily steps
fall faster than those of matched people without dementia?

- **Primary measure:** change in mean daily steps from an early window (5 to 2 years before) to a later one (2 to 1
  years before), cases minus controls, four controls each. The last year is left out because the work-up has begun.
- **Secondary, had it gone ahead:** sleep duration and the regularity of the daily rest-activity pattern.

## Why it is dropped

The first Workbench run found **147 people** with at least 30 days of wear between 5 and 1 years before a first
dementia code, Fitbit and HealthKit together. That is a ceiling: a within-person change needs wear in two windows, and
every such person is already among the 147. A second code to confirm the diagnosis, or a valid-day rule, lowers it more.

`code/power_gate.py` does the arithmetic (four controls each, 80% power, two-sided 5%):

| People with both windows | Smallest detectable extra fall, steps a day | Power for 317 | Power for 380 |
|---|---|---|---|
| 147 (the ceiling) | 480 (389 to 600) | 46% (32 to 63) | 60% (43 to 78) |
| 100 | 582 (472 to 727) | 33% (23 to 47) | 45% (31 to 62) |
| 75 | 672 (545 to 840) | 26% (18 to 37) | 35% (25 to 50) |

Brackets run over the three assumed spreads of a person's change: 1,506, 1,857 and 2,322 steps.

- **317 steps** is the extra fall in depression cases over their whole last year, in this same database (Zhang 2026).
- **380 steps** assumes the normal age decline, about 190 steps a year, doubles for two years before dementia.
- **More controls do not fix it.** With all 147 usable and unlimited controls, power for 380 steps is 70%.
- A null here would mean nothing, and a positive would probably be exaggerated.
- Sleep and rest-activity use the same people or fewer, so they are no way round it.

**How firm this is.** The effect sizes and spreads are assumptions from published work, not measurements in this
cohort. One corner comes close: with the lowest spread and all 147 usable, power for 380 steps is 78%, or 86% with
unlimited controls. A true extra fall above about 480 steps would be detectable at the ceiling. How many of the 147
have both windows was never counted; counting them can only lower the number, so it is not worth a run.

**Ways round it that were rejected**

- **Use only the last year before diagnosis.** That is the published depression design with the disease swapped, and
  the last year mixes early dementia with the work-up and other illness.
- **Add mild cognitive impairment to the outcome.** More events, but a different question, outside this brief.
- **Loosen the wear rule.** It adds people whose own averages are the noisiest.

**Reopen if** a later release has about **235** people with dementia and wear in both windows (155 to 367 across the
three spreads).

## Prior work

| Source | What it did | What it leaves open |
|---|---|---|
| Guo 2026, AAIC poster abstract, doi:10.1002/alz71968_010324 (PMC13884914, read in full) | All of Us Fitbit, 10,023 people aged 50+, 210 dementia: weekend catch-up sleep and later dementia, Cox models | One sleep average per person. Nothing on change over time, or on steps |
| Zhang 2026, JMIR 28:e93164, doi:10.2196/93164 (methods and results read) | All of Us Fitbit, 829 depression cases and 3,275 matched controls: monthly steps in the last year before diagnosis | The same design for another disease. Dementia, and more than one year back |
| Zaheed 2025, doi:10.1002/alz.70159 (methods and results read in part) | Rush cohort, 1,449 people, repeated wrist actigraphy: sleep and rest-activity along the path to dementia | Steps, consumer devices, a wider population |
| Li 2020, Lancet Healthy Longev (abstract, through a search index) | Rush, 1,401 people: yearly rest-activity decline doubles after MCI and again after dementia | The same |
| Sabia 2017, BMJ, doi:10.1136/bmj.j2709 (read in part) | Whitehall II: self-reported activity falls up to nine years before dementia | Measured activity |
| Conference talk, October 2026 (news reports only) | All of Us, about 22,500 people aged 40+: first-year steps and dementia, Parkinson's or stroke combined | Change over time; dementia alone |

**Novelty:** real but narrow. No All of Us study of each person's own change before dementia was found (searched
2026-12-25). Better-diagnosed cohorts already show the change itself, so the new part would be the consumer device and
the population. Journal and preprint sites were blocked in this session: papers were read from NIH's open-access copy
or seen only as search summaries, so an unindexed preprint could have been missed.

**Where the two inputs come from:** steps two to three years apart correlate about 0.78 (Women's Health Study,
through a search index). The 190 steps a year is the drop in median steps in US men from 6,209 at 60 to 2,371 at 80, quoted
in the ARIC steps paper (PMC13272101). It compares different people, not the same people over time.

## Parkinson's

92 people had usable wear in the same window, fewer than for dementia. Not pursued.

## The Workbench run behind this, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

68,779 people have Fitbit data and 19,922 have HealthKit, with 4,072 in both. 23,285 people aged 50 or over have
wearable data, an EHR record and neither diagnosis, so controls were never the limit. The cell printed "worth a
protocol" because it checked only the kit's floor for fitting a model (five events per parameter). That floor says
nothing about whether a plausible change could be detected.

CODE: `code/power_gate.py` and its check, `code/test_synthetic.py`. Both use published numbers and the count above, and
run anywhere. `V17_prodromal_counts.py` stays at the repo root as the record of what ran.
