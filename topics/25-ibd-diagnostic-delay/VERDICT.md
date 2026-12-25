# Verdict: topic 25 - recorded symptom-to-IBD interval and access to care

**Verdict: CLOSED on measurement and size. Do not build it or rerun `V25_ibd_delay.py`.** Decided 2026-12-25 by the
Claude Code workstream under the delegated brief; Jonathan can overrule it. The question still looks open in US
adults, but All of Us cannot answer it. `topicmap.ON_HOLD` makes the runner refuse the old cell.

**The question tested here:** among adults with a new, strictly defined Crohn's disease or ulcerative colitis
diagnosis, is the time from the first recorded gut symptom to the first IBD code longer in people with low income,
little education or poor insurance? And do they more often get that first code in an emergency visit?

"Recorded interval" never means true delay: nothing here dates when symptoms began.

## Why it is closed

**1. Few first IBD codes can be new diagnoses.** The first run found 3,444 people with a symptom code and then an IBD
code. At published US rates (10.9 to 15.9 new cases per 100,000 people a year), that many new diagnoses would need
**45 to 66 years of record for every participant**. Most of those first codes are probably old disease entering the
record, or miscoding, and their "interval" measures when the person joined the health system.

| Genuinely new cases with a symptom code first | People |
|---|---|
| Whole record, a generous 10 years each | 174 to 254 |
| The same, if IBD is twice as common here | 348 to 508 |
| Symptoms after enrolment, so that income, insurance and cost barriers were asked first (at most) | 132 to 193 |
| **Needed to see the largest published difference (ratio 1.19, interval over 12 months)** | **887** |
| Needed to see the same ratio in emergency presentation | 2,905 |

**2. How much care is missing depends on access itself.** A linkage of 246,128 participants to insurance claims found
that the All of Us record misses more care in some groups than others, after adjustment:

| Group | Extra service days per person in claims over the record | About how much less of their care is visible |
|---|---|---|
| Income under $10,000 (vs $200,000 or more) | +78 | 16 points |
| Medicaid (vs private) | +74 | 15 points |
| No high-school diploma (vs advanced degree) | +46 | 9 points |
| Uninsured (vs private) | -43 | 9 points **more** visible |

The interval starts at the first symptom visit the record can *see*, so this moves the result by itself. In a
simulation where the groups truly wait equally long, the lowest-income group shows a ratio anywhere from **0.91 to
1.05**, and low income plus Medicaid 0.83 to 1.10. The direction depends on why the care is missing (scattered visits,
joining late, diagnosed elsewhere), and the record cannot say which. The low-access group also drops out of the cohort
more often, for having no visible symptom at all.

**3. The usual repairs do not work.** Keeping only people with a visit in each of the two years before diagnosis leaves
the range at 0.91 to 1.06, because it can only count visits that are visible. A fixed symptom window, a same-day
exclusion and a strict phenotype are all sensible, but none recovers a missing visit.

**Another sign the code date is unreliable:** the 2026 data-quality paper reports that, among All of Us participants
with enough data, the IBD diagnosis is usually recorded *before* the colonoscopy with biopsy (search extract).

## How firm this is

- **Size is the stronger reason, and it has one way out.** If IBD were twice as common here *and* two in three new cases
  had a symptom code (one in three did in our run), about 1,010 people would exist, just above the 887 needed. Even
  then nothing in the record says which codes are the new ones.
- **Capture alone is not fatal for every group.** For education, Medicaid alone and the uninsured, the false difference
  stays inside the limit set beforehand (half the published difference, 0.92 to 1.09); Medicaid is right on its edge.
- **Turning service days into points of visible care is our approximation**, and claims are not the full truth either:
  uninsured care leaves no claim, which may explain part of that row.
- The simulation's visit rates (3 symptom visits a year) are assumptions.

**Designs considered and rejected**

- **Education only**, because it is settled before diagnosis. It has the smallest capture problem, but the same shortage
  of new cases, and it is not a measure of access.
- **Race and ethnicity.** England has answered it with better data, and our first run has already shown a result, so it
  could no longer be planned blind.
- **Emergency presentation alone.** It needs the most people, and an emergency visit at another hospital is not seen.

**Reopen if** a release links insurance claims with coverage dates, so that missing care can be measured and new
diagnoses confirmed, **and** it holds about 900 such cases whose access answers came first. Whether CDR v9 has any
linked claims was not confirmed.

## Is it distinct from the English study?

Yes in question, no in what it could show. No US adult study of this interval by individual income, education or
insurance was found (searched 2026-12-25). England can measure the interval because nearly everyone is registered with
one general practice. All of Us has no equivalent.

| Source | What it did | What it leaves open |
|---|---|---|
| Umar 2024, PMID 38563769 (abstract and summaries) | England, 28,092 adults: median 15.6 months from first symptom record to IBD. Over 12 months more often in women and in Black and South Asian patients. Longer waits went with emergency admissions, not surgery | The US, and individual rather than area measures |
| McLaughlin 2024, PMID 39181423 (abstract) | 869 US children, 22 sites: travel time mattered; race, income, insurance and parent education did not | Adults |
| Nguyen 2017, Inflamm Bowel Dis 23:1825 (abstract) | 177 patients at one US centre: long delay in Crohn's went with complications | Access to care |
| All of Us IBD data quality 2026, PMID 42220339 (abstract and summaries) | 8,074 people with IBD codes in CDR v8: missing data limited the timing analyses | Delay and access |
| All of Us and claims linkage 2026, PMID 41576060 (main text and S2 table read) | How much care the record misses, and for whom | - |
| US incidence 2023, PMID 37481117 (abstract, rates and washout results read) | 10.9 per 100,000 person-years; 15.9 with a looser definition | - |

PubMed, PMC and journal sites were blocked in this session. The last two papers were read from NIH's open-access copy;
the rest are search extracts. The verdict rests on those two. The number of participants with an EHR
(481,919) comes from a search extract of a 2026 preprint and matches the program's own rounded figure.

## The Workbench run behind this, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

10,395 people had any IBD code. 3,444 had a symptom code first, within five years, with a median interval of 191 days.
A tenth had an interval of zero days and a quarter under eleven. That run also compared race groups; for the reasons
above, that comparison is **not** a finding and should not be quoted.

The old cell also has two faults that would have needed fixing: it swaps in the median as the cut-off when 180 days
does not split the group, and it counts visits in a fixed reference year instead of before each person's diagnosis.

CODE: `code/interval_gate.py` (both gates, runs anywhere) and `code/test_synthetic.py`. `V25_ibd_delay.py` stays at the
repo root as the record of what ran. `literature/EXPECTED_RESULTS.md` is unchanged.
