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

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and decided: **a null result worth reporting as one.** The biospecimen inventory holds 431,365 people.
Across the five disease cohorts, between 77 and 82 percent have a documented plasma or serum specimen, and the
people who do look like the cohort they came from: the largest shift in any demographic share is about one
percentage point, the lowest representation ratio 0.91, and mean total variation distance 0.011. Three of the five
chi-square tests reach significance with assumption warnings, which at these sizes is what a trivial difference
looks like. What is left to report is the cascade (table 7) and the pre-diagnostic specimens (table 10: between 246
and 555 people per cohort have a specimen stored before their first diagnosis, a third to two-thirds of them in the
one-to-five-year window). Table 4 used to print the same number for every specimen kind, because it counted
inventory rows rather than availability; fixed.

## Second run, 2026-12-24 (fixed code, CDR v9 `C2025Q4R6`, UTI workspace)

Second run confirms the null and fixes the table that was wrong. Table 4 counted inventory rows and showed
431,365 for every specimen kind; it now counts people with each kind documented available: blood DNA 399,030,
EDTA plasma 387,923, serum 375,596, PST plasma 371,443, saliva DNA 37,621.

The verdict is unchanged: 76.9% to 81.6% of each disease cohort has a usable specimen, the largest shift in any
group's share is 1.1 percentage points, the lowest representation ratio is 0.91, and the mean total variation
distance is 0.011. Parkinson's and Alzheimer's reach Holm-adjusted p of 0.022 and 0.036, both with chi-square
assumption warnings and shifts of half a point and one point: detectable, not substantive.

What is left to report is the cascade (table 7) and the pre-diagnostic specimens (table 10): 133 people for
multiple sclerosis, 370 for Parkinson's, 254 for lupus, 344 for Alzheimer's and 158 for pancreatic cancer, in the
one-to-five-year window before the first coded diagnosis.

## 2026-12-25: replaced by a protocol and one runner

V34 has done its job as a feasibility read and is not to be run again; it now stops itself in the Workbench. Its public numbers above
stay as they were. What they cannot support, and what `PROTOCOL-34-2026-12-25.md` does instead:

| In V34 | Problem | Now |
|---|---|---|
| Prediagnostic counts over the whole disease cohort | Someone diagnosed before enrolling could never have a prediagnostic specimen | The denominator is the people for whom one was possible |
| Table found by name, with the OMOP `specimen` table as a fallback | Could read the wrong table without saying so | The exact v9 release and table, or the run stops |
| In one table layout, a row counted as an available specimen | A row is not a status | An explicit positive status is required |
| First matching date column used | A date could belong to another specimen type | One date column per type, or the run stops |
| Chi-square tests; a person could be in several cohorts | "Not significant" is not "the same"; people counted twice | Equivalence limits with CIs; each person once |

Run it with `RUN-34.md`. Not yet run on All of Us data.
