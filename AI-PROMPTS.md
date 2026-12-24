# What to ask each AI for one topic

Claude coordinates and writes the final documents and code. The other tools draft inputs, which are saved as received
in `topics/<topic>/ai_inputs/` and checked before use. Replace `<TOPIC>` with the topic as Jonathan wrote it.
None of these tools ever sees participant-level data or Workbench output.

## Perplexity: recent literature (fast, with sources)

```
Topic: <TOPIC>.
Find the most relevant peer-reviewed studies from 2021 to 2026 (newest first), at most 15. Include every study that used
the NIH All of Us Research Program on this or a close question. For each give: full citation, PMID and DOI, design,
data source, sample size, main finding with its effect size, and one line on what it leaves open.
Then, in 5 lines or fewer: what is the gap a new All of Us study could fill? Only list papers you can link to on
PubMed or the journal's site; mark anything you could not open.
```

## Gemini Deep Research: gap, scope and feasibility background

```
Topic: <TOPIC>, to be studied in the NIH All of Us Research Program, Controlled Tier CDR v9 (C2025Q4R6, EHR in OMOP,
surveys, physical measurements, Fitbit; data cutoff 2025-01-01).
1. Summarize current evidence and the main open question, with PMID or DOI for every claim.
2. Say whether the question is too narrow (likely too few cases or events in about 480,000 participants with EHR) or
   too broad, and propose the best-scoped version with one primary comparison and one primary outcome.
3. Give published incidence or prevalence figures I can use to estimate the expected number of cases and events, with
   sources.
4. List the known biases for this question in EHR cohorts (confounding by indication, surveillance, misclassification,
   immortal time) and how published studies handled them.
Cite official All of Us pages (researchallofus.org, support.researchallofus.org) for any statement about what data exist.
Mark every statement you could not source.
```

## ChatGPT agent: code lists (source codes, not concept IDs)

```
Topic: <TOPIC>. Design: <one line, from Claude>.
Write code lists for an OMOP EHR study. For each variable (eligibility, exposure, comparator, outcome, covariates,
negative-control outcome) give: ICD-10-CM codes with the code family pattern (e.g. K80.*), the ICD-9-CM equivalents,
CPT-4 or ICD-10-PCS procedure codes, RxNorm ingredient names (not product names) for drugs with the dose forms to
exclude, and LOINC codes for labs with plausible value ranges and units. For each code say why it belongs and name the
validated algorithm it comes from (with PMID or DOI) where one exists.
Do not give OMOP concept IDs. Return one table per variable as plain markdown.
```

## What comes back to Claude

The three answers, pasted as received, one file each: `ai_inputs/perplexity_literature.md`,
`ai_inputs/gemini_feasibility.md`, `ai_inputs/chatgpt_codelists.md`. Claude checks the citations, writes
`02_LITERATURE.md` and `03_FEASIBILITY.md`, decides the scope, then writes the protocol and code.
