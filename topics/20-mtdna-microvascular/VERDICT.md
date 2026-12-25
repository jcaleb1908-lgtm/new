# Verdict: topic 20 - mitochondrial DNA and diabetic microvascular disease

**Verdict: FEASIBLE ON PAPER, NOT YET COUNTED.** Updated 2026-12-25. The next step is one run of
`V20_mtdna_counts.py` in the topic's own workspace (`aou-20-mtdna-microvascular`). Nothing below is a Workbench count.

**The question:** among people with diabetes, does mitochondrial haplogroup, compared within one genetic ancestry
group, track nephropathy, neuropathy or retinopathy?

## What changed since it was parked

The parked verdict (2026-12-24) said this needs Hail on Dataproc. That was too strong. CDR v9 carries a folder
`wgs/short_read/snpindel/aux/mitochondria/`, seen in topic 36's workspace, and All of Us lists "mitochondrial variant
calling" among the auxiliary files released on 2026-08-14. Haplogroup is one label per person, so if that folder holds
a per-person table, no cluster is needed. **What is inside the folder is still unknown**: nobody has listed it, and the
All of Us support site could not be opened from where this was written. That is the first thing the cell answers.

## Is the question still open? Partly

| Study | Data | What it leaves |
|---|---|---|
| Zhou 2026, Nat Commun, doi:10.1038/s41467-026-74939-4 | Million Veteran Program, >600,000, four ancestries, mtDNA variants against cardiometabolic phenotypes, also stratified by type 2 diabetes | **The main threat.** The abstract and summaries name endocrine findings and no complication, but the full text was not read. If its diabetes-stratified scan covered the complication codes, a haplogroup-only study here is a smaller repeat |
| Canadas-Garre 2024, BMC Genomics, doi:10.1186/s12864-024-10449-1 | UK Biobank | Haplogroup X with ESKD overall and in people without diabetes, **not** in those with diabetes |
| Cannon 2023, Hum Mol Genet, doi:10.1093/hmg/ddad194 | UK Biobank, 179,862 genomes | Only m.3243A>G associated with diabetes; 83 carriers |
| Achilli 2011, PLoS ONE, doi:10.1371/journal.pone.0021029 | 466 Italians with type 2 diabetes | U3-nephropathy OR 4.15, V-renal failure 5.84, H-retinopathy 2.0, H3-neuropathy about 8.5 |
| Estopinal 2014, IOVS, doi:10.1167/iovs.14-15149 | 392 | Proliferative retinopathy: H OR 2.0, Uk 0.5 |
| Bregman 2017, IOVS, doi:10.1167/iovs.16-20616 | 834 | Retinopathy presence: null after adjustment |
| Niu 2015, Exp Ther Med, doi:10.3892/etm.2015.2751 | 675 Han Chinese with type 2 diabetes | N9a-nephropathy OR 2.15 |

No All of Us paper on this question was found. The values above were read from search extracts of the papers, not from
the full texts: check each one, and the H3-neuropathy pairing in particular, before citing.

## Expected power [estimate, before any Workbench count]

Assumes 12,000 to 25,000 people with diabetes in the European-ancestry group, 25% with the complication, and 60 tests
corrected together. Smallest detectable odds ratio: H 1.13-1.20, U 1.20-1.30, J 1.24-1.36, X 1.55-1.88. A single test
of U3 (about 1% of people) reaches 1.5-1.8, far below the published 4.15. So the size is enough to confirm or refute
the published claims, and enough for common haplogroups. It is not enough for rare ones.

## Which arm can work

- **Haplogroup within ancestry: the feasible core**, best framed as a replication of the published claims.
- **m.3243A>G: a description at most.** UK Biobank found 83 carriers in 179,862 people. A handful will have diabetes
  and a complication, probably close to the count of 20 that cannot be shown.
- **Low-level heteroplasmy burden: not without more work.** It rises with age, false calls come from nuclear copies of
  mtDNA, and copy number in v9 is bimodal by DNA extraction method (All of Us known issues), which has to be adjusted.
  It is also the part the Million Veteran Program paper is least likely to have covered, so it is the way to be new.

## The rule, fixed before the counts

ABANDON if any of these holds: the release has no per-person haplogroup table; under half its IDs join to `person_id`;
fewer than 500 people with coded diabetic nephropathy and a haplogroup; the best corrected detectable odds ratio for
nephropathy or neuropathy is above 1.30. The 500 and the 1.30 are choices, set in the cell as `MIN_CASES` and `MAX_OR`.
A missing mount or a missing ancestry file reads INCONCLUSIVE, never ABANDON. A Hail table alone reads NOT WITHOUT A
CLUSTER.

The cell never prints how many people of one haplogroup have a complication. That is the study's result, and seeing it
before the protocol is written would spoil the test.

CODE: `V20_mtdna_counts.py` and `mito.py` at the repo root, run with `STAGE = "topic"`, `TOPIC = "20"`. The test is
`code/test_synthetic.py` in this folder: seven invented releases, synthetic people only.
