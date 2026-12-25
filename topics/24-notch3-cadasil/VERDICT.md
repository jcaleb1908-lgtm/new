# Verdict: topic 24 - genotype-first NOTCH3 (CADASIL) penetrance, stroke and migraine

## Current verdict, 2026-12-25: narrowed, built, ready for one run

**The penetrance study is dropped on novelty.** Carrier frequency and stroke risk are published in UK Biobank, Geisinger
and multi-ancestry cohorts (`literature/NOVELTY-2026-12-25.md`).

**What is left is one question about recognition:** of carriers who already have a stroke, vascular dementia or
white-matter record, and a year of observation after I67.850 came into use, how many have CADASIL recorded? No published
answer was found. The closest study, Hack 2020, was read in full and does not report it.

**The main weakness is one founder variant.** p.Arg1231Cys was 84 of 131 carriers in that study, so the pooled result is
always shown with and without it. And codes cannot say whose stroke was *caused* by the variant, so the result is "recorded",
never "missed" (protocol section 9).

| File | What it is |
| --- | --- |
| `PROTOCOL-NOTCH3-2026-12-25.md` | The whole design, fixed before any count |
| `RUN-GUIDE.md` | The one cell, and what offline testing cannot show |
| `code/RUN24.py` | The only file to run. Four gates, the analysis on complete numbers, then one release review |
| `code/test_synthetic.py` | Offline tests |

**`V24_notch3_counts.py` is withdrawn; do not run it, and do not use numbers from it.** It joins the protein changes of all
transcripts into one string and searches inside it. A frameshift such as p.Arg182CysfsTer5 is then read as the missense
Arg182Cys, and a residue number can come from another transcript. The file is now only a refusal, and the shared runner
refuses it too.

**Decision rule.** A failure at gate 1, 2 or 3 is recorded here and the topic stays closed in this workspace. Fewer than 56
people at gate 4 drops it for good. Neither gets a rescue analysis.

---

*Everything below is history, kept as written on 2026-12-24 and superseded by the above.*

**Verdict: PARKED, and the cheapest of the four to revive.** Written 2026-12-24, after the UTI run. Source: the topic
file (`G9C + A10`, split from topic 23 by organ system). No count has been run for it, and no cell is written.

**The question:** among carriers of cysteine-altering NOTCH3 variants in EGF-like repeat domains, how many have any
stroke, migraine with aura or white-matter-disease code at all - the recognition question, not the risk question.
Population carrier rates are far higher than clinical CADASIL, so the gap between carrying and being diagnosed is
the finding.

**What it needs, and what the UTI workspace has:** exactly what topic 23 uses - the variant annotation table (loaded,
5.57 billion rows) and `cb_variant_to_person` (loaded, 1.6 billion rows). **No Hail is needed.** What it also needs,
and 23 does not, is variant curation: the exposure is "cysteine-altering, in an EGFr domain", which means reading
the protein change and the exon for every NOTCH3 variant rather than trusting a ClinVar label. That curation is the
study, and it is why this was split off rather than bolted onto 23.

**What to do first:** re-run `V23_penetrance_counts.py` with the fixed carrier query (`2a97c50`). If its tables 5 and
6 come back, the same route answers this topic, and a `V24` cell is a copy of V23 with a curated variant list in
place of the ClinVar filter.

**Binding constraint if it does run:** EGFr-domain boundaries and cysteine positions have to come from a published
reference, not from a regular expression over the protein-change string.

CODE: none yet. It waits on V23's tables 5 and 6.

## Cell written, 2026-12-24

`V24_notch3_counts.py` exists and runs. It is reached with `STAGE = "parked"` and `TOPIC = "24"`, which checks first
that this workspace has the two tables and then runs it in the same pass.

**The exposure, and what is kept out of it.** Every NOTCH3 row in the annotation table is classified from its
protein change, into five groups that are never pooled: cysteine-altering inside an EGFr domain (the exposure),
cysteine-altering outside those domains, missense with no cysteine change, truncating, and not classifiable.
Truncating variants are separated on purpose - NOTCH3 loss of function does not cause CADASIL, so pooling them
would fill the carrier group with people who are not at risk. The "not classifiable" count is printed rather than
dropped, because it is the size of what the parser could not read.

**Where the domains come from.** `reference/NOTCH3_EGFr.tsv`: the 34 EGF-like repeat features of UniProtKB/Swiss-Prot
Q9UM47 (NOTCH3_HUMAN, HGNC:7883), entry version 238, read 2026-12-24, with the sequence length and CRC64 of the
isoform they number recorded in the file's header. The cell stops if the file is absent and will not fall back to a
regular expression over the protein string, which is what this topic's binding constraint forbids. The cell also
cannot check which transcript the CDR's protein change is on; whoever runs it has to.

**What it reports.** Carriers of the exposure with an EHR visit, split EGFr 1-6 against 7-34, and for each group how
many have any stroke, migraine, white-matter-disease or dementia code - and, the point of the topic, how many have
none of them. Hypertension is counted beside those as the competing explanation for the same imaging findings.

**Still open:** whether `cb_variant_to_person` writes the variant ID the same way the annotation table does. If it
does not, table 6 falls back to a projection and says so, exactly as it did for topic 23 before the fix.

CODE: `V24_notch3_counts.py`, `reference/NOTCH3_EGFr.tsv`. Tested offline in all three suites.
