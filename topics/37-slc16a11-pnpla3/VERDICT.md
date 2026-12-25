# VERDICT — SLC16A11 and PNPLA3 on type 2 diabetes and MASLD
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Yes. Large Hispanic/Latino WGS cohort, well-captured T2D, lab-backed MASLD, no scarce modality.
IS IT WORTH IT: Probably, if framed as SLC16A11's independent contribution after conditioning on PNPLA3.
WHY: Both models kept it, and it is the only candidate with no modality bottleneck at all. The risk is that it is a dressed-up replication rather than a new question.
NEXT: Third job, and possibly the safest of the three to actually finish.

CODE: `V37_slc16a11_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "37"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and decided: **ABANDON.** No local-ancestry dataset, and global ancestry cannot stand in for the
primary analysis. The case side is ample: 33,312 people have two liver-disease codes 30 or more days apart, 7,563
have cirrhosis or its complications, and 14,292 have liver disease and diabetes together. SLC16A11 also needs phase
for its five-SNP haplotype, which `cb_variant_to_person` does not carry. What is left without local ancestry is two
replications, one of them already published in All of Us.

## Unparked for the genomics workspace, 2026-12-25

The ABANDON above was right for RUTI and is **not** a drop. Two things changed:

1. **The asset exists, and not as a workspace upload.** The v9 FLARE local-ancestry release sits in the shared
   Controlled Tier data bucket, `gs://vwb-aou-datasets-controlled/v9/wgs/short_read/snpindel/aux/
   local_ancestry_inference/v9/`, as `local/chr1..chr22.anc.vcf.gz` with `.tbi` indexes, `global/chrN.global.anc.gz`,
   `sample_ids.txt` and `ancestry_groups.tsv`. chr17 (SLC16A11) and chr22 (PNPLA3) are both there. It covers 329,756
   putatively admixed samples, not the whole 747,029-person CDR, so the denominator for this topic is that release,
   and the funnel has to show it. Whether *this* workspace has the bucket attached is the one open question, and it
   is a free check: step 1 of the run. `reference/AOU_V9_LOCAL_ANCESTRY.md` has the layout, the ancestry codes and
   the cohort size, read off the release's own `readme.txt`; it also records that the bucket comes as a REFERENCED
   workspace resource mounted at `~/workspace/vwb-aou-datasets-controlled-v9`. `find_aux` tries the mounts before
   any `gs://` path, so where that mount exists the cell finds the release itself and makes no requester-pays call.
2. **Phase is no longer missing.** FLARE's output VCF carries the phased input genotypes *and* the per-haplotype
   ancestry calls (`AN1`/`AN2`) in the same record, so GT and ancestry are on the same chromosome by construction -
   the thing `cb_variant_to_person` cannot give. `code/flare37.py` reads those files directly through their tabix
   index with HTTP range requests: no Hail, no Dataproc, no pysam, no copy of a 121 GiB file. A gene window is a few
   MB and a few seconds.

So the cell is now counts **and** genomics: five-SNP haplotype per person, conditional on PNPLA3 rs738409, with the
local ancestry of the risk haplotype itself. `classify` is not decoration - in the phased HGDP+1000G panel the
five-SNP haplotype is 25.2% of AMR haplotypes but the two-SNP (D127G+L187L only) pattern is 39.7% of AFR ones, so a
caller that ignored the three haplotype-specific SNPs would invent the exposure in African-ancestry haplotypes. Table
11 keeps that pattern as the negative control.

Tested offline against a hand-built BGZF+tabix fixture (`code/test_synthetic.py`), and the reader checked against
pysam on a real 17 GB public gnomAD VCF (`tests/real_pysam_check.py`): same records, same counts, and the
end-of-chromosome window that used to return HTTP 416 now reads clean. Still never run against All of Us data.

## First real run in workspace 37, 2026-12-25 (CDR v9 `C2025Q4R6`, billing project `wb-strong-pumpkin-9374`)

Ran. Gate **GO**, release read through `gcloud storage` from the bucket, and most of the study's assumptions are
now facts rather than hopes:

- **329,756** sample IDs in the chr17 file, **329,756** of them present in the CDR's person table: share **1.000**.
  chr17 and chr22 hold the same samples in the same order.
- The ancestry codes read from `ancestry_groups.tsv` agree with the VCF's own `##ANCESTRY` line.
- Table 7 reproduced the reference-panel pattern on real data: `five_snp` 40,469 in AMR against 2,907 in EUR and
  <=20 in AFR, while `two_snp` is 64,477 in AFR against 70 in AMR. The negative control behaved exactly as the
  phased HGDP+1000G panel predicted, which is the strongest evidence yet that `classify` is calling what it claims.
- Liver cases 33,312, cirrhosis 7,563, liver and diabetes together 14,292 - identical to RUTI, so the extraction is
  stable across workspaces.

**And it stopped, for a reason worth recording.** The FLARE release is a *thinned marker set*: only 4 sites in
SLC16A11's 1.2 kb, with P443T, G340S and **rs738409 absent entirely**. The PNPLA3 column of the funnel was 0, so
the conditional analysis - the only novel part of this topic - had nothing to condition on. The `five_snp` count
above is therefore a three-SNP call (V113I plus the two shared), not the five-SNP haplotype.

The fix was in the same `aux` folder: `phasing/chrN.aou.v9.phased.filtered.vcf.bgz` with `.tbi`, full density and
phased, all 22 autosomes. Genotypes and phase now come from there and only the ancestry from FLARE, which raises
the question that decides the study: **is haplotype 1 of the phased callset haplotype 1 of FLARE?** If not, every
ancestry is attached to the wrong chromosome and both files stay internally consistent while the answer is noise.
Table 6b measures it at the sites the two files share and the cell refuses to count anything below 0.99 agreement.
The synthetic suite writes a deliberately swapped callset to prove that gate bites (agreement falls to 0.67, and
the cell stops after 9 tables).

### 2026-12-25, the second real run: the gate fired, and not for the reason it names

Table 6b came back `ancestry_can_be_carried_onto_the_phased_haplotype: NO` — but with `sites_in_both_files: 0`
and `people_in_both_files: 0`, and table 5 reporting **all five SLC16A11 SNPs absent from the phased callset**
while rs738409 on chr22 was present. So 6b measured no disagreement; it had nothing to measure, and "near 0.5
means the two files phased independently" was never the finding.

The cause was this cell's own reading, not the data. `read_gene` fetched **one window spanning the five SNPs**,
`chr17:7041768-7043011`, 1,244 bp, against `fetch`'s default 200-record cap. In a thinned FLARE file that window
is 4 records; in the full-density phased callset it is hundreds, so `fetch` raised as designed, `p_read` caught it
into `{"error": ...}`, and every SNP printed `NO`. PNPLA3's window is a single base, one record, which is exactly
why chr22 read cleanly and chr17 did not.

Three things changed, none of them to the cap, which was right to refuse:

- `read_gene(..., per_site=True)` reads each SNP's own position — five point lookups instead of one window that
  would pull ~160 MB of dense records to use five of them.
- Table **6a** prints what each file returned, and any read error, **above** the gate. The error text used to sit
  in table 6c, three tables below a gate that had already returned, so the one fact that explained the stop was
  the one fact the output withheld.
- The stop message now distinguishes "the two files share no site here, so there was nothing to align" from
  "the haplotypes do not line up", instead of asserting the second whenever the first is true.

`code/test_synthetic.py` writes a callset with 250 filler records between the five SNPs: the spanning window
breaches the cap and the five point lookups read five records. It fails against the old reader.

**Topic 37 is not decided.** Whether the per-haplotype ancestry adjustment is available in v9 is still unanswered
— 6b has never had shared sites to measure on.

### 2026-12-25, the Kevin/Codex audit: four changes, and a hold

An independent audit of the 2026-12-25 run reached the same cause recorded above — `p_read` catching
`OSError`/`ValueError` without reporting it, and a wide `F.fetch` window exceeding its record cap — and named four
further faults, all of which held. Topic 37 is **on hold** pending a status-only diagnostic of the six exact
positions; no model is to be fitted before it, and the existing pull request stays open and unmerged.

**1. Absent, mismatched and unread were one answer.** `read_gene` skipped a record when the REF differed or the
risk allele was not among ALT, exactly as it skipped a position that was not in the file. All three printed `NO`.
A position present under another REF is a split multi-allelic or a build mismatch and is worth chasing; a position
that is not there is not. `read_gene` now returns a per-SNP `status`, and table 5 prints it verbatim.

**2. `five_snp` could be called from a subset.** `classify` guarded only that *at least one* haplotype-specific
SNP was present, then labelled `(g == 1).all()` as `five_snp` — and `g` holds only the SNPs the file has. With
FLARE's three of five, a three-SNP pattern was printed as the five-SNP risk haplotype with nothing downstream to
mark it as a proxy. `classify` now requires all five and names the missing ones; the cell reports that as a stop,
not a count. The suite refuses every one of the five 4-of-5 subsets.

**3. The orientation check was inflated by homozygotes.** Table 6b compared every shared genotype, but a
homozygote reads the same whichever way round the two haplotypes are written. A file phased independently would
still have scored well above 0.5 — the synthetic swapped fixture scored **0.673**, of which half was homozygotes
agreeing with themselves. 6b now compares only markers heterozygous in both files, reports how many there are, and
refuses when there are none. The same swapped fixture now scores **0.000**, and the test bound is 0.05.

**4. The ancestry covariate was not genome-wide.** `global_ancestry(lai, chroms=(17, 22))` averaged the
per-chromosome FLARE proportions of **the study's own two chromosomes**, weighting chr22 like chr17 — and SLC16A11
is on chr17, so part of the exposure was inside the covariate. `genome_ancestry(aux)` replaces it: the principal
components from `ancestry/ancestry_preds.tsv`, falling back to the rye genome-wide admixture estimates, each
reporting which file it read. Columns come from the file's own header rather than being assumed. Principal
components are not compositional, so the reference-dropping that the local counts need is no longer applied to
them — doing so would have discarded a real covariate.

`global_ancestry` stays for describing the release and is documented as unfit for adjustment.

**Still open, and the reason for the hold:** whether the phased callset carries all five SLC16A11 positions with
usable alleles. Table 6b has never had a shared informative marker to measure on, so whether a per-haplotype
ancestry adjustment exists in All of Us v9 is unanswered. Nothing above changes that; it makes the answer legible
when it arrives.

### 2026-12-25, the finished package: one guarded cell, prespecified, fail-closed

Topic 37 is now a single cell that decides for itself whether it may proceed. There is no separate diagnostic
trip: the six exact-position status checks are the first thing it does, and every later stage is gated on them.

**The plan is printed before the results.** Tables A1–A4 declare the population, the outcomes with their timing
and event requirement, the covariates, and the exact list of analyses with the multiplicity correction. The
analyses live in a `PLAN` constant that the fitting part **iterates**: table 13 is that plan, fitted, in its order.
Adding an analysis is a diff to the code, not a decision taken after seeing a number, and the suite asserts that
table 13's rows match table A4's row for row.

**Six analyses, prespecified.** Primary: documented liver disease (a MASLD *proxy*, named as one) per SLC16A11
risk haplotype, conditional on PNPLA3 rs738409. Secondary: the same within rs738409 non-carriers and carriers.
Negative control: the African two-SNP haplotype, which shares two alleles and no risk-specific one — if liver
disease tracks it as strongly, the exposure is reading ancestry rather than SLC16A11. Sensitivity: type 2 diabetes
as a positive control, and cirrhosis as the severe end of the same outcome. Primary at alpha 0.05; the other five
share a Bonferroni alpha of 0.01, negative control included, because a control that would be read as evidence is a
hypothesis.

**Stop or go, in table 15.** Nine gates, each failing closed — an unknown is a STOP, never a pass:

| gate | stops when |
| --- | --- |
| local-ancestry release readable | no readable `ancestry_groups.tsv` at any candidate path |
| all five SLC16A11 SNPs in the phased callset | fewer than five, for any reason table 5 gives |
| PNPLA3 rs738409 in the phased callset | not read with the alleles table 5 names |
| haplotype orientation agrees (6b) | no informative marker, or agreement below 0.99 |
| per-sample phase continuity on both flanks (6d) | nobody agrees at every informative marker on both sides |
| genome-wide ancestry linked | neither the PC table nor the rye estimates could be read |
| relatedness filter applied | the release ships no flagged-sample list |
| at least 1,000 cases with an ancestry call | fewer, counted or projected |
| the primary analysis was estimable | the fit did not return `ok` |

**Per-sample continuity, not a pooled share.** Table 6b is one figure over everybody and would look healthy for a
file correctly phased for most people and switched for some. So continuity is required per participant and on
**both** flanks: FLARE's own markers either side of the gene are looked up one position at a time in both files,
and a participant is kept only if every informative marker agrees on each side. No informative marker on a side is
"no evidence", which drops that participant.

**Disclosure.** Every person count is declared for suppression, including the ones an integration review found
undeclared: 6b's `people_in_both_files` and `informative_heterozygous_haplotype_pairs`, 6c's `samples`, and 6's
`samples_in_the_chr17_file`. The two agreement shares in 6b are declared dependent on those counts and blank when
either is hidden. No count is written into prose anywhere: table 15 carries a declared `people` column and a
categorical `detail`, 9a's `result` is categorical, and the phase-alignment note names no figure. No exception
message reaches output — `why()` maps a failure to its type and a fixed reason, because a storage client's message
carries the URI it failed on. The suite runs an adversarial 12-person overlap and asserts that the counts print as
`<=20`, the dependent shares blank, no table contains the exact overlap, and the verdict is STOP.

**Two faults the tests found on the way.** The reference category for compositional covariates was chosen among
all of them including constant-zero ones, so when an ancestry was absent from the analysed population the
surviving columns still summed to a constant and the fit returned `LinAlgError`. And the fixture had built PNPLA3
from the SLC16A11 haplotype array, making rs738409 a deterministic function of the exposure — so the conditional
model, the whole point of this topic, had never once been exercised by the suite.

#### The one-cell recipe

Terminal:

```
cd ~/repos/new && git pull
```

Notebook, one cell:

```
REPO = "/home/jupyter/repos/new"
BUCKET = ""
OUT_DIR = "/home/jupyter/runs37"
CDR = ""
LA_RELEASE = ""
MAX_GIB = 60
STAGE = "parked"
TOPIC = "37"
NOTEBOOK = "parked37"
exec(open(f"{REPO}/RUN_PM_IN_WORKBENCH.py").read())
```

Read **table 15** first; it names the gate that stopped it, or says GO. Send back
`runs37/new_runs/parked37/tables/ALL_TABLES.txt`, masked, with nothing from `state/` and no `_INTERNAL` file.
