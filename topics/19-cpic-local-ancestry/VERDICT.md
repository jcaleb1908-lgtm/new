# Verdict: topic 19 - local-ancestry-aware CPIC drug-gene mismatch audit

**Verdict: PARKED for a genomics workspace, not dropped.** Written 2026-12-24, after the UTI run. Source: the topic
file (`G9B + A5`), read against the kit's data facts. No count has been run for it, and no cell is written.

**The question:** how often a participant is prescribed a drug their CPIC-actionable genotype advises against, and
whether that mismatch rate differs by local ancestry - because star-allele calling is itself less accurate where the
reference panels are thinnest, which is the part the published audits skip.

**What it needs, and what the UTI workspace has:** short-read WGS star alleles (CYP2C19, CYP2D6, SLCO1B1, DPYD,
TPMT) **and** precomputed local ancestry. The UTI workspace has the WGS metadata and the variant annotation table,
but **no local-ancestry asset at all** - `P00R_resources.py` lists none, which is the same wall topics 36 and 37 hit
before they were dropped. Star alleles are not in the variant annotation table either: CYP2D6 in particular needs
structural-variant and copy-number calling, which means Hail on Dataproc.

**What to do first in the genomics workspace:** run `P00C_capability.py` (free). It says whether local ancestry and
the variant data are loaded there. If local ancestry is present, this topic and the two that were dropped for its
absence (APOE x local ancestry, SLC16A11) all become answerable, and their cells are in git history at `7ab6fbb`.

**Binding constraint if it does run:** CPIC guidance covers drug-gene pairs, not outcomes, so the finding is a
process measure. The prescription has to be an actual exposure, and this CDR has no dispensing data.

CODE: none yet. Do not write one until `P00C_capability.py` says the workspace holds local ancestry.
