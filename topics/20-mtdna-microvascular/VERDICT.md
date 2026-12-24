# Verdict: topic 20 - mitochondrial DNA variants and diabetic nephropathy or neuropathy

**Verdict: PARKED for a genomics workspace, not dropped.** Written 2026-12-24, after the UTI run. Source: the topic
file (`G9E + A6`). No count has been run for it, and no cell is written.

**The question:** whether mtDNA haplogroup or heteroplasmy level tracks microvascular complications in diabetes -
nephropathy and peripheral neuropathy - which nuclear-genome studies cannot see at all.

**What it needs, and what the UTI workspace has:** mtDNA calls, which are new in CDR v9 and are not in the variant
annotation table that `V23_penetrance_counts.py` reads; heteroplasmy fraction needs the sequence data itself, so
Hail on Dataproc. The phenotype side is already counted and is large: this repo's extraction holds diabetes,
chronic kidney disease and neuropathy families, with tens of thousands of people in each.

**What to do first in the genomics workspace:** run `P00C_capability.py` (free), then look for an mtDNA or
heteroplasmy table in its asset list. If there is none, this topic needs the VDS and a Dataproc cluster, which is a
different week's work and a different budget.

**Binding constraint if it does run:** heteroplasmy is measured with error at low fractions, and haplogroup is
strongly confounded with continental ancestry, so the comparison has to be within-ancestry or it measures ancestry.

CODE: none yet.
