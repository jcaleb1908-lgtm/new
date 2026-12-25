# All of Us v9 local ancestry: what is in the bucket

Read off the Controlled Tier bucket on 2026-12-24, from the release's own `readme.txt` and
`ancestry_groups.tsv` (dated 2026-11-13). Nothing here is participant data: it is the layout, the ancestry codes
and the cohort size the release states about itself. No sample ID, no person ID and no count under 21 belongs in
this file or anywhere else in this repo.

Path, under the workspace's `vwb-aou-datasets-controlled-v9` resource (mounted at
`~/workspace/vwb-aou-datasets-controlled-v9`, which is `gs://vwb-aou-datasets-controlled/v9`):

    wgs/short_read/snpindel/aux/local_ancestry_inference/v9/

Six rungs below the bucket root, and the asset folder nests the release version again. Four probe runs read INDEX
for topic 36 before anything looked this deep.

## Cohort

- 329,756 samples: the **putatively admixed subset** of v9. Non-admixed samples are absent by design, so this is
  the ceiling on any study that needs a local-ancestry call, not the 747,029 of the CDR.
- Autosomes only, chr1-chr22. APOE sits on chr19, so topic 36 is inside that scope; anything on X, Y or chrM is not.
- Inferred with FLARE (Browning Lab) against a 1000 Genomes + HGDP reference panel, run per (cluster, chromosome)
  over 15 clusters and merged per chromosome.

## Ancestry codes, in the order the VCF uses them

| vcf_ancestry_index | code | name |
|---|---|---|
| 0 | eas | East Asian |
| 1 | amr | Admixed American |
| 2 | eur | European |
| 3 | afr | African |
| 4 | sas | South Asian |

The index order is the release's own and is identical across chromosomes. A cell must read it from
`ancestry_groups.tsv` at run time rather than trust this table, which is a record of one reading.

## Files

| what | form | size |
|---|---|---|
| `local/chrN.anc.vcf.gz` | bgzipped VCF, one record per site, one column per sample, FLARE calls in FORMAT | chr1 is 121 GiB; ~1.5-2 TB over the autosomes |
| `local/chrN.anc.vcf.gz.tbi` | tabix index | ~110 KB |
| `global/chrN.global.anc.gz` | gzipped TSV, one row per sample, `SAMPLE eas amr eur afr sas`, proportions summing to 1 for that chromosome | ~3 MB each, 66 MB in all |
| `sample_ids.txt` | one sample ID per line, no header | 2.6 MB - **participant-level: never copied into this repo** |
| `ancestry_groups.tsv` | the table above | 125 B |
| `manifest.sha256`, `ref_panel_samples.tsv`, `readme.txt` | checksums, panel samples, documentation | small |

## What this means for a cell

The `.tbi` is the whole story. A local-ancestry call for one gene is a tabix range query against one chromosome's
file through the mounted bucket: bytes for that window, not the file. APOE's window on chr19 is a few thousand
bases of some 59 million, so the study's exposure does not need Hail, a Dataproc cluster or a copy of anything.

Two things a cell must still prove before it counts anything, and neither is assumed here:

1. That the sample IDs in `sample_ids.txt` join to `person_id` in the CDR. The release calls them sample IDs and
   says nothing about the CDR's person table.
2. That the window it slices actually contains the variants it wants, read back from the VCF's own records rather
   than from a coordinate written in a repository file.
