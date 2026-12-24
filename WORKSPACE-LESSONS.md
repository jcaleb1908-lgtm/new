# What this kind of work actually costs you, in hours and in dollars

Written 2026-12-24, from the first night of running these cells in a real Workbench: the RUTI feasibility sweep
and then topic 36's own workspace. It is here so the next workspace does not repeat the same evening. Everything
below was observed, not assumed; where a figure is a list price rather than something this repo measured, it says so.

---

## 1. Where the data is, and why four runs said it was missing

A genomics release keeps **nothing** near the top of its bucket. In CDR v9 the thing topic 36 needed sits here:

    gs://<controlled bucket>/v9/wgs/short_read/snpindel/aux/local_ancestry_inference/v9/local/chr19.anc.vcf.gz

Nine rungs. Four probe runs in a row reported "not here", and each one was honest about what it had looked at and
wrong about the conclusion, because each stopped one rung above the answer:

| run | stopped at | what it missed |
|---|---|---|
| 1 | two levels | `wgs/` was listed, never opened |
| 2 | four levels | reached `/wgs`, stopped before `short_read` |
| 3 | six levels | reached `/wgs/short_read`, whose only entries are two folders, neither on the follow list |
| 4 | the asset folder | `local_ancestry_inference/` holds one entry: `v9/`. The release nests its own version again |

**The rule.** Set a walk's depth from the longest real path you can find, not from one more rung than last time.
Gate the descent on folder names, never on depth alone, and never follow a bulk callset (`vds`, `acaf_threshold`,
`exome`, `vcf`, `plink`, `hail.mt`, `cram`, `idat`): their names in a listing already say the callset is there, and
opening one costs thousands of entries for nothing. Depth is cheap when the gate is tight.

**The second rule.** "Not found under the names this repo knows" is not "not in this workspace". Those are
different sentences and the gate must print the first one. A verdict of DROPPED off a shallow listing would have
killed a study whose data was there the whole time.

## 2. What is in a CDR v9 workspace that the topic list did not expect

- **The cognitive battery is four tasks, not one**: flanker, emotion recognition, gradual-onset CPT and delay
  discounting, each as `<task>`, `ds_<task>_metadata`, `ds_<task>_outcomes`, `ds_<task>_trial_data`. A pattern that
  matched only `flanker` found one of four and undercounted the battery by everyone who sat another. Any "people
  with an assessment" denominator is a union across the tasks, and the per-task counts belong in the output so the
  overlap is visible rather than implied.
- **`snpindel/aux/` is where the auxiliary science lives**: `local_ancestry_inference`, `phasing`,
  `admixture_estimates`, `ancestry` (global predictions), `pca`, `relatedness`, `pgx`, `mitochondria`,
  `hla_variants`, `cmrg`, `vat`, `qc`. Three parked topics were waiting on folders in that one directory.
- **A subset release is a different cohort.** Local ancestry covers 329,756 putatively admixed samples, not the
  CDR's 747,029, and autosomes only. That is the ceiling on the study, and it has to be in the denominator before
  anything is counted, not discovered after.

## 3. Loaded is not readable

An asset can be in the workspace and still be unreadable by the cell that follows it. Local ancestry is a folder of
bgzipped VCFs; a counting cell queries BigQuery. Reporting GO on that would run the cell and print an empty
denominator, which reads as "nobody" rather than "not readable from here". The gate now prints
`readable_in_bigquery` next to `present_here`, and files-only is INDEX.

**But a `.tbi` changes the verdict.** A tabix index next to a 121 GiB VCF turns "needs a cluster" into "needs a
range query": bytes for one window instead of the file. Check for an index before concluding that a file-based
asset is out of budget. The bucket mounts as a folder under `~/workspace/<resource-id>`, so an indexed read can go
straight through the mount with no copy.

## 4. Two error messages, and what they actually mean

- `Bucket is a requester pays bucket but no user project provided` - the bucket bills the reader, so every
  `gcloud storage` call against it needs `--billing-project`. It is not a permissions problem and not an access
  problem. `wbres.ls` has always passed it from `GOOGLE_CLOUD_PROJECT`, which is why the probe's own listings
  worked where a hand-typed command did not.
- `bash: REPO: command not found` - Python pasted into the terminal. The terminal takes `cd`, `git`, `gcloud`, `wb`;
  the notebook takes Python. Every step handed over should say which of the two it is, every time.

A third, for the repo rather than the Workbench: a `gcloud` or `wb` command needs no `git pull`, because it talks to
Google, not to the clone. A notebook cell always needs one, because it runs the clone's code.

## 5. Cost, as measured and as listed

What a night of this actually consumed: the resource probe and the parked gate are **metadata only** - `wb resource
list`, BigQuery `list_tables`/`get_table`, and `gcloud storage ls`. No query, no scan, no egress worth a line item.
Three full probe runs of a 133-table CDR plus two buckets cost nothing measurable. **The looking is free. Only the
counting is not.**

List prices this repo works from (Google's published figures, not measured here - confirm on the pricing page
before anything large):

| what | figure | note |
|---|---|---|
| BigQuery on-demand analysis | about USD 6.25 per TiB scanned | billed on columns read, not rows returned; the first TiB each month is free |
| `gcloud storage ls` and other Class A operations | fractions of a cent per thousand | a probe makes tens, not thousands |
| Reading bucket bytes in the same region as the notebook | no egress charge in-region | out-of-region or off-cloud is not free |

How that maps onto a study like topic 36:

- **A region slice of one indexed VCF**: a few MB read in-region. Cents at most, and that is the exposure.
- **The cognitive denominator**: four `person_id` columns over 82k-108k rows each. Far under a GiB, so under a cent.
- **A careless VAT query**: `v9_vat_bigquery` is 5.57 billion rows and 114 columns. Touching the wrong columns
  without a filter is where a budget dies - the same query written over `contig`, `position` and `dbsnp_rsid`
  instead of `SELECT *` is the difference between cents and dollars. Always `MAX_GIB`, always print the estimate
  before the run.
- **`cb_variant_to_person`**: 1.6 billion rows, four columns, one of them nested. Cheap per column, so name the
  columns.

The honest summary for a counting stage done this way: **single-digit dollars, most of it avoidable**, against the
USD 42 of credit. What would not fit is Hail on a Dataproc cluster over whole-chromosome files - and the `.tbi` is
precisely what makes that unnecessary. If a design needs the cluster, that is a budget conversation before any code,
not after.

## 6. The working rhythm that turned out to matter

1. **Probe first, free, every workspace.** Resources, tables, columns, folders. It costs nothing and it is the only
   honest basis for "this is here" or "this is not".
2. **Gate before building.** GO / INDEX / DROPPED / INCONCLUSIVE, with the reason printed. A gate that cannot say
   INCONCLUSIVE will eventually say DROPPED when it means "I could not see".
3. **Read the release's own documentation.** `readme.txt` was 2.3 KB and answered more than three probe runs did:
   the cohort size, the subset rule, the five ancestry codes in VCF order, the file formats, the index. Two
   kilobytes beat an hour of inference. Look for it before writing anything.
4. **Fix the tool, not the symptom.** Each time a listing came up short, the fix went into the walk and the offline
   fixture, so the next workspace starts where this one finished. The fixture now carries the real shape, including
   the distinction that cost two runs: `aux/ancestry` is global ancestry and `aux/local_ancestry_inference` is local
   ancestry, and finding the first is not finding the second.
5. **Label every handed-over step terminal or notebook**, and put the whole real value in it. A step with a
   placeholder in it is a step that fails at 11pm.
