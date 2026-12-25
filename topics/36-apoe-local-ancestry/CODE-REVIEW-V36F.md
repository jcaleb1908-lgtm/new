# Review of `V36_apoe_final_gate.py` on `codex/parked-feasibility-gates`

Reviewed 2026-12-25 against commit `200271b`, as a read of the branch only. Nothing was merged, duplicated, pushed to
that branch or run against real data. The five synthetic tests were run offline and all five pass, as the handoff
said. The branch sits cleanly on `main` at `4a99897`.

## What is right, and worth keeping

The things most likely to be wrong in a cell like this are right here.

- **The epsilon-allele coding is correct.** At rs429358 REF=T/ALT=C and at rs7412 REF=C/ALT=T, so e4 = (ALT, REF),
  e2 = (REF, ALT), e3 = (REF, REF) and e1 = (ALT, ALT). The code reads exactly that, and excludes anyone carrying an
  e1 haplotype. This is the single easiest thing to flip in an APOE study and it is not flipped.
- **REF and ALT are verified, not assumed.** `rec_key` admits a record only when its own REF and ALT match the
  expected pair, so a file with the alleles the other way round is rejected rather than silently recoded. A record
  that appears twice at the same position is dropped rather than picked between.
- **Phase is required, never inferred.** `decode` parses `0|1` and refuses `0/1`, so an unphased call becomes missing
  and the person is excluded. The bridge then keeps a person only when heterozygous markers on *both* sides agree on
  orientation and none contradicts it, and drops anyone with evidence both ways.
- **The estimability check is real.** The contrast is tested against the row space of the design by SVD before any
  MDE is computed, so a collinear or unidentified contrast returns HOLD instead of a number.
- **Disclosure discipline holds.** The cell emits one row of two strings. No count, no coefficient, no MDE value and
  no identifier reaches the output, and the floors (2,000 analytic rows; more than 20 e4 carriers in each of the two
  contrast groups) are checked before anything is computed.
- **The column names in the SQL are correct.** `ds_flanker_metadata` does hold `SITTING_ID`, `PERSON_ID` and
  `TEST_START_DATE_TIME`, and `ds_flanker_outcomes` does hold `SITTING_ID`, `PERSON_ID` and a `FLOAT` `SCORE`. Checked
  against the 2026-12-25 probe's own table 5 rather than assumed.
- **`decode` factorises the sample field before parsing it.** A record of this release is one line per 329,756
  samples; parsing the distinct genotype strings instead of all of them is what makes reading a 121 GiB file
  affordable without a cluster.

## Genuine issues, in the order they would cost something

### 1. Every failure prints the same thing, so a bug is indistinguishable from a verdict

`run_cell` wraps the whole body in `except Exception` and reports `"INCONCLUSIVE: " + stage`. A deliberate gate
failure (`release unresolved`, `exact target absent`), a typo, a missing column, a BigQuery error and a network
timeout all surface as one line naming a stage. The run costs money and the output cannot say whether the data failed
the gate or the code broke on the way to it.

Catching everything is right for disclosure; losing the distinction is not. A dedicated exception for the deliberate
stops, and the exception's class name - not its message - for everything else, separates "this workspace cannot
support the study" from "this cell has a bug" at no disclosure cost. `KeyError` carries no participant data.

### 2. The code path the real data will almost certainly take is the one with no test

If both targets are present in the local-ancestry VCF, the cell reads ancestry and genotype from one file. Otherwise
it reads genotypes from the phased callset and bridges orientation across flanking markers. FLARE writes ancestry at
its own marker set, not at every variant, so the second path is the likely one - and `read_bridge` has no test at
all, while the mocked entrypoint only ever returns records for `lo == hi`, which is the single-file path. `infer`'s
bridge logic is unit-tested; the reader that feeds it is not.

The 2026-12-25 run can settle which path applies before any money is spent: that window held six records, and their
positions are already in the slice. If neither 44,908,684 nor 44,908,822 is among them, the bridge is the live path
and should be tested before it runs.

### 3. The query's scan size is suppressed

`cohort_query` wraps `P.qn` in `redirect_stdout`, which swallows the scan figure the helper prints. That figure is not
a diagnostic and not participant data - it is the bill, and this repo prints it on purpose. A gate whose entire job is
to decide whether to spend more should not hide what it just spent.

### 4. The variant positions are hard-coded against the build

`T1` and `T2` are GRCh38 coordinates written as constants. The exact REF/ALT check is a real mitigation - a wrong
position is unlikely to carry T>C and C>T - but a build or liftover mismatch would produce a confidently wrong
exposure with nothing in the gate to catch it. The variant annotation ships as `vat_complete.bgz.tsv.gz` with a
`.tbi`, so the rsID at each position can be read back for a few cents rather than asserted.

### 5. Two smaller things

- `related_samples` raises when the cohort shares no sample with the relatedness manifest. As a check that the two ID
  spaces match this is sound, but it also fails a cohort that legitimately contains nobody related. Unlikely at this
  size; still a hard stop on a soft condition.
- `MAX_FLANK_RECORDS = 64` across a 5.1 kb window raises rather than truncating, which is the right choice. The
  measured density at this locus is six records in 5 kb, so it will not trip here.

## One statistical note, not a defect

The MDE is computed at unit residual SD and labelled as such. Compared against a literature effect of 0.05 to 0.10 SD
it is therefore slightly optimistic in the same direction as this topic's own table 9: covariate adjustment shrinks
residual SD, and relatedness and ancestry imbalance both widen the standard error. A PASS at 0.10 should be read as
the ceiling of what this design can see, not as headroom.

Using Flanker alone rather than the pooled battery is a narrowing, not an error: fewer people, one validated score,
no cross-task harmonisation to defend. Worth stating as a choice in any write-up.

## Position

The gate is sound work and its hard parts are right. Issue 1 should be fixed before it runs, because without it a
failed run teaches nothing; issue 2 decides itself from a free reading of six positions. Neither is a reason to hold
the branch.
