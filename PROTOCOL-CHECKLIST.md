# Protocol checklist and one-run architecture

What a topic has to satisfy before it is allowed to consume compute, and how a topic is built so that it needs
one run rather than a sequence of them. Drawn from faults this portfolio actually hit, each of which cost a
re-run: every line below is here because something went wrong without it.

Use it with the kit's own standards (`8-AllOfUs`: ANALYSIS-STANDARD, MISTAKES-REGISTER) rather than instead of
them. This file adds the portfolio-level gates; the kit holds the analysis rules.

---

## Part 1 — Four analysis gates and one release gate, in order

A topic passes Gates 1–3 before a bounded feasibility query; Gate 4 uses that query to decide whether the
prespecified analysis may proceed. No model is fitted unless all four analysis gates pass. Gate 5 is a
separate mandatory release gate after the internal analysis and before any result leaves the authorized
Workbench. It does not change the analysis plan or the internal calculations.

### Gate 1 — Novelty, against a primary record

- [ ] The estimand is written as one sentence before any search: population, exposure, comparator, outcome,
      time zero, and the measure (ratio, difference, rate).
- [ ] Each near-neighbour paper is recorded with its PMID or DOI, and with **what it actually estimated** —
      not its title. A title overlaps; an estimand either collides or does not.
- [ ] Same-cohort work is flagged separately from same-question work. A paper in All of Us answering this
      question closes it; a paper elsewhere answering it with dispensing data, longer follow-up or a real
      comparator closes it too, and for a stronger reason.
- [ ] Every citation says whether it was read as full text, abstract, preprint or search excerpt. An abstract
      is not upgraded to a full paper without reading it.
- [ ] A citation that cannot be confirmed is marked unverified **where it is used**, and no disposition rests
      on it alone.

### Gate 2 — Code validity, by reading the code

- [ ] The cohort the code builds is the cohort the protocol describes. Check the actual arm, inclusion and
      exclusion arguments — not the file's comment header, and not the verdict file.
- [ ] Every inclusion the protocol claims is implemented by something. A design helper that takes no parameter
      for a required diagnosis cannot be enforcing one.
- [ ] Concept sets resolve by code or named root at run time, with the resolved name printed and checked. No
      typed concept IDs as truth.
- [ ] Exposure is fixed at time zero; nothing measured after time zero enters the exposure or the index date.
- [ ] A filter's sense is tested, not assumed. "No record in a window" cannot be read from a first and last
      date alone — state what the stored dates can actually carry.
- [ ] Missing values are not silently a category. A comparison against a missing value is false, which
      quietly counts unmeasured people as unaffected.
- [ ] Follow-up ends at last activity, death or the CDR cutoff; decedents are kept; non-response is a level.
- [ ] Calendar time is in the model wherever the arms enter the data at different times.
- [ ] Any grouping of rare covariate levels is clinically and methodologically justified and specified before
      observing outcome-by-level results. If the planned model is not estimable, report the reason and use only
      a prespecified alternative; do not choose groups to make a result fit. Disclosure suppression is separate.
- [ ] A failed fit prints a table saying why it failed. It never vanishes.

### Gate 3 — Measurement and design limits

- [ ] Each limitation is written as what it does to the estimate, with a direction where one is known — not as
      a hedge in a discussion section.
- [ ] Surrogates are named as surrogates, and anything whose definition shares a term with the exposure says
      so (adjusting for a component of the exposure's own formula is not adjustment).
- [ ] Absence of a code is not treated as absence of disease, and out-of-system care is stated wherever
      ascertainment depends on one health system.
- [ ] Survey items answered once, after enrolment, are labelled and never used as baseline confounders of an
      earlier clinical state.
- [ ] A design that cannot adjudicate the question in either direction is stopped here, whatever its counts.

### Gate 4 — Feasibility, last

- [ ] Specify the question, cohort, exposure, outcomes, thresholds and model plan before the feasibility
      query. Count availability and eligible events before fitting; document any justified design amendment
      before the full analysis, not in response to fitted estimates.
- [ ] The kit's floor: at least 21 in the smaller arm, at least five events per model parameter. This is an
      initial feasibility screen, not evidence of sufficient statistical power, precision, or stable estimation.
- [ ] Count actual events among the exposed and comparator in the eligible analysis population. `events x
      exposed / population` is a planning approximation, not an observed exposed-event count or a substitute.
- [ ] Assess precision and power for the prespecified estimand and relevant strata; the model must also pass
      its own stability and design checks. Clearing a floor alone is never a verdict on a topic.

### Gate 5 — Disclosure, before anything leaves

- [ ] Complete the analysis using full numerical values inside the authorized Workbench. Review all proposed
      release tables, figures, captions, and text together, including overlapping strata and prior releases.
- [ ] No participant count of 1–20, direct or derivable by subtraction from a row or column total or across
      outputs. Suppress complementary cells and dependent estimates where necessary to prevent inference.
- [ ] Non-person quantities (records, positions, haplotypes or ancestry patterns) are explicitly labelled by
      unit, but may still disclose or narrow participant counts, rare genomic patterns, or identities. Release
      them only after a policy-compliant review; withhold or aggregate them when the risk cannot be resolved.
- [ ] Notebook outputs cleared before any commit; raw data, unsuppressed summaries, run folders, logs and
      `*_INTERNAL*` stay in the authorized Workbench. Export only the separately reviewed release artifact.
- [ ] Programme notification before publication or presentation.

---

## Part 2 — One-run architecture

The aim: a topic runs once and either produces its result or stops with a reason precise enough to act on. A
second run is a defect, not a step.

**Look before you count.** Metadata is free: resources, datasets, tables, columns, bucket folders. Counting is
not. Every workspace starts with the free probe, and nothing is declared absent on a listing that stopped
above where the data lives.

**One extraction, many topics within the same authorized Workbench scope.** Each cell declares what it needs
and reuses saved state only where the same workspace's authorization, approved research purpose, access tier,
release and variable definitions cover the request, querying only the gap. Record what was reused, fetched
and scanned without exposing identifiers or counts in external logs. Never transfer or reuse protected caches
across workspaces or shared external storage contrary to program policy.

**One guarded entrypoint.** The notebook cell sets the settings and the runner reads them; the file is never
edited in the workspace. One topic per cell, one named output folder per notebook, so parallel topics cannot
overwrite each other's state.

**Every cell standalone.** With no prior state a cell fetches what its own topic needs and nothing else. The
same code can run in each properly authorized workspace, but each workspace acquires and retains its own
protected state.

**The gate is inside the cell.** A cell prints its feasibility gate first and fits nothing unless the gate
passes. A printed STOP is the cell working.

**A gate that can fire for two reasons must say which.** The error that explains a stop is printed *above* the
gate, not below it. A stop that asserts the interesting cause whenever the boring one is true is worse than no
gate at all.

**A gate must be able to say "I could not see".** GO, INDEX, DROPPED, INCONCLUSIVE — with the reason. A gate
with no inconclusive verdict eventually reports DROPPED when it means it could not look.

**Present is not readable.** Record whether an asset is readable by the thing that will read it. A folder of
indexed files is not a BigQuery table, and reporting GO on that prints an empty denominator that reads as
"nobody" rather than "not readable from here".

**Read the release's own documentation.** A `readme.txt` beside the data answers more than inference does, and
costs nothing.

**Thresholds are imported, never restated.** A gate's floors live in one place, with a test that fails if any
consumer restates them. Floors are feasibility floors and are not offered as a power calculation.

**Synthetic tests prove the gate bites.** Every topic's `code/test_synthetic.py` runs before every commit that
touches its code, and includes at least one fixture built to fail — a deliberately broken input that the gate
must catch. A gate never tested against a failing case is untested.

**Fix the tool, not the symptom.** When a run exposes a fault, the fix goes into the shared helper and into
the offline fixture, so the next workspace starts where this one finished.

**Label every handed-over step terminal or notebook,** with real values in it. A step with a placeholder in it
is a step that fails at the end of a long night.
