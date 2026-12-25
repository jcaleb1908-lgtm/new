# Code-only independent audit, 2026-12-25
- Use the exact v9 inventory dataset and linked CDR; no OMOP specimen fallback. One participant-key column required. Noncollection dates cannot substitute for collection dates; explicit plasma/serum status required; conflicting statuses at the same person/kind/date are unknown, not positive.
- Recompute EHR capture per disease index using only EHR visit dates up to that index. At-risk time and windows remain protocol-defined and use one person, not tubes. Repeat specimens on the same day cannot increase person counts.
- Protect complementary cells, bind every displayed count to its exact registered table/cohort/stage/variable/level; do not reveal the hidden category's local verdict.
- A confirmed earlier-export history is required before candidate output. Prior output counts must not be in Git; prior comparisons use an investigator-reviewed local-only ledger. Final joint scan still precedes candidate release. No live data or Workbench touched during this code audit.
- Inconclusive sensitivity does not confirm a primary verdict. Only the prospectively defined primary contrast determines primary classification.
