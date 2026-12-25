# Repository guide — current organization

For current status and analysis routes, start from [README](README.md), [portfolio coordination](PORTFOLIO-COORDINATION.md) and the [investigator run queue](RUN-QUEUE-DEC25.md). This guide replaces the earlier shared-UTI workspace instructions.

## Directory structure

- `topics/<ID>-<slug>/`: only the seven conditional active directions (03, 10, 19, 24, 34, 36, 37). Each directory contains an independent conditional research package integrated on main.
- `archive/parked/`: 01, not approved to run.
- `archive/dropped/`: preserved topic records for the 13 closed/dropped screened topics, plus a historical index for the 16 earlier exclusions. Topic 15 was already removed and has a closure pointer.
- `templates/topic-template/`: generic folder template, not a research idea.
- `reference/`, shared root modules and tests: common source and public provenance. Keep the existing root V*/P* cells and ordinary historical docs at their original paths for integration compatibility, but do not run the legacy screening programs against the CDR.

The old RUN.md, TOPICS.md, HANDOFF.md, CELLS-TO-PASTE.md, WORKSPACE-LESSONS.md and historical verdict files are background/provenance only. Their earlier workspace paths, feasibility GO language, sample commands, screening plan or estimated sample sizes do not supersede the dated run queue. Current closure reasons are indexed in the archive and decision registry.

## Current workflow

1. Read the topic's integrated protocol and code guide (see queue). Approve estimand, exact exposure/outcome definitions, analysis, cost guard and stopping criteria before interpreting results.
2. Use the corresponding dedicated authorized Workbench. Verify Controlled Tier v9 CDR `C2025Q4R6` and each actual dataset/bucket resource. Do not assume another workspace's sample CDR or bucket identifier is valid; do not run the legacy combined screening extraction.
3. Test code with synthetic data outside the Workbench; use the guarded topic entrypoint only when protocol and gates are approved. STOP/HOLD is an acceptable finding of design inadequacy; do not loosen gates or rerun to chase significance.
4. Analysis and interim exact results stay entirely in the authorized Workbench. Only separately prepared final aggregates eligible after investigator's complete disclosure review may leave. See [CLAUDE.md](CLAUDE.md) for the two-phase rule, [protocol checklist](PROTOCOL-CHECKLIST.md) and shared kit `jcaleb1908-lgtm/8-AllOfUs`.

## Integration

This reorganization preserves prior topic trees with ordinary Git renames; no protected workspace files or historic outputs were copied into Git. Main contains the seven reviewed code packages, with source branch history retained for provenance. Each run still belongs in its own workspace. Root compatibility cells are not new deliverables. Any later cleanup of their paths must be coordinated with the shared runner and synthetic tests; preserve archived work and use current data-safety rules.
