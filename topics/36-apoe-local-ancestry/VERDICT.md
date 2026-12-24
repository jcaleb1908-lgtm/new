# VERDICT — APOE e4 by local ancestry on continuous cognition
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Both models say yes, but ChatGPT rates it CONDITIONAL with substantial risk of being underpowered.
IS IT WORTH IT: Yes if it is powered.
WHY: The strongest signal of the night: the only two topics both models independently kept are this and 27. But a prior HCHS/SOL interaction test was null, so this may be powered only to produce another null. It also depends entirely on whether precomputed local ancestry is usable at a single locus.
NEXT: Second job. Settle the local ancestry question first, then the interaction-stratum counts.

CODE: `V36_apoe_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "36"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and decided: **ABANDON.** No local-ancestry asset is loaded in this workspace, and the whole design is
an interaction with it. Everything else is here: 66,610 people have a cognitive assessment, 48,442 of them were 50
or over at the first one, and the flanker tables carry per-sitting scores. If the documented coverage were
proportional, the intersection would be about 29,800 people, which would be enough for a 0.076 SD difference - the
literature's effect of interest is 0.05 to 0.10 SD, so the design was marginal even before the asset turned out to
be missing. Revivable if local ancestry is added to the Controlled Tier workspace.
