@README.md

Rules for Claude in this repo: the kit is jcaleb1908-lgtm/8-AllOfUs (ANALYSIS-STANDARD, MISTAKES-REGISTER,
STUDY-LIFECYCLE, aou-analysis skill). This repo is public: never put participant-level data, counts 1-20, or Workbench
output other than masked ALL_TABLES.txt here. Each topic lives only in its own folder under topics/.
Run the topic's `code/test_synthetic.py` before every commit that touches its code.
Every reply that involves the Workbench ends with **Workbench steps**: the full numbered list Jonathan runs, in order,
copy-paste ready (terminal commands and whole notebook cells with real values), plus the file to send back.

## Two-phase analysis and release rule (2026-12-25)

1. **Build and analyze first.** Freeze the question, estimand, protocol, and model plan before interpreting real results. Write the full analysis and test with synthetic data outside the Workbench. Inside the secure Workbench, calculations, diagnostics, model fitting, and provisional result tables can use complete numerical values without suppression. Keep these private, clearly labeled INTERNAL, and never copy them out; no real data in Git, chats, model inputs, logs shared outside, or other external systems.
2. **Do not interrupt development with repeated presentation masking.** Quietly preserve existing export safeguards and use synthetic failure/disclosure tests. Debug with code, synthetic fixtures, and data-free error/status categories, rather than exporting interim raw tables. Do not change the question or significance thresholds to fit results.
3. **Final release is a distinct, mandatory step.** Once the analysis is complete, freeze the internal run and review each final table, figure, caption, text summary, denominator, overlapping subgroup, and earlier proposed release together. Suppress counts 1–20, complementary/inferable cells, and dependent estimates or percentages as required by current All of Us policy; remove identifiers, paths, raw exceptions, and participant-level content. Test the release artifact for direct and cross-table subtraction leaks. Fail closed if any table cannot be reviewed safely. Preserve the internal results inside the Workbench.
4. **Only release-ready aggregates may leave the Workbench.** Jonathan personally reviews and authorizes any egress; only a separately generated, verified masked `ALL_TABLES.txt` (and explicitly reviewed figures/tables if needed) is eligible for sharing. If an interim masked diagnostic is essential before the final analysis, apply the same export gate to that diagnostic. Never disable the existing suppression functions on an externally shareable output or commit real output to Git. The final release step is a gate, not a reason to alter the prespecified analysis.
5. **Git history cleanup:** after a history rewrite, refresh/reclone from the clean remote before making changes. Never merge or push a stale checkout back into clean history.
