# VERDICT — Functional neurological disorder diagnostic odyssey
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Only reshaped. Symptom onset and prior reasoning need clinical notes we do not have.
IS IT WORTH IT: Yes, pre-diagnostic burden is genuinely understudied.
WHY: ~500-1,500 coded FND patients, a guess. Reshape to utilisation before the first FND code.
NEXT: Parked, but the most interesting of the reshaped ones.

CODE: `V03_fnd_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "03"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran. 2,669 people have an FND code, 2,494 of them have recorded visits, and their median recorded visit
count is high enough that the utilisation question is real. Depression, anxiety and migraine codes before the FND
code are each in the four figures. The abandon condition (fewer than 300) is not met. **Still a counting cell**: the
pre-diagnostic window needs visits dated against each person's own first FND code, which is the small query named in
table 2.

## Study package, 2026-12-25

**Verdict: go to a signed protocol, with a narrower claim.** Large EHR studies of FND already exist (TriNetX). What was not found is dated care
in the 365 and 730 days before a repeated strict FND code, against matched people without FND. Two papers must still be read in full
(`literature/LITERATURE.md`).

- `V03_fnd_counts.py` stays the feasibility count. The study is `code/RUN_FND.py`; see `README.md`.
- **The counts above are too broad.** They come from `pmcore.DX["fnd"]`, whose pattern `300\.1[13]` also takes ICD-9 300.13, dissociative fugue,
  which is not FND. They also include people coded only once. The number with a repeated F44.4-F44.7 code is not known yet; under 300, the run stops.
- `pmcore.py` is shared by other topics, so it was left alone here. This study uses its own lists.
