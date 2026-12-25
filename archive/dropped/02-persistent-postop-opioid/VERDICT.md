# VERDICT — Persistent post-operative opioid use
Source of this verdict: ChatGPT 6.2 Sol High and Gemini Neon, driven in Jonathan's Chrome on 2026-12-24, plus a web novelty search.
NOT verified against the CDR. The Workbench counts decide.

CAN WE DO IT: Only reshaped. Prescribing is recorded, consumption is not, so the pharmacogenomic arm goes.
IS IT WORTH IT: Only if clearly differentiated from existing All of Us opioid work.
WHY: ~5,000-15,000 with follow-up and SDOH, a guess.
NEXT: Parked.

CODE: `V02_postop_opioid_counts.py` at the repo root, run with `STAGE = "topic"` and `TOPIC = "02"` in RUN_PM_IN_WORKBENCH.py. It is a counting cell: it prints the numbers and the conditions for abandoning this topic, and fits nothing. Tested offline only, against synthetic data.

## First real run, 2026-12-24 (CDR v9 `C2025Q4R6`, UTI workspace)

Ran, and found a fault of its own. About 25,000 people have a matching elective operation, but the step
labelled "no opioid record in the 180 days before the operation" kept exactly the people who had one: the extraction
holds a first and a last opioid date, and naivety in a window cannot be read from them. The step now says what the
dates can carry, "no opioid record at all before the operation", and the procedure set no longer matches femur and
tibia osteotomies or cholangiography without a cholecystectomy. **Re-run before quoting any count here.** The
abandon condition (fewer than 200 eligible) was not met on the faulty definition and probably will not be on the
corrected one, but persistence still needs the per-fill query this cell names.

## Second run, 2026-12-24 (fixed code, CDR v9 `C2025Q4R6`, UTI workspace)

The inverted naive filter is fixed and the numbers are now the ones the design meant: 38,853 people with a
recorded elective operation (the corrected code set: cholecystectomy, hip, knee and shoulder arthroplasty,
inguinal hernia repair, carpal tunnel release), 11,738 of them with **no opioid record at all** before it, 8,385
with a record on or after it, and 6,355 whose last opioid record is at least 90 days later. The abandon condition
(200) passes by a wide margin. **Still not answerable as written**: persistence is fills inside day 90-180 and the
extraction holds only a first and a last date, so the next step is one small per-person fill query - the only new
query any surviving topic needs. Days supply stays missing, so a long single prescription cannot be told from
repeated short ones, whatever is spent.
