# Verdict: topic 30 - undiagnosed hypertension at enrolment

**Verdict: DROP as framed. It is already published.** Hypertension (2024, PMC10962384) did this in All of Us v7:
219,700 participants, the same definition (mean of three baseline readings at or above 140/90, excluding known
hypertension), 42,128 undiagnosed (19%), by race, ethnicity and 3-digit-ZIP deprivation, with an interaction.
I read that paper myself; this is not a model's guess.
**Binding constraint:** novelty, not data. The data is excellent for it, which is why it was done.
**Analytic N [estimate]:** very large, well over 100,000 on v9.
**Worth publishing:** only with a genuinely new angle, such as what happens after the measurement (does a diagnosis or
a drug appear in the following year, and for whom), which is a different study from the published prevalence one.
**Code:** `V30_silent_htn.py` is written and passes its offline test. It is kept because the cohort and the
measurement handling are reusable, not because the question is open.
