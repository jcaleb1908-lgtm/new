##### BEGIN V11: biologics for psoriasis or hidradenitis and incident neuropathy (TOPICS.md 11) #####
# The migraine half of this topic is out: a Danish cohort of 5.38 million covers it. What survives is the
# neuropathy half, as a new-user active-comparator design: biologic against non-biologic systemic therapy, in
# people who already have the skin disease.
#
# Jonathan has existing psoriasis work in another repo. Check it before this is written up, so the two do not
# collide or silently disagree.
import aou_core as C
import designs as D

C.begin("V11", "Biologic vs non-biologic systemic therapy and incident peripheral neuropathy")
D.run_target_trial(
    "V11", "biologic vs non-biologic",
    arm_a="biologic_derm", arm_b="nonbiologic_derm",
    outcome_keys=("neuropathy",),
    outcome_name="incident peripheral neuropathy",
    washout_days=365,
    min_followup_days=365,
    exclude_keys=("neuropathy", "dm"),
    run_control=globals().get("RUN_CONTROL", {}), label="topic 11, biologics and neuropathy",
    note="Diabetes is excluded, because diabetic neuropathy would otherwise dominate the outcome and has nothing "
         "to do with the skin disease or its treatment.",
)
C.end()
##### END V11 #####
