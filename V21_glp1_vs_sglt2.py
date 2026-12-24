##### BEGIN V21: GLP-1 RA vs SGLT2 inhibitor, incident dementia or stroke (TOPICS.md 21) #####
# New-user active-comparator design. Both classes are second-line in type 2 diabetes, which is what makes the
# comparison worth making: people who start one are more like people who start the other than like people on no
# drug, so confounding by indication is smaller than in a drug-vs-nothing design.
#
# What this cell cannot settle, and says so in its output: this CDR has no usable days supply, so exposure is the
# first recorded prescription rather than a first dispensing, and nobody is censored when they switch or stop.
# Read that limitation as part of the result, not as a footnote.
import aou_core as C
import designs as D

C.begin("V21", "GLP-1 RA vs SGLT2 inhibitor: incident dementia or stroke")
D.run_target_trial(
    "V21", "GLP-1 vs SGLT2",
    arm_a="glp1", arm_b="sglt2",
    outcome_keys=("dementia", "alzheimer", "stroke"),
    outcome_name="incident dementia or stroke",
    washout_days=365,
    min_followup_days=180,
    exclude_keys=("dm_t1", "dementia", "alzheimer", "stroke"),
    run_control=globals().get("RUN_CONTROL", {}), label="topic 21, GLP-1 vs SGLT2",
    note="Type 1 diabetes is excluded, because neither class is indicated the same way there.",
)
C.end()
##### END V21 #####
