##### BEGIN V10: retired. Topic 10 is topics/10-zoster-phn/code/RUN_Z10.py #####
# The cell that stood here took each person's FIRST ANTIVIRAL EVER and asked whether it fell within 3 days of the zoster
# code, so anyone treated years earlier for herpes simplex was counted as untreated. It also compared postherpetic
# neuralgia between treated and untreated people, which confounding by indication makes unreadable. Both are gone.
# This stub queries nothing and fits nothing; it keeps the STAGE="topic" list working and says where to go.
import pandas as pd

import aou_core as C

C.begin("V10", "Zoster: retired cell, use the topic 10 protocol runner")


def p_pointer():
    C.show("1", "Topic 10 has moved", pd.DataFrame([
        {"what": "why", "where": "the outcome used the first antiviral ever, not one near the zoster episode"},
        {"what": "protocol", "where": "topics/10-zoster-phn/PROTOCOL.md"},
        {"what": "how to run", "where": "topics/10-zoster-phn/README.md"}]), counts=[])
C.part("1 pointer", p_pointer)
C.end()
##### END V10 #####
