##### BEGIN V10: herpes zoster, antiviral timing and postherpetic neuralgia (TOPICS.md 10) #####
# The vaccination half of this topic is out: a claims study of 4.12 million people covers uptake, and All of Us
# records only vaccines given inside contributing systems, so any uptake figure here is a floor.
#
# What is left is worth asking: who gets an antiviral within 72 hours of the first zoster code, and who then
# develops postherpetic neuralgia. Both come straight out of the extraction.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P

C.begin("V10", "Zoster: antiviral timing and postherpetic neuralgia")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["zoster", "phn", "htn", "dm", "ckd", "cvd", "obesity", "depression"],
                 rx=["zoster_antiviral"],
                 survey=True)
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 10, zoster")
OUT = {}
EARLY_DAYS = 3          # "within 72 hours", as the treatment guidance puts it


def p_cohort():
    dx, drug = STATE["dx"], STATE["drug"]
    z = D._first(dx, "zoster")
    av = D._first(drug, "zoster_antiviral")
    phn = D._first(dx, "phn")
    flow = [("has a zoster code", len(z))]
    f = pd.DataFrame(index=pd.Index(sorted(z.index), name="person_id"))
    f["zoster_date"] = z.reindex(f.index)
    f["antiviral_date"] = av.reindex(f.index)
    f["phn_date"] = phn.reindex(f.index)
    f = f.loc[~(f["phn_date"].notna() & (f["phn_date"] < f["zoster_date"]))]
    flow.append(("no postherpetic neuralgia coded before the zoster episode", len(f)))
    f["days_to_antiviral"] = (f["antiviral_date"] - f["zoster_date"]).dt.days
    f["treated_early"] = f["days_to_antiviral"].between(-1, EARLY_DAYS).astype(int)
    f["phn"] = ((f["phn_date"] - f["zoster_date"]).dt.days.between(30, 365)).astype(int)
    C.show("1", "Building the zoster cohort", C.flow_mask(flow), counts=["n"])
    cov = D.covariates(f.index, STATE["persons"], dx, STATE.get("pm"), index=f["zoster_date"])
    OUT["f"] = f.join(cov)
    C.show("2", "Antiviral timing after the first zoster code",
           pd.DataFrame([{"treated within 3 days": int(f["treated_early"].sum()),
                          "antiviral later or never": int((f["treated_early"] == 0).sum()),
                          "median days when treated": float(
                              f.loc[f["days_to_antiviral"].ge(0), "days_to_antiviral"].median())
                          if f["days_to_antiviral"].ge(0).any() else np.nan}]),
           counts=["treated within 3 days", "antiviral later or never"],
           note="An antiviral dated one day before the zoster code is counted as early: coding order within an "
                "episode is not reliable to the day.")
C.part("1 cohort and timing", p_cohort)


def p_who_gets_treated():
    f = OUT.get("f")
    if f is None or len(f) < 100:
        print("V10: STOP - fewer than 100 zoster cases.")
        return
    t, ok = D.gate(f.assign(event=f["treated_early"]), "early antiviral", n_params=8)
    C.show("3", "Feasibility gate for the treatment-timing analysis", t, counts=["population", "events"])
    if not ok:
        print("V10: STOP at treatment timing.")
        return
    f = f.assign(race_ethnicity=D.race_ethnicity_series(
        f.index, STATE["persons"], C.load_state("survey", required=False),
        C.load_state("survey_roles", internal=False, required=False)))
    OUT["f"] = f
    covs = [c for c in ("sex", "hx_dm", "hx_ckd") if c in f]
    C.show("4", "Who is treated within three days", P.pr_table(
        f, "treated_early", "race_ethnicity", covs=covs, numeric=["age"] if "age" in f else [],
        label="antiviral within 3 days"), counts=["n", "events"])
    OUT["ok"] = True
C.part("2 who is treated early", p_who_gets_treated)


def p_phn():
    f = OUT.get("f")
    if f is None or not OUT.get("ok"):
        print("V10: no PHN analysis.")
        return
    t, ok = D.gate(f.assign(event=f["phn"]), "postherpetic neuralgia", n_params=8, exposure="treated_early")
    C.show("5", "Feasibility gate for the PHN outcome", t,
           counts=["population", "exposed", "events"],
           note="PHN is counted between 30 and 365 days after the zoster code. Earlier pain is the acute episode, "
                "and later pain is usually something else.")
    if not ok:
        print("V10: STOP at the PHN outcome.")
        return
    covs = [c for c in ("sex", "hx_dm", "hx_depression") if c in f]
    res, _ = P.fit_poisson_pr(f, "phn", "treated_early", covs=covs, numeric=["age"] if "age" in f else [])
    C.show("6", "Postherpetic neuralgia after early antiviral treatment",
           pd.DataFrame([res]).drop(columns=["dropped_constant"], errors="ignore"), counts=["n", "events"],
           note="This is not a trial. People treated early differ from people treated late in ways the record "
                "does not hold, above all how quickly they sought care, which also predicts PHN.")
C.part("3 postherpetic neuralgia", p_phn)
C.end()
##### END V10 #####
