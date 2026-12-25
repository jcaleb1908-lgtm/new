##### BEGIN V25: inflammatory bowel disease, diagnostic delay and emergency presentation (TOPICS.md 25) #####
# Days from the first recorded gastrointestinal symptom to the first IBD code, and whether the delay differs by
# group. The second question is whether people with a long delay were more likely to reach the diagnosis through
# a hospital visit rather than a clinic.
#
# The obvious trap: a symptom code five years before an IBD code is usually a different episode, and coded data
# cannot tell us which. The window is capped at five years and the cap is reported, not hidden.
# Safety guard: retain the historical implementation, but refuse direct execution as well as the runner.
raise SystemExit("STOPPED, nothing was run: topic 25 is DROPPED. See its VERDICT.md.")

import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P

C.begin("V25", "IBD: diagnostic delay and how people present")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["ibd", "gi_symptom", "htn", "dm", "ckd", "cvd", "obesity", "depression"],
                 survey=True)
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 25, IBD delay")
OUT = {}


def p_delay():
    f, flow = D.delay_to_event(STATE, ("gi_symptom",), "ibd", max_years=5)
    C.show("1", "From the first gastrointestinal symptom code to the first IBD code", flow, counts=["n"])
    if not len(f):
        print("V25: STOP - nobody has both a symptom code and an IBD code.")
        return
    cov = D.covariates(f.index, STATE["persons"], STATE["dx"], STATE.get("pm"), index=f["diagnosis_date"])
    f = f.join(cov)
    f["race_ethnicity"] = D.race_ethnicity_series(
        f.index, STATE["persons"], C.load_state("survey", required=False),
        C.load_state("survey_roles", internal=False, required=False))
    OUT["f"] = f
    C.show("2", "How long the delay is", D.pctl_table(f["delay_days"], name="days"), counts=[],
           note="Percentiles, not a mean: the distribution has a long tail and a mean would hide it.")
C.part("1 the delay", p_delay)


def p_by_group():
    f = OUT.get("f")
    if f is None or len(f) < 100:
        print("V25: STOP - fewer than 100 people with a measurable delay.")
        return
    # A median split looks natural and fails quietly: if most delays are alike, "above the median" can be empty.
    # The primary cut is therefore a fixed clinical one, with the median split reported beside it as a check.
    cut = 180
    f = f.assign(long_delay=f["delay_days"].gt(cut).astype(int))
    med = f["delay_days"].median()
    if f["long_delay"].nunique() < 2:
        f = f.assign(long_delay=f["delay_days"].gt(med).astype(int))
        cut = med
    C.show("2b", "The cut used to define a long delay", pd.DataFrame([
        {"cut_days": float(cut), "median_days": float(med) if pd.notna(med) else None,
         "above_the_cut": int(f["long_delay"].sum()), "at_or_below": int((f["long_delay"] == 0).sum())}]),
        counts=["above_the_cut", "at_or_below"],
        note="180 days is the primary cut. If every delay sits on one side of it the median split is used "
             "instead, and this table says which happened, because a split that produces one group would "
             "otherwise look like a failed model.")
    t, ok = D.gate(f.assign(event=f["long_delay"]), "long delay vs short", n_params=8)
    C.show("3", "Feasibility gate for the group comparison", t,
           counts=["population", "events"],
           note="The outcome here is a delay above the median, which is common by construction, so a prevalence "
                "ratio is the right measure and an odds ratio would overstate it.")
    if not ok:
        print("V25: STOP at the group comparison.")
        return
    covs = [c for c in ("sex", "hx_depression", "hx_obesity") if c in f]
    tab = P.pr_table(f, "long_delay", "race_ethnicity", covs=covs,
                     numeric=["age"] if "age" in f else [], label="long diagnostic delay")
    C.show("4", "Who waits longer for the diagnosis", tab, counts=["n", "events"],
           note="Prevalence ratios against the largest group. Survey-derived race and ethnicity, with the OMOP "
                "level used where the survey answer is missing.")
    OUT["ok"] = True
C.part("2 who waits longer", p_by_group)


def p_presentation():
    f = OUT.get("f")
    if f is None or not OUT.get("ok"):
        print("V25: no presentation analysis.")
        return
    visits = STATE.get("visits")
    if visits is None or not len(visits) or "n_visits_ref_year" not in visits.columns:
        print("V25: visit counts are not available in a usable form, so how people presented cannot be read here. "
              "This needs per-visit dates around each person's own diagnosis, which the main extraction does not "
              "pull. Add a small per-person visit query before writing this aim up.")
        return
    v = visits.set_index("person_id")
    f = f.assign(visits_before=pd.to_numeric(v.reindex(f.index).get("n_visits_ref_year"), errors="coerce"))
    C.show("5", "Recorded visits in the reference year, by length of delay",
           f.groupby(f["delay_days"].gt(f["delay_days"].median()).map({True: "longer", False: "shorter"}))
            .agg(people=("visits_before", "size"), median_visits=("visits_before", "median")).reset_index(),
           counts=["people"],
           note="The visit window in the extraction is a fixed reference year, not a window around each person's "
                "own diagnosis, so read this as background and not as the pre-diagnostic utilisation measure.")
C.part("3 how people presented", p_presentation)
C.end()
##### END V25 #####
