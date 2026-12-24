##### BEGIN V26: SGLT2 inhibitor vs DPP-4 inhibitor, heart-failure hospitalisation (TOPICS.md 26) #####
# Same design family as V21, and the closest thing on this list to a question with a known answer: the trials
# found a heart-failure benefit for SGLT2 inhibitors. That makes this a replication in a more diverse cohort
# rather than a new question, and the write-up has to say so.
#
# The outcome is the weak point. All of Us captures hospitalisations only inside contributing health systems
# (the kit's access lesson AL2), so a heart-failure admission elsewhere is invisible. The count here is a floor.
# A sensitivity analysis restricted to people with dense records is the honest check, and part 4 runs it.
import pandas as pd

import aou_core as C
import designs as D
import pmcore as P

C.begin("V26", "SGLT2 inhibitor vs DPP-4 inhibitor: heart-failure hospitalisation")
out = D.run_target_trial(
    "V26", "SGLT2 vs DPP-4",
    arm_a="sglt2", arm_b="dpp4",
    outcome_keys=("hf",),
    outcome_name="incident heart failure",
    washout_days=365,
    min_followup_days=180,
    exclude_keys=("dm_t1", "hf"),
    run_control=globals().get("RUN_CONTROL", {}), label="topic 26, SGLT2 vs DPP-4",
    note="Heart-failure capture is partial, so this is a floor on the event rate, not a rate.",
)


def p_sensitivity():
    f = out.get("f")
    if f is None or not len(f) or not out.get("ok"):
        print("V26: no sensitivity analysis, the main gate did not pass.")
        return
    visits = C.load_state("visits", required=False)
    if visits is None or not len(visits) or "n_visits" not in visits.columns:
        print("V26: no visit counts available, so the well-observed restriction cannot be applied.")
        return
    v = visits.set_index("person_id")["n_visits"]
    dense = pd.to_numeric(v.reindex(f.index), errors="coerce").ge(v.median())
    g = f.loc[dense.fillna(False)]
    t, ok = D.gate(g, "SGLT2 vs DPP-4, well-observed only", n_params=10, exposure="treated")
    C.show("8", "The same contrast among people with denser records", t,
           counts=["population", "exposed", "events"],
           note="Restricted to people with at least the median number of recorded visits. If the estimate moves "
                "a lot here, incomplete capture is driving the main result.")
    if ok:
        # The SAME adjustment set as tables 5 and 5b, the index year included. Without it this table read 0.587
        # against the primary 0.973 on 2026-12-24, and its own note invited that gap to be read as incomplete
        # capture when nearly all of it was the missing calendar-year term: the arms start years apart.
        covs = [c for c in ("sex", "hx_htn", "hx_dm", "hx_ckd", "hx_cvd", "hx_obesity") if c in g]
        num = [c for c in ("age", "index_year") if c in g]
        res, _ = P.fit_poisson_pr(g, "event", "treated", covs=covs, numeric=num)
        rate, _ = P.fit_poisson_rate(g, "event", "treated", "time", covs=covs, numeric=num)
        # One row each, under one `ratio` column: stacking the two dicts put the PR and the IRR in columns of
        # their own and left half of each row blank, which is how table 9 printed on 2026-12-24.
        rows = [{"measure": lab, "ratio": r.get("PR", r.get("IRR")), "lo": r["lo"], "hi": r["hi"], "p": r["p"],
                 "n": r["n"], "events": r["events"], "status": r["status"]}
                for lab, r in (("PR, people", res), ("IRR, person-years", rate))]
        C.show("9", "Well-observed estimate", pd.DataFrame(rows),
               counts=["n", "events"],
               note="Both rows are the same model as the primary analysis, on the denser-record subset: the "
                    "prevalence ratio (PR) for comparison with table 5, and the incidence-rate ratio (IRR) for "
                    "comparison with table 5b, which is the one to read.")
C.part("4 sensitivity: well-observed people", p_sensitivity)
C.end()
##### END V26 #####
