##### BEGIN V27: healthcare discrimination and uncontrolled hypertension or diabetes (TOPICS.md 27) #####
# Close prior work exists in All of Us on perceived discrimination and health outcomes (J Gen Intern Med 2025,
# 10.1007/s11606-025-09627-y), so this needs a clinical outcome that work did not use. Measured control, from
# blood pressure and HbA1c rather than self-report, is that outcome.
#
# The timing problem is structural and is printed with every table: the social-determinants survey is answered
# once, after enrolment, so a discrimination answer cannot be a baseline confounder for a measurement taken
# earlier. Nothing here is called a baseline-adjusted effect.
import numpy as np
import pandas as pd

import aou_core as C
import designs as D
import extract as X
import pmcore as P

C.begin("V27", "Healthcare discrimination and uncontrolled hypertension or diabetes")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["htn", "dm", "htn", "dm", "ckd", "cvd", "obesity", "depression"],
                 labs=["hba1c"],
                 pm=True,
                 survey=True)
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 27, discrimination")
OUT = {}
TIMING = ("The social-determinants survey is answered once, after enrolment, so this is a labelled association "
          "and not a baseline-adjusted effect. The survey answer may post-date the measurement it is set beside.")


def p_label():
    survey = STATE["survey"]
    if survey is None or not len(survey):
        print("V27: STOP - no survey answers were extracted.")
        return
    roles = C.load_state("survey_roles", internal=False, required=False)
    C.show("1", "Which survey roles P00 recorded for this CDR",
           roles if roles is not None and len(roles) else pd.DataFrame({"role": ["(none recorded)"]}), counts=[],
           note="Roles come from P00's survey inventory, matched on the question text, because the question codes "
                "in the topic file are unverified.")
    # The healthcare items only (the sdoh_dms family), chosen by role. Until 2026-12-24 this searched for the question
    # wording inside question_code, which holds codes such as "sdoh_dms_1", so on real data it could only stop.
    codes = set() if roles is None or not len(roles) else set(
        roles.loc[roles["role"].eq("discrim_hc"), "question_code"].astype(str))
    disc = survey.loc[survey["question_code"].astype(str).isin(codes)]
    if not len(disc):
        print("V27: STOP - no healthcare-discrimination question was found in the extracted survey answers. "
              "Check P00's survey inventory for the question text this CDR uses.")
        return
    answered = disc.loc[~disc["answer_code"].astype(str).isin(P.SKIP_CODES)]
    if not len(answered):
        print("V27: STOP - every answer to the healthcare-discrimination questions is a skip.")
        return
    C.show("1b", "The answer levels, and which count as reporting discrimination",
           answered.assign(counts_as_reported=answered["answer"].astype(str).str.strip().str.lower()
                           .str.match(P.DISCRIM_REPORTED_RX))
           .groupby(["answer", "counts_as_reported"])["person_id"].nunique().rename("persons").reset_index(),
           counts=["persons"], note="One person can appear in several rows, once per item. 'Rarely' is not counted.")
    flag = (answered["answer"].astype(str).str.strip().str.lower().str.match(P.DISCRIM_REPORTED_RX)
            .groupby(answered["person_id"]).any().astype(int))
    OUT["disc"] = flag
    C.show("2", "Who answered the discrimination question",
           pd.DataFrame([{"answered": int(flag.size), "reported discrimination": int(flag.sum())}]),
           counts=["answered", "reported discrimination"],
           partitions=[("answered", "reported discrimination")], note=TIMING)
C.part("1 the label", p_label)


def p_control():
    flag = OUT.get("disc")
    if flag is None:
        return
    pm, labs = STATE.get("pm"), STATE.get("labs")
    f = pd.DataFrame(index=pd.Index(sorted(flag.index), name="person_id"))
    f["reported_discrimination"] = flag.reindex(f.index).fillna(0).astype(int)
    # A person with no blood pressure and no HbA1c has no measured control status. Until 2026-12-24 the comparison
    # `sbp >= 140` turned a missing value into False, so everyone unmeasured counted as controlled: nobody was
    # dropped at the next step (table 3 excluded 0 people) and the association was diluted towards 1 by however many
    # people that was. A missing measurement is now NaN, and NaN leaves the analysis.
    uncontrolled = pd.Series(np.nan, index=f.index, dtype=float)
    if pm is not None and len(pm):
        w = pm.set_index("person_id") if "person_id" in pm.columns else pm
        sbp = pd.to_numeric(w.reindex(f.index).get("sbp"), errors="coerce")
        dbp = pd.to_numeric(w.reindex(f.index).get("dbp"), errors="coerce")
        if sbp is not None and sbp.notna().any():
            have_bp = sbp.notna() & dbp.notna()
            uncontrolled = ((sbp >= P.HTN_BP[0]) | (dbp >= P.HTN_BP[1])).astype(float).where(have_bp)
    if labs is not None and len(labs):
        key = "set_key" if "set_key" in labs.columns else "lab"
        a1c = labs.loc[labs[key].astype(str) == "hba1c"].groupby("person_id")["v"].max()
        a1c = pd.to_numeric(a1c.reindex(f.index), errors="coerce")
        high_a1c = a1c.ge(8.0).astype(float).where(a1c.notna())
        uncontrolled = pd.concat([uncontrolled, high_a1c], axis=1).max(axis=1)
    f["uncontrolled"] = uncontrolled
    htn_or_dm = D._any_first(STATE["dx"], ["htn", "dm"]).reindex(f.index).notna()
    g = f.loc[htn_or_dm & f["uncontrolled"].notna()].copy()
    g["uncontrolled"] = g["uncontrolled"].astype(int)
    C.show("3", "People with hypertension or diabetes and a usable control measure",
           C.flow_mask([("answered the question", len(f)), ("has hypertension or diabetes", int(htn_or_dm.sum())),
                        ("and a blood pressure or HbA1c value", len(g)),
                        ("uncontrolled", int(g["uncontrolled"].sum()))]), counts=["n"],
           note=f"Uncontrolled means blood pressure at or above {P.HTN_BP[0]}/{P.HTN_BP[1]} or HbA1c at or above "
                "8.0 percent. " + TIMING)
    # Age and history at the enrolment measurement, or at the CDR cutoff for someone without one. Without an index
    # date covariates() returns no age, and the model was silently unadjusted for it.
    when = pd.Series(pd.Timestamp(P.CDR_CUTOFF), index=g.index)
    if pm is not None and len(pm):
        d0 = (pm.set_index("person_id") if "person_id" in pm.columns else pm)["pm_date"].reindex(g.index)
        when = d0.where(d0.notna(), when)
    cov = D.covariates(g.index, STATE["persons"], STATE["dx"], STATE.get("pm"), index=when)
    OUT["g"] = g.join(cov)
    t, ok = D.gate(OUT["g"].assign(event=g["uncontrolled"]), "uncontrolled hypertension or diabetes",
                   n_params=8, exposure="reported_discrimination")
    C.show("4", "Feasibility gate", t, counts=["population", "exposed", "events"])
    OUT["ok"] = ok
C.part("2 measured control", p_control)


def p_fit():
    g, ok = OUT.get("g"), OUT.get("ok")
    if g is None or not ok:
        print("V27: nothing fitted.")
        return
    g = g.assign(race_ethnicity=D.race_ethnicity_series(
        g.index, STATE["persons"], STATE.get("survey"),
        C.load_state("survey_roles", internal=False, required=False)))
    covs = [c for c in ("sex", "race_ethnicity", "hx_ckd", "hx_obesity") if c in g]
    res, _ = P.fit_poisson_pr(g, "uncontrolled", "reported_discrimination", covs=covs,
                              numeric=["age"] if "age" in g else [])
    C.show("5", "Uncontrolled hypertension or diabetes where discrimination was reported",
           pd.DataFrame([res]).drop(columns=["dropped_constant"], errors="ignore"), counts=["n", "events"],
           note="Prevalence ratio, because being uncontrolled is common and an odds ratio would overstate it. "
                + TIMING)
C.part("3 the association", p_fit)
C.end()
##### END V27 #####
