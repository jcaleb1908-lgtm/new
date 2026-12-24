##### BEGIN V30 undiagnosed hypertension at enrolment (TOPICS.md 30) #####
# Question: among adults whose blood pressure was measured at enrolment, how many had hypertension by measurement with
# no diagnosis code and no antihypertensive drug, and does that differ by race, Hispanic origin, income, education and
# insurance? Cross-sectional prevalence; modified Poisson prevalence ratios (the outcome is common, so no odds ratios).
import numpy as np
import pandas as pd

import aou_core as C
import pmcore as P

C.begin("V30", "undiagnosed hypertension at enrolment")
PER, PM = C.load_state("persons"), C.load_state("pm")
DX, DRUG, VIS = C.load_state("dx"), C.load_state("drug"), C.load_state("visits")
SV = C.load_state("survey", required=False)
ROLES = C.load_state("survey_roles", internal=False, required=False)
BP = (RUN_CONTROL.get("htn_sbp", P.HTN_BP[0]), RUN_CONTROL.get("htn_dbp", P.HTN_BP[1]))


def build():
    """Eligibility, exposure-free cohort, outcome and covariates, with a masked flow."""
    flow = []
    d = PM.copy()
    flow.append(("enrolment measurement with a value", d["person_id"].nunique()))
    d = d.loc[d[["sbp", "dbp"]].notna().all(axis=1)]
    flow.append(("blood pressure measured", d["person_id"].nunique()))
    per = PER.set_index("person_id")
    d["age"] = P.age_at(per["birth_datetime"].reindex(d["person_id"]).values, d["pm_date"].values, d.index)
    d = d.loc[d["age"].between(18, 100)]
    flow.append(("aged 18 or over at the measurement", d["person_id"].nunique()))
    v = VIS.set_index("person_id")
    d["n_visits"] = pd.Series(pd.to_numeric(v["n_visits"].reindex(d["person_id"]).values, errors="coerce"),
                              index=d.index).fillna(0)
    d = d.loc[d["n_visits"] >= 1]
    flow.append(("at least one EHR visit (so a diagnosis could have been recorded)", d["person_id"].nunique()))
    preg = DX.loc[DX["set_key"].eq("pregnancy")].set_index("person_id")["first_date"]
    near = d["person_id"].map(preg).set_axis(d.index)
    d = d.loc[~((near - d["pm_date"]).abs().dt.days < 365).fillna(False)]
    flow.append(("no pregnancy code within a year of the measurement", d["person_id"].nunique()))

    # Outcome: measured hypertension with no record of it. "No record" is not "does not have it" (M43).
    d["high_bp"] = (d["sbp"] >= BP[0]) | (d["dbp"] >= BP[1])
    dx1 = DX.loc[DX["set_key"].eq("htn")].set_index("person_id")["first_date"]
    rx1 = DRUG.loc[DRUG["set_key"].eq("antihypertensive")].set_index("person_id")["first_date"]
    d["dx_before"] = (d["person_id"].map(dx1) <= d["pm_date"]).fillna(False)
    d["rx_before"] = (d["person_id"].map(rx1) <= d["pm_date"]).fillna(False)
    d["known"] = d["dx_before"] | d["rx_before"]
    d["undiagnosed_htn"] = (d["high_bp"] & ~d["known"]).astype(int)

    # Covariates: age, sex, race and Hispanic origin separately, income, education, insurance, BMI, visit count.
    cw, multi = ({}, {})
    if SV is not None and ROLES is not None and not ROLES.empty:
        role_codes = {r: ROLES.loc[ROLES["role"].eq(r), "question_code"].astype(str).tolist() for r in ROLES["role"].unique()}
        cw, multi = P.crosswalk(SV, role_codes)
    re_ = P.race_ethnicity(PER, cw)
    d = d.merge(re_, on="person_id", how="left")
    for role in ("income", "education", "insurance"):
        d[role] = d["person_id"].map(cw.get(role, pd.Series(dtype=object))).fillna("Not reported").astype(str)
    d["sex"] = per["gender"].reindex(d["person_id"]).fillna("Not reported").astype(str).values
    d["bmi_cat"] = pd.cut(d.get("bmi", pd.Series(np.nan, index=d.index)), [0, 18.5, 25, 30, 35, 100],
                          labels=["under", "normal", "over", "obese1", "obese2+"], right=False)
    d["bmi_cat"] = d["bmi_cat"].astype(object).fillna("missing").astype(str)
    d["log_visits"] = np.log1p(d["n_visits"])
    d["pm_year"] = d["pm_date"].dt.year - 2019        # years since 2019, so the intercept stays interpretable
    return d, flow, multi


D, FLOW, MULTI = build()
COVS = ["age", "sex", "bmi_cat", "income", "education", "insurance", "log_visits", "pm_year"]
NUM = ["age", "log_visits", "pm_year"]


def p_flow():
    C.show("1", "How the cohort was built", C.flow_mask(FLOW), counts=["n"])
    C.show("2", "People with more than one answer to a survey question (the earliest was kept)",
           pd.DataFrame([{"role": k, "persons_with_several_answers": v} for k, v in MULTI.items()]),
           counts=["persons_with_several_answers"])
C.part("1 cohort flow", p_flow)


def p_table1():
    t = []
    for col in ["sex", "race", "hispanic", "income", "education", "insurance", "bmi_cat"]:
        g = D.groupby(col).agg(n=("person_id", "nunique"), measured_high_bp=("high_bp", "sum"),
                               already_known=("known", "sum"), undiagnosed=("undiagnosed_htn", "sum"))
        g = g.reset_index().rename(columns={col: "level"})
        g.insert(0, "variable", col)
        t.append(g)
    t = pd.concat(t, ignore_index=True)
    t["pct_undiagnosed"] = (100 * t["undiagnosed"] / t["n"]).round(1)
    C.show("3", "Measured hypertension and whether it was already known, by group", t,
           counts=["n", "measured_high_bp", "already_known", "undiagnosed"],
           pct={"pct_undiagnosed": "undiagnosed"}, deps={"pct_undiagnosed": ["n"]}, group_cols=["variable"],
           note=f"High blood pressure here is {BP[0]}/{BP[1]} mm Hg or above, as the mean of the readings taken on "
                "the measurement day. 'Already known' is a hypertension code or an antihypertensive drug on or "
                "before that day; no record is not proof that the person does not have it.")
C.part("2 description", p_table1)


def p_models():
    out = []
    for by in ["race", "hispanic", "income", "education", "insurance"]:
        if D[by].nunique() < 2:
            continue
        out.append(P.pr_table(D, "undiagnosed_htn", by, covs=[c for c in COVS if c != by], numeric=NUM,
                              label="undiagnosed hypertension"))
    if out:
        t = pd.concat(out, ignore_index=True)
        C.show("4", "Prevalence ratios for undiagnosed hypertension (modified Poisson, robust variance)", t,
               counts=["n", "events"], deps={"PR_crude": ["events"], "PR_adj": ["events"], "lo": ["events"],
                                             "hi": ["events"], "p": ["events"]},
               note="Adjusted for age, sex, BMI category, income, education, insurance, EHR visit count and "
                    "measurement year, minus the variable being tested. A status other than 'estimated' means the "
                    "model is not to be read as an estimate.")
C.part("3 prevalence ratios", p_models)


def p_sensitivity():
    """The 130/80 threshold, and a restriction to people with a visit in the year before the measurement."""
    d2 = D.copy()
    d2["high_bp"] = (d2["sbp"] >= P.HTN_BP_SENS[0]) | (d2["dbp"] >= P.HTN_BP_SENS[1])
    d2["undiagnosed_htn"] = (d2["high_bp"] & ~d2["known"]).astype(int)
    rows = [{"definition": f"{BP[0]}/{BP[1]} (primary)", "n": D["person_id"].nunique(),
             "undiagnosed": int(D["undiagnosed_htn"].sum())},
            {"definition": f"{P.HTN_BP_SENS[0]}/{P.HTN_BP_SENS[1]} (ACC/AHA 2017)", "n": d2["person_id"].nunique(),
             "undiagnosed": int(d2["undiagnosed_htn"].sum())}]
    eng = D.loc[D["n_visits"] >= 2]
    rows.append({"definition": "primary, people with 2 or more EHR visits", "n": eng["person_id"].nunique(),
                 "undiagnosed": int(eng["undiagnosed_htn"].sum())})
    C.show("5", "Sensitivity analyses", pd.DataFrame(rows), counts=["n", "undiagnosed"])
C.part("4 sensitivity", p_sensitivity)
C.end()
##### END V30 #####
