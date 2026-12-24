##### BEGIN P02 feasibility counts per candidate topic #####
# No BigQuery. Reads P01 state and prints, for every candidate topic, the numbers that decide whether it is worth
# coding: the analytic population, the exposed group, and the outcome events. Each row ends in a verdict from the
# gate in the kit (>= 21 exposed, >= 5 events per model parameter: M13), never from a guess.
import numpy as np
import pandas as pd

import aou_core as C
import pmcore as P

C.begin("P02", "feasibility counts per candidate topic")
ST = {n: C.load_state(n) for n in ("persons", "death", "enroll", "dx", "px", "drug", "labs", "visits")}
ST["pm"] = C.load_state("pm", required=False)
ST["survey"] = C.load_state("survey", required=False)
CUT = pd.Timestamp(P.CDR_CUTOFF)


def first(table, key, col="set_key"):
    """One first_date per person. The extraction groups by person and key, so a duplicate should be impossible;
    the groupby here is cheap insurance, because a duplicated index makes a later join raise rather than warn."""
    d = ST[table]
    if d is None or d.empty or col not in d.columns:
        return pd.Series(dtype="datetime64[ns]")
    s = d.loc[d[col].eq(key)].set_index("person_id")["first_date"]
    return s.groupby(level=0).min() if s.index.has_duplicates else s


def last(table, key, col="set_key"):
    d = ST[table]
    if d is None or d.empty or col not in d.columns:
        return pd.Series(dtype="datetime64[ns]")
    s = d.loc[d[col].eq(key)].set_index("person_id")["last_date"]
    return s.groupby(level=0).max() if s.index.has_duplicates else s


def n_people(s):
    return int(pd.Index(s.dropna().index).nunique()) if len(s) else 0


def incident_after(outcome_key, index_s, min_gap_days=0):
    """People whose first outcome code comes after their index date (plus a gap). Exposure is fixed by the index, so
    a code before it is prevalent disease, not an event (M14, M15)."""
    o = first("dx", outcome_key)
    j = pd.concat([index_s.rename("idx"), o.rename("out")], axis=1, join="inner")
    before = int((j["out"] <= j["idx"]).sum())
    after = int((j["out"] > j["idx"] + pd.Timedelta(days=min_gap_days)).sum())
    return after, before


ROWS = []

# Ruled out on 2026-12-24, before any CDR run: cannot be done, not worth doing, or already published. Their folders
# were removed from the repo; TOPICS.md keeps one line each saying why. The numbers below are still computed, because
# they come free in the same pandas pass, but they are not printed.
RULED_OUT = {4, 6, 7, 8, 12, 13, 14, 28, 30, 31, 32, 33, 35}


def row(num, name, population, exposed, events, note, params=10):
    """One candidate topic. The verdict uses the real numbers, with the kit's gate."""
    if num in RULED_OUT:
        return
    v = "feasible"
    if population < 100:
        v = "not_feasible:population<100"
    elif exposed is not None and exposed < 21:
        v = "not_feasible:exposed<21"
    elif events is not None and events < 5 * params:
        v = f"not_feasible:events<{5 * params}_for_{params}_parameters"
    elif events is not None and events < 100:
        v = "thin:events<100"
    ROWS.append({"topic": num, "question": name, "population": population, "exposed": exposed, "events": events,
                 "verdict": v, "note": note})


def p_shared():
    """The pieces several topics share: enrolment date, age, EHR engagement."""
    e = ST["enroll"].set_index("person_id")["primary_consent_date"]
    v = ST["visits"].set_index("person_id")
    eng = v.index[pd.to_numeric(v["n_visits"], errors="coerce").fillna(0) >= 1]
    row = pd.DataFrame([{
        "persons": ST["persons"]["person_id"].nunique(),
        "with_enrolment_date": n_people(e),
        "with_any_ehr_visit": int(pd.Index(eng).nunique()),
        "with_enrolment_measurements": 0 if ST["pm"] is None else ST["pm"]["person_id"].nunique(),
        "with_survey_answer": 0 if ST["survey"] is None else ST["survey"]["person_id"].nunique()}])
    # Enrolment dates and survey answers cover nearly everyone, so printing these beside the total would give away
    # the handful of people without one. Suppressing the column instead printed "<=20" on 2026-12-24, which reads
    # as "almost nobody has one" - the opposite of the truth. Rounding to the nearest hundred hides the difference
    # and keeps the figure honest.
    for c in row.columns:
        row[c] = C.coarse(row[c])
    C.show("1", "Shared denominators (counts to the nearest hundred)", row, counts=list(row.columns),
           note="Rounded so that the difference between the total and a near-total column cannot be read off. "
                "Every column here is a count of people in the hundreds of thousands.")
C.part("1 shared denominators", p_shared)


def p_pm_topics():
    """Topics 30, 29 and 27, which run on the enrolment measurements."""
    pm = ST["pm"]
    if pm is None or pm.empty:
        row(30, "Undiagnosed hypertension at enrolment", 0, None, None, "no enrolment measurements")
        row(29, "Normal-weight central obesity", 0, None, None, "no enrolment measurements")
        row(27, "Discrimination and uncontrolled hypertension or diabetes", 0, None, None, "no measurements")
        return
    idx = pm.set_index("person_id")
    htn_dx, htn_rx = first("dx", "htn"), first("drug", "antihypertensive")
    has_sbp = idx["sbp"].notna() & idx["dbp"].notna() if "sbp" in idx and "dbp" in idx else pd.Series(dtype=bool)
    pop30 = int(has_sbp.sum())
    high = ((idx.get("sbp", np.nan) >= P.HTN_BP[0]) | (idx.get("dbp", np.nan) >= P.HTN_BP[1])) & has_sbp
    ids = idx.index.to_series()
    dx_before = (ids.map(htn_dx) <= idx["pm_date"]).fillna(False) if len(htn_dx) else pd.Series(False, index=idx.index)
    rx_before = (ids.map(htn_rx) <= idx["pm_date"]).fillna(False) if len(htn_rx) else pd.Series(False, index=idx.index)
    silent = high & ~dx_before & ~rx_before
    row(30, "Undiagnosed hypertension at enrolment", pop30, int(high.sum()), int(silent.sum()),
        "outcome = measured high BP with no code and no antihypertensive before the measurement day")
    whr_ok = idx[["waist", "hip", "bmi"]].notna().all(axis=1) if {"waist", "hip", "bmi"} <= set(idx.columns) \
        else pd.Series(False, index=idx.index)
    sex = ST["persons"].set_index("person_id")["gender"].reindex(idx.index).astype(str)
    cut = sex.map(P.WHR_CUT).astype(float)
    whr = idx["waist"] / idx["hip"] if {"waist", "hip"} <= set(idx.columns) else pd.Series(np.nan, index=idx.index)
    nwco = whr_ok & idx["bmi"].between(*P.NORMAL_BMI, inclusive="left") & (whr >= cut)
    ev29, _ = incident_after("dm", idx["pm_date"]) if whr_ok.any() else (0, 0)
    row(29, "Normal-weight central obesity", int(whr_ok.sum()), int(nwco.sum()), int(ev29),
        "exposed = normal BMI with a high waist-to-hip ratio; events = first diabetes code after the measurement day")
    sv = ST["survey"]
    roles = C.load_state("survey_roles", internal=False, required=False)
    pop27 = disc = ev27 = 0
    if sv is not None and roles is not None and not roles.empty:
        codes = roles.loc[roles["role"].eq("discrim_hc"), "question_code"].astype(str)
        a = sv.loc[sv["question_code"].astype(str).isin(set(codes)) & ~sv["answer_code"].astype(str).isin(P.SKIP_CODES)]
        yes = a.loc[a["answer"].astype(str).str.strip().str.lower().str.match(P.DISCRIM_REPORTED_RX), "person_id"]
        ill = pd.Index(first("dx", "dm").index).union(pd.Index(htn_dx.index))
        pop = pd.Index(a["person_id"].unique()).intersection(pd.Index(idx.index)).intersection(ill)
        unc = pd.Index(idx.index[high.reindex(idx.index).fillna(False).astype(bool)])
        pop27, disc, ev27 = len(pop), len(pop.intersection(pd.Index(yes.unique()))), len(pop.intersection(unc))
    row(27, "Healthcare discrimination and uncontrolled hypertension or diabetes", int(pop27), int(disc), int(ev27),
        "population = answered a healthcare-discrimination item, measured, with a hypertension or diabetes code; "
        "exposed = reported it at least sometimes; events = high blood pressure at enrolment (HbA1c is added in V27)")
C.part("2 enrolment-measurement topics", p_pm_topics)


def p_ehr_topics():
    """The pure-EHR candidates, including the four ChatGPT ranked highest."""
    e = ST["enroll"].set_index("person_id")["primary_consent_date"]
    # 11 psoriasis / hidradenitis -> incident migraine or neuropathy
    pso, hs = first("dx", "psoriasis"), first("dx", "hs")
    derm = pd.concat([pso, hs]).groupby(level=0).min()
    bio = first("drug", "biologic_derm")
    mig_after, _ = incident_after("migraine", derm)
    neu_after, _ = incident_after("neuropathy", derm)
    row(11, "Psoriasis or hidradenitis and incident migraine or neuropathy", n_people(derm),
        int(pd.Index(bio.index).intersection(derm.index).nunique()), int(mig_after + neu_after),
        "people whose migraine code came before the skin diagnosis are prevalent and are not counted as events")
    # 10 zoster -> postherpetic neuralgia, antiviral timing
    z = first("dx", "zoster")
    av = first("drug", "zoster_antiviral")
    j = pd.concat([z.rename("z"), av.rename("av")], axis=1, join="inner")
    early = int(((j["av"] - j["z"]).dt.days.between(-1, 3)).sum()) if len(j) else 0
    phn_after, _ = incident_after("phn", z, min_gap_days=90)
    row(10, "Zoster, antiviral timing and postherpetic neuralgia", n_people(z), early, int(phn_after),
        "exposed = antiviral within 3 days of the zoster code; events = PHN code more than 90 days after")
    # 9 FIB-4 diagnostic gap (no genomics)
    labs = ST["labs"]
    fib = 0
    if labs is not None and not labs.empty:
        w = labs.pivot_table(index=["person_id", "d"], columns="lab", values="v", aggfunc="max")
        if {"ast", "alt", "platelet"} <= set(w.columns):
            w = w.dropna(subset=["ast", "alt", "platelet"])
            age = P.age_at(ST["persons"].set_index("person_id")["birth_datetime"]
                           .reindex(w.index.get_level_values(0)).values,
                           w.index.get_level_values(1).values)
            f4 = (age.values * w["ast"].values) / (w["platelet"].values * np.sqrt(w["alt"].values))
            w = w.assign(fib4=f4)
            per = w.groupby(level=0)["fib4"].max()
            liver = pd.Index(first("dx", "liver_dx").index).union(first("dx", "cirrhosis").index)
            fib = int(per.index[(per > P.FIB4_HIGH) & ~per.index.isin(liver)].nunique())
            row(9, "Silent advanced fibrosis by FIB-4 with no liver diagnosis", int(per.nunique()), fib, fib,
                "needs AST, ALT and platelets on the same day; genomics left out")
    if fib == 0:
        row(9, "Silent advanced fibrosis by FIB-4", 0, None, None, "AST, ALT or platelets missing")
    # 8 GLP-1 initiators with 12 months of follow-up
    g = first("drug", "glp1")
    gl = last("drug", "glp1")
    j = pd.concat([g.rename("first"), gl.rename("last")], axis=1, join="inner")
    yr = int(((j["last"] - j["first"]).dt.days >= 365).sum()) if len(j) else 0
    row(8, "GLP-1 initiation, 12-month gaps and metabolic change", n_people(g), yr, yr,
        "a refill-gap definition, because days supply is mostly missing in this CDR")
    # 7 statin users and switching
    s = first("drug", "statin")
    row(7, "Statin discontinuation or switching", n_people(s), n_people(s), None,
        "genotype left out; discontinuation needs a refill-gap definition")
    # 26 and 21 active-comparator new users
    for num, a, b, out, name in [(26, "sglt2", "dpp4", "hf", "SGLT2 vs DPP-4 and heart failure"),
                                 (21, "glp1", "sglt2", "dementia", "GLP-1 vs SGLT2 and dementia or stroke")]:
        fa, fb = first("drug", a), first("drug", b)
        new_users = pd.Index(fa.index).union(fb.index)
        idx_s = pd.concat([fa, fb]).groupby(level=0).min()
        ev = 0
        if out in set(ST["dx"]["set_key"]) if ST["dx"] is not None and not ST["dx"].empty else False:
            ev, _ = incident_after(out, idx_s)
        row(num, name, int(new_users.nunique()), n_people(fa), int(ev),
            "new users of either drug; immortal time and washout still to be handled in the protocol")
    # 25 IBD diagnostic delay
    ibd, gi = first("dx", "ibd"), first("dx", "gi_symptom")
    j = pd.concat([ibd.rename("ibd"), gi.rename("gi")], axis=1, join="inner")
    delay = int((j["gi"] < j["ibd"]).sum()) if len(j) else 0
    row(25, "IBD diagnostic delay", n_people(ibd), delay, delay,
        "exposed = a GI symptom code before the IBD code, which is the delay the study measures")
    # 1 cholecystectomy pathway
    gs, ch = first("dx", "gallstone"), first("px", "cholecystectomy")
    j = pd.concat([gs.rename("gs"), ch.rename("ch")], axis=1, join="inner")
    row(1, "Cholecystectomy pathway after gallstones", n_people(gs), len(j), len(j),
        "urgency is not in structured data: the visit type at the procedure is the only proxy")
    # 3 functional neurological disorder
    row(3, "Functional neurological disorder pathway", n_people(first("dx", "fnd")), None, None,
        "cohort size is the whole question here")
    # 5 multiple sclerosis
    msx = first("dx", "ms")
    cv_after, _ = incident_after("cvd", msx)
    row(5, "Multiple sclerosis and incident cardiovascular disease", n_people(msx), n_people(msx), int(cv_after),
        "the wearable and cognitive layers are a separate, much smaller analysis")
C.part("3 EHR topics", p_ehr_topics)


def p_table():
    t = pd.DataFrame(ROWS).sort_values("topic")
    C.show("12", "Candidate topics on real numbers (the gate is >= 21 exposed and >= 5 events per parameter)", t,
           counts=["population", "exposed", "events"],
           note="A 'feasible' verdict here is a floor, not a design: misclassification, immortal time and "
                "ascertainment still decide whether the question can be answered.")
    C.save_state(t, "feasibility")          # unmasked counts, so the INTERNAL name
C.part("4 the table", p_table)
C.end()
##### END P02 #####
