##### BEGIN V34 biospecimen representation cascade (TOPICS.md 34; topic files 22 and 23) #####
# Question (aim 1): does demographic representation deteriorate as you move from an EHR-defined disease cohort to the
# subset of it that has a usable stored specimen? Aim 2: for the people who do, how long before their first diagnosis
# was the specimen collected?
#
# Every number this cell produces is a masked count or a percentage of one, so nothing here needs a model to be useful,
# and the one model it does fit (the chance of having a usable specimen, by race and Hispanic origin) is a prevalence
# ratio, not an odds ratio. The cell finds the biospecimen table and its columns at run time, among everything loaded in
# the workspace (wbres), because the official release is a dataset of its own and not a table of the CDR.
import re

import numpy as np
import pandas as pd

import aou_core as C
import extract as X
import pmcore as P
import wbres as W

# Superseded 2026-12-25 by topics/34-biospecimen-equity/code/run34.py. This feasibility cell searches for a table by name,
# can fall back to the CDR's specimen table and, in one layout, counts a row as an available specimen. The offline suites still
# exercise it; in a workspace it refuses, also because a second set of near-identical counts could be subtracted.
if not C.CFG.get("q_override"):
    raise SystemExit("STOPPED, nothing was run: V34 is superseded. Use topics/34-biospecimen-equity/RUN-34.md.")
C.begin("V34", "biospecimen representation cascade")
# What this topic needs from the CDR, and nothing more. ensure() reuses whatever a previous run in
# this workspace already saved and queries only the gap, so the same cell works after P01 in the
# screening workspace (querying nothing) and alone in a workspace of its own.
NEEDS = X.needs(dx=["ms", "parkinson", "sle", "alzheimer", "pancreatic_ca"],
                 survey=True)
STATE = X.ensure(NEEDS, globals().get("RUN_CONTROL", {}), label="topic 34, biospecimen representation")
PER, DX, VIS = STATE["persons"], STATE["dx"], STATE["visits"]
SV, ROLES = STATE["survey"], STATE["survey_roles"]
BIO = C.load_state("biospecimen", required=False)        # written by part 1 on a first run

DISEASES = {"ms": "multiple sclerosis", "parkinson": "Parkinson's disease", "sle": "lupus",
            "alzheimer": "Alzheimer's disease", "pancreatic_ca": "pancreatic cancer"}
USABLE_RX = r"(plasma|serum)"                            # "usable" for a future assay, per topic file 22
PRE_DX_WINDOW = (365, 365 * 5)                           # aim 2: specimens 1 to 5 years before the first diagnosis


def p_discover():
    """Find the biospecimen table among everything loaded in this workspace, and read what each column means from its
    name. The standalone biospecimen release comes before the OMOP `specimen` table of the CDR."""
    global BIO
    found = [t for t in W.find(r"biospec|specimen|sample_avail|sample_inventory") if t.person]
    W.show_tables("1", "Loaded tables that could hold biospecimen metadata", found,
                  note="From the workspace's resource list, not from the CDR alone. If this is empty, run STAGE "
                       "\"resources\" again: a dataset added to the workspace since the last listing is not in it.")
    picked = None
    for t in found:
        typ = next((c for c in t["columns"] if re.search(r"(sample|specimen|material|matrix|biospecimen)_?(type|kind|name|"
                    r"category|description)|^type$", c, re.I) and not c.lower().endswith("concept_id")), None)
        avail = [c for c in t["columns"] if re.search(r"avail", c, re.I) and re.search(r"plasma|serum|dna|sample", c, re.I)]
        omop = not typ and not avail and t.col(r"^specimen_concept_id$")
        if typ or avail or omop:
            picked = (t, typ, avail, omop)
            break
    if picked is None:
        raise SystemExit("STOPPED (reported, not an error): no loaded table says who has which kind of specimen, so "
                         "topic 34 cannot run here. Read table 1 and the P00R tables.")
    t, typ, avail, omop = picked
    W.show_columns("2", t)
    dte = t.col(r"collect.*(date|time)", r"^(specimen|sample)_date(time)?$", r"(specimen|sample).*date", r"_date$")
    when = t.day(f"b.{dte}") if dte else "CAST(NULL AS DATE)"
    print(f"using {t.label}: person {t.person}, type {typ or omop or '(none)'}, date {dte or '(none)'}, "
          f"availability columns {avail or '(none)'}")
    mg = RUN_CONTROL.get("max_gib", 120)
    if typ or omop:
        # One row per specimen: a row is itself the evidence that the specimen exists. Collapsed to one row per
        # person, kind and day, because aliquots of one draw are not separate information.
        kind = f"LOWER(CAST(b.{typ} AS STRING))" if typ else "LOWER(k.concept_name)"
        join = "" if typ else f" LEFT JOIN `{{CDR}}.concept` k ON k.concept_id = b.{omop}"
        bio = P.qn(f"SELECT b.{t.person} AS person_id, {kind} AS sample_type, {when} AS collection_date, "
                   f"COUNT(*) AS n_rows FROM {t.fq} b{join} GROUP BY 1, 2, 3", [], "biospecimen metadata", max_gib=mg)
        bio["state"] = "available"
    else:
        # One row per participant with availability flags: unpivot to one row per sample kind.
        bio = P.qn(" UNION ALL ".join(
            f"SELECT b.{t.person} AS person_id, '{c}' AS sample_type, {when} AS collection_date, "
            f"CAST(b.{c} AS STRING) AS flag FROM {t.fq} b" for c in avail), [], "biospecimen availability", max_gib=mg)
        f = bio["flag"].astype(str).str.lower().str.strip()
        num = pd.to_numeric(f, errors="coerce")
        bio["state"] = np.where(f.isin({"yes", "y", "true"}) | num.gt(0), "available",
                                np.where(f.isin({"no", "n", "false"}) | num.eq(0), "explicit_negative",
                                         "indeterminate"))
        bio = bio.drop(columns="flag")
    bio["collection_date"] = C.to_date(bio["collection_date"])
    C.save_state(bio, "biospecimen")
    BIO = bio
    # Every participant in the inventory has a row for every kind, with a yes/no flag. Counting rows counts the
    # inventory, not the specimens: until 2026-12-24 this printed the same 431,365 for all five kinds.
    t4 = (bio.groupby("sample_type").agg(persons_with_a_record=("person_id", "nunique"),
                                         rows=("person_id", "size"))
          .join(bio.loc[bio["state"].eq("available")].groupby("sample_type")["person_id"].nunique()
                .rename("persons_documented_available")).fillna(0).astype(int).reset_index()
          .sort_values("persons_documented_available", ascending=False).head(40))
    C.show("4", "Specimens by kind", t4,
        counts=["persons_with_a_record", "rows", "persons_documented_available"],
        partitions=[("persons_with_a_record", "persons_documented_available")],
        note="'Usable' below means a kind whose name contains plasma or serum. Availability is not consent and is "
             "not a released specimen: whether metadata access and specimen access differ is not stated in the "
             "documentation that could be read.")
    if not bio["sample_type"].astype(str).str.contains(USABLE_RX, regex=True, na=False).any():
        raise SystemExit("STOPPED (reported): no specimen kind in table 4 is called plasma or serum, so 'usable' has no "
                         "definition yet. Every count below would be zero for that reason alone. Read the kinds in "
                         "table 4 and set USABLE_RX.")
C.part("1 find the biospecimen table", p_discover)


def _demographics():
    cw = {}
    if SV is not None and ROLES is not None and not ROLES.empty:
        role_codes = {r: ROLES.loc[ROLES["role"].eq(r), "question_code"].astype(str).tolist()
                      for r in ROLES["role"].unique()}
        cw, _ = P.crosswalk(SV, role_codes)
    d = P.race_ethnicity(PER, cw)
    per = PER.set_index("person_id")
    d["sex"] = per["gender"].reindex(d["person_id"]).fillna("Not reported").astype(str).values
    age_now = P.age_at(per["birth_datetime"].reindex(d["person_id"]).values, pd.Timestamp(P.CDR_CUTOFF), d.index)
    d["age_band"] = pd.cut(age_now, [0, 40, 50, 60, 70, 80, 120],
                           labels=["<40", "40-49", "50-59", "60-69", "70-79", "80+"], right=False).astype(str)
    d["insurance"] = d["person_id"].map(cw.get("insurance", pd.Series(dtype=object))).fillna("Not reported").astype(str)
    v = VIS.set_index("person_id")
    d["n_visits"] = pd.Series(pd.to_numeric(v["n_visits"].reindex(d["person_id"]).values, errors="coerce"),
                              index=d.index).fillna(0)
    d["age"] = age_now
    return d


DEMO = _demographics()


MIN_GROUP = 50


def _sets(key, phenotype="primary"):
    """The three nested stages. Stage A is the EHR phenotype: two qualifying codes at least 30 days apart (first and
    last are two such dates, so this needs no extra query). Stage B is having any record in the inventory at all, not
    having a specimen: a person missing from the inventory may still have specimens, because the inventory has
    upstream inclusion requirements of its own. Stage C is a documented available plasma or serum specimen."""
    g = DX.loc[DX["set_key"].eq(key)].set_index("person_id")
    if g.empty:
        return pd.Index([]), pd.Index([]), pd.Index([]), pd.Series(dtype="datetime64[ns]")
    gap = (g["last_date"] - g["first_date"]).dt.days.fillna(0)
    n = pd.to_numeric(g["n_records"], errors="coerce").fillna(1)
    if phenotype == "liberal":
        keep = g.index
    elif phenotype == "restrictive":
        keep = g.index[(gap >= 30) & (n >= 3)]
    else:
        keep = g.index[(gap >= 30) & (n >= 2)]
    first = g.loc[g.index.isin(keep), "first_date"]
    A = pd.Index(first.index.unique())
    if BIO is None or BIO.empty:
        return A, pd.Index([]), pd.Index([]), first
    B = A.intersection(pd.Index(BIO["person_id"].unique()))
    av = BIO.loc[BIO.get("state", pd.Series("available", index=BIO.index)).eq("available")
                 & BIO["sample_type"].astype(str).str.contains(USABLE_RX, regex=True, na=False), "person_id"]
    Cset = A.intersection(pd.Index(av.unique()))
    return A, B, Cset, first


def p_cascade():
    """Aim 1: composition at each step, and the representation ratio of the usable-specimen subset."""
    comp = []
    for key, label in DISEASES.items():
        A, B, Cs, _ = _sets(key)
        if len(A) < 50:
            continue
        for var in ("race", "hispanic", "sex", "age_band", "insurance"):
            base = DEMO.loc[DEMO["person_id"].isin(A)]
            top = DEMO.loc[DEMO["person_id"].isin(Cs)]
            if len(top) == 0:
                continue
            a = base.groupby(var)["person_id"].nunique()
            c = top.groupby(var)["person_id"].nunique()
            t = pd.DataFrame({"n_cohort": a, "n_usable_specimen": c.reindex(a.index).fillna(0).astype(int)})
            t["pct_cohort"] = (100 * t["n_cohort"] / t["n_cohort"].sum()).round(1)
            t["pct_usable"] = (100 * t["n_usable_specimen"] / max(t["n_usable_specimen"].sum(), 1)).round(1)
            t["representation_ratio"] = (t["pct_usable"] / t["pct_cohort"].replace(0, np.nan)).round(2)
            t = t.reset_index().rename(columns={var: "level"})
            t.insert(0, "variable", var)
            t.insert(0, "disease", label)
            comp.append(t)
    if comp:
        t = pd.concat(comp, ignore_index=True)
        C.show("6", "Does representation deteriorate from the cohort to its usable-specimen subset?", t,
               counts=["n_cohort", "n_usable_specimen"], partitions=[("n_cohort", "n_usable_specimen")],
               pct={"pct_cohort": "n_cohort", "pct_usable": "n_usable_specimen"},
               deps={"representation_ratio": ["n_cohort", "n_usable_specimen"]},
               group_cols=["disease", "variable"],
               note="A representation ratio below 1 means the group is a smaller share of the specimen subset than of "
                    "the disease cohort. Percentages are of the column, and a percentage is blanked whenever its "
                    "count is hidden.")
C.part("2 the cascade", p_cascade)


def p_states():
    """The four states the spec asks for, so that 'not eligible' is never read as 'has no specimen'."""
    if BIO is None or BIO.empty:
        return
    rows = []
    for key, label in DISEASES.items():
        A, B, Cs, _ = _sets(key)
        if len(A) == 0:
            continue
        # Each person is in exactly one state, the best one their specimens reach.
        st = BIO.loc[BIO["person_id"].isin(B.difference(Cs)) &
                     BIO["sample_type"].astype(str).str.contains(USABLE_RX, regex=True, na=False)]
        neg = pd.Index(st.loc[st["state"].eq("explicit_negative"), "person_id"].unique())
        ind = pd.Index(st.loc[st["state"].eq("indeterminate"), "person_id"].unique()).difference(neg)
        r = {"disease": label, "cohort": len(A), "documented_available": len(Cs),
             "record_but_no_plasma_or_serum": len(B) - len(Cs), "explicit_negative": len(neg),
             "indeterminate": len(ind), "other_kinds_only": len(B) - len(Cs) - len(neg) - len(ind),
             "no_inventory_record": len(A) - len(B)}
        # Table 6 gives the number with a usable specimen, so when one of the other two is 1 to 20 both are hidden:
        # hiding the usable count instead would leave the small one to be worked out from table 6.
        pair = ("record_but_no_plasma_or_serum", "no_inventory_record")
        if any(1 <= r[k] <= C.hide_max() for k in pair):
            for k in pair + ("explicit_negative", "indeterminate", "other_kinds_only"):
                r[k] = np.nan
        rows.append(r)
    C.show("7", "The cascade, and what is missing at each step", pd.DataFrame(rows),
           counts=["cohort", "documented_available", "record_but_no_plasma_or_serum", "explicit_negative",
                   "indeterminate", "other_kinds_only", "no_inventory_record"],
           partitions=[("record_but_no_plasma_or_serum", "explicit_negative", "indeterminate", "other_kinds_only")],
           note="Cohort = documented available + record but no plasma or serum + no inventory record. An empty cell is "
                "hidden because one of them is 1 to 20. The inventory has upstream inclusion requirements of its own "
                "(genomic data, physical measurements, EHR data, completed core surveys), so someone with no "
                "inventory record may still have specimens: this is documented eligibility, never confirmed absence.")


C.part("3 the four states", p_states)


def p_verdict():
    """The one thing the morning needs: does representation actually move, or is this an operations check?
    Both models that looked at this study named the same failure condition - if nearly everyone donated blood, the
    attrition is small and flat and there is no paper. These numbers settle it."""
    rows, tvs = [], []
    for key, label in DISEASES.items():
        A, B, Cs, _ = _sets(key)
        if len(A) < 50 or len(Cs) == 0:
            continue
        a = DEMO.loc[DEMO["person_id"].isin(A)].groupby("race")["person_id"].nunique()
        c = DEMO.loc[DEMO["person_id"].isin(Cs)].groupby("race")["person_id"].nunique()
        pa = 100 * a / a.sum()
        pc = 100 * c.reindex(a.index).fillna(0) / max(c.sum(), 1)
        tv = P.total_variation(a, c.reindex(a.index).fillna(0))
        tvs.append(tv)
        # Judge on groups big enough to show: a group of a few people gives an extreme ratio by chance, and the ratio
        # of a hidden count would give that count away.
        ok = a.ge(MIN_GROUP) & ~c.reindex(a.index).fillna(0).between(1, C.hide_max())
        ratio, shift = (pc / pa.replace(0, np.nan))[ok].dropna(), (pc - pa).abs()[ok]
        tab = pd.DataFrame({"eligible": c.reindex(a.index).fillna(0).astype(int),
                            "not_eligible": (a - c.reindex(a.index).fillna(0)).astype(int)})
        cs = P.chi_square(tab.values)
        rows.append({"disease": label, "stage_A": int(len(A)), "stage_C": int(len(Cs)),
                     "stage_C_as_pct_of_A": round(100 * len(Cs) / len(A), 1),
                     "largest_pp_shift": round(float(shift.max()), 1) if len(shift) else np.nan,
                     "lowest_representation_ratio": round(float(ratio.min()), 2) if len(ratio) else np.nan,
                     "total_variation": round(tv, 3), "chi2_p": cs["p"], "chi2_status": cs["status"]})
    if not rows:
        C.show("8", "Go or no-go", pd.DataFrame([{"verdict": "no disease cohort large enough to judge"}]), counts=[])
        return
    t = pd.DataFrame(rows)
    t["chi2_p_holm"] = P.adjust_p(t["chi2_p"].tolist(), "holm")
    worth = ((t["largest_pp_shift"] >= 5) | (t["lowest_representation_ratio"] < 0.80)).any()
    flat = bool((t["stage_C_as_pct_of_A"] >= 95).all())
    verdict = ("operations check only: nearly everyone in the cohort has a usable specimen" if flat else
               "worth writing: representation moves by at least 5 percentage points or a group falls below 0.80"
               if worth else
               "a null result: many people have no usable specimen, but those who do look like the cohort they came "
               "from. Tables 7 and 10 (who is missing, and specimens before diagnosis) are what is left to report")
    C.show("8", "Go or no-go for topic 34, from the counts", t,
           counts=["stage_A", "stage_C"], partitions=[("stage_A", "stage_C")],
           deps={"stage_C_as_pct_of_A": ["stage_A", "stage_C"], "largest_pp_shift": ["stage_C"],
                 "lowest_representation_ratio": ["stage_C"], "total_variation": ["stage_C"],
                 "chi2_p": ["stage_C"], "chi2_p_holm": ["stage_C"]},
           note=f"Mean total variation distance across diseases: {np.mean(tvs):.3f}. VERDICT: {verdict}. The "
                "threshold (5 percentage points, or a ratio below 0.80) is the spec's proposal, not a validated rule. "
                f"Only race groups with at least {MIN_GROUP} people "
                "in the cohort are judged. p-values are Holm-adjusted across the diseases, which makes no independence assumption because one "
                "person can be in two cohorts.")
    print("VERDICT:", verdict)


C.part("4 go or no-go", p_verdict)


def p_model():
    """The chance of having a usable specimen within each disease cohort, by race and Hispanic origin: a prevalence
    ratio, adjusted for age, sex and EHR visit count. The gate in pmcore stops a model that cannot be fitted."""
    out = []
    for key, label in DISEASES.items():
        A, _, Cs, _ = _sets(key)
        if len(A) < 100:
            continue
        d = DEMO.loc[DEMO["person_id"].isin(A)].copy()
        d["usable"] = d["person_id"].isin(Cs).astype(int)
        d["log_visits"] = np.log1p(d["n_visits"])
        for by in ("race", "hispanic"):
            if d[by].nunique() < 2:
                continue
            t = P.pr_table(d, "usable", by, covs=["age", "sex", "log_visits"], numeric=["age", "log_visits"],
                           label=label)
            out.append(t)
    if out:
        C.show("9", "Chance of having a usable specimen within the disease cohort (prevalence ratios)",
               pd.concat(out, ignore_index=True), counts=["n", "events"],
               deps={"PR_crude": ["events"], "PR_adj": ["events"], "lo": ["events"], "hi": ["events"], "p": ["events"]},
               note="Adjusted for age, sex and EHR visit count. This measures who has a specimen stored, not who "
                    "consented: consent itself is not in these data.")
C.part("5 who has a usable specimen", p_model)


def p_prediagnostic():
    """Aim 2: specimens collected 1 to 5 years before the first diagnosis, the window a biomarker study would use."""
    if BIO is None or BIO.empty or BIO["collection_date"].isna().all():
        C.show("10", "Pre-diagnostic specimen window", pd.DataFrame([{"status": "this inventory has no collection date"}]),
               counts=[])
        return
    rows, comp = [], []
    for key, label in DISEASES.items():
        A, _, Cs, first = _sets(key)
        if len(A) == 0:
            continue
        b = BIO.loc[BIO["person_id"].isin(A) &
                    BIO["state"].eq("available") &
                    BIO["sample_type"].astype(str).str.contains(USABLE_RX, regex=True, na=False)].copy()
        if b.empty:
            continue
        b["dx_date"] = b["person_id"].map(first)
        b["days_before"] = (b["dx_date"] - b["collection_date"]).dt.days
        win = b.loc[b["days_before"].between(*PRE_DX_WINDOW)]
        rows.append({"disease": label, "people_with_usable_specimen": int(b["person_id"].nunique()),
                     "people_with_specimen_before_diagnosis": int(b.loc[b["days_before"] > 0, "person_id"].nunique()),
                     "people_in_the_1_to_5_year_window": int(win["person_id"].nunique()),
                     "years_before_p25_p50_p75": C.pctl((win["days_before"] / 365.25).dropna())})
        if win["person_id"].nunique() >= 21:
            g = DEMO.loc[DEMO["person_id"].isin(win["person_id"].unique())].groupby("race")["person_id"].nunique()
            t = g.rename("n").reset_index().rename(columns={"race": "level"})
            t.insert(0, "disease", label)
            comp.append(t)
    C.show("10", "Specimens collected before the first diagnosis", pd.DataFrame(rows),
           counts=["people_with_usable_specimen", "people_with_specimen_before_diagnosis",
                   "people_in_the_1_to_5_year_window"],
           partitions=[("people_with_usable_specimen", "people_with_specimen_before_diagnosis"),
                       ("people_with_specimen_before_diagnosis", "people_in_the_1_to_5_year_window")],
           note=f"The window is {PRE_DX_WINDOW[0] // 365} to {PRE_DX_WINDOW[1] // 365} years before the first coded "
                "diagnosis. Percentiles are shown instead of the range, because a minimum or a maximum is one person.")
    if comp:
        C.show("11", "Who the pre-diagnostic specimens belong to", pd.concat(comp, ignore_index=True), counts=["n"],
               group_cols=["disease"])
C.part("6 pre-diagnostic window", p_prediagnostic)


def p_phenotype_sensitivity():
    """The spec's liberal (one code) and restrictive (three dates) definitions, so the finding is not an artefact of
    the phenotype rule."""
    rows = []
    for ph in ("liberal", "primary", "restrictive"):
        for key, label in DISEASES.items():
            A, B, Cs, _ = _sets(key, phenotype=ph)
            if len(A) == 0:
                continue
            rows.append({"phenotype": ph, "disease": label, "stage_A": int(len(A)), "stage_C": int(len(Cs))})
    if rows:
        t = pd.DataFrame(rows)
        # The three rules nest, so two rows of one disease subtract to a group of people. The primary rule is the one
        # every other table uses, so it is the other two that are hidden when that group is 1 to 20.
        for col in ("stage_A", "stage_C"):
            t[col] = t[col].astype(float)
            for _, g in t.groupby("disease"):
                v = g.set_index("phenotype")[col]
                for ph in ("liberal", "restrictive"):
                    if ph in v and "primary" in v and 1 <= abs(v[ph] - v["primary"]) <= C.hide_max():
                        t.loc[g.index[g["phenotype"].eq(ph)], col] = np.nan
        C.show("12", "Does the phenotype rule change the answer?", t, counts=["stage_A", "stage_C"],
               partitions=[("stage_A", "stage_C")], group_cols=["phenotype"],
               note="liberal = one code; primary = two codes at least 30 days apart; restrictive = three records. "
                    "No definition requires disease-specific drugs, imaging or specialist visits, because each of "
                    "those would exclude the underserved participants the study is about. An empty cell differs "
                    "from the primary rule by 1 to 20 people.")


C.part("7 phenotype sensitivity", p_phenotype_sensitivity)
C.end()
##### END V34 #####
