##### BEGIN V34 biospecimen representation cascade (TOPICS.md 34; topic files 22 and 23) #####
# Question (aim 1): does demographic representation deteriorate as you move from an EHR-defined disease cohort to the
# subset of it that has a usable stored specimen? Aim 2: for the people who do, how long before their first diagnosis
# was the specimen collected?
#
# Every number this cell produces is a masked count or a percentage of one, so nothing here needs a model to be useful,
# and the one model it does fit (the chance of having a usable specimen, by race and Hispanic origin) is a prevalence
# ratio, not an odds ratio. The cell discovers the biospecimen table and its columns at run time: no table name is
# assumed, because a name a model supplied is exactly the kind of detail that is invented.
import numpy as np
import pandas as pd

import aou_core as C
import extract as X
import pmcore as P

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
    """Find the biospecimen table and its shape, without assuming a name. The All of Us biospecimen table is its own
    dataset in the same project as the CDR (the v9 one is listed on the official Data Dictionaries page as
    C_V9_R3_aou_biospecimen), and two names are in circulation for the table inside it, so this lists the datasets,
    then the tables, then the columns, and decides from the columns. One cheap listing settles what no page confirmed:
    INFORMATION_SCHEMA scans no data."""
    global BIO
    project = (C.CFG.get("cdr") or ".").split(".")[0]
    if not project:
        raise SystemExit("STOPPED: CFG['cdr'] is not set, so the project holding the biospecimen dataset is unknown.")
    ds = P.qn(f"SELECT schema_name FROM `{project}`.INFORMATION_SCHEMA.SCHEMATA", [], "datasets")
    names = ds["schema_name"].astype(str) if "schema_name" in ds.columns else pd.Series(dtype=str)
    bio_ds = sorted(names[names.str.contains(r"biospec|specimen|sample", case=False, regex=True)])
    C.show("1", "Datasets in this project that could hold biospecimen metadata",
           pd.DataFrame({"dataset": bio_ds or ["(none found)"]}), counts=[],
           note=f"Searched {len(names)} datasets in {project}. No dataset or table name was assumed.")
    cur = (C.CFG.get("cdr") or "").split(".")[-1]
    search = bio_ds + ([cur] if cur else [])
    found = []
    for d in search:
        cols = P.qn(f"SELECT table_name, column_name, data_type FROM `{project}`.`{d}`.INFORMATION_SCHEMA.COLUMNS",
                    [], f"columns of {d}")
        if cols.empty:
            continue
        cols["dataset"] = d
        found.append(cols)
    if not found:
        C.save_state(pd.DataFrame(columns=["person_id", "sample_type", "collection_date"]), "biospecimen")
        raise SystemExit("STOPPED (reported, not an error): no readable biospecimen dataset in this project, so "
                         "topic 34 is not feasible here. This is the answer the morning run was for.")
    cols = pd.concat(found, ignore_index=True)
    cols["lcol"] = cols["column_name"].astype(str).str.lower()
    cand = cols.loc[cols["dataset"].isin(bio_ds) |
                    cols["table_name"].astype(str).str.contains(r"biospec|specimen|sample", case=False, regex=True)]
    C.show("2", "Tables found and how wide they are",
           cand.groupby(["dataset", "table_name"]).size().rename("columns").reset_index(), counts=[])
    picked = None
    for (d, tb), g in cand.groupby(["dataset", "table_name"]):
        c = g["lcol"].tolist()
        pid = next((x for x in c if x == "person_id" or x.endswith("person_id") or x == "research_id"), None)
        if not pid:
            continue
        avail = [x for x in c if "avail" in x and ("plasma" in x or "serum" in x or "sample" in x or "dna" in x)]
        typ = next((x for x in c if "sample_type" in x or "specimen_type" in x), None)
        # A collection date is named "collection_date" in the All of Us inventory tables and "specimen_date" in
        # the OMOP `specimen` table, which is where the probe found this CDR keeps it. Take either, in that
        # order, because the pre-diagnostic window aim is only possible with one of them.
        dte = (next((x for x in c if "collect" in x and ("date" in x or "time" in x)), None)
               or next((x for x in c if x in ("specimen_date", "specimen_datetime")), None)
               or next((x for x in c if x.endswith("_date") and "specimen" in x), None))
        C.show(f"3_{tb}", f"Columns of {d}.{tb}", g[["column_name", "data_type"]], counts=[])
        if picked is None and (avail or typ):
            picked = (d, tb, pid, typ, dte, avail)
    if picked is None:
        raise SystemExit("STOPPED (reported): a biospecimen table was found but no column says what the sample is, "
                         "so 'usable plasma or serum' cannot be defined. Read tables 2 and 3 and set it by hand.")
    d, tb, pid, typ, dte, avail = picked
    print(f"using `{project}.{d}.{tb}`: person {pid}, type {typ or '(none)'}, date {dte or '(none)'}, "
          f"availability columns {avail or '(none)'}")
    if typ:
        # One row per specimen: a row is itself the evidence that the specimen is available.
        sel = [f"{pid} AS person_id", f"LOWER(CAST({typ} AS STRING)) AS sample_type",
               (f"CAST({dte} AS DATE) AS collection_date" if dte else "CAST(NULL AS DATE) AS collection_date")]
        bio = P.qn(f"SELECT {', '.join(sel)} FROM `{project}.{d}.{tb}`", [], "biospecimen metadata",
                   max_gib=RUN_CONTROL.get("max_gib", 120))
        bio["state"] = "available"
    else:
        # One row per participant with availability flags: unpivot to one row per available sample kind.
        parts = []
        for col in avail:
            parts.append(f"SELECT {pid} AS person_id, '{col}' AS sample_type, "
                         + (f"CAST({dte} AS DATE)" if dte else "CAST(NULL AS DATE)")
                         + f" AS collection_date, CAST({col} AS STRING) AS flag FROM `{project}.{d}.{tb}`")
        bio = P.qn(" UNION ALL ".join(parts), [], "biospecimen availability",
                   max_gib=RUN_CONTROL.get("max_gib", 120))
        if "flag" in bio.columns:
            f = bio["flag"].astype(str).str.lower().str.strip()
            num = pd.to_numeric(f, errors="coerce")
            bio["state"] = np.where(f.isin({"yes", "y", "true", "1"}) | num.fillna(0).gt(0), "available",
                                    np.where(f.isin({"no", "n", "false", "0"}) | num.eq(0), "explicit_negative",
                                             "indeterminate"))
            bio = bio.drop(columns="flag")
    bio["collection_date"] = C.to_date(bio["collection_date"])
    C.save_state(bio, "biospecimen")
    BIO = bio
    C.show("4", "Specimens by kind", bio.groupby("sample_type").agg(
        persons=("person_id", "nunique"), rows=("person_id", "size")).reset_index()
        .sort_values("persons", ascending=False).head(40), counts=["persons", "rows"],
        note="'Usable' below means a kind whose name contains plasma or serum. Availability is not consent and is "
             "not a released specimen: whether metadata access and specimen access differ is not stated in the "
             "documentation that could be read.")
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
    rows = []
    for key, label in DISEASES.items():
        A, B, Cs, _ = _sets(key)
        if len(A) == 0:
            rows.append({"disease": label, "step": "EHR cohort", "n": 0})
            continue
        for step, ids in (("1 EHR cohort", A), ("2 with any specimen", B), ("3 with plasma or serum", Cs)):
            rows.append({"disease": label, "step": step, "n": int(len(ids))})
    C.show("5", "How many people survive each step, by disease", pd.DataFrame(rows), counts=["n"],
           group_cols=["disease"],
           note="Step 1 is an EHR-coded diagnosis, step 2 any stored specimen, step 3 a plasma or serum specimen. "
                "A step that loses 1 to 20 people is merged into the next shown step.")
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
               counts=["n_cohort", "n_usable_specimen"],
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
        st = BIO.loc[BIO["person_id"].isin(A)]
        state = st.get("state", pd.Series("available", index=st.index))
        usable = st["sample_type"].astype(str).str.contains(USABLE_RX, regex=True, na=False)
        rows.append({"disease": label, "cohort": int(len(A)),
                     "documented_available": int(len(Cs)),
                     "explicit_negative": int(st.loc[state.eq("explicit_negative") & usable, "person_id"].nunique()),
                     "indeterminate": int(st.loc[state.eq("indeterminate") & usable, "person_id"].nunique()),
                     "no_inventory_record": int(len(A) - len(B))})
    C.show("7", "The four states, so that a missing record is not read as a missing specimen", pd.DataFrame(rows),
           counts=["cohort", "documented_available", "explicit_negative", "indeterminate", "no_inventory_record"],
           note="The inventory has upstream inclusion requirements of its own (genomic data, physical measurements, "
                "EHR data, completed core surveys), so someone with no inventory record may still have specimens. "
                "The endpoint is documented eligibility, never confirmed absence.")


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
        ratio = (pc / pa.replace(0, np.nan)).dropna()
        tab = pd.DataFrame({"eligible": c.reindex(a.index).fillna(0).astype(int),
                            "not_eligible": (a - c.reindex(a.index).fillna(0)).astype(int)})
        cs = P.chi_square(tab.values)
        rows.append({"disease": label, "stage_A": int(len(A)), "stage_C": int(len(Cs)),
                     "stage_C_as_pct_of_A": round(100 * len(Cs) / len(A), 1),
                     "largest_pp_shift": round(float((pc - pa).abs().max()), 1),
                     "lowest_representation_ratio": round(float(ratio.min()), 2) if len(ratio) else np.nan,
                     "total_variation": round(tv, 3), "chi2_p": cs["p"], "chi2_status": cs["status"]})
    if not rows:
        C.show("8", "Go or no-go", pd.DataFrame([{"verdict": "no disease cohort large enough to judge"}]), counts=[])
        return
    t = pd.DataFrame(rows)
    t["chi2_p_holm"] = P.adjust_p(t["chi2_p"].tolist(), "holm")
    worth = ((t["largest_pp_shift"] >= 5) | (t["lowest_representation_ratio"] < 0.80)).any()
    flat = bool((t["stage_C_as_pct_of_A"] >= 95).all())
    verdict = ("worth writing: representation moves by at least 5 percentage points or a group falls below 0.80"
               if worth and not flat else
               "operations check only: nearly everyone in the cohort is eligible and the composition barely moves")
    C.show("8", "Go or no-go for topic 34, from the counts", t,
           counts=["stage_A", "stage_C"],
           deps={"stage_C_as_pct_of_A": ["stage_A", "stage_C"], "largest_pp_shift": ["stage_C"],
                 "lowest_representation_ratio": ["stage_C"], "total_variation": ["stage_C"],
                 "chi2_p": ["stage_C"], "chi2_p_holm": ["stage_C"]},
           note=f"Mean total variation distance across diseases: {np.mean(tvs):.3f}. VERDICT: {verdict}. The "
                "threshold (5 percentage points, or a ratio below 0.80) is the spec's proposal, not a validated rule. "
                "p-values are Holm-adjusted across the diseases, which makes no independence assumption because one "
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
        C.show("10", "Pre-diagnostic specimen window", pd.DataFrame([{"status": "no collection date in this CDR"}]),
               counts=[])
        return
    rows, comp = [], []
    for key, label in DISEASES.items():
        A, _, Cs, first = _sets(key)
        if len(A) == 0:
            continue
        b = BIO.loc[BIO["person_id"].isin(A) &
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
        C.show("12", "Does the phenotype rule change the answer?", t, counts=["stage_A", "stage_C"],
               group_cols=["phenotype"],
               note="liberal = one code; primary = two codes at least 30 days apart; restrictive = three records. "
                    "No definition requires disease-specific drugs, imaging or specialist visits, because each of "
                    "those would exclude the underserved participants the study is about.")


C.part("7 phenotype sensitivity", p_phenotype_sensitivity)
C.end()
##### END V34 #####
