"""synthetic_cdr.py - an invented miniature CDR for test_synthetic.py. Every person here is made up.

The runner's own BigQuery SQL is executed against it (translated to DuckDB), so joins, windows and code lists are
tested, not only the Python after them. Imported by the test only; the runner never loads this file.
"""
import re

import numpy as np
import pandas as pd

import z10_config as K

CDR = "wb-silky-artichoke-2408.C2025Q4R6"
T0 = pd.Timestamp("2019-06-01")

ICD = {("ICD10CM", c): n for c, n in {
    "B02": "Zoster [herpes zoster]", "B02.0": "Zoster encephalitis", "B02.1": "Zoster meningitis",
    "B02.2": "Zoster with other nervous system involvement", "B02.21": "Postherpetic geniculate ganglionitis",
    "B02.22": "Postherpetic trigeminal neuralgia", "B02.23": "Postherpetic polyneuropathy", "B02.24": "Postherpetic myelitis",
    "B02.29": "Other postherpetic nervous system involvement", "B02.3": "Zoster ocular disease",
    "B02.30": "Zoster ocular disease, unspecified", "B02.31": "Zoster conjunctivitis", "B02.32": "Zoster iridocyclitis",
    "B02.33": "Zoster keratitis", "B02.34": "Zoster scleritis", "B02.39": "Other herpes zoster eye disease",
    "B02.7": "Disseminated zoster", "B02.8": "Zoster with other complications", "B02.9": "Zoster without complications",
    "B02.99": "Zoster, an invented code that is not on the list",
    "B00.1": "Herpesviral vesicular dermatitis", "B20": "Human immunodeficiency virus [HIV] disease",
    "Z94.0": "Kidney transplant status", "C90.00": "Multiple myeloma not having achieved remission",
    "D84.9": "Immunodeficiency, unspecified", "Z51.11": "Encounter for antineoplastic chemotherapy",
    "E11.9": "Type 2 diabetes mellitus without complications", "N18.6": "End stage renal disease"}.items()}
ICD.update({("ICD9CM", c): n for c, n in {
    "053": "Herpes zoster", "053.0": "Herpes zoster with meningitis", "053.1": "Herpes zoster with other nervous system complications",
    "053.10": "Herpes zoster with unspecified nervous system complication", "053.11": "Geniculate herpes zoster",
    "053.12": "Postherpetic trigeminal neuralgia", "053.13": "Postherpetic polyneuropathy", "053.14": "Herpes zoster myelitis",
    "053.19": "Herpes zoster with other nervous system complications", "053.2": "Herpes zoster with ophthalmic complications",
    "053.20": "Herpes zoster dermatitis of eyelid", "053.21": "Herpes zoster keratoconjunctivitis",
    "053.22": "Herpes zoster iridocyclitis", "053.29": "Herpes zoster with other ophthalmic complications",
    "053.7": "Herpes zoster with other specified complications", "053.71": "Otitis externa due to herpes zoster",
    "053.79": "Herpes zoster with other specified complications", "053.8": "Herpes zoster with unspecified complication",
    "053.9": "Herpes zoster without mention of complication", "054.9": "Herpes simplex without mention of complication",
    "250.00": "Diabetes mellitus without mention of complication"}.items()})
PRODUCTS = {                          # name -> ingredient
    "acyclovir 400 MG Oral Tablet": "acyclovir", "acyclovir 50 MG/ML Injectable Solution": "acyclovir",
    "acyclovir 0.05 MG/MG Topical Cream": "acyclovir", "acyclovir 50 MG Buccal Tablet": "acyclovir",
    "valacyclovir 1000 MG Oral Tablet": "valacyclovir", "famciclovir 500 MG Oral Tablet": "famciclovir",
    "prednisone 20 MG Oral Tablet": "prednisone", "methotrexate 2.5 MG Oral Tablet": "methotrexate",
    "metformin hydrochloride 500 MG Oral Tablet": None, "lisinopril 10 MG Oral Tablet": None}
NAMES = ["EHR prescription", "EHR", "EHR medication list", "EHR encounter diagnosis", "EHR problem list",
         "Oral", "Topical", "Ophthalmic", "Intravenous", "Office Visit", "Emergency Room Visit", "Telehealth", "Inpatient Visit",
         "White", "Black or African American", "Asian", "American Indian or Alaska Native", "More than one population",
         "None Indicated", "PMI: Skip", "Not Hispanic or Latino", "Hispanic or Latino", "Female", "Male", "No matching concept",
         "Insurance Type: Medicaid", "Insurance Type: Employer Or Union", "Insurance Type: Medicare",
         "Annual Income: less 10k", "Annual Income: 50k 75k", "Annual Income: 150k 200k",
         "Highest Grade: Twelve Or GED", "Highest Grade: College Graduate", "Health Insurance: Yes"]
QUESTIONS = ["Insurance_HealthInsurance", "Insurance_InsuranceType", "Income_AnnualIncome", "EducationLevel_HighestGrade",
             "StreetAddress_PIIZIP"]


class World:
    """Tables of the miniature CDR. add_* take plain lists; con() finds a concept by name or (vocabulary, code)."""

    def __init__(self):
        rows, self.ids = [], {}
        cid = 1000

        def new(key, vocab, code, name, cls, std):
            nonlocal cid
            cid += 1
            self.ids[key] = cid
            rows.append((cid, vocab, code, name, cls, std))
            return cid
        for (v, c), n in ICD.items():
            new((v, c), v, c, n, "code", None)
        anc = []
        for i in sorted(set(K.ANTIVIRAL) | set(K.IMMUNO_RX) | set(K.STEROID_RX)):
            x = new(("ing", i), "RxNorm", i, i, "Ingredient", "S")
            anc.append((x, x))
        for n, i in PRODUCTS.items():
            x = new(n, "RxNorm", n, n, "Clinical Drug", "S")
            if i:
                anc.append((self.ids[("ing", i)], x))
        for n in NAMES:
            new(n, "none", n, n, "none", None)
        for c in QUESTIONS:
            new(c, "PPI", c, c, "Question", None)
        consent = new("consent", "PPI", "ConsentPII", "Consent PII", "Module", "S")
        anc.append((consent, consent))
        self.t = {
            "concept": pd.DataFrame(rows, columns=["concept_id", "vocabulary_id", "concept_code", "concept_name", "concept_class_id",
                                                   "standard_concept"]),
            "concept_ancestor": pd.DataFrame(anc, columns=["ancestor_concept_id", "descendant_concept_id"])}
        self.src = [("person", "race_concept_id"), ("person", "ethnicity_concept_id"), ("person", "sex_at_birth_concept_id"),
                    ("condition_occurrence_ext", "src_id"), ("zip3_ses_map", "zip3"), ("zip3_ses_map", "deprivation_index")]
        self.rows = {k: [] for k in ("person", "cond", "drug", "visit", "obs", "death")}
        self.calls = []

    def person(self, pid, birth, race="White", eth="Not Hispanic or Latino", sex="Female"):
        i = self.ids
        self.rows["person"].append((pid, pd.Timestamp(birth), i[race], i[eth], i[sex], i[sex]))

    def cond(self, pid, d, code, typ="EHR encounter diagnosis", src="EHR site 101"):
        self.rows["cond"].append((pid, d, self.ids[code], self.ids[typ], src))

    def drug(self, pid, d, name, typ="EHR prescription", route="Oral"):
        self.rows["drug"].append((pid, d, self.ids[name], self.ids[typ], self.ids[route]))

    def visit(self, pid, d, name="Office Visit"):
        self.rows["visit"].append((pid, d, self.ids[name]))

    def answer(self, pid, d, question, value, text=None):
        self.rows["obs"].append((pid, d, self.ids[question], self.ids[question], self.ids.get(value, 0), text))

    def case(self, pid, zoster=(0,), av=(), visits=(-800, -400, -200, -30, 0, 60, 400), t0=T0, birth="1960-01-15", code=("ICD10CM", "B02.9"),
             race="White", **kw):
        """One hand-made person. zoster: days or (day, code); av: days or (day, product[, type[, route]])."""
        self.person(pid, birth, race=race, eth=kw.get("eth", "Not Hispanic or Latino"))
        for z in zoster:
            d, c = z if isinstance(z, tuple) else (z, code)
            self.cond(pid, t0 + pd.Timedelta(days=d), c, typ=kw.get("ctype", "EHR encounter diagnosis"), src=kw.get("src", "EHR site 101"))
        for a in av:
            a = a if isinstance(a, tuple) else (a, "valacyclovir 1000 MG Oral Tablet")
            self.drug(pid, t0 + pd.Timedelta(days=a[0]), *a[1:])
        for v in visits:
            self.visit(pid, t0 + pd.Timedelta(days=v))

    def freeze(self):
        g = lambda k, c: pd.DataFrame(self.rows[k], columns=c)                                  # noqa: E731
        t = self.t
        t["person"] = g("person", ["person_id", "birth_datetime", "race_concept_id", "ethnicity_concept_id", "sex_at_birth_concept_id",
                                   "gender_concept_id"])
        c = g("cond", ["person_id", "condition_start_date", "condition_source_concept_id", "condition_type_concept_id", "src_id"])
        c.insert(0, "condition_occurrence_id", range(1, len(c) + 1))
        t["condition_occurrence"], t["condition_occurrence_ext"] = c.drop(columns="src_id"), c[["condition_occurrence_id", "src_id"]]
        t["drug_exposure"] = g("drug", ["person_id", "drug_exposure_start_date", "drug_concept_id", "drug_type_concept_id", "route_concept_id"])
        t["visit_occurrence"] = g("visit", ["person_id", "visit_start_date", "visit_concept_id"])
        o = g("obs", ["person_id", "observation_date", "observation_concept_id", "observation_source_concept_id", "value_source_concept_id",
                      "value_as_string"])
        o["value_as_string"] = o["value_as_string"].astype("string")
        t["observation"] = o
        d = g("death", ["person_id", "death_date"])
        t["aou_death"] = d.assign(primary_death_record=True, death_date=pd.to_datetime(d["death_date"]))
        t["zip3_ses_map"] = pd.DataFrame({"zip3": ["100", "606"], "deprivation_index": [0.3, 0.5]})
        return self

    def query(self, sql, params, label):
        """Stand-in for BigQuery: the same text, translated by sqlglot, run by DuckDB."""
        import duckdb
        import sqlglot
        self.calls.append(label)
        for p in params:
            lit = lambda v: "'" + v.replace("'", "''") + "'" if isinstance(v, str) else str(v)   # noqa: E731
            s = "[" + ",".join(lit(v) for v in p.value) + "]" if p.array else ("r" + lit(p.value))
            sql = re.sub(rf"@{p.name}\b", lambda m: s, sql)
        sql = sql.replace(f"`{CDR}`.INFORMATION_SCHEMA.COLUMNS", "info_columns").replace(CDR + ".", "")
        con = duckdb.connect()
        for k, v in self.t.items():
            con.register(k, v)
        con.register("info_columns", pd.DataFrame(self.src, columns=["table_name", "column_name"]))
        for q in sqlglot.transpile(sql, read="bigquery", write="duckdb"):
            out = con.execute(q).df()
        con.close()
        return out


def population(seed=1, n=6500, b_black=-0.42, b_hisp=0.0, black_at_silent_site=False):
    """A cohort with a known answer. Returns (World, truth) where truth holds what is needed for the true marginal
    difference: each person's linear predictor without the group term, and the group coefficients."""
    r = np.random.default_rng(seed)
    w = World()
    day = lambda d, k: d + pd.Timedelta(days=int(k))                                            # noqa: E731
    g = r.choice(["White", "Black", "Hispanic", "Asian", "AIAN", "Multi", "Skip"], n, p=[.55, .19, .15, .035, .003, .042, .03])
    n_sites = 14
    site = r.integers(1, n_sites + 1, n)
    silent = r.random(n) < (np.where(g == "Black", .45, .05) if black_at_silent_site else .06)
    site = np.where(silent, 99, site)                      # site 99 sends diagnoses and visits but no drug records
    eff = r.normal(0, .25, n_sites + 1)
    age = np.clip(r.normal(58, 15, n), 19, 92)
    idx = pd.Timestamp("2009-01-01") + pd.to_timedelta(r.integers(0, 5700, n), unit="D")
    imm, hsv, dm = r.random(n) < .12, r.random(n) < .12, r.random(n) < .25
    eta0 = -.15 + .5 * imm + .012 * (age - 58) + .05 * (idx.year.values - 2016) + eff[np.where(site == 99, 0, site)]
    bg = np.select([g == "Black", g == "Hispanic"], [b_black, b_hisp], 0.0)
    y = r.random(n) < 1 / (1 + np.exp(-(eta0 + bg)))
    race = {"White": "White", "Black": "Black or African American", "Hispanic": "None Indicated", "Asian": "Asian",
            "AIAN": "American Indian or Alaska Native", "Multi": "More than one population", "Skip": "PMI: Skip"}
    pid = 7_000_000 + r.permutation(n)
    for i in range(n):
        p, d = int(pid[i]), idx[i]
        w.person(p, d - pd.Timedelta(days=int(age[i] * 365.25)), race[g[i]],
                 "Hispanic or Latino" if g[i] == "Hispanic" else ("PMI: Skip" if g[i] == "Skip" else "Not Hispanic or Latino"),
                 "Female" if r.random() < .6 else "Male")
        src = f"EHR site {100 + site[i]}"
        icd10 = d >= pd.Timestamp(K.ICD10_START)
        code = ("ICD10CM", "B02.9") if icd10 else ("ICD9CM", "053.9")
        u = r.random()
        if u < .06:
            code = ("ICD10CM", "B02.31") if icd10 else ("ICD9CM", "053.21")
        elif u < .08:
            code = ("ICD10CM", "B02.7") if icd10 else ("ICD9CM", "053.7")
        w.cond(p, d, code, src=src)
        if r.random() < .015:
            w.cond(p, day(d, -r.integers(100, 400)), ("ICD9CM", "053.19"), src=src)              # postherpetic code first
        if r.random() < .08:
            w.cond(p, day(d, r.integers(90, 365)), ("ICD10CM", "B02.29"), src=src)
        back = -r.integers(420, 2500)
        prior = np.unique(-r.integers(1, 366, 1 + r.poisson(5)))
        vis = [back, *prior, *([0] if r.random() < .93 else []), *r.integers(5, 700, 3)]
        for k in vis:
            w.visit(p, day(d, k), "Emergency Room Visit" if r.random() < .1 else "Office Visit")
        for hit, c in ((dm[i], "E11.9"), (hsv[i], "B00.1")):
            if hit:
                w.cond(p, day(d, -r.integers(100, 400)), ("ICD10CM", c), src=src)
        if site[i] == 99:
            continue
        if r.random() < .85:
            for k in prior[:3]:
                w.drug(p, day(d, k), "metformin hydrochloride 500 MG Oral Tablet")
        if imm[i]:
            w.drug(p, day(d, -r.integers(5, 170)), "methotrexate 2.5 MG Oral Tablet")
        if hsv[i]:
            w.drug(p, day(d, -r.integers(100, 400)), "acyclovir 400 MG Oral Tablet")             # the remote course
        if r.random() < .02:
            w.drug(p, day(d, -r.integers(3, 80)), "valacyclovir 1000 MG Oral Tablet")            # suppression
        if y[i]:
            w.drug(p, day(d, r.choice([-1, 0, 0, 0, 0, 0, 1, 2, 3])), "valacyclovir 1000 MG Oral Tablet")
        elif r.random() < .10:
            w.drug(p, day(d, r.integers(4, 40)), "famciclovir 500 MG Oral Tablet")
        elif r.random() < .05:
            w.drug(p, day(d, 0), "acyclovir 0.05 MG/MG Topical Cream", route="Topical")
        if r.random() < .8:
            q = pd.Timestamp("2018-06-01") + pd.Timedelta(days=int(r.integers(0, 1800)))
            w.rows["obs"].append((p, q, w.ids["consent"], 0, 0, None))
            w.answer(p, q, "Insurance_InsuranceType", r.choice(["Insurance Type: Medicaid", "Insurance Type: Employer Or Union", "Insurance Type: Medicare"]))
            w.answer(p, q, "Income_AnnualIncome", r.choice(["Annual Income: less 10k", "Annual Income: 50k 75k", "Annual Income: 150k 200k"]))
            w.answer(p, q, "EducationLevel_HighestGrade", r.choice(["Highest Grade: Twelve Or GED", "Highest Grade: College Graduate"]))
            w.answer(p, q, "StreetAddress_PIIZIP", None, r.choice(["100**", "606**"]))
    truth = pd.DataFrame({"eta0": eta0}, index=pid)
    return w.freeze(), {"lp": truth, "black": b_black, "hisp": b_hisp}


def true_rd(truth, people, b):
    e = truth["lp"].loc[people, "eta0"].values
    f = lambda v: (1 / (1 + np.exp(-v))).mean()                                                  # noqa: E731
    return f(e + b) - f(e)
