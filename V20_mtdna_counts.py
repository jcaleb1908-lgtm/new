##### BEGIN V20 counting cell: mitochondrial DNA and diabetic microvascular disease (TOPICS.md 20) #####
# This cell fits nothing. It answers, in this order, stopping before it spends anything if the answer is no:
#   1. is the v9 mitochondrial release on this workspace's mount, and what does its own readme say it is?
#   2. does it hold a per-person haplogroup table, or only a Hail table that needs a cluster?
#   3. do its sample IDs join to person_id, and how many of those people have diabetes and each complication?
#   4. how small an effect could each haplogroup show, WITHIN one ancestry?
#   5. can copy number and heteroplasmy be used, and how many carry m.3243A>G? (what a genotyping array cannot give)
#
# It never prints how many people of one haplogroup have a complication. That is the study's result, and it must not
# be seen before the protocol is written: table 7 uses the complication rate of the whole ancestry group instead.
from statistics import NormalDist

import numpy as np
import pandas as pd

import aou_core as C
import extract as X
import genocore as G
import mito as M
import pmcore as P
import wbres as W

C.begin("V20", "mitochondrial DNA and diabetic microvascular disease: counting cell")
RC = globals().get("RUN_CONTROL", {})
REL, OUT = {}, {}
MIN_CELL = 21               # fewer expected people with the outcome than this is not a comparison
MIN_CASES = 500             # people with diabetic nephropathy AND a haplogroup, below which the study is dropped
MIN_ANCESTRY = 0.90         # an ancestry file covering less of the release than this belongs to another release
MAX_OR = 1.30               # the best corrected detectable odds ratio must be at least this small. A design choice:
                            # the claims of 2 to 8 come from samples of a few hundred, and the biobank scans found
                            # no common-variant effect of that size
OUTCOMES = {"nephropathy": ("dm_renal",), "neuropathy": ("dm_neuro",), "retinopathy": ("dm_retina",),
            "esrd": ("esrd",)}
# Haplogroup, the ancestry group it was reported in, outcome, published odds ratio, source. Each is a replication this
# cohort could attempt. The odds ratios are as quoted in topics/20-mtdna-microvascular/VERDICT.md.
CLAIMS = [("U3", r"^U3(?!\d)", "eur", "nephropathy", 4.15, "Achilli 2011"),
          ("V", r"^V", "eur", "esrd", 5.84, "Achilli 2011 (renal failure)"),
          ("H3", r"^H3(?!\d)", "eur", "neuropathy", 8.5, "Achilli 2011 (approximate)"),
          ("H", r"^H(?!V)", "eur", "retinopathy", 2.0, "Achilli 2011; not reproduced by Bregman 2017"),
          ("U or K", r"^[UK]", "eur", "retinopathy", 0.5, "Estopinal 2014 (proliferative)"),
          ("J or T", r"^[JT]", "eur", "nephropathy", np.nan, "Diaz-Morales 2018 (lower eGFR, no odds ratio)"),
          ("N9a", r"^N9a", "eas", "nephropathy", 2.15, "Niu 2015")]


def p_release():
    """Find the release on the mount and print what it says about itself. Free: no query."""
    REL["dirs"] = M.find_dirs()
    d = REL["dirs"].get("mito")
    C.show("1", "Release folders found on this workspace's mount",
           pd.DataFrame([{"folder": k, "found": "yes" if k in REL["dirs"] else "NO",
                          "path": W.safe_name("/".join(REL["dirs"][k].parts[-6:])) if k in REL["dirs"] else ""}
                         for k in M.WANT]), counts=[],
           note="Read under ~/workspace. NO means not found on the mount, which is not the same as not in the release: "
                "run `wb resource mount` in the terminal and run this cell again before believing it.")
    if d is None:
        return
    files = REL["files"] = M.listing(d)
    t = pd.DataFrame(files, columns=["name", "kind", "size_mb"])
    t["name"] = t["name"].map(W.safe_name)
    t["size_mb"] = (pd.to_numeric(t["size_mb"]) / 1e6).round(2)
    t = t.groupby(["name", "kind"], as_index=False).agg(files=("name", "size"), size_mb=("size_mb", "sum"))
    C.show("2", "What the mitochondria folder holds", t, counts=[], max_rows=80)
    text = M.docs(d, files)
    if text:
        C.show("3", "The release's own readme", pd.DataFrame(text), counts=[], max_rows=200,
               note="Documentation, not data. Any bare number of seven digits or more is masked.")
    heads = REL["heads"] = M.headers(d, files)
    if heads:
        C.show("4", "Columns of each delimited file", pd.DataFrame([{
            "file": W.safe_name(rel), "columns_in_file": len(cols),
            "columns": ", ".join(W.safe_name(c) for c in cols[:40]) + (" ..." if len(cols) > 40 else "")}
            for rel, cols in heads]), counts=[], note="Header lines only.")
    REL["person"] = M.person_file(heads)
    REL["vcf"] = M.indexed_vcf(d, files)
    REL["hail"] = [n for n, kind, _ in files if kind.startswith("Hail")]
C.part("1 the release", p_release)


def p_people():
    """Haplogroup, ancestry and diabetes per person. The only paid step: skipped when there is no haplogroup table."""
    if not REL.get("person"):
        print("V20: no per-person haplogroup table, so nothing is queried and nothing is spent.")
        return
    rel, id_col, hap_col = REL["person"]
    cols = dict(REL["heads"])[rel]
    d, n_rows = M.read_people(REL["dirs"]["mito"], rel, id_col,
                              {"hap": hap_col, "cn": M.pick(cols, M.CN_RX), "tier": M.pick(cols, r"numt.*(tier|risk)"),
                               "high_het": M.pick(cols, r"contam_high_het")})
    d["major"] = d["hap"].map(M.major)
    REL["ids"] = d["person_id"]
    state = X.ensure(X.needs(dx=("dm", "dm_t1", "dm_renal", "dm_neuro", "dm_retina", "ckd", "esrd"), visits=False),
                     RC, label="topic 20, mtDNA and microvascular disease")
    known = d["person_id"].isin(set(state["persons"]["person_id"].astype("int64")))
    REL["joined"] = int(known.sum())
    C.show("5", "The haplogroup table, and whether it joins to the CDR", pd.DataFrame([{
        "file": W.safe_name(rel), "haplogroup_column": hap_col, "rows": n_rows,
        "in_this_CDRs_person_table": REL["joined"],
        "share_joined": round(REL["joined"] / max(len(d), 1), 3),
        "share_without_a_usable_haplogroup": round(float(d["major"].eq("unassigned").mean()), 3),
        "copy_number_p25_p50_p75": C.pctl(d["cn"]) if "cn" in d else "no such column"}]),
        counts=["rows", "in_this_CDRs_person_table"], partitions=[("rows", "in_this_CDRs_person_table")],
        note="Copy number is known to be bimodal by DNA extraction method (All of Us known issues, v9), so any use of "
             "it, or of low-level heteroplasmy, needs the release's extraction-method file as a covariate.")
    d = d.loc[known & d["major"].ne("unassigned")].copy()
    flow = [("in the release, in this CDR, with a haplogroup", len(d))]
    dx = state["dx"]
    dm = set(dx.loc[dx["set_key"].eq("dm") & dx["last_date"].gt(dx["first_date"]), "person_id"])
    cx = set(dx.loc[dx["set_key"].isin([k for y in ("nephropathy", "neuropathy", "retinopathy") for k in OUTCOMES[y]]),
                    "person_id"]) & dm
    d["dm"], d["cx"] = d["person_id"].isin(dm), d["person_id"].isin(cx)
    OUT["release"] = d.copy()                   # everyone, before ancestry and relatives: parts 4 and 5 use it

    anc = M.small_table(REL["dirs"].get("ancestry"), r"^ancestry_pred$|^ancestry$|predicted_ancestry", "ancestry")
    REL["has_ancestry"] = anc is not None
    if anc is not None:
        d = d.merge(anc, on="person_id", how="left")
        d["ancestry"] = d["ancestry"].fillna("").str.lower()
        REL["ancestry_share"] = float(d["ancestry"].ne("").mean())
        d = d.loc[d["ancestry"].ne("")]
        flow.append(("with a predicted genetic ancestry", len(d)))
    else:
        d["ancestry"] = "not read"
    kin = REL["dirs"].get("relatedness")
    flagged = None
    if kin is not None:
        f = [(r, c) for r, c in M.headers(kin, M.listing(kin, depth=2)) if "flag" in r.lower()]
        hit = next(((r, M.pick(c, M.ID_RX)) for r, c in f if M.pick(c, M.ID_RX)), None)
        flagged = M.read_people(kin, hit[0], hit[1], {})[0] if hit else None
    if flagged is not None:
        d = d.loc[~d["person_id"].isin(set(flagged["person_id"]))]
        flow.append(("after removing the release's flagged relatives", len(d)))
    else:
        print("NOTE: no flagged-relatives file was read, so relatives are still in these counts.")

    d = d.loc[d["dm"]].drop(columns=["dm", "cx"]).copy()
    flow.append(("with diabetes codes on two or more dates", len(d)))
    for name, keys in {**OUTCOMES, "any_kidney": ("dm_renal", "ckd", "esrd"), "type1_code": ("dm_t1",)}.items():
        d[name] = d["person_id"].isin(set(dx.loc[dx["set_key"].isin(keys), "person_id"])).astype(int)
    C.show("6", "From the release to the study population", C.flow_mask(flow), counts=["n", "excluded"])
    C.save_state(d, "v20_people")
    OUT["people"] = d
    t = d.groupby("ancestry").agg(diabetes=("person_id", "size"), **{f"with_{k}": (k, "sum") for k in
                                  ("nephropathy", "any_kidney", "neuropathy", "retinopathy", "esrd")}).reset_index()
    t7 = C.show("7", "Diabetes and its complications, by genetic ancestry", t.sort_values("diabetes", ascending=False),
           counts=[c for c in t.columns if c != "ancestry"], group_cols=[],
           partitions=[("diabetes", c) for c in t.columns if c.startswith("with_")] +
                      [("with_any_kidney", "with_nephropathy"), ("with_any_kidney", "with_esrd")],
           note="Nephropathy, neuropathy and retinopathy are the diabetes-specific codes (E08-E13 with .2, .4 and .3x; "
                "250.4, 250.6, 357.2, 362.0). any_kidney adds chronic kidney disease and ESRD codes of any cause. One "
                "code counts, at any time: a protocol would add eGFR and albuminuria, and date the complication.")
    # A detectable odds ratio is a function of the complication count, so it can be solved for it. Where table 7 hides
    # a count, tables 8 and 9 must not print the figure that gives it back.
    OUT["hidden"] = {(r["ancestry"], c[5:]) for _, r in t7.iterrows() for c in t7.columns
                     if c.startswith("with_") and "<=20" in (str(r[c]), str(r["diabetes"]))}
C.part("2 the people", p_people)


def _mde(n, case_share, exposed_share, z):
    v = G.mde_odds_ratio(n, case_share, exposed_share, alpha_z=z)
    return v if pd.notna(v) else np.nan


def p_power():
    """The smallest odds ratio each haplogroup could show within its ancestry group, corrected for every test here."""
    d = OUT.get("people")
    if d is None or d.empty:
        return
    main = ("nephropathy", "neuropathy", "retinopathy")
    rows = []
    for anc, g in d.groupby("ancestry"):
        n = len(g)
        for h, k in g["major"].value_counts().items():
            r = {"ancestry": anc, "haplogroup": h, "diabetes": int(k), "_n": n}
            for y in main:
                share = g[y].mean()
                ok = (anc, y) not in OUT["hidden"] and k * share >= MIN_CELL and (n - k) * share >= MIN_CELL
                r[f"_{y}"] = share if ok else np.nan
            rows.append(r)
    t = pd.DataFrame(rows)
    tests = int(t[[f"_{y}" for y in main]].notna().sum().sum())
    OUT["tests"] = tests
    if not tests:
        C.show("8", "Smallest detectable odds ratio", pd.DataFrame([{"status": "no haplogroup is large enough"}]),
               counts=[])
        return
    z = NormalDist().inv_cdf(1 - 0.05 / tests / 2)
    for y in main:
        t[f"smallest_OR_{y}"] = [round(_mde(r["_n"], r[f"_{y}"], r["diabetes"] / r["_n"], z), 2)
                                 if pd.notna(r[f"_{y}"]) else np.nan for _, r in t.iterrows()]
    ors = [f"smallest_OR_{y}" for y in main]
    # The abandon rule reads kidney and nerve only: they are the topic's question, retinopathy is the third outcome.
    OUT["best"] = float(t[ors[:2]].min().min())
    keep = t[ors].notna().any(axis=1)
    rest = t.loc[~keep].groupby("ancestry", as_index=False)["diabetes"].sum().assign(
        haplogroup="all others (too few to test)")
    s = pd.concat([t.loc[keep], rest], ignore_index=True).sort_values(["ancestry", "diabetes"], ascending=[True, False])
    C.show("8", f"Smallest odds ratio each haplogroup could show, corrected for {tests} tests",
           s[["ancestry", "haplogroup", "diabetes"] + ors], counts=["diabetes"], group_cols=["ancestry"],
           max_rows=120, deps={c: ["diabetes"] for c in ors},
           note="Haplogroup against everyone else in the same ancestry group, 80% power, two-sided 0.05 divided by the "
                "number of tests. Uses the ancestry group's overall complication rate, never the haplogroup's own. "
                "Ignores covariates, so the real figure is worse. An odds ratio below 1 reads as its inverse. Blank: "
                f"fewer than {MIN_CELL} expected with the outcome, or table 7 hides its count.")
    if not REL.get("has_ancestry"):
        print("WARNING: no ancestry file was read. Haplogroup follows ancestry, so table 8 is not usable as a design.")

    rows = []
    for name, rx, anc, y, pub, src in CLAIMS:
        g = d.loc[d["ancestry"].eq(anc)]
        k = int(g["hap"].astype(str).str.contains(rx, regex=True).sum()) if len(g) else 0
        share = g[y].mean() if len(g) else np.nan
        ok = k > 0 and (anc, y) not in OUT["hidden"] and k * share >= MIN_CELL
        m = _mde(len(g), share, k / len(g), 1.96) if ok else np.nan
        target = np.nan if pd.isna(pub) else max(pub, 1 / pub)
        rows.append({"haplogroup": name, "ancestry": anc, "outcome": y, "diabetes": k, "published_OR": pub,
                     "smallest_OR_here": round(m, 2) if pd.notna(m) else np.nan,
                     "could_test_it": "too few" if not ok else "no published OR" if pd.isna(target) else
                     "yes" if m <= target else "no", "source": src})
    C.show("9", "Published claims this cohort could try to replicate", pd.DataFrame(rows), counts=["diabetes"],
           deps={"smallest_OR_here": ["diabetes"]},
           note="One pre-specified test each at 0.05, uncorrected.")
C.part("3 what it could detect", p_power)


def p_3243():
    """m.3243A>G, the one mtDNA variant with an established diabetes effect: is it readable, and how many carry it?"""
    if REL.get("vcf") is None:
        C.show("10", "m.3243A>G", pd.DataFrame([{"status": "no indexed VCF in the folder" + (
            ", only Hail tables: this arm needs a cluster" if REL.get("hail") else "")}]), counts=[])
        return
    try:
        c = M.carriers(REL["vcf"], 3243, "G")
    except (ImportError, ValueError, RuntimeError) as exc:
        C.show("10", "m.3243A>G", pd.DataFrame([{"status": f"not readable: {type(exc).__name__}: "
                                                 f"{W.safe_name(str(exc)[:120])}"}]), counts=[])
        return
    d = OUT.get("release")
    if d is None:
        return
    c = c.loc[c["person_id"].isin(set(d["person_id"]))]
    dm, cx = set(d.loc[d["dm"], "person_id"]), set(d.loc[d["cx"], "person_id"])
    rows, last = [], None
    for cut in (0.0, 0.05, 0.10):
        p = set(c.loc[c["level"].ge(cut), "person_id"])
        now = {"carriers": len(p), "with_diabetes": len(p & dm), "with_a_complication": len(p & cx)}
        # Two nested cut-offs differ by a small cell even when both counts are large: such a row is not printed.
        if last and any(1 <= last[k] - now[k] <= C.hide_max() for k in now):
            continue
        rows.append({"heteroplasmy": "any level called" if not cut else f"{cut:.0%} or more", **now})
        last = now
    C.show("10", "m.3243A>G carriers", pd.DataFrame(rows), counts=["carriers", "with_diabetes", "with_a_complication"],
           partitions=[("carriers", "with_diabetes"), ("with_diabetes", "with_a_complication")],
           note="Everyone in the release with a haplogroup, relatives and every ancestry included, so not the "
                "population of table 6. Diabetes: codes on two or more dates. A cut-off whose row would reveal a small "
                "difference from the row above is left out. Blood level falls with age, so it understates the tissue.")
C.part("4 m.3243A>G", p_3243)


def p_quality():
    """Copy number and heteroplasmy: are they usable? Never against a complication, which would be a result."""
    d = OUT.get("release")
    if d is None:
        return
    rows = []
    for col, name in (("tier", "NUMT false-positive risk tier"), ("high_het", "contamination by high heteroplasmy")):
        if col in d and d[col].nunique() <= 12:         # more levels than this is a measurement, not a label
            g = d.assign(level=d[col].fillna("missing")).groupby("level")["dm"].agg(["size", "sum"])
            rows += [{"field": name, "level": W.safe_name(str(k)), "people": int(r["size"]),
                      "with_diabetes": int(r["sum"])} for k, r in g.iterrows()]
    if rows:
        C.show("13", "The release's own quality labels", pd.DataFrame(rows), counts=["people", "with_diabetes"],
               group_cols=["field"], partitions=[("people", "with_diabetes")],
               note="As labelled by the release. Everyone with a haplogroup, relatives included.")
    if "cn" not in d:
        return
    meth = M.small_table(REL["dirs"].get("qc"), r"extraction|method|chemistry", "method", file_rx=r"extraction")
    d = d.merge(meth, on="person_id", how="left") if meth is not None else d.assign(method=np.nan)
    d["method"] = d["method"].fillna("not in the file" if meth is not None else "no extraction-method file read")
    if d["method"].nunique() > 12:
        print("WARNING: the extraction-method column has more than 12 values, so it was not read as a label.")
        return
    t = pd.DataFrame([{"dna_extraction_method": W.safe_name(str(k)), "people": len(g),
                       "with_diabetes": int(g["dm"].sum()),
                       "copy_number_p25_p50_p75": C.pctl(g["cn"])} for k, g in d.groupby("method")])
    C.show("14", "mtDNA copy number by DNA extraction method", t, counts=["people", "with_diabetes"], group_cols=[],
           partitions=[("people", "with_diabetes")], deps={"copy_number_p25_p50_p75": ["people"]},
           note="If the medians differ by method, copy number has to be compared within one method. Blood copy number "
                "also follows the white-cell and platelet counts.")
C.part("5 quality", p_quality)


def p_decide():
    d = OUT.get("people")
    cases = np.nan if d is None else float(d["nephropathy"].sum())
    t = G.abandon([
        {"condition": "no mitochondria folder on the mount", "value": float("mito" in REL.get("dirs", {})),
         "abandon_if": lambda v: v == 0},
        {"condition": "no per-person haplogroup table in it", "value": float(bool(REL.get("person"))),
         "abandon_if": lambda v: v == 0},
        {"condition": "under 50 percent of its sample IDs join to person_id",
         "value": None if "ids" not in REL else round(100 * REL["joined"] / max(len(REL["ids"]), 1), 1),
         "abandon_if": lambda v: v < 50},
        {"condition": f"fewer than {MIN_CASES} people with coded diabetic nephropathy and a haplogroup",
         "value": None if pd.isna(cases) else cases, "abandon_if": lambda v: v < MIN_CASES},
        {"condition": f"best corrected detectable odds ratio (kidney or nerve) is above {MAX_OR}",
         "value": OUT.get("best"), "abandon_if": lambda v: v > MAX_OR}])
    if "mito" not in REL.get("dirs", {}):
        verdict = "INCONCLUSIVE: the folder was not on the mount. Mount the resources and run again"
    elif not REL.get("person"):
        verdict = ("NOT WITHOUT A CLUSTER: the folder holds no per-person haplogroup table. Tables 2 to 4 say what it "
                   "does hold")
    elif not REL.get("has_ancestry"):
        verdict = "INCONCLUSIVE: no ancestry file was read, and haplogroup without ancestry measures ancestry"
    elif REL.get("ancestry_share", 0) < MIN_ANCESTRY:
        verdict = (f"INCONCLUSIVE: the ancestry file covers only {REL['ancestry_share']:.0%} of the release, so it "
                   "belongs to another release")
    elif t["met"].eq("ABANDON").any() or not OUT.get("tests"):
        verdict = "ABANDON"
    else:
        verdict = "SIZE OK for the haplogroups in table 8. Not a go-ahead: VERDICT.md says the question is answered"
    C.show("11", "Abandon conditions for topic 20", t, counts=[],
           note="Data and size only. The size is there, but the haplogroup question was already answered in a larger "
                "cohort: read the topic's VERDICT.md before writing anything.")
    C.show("12", "Decision for topic 20", pd.DataFrame([{"verdict": verdict}]), counts=[])
    print("TOPIC 20:", verdict)
    C.STATE["v20_verdict"] = verdict
C.part("6 decision", p_decide)
C.end()
##### END V20 #####
