##### BEGIN RUN_Z10: topic 10, recorded antiviral treatment within 3 days of a first zoster code #####
# The one entry point. A notebook cell sets Z10_RUN and executes this file; README.md has the cell to paste.
# MODE "plan":    check the frozen code and the workspace, resolve the codes, price every query. Extracts nothing.
# MODE "run":     the one analysis: extract -> gates -> analyses. Exact tables are kept INTERNAL and frozen. A gate that
#                 fails ends the run before any comparison between groups is computed.
# MODE "release": no analysis and no query. Masks and checks all tables, text and figures together, then writes the files
#                 the investigator reviews before anything leaves.
import importlib
import json
import sys
import traceback
from datetime import datetime, timezone
from pathlib import Path

RC = dict(REPO=None, BUCKET=None, RUN_ROOT=None, CDR=None, MODE="plan", PROTOCOL_APPROVED="", RERUN_REASON="",
          MAX_GIB_PER_QUERY=150, MAX_TOTAL_GIB=300, REFRESH=False, EHR_SRC_RX=r"^EHR site",
          PRIOR_RELEASE_LEDGER=None)
RC.update(globals().get("Z10_RUN") or {})
if RC["MODE"] not in ("plan", "run", "release"):
    raise ValueError("MODE must be 'plan', 'run' or 'release'")
CODE = Path(RC["REPO"]) / "topics" / "10-zoster-phn" / "code"
for _p in (str(RC["REPO"]), str(CODE)):
    if _p in sys.path:
        sys.path.remove(_p)
    sys.path.insert(0, _p)

import numpy as np
import pandas as pd
import aou_core as C
import lock as L
import z10_config as K
import z10_core as Z

# A kernel that ran another topic, or an older pull, holds old copies of these modules.
_ov = {k: C.CFG.get(k) for k in ("q_override", "dry_override")}
if Path(C.__file__).resolve().parent != Path(RC["REPO"]).resolve():
    del sys.modules["aou_core"]
    import aou_core as C
C, K, L = importlib.reload(C), importlib.reload(K), importlib.reload(L)
Z = importlib.reload(Z)
C.CFG.update({k: v for k, v in _ov.items() if v is not None})
SHA = L.code_id()
PRIMARY_GROUPS = K.CONTRASTS + K.CONTRASTS_2


def pct(a, b):
    return round(100 * float(a) / float(b), 1) if b else np.nan


def pp(v):
    return round(100 * v, 1)


def row_of(r):
    """One estimate as table cells. Not estimated is said in words; the number columns stay empty."""
    if r["status"] != "estimated":
        return {"adjusted_pct_white": "", "adjusted_pct_group": "", "difference_points": "", "ci_low": "", "ci_high": "",
                "ratio": "", "ratio_low": "", "ratio_high": "", "p": "", "status": r["status"]}
    return {"adjusted_pct_white": pp(r["risk_ref"]), "adjusted_pct_group": pp(r["risk"]), "difference_points": pp(r["RD"]),
            "ci_low": pp(r["lo"]), "ci_high": pp(r["hi"]), "ratio": round(r["RR"], 3), "ratio_low": round(r["RR_lo"], 3),
            "ratio_high": round(r["RR_hi"], 3), "p": f"{r['p']:.2g}", "status": "estimated"}


# ------------------------------------------------------------------------------------------------- before the gates
def t_identity(R):
    import scipy
    import statsmodels
    rows = [("definitions", K.VERSION), ("code hash (protocol and all code)", SHA), ("CDR", C.CFG["cdr"].split(".")[-1]),
            ("run date (UTC)", datetime.now(timezone.utc).strftime("%d %b %Y")),
            ("software", f"python {sys.version.split()[0]}, pandas {pd.__version__}, numpy {np.__version__}, "
                         f"scipy {scipy.__version__}, statsmodels {statsmodels.__version__}"),
            ("sex taken from", R["sexcol"]), ("area deprivation table available", "yes" if R["zip"] else "no"),
            ("covariate drug ingredients not found", ", ".join(R["missing_ingredients"]) or "none"),
            ("ready-made self-reported race category in person", "present, not used" if R["self_reported_category"] else "absent"),
            ("reason for a second run", RC["RERUN_REASON"] or "none, this is the first")]
    Z.tab("1", "What ran", pd.DataFrame(rows, columns=["item", "value"]))


def t_codes(R, qc):
    c = R["zc"].copy()
    c["people"] = c["concept_id"].map(qc["code_people"]).fillna(0).astype(int)
    c = c.sort_values(["vocabulary_id", "concept_code"])
    Z.tab("2", "Zoster codes found in this CDR and how each is used",
          c[["vocabulary_id", "concept_code", "concept_name", "role", "compl", "people"]].rename(columns={"compl": "complication"}),
          counts=["people"], note="A person can hold several codes. 'unlisted' codes are not used and are capped by a gate.")
    Z.tab("3", "Covariate code families", R["fam"].drop(columns="ids").assign(name_ok="yes"))


def t_crosswalk(qc):
    a = qc["av_forms"].assign(use=qc["av_forms"]["av_form"].map({"systemic": "eligible systemic form",
                 "nonsystemic": "non-systemic: never counts", "unknown": "unknown formulation: never counts"}))
    Z.tab("4", "Antiviral records of people with a zoster code, by ingredient and form", a[["ingredient", "use", "products", "people"]],
          counts=["people"])
    rows = []
    for (n, k), v in qc["av_types"].items():
        rows.append(("antiviral record type", n, k, int(v)))
    for (n, k), v in qc["visit_names"].items():
        rows.append(("visit type", n, k, int(v)))
    for n, v in qc["src_patterns"].items():
        rows.append(("source of zoster rows (digits shown as #)", n, "", int(v)))
    # Race and ethnicity names are listed without counts: the smallest groups must not be singled out.
    for (r, e, g) in sorted({i for i in qc["race_names"].index}):
        rows.append(("race | ethnicity", f"{r} | {e}", g, None))
    t = pd.DataFrame(rows, columns=["what", "name_in_cdr", "used_as", "people"])
    t["people"] = t["people"].astype(object).where(t["people"].notna(), "")
    Z.tab("5", "Names met in the CDR and how each was read", t, counts=["people"], group_cols=["what"])


def t_flow(steps):
    Z.flow("6", "Cohort flow", steps)


def t_gates(t):
    Z.tab("7", "Gates, read before any comparison between groups", t)


# ------------------------------------------------------------------------------------------------- after the gates
def t_years(f):
    y = f.assign(period=pd.cut(f["index_date"].dt.year, [0, 2009, 2012, 2015, 2018, 2021, 2100],
                               labels=["to 2009", "2010-2012", "2013-2015", "2016-2018", "2019-2021", "2022 on"]).astype(str))
    g = y.groupby("period", sort=False)["treated"].agg(people="size", treated="sum").reindex(
        ["to 2009", "2010-2012", "2013-2015", "2016-2018", "2019-2021", "2022 on"]).fillna(0).astype(int).reset_index()
    g["untreated"] = g["people"] - g["treated"]
    g["treated_pct"] = [pct(a, b) for a, b in zip(g["treated"], g["people"])]
    Z.tab("8", "Index period and recorded treatment", g, counts=["people", "treated", "untreated"],
          partitions=[("people", "treated", "untreated")], group_cols=[], deps={"treated_pct": ["people", "treated", "untreated"]})


def t_timing(E, f):
    t, recovered, treated = Z.timing(E, f)
    t["pct"] = [pct(v, len(f)) for v in t["people"]]
    Z.tab("9", "When the systemic antiviral start nearest to the zoster window was recorded", t, counts=["people"], group_cols=[],
          deps={"pct": ["people"]},
          note="See the separate quality-control table for record types and the impact of the previous rule.")
    order, all_records = Z.order_share(E, f)
    qc = pd.DataFrame([{"metric": "counted antiviral records naming an order, prescription, dispensing or administration",
                        "numerator": order, "denominator": all_records},
                       {"metric": "treated participants missed by the earlier first-ever rule",
                        "numerator": recovered, "denominator": treated}])
    qc["complement"] = qc["denominator"] - qc["numerator"]
    qc["pct"] = [pct(a, b) for a, b in zip(qc["numerator"], qc["denominator"])]
    Z.tab("20", "Timing quality-control", qc, counts=["numerator", "denominator", "complement"],
          partitions=[("denominator", "numerator", "complement")],
          deps={"pct": ["numerator", "denominator", "complement"]},
          note="The first row counts dated records, not people; indirect disclosure review still applies.")


def t_table1(f):
    rows = []
    ages = pd.cut(f["age"], [17, 39, 49, 59, 69, 79, 200], labels=["18-39", "40-49", "50-59", "60-69", "70-79", "80+"]).astype(str)
    yn = lambda s: s.map({1: "Yes", 0: "No"})                                                    # noqa: E731
    items = [("Age, years", ages), ("Sex", f["sex"]), ("Immunosuppressed", yn(f["immuno"])),
             ("Systemic steroid, days -90 to -2", yn(f["steroid"])), ("Complication coded on the index date", f["compl"]),
             ("Diabetes", yn(f["dm"])), ("Chronic kidney disease", yn(f["ckd"])), ("Herpes simplex code before index", yn(f["hsv_prior"])),
             ("Days with a visit in the prior year", f["visits_cat"]), ("Care setting on the index date", f["setting"]),
             ("Any other drug record in the prior year", yn(f["any_drug_prior"])),
             ("Insurance at enrolment", f["insurance"]), ("Household income at enrolment", f["income"]), ("Education at enrolment", f["education"]),
             ("Area deprivation linked", yn(1 - f["dep_missing"])), ("Index on or after enrolment", yn(f["after_enrol"]))]
    gs = ["All"] + K.GROUPS
    for name, s in items:
        for lev in sorted(s.dropna().unique()):
            hit = s.eq(lev)
            rows.append({"characteristic": name, "level": lev, "All": int(hit.sum()),
                         **{g: int((hit & f["group"].eq(g)).sum()) for g in K.GROUPS}})
    t = pd.DataFrame([{"characteristic": "People", "level": "", "All": len(f), **{g: int(f["group"].eq(g).sum()) for g in K.GROUPS}}] + rows)
    for g in gs:
        n = t[g].iloc[0]
        t[f"pct {g}"] = [pct(v, n) for v in t[g]]
    Z.tab("10", "Characteristics by race and ethnicity", t, counts=gs, partitions=[tuple(gs)], group_cols=["characteristic"],
          deps={f"pct {g}": [g] for g in gs},
          note="Survey items were answered at enrolment, which can be after the index date. American Indian or Alaska Native, "
               "Native Hawaiian or other Pacific Islander, Middle Eastern or North African, and multiracial participants are "
               "reported together because separate numbers would be too small to publish safely, not because they are alike.")


def t_crude(E, f):
    t = f.groupby("group").agg(people=("treated", "size"), treated=("treated", "sum")).reindex(K.GROUPS).fillna(0).astype(int).reset_index()
    t["untreated"] = t["people"] - t["treated"]
    t["treated_pct"] = [pct(a, b) for a, b in zip(t["treated"], t["people"])]
    Z.tab("11", "Recorded treatment within the window by race and ethnicity, unadjusted", t, counts=["people", "treated", "untreated"],
          partitions=[("people", "treated", "untreated")], group_cols=[],
          deps={"treated_pct": ["people", "treated", "untreated"]})


def poisson_rr(fit):
    """The same primary model as a modified Poisson regression with site-clustered errors: a check on the model form."""
    import statsmodels.api as sm
    r = sm.GLM(fit["d"]["treated"].astype(float).values, fit["X"].values, family=sm.families.Poisson()).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(fit["d"]["site"])[0]})
    return dict(zip(fit["X"].columns, np.exp(r.params)))


def t_primary(f, KEEP):
    res, fitd = Z.analyse(f)
    KEEP["primary"], KEEP["fit"] = res, fitd
    holm = Z.adjust([res[g].get("p", np.nan) for g in K.CONTRASTS], "holm")
    pr = poisson_rr(fitd) if fitd and fitd["status"] == "estimated" else {}
    rows = []
    for g in PRIMARY_GROUPS:
        i = K.CONTRASTS.index(g) if g in K.CONTRASTS else None
        v = pr.get(f"group[{g}]") if res[g]["status"] == "estimated" else None
        rows.append({"role": "co-primary" if i is not None else "secondary", "contrast": f"{g} vs {K.WHITE}", **row_of(res[g]),
                     "p_holm": f"{holm[i]:.2g}" if i is not None and np.isfinite(holm[i]) else "",
                     "ratio_poisson_check": round(float(v), 3) if v else ""})
    Z.tab("12", "PRIMARY: adjusted difference in recorded treatment, percentage points", pd.DataFrame(rows),
          note="Standardised to the whole cohort; model 2. Errors allow correlation within sites. Holm covers the two "
               "co-primary contrasts. Recorded treatment near the first code: not time from rash onset, not use of the drug, not a "
               "causal effect of race. The ratio is also the relative record-keeping that alone would explain the difference.")


def t_ladder(f, KEEP):
    rows = []
    for m in K.MODELS:
        r = KEEP["primary"] if m == K.PRIMARY else Z.analyse(f, m)[0]
        rows += [{"model": m, "contrast": g, **row_of(r[g])} for g in PRIMARY_GROUPS]
    Z.tab("13", "The difference as covariates are added", pd.DataFrame(rows).drop(columns=["p"]),
          note="No tests are read from this table. A change from model 2 to 3, 4 or 5 is where the difference sits, not proof of a mechanism.")


def t_sens(E, f):
    rows = []
    for lab, why, change, filt in K.SENS:
        s = Z.build(E, **change)[0] if change else f
        s = s.query(filt) if filt else s
        drop = ["hsv_prior"] if filt and "hsv" in filt else []
        r = Z.analyse(s, drop=drop)[0]
        rows += [{"analysis": lab, "checks": why, "people": len(s), "contrast": g, **row_of(r[g])} for g in K.CONTRASTS]
    Z.tab("14", "Sensitivity analyses, all of those planned", pd.DataFrame(rows).drop(columns=["p"]), counts=["people"],
          deps={c: ["people"] for c in ("adjusted_pct_white", "adjusted_pct_group", "difference_points",
                                             "ci_low", "ci_high", "ratio", "ratio_low", "ratio_high")},
          note="Every planned analysis is listed, including those that could not be estimated. None is tested.")


def t_mods(f):
    rows, ps = [], []
    for col, lab in K.MODIFIERS:
        p, st = Z.interaction(f, col)
        ps.append(p)
        for v, w in ((1, "yes"), (0, "no")):
            s = f.loc[f[col].eq(v)]
            r = Z.analyse(s, drop=[col])[0]
            rows += [{"modifier": lab, "level": w, "people": len(s), "contrast": g, **row_of(r[g]), "_p": p, "_st": st} for g in K.CONTRASTS]
    bh = dict(zip([lab for _, lab in K.MODIFIERS], Z.adjust(ps, "bh")))
    t = pd.DataFrame(rows).drop(columns=["p"])
    t["p_interaction"] = [f"{p:.2g}" if np.isfinite(p) else st for p, st in zip(t["_p"], t["_st"])]
    t["p_interaction_bh"] = [f"{bh[m]:.2g}" if np.isfinite(bh[m]) else "" for m in t["modifier"]]
    Z.tab("15", "Does the difference vary by age or immunosuppression", t.drop(columns=["_p", "_st"]), counts=["people"],
          deps={c: ["people"] for c in ("adjusted_pct_white", "adjusted_pct_group", "difference_points",
                                             "ci_low", "ci_high", "ratio", "ratio_low", "ratio_high",
                                             "p_interaction", "p_interaction_bh")},
          note="p_interaction is one joint test of both co-primary groups on the odds scale.")


def t_negative(f):
    # The two covariates that are themselves read from drug records would predict this outcome perfectly, so they are left out.
    r = Z.analyse(f, y="any_drug_prior", drop=["immuno", "steroid"])[0]
    Z.tab("16", "Record-keeping check: any other drug record in the prior year",
          pd.DataFrame([{"contrast": g, **row_of(r[g])} for g in PRIMARY_GROUPS]).drop(columns=["p"]),
          note="Primary model without immunosuppression and steroids, which are read from drug records. If a group has fewer drug records of every kind, a gap in recorded antivirals can be record-keeping. Read with table 12.")


def t_diag(KEEP):
    k = KEEP["fit"]
    if not k or k["status"] != "estimated":
        raise RuntimeError("the primary model was not estimated; see table 12")
    d, X = k["d"], k["X"]
    mu = pd.Series(1 / (1 + np.exp(-X.values @ k["b"])), index=X.index)
    q = pd.qcut(mu.rank(method="first"), 10, labels=False) + 1
    y = d["treated"].groupby(q).agg(["size", "sum"])
    t = pd.DataFrame({"tenth_of_predicted_risk": range(1, 11), "people": y["size"].values, "treated": y["sum"].values,
                      "untreated": (y["size"] - y["sum"]).values,
                      "predicted_pct": [pp(mu[q.eq(i)].mean()) for i in range(1, 11)],
                      "observed_pct": [pp(d.loc[q.eq(i), "treated"].mean()) for i in range(1, 11)]})
    Z.tab("17", "Calibration of the primary model", t, counts=["people", "treated", "untreated"],
          partitions=[("people", "treated", "untreated")], group_cols=[],
          deps={"observed_pct": ["people", "treated", "untreated"]},
          note=f"Groups changed to fit: {'; '.join(k['groups_note']) or 'none'}. Columns dropped as repeats: {', '.join(k['dropped']) or 'none'}. "
               f"Sites (clusters): {'30 or more' if d['site'].nunique() >= 30 else 'under 30, so the larger of the two errors is used'}.")
    Z.tab("18", "Coefficients of the primary model, for checking only",
          pd.DataFrame({"term": X.columns, "log_odds": np.round(k["b"], 3)}),
          note="A covariate's coefficient is not an estimate of that covariate's effect.")


def t_phn(E, f):
    out = []
    for lab, o in zip(("whole window elapsed", "observable to day 365"), Z.phn_sets(E, f)):
        g = o.groupby("group")["phn"].agg(people="size", phn="sum").reindex(K.GROUPS).fillna(0).astype(int).reset_index()
        g = pd.concat([pd.DataFrame([{"group": "All", "people": len(o), "phn": int(o["phn"].sum())}]), g], ignore_index=True)
        # 'All' is the total of the other rows, so a hidden group must hide a second one: the groups are one partition.
        out.append(g.assign(denominator=lab, part=np.where(g["group"].eq("All"), "all", "groups")))
    t = pd.concat(out, ignore_index=True)
    t["no_phn"] = t["people"] - t["phn"]
    t["phn_pct"] = [pct(a, b) for a, b in zip(t["phn"], t["people"])]
    Z.tab("19", "Descriptive: postherpetic neuralgia coded 90 to 365 days after index",
          t[["denominator", "part", "group", "people", "phn", "no_phn", "phn_pct"]], counts=["people", "phn", "no_phn"],
          partitions=[("people", "phn", "no_phn")], group_cols=["denominator", "part"], deps={"phn_pct": ["people", "phn", "no_phn"]},
          note="Observable: alive at day 365, a visit within days 90 to 365, and a record that goes on to day 365. Recorded codes, not "
               "true incidence. Not split by treatment: sicker people are treated sooner, so that comparison would mislead.")


# ------------------------------------------------------------------------------------------------- the run
def main():
    bad = L.changed()
    if bad:
        print("STOP: these files differ from the frozen protocol: " + ", ".join(bad) + ". Pull the branch again."); return None
    cdr = (RC["CDR"] or "").strip().strip("`")
    root = Path(RC["RUN_ROOT"]) if RC["RUN_ROOT"] else None
    if root is None:
        m = C.bucket_mount(RC["BUCKET"]) if RC["BUCKET"] else None
        if m is None:
            print(f"STOP: bucket {RC['BUCKET']!r} is not mounted under ~/workspace. Nothing was queried."); return None
        root = m / "z10_runs"
    C.CFG.update(project="Z10", version=K.VERSION, cdr=cdr, run_root=str(root), run_dir=None, state_dir=str(root / "cache"),
                 footnote_extra=f"Topic 10; code {SHA}", hide_max=20)
    C.STATE.update(failed=[], tables=[], run=None, cell=Z.CELL)
    if cdr.split(".")[-1] != K.CDR_EXPECTED or cdr.count(".") != 1:
        print(f"STOP: CDR is {cdr!r}; this protocol is for {K.CDR_EXPECTED} (project.dataset). Nothing was queried."); return None
    done = root / "THE_RUN_INTERNAL.json"
    if RC["MODE"] == "release":
        src = done if done.exists() else root / "LAST_STOP_INTERNAL.json"           # a stopped run releases its gate table
        if not src.exists():
            print("STOP: there is no run to release. Use MODE 'run' first."); return None
        run = root / json.loads(src.read_text())["run"]
        # Path to a private Workbench-local JSON file. Do not print its path, contents, or a raw parse exception.
        try:
            if not RC["PRIOR_RELEASE_LEDGER"]:
                raise ValueError("ledger not selected")
            ledger = json.loads(Path(RC["PRIOR_RELEASE_LEDGER"]).read_text())
        except (OSError, ValueError, TypeError):
            print("STOP: a valid private earlier-release ledger is required; no release was written.")
            return None
        out = Z.release(run, SHA, prior_release_ledger=ledger)
        print(f"\nRELEASE CHECK: PASS. Read every file in this folder before you authorise anything to leave:\n{out.parent}")
        return {"outcome": "released for review", "run": run, "file": out}
    if RC["MODE"] == "run":
        if RC["PROTOCOL_APPROVED"] != K.VERSION:
            print(f"STOP: read PROTOCOL.md, then set PROTOCOL_APPROVED to \"{K.VERSION}\". Nothing was queried."); return None
        if done.exists() and not RC["RERUN_REASON"]:
            print("STOP: the analysis has already been run once. A second run needs RERUN_REASON, which stays in the internal "
                  "table 1 and belongs in the amendment log. To mask and check the existing run use MODE 'release'."); return None
    root.mkdir(parents=True, exist_ok=True)
    C.begin(Z.CELL, "recorded antiviral start within 3 days of a first zoster code", create=True)
    run, outcome = C.STATE["run"], "complete"
    if not C.bq_preflight():
        print("STOP: BigQuery is not ready; the message above says what to do."); return None
    try:
        R = Z.resolve()
        sizes = {k: Z.dry_gib(*v) for k, v in Z.queries(R).items()}
        tot = sum(sizes.values())
        print("\nCost check (dry run, free): " + ", ".join(f"{k} {v:.0f}" for k, v in sizes.items())
              + f" GiB; total {tot:.0f} GiB, about USD {tot / 1024 * 6.25:.2f} at USD 6.25 per TiB if nothing is cached.")
        if tot > RC["MAX_TOTAL_GIB"]:
            raise Z.Stop(f"the extraction would scan more than MAX_TOTAL_GIB={RC['MAX_TOTAL_GIB']}")
        if RC["MODE"] == "plan":
            print(f"\nPLAN: PASS. Frozen code {SHA}, codes resolved, extraction priced, nothing extracted.")
            return {"outcome": "plan only", "run": run, "gib": tot, "file": None}
        t_identity(R)
        E, qc = Z.prepare(Z.extract(R, RC["MAX_GIB_PER_QUERY"], RC["REFRESH"]), R, RC["EHR_SRC_RX"])
        t_codes(R, qc)
        t_crosswalk(qc)
        f, steps, sites = Z.build(E)
        t_flow(steps)
        g, ok = Z.gates(E, qc, f, sites)
        t_gates(g)
        if not ok:
            raise Z.Stop("gate failed: " + "; ".join(g.loc[g["pass"].eq("NO"), "gate"]))
        KEEP = {}
        for name, fn in [("8 index period", lambda: t_years(f)), ("9 timing", lambda: t_timing(E, f)),
                         ("10 characteristics", lambda: t_table1(f)), ("11 unadjusted", lambda: t_crude(E, f)),
                         ("12 primary", lambda: t_primary(f, KEEP)), ("13 ladder", lambda: t_ladder(f, KEEP)),
                         ("14 sensitivity", lambda: t_sens(E, f)), ("15 effect modification", lambda: t_mods(f)),
                         ("16 record-keeping check", lambda: t_negative(f)), ("17 diagnostics", lambda: t_diag(KEEP)),
                         ("19 postherpetic neuralgia", lambda: t_phn(E, f))]:
            C.part(name, fn)
        if C.STATE["failed"]:
            outcome = "INCOMPLETE, parts failed: " + "; ".join(C.STATE["failed"])
    except Z.Stop as exc:
        outcome = f"STOPPED: {exc}"
        print("No comparison between groups was computed.")
    except Exception as exc:                                       # a crash is not a gate; the outcome line says which it was
        outcome = f"ERROR before the analyses: {type(exc).__name__}"
        print(f"{str(exc)[:400]}\n" + "\n".join(f"  line {x.lineno} in {x.name}: {x.line}" for x in traceback.extract_tb(exc.__traceback__)[-5:]))
    if not list((run / Z.INTERNAL).glob("*_INTERNAL.json")):
        Z.tab("0", "Outcome", pd.DataFrame([{"outcome": outcome}]))
    if RC["MODE"] == "run":
        Z.freeze(run, outcome, SHA)
        # Only a run that produced estimates uses up the one run; a stop or a crash before them can be fixed and repeated.
        ran = outcome.startswith(("complete", "INCOMPLETE"))
        (done if ran else root / "LAST_STOP_INTERNAL.json").write_text(json.dumps({"run": run.name, "outcome": outcome, "code": SHA}))
    print(f"\nOUTCOME: {outcome}\nExact tables, INTERNAL, never to leave the Workbench: {run / Z.INTERNAL}")
    if RC["MODE"] == "run":
        print("Next: the same cell with MODE = \"release\".")
    return {"outcome": outcome, "run": run, "file": None}


Z10_RESULT = main()
##### END RUN_Z10 #####
