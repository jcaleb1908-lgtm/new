##### BEGIN V20B counting cell: mtDNA copy number and new diabetic neuropathy or retinopathy (TOPICS.md 20) #####
# NOT APPROVED. Draft code, tested on synthetic people only. The runner refuses it (topicmap.ON_HOLD) until Jonathan
# approves this study separately. What it does not do yet is listed in topics/20-mtdna-microvascular/VERDICT.md.
#
# The haplogroup question was already answered elsewhere (topics/20-mtdna-microvascular/VERDICT.md). This cell counts
# what the replacement needs: people with diabetes whose blood was drawn BEFORE the complication, a readable DNA
# extraction method, and the blood counts that copy number has to be adjusted for.
#
# It fits nothing, and never sets copy number beside a complication: that is the study's result, and seeing it before
# the protocol is written would spoil the test.
from statistics import NormalDist

import numpy as np
import pandas as pd

import aou_core as C
import extract as X
import genocore as G
import mito as M
import pmcore as P
import wbres as W

C.begin("V20B", "mtDNA copy number and new diabetic microvascular disease: counting cell")
RC = globals().get("RUN_CONTROL", {})
REL, OUT = {}, {}
# Kidney disease is the known-answer check: ARIC, CRIC and UK Biobank already link it to low copy number.
OUTCOMES = {"neuropathy": "dm_neuro", "retinopathy": "dm_retina", "nephropathy": "dm_renal"}
MAIN = ("neuropathy", "retinopathy")
# Defined here and not in pmcore.LABS, where every topic's extraction would pay for the scan.
P.LABS.setdefault("wbc", dict(loinc=["6690-2", "26464-8", "804-5"], name_rx=r"leukocytes", lo=0.5, hi=100.0))
LAG = 180               # days: a code this soon after the blood draw was probably there already
CBC_BEFORE, CBC_AFTER = 365, 30     # days around the blood draw in which a blood count is usable
R2 = 0.30               # share of copy-number variance the covariates explain, an assumption: it widens the interval
# The rule, fixed before any count was seen.
MIN_EVENTS = 500        # new neuropathy codes, among people with usable blood counts
MAX_HR = 1.10           # detectable hazard ratio per SD. UK Biobank reported about 8 percent per SD for kidney disease


def _read_cols(folder, wanted):
    """The first qc table with an ID and the FIRST wanted column: person_id plus whichever of `wanted` it has."""
    for rel, cols in M.headers(folder, M.listing(folder, depth=2)) if folder is not None else []:
        i = M.pick(cols, M.ID_RX)
        hit = {k: M.pick(cols, rx) for k, rx in wanted.items()}
        if i and hit[next(iter(wanted))]:
            return M.read_people(folder, rel, i, hit)[0]
    return None


def p_release():
    dirs = REL["dirs"] = M.find_dirs()
    if "mito" not in dirs:
        print("STOPPED (reported, not an error): the mitochondria folder is not on the mount. Run `wb resource mount`.")
        return
    qc = dirs.get("qc")
    heads = M.headers(qc, M.listing(qc, depth=2)) if qc is not None else []
    if heads:
        C.show("1", "Columns of each quality-control file", pd.DataFrame([{
            "file": W.safe_name(r), "columns": ", ".join(W.safe_name(c) for c in cols[:40])} for r, cols in heads]),
            counts=[], note="Header lines only.")
    meta = M.headers(dirs["mito"], M.listing(dirs["mito"]))
    f = M.person_file(meta)
    cn = M.pick(dict(meta)[f[0]], M.CN_RX) if f else None
    if not cn:
        print("STOPPED (reported, not an error): no per-person copy-number column in the release.")
        return
    d, _ = M.read_people(dirs["mito"], f[0], f[1], {"cn": cn})
    d["cn"] = pd.to_numeric(d["cn"], errors="coerce")
    d = d.dropna(subset=["cn"])
    meth, seen = M.extraction_method(qc)
    if seen:
        C.show("2", "The extraction-method file, column by column", pd.DataFrame(seen).assign(
            file=lambda t: t["file"].map(W.safe_name), column=lambda t: t["column"].map(W.safe_name)), counts=[],
            note="Distinct values per column, not people.")
    REL["method_read"] = meth is not None
    d = d.merge(meth, on="person_id", how="left") if meth is not None else d.assign(method=np.nan)
    d["method"] = d["method"].fillna("not recorded")
    s = _read_cols(qc, {"blood": r"collect.*date|date.*collect", "source": r"sample_?source"})
    own = s is not None and C.to_date(s["blood"]).notna().mean() > 0.5         # a column that is mostly empty is no use
    REL["date_from"] = "the release's own sample collection date" if own else "the first specimen date"
    if not own:
        t = P.qn("SELECT person_id, MIN(specimen_date) AS blood FROM `{CDR}.specimen` GROUP BY person_id", [],
                 "first specimen date", max_gib=RC.get("max_gib", 120))
        s = t if s is None or "source" not in s else t.merge(s[["person_id", "source"]], on="person_id", how="left")
    s["blood"] = C.to_date(s["blood"])
    d = d.merge(s, on="person_id", how="left")
    kin = dirs.get("relatedness")
    for r, c in M.headers(kin, M.listing(kin, depth=2)) if kin is not None else []:
        if "flag" in r.lower() and M.pick(c, M.ID_RX):
            rel = M.read_people(kin, r, M.pick(c, M.ID_RX), {})[0]
            d["relative"] = d["person_id"].isin(set(rel["person_id"]))
    REL["d"] = d
C.part("1 the release", p_release)


def p_people():
    d = REL.get("d")
    if d is None:
        return
    st = X.ensure(X.needs(dx=("dm", "dm_t1", "dm_renal", "dm_neuro", "dm_retina"), labs=("platelet", "wbc")), RC,
                  label="topic 20, copy number and new complications")
    flow = [("has a copy number", len(d))]
    d = d.loc[d["blood"].notna()].copy()
    flow.append((f"has {REL['date_from']}", len(d)))
    if "source" in d:
        t = d.assign(source=d["source"].fillna("not recorded")).groupby("source").size().rename("people").reset_index()
        if len(t) <= 12:
            t["source"] = t["source"].map(W.safe_name)
            C.show("3", "What the DNA came from", t, counts=["people"], group_cols=[])
        if d["source"].astype(str).str.contains("blood", case=False).any():
            d = d.loc[d["source"].astype(str).str.contains("blood", case=False)]
            flow.append(("sequenced from blood", len(d)))
    if "relative" in d:
        d = d.loc[~d["relative"]]
        flow.append(("not a flagged relative", len(d)))
    REL["everyone"] = d.copy()
    dx = st["dx"]
    first = dx.pivot_table(index="person_id", columns="set_key", values="first_date", aggfunc="min")
    first = first.apply(pd.to_datetime).reindex(columns=["dm", *OUTCOMES.values()])
    twice = set(dx.loc[dx["set_key"].eq("dm") & dx["last_date"].gt(dx["first_date"]), "person_id"])
    d = d.merge(first.reset_index(), on="person_id", how="left")
    d["blood"] = pd.to_datetime(d["blood"])
    d = d.loc[d["person_id"].isin(twice) & d["dm"].le(d["blood"])]
    flow.append(("diabetes coded before the blood draw, on two or more dates in all", len(d)))
    v = st["visits"][["person_id", "last_visit"]]
    d = d.merge(v, on="person_id", how="left")
    d = d.loc[pd.to_datetime(d["last_visit"]).gt(d["blood"] + pd.Timedelta(days=LAG))].copy()
    flow.append((f"still seen more than {LAG} days after it", len(d)))
    labs = st["labs"].merge(d[["person_id", "blood"]], on="person_id")
    gap = (pd.to_datetime(labs["d"]) - labs["blood"]).dt.days
    near = labs.loc[gap.between(-CBC_BEFORE, CBC_AFTER)]
    has = [set(near.loc[near["lab"].eq(k), "person_id"]) for k in ("platelet", "wbc")]
    d["cbc"] = d["person_id"].isin(has[0] & has[1])
    flow.append(("with a platelet and a white-cell count near it", int(d["cbc"].sum())))
    C.show("4", "From the release to the study population", C.flow_mask(flow), counts=["n", "excluded"],
           note=f"Near: from {CBC_BEFORE} days before the draw to {CBC_AFTER} after.")
    d["years"] = (pd.to_datetime(d["last_visit"]) - d["blood"]).dt.days / 365.25
    rows = []
    for y, k in OUTCOMES.items():
        r = d.loc[~d[k].le(d["blood"] + pd.Timedelta(days=LAG))]     # no code by the draw, nor within the lag
        e = r[k].notna()
        rows.append({"outcome": y, "at_risk": len(r), "events": int(e.sum()),
                     "at_risk_blood_counts": int(r["cbc"].sum()), "events_blood_counts": int((e & r["cbc"]).sum()),
                     "follow_up_years_p25_p50_p75": C.pctl(r["years"])})
    OUT["ev"] = pd.DataFrame(rows).set_index("outcome")
    OUT["d"] = d
    C.save_state(d.drop(columns=["cn"]), "v20b_people")
C.part("2 the people", p_people)


def p_method():
    """Is copy number comparable between people? By extraction method, never by complication."""
    d = REL.get("everyone")
    if d is None:
        return
    dm = set(OUT["d"]["person_id"]) if "d" in OUT else set()
    t = pd.DataFrame([{"dna_extraction_method": W.safe_name(str(k)), "people": len(g),
                       "in_study_population": int(g["person_id"].isin(dm).sum()),
                       "copy_number_p25_p50_p75": C.pctl(g["cn"]),
                       "blood_draw_year_p25_p50_p75": C.pctl(pd.to_datetime(g["blood"]).dt.year)}
                      for k, g in d.groupby("method")])
    C.show("5", "mtDNA copy number by DNA extraction method", t, counts=["people", "in_study_population"],
           group_cols=[], partitions=[("people", "in_study_population")],
           deps={c: ["people"] for c in ("copy_number_p25_p50_p75", "blood_draw_year_p25_p50_p75")},
           note="If the medians differ, copy number is only comparable within one method. If the years differ too, "
                "method and calendar time cannot be separated.")
C.part("3 extraction method", p_method)


def p_power():
    ev = OUT.get("ev")
    if ev is None:
        return
    z = NormalDist().inv_cdf(1 - 0.05 / len(OUTCOMES) / 2) + 0.84
    ev["detectable_hr_per_sd"] = [round(float(np.exp(z / np.sqrt(n * (1 - R2)))), 3) if n > 20 else np.nan
                                  for n in ev["events_blood_counts"]]
    C.show("6", "New complications after the blood draw, and the smallest effect they could show", ev.reset_index(),
           counts=["at_risk", "events", "at_risk_blood_counts", "events_blood_counts"],
           partitions=[("at_risk", "events"), ("at_risk", "at_risk_blood_counts"), ("events", "events_blood_counts"),
                       ("at_risk_blood_counts", "events_blood_counts")],
           deps={"detectable_hr_per_sd": ["events_blood_counts"], "follow_up_years_p25_p50_p75": ["at_risk"]},
           note=f"Event: a first code more than {LAG} days after the draw, in people with none before that. Hazard "
                f"ratio per standard deviation of copy number, among people with blood counts: 80% power, two-sided "
                f"0.05 over {len(OUTCOMES)} outcomes, covariates assumed to explain {R2:.0%} of copy number. A ratio "
                "below 1 reads as its inverse. Counts only: copy number is not used here.")
C.part("4 what it could detect", p_power)


def p_decide():
    ev = OUT.get("ev")
    ready = ev is not None and "detectable_hr_per_sd" in ev
    enough = ready and ev.loc["neuropathy", "events_blood_counts"] >= MIN_EVENTS
    fine = ready and ev.loc["neuropathy", "detectable_hr_per_sd"] <= MAX_HR
    # Conditions that start with "no " print yes or no, so this table cannot give back a count table 6 hides.
    t = G.abandon([{"condition": c, "value": None if v is None else float(v), "abandon_if": lambda v: v == 0}
                   for c, v in (
        ("no per-person copy number", REL.get("d") is not None),
        (f"no sample of {MIN_EVENTS} new neuropathy codes with blood counts", enough if ready else None),
        (f"no power for a neuropathy hazard ratio of {MAX_HR:.2f} per SD", fine if ready else None))])
    if REL.get("d") is None:
        verdict = "INCONCLUSIVE: copy number was not read. Mount the resources and run again"
    elif not ready:
        verdict = "INCONCLUSIVE: the study population was not built. Send the lines that start with PART FAILED"
    elif t["met"].eq("ABANDON").any():
        verdict = "ABANDON"
    elif not REL.get("method_read"):
        verdict = "INCONCLUSIVE: no extraction method was read, and copy number cannot be compared without it"
    else:
        weak = [y for y in MAIN if not ev.loc[y, "detectable_hr_per_sd"] <= MAX_HR]
        verdict = "CONTINUE to a protocol" + (f", with {' and '.join(weak)} as a secondary outcome" if weak else "")
    C.show("7", "Abandon conditions for the copy-number study", t, counts=[])
    C.show("8", "Decision for the copy-number study", pd.DataFrame([{"verdict": verdict}]), counts=[])
    print("TOPIC 20B:", verdict)
    C.STATE["v20b_verdict"] = verdict
C.part("5 decision", p_decide)
C.end()
##### END V20B #####
