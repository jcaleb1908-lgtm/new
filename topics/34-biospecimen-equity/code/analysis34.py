"""analysis34.py - cohorts, cascade, analyses and tables of protocol 34. Reads what extract34 returned; queries nothing."""
import numpy as np
import pandas as pd

import config34 as K
import disclose34 as D
import extract34 as E
import pmcore as P
import stats34 as S

HIDDEN = "estimate not shown"


def band(x, spec):
    v = pd.cut(pd.to_numeric(x, errors="coerce"), spec[0], labels=spec[1], right=False)
    return v.astype("object").where(v.notna(), K.NR)


# ------------------------------------------------------------------------------------------------ who is in it
def cohort(X, phenotype="primary"):
    """Disease cohort, one row per person, in the disease with the earliest index date (section 2)."""
    d = X["dx"][X["dx"]["set_key"].isin(list(K.DISEASES))].copy()
    apart = (d["last_date"] - d["first_date"]).dt.days.ge(K.DATES_APART)
    keep = {"primary": apart, "liberal": apart | True, "restrictive": apart & d["n_dates"].ge(3)}[phenotype]
    d = d[keep]
    d["order"] = d["set_key"].map({k: i for i, k in enumerate(K.DISEASES)})
    d["n_defs"] = d.groupby("person_id")["set_key"].transform("nunique")
    d = d.sort_values(["person_id", "first_date", "order"]).drop_duplicates("person_id")
    d = d.rename(columns={"set_key": "disease", "first_date": "index"})[["person_id", "disease", "index", "n_defs"]]
    c = d.merge(X["persons"], on="person_id", how="inner")
    visit = X["visits"].merge(c[["person_id", "index"]], on="person_id", how="inner", validate="many_to_one")
    visit = visit[visit["visit_date"].le(visit["index"])]
    pre = visit.groupby("person_id").agg(first_visit=("visit_date", "min"), last_visit=("visit_date", "max"), n_visits=("n_visits", "sum"))
    c = c.merge(pre, on="person_id", how="left", validate="one_to_one")
    placed = c["consent"].notna() & c["birth"].notna()
    c["index_age"] = P.age_at(c["birth"].values, c["index"].values, c.index)
    out = {"no consent or birth date": int((~placed).sum()), "under 18 at index": int((placed & c["index_age"].lt(K.MIN_AGE)).sum())}
    c = c[placed & c["index_age"].ge(K.MIN_AGE)].reset_index(drop=True)
    c["age"] = band(P.age_at(c["birth"].values, c["consent"].values, c.index), K.AGE_BANDS)
    c["back"] = (c["index"] - c["first_visit"]).dt.days
    c["to_index"] = (c["index"] - c["consent"]).dt.days
    c["ehr_years"] = band(c["back"] / 365.25, K.EHR_BANDS)
    span = (c["back"] / 365.25).clip(lower=1)
    c["visit_rate"] = band(pd.to_numeric(c["n_visits"], errors="coerce") / span, K.VISIT_BANDS)
    c["consent_era"] = np.select([c["consent"].dt.year <= 2019, c["consent"].dt.year <= 2021], ["To 2019", "2020 to 2021"], "2022 on")
    # Time at risk: the days on which a specimen in the window could have been collected, enrolment to one year before index.
    c["opens"] = c[["consent"]].assign(w=c["index"] - pd.Timedelta(days=K.WINDOW[1])).max(axis=1)
    c["risk_days"] = ((c["index"] - pd.Timedelta(days=K.WINDOW[0]) - c["opens"]).dt.days + 1).clip(lower=0)
    c["opportunity"] = band(c["risk_days"] / 365.25, K.OPP_BANDS)
    first = X["dx"][X["dx"]["set_key"].isin(list(K.COMORBID))].pivot_table(index="person_id", columns="set_key",
                                                                         values="first_date", aggfunc="min")
    for k in K.COMORBID:
        f = pd.to_datetime(c["person_id"].map(first[k])) if k in first else pd.Series(pd.NaT, index=c.index)
        c[k] = np.where(f.le(c["index"]), "Recorded", "No recorded evidence")
    return c, out


def specimens(X, c):
    """Available plasma or serum with a valid date, one row per person, kind and date, with days before index."""
    b = X["bio"]
    b = b[b["kind"].isin(E.BLOOD_LIQUID) & b["state"].eq("available") & b["person_id"].isin(c["person_id"])]
    b = b.assign(before=(b["person_id"].map(c.set_index("person_id")["index"]) - b["date"]).dt.days)
    return b[b["valid_date"]], pd.Index(b["person_id"].unique())


def upstream(X, people):
    parts = [k for k, s in X["flag_status"].items() if s == "verified"]
    ok = pd.Series(True, index=people)
    if parts:
        f = X["flags"].drop_duplicates("person_id").set_index("person_id")[parts].reindex(people).fillna(0)
        ok = f.gt(0).all(axis=1)
    return ok.to_numpy(), parts


def ready(sp, people, window=K.WINDOW, kinds="any"):
    s = sp[sp["before"].between(*window)]
    pl = people.isin(s.loc[s["kind"].ne("Serum"), "person_id"])
    se = people.isin(s.loc[s["kind"].eq("Serum"), "person_id"])
    return {"any": pl | se, "plasma": pl, "serum": se, "both": pl & se}[kinds].to_numpy()


def stages(X, c, lookback=K.LOOKBACK, window=K.WINDOW, kinds="any"):
    """The ten stages as nested boolean masks (section 3)."""
    sp, avail = specimens(X, c)
    who = c["person_id"]
    m = {"S0": np.ones(len(c), bool)}
    m["S1"], parts = upstream(X, who)
    m["S2"] = m["S1"] & who.isin(X["bio"]["person_id"].unique()).to_numpy()
    m["S3"] = m["S2"] & who.isin(avail).to_numpy()
    m["S4"] = m["S3"] & who.isin(sp["person_id"]).to_numpy()
    m["L4"] = m["S4"] & c["back"].ge(K.LOOKBACK).to_numpy()
    m["P1"] = c["to_index"].ge(window[0]).to_numpy() & (c["back"].ge(lookback).to_numpy() if lookback else True)
    m["P2"] = m["P1"] & m["S2"]
    m["P3"] = m["P1"] & m["S4"]
    m["P4"] = m["P3"] & ready(sp, who, window, kinds)
    return m, sp, parts


def selected(c, sp, window=K.WINDOW):
    """The one selected specimen per person (section 3): the first available plasma or serum collected in the window; on
    one day EDTA plasma, then PST plasma, then serum. Later collections and further tubes change nothing."""
    s = sp[sp["before"].between(*window)].assign(o=lambda d: d["kind"].map({k: i for i, k in enumerate(E.BLOOD_LIQUID)}))
    return s.sort_values(["person_id", "date", "o"]).drop_duplicates("person_id").set_index("person_id")


def timing(c, sp):
    """One place per person: the window first, then the nearest useful specimen outside it."""
    names = ["Over 5 years before", "1 to 5 years before", "91 to 364 days before", "1 to 90 days before",
             "On or after the index date only"]
    has = lambda lo, hi: c["person_id"].isin(sp.loc[sp["before"].between(lo, hi), "person_id"]).to_numpy()  # noqa: E731
    lo, hi = K.WINDOW
    return np.select([has(lo, hi), has(hi + 1, 10 ** 6), has(91, lo - 1), has(1, 90)],
                     [names[1], names[0], names[2], names[3]], names[4]), names


# ------------------------------------------------------------------------------------------------ the analysis
class Analysis:
    def __init__(self, X):
        self.X, self.R, self.T, self.notes = X, D.Register(), {}, []
        self.c, self.excluded = cohort(X)
        self.m, self.sp, self.parts = stages(X, self.c)
        self.stage_list = [s for s in K.STAGES if s != "S1" or self.parts]
        self.levels = {}
        for v in [*K.JUDGED, *K.CLINICAL, *K.CAPTURE]:
            self.levels[v] = self._order(v)

    def _order(self, v):
        fixed = {"race_ethnicity": [K.HISPANIC, "White", "Black or African American", "Asian", K.COMBINED, K.NR],
                 "sex": ["Female", "Male", K.NR], "age": K.AGE_BANDS[1] + [K.NR],
                 "education": ["Less than high school", "High school or GED", "Some college", "College graduate",
                               "Advanced degree", K.NR],
                 "income": ["Under $25,000", "$25,000 to $75,000", "Over $75,000", K.NR],
                 "ehr_years": K.EHR_BANDS[1] + [K.NR], "visit_rate": K.VISIT_BANDS[1] + [K.NR],
                 "consent_era": ["To 2019", "2020 to 2021", "2022 on"], "opportunity": K.OPP_BANDS[1]}
        lv = fixed.get(v, ["Recorded", "No recorded evidence"])
        extra = set(self.c[v].astype(str)) - set(lv)
        if extra:
            raise RuntimeError(f"{v} has a level the protocol does not name")
        return lv

    # --- gate G9, on two totals only
    def size_gate(self):
        n1, n4 = int(self.m["P1"].sum()), int(self.m["P4"].sum())
        ok = n4 >= K.MIN_READY and n1 - n4 >= K.MIN_NOT_READY and S.half_width(n4, n1) <= K.MAX_HALF_WIDTH
        E.gate("G9", "enough window-ready people for the primary contrast", ok,
               f"needs {K.MIN_READY} ready and {K.MIN_NOT_READY} not ready; "
               + (f"expected 90% half-width for a 50% share: {S.half_width(n4, n1):.1f} points" if ok else "not reached"), stops=False)
        self.enough = ok
        if not ok:
            E.GATES[-1]["result"] = "STOP (cascade only)"
        return ok

    # --- what may be shown
    def plan_disclosure(self):
        """Merge disease cohorts until the four core stages can be shown for each, then choose the stages (section 14)."""
        dz = self.c["disease"].map(K.DISEASES).to_numpy(dtype=object)
        core = [s for s in K.CORE if s in self.stage_list]
        tot = lambda who: {s: np.array([int((self.m[s] & (dz == w)).sum()) for w in who]) for s in self.stage_list}  # noqa: E731
        while True:
            who = [w for w in list(K.DISEASES.values()) + ["Smaller cohorts, combined"] if (dz == w).any()]
            T = tot(who)
            bad = D.small(D.with_differences({s: T[s] for s in core}, core, K.NESTED)).any(axis=0)
            bad |= np.array([any(self.near(s, T[s][i], w, dz) for s in ("P1", "P4")) for i, w in enumerate(who)])
            if not bad.any() or len(who) == 1:
                break
            size = T["P4"] + T["S0"] / 1e9
            pick = {int(np.argmax(bad))}
            pick |= {min((i for i in range(len(who)) if i not in pick), key=lambda i: size[i])}
            dz[np.isin(dz, [who[i] for i in pick])] = "Smaller cohorts, combined"
        self.dz, self.who = dz, who
        both = {s: np.append(T[s], T[s].sum()) for s in self.stage_list}
        # A stage too close to an earlier count is left out: for the diseases when any of them, or their sum, is too close; for
        # the pooled cohort when it is not a core stage. A pooled core stage that is too close stops at G10.
        far_all = [s for s in self.stage_list if s in core or not self.near(s, both[s][-1], K.POOLED)]
        far = [s for s in self.stage_list if s in ("P1", "P4") or not any(self.near(s, both[s][i], w) for i, w in enumerate([*who, K.POOLED]))]
        dcore = [s for s in core if s in far]
        self.shared = D.usable_stages({s: both[s] for s in far}, far, K.NESTED, dcore)
        self.pooled_stages = D.usable_stages({s: both[s][-1:] for s in far_all}, far_all, K.NESTED, core)
        # A stage shown only for the pooled cohort must not sit within 20 people of one shown for the diseases.
        lost = [s for s in core if s not in self.pooled_stages or (s in dcore and s not in self.shared)]
        held = [s for s in core if s not in dcore]
        E.gate("G10a", "the core stages can be shown", not lost, f"not showable: {', '.join(lost)}" if lost else
               "all four" + (f"; {' and '.join(held)} for the pooled cohort only, too close to the earlier release by disease" if held else ""))
        self.T_counts = T
        for s in self.pooled_stages:
            self.R.add("3", K.POOLED, s, "total", "all", both[s][-1])
        for s in self.shared:
            for i, w in enumerate(who):
                self.R.add("3", w, s, "total", "all", T[s][i])
        self.pool, self.vstages = {}, {}
        dcore = [s for s in core if s in self.shared]
        for v, lv in self.levels.items():
            x = self.c[v].to_numpy(dtype=object)
            cnt = lambda s, sel: np.array([int((self.m[s] & sel & (x == l)).sum()) for l in lv])  # noqa: E731
            Yall = D.with_differences({s: cnt(s, True) for s in core}, core, K.NESTED)
            if v in K.JUDGED:
                Yc = np.stack([D.with_differences({s: cnt(s, dz == w) for s in dcore}, dcore, K.NESTED) for w in who], axis=1)
                HU, H = D.protect(Yall, Yc)
            else:
                HU, H = D.pool_levels(Yall), []
            self.pool[v] = {K.POOLED: HU, **{w: H[i] for i, w in enumerate(who) if H}}
            # The steps between the core stages are shown for this variable only if they cost no level its own row.
            show = list(core)
            for s in ("P2", "S2", "S1", "P3", "S4"):
                if s in self.pooled_stages:
                    Y = D.with_differences({z: cnt(z, True) for z in [*show, s]}, [*show, s], K.NESTED)
                    free = [Y[:, [j]] for j in range(len(lv)) if j not in HU] + ([Y[:, sorted(HU)].sum(1)] if HU else [])
                    if not any(D.small(y).any() for y in free):
                        show.append(s)
            self.vstages[v] = [s for s in self.stage_list if s in show]
            for co, hid in self.pool[v].items():
                sel = np.ones(len(x), bool) if co == K.POOLED else dz == co
                for s in (self.vstages[v] if co == K.POOLED else dcore):
                    n = cnt(s, sel)
                    for j, l in enumerate(lv):
                        if j not in hid:
                            self.R.add("4", co, s, v, l, n[j])
                    if hid:
                        self.R.add("4", co, s, v, D.POOL, n[sorted(hid)].sum())

    def prior(self, part, who, dz=None):
        """An earlier released count for this cohort, summed over merged diseases; None if any of them was not shown."""
        dz = self.dz if dz is None else dz
        keys = self.c["disease"].unique() if who == K.POOLED else self.c.loc[dz == who, "disease"].unique()
        if part == "listed_in_cohort":
            a, z = self.prior("cohort", who, dz), self.prior("no_inventory_record", who, dz)
            return None if a is None or z is None else a - z
        x = [K.PRIOR.get(part, {}).get(k) for k in keys]
        return None if None in x else sum(x)

    def near(self, stage, n, who, dz=None):
        """Which earlier counts this stage's new count is too close to. Every stage lies inside the earlier cohort, so each is
        compared with all three general counts; the window and the timing stage also with their own."""
        dz = self.dz if dz is None else dz
        parts = ["cohort", "listed_in_cohort", "documented_available"] + (["before", "window"] if stage == "P4" else [])
        out = [p for p in parts if D.near_prior(self.prior(p, who, dz), n)]
        if stage == "L4":
            sel = np.ones(len(self.c), bool) if who == K.POOLED else dz == who
            out += ["before"] if D.near_prior(self.prior("before", who, dz), self.before_index(sel)) else []
        return out

    def before_index(self, sel):
        """People in timing table 8 with any specimen before the index date."""
        x, names = timing(self.c, self.sp)
        return int((self.m["L4"] & sel & (x != names[-1])).sum())

    def priors(self):
        """What the release gate compares with the earlier release: (label, public count, new exact count, rounding). Built from
        what was registered for tables 3 and 8, not from the plan, so a planning mistake is caught here."""
        out, rows = [], self.R.rows
        for t, co, s, _, _, n in rows:
            if t == "3":
                parts = ["cohort", "listed_in_cohort", "documented_available"] + (["before", "window"] if s == "P4" else [])
                out += [(f"{K.STAGES[s]}, {co}", self.prior(p, co), n, K.ROUND) for p in parts]
        for co in {co for t, co, *_ in rows if t == "8"}:
            sel = np.ones(len(self.c), bool) if co == K.POOLED else self.dz == co
            out.append((f"any specimen before index, {co}", self.prior("before", co), self.before_index(sel), K.ROUND))
        if self.n_listed is not None and K.PRIOR_LISTED is not None:
            out.append(("everyone listed", K.PRIOR_LISTED, self.n_listed, K.ROUND_REFERENCE))
        return out

    # --- one contrast, every variable
    def contrast(self, sub, den, variables, pick=None, limits=(None, None), where=None, c=None):
        """Rows for one S-against-D contrast. `where` names the cohort whose pooling decides which rows show numbers."""
        c = self.c if c is None else c
        pick = np.ones(len(c), bool) if pick is None else pick
        res, m_judged = [], 0
        for v in variables:
            lv = self.levels[v]
            t = S.cells(c.loc[pick, v], den[pick], sub[pick], lv)
            judged = np.array([l != K.NR for l in lv]) & (t.sum(1) >= K.MIN_LEVEL) & (v in K.JUDGED)
            m_judged += int(judged.sum())
            res.append((v, lv, t, judged))
        rows, var, all_v = [], {}, []
        for i, (v, lv, t, judged) in enumerate(res):
            if t[:, 0].sum() == 0:
                continue
            e = S.contrast(t)
            b = S.bootstrap(t, K.SEED + i)
            e = S.choose_se(e, b)
            verdict = S.verdicts(e, judged, m_judged, *limits)
            all_v += verdict
            hid = self.pool[v].get(where, set()) if where else set()
            var[v] = (S.variable_smd(t), *b["var_smd"])
            lo, hi, _, _ = S.intervals(e, S.Z(0.975))
            l90, h90, r0, r1 = S.intervals(e, S.Z(0.95))
            for j, l in enumerate(lv):
                if t[j].sum() == 0:
                    continue
                rows.append({"variable": v, "level": l, "hidden": j in hid or bool(D.small(np.r_[t[j], t.sum(0)-t[j]]).any()), "verdict": verdict[j],
                             "p_den": 100 * e["p_den"][j], "p_sub": 100 * e["p_sub"][j], "diff": e["diff"][j],
                             "lo": lo[j], "hi": hi[j], "lo90": l90[j], "hi90": h90[j], "ratio": e["ratio"][j], "r0": r0[j], "r1": r1[j],
                             "smd": e["smd"][j], "smd_lo": b["smd_lo"][j], "smd_hi": b["smd_hi"][j], "boot": bool(e["boot_used"][j])})
        return pd.DataFrame(rows), var, S.overall(all_v)

    @staticmethod
    def name(v):
        return {**K.JUDGED, **K.CLINICAL, **K.CAPTURE}[v]

    # --- tables
    def t3(self):
        rows = []
        base = {"S": "S0", "P": "P1"}
        for co in [K.POOLED, *self.who]:
            i = None if co == K.POOLED else self.who.index(co)
            ok = self.pooled_stages if i is None else self.shared
            n = {s: int(self.T_counts[s].sum() if i is None else self.T_counts[s][i]) for s in ok}
            for s in self.stage_list:
                if s not in ok:
                    rows.append({"cohort": co, "stage": K.STAGES[s], "people": "not shown apart", "pct_of_cohort": "", "pct_of_window_possible": ""})
                    continue
                rows.append({"cohort": co, "stage": K.STAGES[s], "people": D.shown(n[s]),
                             "pct_of_cohort": f"{100 * n[s] / n['S0']:.1f}" if "S0" in n else "",
                             "pct_of_window_possible": f"{100 * n[s] / n[base['P']]:.1f}" if s[0] == "P" and n["P1"] else ""})
        self.T["3"] = ("The cascade from disease cohort to window-ready specimen", pd.DataFrame(rows),
                       "Each person is in one cohort, the one with the earliest index date. 'Not shown apart': too close to a "
                       "neighbouring stage, or to a count released earlier, in at least one cohort. Listed or available does not mean accessible, and not listed "
                       "does not mean no specimen. " + self._upstream_note())

    def _upstream_note(self):
        s = "; ".join(f"{k}: {v}" for k, v in self.X["flag_status"].items())
        return f"Upstream programme data in this CDR: {s}."

    def t3b(self):
        """The same general cascade for everyone with an EHR visit."""
        X, c = self.X, self.X["persons"]
        c = c[c["person_id"].isin(X["ehr_people"]) & c["consent"].notna()].reset_index(drop=True)
        b = X["bio"][X["bio"]["kind"].isin(E.BLOOD_LIQUID) & X["bio"]["state"].eq("available")]
        m = {"S0": np.ones(len(c), bool)}
        m["S1"], _ = upstream(X, c["person_id"])
        m["S2"] = m["S1"] & c["person_id"].isin(X["bio"]["person_id"].unique()).to_numpy()
        m["S3"] = m["S2"] & c["person_id"].isin(b["person_id"]).to_numpy()
        m["S4"] = m["S3"] & c["person_id"].isin(b.loc[b["valid_date"], "person_id"]).to_numpy()
        st = [s for s in self.stage_list if s[0] == "S"]
        n = {s: np.array([int(m[s].sum())]) for s in st}
        self.reference = {s: int(v[0]) for s, v in n.items()}
        if D.near_prior(K.PRIOR_LISTED, n["S2"][0], K.ROUND_REFERENCE):
            st.remove("S2")                        # listed people without an EHR visit would follow from the public total
        ok = D.usable_stages(n, st, K.NESTED)
        self.n_listed = int(n["S2"][0]) if "S2" in ok else None
        rows = []
        for s in ok:
            self.R.add("3b", "Everyone with EHR", s, "total", "all", n[s][0])
            rows.append({"stage": "Everyone with an EHR visit" if s == "S0" else K.STAGES[s],
                         "people": D.shown(n[s][0], K.ROUND_REFERENCE), "pct_of_everyone_with_ehr": f"{100 * n[s][0] / n['S0'][0]:.1f}"})
        self.T["3b"] = ("The same steps for everyone with EHR, for reference", pd.DataFrame(rows), "Counts rounded to the nearest 100.")

    def t4(self):
        rows = []
        st = [s for s in K.CORE if s in self.pooled_stages]
        tot = {s: int(self.m[s].sum()) for s in st}
        for v, lv in self.levels.items():
            x, hid = self.c[v].to_numpy(dtype=object), self.pool[v][K.POOLED]
            n = {s: np.array([int((self.m[s] & (x == l)).sum()) for l in lv]) for s in st}
            named = " + ".join(lv[j] for j in sorted(hid) if n["S0"][j])
            for j, l in [(j, l) for j, l in enumerate(lv) if j not in hid] + ([(sorted(hid), f"Combined: {named}")] if hid else []):
                k = {s: int(np.sum(n[s][j])) for s in st}
                if not k["S0"]:
                    continue
                r = {"variable": self.name(v), "level": l}
                for s in st:
                    r[f"n {s}"], r[f"pct {s}"] = D.shown(k[s]), f"{100 * k[s] / tot[s]:.1f}"
                rows.append(r)
        self.T["4"] = ("Who is in each stage, all five diseases pooled", pd.DataFrame(rows),
                       "; ".join(f"{s} = {K.STAGES[s]}" for s in st) + ".")

    def _print(self, d, cohort=None, verdict=True):
        rows = []
        for r in d.itertuples():
            q = {"variable": self.name(r.variable), "level": r.level}
            if r.hidden:
                q.update({"pct_of_denominator": HIDDEN})
            else:
                q.update({"pct_of_denominator": f"{r.p_den:.1f}", "pct_of_subset": f"{r.p_sub:.1f}", "difference_points": f"{r.diff:+.1f}",
                          "ci95": f"{r.lo:+.1f} to {r.hi:+.1f}", "ci90": f"{r.lo90:+.1f} to {r.hi90:+.1f}", "ratio": f"{r.ratio:.2f}",
                          "ratio_ci90": f"{r.r0:.2f} to {r.r1:.2f}", "std_difference": f"{r.smd:+.2f}",
                          "std_difference_ci95": f"{r.smd_lo:+.2f} to {r.smd_hi:+.2f}", "se": "bootstrap" if r.boot else "influence"})
            if verdict:
                q["verdict"] = "not shown" if r.hidden else r.verdict
            rows.append({**({"cohort": cohort} if cohort else {}), **q})
        return pd.DataFrame(rows).fillna("")

    def t5(self):
        m, f = self.m, "5 points and 0.80 to 1.25"
        d, var, v = self.contrast(m["P4"], m["P1"], list(K.JUDGED), where=K.POOLED)
        self.primary, self.primary_verdict = d, v
        self.T["5a"] = ("PRIMARY: window ready against window possible, pooled cohort", self._print(d),
                        f"OVERALL: {v.upper()}. Limits {f}; both 90% CIs inside = equivalent; simultaneous 95% CI outside = departure. "
                        "The overall result counts every judged level, also those whose row is not shown. "
                        "Standardized difference by variable (95% CI): " +
                        "; ".join(f"{self.name(k)} {a:.2f} ({lo:.2f} to {hi:.2f})" for k, (a, lo, hi) in var.items() if not d.loc[d["variable"].eq(k), "hidden"].any()) + ".")
        d0, _, v0 = self.contrast(m["S3"], m["S0"], list(K.JUDGED), where=K.POOLED)
        self.T["5b"] = ("Known before the protocol: any available plasma or serum against the whole cohort", self._print(d0),
                        f"OVERALL: {v0.upper()}. Re-estimates the feasibility result with uncertainty; not a new finding.")
        d1, _, _ = self.contrast(m["P4"], m["P1"], [*K.CLINICAL, *K.CAPTURE], where=K.POOLED)
        self.T["5c"] = ("Clinical and EHR-capture variables: window ready against window possible", self._print(d1, verdict=False),
                        "No verdict is prespecified for these. 'No recorded evidence' is not absence of the condition.")

    def t6(self):
        """Exact additive split of each level's shift over the steps."""
        rows = []
        for name, chain in (("Cohort to available and dated", ["S0", "S1", "S2", "S3", "S4"]),
                            ("Cohort to window ready", ["S0", "P1", "P2", "P3", "P4"])):
            for v in K.JUDGED:
                ch = [s for s in chain if s in self.vstages[v]]
                lv, x, hid = self.levels[v], self.c[v].to_numpy(dtype=object), self.pool[v][K.POOLED]
                for j, l in enumerate(lv):
                    if j in hid or not (x == l).any():
                        continue
                    p = [100 * (self.m[s] & (x == l)).sum() / self.m[s].sum() for s in ch]
                    for a in range(1, len(ch)):
                        rows.append({"chain": name, "variable": self.name(v), "level": l, "step": f"{ch[a - 1]} to {ch[a]}",
                                     "shift_points": f"{p[a] - p[a - 1]:+.1f}", "total_shift_points": f"{p[-1] - p[0]:+.1f}"})
        d = pd.DataFrame(rows)
        out = {}
        for i, (name, g) in enumerate(d.groupby("chain", sort=False)):
            steps = sorted(g["step"].unique(), key=lambda z: [["S0", "S1", "S2", "S3", "S4", "P1", "P2", "P3", "P4"].index(q) for q in z.split(" to ")])
            g = g.pivot_table(index=["variable", "level", "total_shift_points"], columns="step", values="shift_points",
                              aggfunc="first", sort=False).reset_index().fillna("")
            out[f"6{'ab'[i]}"] = (f"Where the shift arises: {name.lower()}", g[["variable", "level", *steps, "total_shift_points"]],
                                  "Steps add up to the total before rounding. A stage is skipped for a variable, and its step joined to the next, "
                                  "when showing it would leave a group too small. " + "; ".join(f"{s} = {K.STAGES[s]}" for s in
                                  (["S0", "S1", "S2", "S3", "S4"] if i == 0 else ["S0", "P1", "P2", "P3", "P4"]) if s in self.pooled_stages) + ".")
        self.T.update(out)

    def t7(self):
        rows, heads = [], []
        for w in self.who:
            sel = self.dz == w
            if (self.m["P4"] & sel).sum() < K.MIN_DISEASE_READY:
                heads.append(f"{w}: too few window ready for a verdict")
                continue
            d, _, v = self.contrast(self.m["P4"], self.m["P1"], list(K.JUDGED), pick=sel, where=w)
            heads.append(f"{w}: {v}")
            rows.append(self._print(d, cohort=w))
        self.T["7"] = ("Window ready against window possible, disease by disease",
                       pd.concat(rows, ignore_index=True).fillna("") if rows else pd.DataFrame([{"status": "no single disease is large enough"}]),
                       "OVERALL by disease: " + "; ".join(heads) + ". Single diseases are imprecise by design: inconclusive is not equivalence.")

    def t8(self):
        """Timing relative to index, among people with the same EHR look-back as the window denominator. The window row is
        then exactly 'window ready': one definition, one number, nothing to subtract."""
        x, names = timing(self.c, self.sp)
        base = self.m["L4"]
        cnt = lambda sel: np.array([int((base & sel & (x == l)).sum()) for l in names])  # noqa: E731
        Yall = cnt(True)[None, :].astype(float)
        if "L4" in self.shared:
            HU, H = D.protect(Yall, np.stack([cnt(self.dz == w)[None, :].astype(float) for w in self.who], axis=1))
        else:
            HU, H = D.pool_levels(Yall), []
        rows = []
        for co, hid, sel in [(K.POOLED, HU, np.ones(len(x), bool))] + [(w, H[i], self.dz == w) for i, w in enumerate(self.who) if H]:
            n = cnt(sel)
            if co == K.POOLED and "L4" not in self.pooled_stages:
                continue
            for j, l in [(j, l) for j, l in enumerate(names) if j not in hid] + ([(sorted(hid), D.POOL)] if hid else []):
                k = int(np.sum(n[j]))
                if k == 0 and l == D.POOL:
                    continue
                self.R.add("8", co, "L4", "timing", l, k)
                rows.append({"cohort": co, "specimen_relative_to_index": l, "people": D.shown(k), "pct": f"{100 * k / n.sum():.1f}"})
        self.T["8"] = ("When the available specimen was collected, relative to the first recorded diagnosis",
                       pd.DataFrame(rows or [{"status": "cannot be shown"}]),
                       "People with an available, dated plasma or serum specimen and 1+ year of EHR before index, each in one row. A person "
                       "with a specimen in the 1 to 5 year window is counted there; otherwise over 5 years, then 91 to 364 days, then 1 to 90 "
                       "days. The window row equals 'window ready' in table 3. The last 90 days before a code are likely to be work-up.")

    def _risk(self, sel):
        """Median time at risk, person-years to the first qualifying specimen, and window-ready people per 100 person-years."""
        c, sel = self.c, sel & self.m["P1"]
        ev = self.m["P4"] & sel
        first = pd.to_datetime(c["person_id"].map(self.sel["date"]))
        days = np.where(ev, (first - c["opens"]).dt.days + 1, c["risk_days"])[sel]
        py, k = days.sum() / 365.25, int(ev.sum())
        lead = c["person_id"].map(self.sel["before"])[ev] / 365.25
        return int(sel.sum()), k, py, (c.loc[sel, "risk_days"] / 365.25), lead

    def _risk_row(self, sel):
        n, k, py, opp, lead = self._risk(sel)
        q = lambda s: f"{s.median():.1f} ({s.quantile(.25):.1f} to {s.quantile(.75):.1f})" if len(s) >= K.MIN_LEVEL else "not shown"  # noqa: E731
        r = {"years_at_risk_median_iqr": q(opp)}
        if n < K.MIN_LEVEL or D.small([k, n - k]).any() or not k:
            return {**r, "window_ready_per_100_person_years": "not shown", "ci95": "", "lead_time_years_median_iqr": q(lead)}
        w = np.exp(1.96 / np.sqrt(k))
        return {**r, "window_ready_per_100_person_years": f"{100 * k / py:.1f}", "ci95": f"{100 * k / py / w:.1f} to {100 * k / py * w:.1f}",
                "lead_time_years_median_iqr": q(lead)}

    def t8risk(self):
        everyone = np.ones(len(self.c), bool)
        rows = [{"cohort": co, **self._risk_row(everyone if co == K.POOLED else self.dz == co)} for co in [K.POOLED, *self.who]]
        note = ("Time at risk: days from the later of enrolment and 5 years before index, to 1 year before index. Person-years stop at the "
                "selected specimen: the first available plasma or serum collected in the window, one per person. ")
        self.T["8b"] = ("Time at risk for a window specimen, and the lead time of the selected one", pd.DataFrame(rows), note +
                        "Lead time: years from the selected specimen to the first recorded diagnosis, among window-ready people.")
        rows = []
        for v in K.JUDGED:
            x = self.c[v].to_numpy(dtype=object)
            for j, l in enumerate(self.levels[v]):
                if j not in self.pool[v][K.POOLED] and l != K.NR and (x == l).any():
                    r = self._risk_row(x == l)
                    r.pop("lead_time_years_median_iqr")
                    rows.append({"variable": self.name(v), "level": l, **r})
        self.T["8c"] = ("Time at risk by group, pooled cohort", pd.DataFrame(rows), note +
                        "Groups that differ in time at risk differ in opportunity, not only in availability. Descriptive; no verdict.")

    def t9(self):
        P1 = self.m["P1"]
        c = self.c[P1]
        s = self.m["P4"][P1]
        schemes = {"capture": c[list(K.STRATA)].astype(str).agg("|".join, axis=1).to_numpy(), "time_at_risk": c["opportunity"].astype(str).to_numpy()}
        rows, notes = {}, []
        for name, st in schemes.items():
            us, hi = np.unique(st, return_inverse=True)
            for i, v in enumerate(K.JUDGED):
                lv, x = self.levels[v], c[v].to_numpy(dtype=object)
                t = np.zeros((len(us), len(lv), 2), int)
                np.add.at(t, (hi, pd.Index(lv).get_indexer(x), (~s).astype(int)), 1)
                w = S.poststratify(t, draws=K.BOOT // 2, seed=K.SEED + 100 + i)
                ok = w["left_out"] <= K.MAX_EMPTY_STRATA
                raw = S.contrast(t.sum(0))["diff"]
                for j, l in enumerate(lv):
                    if j not in self.pool[v][K.POOLED] and l != K.NR and t[:, j].any():
                        q = rows.setdefault((v, l), {"variable": self.name(v), "level": l, "difference_points": f"{raw[j]:+.1f}"})
                        q[f"after_{name}_weighting"] = f"{w['diff'][j]:+.1f}" if ok else "not estimable"
                        q[f"{name}_ci95"] = f"{w['lo'][j]:+.1f} to {w['hi'][j]:+.1f}" if ok else ""
            notes.append(f"{name.replace('_', ' ')}: effective sample size about {100 * w['ess'] / s.sum():.0f}% of nominal, largest weight "
                         f"{w['max_weight']:.1f}" if ok else f"{name.replace('_', ' ')}: not estimable, too much of the denominator is in "
                         "strata with nobody window ready")
        self.T["9"] = ("Is the shift explained by differential EHR capture, or by time at risk?", pd.DataFrame(rows.values()),
                       "Window-ready people reweighted to the window-possible group's mix of (a) EHR length, visit density and consent period, "
                       "(b) time at risk. " + "; ".join(notes) + ".")

    def t10(self):
        import statsmodels.api as sm
        P1 = self.m["P1"]
        c, y = self.c[P1], self.m["P4"][P1].astype(float)
        cols, terms = {}, []
        var = {v: self.c[v].to_numpy(dtype=object)[P1] for v in [*K.JUDGED, *K.CAPTURE]}
        var["cohort"] = self.dz[P1]
        for v, x in var.items():
            lv = self.who if v == "cohort" else self.levels[v]
            hid = set() if v == "cohort" else self.pool[v][K.POOLED]
            lab = np.array([D.POOL if (v != "cohort" and lv.index(a) in hid) else a for a in x], dtype=object)
            u, n = np.unique(lab.astype(str), return_counts=True)
            ref = u[np.argmax(n)]
            for l in u:
                if l != ref:
                    cols[(v, l)] = (lab == l).astype(float)
                    terms.append((v, l, ref))
        A = np.column_stack([np.ones(len(y)), *cols.values()])
        epp = min(y.sum(), len(y) - y.sum()) / A.shape[1]
        note = f"Modified Poisson, robust SE, mutually adjusted; association only. Outcomes or non-outcomes per parameter: {epp:.0f}. "
        rank = np.linalg.matrix_rank(A)
        if epp < K.MIN_EPP or rank < A.shape[1]:
            why = f"not fitted: fewer than {K.MIN_EPP} outcomes or non-outcomes per parameter" if epp < K.MIN_EPP else "not fitted: collinear terms"
            self.T["10"] = ("Model: availability of a window-ready specimen", pd.DataFrame([{"status": why}]), note)
            return
        r = sm.GLM(y, A, family=sm.families.Poisson()).fit(cov_type="HC0")
        big = np.abs(r.params[1:]).max()
        if big > K.MAX_ABS_COEF or not r.converged:
            self.T["10"] = ("Model: availability of a window-ready specimen", pd.DataFrame([{"status": "not estimable: divergent coefficient"}]), note)
            return
        rows = [{"variable": "Disease cohort" if v == "cohort" else self.name(v), "level": l, "reference": ref, "prevalence_ratio": f"{np.exp(b):.2f}",
                 "ci95": f"{np.exp(b - 1.96 * e):.2f} to {np.exp(b + 1.96 * e):.2f}"}
                for (v, l, ref), b, e in zip(terms, r.params[1:], r.bse[1:])]
        mu = r.fittedvalues
        cal = "; ".join(f"{w} {y[self.dz[P1] == w].mean() / mu[self.dz[P1] == w].mean():.2f}" for w in self.who)
        self.T["10"] = ("Model: availability of a window-ready specimen", pd.DataFrame(rows), note +
                        f"Condition number {np.linalg.cond(A):.0f}; largest absolute coefficient {big:.2f}; fitted probabilities over 1: "
                        f"{E.share((mu > 1).mean())}; observed/expected by cohort: {cal}.")

    def t11(self):
        X, rows = self.X, []
        b = X["bio"][X["bio"]["state"].eq("available") & X["bio"]["person_id"].isin(self.c["person_id"])]
        nd = self.sp.groupby("person_id")["date"].nunique()
        both = self.sp.assign(a=self.sp["before"].gt(0), z=self.sp["before"].le(0)).groupby("person_id")[["a", "z"]].any().all(axis=1)
        single = not len(self.sp) or self.sp.groupby(["person_id", "kind"])["date"].nunique().max() <= 1
        for co in [K.POOLED, *self.who]:
            sel = self.m["S2"] & (np.ones(len(self.c), bool) if co == K.POOLED else self.dz == co)
            who = self.c.loc[sel, "person_id"]
            for k in ["EDTA plasma", "PST plasma", "Plasma, tube not stated", "Serum", "Blood DNA", "Saliva DNA", "DNA, source not stated"]:
                if (X["bio"]["kind"] == k).any():
                    rows.append({"cohort": co, "measure": f"{k} available, % of listed", "percent": D.pct(who.isin(b.loc[b["kind"].eq(k), "person_id"]).sum(), len(who))})
            w4 = self.c.loc[self.m["S4"] & sel, "person_id"]
            rows.append({"cohort": co, "measure": "More than one collection date, % of dated", "percent":
                         "cannot be measured" if single else D.pct(w4.map(nd).gt(1).sum(), len(w4))})
            rows.append({"cohort": co, "measure": "Specimens both before and after index, % of dated", "percent":
                         "cannot be measured" if single else D.pct(w4.map(both).fillna(False).astype(bool).sum(), len(w4))})
        multi = self.c["n_defs"].gt(1).sum()
        rows.append({"cohort": K.POOLED, "measure": "Meets more than one disease definition, % of cohort", "percent": D.pct(multi, len(self.c))})
        for k, n in self.excluded.items():
            rows.append({"cohort": K.POOLED, "measure": f"Left out before the cohort: {k}, % of those with a diagnosis",
                         "percent": D.pct(n, len(self.c) + sum(self.excluded.values()))})
        self.T["11"] = ("Specimen types, repeated collection and overlap", pd.DataFrame(rows),
                        ("The release holds one collection date per person and type, so repeated sampling cannot be measured. " if single else "")
                        + "Whole percentages; 'not shown': the group or its complement is too small.")

    def t12(self):
        rows = []
        specs = [("Primary", {}), ("Window 180 to 1,826 days", dict(window=(180, 1826))), ("Window 730 to 1,826 days", dict(window=(730, 1826))),
                 ("Window 365 days or more", dict(window=(365, 10 ** 6))), ("Window 90 to 365 days", dict(window=(90, 365))),
                 ("No EHR look-back", dict(lookback=0)), ("EHR look-back 730 days", dict(lookback=730)),
                 ("One code is enough", dict(phenotype="liberal")), ("Codes on three dates", dict(phenotype="restrictive")),
                 ("Plasma only", dict(kinds="plasma")), ("Serum only", dict(kinds="serum")), ("Both plasma and serum", dict(kinds="both")),
                 ("Complete education and income", dict(drop=lambda c: c["education"].ne(K.NR) & c["income"].ne(K.NR))),
                 ("Consent to 2021 only", dict(drop=lambda c: c["consent_era"].ne("2022 on"))),
                 ("One disease definition only", dict(drop=lambda c: c["n_defs"].eq(1)))]
        specs += [(f"Without {n[0].lower() + n[1:] if n.startswith(('Multiple', 'Systemic', 'Pancreatic')) else n}",
                   dict(drop=lambda c, k=k: c["disease"].ne(k))) for k, n in K.DISEASES.items()]
        specs += [("Tighter limits: 3 points, 0.90 to 1.11", dict(limits=K.TIGHT))]
        cache = {}
        for label, o in specs:
            ph = o.get("phenotype", "primary")
            c = self.c if ph == "primary" else cache.setdefault(ph, cohort(self.X, ph)[0])
            if c.empty:
                rows.append({"analysis": label, "pct_ready_of_possible": "not shown", "overall": "too few people"})
                continue
            m, _, _ = stages(self.X, c, o.get("lookback", K.LOOKBACK), o.get("window", K.WINDOW), o.get("kinds", "any"))
            pick = np.asarray(o["drop"](c)) if "drop" in o else np.ones(len(c), bool)
            n1, n4 = int((m["P1"] & pick).sum()), int((m["P4"] & pick).sum())
            row = {"analysis": label, "pct_ready_of_possible": D.pct(n4, n1)}
            if n4 < K.MIN_READY or n1 - n4 < K.MIN_NOT_READY:
                rows.append({**row, "overall": "too few people"})
                continue
            d, var, v = self.contrast(m["P4"], m["P1"], list(K.JUDGED), pick=pick, limits=o.get("limits", (None, None)), c=c)
            d = d[d["verdict"].ne("not judged") & ~d["hidden"] & d["ratio"].gt(0)]
            if d.empty:
                rows.append({**row, "overall": v})
                continue
            a, r = d.loc[d["diff"].abs().idxmax()], d.loc[np.log(d["ratio"]).abs().idxmax()]
            rows.append({**row, "overall": v, "largest_difference": f"{a['diff']:+.1f} ({a['lo']:+.1f} to {a['hi']:+.1f})", "at": a["level"],
                         "most_extreme_ratio": f"{r['ratio']:.2f} ({r['r0']:.2f} to {r['r1']:.2f})", "ratio_at": r["level"],
                         "largest_variable_std_difference": f"{max(x[0] for x in var.values()):.2f}"})
        t = pd.DataFrame(rows).fillna("")
        flip = {"equivalent": "departure", "departure": "equivalent"}.get(self.primary_verdict)
        body = t.iloc[1:-1]                                   # the tighter limits ask another question
        rob = "not applicable (the primary result is inconclusive)" if flip is None else \
            "ROBUST" if body["overall"].eq(self.primary_verdict).all() else "NOT CONFIRMED across all sensitivities"
        self.robust = rob
        self.T["12"] = ("Sensitivity of the primary result", t, f"Primary conclusion: {rob}. 95% CI for differences, 90% CI for ratios. No counts are "
                        "given, because these cohorts differ from the primary one by small groups.")

    # --- what stays inside: exact, nothing pooled or hidden
    def internal(self):
        """Exact tables for the Workbench only (INTERNAL). Computed before any disclosure step and never read by one."""
        true = self.c["disease"].map(K.DISEASES).to_numpy(dtype=object)
        who = {K.POOLED: np.ones(len(self.c), bool), **{n: true == n for n in K.DISEASES.values()}}
        rows, con = [], []
        for co, sel in who.items():
            tot = {s: int((self.m[s] & sel).sum()) for s in self.stage_list}
            rows.append({"cohort": co, "variable": "total", "level": "all", **tot})
            for v, lv in self.levels.items():
                x = self.c[v].to_numpy(dtype=object)
                rows += [{"cohort": co, "variable": v, "level": l, **{s: int((self.m[s] & sel & (x == l)).sum()) for s in self.stage_list}} for l in lv]
            for name, a, b in (("P4 vs P1", "P4", "P1"), ("S3 vs S0", "S3", "S0")):
                if tot[a]:
                    d, _, v = self.contrast(self.m[a], self.m[b], list(self.levels), pick=sel)
                    con.append(d.assign(cohort=co, contrast=name, overall=v).drop(columns="hidden"))
        return {"counts": pd.DataFrame(rows), "contrasts": pd.concat(con, ignore_index=True) if con else pd.DataFrame()}

    # --- order of work: everything is calculated first; run() then builds the tables meant for release
    def run(self):
        enough = self.size_gate()
        self.sel = selected(self.c, self.sp)
        self.n_listed = None
        self.INTERNAL = self.internal()
        return enough

    def release_tables(self):
        self.plan_disclosure()
        self.T["1"] = ("Gates", None, "")
        cod = self.X["codes"]
        cod = cod[cod["set_key"].isin(list(K.DISEASES))].sort_values(["set_key", "vocabulary_id", "concept_code"])
        self.T["2"] = ("Diagnosis codes used", pd.DataFrame({"cohort": cod["set_key"].map(K.DISEASES), "vocabulary": cod["vocabulary_id"],
                       "code": cod["concept_code"], "name": cod["concept_name"]}), "Every source code that puts a person in a cohort.")
        self.t3(); self.t3b(); self.t8(); self.t11()
        if self.enough:
            self.t4(); self.t5(); self.t6(); self.t7(); self.t8risk(); self.t9(); self.t10(); self.t12()
        return self
