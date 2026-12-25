"""Topic 25: can the recorded symptom-to-IBD interval be compared between access groups in All of Us?

Offline only. It reads no All of Us dataset or participant-derived values. Inputs are published figures and hypothetical
scenario assumptions. Two questions, asked before any interval is modelled:

1. Size. What number of newly diagnosed people could be usable under a range of incidence, observed person-time,
   enrichment and symptom-record assumptions? This is not a hard maximum or an observed sample-size estimate.
2. Capture. Some care never reaches the All of Us record, and how much depends on income, education and insurance.
   If nothing truly differs between two groups, how far might measurement alone move the comparison under
   illustrative missingness mechanisms? These simulations are not calibrated to true visit capture. The source
   counts overlap and neither source is complete; listed scenarios do not establish bounds or identification.
"""
import math
import warnings
from functools import lru_cache

import numpy as np

# --- size ---
EHR_PEOPLE = 481_919                       # CDR v9 participants with EHR data (medRxiv 2026.11.19.26368468)
SURVEY_YEARS = 7.59                        # first enrolment 2017-05-31 to the cutoff 2025-01-01, the longest possible
RECORD_YEARS = 10.0                        # generous assumed person-time, not a measured upper bound (kit AL6)
INCIDENCE = (10.9, 15.9)                   # new IBD per 100,000 person-years, strict and looser (PMC10592313)
SCENARIO_SYMPTOM_SHARE = 1 / 3              # hypothetical share with an earlier symptom, not an observed estimate
PUBLISHED_RR = 1.19                        # largest reported race/ethnicity contrast, Asian vs White, England (PMID 38563769)
Z = 1.959964 + 0.841621                    # two-sided 5%, 80% power

# --- capture: service days per person, All of Us EHR against linked claims (PMC12829818) ---
EHR_DAYS, CLAIMS_DAYS = 30.0e6 / 251_664, 32.4e6 / 251_664
# Adjusted extra service days in claims over the EHR, its S2 Table. Positive = more care missing from the EHR.
EXTRA_IN_CLAIMS = {"income under $10k (vs $200k+)": 78.2, "Medicaid (vs private)": 74.1,
                   "no high-school diploma (vs advanced degree)": 45.6, "uninsured (vs private)": -42.5}
VISIBLE = EHR_DAYS / (EHR_DAYS + CLAIMS_DAYS)  # illustrative proxy; overlapping days are double-counted, not a capture probability
LIMIT = (1 / math.sqrt(PUBLISHED_RR), math.sqrt(PUBLISHED_RR))   # illustrative tolerance: half the log-RR contrast
WAYS = ("scattered", "joins late", "diagnosed elsewhere", "early visits elsewhere")


def new_cases(years, rate, share=SCENARIO_SYMPTOM_SHARE, enrich=1.0):
    """Scenario expectation of newly diagnosed people with a symptom code first. `enrich`: how much commoner IBD is here than in the US."""
    if min(years, rate, share, enrich) <= 0 or share > 1:
        raise ValueError("inputs must be positive and the share at most 1")
    return EHR_PEOPLE * years * rate / 1e5 * share * enrich


def years_needed(cases, rate):
    """Years of record every person would need for `cases` new diagnoses to be believable."""
    return cases / (EHR_PEOPLE * rate / 1e5)


def people_needed(rr, base, exposed=0.40):
    """Total people for 80% power to see a risk ratio when a share `exposed` is in the low-access group."""
    p1 = base * rr
    if rr == 1 or not (0 < base < 1 and 0 < p1 < 1 and 0 < exposed < 1):
        raise ValueError("risks must lie in (0, 1) and the ratio must differ from 1")
    return Z ** 2 * (p1 * (1 - p1) / exposed + base * (1 - base) / (1 - exposed)) / (p1 - base) ** 2


def points_lost(extra_days):
    """Scenario shift in proxy visibility, fixing the sum of EHR and claims days at its average; not measured missingness."""
    return 100 * extra_days / (2 * (EHR_DAYS + CLAIMS_DAYS))


@lru_cache(maxsize=None)
def recorded(way, visible, true_ratio=1.0, engaged=False, n=60_000, seed=25):
    """Everyone truly has a first symptom visit, then a diagnosis: lognormal, median 15.6 months as in England. Symptom
    visits recur 3 times a year, IBD visits 4 times a year after diagnosis, other visits 3 times a year throughout.
    `visible` parameterizes four different illustrative missingness mechanisms; it is not a measured or
    necessarily comparable fraction of all visits across WAYS. `engaged` keeps only people with a
    visible visit in each of the two years before the first IBD code. Returns the share of people kept and, among them,
    the share with a recorded interval over 12 months."""
    if way not in WAYS or not 0 < visible < 1:
        raise ValueError("unknown way, or visible share outside (0, 1)")
    r = np.random.default_rng(seed)
    onset_to_dx = 15.6 * 30.44 * true_ratio * np.exp(r.normal(0, 1.1, n))
    d = onset_to_dx[:, None]
    zero = np.zeros((n, 1))
    sym = np.concatenate([zero, np.cumsum(r.exponential(365.25 / 3, (n, 40)), 1)], 1)
    sym[sym >= d] = np.nan
    ibd = d + np.concatenate([zero, np.cumsum(r.exponential(365.25 / 4, (n, 16)), 1)], 1)
    other = d - 1095 + np.cumsum(r.exponential(365.25 / 3, (n, 24)), 1)
    lost = (r.random(n) >= visible)[:, None]
    see = {"sym": np.ones(sym.shape, bool), "ibd": np.ones(ibd.shape, bool), "other": np.ones(other.shape, bool)}
    times = {"sym": sym, "ibd": ibd, "other": other}
    if way == "scattered":                         # each visit missed at random, some people far more than others
        p = r.beta(2 * visible, 2 * (1 - visible), n)[:, None]
        see = {k: r.random(v.shape) < p for k, v in times.items()}
    elif way == "joins late":                      # nothing seen before joining, up to a year after diagnosis
        joins = np.where(lost[:, 0], r.random(n) * (onset_to_dx + 365), -1e9)[:, None]
        see = {k: v >= joins for k, v in times.items()}
    elif way == "diagnosed elsewhere":             # the diagnostic visit is missed; the code appears at a later one
        see["ibd"][:, :1] = ~lost
    else:                                          # the first half of the pathway happened somewhere else
        see["sym"] = ~lost | (sym >= d / 2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        first = np.nanmin(np.where(see["sym"], sym, np.nan), 1)
        code = np.nanmin(np.where(see["ibd"], ibd, np.nan), 1)
    gap = code - first
    keep = np.nan_to_num(gap, nan=-1) >= 0
    keep &= np.nan_to_num(gap, nan=1e9) <= 5 * 365.25
    if engaged:
        before = np.concatenate([np.where(see[k], code[:, None] - times[k], np.nan) for k in ("sym", "other")], 1)
        keep &= ((before > 0) & (before <= 365.25)).any(1) & ((before > 365.25) & (before <= 730.5)).any(1)
    return float(keep.mean()), float((gap[keep] > 365.25).mean())


def false_ratios(points, engaged=False, visible=VISIBLE, **kw):
    """Low-access over reference, for the share waiting over 12 months, when the truth is exactly 1, in each way."""
    out = {}
    for w in WAYS:
        out[w] = (recorded(w, visible - points / 100, engaged=engaged, **kw)[1]
                  / recorded(w, visible, engaged=engaged, **kw)[1])
    return out


def size_verdict(years=RECORD_YEARS, rate=INCIDENCE[1], enrich=1.0, share=SCENARIO_SYMPTOM_SHARE, rr=PUBLISHED_RR):
    have, need = new_cases(years, rate, share, enrich), people_needed(rr, 0.50)
    return ("PASS" if have >= need else "FAIL"), have, need


def capture_verdict(points, engaged=False):
    r = false_ratios(points, engaged)
    lo, hi = min(r.values()), max(r.values())
    return ("PASS" if LIMIT[0] <= lo and hi <= LIMIT[1] else "FAIL"), lo, hi


if __name__ == "__main__":
    print("1. SIZE — hypothetical scenarios (not observed counts or bounds)")
    for label, yrs in (("whole record, 10 years each", RECORD_YEARS), ("after the access survey, at most", SURVEY_YEARS)):
        for e in (1, 2, 3):
            lo, hi = (new_cases(yrs, r, enrich=e) for r in INCIDENCE)
            print(f"  {label:33s} IBD {e}x as common as in the US: {lo:4.0f} to {hi:4.0f} usable people")
    print("  needed, over 12 months (50%)       ", {k: math.ceil(people_needed(k, .50)) for k in (1.19, 1.3, 1.5)})
    print("  needed, emergency presentation (25%)", {k: math.ceil(people_needed(k, .25)) for k in (1.19, 1.3, 1.5)})
    print("  GATE", size_verdict())
    print("  most generous corner (2x as common, two in three with a symptom code)", size_verdict(enrich=2, share=0.66))
    print(f"2. CAPTURE — illustrative proxy visibility {VISIBLE:.2f}; scenario tolerance {LIMIT[0]:.2f} to {LIMIT[1]:.2f}")
    pts = {k: points_lost(v) for k, v in EXTRA_IN_CLAIMS.items()}
    pts["income under $10k and Medicaid (additive scenario only)"] = points_lost(78.2 + 74.1)
    for k, p in pts.items():
        for eng in (False, True):
            r = false_ratios(p, eng)
            v, lo, hi = capture_verdict(p, eng)
            print(f"  {k:44s} {p:5.1f} pts {'engaged' if eng else 'all    '} {v} {lo:.2f} to {hi:.2f}  ",
                  {w: round(x, 2) for w, x in r.items()})
    for w in WAYS:
        a, b = recorded(w, VISIBLE), recorded(w, VISIBLE, engaged=True)
        print(f"  kept, {w}: {a[0]:.2f}, engaged {b[0]:.2f}; kept ratio at 15 points "
              f"{recorded(w, VISIBLE - .15)[0] / a[0]:.2f}")
