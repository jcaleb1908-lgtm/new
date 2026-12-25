"""Topic 17 power gate: could a before-diagnosis change in daily steps be detected at all?

Public numbers and one masked count only; no participant data, nothing to run in the Workbench. Standard library.

The comparison: each person's change in mean daily steps between an early window and a later window, both before the
first dementia code, in cases against matched controls. The standard error of that difference is
sd_change * sqrt(1/cases + 1/(cases * ratio)). Matching on age and sex buys little for a change score, so no
credit is taken for it.
"""
from math import ceil, sqrt
from statistics import NormalDist

Z = NormalDist()
CEILING = 147    # people with 30+ days of wear 1-5 years before a first dementia code (first Workbench run, CDR v9).
                 # Any design with a baseline more than a year before diagnosis draws its cases from this group, and
                 # needs a second window as well, so its case count cannot be higher at this wear rule.
RATIO = 4        # controls per case
TARGET = 0.80

# Zhang 2026 (JMIR, doi:10.2196/93164), 829 depression cases: 95% CI of the change from month -12 to month 0.
JMIR_CASES, JMIR_CI = 829, (-531, -326)


def sd_from_ci(lo, hi, n):
    """The person-level SD that a 95% CI on a mean implies."""
    return (hi - lo) / (2 * Z.inv_cdf(0.975)) * sqrt(n)


def sd_change(sd_between, icc):
    """SD of a within-person change, from the between-person SD and the correlation between the two windows."""
    return sd_between * sqrt(2 * (1 - icc))


def se(n, sd, ratio=RATIO):
    return sd * sqrt(1 / n + 1 / (n * ratio))


def power(effect, n, sd, ratio=RATIO):
    z, crit = abs(effect) / se(n, sd, ratio), Z.inv_cdf(0.975)
    return Z.cdf(z - crit) + Z.cdf(-z - crit)


def detectable(n, sd, ratio=RATIO):
    return (Z.inv_cdf(0.975) + Z.inv_cdf(TARGET)) * se(n, sd, ratio)


def cases_needed(effect, sd, ratio=RATIO):
    return ceil((1 + 1 / ratio) * (sd * (Z.inv_cdf(0.975) + Z.inv_cdf(TARGET)) / effect) ** 2)


SDS = {
    # Lowest defensible value: the published model has random intercepts only, which understates this SD.
    "optimistic": sd_from_ci(*JMIR_CI, JMIR_CASES),
    # Between-person SD 2,800 (assumed for older adults), correlation 0.78 over 2-3 years (Women's Health Study).
    "central": sd_change(2800, 0.78),
    # Between-person SD 3,500 (what the JMIR paper's month -12 CI implies), same correlation.
    "wide": sd_change(3500, 0.78),
}
EFFECTS = {
    # Extra decline in depression cases against controls over the full last year: 1,109 - 792 steps.
    "depression, whole last year": 317,
    # Assumption: the normal age decline (6,209 steps at 60 to 2,371 at 80, about 190 a year) doubles before
    # dementia, as rest-activity decline did after MCI in the Rush cohort, over two years between window centres.
    "dementia, normal decline doubled for two years": 380,
}


MANY = 1e9       # controls per case, standing in for "as many as you like"


def verdict():
    """FAIL when, with the central SD, the larger effect, every counted person usable in both windows and unlimited
    controls, power is still under the target. Losing people without a second window can only lower it."""
    p = power(max(EFFECTS.values()), CEILING, SDS["central"], MANY)
    return ("PASS" if p >= TARGET else "FAIL"), p


def main():
    print("cases  SD of change        detectable  " + "  ".join(f"power at {e}" for e in EFFECTS.values()))
    for n in (CEILING, 100, 75, 50):
        for name, sd in SDS.items():
            print(f"{n:5d}  {name:10s} {sd:6.0f}  {detectable(n, sd):8.0f}    "
                  + "  ".join(f"{power(e, n, sd):12.2f}" for e in EFFECTS.values()))
    print("\nCases with BOTH windows needed for 80% power, at 4 controls each:")
    for label, e in EFFECTS.items():
        print(f"  {label} ({e} steps): " + ", ".join(f"{k} SD {cases_needed(e, s)}" for k, s in SDS.items()))
    v, p = verdict()
    corner = max(EFFECTS.values()), CEILING, SDS["optimistic"]
    print(f"\nGATE: {v}. All {CEILING} usable, unlimited controls, central SD: power {p:.2f}, target {TARGET:.2f}.")
    print(f"Optimistic corner (lowest SD, all {CEILING} usable, larger effect): {power(*corner):.2f} with {RATIO} "
          f"controls each, {power(*corner, MANY):.2f} with unlimited controls.")


if __name__ == "__main__":
    main()
