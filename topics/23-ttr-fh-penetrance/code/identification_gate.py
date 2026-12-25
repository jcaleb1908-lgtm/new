"""Topic 23: can a TTR-against-FH "recognition gap" be read off diagnosis codes at all?

Offline arithmetic on published figures from other papers. It reads no All of Us data and holds no count from our runs.

The share of flagged carriers with a diagnosis code is   coded = has_disease * recognised.
For FH the variant plus LDL at or above 190 is close to the disease itself, so has_disease is near 1.
For TTR V142I with heart failure it is not: much of that heart failure is not amyloid, and All of Us has no scan or
biopsy result to say which. So the TTR share mixes two things, and comparing it with the FH share compares nothing.
"""

# (coded, total): carriers with the diagnosis, among the carriers each paper counted.
TTR_CODED = {"Penn and BioMe, carriers with heart failure (JAMA 2019)": (10, 92)}
FH_CODED = {"Estonian Biobank, all carriers (2018)": (3, 41), "US academic biobank, all carriers (2023)": (7, 135)}
# Share of V142I carriers with heart failure whose heart failure is amyloid.
HAS_AMYLOID = {"All of Us 2025, share of new heart failure attributable to the variant": 0.27,
               "SCAN-MP, scanned, over 60 (19 of 36)": 19 / 36,
               "JAMA 2019, 11% diagnosed plus 65% possible": 0.76}
MAX_SPREAD = 0.10   # a comparison is worth making only if this unknown moves it by less than 10 points


def recognised(coded, has_disease):
    """Recognition among people who truly have the disease, assuming every code is right."""
    if not 0 < has_disease <= 1 or not 0 <= coded <= 1:
        raise ValueError("shares must lie in (0, 1]")
    if coded > has_disease:
        raise ValueError("more people coded than have the disease")
    return coded / has_disease


def spread(coded, shares):
    """Lowest and highest recognition over the plausible shares with the disease."""
    r = [recognised(coded, s) for s in shares]
    return min(r), max(r)


def verdict(coded=None, shares=None):
    if coded is None:
        a, n = next(iter(TTR_CODED.values()))
        coded = a / n
    lo, hi = spread(coded, HAS_AMYLOID.values() if shares is None else shares)
    return ("PASS" if hi - lo < MAX_SPREAD else "FAIL"), lo, hi


def false_gap(true_recognition, ttr_share, fh_share=1.0):
    """The gap that codes would show between two diseases that are recognised equally often."""
    return true_recognition * (fh_share - ttr_share)


if __name__ == "__main__":
    for label, d in (("TTR", TTR_CODED), ("FH", FH_CODED)):
        for k, (a, n) in d.items():
            print(f"{label}: {a / n:6.1%} coded   {k}")
    for k, s in HAS_AMYLOID.items():
        a, n = next(iter(TTR_CODED.values()))
        print(f"if {s:4.0%} truly have amyloid, recognition is {recognised(a / n, s):4.0%}   {k}")
    lo, hi = min(HAS_AMYLOID.values()), max(HAS_AMYLOID.values())
    print(f"two diseases both recognised 20% of the time would show a false gap of {100 * false_gap(.2, hi):.0f} to "
          f"{100 * false_gap(.2, lo):.0f} points")
    v, a, b = verdict()
    print(f"GATE {v}: TTR recognition runs from {a:.0%} to {b:.0%} on one unmeasured number; limit is "
          f"{MAX_SPREAD:.0%} wide")
