# Verdict: topic 23 - genotype-first TTR V142I (V122I), LDLR and APOB

**Verdict: DROPPED. Do not rerun or model it.** Decided 2026-12-25, before any further compute. Each half is already
published, the TTR half in All of Us itself. The one thing not found in print, a TTR-against-FH comparison, cannot be
answered with diagnosis codes. The code is kept; `topicmap.ON_HOLD` makes the runner refuse `V23_penetrance_counts.py`.

This was not decided on results. The counts passed every floor.

**The question tested:** among carriers with an EHR and signs of disease, is hereditary TTR amyloidosis recognised less
often, or later, than familial hypercholesterolaemia (FH)?

## 1. Each half is already answered

| Study | Data | What it already reports |
|---|---|---|
| **Circ Genom Precis Med 2025**, doi:10.1161/CIRCGEN.124.004911 (PMC12313181) | **All of Us**, 2,213 V142I carriers | 78 new heart failure events, fewer than 20 amyloidosis codes. Says ATTR cardiac amyloidosis is "substantially undiagnosed". **The TTR half of this topic, same cohort** |
| Sideris 2026, JACC CardioOncol, doi:10.1016/j.jaccao.2025.12.006 (PMC12922621) | Million Veteran Program, 2,658 carriers | 3.3% diagnosed; heart failure already present in 83% of those by diagnosis. Also times from each red flag to heart failure |
| Genet Med 2025, doi:10.1016/j.gim.2024.101346 (PMC11890965) | BioMe, 337 carriers | 3.0% diagnosed; estimates over 85% of affected carriers undiagnosed; red-flag timing |
| JAMA 2019, doi:10.1001/jama.2019.17935 (abstract extract) | Penn and BioMe, 92 carriers with heart failure | 11% diagnosed; **median 3 years from symptoms to diagnosis** |
| JAMA Cardiol 2026, PMID 41779414 (abstract extract) | **All of Us**, 865 people with an FH genotype | Prevalence, 40% on statins, few at LDL goal, more ASCVD |
| Osei 2025, Am J Prev Cardiol, doi:10.1016/j.ajpc.2025.101024 | **All of Us**, 448 LDLR and PCSK9 carriers | LDL, treatment and ASCVD by sex and race |
| Genome-first FH, PMC13225614 | **All of Us v8**, BioMe, MyCode | FH variants, LDL and infarction, African against European ancestry |
| J Clin Lipidol 2023, S1933-2874(23)00112-5 (abstract extract) | US academic biobank, 135 FH carriers | 5.2% have an FH diagnosis; 27.4% no lipid diagnosis at all |
| Forrest 2024, Cell Rep Med (PMC11148562) | BioMe, nine genetic disorders | The cross-disorder "carrier, signs, no diagnosis" design, FH included, TTR not in its disease table |

Read in full text unless marked. "Abstract extract" means a search result page: the JAMA Cardiology full text is not
free until March 2027, so whether it counts FH codes is **not confirmed**, nor is its DOI (10.1001/jamacardio.2026.0006,
as supplied). It does not change the verdict: section 2 stands without it. This was a search, not a systematic review.

## 2. The comparison cannot be answered here

No paper comparing the two was found. The reason to leave it is that the answer would not mean anything.

1. **The two flags do not mean the same thing.** An FH variant with LDL at or above 190 is close to the disease itself.
   Heart failure in a V142I carrier often is not amyloid: 27% was attributable to the variant in All of Us, 53% (19 of
   36) in scanned patients over 60. All of Us has no scan or biopsy result to tell them apart. Taking the 11% above,
   true recognition is anywhere from **14% to 40%** on that one unknown.
2. **It can invent a gap.** Two diseases both recognised 20% of the time would show a false gap of 5 to 15 points.
   `code/identification_gate.py` has the arithmetic; the 10-point limit in it was set on 2026-12-25, not in advance.
3. **Disease and ancestry cannot be separated.** V142I carriers are nearly all of African ancestry; 77 of the 448 FH
   carriers in Osei are non-Hispanic Black. A gap between diseases would also be a gap between groups, sites and ages.
4. **The program returned results for one side.** Its Hereditary Disease Risk report used the 59-gene ACMG list, which
   has LDLR and APOB. TTR joined that list only in version 3.1 (2022). Some FH codes may follow the program's own
   report. The CDR does not say who got one, so no claim is made about any person.
5. **The codes differ in age.** ICD-10-CM has had a specific FH code (E78.01) only since October 2016; amyloidosis was
   codable throughout.

**Other framings checked:**

| Framing | Why not |
|---|---|
| Time from first sign to diagnosis, V142I | JAMA 2019 has the median; MVP and BioMe have the red-flag timing. Only the few who are diagnosed have a time |
| FH gap by sex or ancestry | Osei 2025 and PMC13225614, both with All of Us |
| V142I gap alone, larger v9 count | A bigger count of a published finding |
| Penetrance, LDL management, prevalence | Published for both |

## 3. A possible replacement. NOT APPROVED, no code written

**Is the test ever ordered?** Among V142I carriers with heart failure, what share has a record of amyloid testing (a
bone-tracer heart scan, or light chains with immunofixation), against non-carriers with heart failure of the same
ancestry, age and sex? It asks whether the chain breaks before the test or after it, needs no FH arm, and does not need
to know who truly has amyloid. One search found no paper reporting it.

Two reasons for doubt. The 2025 All of Us paper says the program has no data on specific amyloid testing; orders may
still exist as procedure codes, which nobody here has checked. And the groups tested may be too small to publish. It
needs Jonathan's approval, a proper literature search, then a check that those codes exist before anything else.

## 4. What the runs of 2026-12-24 showed

The corrected query read carrier records successfully. Numerical results are retained in the Workbench; no rerun is needed.

