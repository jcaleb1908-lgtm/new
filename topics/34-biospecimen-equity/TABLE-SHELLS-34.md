# Table and figure shells, topic 34

Column names are the ones the code prints. Cells are empty on purpose. "Combined: A + B" replaces levels too small to show apart. "Not shown
apart" marks a stage too close to its neighbour, or to a count released earlier.

| Table | Title | Rows | Columns |
|---|---|---|---|
| 1 | Gates | G0a, G10p, G0 to G10 | gate, check, result, detail |
| 2 | Diagnosis codes used | every resolved code | cohort, vocabulary, code, name |
| 3 | The cascade | pooled and each disease x S0, S1, S2, S3, S4, L4, P1, P2, P3, P4 | people, pct_of_cohort, pct_of_window_possible |
| 3b | The same steps for everyone with EHR | S0 to S4 | people (nearest 100), percent |
| 4 | Who is in each stage, pooled | every section 4 variable x level | n and % at S0, S3, P1, P4 |
| **5a** | **PRIMARY: window ready against window possible** | judged variables x level | pct_of_denominator, pct_of_subset, difference_points, ci95, ci90, ratio, ratio_ci90, std_difference, std_difference_ci95, se, verdict |
| 5b | Known before the protocol: available against the cohort | as 5a | as 5a |
| 5c | Clinical and EHR-capture variables | as 5a | as 5a without verdict |
| 6a, 6b | Where the shift arises | judged variables x level | one column per step, total_shift_points |
| 7 | Disease by disease | disease x variable x level | as 5a |
| 8 | When the available specimen was collected | cohort x five timing bands | people, pct |
| 8b, 8c | Time at risk | cohort; judged group | years_at_risk_median_iqr, window_ready_per_100_person_years, ci95; 8b also lead_time_years_median_iqr |
| 9 | Is the shift explained by EHR capture or time at risk? | judged variables x level | difference_points, after_capture_weighting, capture_ci95, after_time_at_risk_weighting, time_at_risk_ci95 |
| 10 | Model: window-ready specimen | variable x level | reference, prevalence_ratio, ci95 |
| 11 | Specimen types, repeated collection, overlap | cohort x measure | percent |
| 12 | Sensitivity of the primary result | primary and 20 analyses | pct_ready_of_possible, overall, largest_difference, at, most_extreme_ratio, ratio_at, largest_variable_std_difference |

## Primary table

| Variable | Level | % window possible | % window ready | Difference, points (90% CI) | Ratio (90% CI) | Verdict |
|---|---|---|---|---|---|---|
| Race and ethnicity | Hispanic or Latino | | | | | |
| | White | | | | | |
| | Black or African American | | | | | |
| | Asian | | | | | |
| | Another single category, or more than one (combined) | | | | | |
| Sex assigned at birth | Female; Male | | | | | |
| Age at consent | 18-44; 45-64; 65-74; 75 or over | | | | | |
| Education | five levels | | | | | |
| Household income | three levels | | | | | |
| **Overall** | | | | | | equivalent / departure / inconclusive |

"Not reported" is shown and never judged.

## Figures

1. **From disease cohort to window-ready specimen.** Bars, percent of the disease cohort at each stage; one panel pooled, one per disease.
2. **Window-ready people compared with people for whom a window was possible.** Dots with 90% CI for every level: difference in points on the
   left, ratio on a log scale on the right; limits shaded; hollow marker = not judged; the overall verdict is in the title.
