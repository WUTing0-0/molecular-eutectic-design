# Data dictionary

All CSVs use UTF-8. Unless noted, temperatures are °C, compositions and widths are mole fractions, and contrasts use the new minus the original partner. The partition unit is the source-specific substitution, indexed by id. A repeated id at several temperatures is a single substitution. InChIKeys identify molecules. DOI strings identify experimental sources. SHA256SUMS covers all input CSVs.

| File | Rows | Definition |
|---|---:|---|
| coverage | 13,617 | Experimental contrasts and common four-profile eligibility |
| ranking | 11,322 | One row per substitution and temperature. fixed, B and C identify molecules. doi1 and doi2 identify the two curves. obs is the difference in interpolated lengths below the isotherm on the shared measured span. u2 is the calculated difference on the sampling grid. Sat and stress bounds are frozen checks. gap denotes maximum composition spacing. common requires all four profiles |
| reference | 1,314 | Per molecule and temperature, log saturation reference and four corner values. First low/high index shifts melting temperature by −2/+2 K. Second scales fusion enthalpy by 0.9/1.1. Transition terms remain fixed |
| edges | 2,664 | Low-A and high-A crossings resolved for three models. uij uses solid reference i and activity function j with 0 for original and 1 for substituted. id and temp refer to the boundary study |
| stress | 657 | Counts per substituted-side case under base, alternative input and uniform stress scenarios. lost indicates missing boundaries. allDom and allStrong require both orders and all models across all scenarios |
| external | 1,371 | Resolved external soluble-branch comparisons for 13 solutes absent from the original experimental pool. obs and sle denote experimental and predicted changes. exact means both measured at target temperature. gap is absolute log activity mismatch |
| timings | 108 | Three warm runs by temperature and method. calls are deduplicated model calls. Table 3 sums times across temperatures before taking the median |
| sugars | 167 | Matched sugar-alcohol profiles at 5 °C steps. Use method-specific melting temperatures with calorimetric enthalpies. DTA and infrared series overlap |
| edits | 64 | Chemical substitution codes and mean modeled change in longest stable interval |
| edge_counts | 5 | Eligible and solid-dominant counts per edit family |
| menthol, fusion | 9, 1 | Figure 1 composition grid, liquidus temperatures and registry inputs for the ideal curve. K and J/mol |
| malic | 5 | Figure 5 interpolated malic acid solubilities at 40 °C and computed roots |

## Algorithm

For each held-out record, exclude every record with any shared molecule or either DOI. Select the highest number of direction credits within the remaining informative records, resolving equal scores by the order 0.05, 0.02, 0.10. Apply the selected threshold to all nine conditions for the held-out record. This partition addresses cutoff choice only. Upstream model training exposure is unknown.

For numerical ties use a tolerance of 1e-8. The overlap rule compares the extreme capped saturation compositions for the two partners. Incorrect choices lose the absolute observed difference, ties lose half, and correct decisions lose zero. Resample retained components as clusters 5,000 times for Table 1. The effective number of independent sources is much smaller than the row count.

The width evaluated against measured profiles is a sum over the common sampled range. The computational library uses the longest continuous stable span. The external solubility check evaluates one crossing only. Do not pool these outcomes.
