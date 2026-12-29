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

## P184 revised paper

Files in updated/ are checked against their own SHA256SUMS. The legacy Figure 5 corresponds to S1. Revised figures 1, 4, 5, S2 and S3 are assembled by updated_figures.py after reproduce.py. Figures 2, 3 and S1 use the archived renderer. Figure labels and selected annotations include fixed reported summaries. Run updated/P184verify.py for the numerical checks. Use plain Python without -O.

- P168all and P182clip supply source-specific changes (obs), alternative melting temperatures (T0,T1 in K), ideal saturation differences (Sat), predicted differences (u2) and measured-span versus full-axis checks. The orientated gain favors the lower-melting partner when positive.
- P175offers indexes the recommendation by fixed component a, temperature T and pool. C uses the common interval, Rank the learned ordering. Filter by issue then known before counting validated. Selection begins from frozen choices. P177cross and P177paired are regenerated in results/P184.
- P181abs stores four-state root predictions and measured mole-fraction differences. A is fixed, B changes to C. same=1 means the saturating species remains fixed. H, S and U denote HANNA, COSMO-SAC and modified UNIFAC 2.0. src0 and src1 identify fusion sources. P181stress varies the reference inputs. The scenarios reuse measurements.
- sources.csv links the directed branch comparisons to their papers. Direct uses matching temperatures. Expanded includes interpolated data and overlaps direct. P181transfer uses reference observations, separate from absolute prediction. P183 files report the model-specific and matched statistics, the 50 °C comparison and the three nitrile series. The predictions do not certify miscibility.
- The P184 archive starts from derived endpoints. It does not distribute source property compilations or reconstruct upstream quantum calculations and learned models.

## Version 1.4.0

The p298 folder contains derived structural and formulation comparisons and statistical replay. The same research reproduction terms apply. See [data dictionary and correction history](p298/README.md).

## Version 1.7.0 additions
The additional analysis scripts and derived contrasts in p308 and the stratified checks in the root follow the existing terms above. See p308/README.md for provenance. Source papers, raw curves, parameter files and third-party software are excluded. Cite the underlying measurements by DOI.

## Version 1.8.0 additions
The project terms apply to the new analysis code. The BigSolDB 2.2 derivatives in p310/contrasts.csv and p310/features.csv retain CC BY 4.0. See [attribution, source DOIs and modifications](p310/README.md). The other additions give author calculations or source identifiers. Original publications, unprocessed measurements and third-party software are excluded.

## Additions in version 1.9.0
The project terms apply to the new analysis and plotting code and to the derived window evaluations. The saturation-derived tables in p311 and p312, including molecular descriptors and study identifiers derived from BigSolDB 2.2, retain CC BY 4.0. See p310/README.md, p311/README.md and p312/README.md for source links, attribution, changes and limitations. No original publication tables, unpublished measurements, model weights or journal PDFs are included in these additions.

## Additions in version 1.10.0
The project notice covers the P313 and P314 scripts and original derived analyses. See p314/README.md and the row-level DOI columns for the sources and transformations. The new files omit original measurement tables, journal PDFs, protected parameter files and model weights. The pre-existing third-party attributions and terms are unchanged.

## Additions in version 1.11.0
The project terms cover the new analysis code, derived displacement estimates, bracket tests and sign diagnostics. See p315/README.md, p315/source_index.csv, p316/README.md and p316/omitted_sources.csv for provenance, changes and exclusions. Earlier third-party terms and attributions are unchanged. No journal PDFs, original measurement tables, proprietary parameters or model weights are added.
