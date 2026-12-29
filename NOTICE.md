# Source and rights notes

This repository is provided for research reproduction. Copyright in original project code and derived tables remains with the respective authors. No blanket open-source or third-party data license is asserted. Contact the repository owner for permissions beyond reproduction. The terms attached to individual source materials remain applicable.

## Public inputs and attribution

- Figure 1 liquidus coordinates for menthol and cyclohexanecarboxylic acid are adapted from [Alhadid, Mokrushina and Minceva, Molecules 2020, 25, 1077](https://doi.org/10.3390/molecules25051077), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The extract uses the menthol axis and kelvin. Lines and crossings are interpolations. The registry fusion inputs are the study baseline.
- The empirical analysis uses thermophysical observations reported by the papers identified in the DOI columns and indexed through [NIST ThermoML](https://www.nist.gov/mml/acmd/trc/thermoml). Source documents, bulk XML, publisher spreadsheets and original full phase tables are excluded. The release includes derived contrasts, computed intermediates and selected figure coordinates.
- Figure 5 uses interpolated values derived from [Daneshfar et al.](https://doi.org/10.1016/j.fluid.2011.09.033) and width differences calculated from [Del Barrio et al.](https://doi.org/10.1016/j.tca.2015.12.010). The comparison L-malic acid study is [Kai et al.](https://doi.org/10.1016/j.fluid.2013.10.011). The source papers retain their respective rights.

## Model boundaries

- [Modified UNIFAC 2.0](https://doi.org/10.1021/acs.iecr.5c00077) supplies the U2 predictions. The publisher supplements checked on Figshare, including [s005](https://doi.org/10.1021/acs.iecr.5c00077.s005), carry [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). This release omits their parameter files, software and group definitions. Review supplement-specific terms before regeneration or commercial use.
- [HANNA](https://github.com/marco-hoffmann/HANNA) lists an MIT license. No third-party code, weights or pretrained molecular encoders are bundled. See the [model paper](https://doi.org/10.1038/s41467-026-71430-y) and check separate asset terms before using them.
- [COSMO-SAC](https://doi.org/10.1021/ie001047w) contributes modeled edge positions. The local NIST reference implementation carries a permissive notice. This does not establish rights to redistribute quantum surfaces, structure libraries or proprietary tools. All are excluded.
- Python packages are installed separately with their own licenses. This archive contains no unpublished manuscript, correspondence, credentials or raw laboratory notebook.

For the physical calculations from scratch, obtain source records under their terms, reconstruct the pure-component register with transition corrections, reproduce molecular mapping and model versions, and generate liquidus profiles and counterfactual boundaries. The public numerical contract starts after these steps. No endorsement by any original source is implied.

## Additional derived records in v1.1.0

The P184 subset contains computed shifts, equilibrium-model predictions, comparative decisions, uncertainty scenarios and bibliographic identifiers. Consult the DOI fields in updated/sources.csv and the screening records for underlying measurements. Values are processed contrasts across partners or model outputs. The previous Figure 5 is now Figure S1. We excluded the individual fusion registry, digitized source tables, model weights, group parameters, input geometries, surfaces, and manuscript files from the additions. These exclusions also apply to material used to generate additional COSMO-SAC predictions. This update grants no new license to third-party material. The permissions stated above continue to apply.

## v1.3.0

The p294 additions contain author analysis scripts, processed comparisons and calculated contrasts only. See p294/README.txt for source attribution, identifiers and limitations. The original research reproduction terms above continue to apply. This version excludes third-party publication files and raw measurement tables.

## Version 1.4.0

The p298 folder contains derived structural and formulation comparisons and statistical replay. The same research reproduction terms apply. See [data dictionary and correction history](p298/README.md).

## Version 1.5.0

The p299 folder adds a derived classification of ties and paired statistical checks. The p300 folder provides derived log contrasts, calculated bounds, provenance and analysis code. See [source links](p300/README.md). These additions follow the same research reproduction terms. No article, raw measurement table, restricted model resource or new license to third-party content is included.

## Version 1.6.0

The additions in p306 contain author analyses and processed comparisons. The research reproduction terms above apply to the author materials. The BigSolDB-derived portions of p306/extension/data.csv and p306/xrd.csv retain [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [source attribution, modifications and scope](p306/README.md). No publication PDF, raw experimental table, or model weights are included.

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

## Version 1.12.0

The new scripts, bounds and endpoint summaries follow the research reproduction terms above. The tables contain derived comparisons, component identifiers and model outcomes. The numerical inputs were already summarized in p292 and p315. Source DOIs are given in Fig4C.csv and p315/source_index.csv. Graphical abstract limits are interpolations of Abranches et al., https://doi.org/10.1021/acs.jpcb.0c02386. No publication PDFs, original phase tables, third-party model parameters or weights are included. BigSolDB 2.2 derivatives retain their attribution and license. No change to the terms of earlier versions is intended.


## Version 1.13.0

The project terms apply to the added analysis code and original derived checks. The adapted measurement inputs in independent_checks.py retain the terms of their sources. See p319/README.md for titles, authors, tables, rounding and other changes. Araya-Sibaja et al. https://doi.org/10.3390/pharmaceutics11030112 (CC BY 4.0 https://creativecommons.org/licenses/by/4.0/), Ganbavale et al. https://doi.org/10.5194/acp-14-9993-2014 (CC BY 3.0 https://creativecommons.org/licenses/by/3.0/), and numerical fusion references from NIST SRD 69 https://doi.org/10.18434/T4D303. No endorsement is implied. No article PDFs are distributed.

## Version 1.14.0

The project terms cover the original code and derived sensitivity results. Sources of numerical parameters and the scope of each comparison are listed in p321/README.md. The published thermophysical constants used for these calculations remain attributable to their respective authors. NIST SRD 69 and ThermoML are cited as numerical references. No new literature tables, copyrighted figures, article PDFs or software weights are redistributed. Existing source-specific conditions remain in force.


## Version 1.15.0

Original analysis scripts and derived comparisons use the project terms. FOLLOWUP.md and EXTENSION.md give article, thesis and ThermoML attributions and explain transformations. No source PDFs, XML archives, third-party image files or model weights are included in this update. Existing third-party terms continue to apply.
