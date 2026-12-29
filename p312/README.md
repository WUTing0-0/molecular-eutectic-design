# Solvent contrasts and molecular descriptors

Run from the repository root, after the P311 commands in README.md. The programs need pandas and NumPy. Run them on a fresh copy as they regenerate the derived tables.

    python p312/solvents.py
    python p312/paired.py
    python p312/verify.py

Optional graphics use Matplotlib and system fonts. Run `python p312/s10.py`. A suitable CJK font is needed for the Chinese figure. To regenerate descriptors separately, run `python p312/build_descriptors.py <path-to-BigSolDBv2.2.csv>` with RDKit (reference calculation 2026.03.4). The 178 molecules were mapped by full InChIKey. Names refer to the first matching label in the database, with solute entries considered first. Calculated logP is RDKit MolLogP. TPSA uses RDKit CalcTPSA defaults. Donors and acceptors are counts of sites from CalcNumHBD and CalcNumHBA. The density score is TPSA divided by heavy atom count. Molecular representations are nominal neutral structures. Ionization and proton transfer have not been measured by these calculations.

## Derived tables

- matched65.csv gives 358 solvent-specific contrasts for 65 solute, source and temperature groups (12 pairs). To orient the contrasts, multiply the measured log ratio and inferred liquid term by the sign of S. The resulting solid contribution is |S|. Reinforcement has a positive oriented liquid term. Partial compensation places this term strictly between −|S| and zero. The smallest excess over the rank threshold ln(1.1/0.9) can be close to zero.
- cases12.csv lists the higher-solubility member under the selected conditions, the other member, and one illustration per pair. Choose the largest number of shared solvents, then the temperature nearest 298.15 K, then the sorted identifiers. The two solvent examples are the strongest resolved reinforcement and compensation in that group. This display selection is not used to estimate typical effects. Directional labels refer to the matched temperatures and solvents alone.
- responses.csv contains median changes in ln(xC/xB), first over temperatures within a report pair and then over report pairs for each solute pair. Columns for descriptors are C minus B. scores.csv lists the comparisons suggested in design.md. A positive score direction favors greater calculated logP, smaller TPSA per heavy atom, fewer donor sites or greater mass, respectively. An exact descriptor tie is excluded for that score. A zero response does not count as agreement. The bound on the log double difference is twice ln(1.1/0.9). Disjoint subsets are greedy, not optimal.
- The full source panel includes 1,434 pairs. Of these, 1,188 contribute to at least one of the six solvent contrasts. Exclude12 and exclude39 omit every solute and source involved in the indicated groups, including all temperatures. ExcludeTwo omits meglumine and molnupiravir. These are retrospective sensitivity tests, not blind validation.
- paired_controls.csv restricts comparisons to observations sharing the solute pair, reports, temperature, pressure, method class, one alcohol, methyl acetate and ethyl acetate. The assigned numerator has fewer donors. Each contrast is aggregated separately, so differences of medians may differ from the median difference. Omission files repeat the analysis leaving out one solute or one report at a time. The difference column compares directional agreement on alcohol to ethyl acetate versus methyl to ethyl acetate. Repeated compounds and publications induce dependence.

## Attribution

All new CSVs derive from Krasnov et al., [BigSolDB 2.2](https://doi.org/10.5281/zenodo.22648301), via the p310 tables and molecular records. They retain [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include structure normalization, descriptor calculation, matching, log-ratio contrasts, response classification and omission checks. The original creators do not endorse this analysis. Original reports are identified by the DOI fields in matched65.csv, cases12.csv and p310/contrasts.csv.
