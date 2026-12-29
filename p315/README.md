# Additional checks for Section S23 and Table S16

source_index.csv identifies all 11 publications used in panel B by title and DOI. A study counts whenever it supplied either curve. A contrast from two publications therefore occurs in both rows. Do not sum the rows for a population total. The numbered references in the manuscript identify the sources discussed individually.

The base release is v1.10.0, DOI 10.5281/zenodo.25752681. The sensitivity analysis and correction are included in v1.11.0. The base release is preserved separately.

Run from the repository root (Python 3 with pandas and NumPy):
```
python p314/replay.py
python p315/paired_review.py
```

The accompanying p314/replay.py supersedes only the binary diagnostic in the archived replay. Terms with absolute value at most 1e-9 are indeterminate. At ID 1098, 30 degrees C, U2 gives no change in either exchange of the liquid model. The count of joint matches is 6 of 38, or 6 of 37 evaluable contrasts. These are the 93-comparison cohort and its 38-comparison intersection with the four-state analysis. The 78 branch triplets form a separate set. No equilibrium predictions or primary dominance counts change.

paired_review.py joins 631 measurements of curve contrasts from p314/contrasts.csv (panel B) to brackets.csv by id and temp. It selects the lower median eligible temperature per id. In representatives.csv, opposed, linear, heat, bounded, both correspond to the five count columns in Table S16. Same and strict denote its nested subsets. omissions.csv excludes the indicated paper on either side. In matched.csv, class4 and class_obs take -1 for compensation, +1 for reinforcement, 0 for indeterminate. They use different scales.

bracket_builder.py documents the optional source-level reconstruction. Source tables are not included. Inputs are audit.csv (A, B, xA, observed_K, source, branch, envelope, eligible), F1_fusion.csv, normalized text of ref 86 Tables S1 and S2, p314/contrasts.csv and output file brackets.csv. The two analyses above run using the distributed derived files alone.
