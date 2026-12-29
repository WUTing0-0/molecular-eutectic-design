# Saturation contrasts and liquidus endpoints

Run `python boundary_test.py` from the repository root after the preceding README checks. This is the 31st check. It uses only NumPy, pandas and the previously archived inputs. It writes Fig4C.csv and endpoint_replay.csv at the top level. No article downloads, model weights or retraining are required. All source papers retain their rights. See NOTICE.md and the source index in p315.

## A. Bounds on partial compensation

The 78 assigned branch comparisons in p315/representatives.csv reuse 33 measured curves. We analyze one eligible temperature per comparison. See p315/README.md for the choice of temperature, interpolation bounds and sensitivity scenarios. The solid reference difference is S = b(C) − b(B). At saturation r = ln[(1 − L1)/(1 − L0)] on the mole fraction axis of the common component A. For fixed species and crystal assignments the liquid contribution is inferred as q = r − S. These are log activity terms. The data do not measure q independently.

Use the four endpoint quotients of the r and S ranges to bound r/S, only when S excludes zero. The output contains the 12 comparisons with persistent opposition after heat capacity perturbation. Nine have 0 < r/S < 1 throughout (partial compensation), including six without flagged fusion inputs. For the other three, the measured order is unresolved over the bounds. These ranges are sensitivity bounds. The nine comparisons involve just four fixed partners and only one passes the most restrictive source and input check.

Fig4C.csv provides plot position, source comparison id, temperature in degrees Celsius, component InChIKeys, DOI for each source, nominal log contrast and terms, ratio and bounds, and flags. The flag strict follows the last row of Table S16. The flag filled marks a flagged partner input.

## B. Comparison on a common scale

Use p315/matched.csv and the lower boundaries in p292/states.csv. This separate set of 38 comparisons (31 curve pairs) is drawn from the 93 with four interior crossings. Each contributes three model rows, uniquely identified by id, temp, model. Only ten comparisons have the expected component labels at all four crossings (tag). The nominal test uses the same S for observations and predictions.

* r_data = S + q and r_model = ln[(1 − u11)/(1 − u00)]. Both use the saturation mole fractions of the replaced components.
* q_model = r_model − S. Its error equals the error in r. The same_sign flag compares q_model with q. The tolerance is 1e-9. The three models jointly agree with the inferred sign in 7/38 and in 1/10 with all labels. A shared error in S can affect both signs.
* The original match flag compares a four-state displacement classification with the saturation classification. One U2 increment is zero, leaving 6/37 joint matches on that different test. Neither fraction estimates a general accuracy for new molecules.
* abs_error is the absolute error in r. reference_error uses S alone. Model names U2, HANNA and SAC denote modified UNIFAC 2.0, frozen HANNA and COSMO-SAC.

## Optional artwork

Run `python p317/plot4.py` for Figure 4 and `python p317/toc.py` or `python p317/toc_cn.py` for the two graphical abstracts. Output is written to the working directory. These optional scripts require Matplotlib, Pillow, RDKit and fonts with the relevant glyphs (Times New Roman and Microsoft YaHei in the manuscript). They are separate from the 31 checks. F4_weights.csv provides family-level statistics. anchors.csv provides per-component model frequencies in the matched analysis. The structures in panel A illustrate edits. The graphical abstract uses interpolated intervals from the phase diagrams identified by reference 23 (https://doi.org/10.1021/acs.jpcb.0c02386) in the manuscript and the source checks in the Supporting Information.
