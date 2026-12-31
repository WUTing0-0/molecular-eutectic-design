# Molecular eutectic design

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25826761.svg)](https://doi.org/10.5281/zenodo.25826761)

Wu, T. (2026). *Molecular eutectic design: Molecular partner selection and liquid-range analysis* (v1.16.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25826761

## Current release

Run python -m pip install -r requirements.txt and python p394/replay.py from the extracted root. See [p394](p394/README.md) for the 60,336-state replay, boundary checks, plotting dependencies and exclusions. This is a statistical archive of derived decisions, not a raw-data release or an end-to-end model distribution. The older analyses below retain their original cohorts and figure numbering.

## Prior statistical replay (v1.15.0)

Use Python with assertions enabled. Install requirements.txt in a clean environment. Run these 41 commands from the repository root.

    python p292/replay.py
    python p294/replay_checks.py
    python p294/solvent.py
    python p298/limits.py
    python p298/replay.py
    python p298/verify_tables.py
    python p299/paired_replay.py
    python p300/replay.py
    python p306/containment.py
    python p306/saturation_extension/check.py
    python p306/extension/replay.py
    python p306/review305/replay.py
    python p306/review305/crossgrid.py
    python p306/mechanism.py
    python paired_checks.py
    python p308/replay.py
    python verify_series.py
    python p309_checks.py
    python p310/recheck.py
    python p310/activity.py
    python p311/audit.py
    python p311/S15_check.py
    python p311/strength.py
    python p312/solvents.py
    python p312/paired.py
    python p312/verify.py
    python p313/manuscript_check.py
    python p314/replay.py
    python p315/paired_review.py
    python p316/audit.py
    python boundary_test.py
    python scope_checks.py
    python independent_checks.py
    python temp_filter.py
    python resolution.py
    python thermal_review.py
    python followup.py
    python branch_check.py
    python threshold_replay.py
    python agreement.py
    python external_check.py

Version 1.15.0 incorporates [Sections S25 and S26](FOLLOWUP.md) and the [matched comparison audit](EXTENSION.md). The updated thermal analysis retains 4 of the original 9 comparisons under the wider input margins after adding ref 16. Use followup.py and branch_check.py for the updated numbers and threshold_replay.py for Figure 4D. The two final scripts distinguish experimental ordering from model attribution and check additional fixed-partner examples.

The earlier version 1.14.0 adds the sign audit and a [thermal reference analysis](p321/README.md). The 9 cases from the original common perturbations are a selected subset. Substituting published thermal inputs and including the original bounds retains 7. Applying additional margins to every input set retains 5, with one comparison outside temperature coverage. All five positive temperature points in the fixed 11-point calorimetry control share one acid substitution. Restoring all salicylic acid fusion pairs leaves none. These sensitivity analyses do not supply additional experimental replicates.

Version 1.13.0 adds [robustness and external controls](p319/README.md). Reproduce the midpoint, source and temperature-span checks, then assess three acid substitutions with lovastatin and seven aqueous solutes with independently measured water activities. These external series do not change the original cohort sizes.

Version 1.12.0 adds a [partial compensation analysis and a same-scale endpoint test](p317/README.md). Nine of 78 branch comparisons preserve saturation order while showing partial compensation across the tested bounds. In a separate set the three models jointly reproduce the inferred sign in 7 of 38 comparisons. The two tests have different samples. See Fig4C.csv, endpoint_replay.csv and the optional figure scripts in p317/.

Version 1.11.0 adds [branch sensitivity checks](p315/README.md) and [sign and source audits](p316/README.md). A zero term makes one cross-scale classification indeterminate. The three models agree with the inferred signs in 6 of 37 classifiable contrasts. Correcting 699 floating-point ties leaves the reported temperature comparison unchanged. See the individual protocols for inputs and limits.

Version 1.10.0 adds the manuscript audit and a test of both liquidus limits before and after replacement. See the [paired-branch protocol and sources](p314/README.md). The temperature grids are repeated measurements on the same systems. The nominal signs and the sensitivity tests answer different questions.

Version 1.9.0 adds a joint sensitivity audit, the distinction between changes in solubility order and in liquid contribution, and matched solvent contrasts with molecular descriptors. The saturation tests evaluate signs inferred from measurements. They do not identify a causal functional group. See [P311 checks and plots](p311/README.md) and [P312 analysis](p312/README.md). The scripts regenerate derived tables in place. Use a fresh extraction to reproduce them.

Version 1.8.0 adds overlap and sensitivity checks, cinnamate contrasts, and separate tests of solvent dependence using 1,434 solute pairs at saturation and chromatographic data at infinite dilution. See [source notes and optional reconstructions](p310/README.md).

Version 1.7.0 adds stratified checks of published boundary estimates and independent tests of solvent effects at saturation and at infinite dilution. See [definitions and primary source keys](p308/README.md).

Version 1.6.0 adds a solvent test that requires no fusion enthalpy, source-overlap checks, interval containment, saturation contrasts and temperature-dependent ranking diagnostics. See [reproduction notes and attribution](p306/README.md). The BigSolDB-derived portions retain CC BY 4.0.

Version 1.5.0 adds a threshold-free paired analysis across temperature regimes and a solvent-contrast check for phenolic O-methylation. [Definitions and provenance](p300/README.md). See NOTICE.md. Derived-data checks do not refit activity models or reproduce primary laboratory measurements. Earlier instructions below describe prior releases.

## Version 1.4.0

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25738157.svg)](https://doi.org/10.5281/zenodo.25738157)

Wu, T. (2026). *Molecular eutectic design: Molecular partner selection and liquid-range analysis* (v1.4.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25738157

**v1.4.0** corrects the structural screen and adds the 801-task formulation checks. Start with the pinned requirements and run the following in addition to the three commands below.

    python p298/limits.py
    python p298/replay.py
    python p298/verify_tables.py

See [correction, inputs and scope](p298/README.md). For current manuscript statistics use p292, p294 and p298 as described here. The top-level scripts and updated/ retain historical results only.

## Previous version

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25724765.svg)](https://doi.org/10.5281/zenodo.25724765)

Wu, T. (2026). *Molecular eutectic design: Molecular partner selection and liquid-range analysis* (v1.3.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25724765

**v1.3.0** — Use the pinned requirements and run the following from the repository root (without Python optimization).

    python p292/replay.py
    python p294/replay_checks.py
    python p294/solvent.py

The second command checks repeated sources, equal weighting, selection rules and cutoff sensitivity. The third checks a separate phenolic O-methylation example. See [inputs and definitions](p294/README.txt) and [scope](NOTICE.md). These commands reproduce derived statistics, not raw experimental extraction or model training.

## Earlier release

Wu, T. (2026). *Molecular eutectic design: Molecular partner selection and liquid-range analysis* (v1.2.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.25724367

**v1.2.0 | P292** — Run **python p292/replay.py** for paired-window, four-state and temperature-dependent selection statistics. See [definitions and limits](p292/README.md). Cite Ting Wu, Molecular eutectic design, [v1.2.0](https://github.com/WUTing0-0/molecular-eutectic-design/tree/v1.2.0).

## Historical analyses

Reproducibility companion for *When Can Melting Properties Guide Partner Selection in Binary Liquid Mixtures?*

**[v1.1.0 (P184)](https://doi.org/10.5281/zenodo.25612323)** adds a fixed-component bootstrap, structural contrasts and paired recommendation checks. The single command below first rebuilds the original results and then produces the current figures in `results/P184/`. These results refer to P184 only. The [original v1.0.0](https://doi.org/10.5281/zenodo.25591379) remains available.

Hold component A fixed, replace B with C and ask which mixture has the larger liquidus-defined composition range at the operating temperature. This repository contains the portable paper analysis, frozen intermediate results, figure source data and a small thermodynamics module.

## Run locally

Use Python 3.12 in a fresh environment. After downloading and unpacking the [versioned ZIP](https://github.com/WUTing0-0/molecular-eutectic-design/archive/refs/tags/v1.1.0.zip), open a terminal inside the extracted directory.

Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m unittest
.\.venv\Scripts\python.exe reproduce.py
```

Linux and macOS

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m unittest
.venv/bin/python reproduce.py
```

The analysis runs offline on CPU after dependency installation. No account, external model, GPU or local project directory is required. Output goes to `results/` alongside the script. A failed checksum or numerical audit stops the run. Figure typography can differ across platforms.

## Outputs

| Output | Content |
|---|---|
| Table1.csv | Selection of a cutoff after excluding shared molecules and publications, partner bootstrap, coverage subsets |
| Table2.csv | Five routing rules, scores and numbers of routed conditions |
| Table3.csv | Four strategies, loss, high-loss counts and median of archived benchmark times |
| Figure1–Figure5, TOC | PDF and PNG graphics |
| contributions.csv | Counterfactual boundary decomposition with both exchange orders |
| decisions.csv | Per-comparison choices and cutoffs |

The main analysis contains 11,322 comparisons across nine temperatures. The 3,054 measured contrasts with absolute width change at least 0.05 yield scores of 91.55% for saturation, 93.83% for full modified UNIFAC 2.0, 94.55% for resolving ties and 94.76% for overlapping uncertainty ranges. Ties receive half credit. Loss is evaluated across all conditions. Repeated temperatures share experimental curves.

## Scope

The code recalculates the ideal ranking and stress intervals from dimensionless solid references, reselects cutoffs, scores strategies, decomposes computed edges, checks external solubility rankings and rebuilds the main tables and graphics. The archived runs supply physical model outputs, experimental contrasts, stress counts and timings. The run does not refit HANNA, generate COSMO surfaces, infer U2 parameters, rerun the large physical benchmark or reconstruct the source XML database. Its elapsed time is unrelated to the reported benchmark times.

`equilibrium.py` provides independent building blocks for new inputs, including solid references, saturation ranges, SLE crossings and a discrete stability hull for a supplied liquid free energy. See `test_equilibrium.py`. A liquidus interval alone cannot establish liquid miscibility, long-term stability or DES formation.

[Data dictionary and provenance](DATA.md) · [Rights and third-party sources](NOTICE.md)

## 中文说明

在解压目录运行上面的命令即可生成原始结果及新版图表，修订稿对应 results/P184 文件夹。程序会校验数据文件并核查关键数字。输入包含冻结的物理模型输出和实验曲线派生量。运行不需要原项目硬盘、服务器或商业软件。重新生成第三方模型输出或从原始文献重建数据集需要另行取得相应资源。
