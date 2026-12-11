# Group 1: Understanding Instability in DRCMD

**Start with the [Group 1 investigation PDF](reports/Group1_DRCMD_Investigation.pdf) and its [R Markdown source](reports/Group1_DRCMD_Investigation.Rmd).**

This study examines extreme errors in estimation of a marginal causal risk difference when a binary exposure is frequently missing. Only exposure A is missing; covariates X and outcome Y are observed. R = 1 denotes observed exposure. The population missingness rate is 80%, with random realized missingness in each dataset.

## Original simulation comparison

The original study compares **Kennedy ratio GAM**, **Kennedy direct GAM**, **ordinary DRCMD**, and **DRCMD + EEM**. The Kennedy procedures share upstream fits and an influence-function score but estimate the outcome mean through a ratio or a direct regression. The DRCMD variants use the pinned native package procedure, changing only `eem_ind` from `FALSE` to `TRUE`.

Three scenario groups vary [observation heterogeneity](scenarios/01_observation_heterogeneity/README.md), [outcome slope](scenarios/02_outcome_slope/README.md), and [outcome nonlinearity](scenarios/03_nonlinear_outcome/README.md). With n = 500 or 1,000 and 200 attempted datasets per setting, the study contains 16 settings, 3,200 datasets, and 12,800 method records. Comparisons share datasets and outer folds; EEM also reuses the original DRCMD fitting seeds.

See the [four-method report](reports/Kennedy_DRCMD_Simulation_Report.pdf), [replicate records](results/drcmd_eem_v1/comparison/replicates.csv), and [paired comparisons](results/drcmd_eem_v1/comparison/paired_mse.csv). Implementations are in [Kennedy ratio](R/kennedy_ratio.R), [Kennedy direct](R/kennedy_direct.R), [ordinary DRCMD](R/drcmd.R), and the [EEM extension](extensions/drcmd_eem/README.md).

## Sequential diagnostic investigations

The diagnostics reuse original Group 1 datasets at n = 500, with 200 paired datasets per setting. The first investigation uses s = 1, 3, 5; the subsequent investigations use s = 1 and 5.

| Investigation | Scientific question | Materials |
| --- | --- | --- |
| 1. Final-score replacements | How much error is removed by replacing final kappa and/or the conditional mean h of the fitted pseudo-outcome? | [PDF](diagnostics/drcmd_score_replacements/results/DRCMD_Score_Diagnostics.pdf) · [Methods and code](diagnostics/drcmd_score_replacements/README.md) · [Results](diagnostics/drcmd_score_replacements/results/summary.csv) |
| 2. Training weights | Does true kappa during training help beyond correcting final kappa, and what does fitted logistic kappa recover? | [PDF](diagnostics/drcmd_training_weights/results/DRCMD_Training_Weights.pdf) · [Methods and code](diagnostics/drcmd_training_weights/README.md) · [Results](diagnostics/drcmd_training_weights/results/summary.csv) |
| 3. Upstream oracles | With true kappa supplied, is residual error more sensitive to propensity g or outcome regression m? | [PDF](diagnostics/drcmd_upstream_oracles/results/DRCMD_Upstream_Oracles.pdf) · [Methods and code](diagnostics/drcmd_upstream_oracles/README.md) · [Results](diagnostics/drcmd_upstream_oracles/results/summary.csv) |
| 4. Feasible logistic propensity | Does changing only the weighted propensity learner from GAM to fitted main-effects logistic regression improve performance? | [PDF](diagnostics/drcmd_feasible_logistic_g/results/DRCMD_Feasible_Logistic_G.pdf) · [Methods and code](diagnostics/drcmd_feasible_logistic_g/README.md) · [Results](diagnostics/drcmd_feasible_logistic_g/results/summary.csv) |

## Main findings and limitations

At n = 500 and s = 5, the original RMSEs are **7.450, 1.342, 2.575, and 2.581** for Kennedy ratio, Kennedy direct, ordinary DRCMD, and DRCMD + EEM, respectively. EEM does not resolve the instability in this setting.

Replacing final kappa reduces ordinary DRCMD's RMSE to 1.554. Supplying true kappa during training as well reduces it to 1.354; the additional paired MSE change is -0.5814 (Monte Carlo SE 0.4255). From that true-kappa reference, supplying true g reduces RMSE to 0.196, compared with 0.922 when supplying true m.

Returning to the fully estimated procedure, weighted logistic g reduces RMSE from **2.575 to 1.136**. The paired MSE change is -5.3399 (Monte Carlo SE 1.9431), with smaller absolute error in 126/200 datasets. Estimates outside [-1, 1] fall from 33 to 11. The benefit is mainly in the tail: median absolute error changes from 0.244 to 0.234, while the 95th percentile falls from 3.721 to 0.983. [Paired records](diagnostics/drcmd_feasible_logistic_g/results/paired_records.csv) and [row traces](diagnostics/drcmd_feasible_logistic_g/results/row_traces.csv) support these comparisons.

All finite estimates remain in the primary analyses. Heavy tails make RMSE and Monte Carlo uncertainty sensitive to a few datasets; leave-five-out results are diagnostic sensitivities. Oracle replacements are not feasible estimators, and the logistic propensity model is correctly specified for this DGP. Nine nonconverged logistic subfits in two high-heterogeneity replicates are flagged and retained. These finite-sample results establish neither a universal method ranking nor generally valid inference under modified nuisance fitting.

## Reproduce the reports

Run commands from the repository root. The tested environment is **R 4.4.0 Patched (2024-05-22 r86590)**, rmarkdown 2.27, knitr 1.48, ggplot2 3.5.1, patchwork 1.2.0, Pandoc 3.1.13, and **TeX Live 2026 / pdfTeX 1.40.29** (TinyTeX), including `booktabs`, `float`, and `framed`. The tested [TeX package versions](software/texlive_packages.csv) are recorded separately. See [package versions](software/versions.csv) and the [main report's session information](reports/Group1_DRCMD_Investigation_artifacts/session_info.txt).

If these R packages are not installed, [scripts/install.R](scripts/install.R) installs the recorded direct dependencies and vendored DRCMD source:

```bash
Rscript --vanilla scripts/install.R
```

Pandoc and LaTeX must be installed separately. Put the intended TeX installation on `PATH`; the rendering script uses it and does not install missing TeX packages automatically. The shared JHPCE TeX Live 2023 installation lacks `framed` and is insufficient as installed. The recorded versions and session information are not a complete transitive environment lock.

The [rendering script](scripts/render_reports.R) reads saved results and never runs simulations or fits models:

```bash
# Main deliverable
Rscript --vanilla scripts/render_reports.R group1

# Original four-method report and all four diagnostic PDFs, plus Group 1
Rscript --vanilla scripts/render_reports.R all
```

Selections `four-method` and `diagnostics` are also available. Rendering writes PDFs and derived report artifacts. The main report uses [24 CSV inputs](reports/Group1_DRCMD_Investigation_artifacts/input_manifest.csv) and its [helper](reports/Group1_DRCMD_Investigation_support.R), and runs 192 numerical checks. It needs no simulation checkpoints or DRCMD installation. The training-weight diagnostic report additionally reads two retained example RDS files.

## Simulations and archive-dependent validation

The simulation entry point is [run.R](run.R); settings and seeds are retained in the original manifests. The full environment additionally uses SuperLearner 2.0-40, gam 1.22-4, nnls 1.6, and DRCMD 0.1.0 at commit `76dc26abdb921025a2710b2826e96efe9b9df800`.

Full computation proceeds through the original three-method study, EEM, score replacements, training weights, then upstream oracles and feasible logistic g. The linked investigation READMEs describe those workflows. They require the computation archive or a separately configured rebuild workspace: most fitted checkpoints and the full training held-out-prediction CSV are not distributed in the Git tree. Consequently, some `validate.R`, `summarize.R`, and `verify_outputs.R` scripts cannot run from the report inputs alone. Saved validation records document the original computations; report rendering does not rerun those checks.

Source and input fingerprints protect the original study. The [maintenance archive](maintenance/readability_20261203/README.md) is an active dependency of these guards. A fresh resimulation needs an explicit provenance procedure because regenerated serialized checkpoints can have different hashes even when numerical results agree.

The shell submission scripts assume JHPCE's `module load conda_R/4.4`, Slurm, and local resource/node defaults. Adapt these settings on another cluster; report rendering requires neither Slurm nor cluster computation files.

## Attribution

Upstream DRCMD and the saved SuperLearner function snapshots retain their GPL terms. See [third-party notices](software/THIRD_PARTY_NOTICES.md) and the [DRCMD citation](software/drcmd/inst/CITATION). No project-wide license is assigned to the project-authored research code or reports.
