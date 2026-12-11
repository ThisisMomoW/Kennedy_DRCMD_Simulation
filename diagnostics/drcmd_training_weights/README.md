# DRCMD training-weight follow-up

At s=5, true training weights reduce RMSE from 1.554 (true final kappa only, B)
to 1.354 (C). The paired MSE change is -0.5814, MCSE 0.4255; 52% of pairs improve
in absolute error, and the five largest original A errors supply 88.4% of the net
change. The logistic version D has RMSE 2.314, versus A's 2.575: D minus A is
-1.2743 (MCSE 1.3650), and D minus C is +3.5217 (MCSE 1.7131). Thus D recovers
only part of the observed improvement, with substantial Monte Carlo uncertainty.
At s=1, changing training weights beyond correcting the final score makes little
difference (C minus B -0.0002223, MCSE 0.0003924).

All 400 original datasets are accounted for, with 200/200 finite fits per version
and setting and no fitting failures. True weights reduce central-propensity
boundary hits at s=5 from 629/75,517 to 432/75,517; D has 673/75,517. In e05_r0087,
row 272 remains unstable: the RD contribution changes from -18.481 (A) to -9.871
(B), -4.118 (C) and -16.462 (D). Even C's fitted g1 is only 0.0202 versus true
0.4869. Correcting observation weights helps some extremes but does not eliminate
downstream finite-sample instability.

Read the [PDF report](results/DRCMD_Training_Weights.pdf) or
[HTML report](results/DRCMD_Training_Weights.html).

This paired diagnostic uses the original Scenario 1 datasets at n=500, s=1 and
s=5: 200 attempts per setting, 80% population missingness, true risk difference
0.117935793510971. It extends [the final-score diagnostic](../drcmd_score_replacements/README.md).
Original study outputs and package files are unchanged; all changes remain local.

| Version | Kappa for upstream fitting | Kappa for final scoring |
|---|---|---|
| A | Original fitted GAM | Original fitted GAM |
| B | Original fitted GAM | True DGP probability |
| C | True DGP probability | True DGP probability |
| D | Logistic GLM fitted on outer training data | Same fitted GLM |

D uses `glm(R ~ X1 + Y, family=binomial(link="logit"))`. All coefficients,
including the intercept, are estimated within each outer training fold. Its
functional form is correct for this DGP. The propensity, outcome and ordinary
pseudo-outcome regressions retain SL.gam for every version. C is an oracle
observation-probability diagnostic, not a feasible estimator.

## Native sequence and adaptation

The inspected source matches the loaded official commit
`76dc26abdb921025a2710b2826e96efe9b9df800`; versions and actual library paths are in
`results/software.csv`. The relevant package source locations are:

| Step | Source | Behavior retained |
|---|---|---|
| Fit and truncate kappa | `software/drcmd/R/nuis.R:39` (`get_nuisance_ests`) | Predict all rows from the outer training fold; truncate to [0.01,0.99] |
| Fit outcome | `software/drcmd/R/nuis.R:97` (`est_m_a`) | Binomial GAM on X1,X2,A, weights R/kappa on training rows |
| Fit propensity | `software/drcmd/R/nuis.R:165` (`est_g`) | Binomial GAM on X1,X2, weights R/kappa, then truncate predictions |
| Center pseudo-outcomes | `software/drcmd/R/drcmd.R:558` (`get_phi_hat`) | Arm plugin is mean predicted m over all outer training rows because X is fully observed |
| Fit ordinary h | `software/drcmd/R/nuis.R:354` (`est_varphi`) | Gaussian GAMs on X1,X2,Y; weights R; centered training pseudo-responses |
| Final score | `software/drcmd/R/drcmd.R:600` (`est_psi`) | Native centered score, final R/kappa, then arm difference `psi_hat_ate` |
| Internal CV | `software/drcmd/R/utils.R:438` (`binary_cv_control`) | Original weighted-class split construction; unchanged V=5 |

The outcome fit is one model with A as a predictor, followed by predictions at
A=0/1. The h regressions use R, not R/kappa, so changing kappa affects them through
the newly fitted g/m, pseudo-outcomes and centering constants. Kappa is not refitted
inside each downstream learner's internal CV: the native algorithm uses weights
constructed in the outer training fold. No extra splitting is introduced here.

`functions.R` temporarily replaces only the return of `est_kappa` in the running
R process and calls the exported `drcmd::drcmd()` with the original arguments.
The namespace binding is restored after each call; installed files are untouched.
This is an explicitly labeled diagnostic adapter, not a new official package API.
For C/D, the original kappa fit still runs but its predictions are discarded.
That replay preserves RNG consumption and permits exact matching of downstream
internal splits. Its warnings are marked `unused_native_kappa_rng_replay`.
Those unused predictions cannot enter C/D's observation weights or final scores.

Every dataset gets one native A verification replay to recover the original inner
splits, which were not stored as row indices in the original study. Its estimates,
SEs, interval endpoints, raw nuisance predictions and outer folds are checked
against the saved fit. The reported A/B estimates remain their original saved
values. C/D reuse the original fitting seed and must match all 30 inner partitions
and the final RNG state for successful fits. Their raw predictions, training
weights, centering and scores are verified against the returned package quantities.

The package uses `gam::gam` via `SuperLearner::SL.gam`, `deg.gam=2`, `cts.num=4`,
logit/binomial for probabilities and Gaussian for h; the wrapper sets maximum
IRLS and backfitting iterations to 50. Outer k=5, internal cv_folds=5,
cutoff=0.01, eem_ind=FALSE and tml=FALSE are unchanged. No risk, score or final
estimate is clipped. Missing exposure corrections use observed labels only.

## Reproduce from the project root

```bash
module load conda_R/4.4
Rscript diagnostics/drcmd_training_weights/run.R smoke
Rscript diagnostics/drcmd_training_weights/validate.R
bash diagnostics/drcmd_training_weights/submit.sh
# Once all 40 tasks finish:
Rscript diagnostics/drcmd_training_weights/validate.R all
Rscript diagnostics/drcmd_training_weights/summarize.R
Rscript diagnostics/drcmd_training_weights/render.R
Rscript diagnostics/drcmd_training_weights/verify_outputs.R
```

Alternatively, run `Rscript diagnostics/drcmd_training_weights/run.R all` inside
an adequate compute allocation. A task is ten datasets. Completed versions and
datasets are skipped only when their source and original input hashes match.
Interrupted execution resumes the same data/seed; failed fitted estimators are
saved and are not silently retried. The submitted array is 37917850; see
`results/logs/` and `results/execution.csv` for the execution record.

## Outputs and interpretation conventions

- `results/DRCMD_Training_Weights.pdf`, `.html`: short English report;
  `report.Rmd` reads saved results and does not run fits.
- `results/replicates.csv`: all 1,600 version records, estimates, failures,
  original seeds, hashes, runtime and missing share.
- `results/summary.csv`: bias, empirical SD, RMSE, MCSEs and successful/attempted counts.
- `results/paired_mse.csv`: C minus B, D minus A, D minus C, paired denominators,
  MCSEs, smaller-error proportions and extreme-error concentration.
- `results/propensity.csv`: boundary numerator and eligible held-out denominator
  for true g1 in [0.4,0.6], among successful fits, plus propensity MSE.
- `results/ess.csv`, `training_weights.csv`: summary and fold-level upstream ESS,
  observed counts, maximum weight and kappa truncation counts.
- `results/row_272.csv`: A–D table for e05_r0087, fold 5, row 272, including
  uncentered h1 and the row's RD-score contribution divided by 500.
- `results/held_out_predictions.csv`, `baseline_top5_individual_scores.csv`:
  raw/clipped predictions, pseudo-outcomes, centering constants and scores.
- `results/warnings.csv`, `convergence.csv`, `logistic.csv`: model warnings with
  fold/stage/role, available GAM convergence fields, and all GLM coefficients.
  Missing native convergence fields are recorded as unavailable.
- `results/checkpoints/`: per-version native fits/audits, actual inner/outer
  splits, checkpoints and source/input hashes. Fits A are validation replays.
- `results/validation.csv`, `VERIFIED`, `FINAL_VERIFIED`: numerical/source checks.

Paired differences are the first version's squared error minus the second's;
negative favors the first. Bias and RMSE include every finite estimate. The same
five largest original A errors are selected separately for each s and used in
every comparison. Their signed share of the MSE change can exceed one or be
negative; leave-five-out results are diagnostic only. This analysis assesses
training-weight changes jointly with their downstream refitting, not individual
causal contributions of g, m and h.
