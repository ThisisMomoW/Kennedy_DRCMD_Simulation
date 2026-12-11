# Ordinary DRCMD: paired score-replacement diagnostics

The strongest single replacement is the **true observation probability in the final score**.
At s=1,3,5, baseline RMSE is 0.133, 1.242 and 2.575; true final kappa gives
0.117, 0.370 and 1.554. Exact conditional means of the *fitted* pseudo-outcomes
give 0.124, 0.874 and 1.686. Both replacements give 0.111, 0.305 and 1.159,
compared with all-oracle RMSE 0.104, 0.109 and 0.147. Existing Kennedy direct GAM
RMSE on the same datasets is 0.207, 0.383 and 1.342.

The gain is not uniformly distributed. At s=3, one baseline error supplies 93.0%
of total squared error, and the baseline's five largest errors supply 98.4% of
the net MSE reduction from true final kappa. At s=5, that share is 72.9%, but
true final kappa reduces absolute error in 74.5% of pairs. Excluding the five
largest baseline errors is a diagnostic only: the remaining 195-pair mean MSE
changes for true final kappa are -0.001505, -0.022542 and -1.172781, respectively.
Every finite extreme is included in the primary analysis.

The remaining gap to the all-oracle benchmark and the largest-error diagnostics
point to the **observation-probability and weighted upstream propensity/outcome
fits** as the first pathway to examine. Final-regression approximation also
contributes. Improving final h alone does not repair extreme fitted g and m.
No intervention on upstream observation weights was run, so its ability to repair
g/m remains unverified. These are finite-sample diagnostic results, not evidence
of persistent misspecification or a universal estimator ranking.

## Inputs and comparisons

Scenario 1 only: n=500, s=1,3,5, 80% population exposure missingness, 200 original
attempts per setting. The DGP and population-calibrated intercepts are unchanged.
The true RD is 0.117935793510971. All 600 observed datasets, native folds, seeds,
centering constants and held-out nuisance predictions come from the original
checkpoints. No nuisance model or Kennedy estimator is refitted here.

`functions.R` reconstructs the native `psi_hat_ate` arm-difference score, not the
unused direct-contrast output. It matches every baseline estimate, with maximum
absolute discrepancy 1.78e-15. DRCMD's original package, SL.gam learners, folds,
cutoff and EEM/TMLE-disabled settings are verified in `configuration_checks.csv`.

The comparisons are:

1. Original DRCMD.
2. True kappa in the final score only.
3. Exact E[q_hat | X,Y] using the original fold-specific fitted m/g and true
   P(A=a | X,Y).
4. Both replacements.
5. True kappa, g, m and E[q_true | X,Y] (oracle benchmark).

Existing Kennedy direct GAM is included as context. The exact conditional mean
of q_hat is `m_hat + lambda_true*(Y-m_hat)/g_hat`, using the arm-specific
probabilities. It is distinct from the conditional mean of the true-nuisance
pseudo-outcome. The code checks this identity by summing over binary A.

Versions 1–4 retain the native training centering, estimated g clipping and final
kappa cutoff [0.01,0.99]. True kappa falls inside those limits in all three
settings, so its truncation is inactive. The all-oracle benchmark uses
untruncated true functions and true marginal arm risks for centering. Exact
population enumeration over A,Y,R and quadrature over X recovers the ATE.
Scores and RDs are not clipped, and missing exposures never enter the residual
calculation. The latent full exposure is not used even by the oracle score.

## Reproduction

Run from the project root, within an available compute allocation:

```bash
module load conda_R/4.4
Rscript diagnostics/drcmd_score_replacements/run.R smoke
Rscript diagnostics/drcmd_score_replacements/run.R all
Rscript diagnostics/drcmd_score_replacements/validate.R
Rscript diagnostics/drcmd_score_replacements/summarize.R
Rscript diagnostics/drcmd_score_replacements/render.R
Rscript diagnostics/drcmd_score_replacements/verify_outputs.R
```

Execution is checkpointed. Re-running skips completed diagnostic checkpoints only
when their original input hashes and diagnostic source hashes still match. All
600 datasets are accounted for, with zero inherited fit failures or diagnostic
failures. There are 3,600 estimate/context records and 18 summary rows. All paired
comparisons use 200 finite pairs; a missing original fit would be retained as a
failure rather than replaced.

## Outputs

- [PDF report](results/DRCMD_Score_Diagnostics.pdf) and [HTML report](results/DRCMD_Score_Diagnostics.html).
- `results/replicates.csv`: all attempts, estimates, failures, data/fold hashes,
  original seeds, missingness and observed exposure counts.
- `results/summary.csv`: bias, empirical SD, RMSE and Monte Carlo SEs, finite
  counts, failures, extrema and squared-error concentration.
- `results/paired_mse.csv`: replacement-minus-baseline MSE differences (negative
  favors the replacement), Monte Carlo SEs, paired counts and extreme sensitivity.
- `results/paired_squared_errors.csv`: the individual paired differences.
- `results/fold_diagnostics.csv`: held-out kappa/g raw values and truncation
  summaries, true-function errors, h errors for both targets, score tails and ESS.
- `results/upstream_weights.csv`: native training weight summaries and ESS.
- `results/warnings.csv`: original warning messages with fold/stage/role, including
  unused direct-contrast warnings. Native fitted GAM objects/iteration histories
  were not saved, so no unsupported convergence cause is assigned.
- `results/largest_errors.csv` and `*_individual_scores.csv`: all six estimates and
  every observation's predictions, corrections and score contributions for the
  five largest baseline errors in each setting.
- `results/checkpoints/`: all held-out predictions/scores, original observed data,
  folds, seeds and immutable input/source hashes for further investigation.
- `results/VERIFIED`, `FORMULA_VERIFIED`, `population_checks.csv`,
  `configuration_checks.csv`: reconstruction, oracle and native-configuration checks.
- `results/FINAL_VERIFIED`, `artifact_hashes.csv`: independently recomputed summary
  and paired statistics, all 33 PDF table rows checked against the saved CSVs,
  and original-manifest/source-guard verification.

The original study outputs are untouched. The preceding code-readability audit,
source archives and explicit fingerprint compatibility record are documented in
[the refactor README](../../maintenance/readability_20261203/README.md).
