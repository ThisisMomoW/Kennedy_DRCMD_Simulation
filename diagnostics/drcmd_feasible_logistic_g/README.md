# Feasible DRCMD propensity-learner comparison

Run from the repository root. This diagnostic reuses the original Scenario 1
datasets at n = 500 and s = 1 or 5: 200 attempts per setting, with 80% population
exposure missingness and true RD 0.117935793510971. The original results stay intact.

## The two feasible procedures

- `baseline`: original ordinary DRCMD with `SL.gam` for every nuisance role.
- `logistic_g`: change only g to the main-effects binomial logit regression
  `A ~ X1 + X2`. Use observed exposure rows and weights `1 / fitted kappa`.

The installed DRCMD 0.1.0 commit is
`76dc26abdb921025a2710b2826e96efe9b9df800`. Both use `k=5`, `cv_folds=5`,
`cutoff=0.01`, `eem_ind=FALSE`, `tml=FALSE`, and `parallel=FALSE`.
The output is the native arm difference `psi_hat_ate`, with its native SE and
estimate +/- 1.96 SE interval. No risk, RD or interval clipping is added.
`SL.gam` uses `gam` 1.22-4, `deg.gam=2`, `cts.num=4`, and the original iteration
limits. Kappa and m use binomial families; the ordinary h regressions are Gaussian.

The existing checkpoints lacked full training predictions. `baseline_replay.rds`
recovers them with the original fitting seed and verifies estimates, SEs, raw
predictions, outer folds, and actual inner CV partitions against saved results.
The native exported `drcmd::drcmd()` then runs with a process-local upstream adapter
that returns these unchanged kappa/m predictions and refits g. The adapter is
removed on exit and never edits the installed package. The captured RNG state
before g preserves all relevant g/h inner splits when skipping the reused fits.

`SL.observed_weighted_glm` delegates to the installed `SuperLearner::SL.glm` after
removing zero-weight rows. Thus every inner and full g fit uses observed A only.
Its design has an intercept, X1 and X2; every coefficient is estimated.
Each actual `glm` model's `prior.weights` is checked against the supplied weights.
Full-fold weights are independently checked against 1/kappa on the original
training rows; smoke tests also reproduce coefficients and predictions with a
separate `glm` call. A single-library SuperLearner retains the native five-fold CV.
The main-effects form for g is correctly specified in this DGP, but the observation
weights remain estimated.
The installed GLM wrapper retains R's default 25-iteration limit. Nonconverged
subfits and their finite estimates are flagged and retained; no penalization,
fallback learner or convergence-related refit is introduced.

For both arms, native DRCMD constructs q = m + I(A=a)(Y-m)/g_a, subtracts the mean
training m to obtain centered pseudo-outcomes, and refits h on (X1,X2,Y) with R
weights. We preserve both the unused direct-contrast fit and the arm-specific fits.
The final uncentered score is h + R/kappa*(q-h); independent checks safely set the
exposure-dependent residual to zero for missing A. The implementation retains the
native centered arithmetic, training constants, and 0.01/0.99 kappa/g cutoffs.
Truth is evaluated only after these feasible fits finish.

## Commands

```sh
module load conda_R/4.4
Rscript diagnostics/drcmd_feasible_logistic_g/run.R smoke
Rscript diagnostics/drcmd_feasible_logistic_g/validate.R
bash diagnostics/drcmd_feasible_logistic_g/submit.sh
# After all 40 tasks finish:
Rscript diagnostics/drcmd_feasible_logistic_g/validate.R all
Rscript diagnostics/drcmd_feasible_logistic_g/summarize.R
Rscript diagnostics/drcmd_feasible_logistic_g/verify_outputs.R
Rscript diagnostics/drcmd_feasible_logistic_g/render.R
Rscript diagnostics/drcmd_feasible_logistic_g/verify_report.R
```

Alternatively, `Rscript diagnostics/drcmd_feasible_logistic_g/run.R all` runs
sequentially inside a suitable allocation. `run.R task 1` runs the first ten
datasets. Submission defaults are shared partition, one CPU, 3 GB, one hour,
40 tasks, at most 20 simultaneous; the `SIM_*` environment variables in submit.sh
can override resource settings. Completed checkpoints are reused only if original
inputs and source fingerprints match. Failures are retained, not replaced.

## Saved evidence

`results/DRCMD_Feasible_Logistic_G.pdf` and `.html` are rendered from saved CSVs;
rendering never runs simulations. `report.Rmd` is the editable source.

- `replicates.csv`: 800 paired DRCMD records plus 400 saved Kennedy direct GAM
  records for context, including seeds, data/fold hashes, estimates, SEs and CIs.
- `summary.csv`: bias, ESD, RMSE and their Monte Carlo SEs, failures, extremes,
  and interval availability. All finite estimates enter point metrics.
- `paired_records.csv`, `paired_mse.csv`: modified-minus-baseline squared errors,
  paired MCSEs, better-absolute-error counts, and fixed baseline top-five diagnostics.
- `propensity_by_replicate.csv`, `propensity_summary.csv`, `propensity_pairs.csv`:
  held-out prediction errors, cutoff counts, denominators, paired prediction gains.
  Prediction uncertainty treats whole simulation replicates as independent units.
- `row_traces.csv`: row 110 of e05_r0180 and row 272 of e05_r0087 under both feasible
  versions, including arm nuisances, pseudo-outcomes and signed RD contributions.
- `warnings.csv`, `convergence.csv`, `logistic_models.csv`, `weights.csv`,
  `runtime.csv`, `failures.csv`: warnings (including unused direct fits), fitting
  status, coefficients, unchanged observation-weight ESS and execution diagnostics.
- `checkpoints/<key>/`: full native fit audits, full training/held-out nuisances,
  actual g/h CV splits, original outer folds, RNG streams, score contributions,
  weight checks, original-input hashes and diagnostic source fingerprints.
- `validation.csv`, `software.csv`, `session_info.txt`, `VERIFIED`:
  numerical/source checks and actual loaded dependency paths.

The five baseline outliers are selected once per setting. The primary analysis
retains them. Results omitting those five are explicitly sensitivity diagnostics.
Monte Carlo SEs quantify repeat-simulation uncertainty; heavy tails can make normal
Monte Carlo intervals imprecise. The 400-dataset secondary Kennedy reference uses
matching original data/fold hashes and is not refitted.

`development/initial_record_check/` preserves a pre-run smoke attempt whose output
assembly stopped because the old summary did not store Kennedy SEs. The final code
reads those from the original Kennedy checkpoint; no statistical method changed.
