# Which upstream nuisance drives residual DRCMD error?

At s=5, RMSE changes from 1.354 (C) to 0.196 (true g), 0.922 (true m), and
0.174 (both, still estimating h). Outside-range RDs are 22, 0, 25 and 0,
respectively. The all-oracle RMSE is 0.147. All versions succeed on all 200
replicates in both settings; the 400 C replays match their saved estimates exactly.

True g is the stronger single replacement: C_g minus C_m has paired MSE change
-0.8113 (MCSE 0.2578; 200 pairs) at s=5. C_g improves absolute error versus C in
74.5% of pairs. C's five largest errors supply 79.7% of that MSE improvement,
but the remaining 195 pairs still improve by -0.3743 (MCSE 0.0848). The m-only
improvement is concentrated in those extremes; its remaining-pair change is
+0.1167 (MCSE 0.1009). All finite extremes remain in the primary results.

The most extreme C estimate is e05_r0180, -14.2063626215843. Row 110 contributes
-14.4430590251976; true g reduces that contribution to -0.4044, true m to -6.7966,
and both to -0.0319. The corresponding full replicate estimates are -0.1657,
-6.3981 and +0.1832. Thus g is also the main single-component explanation for
the most extreme case. These are oracle diagnostic gains, not demonstrated gains
from a fitted replacement. A weighted main-effects logistic propensity model is
the proposed next practical test, not a method run here.

Read the [PDF report](results/DRCMD_Upstream_Oracles.pdf),
[HTML report](results/DRCMD_Upstream_Oracles.html), or
[paired comparisons](results/paired_mse.csv).

This diagnostic continues [the training-weight experiment](../drcmd_training_weights/README.md).
It reuses Scenario 1 at n=500, s=1 and s=5, 200 original datasets per setting,
80% population exposure missingness and true RD 0.117935793510971. All versions
use true kappa in the upstream fits and final score. No new datasets are generated.

| Version | g | m | h |
|---|---|---|---|
| C | Existing C fit | Existing C fit | Existing C fit, verified |
| C_g | True | Identical to C | Refitted ordinary Gaussian GAM |
| C_m | Identical to C | True | Refitted ordinary Gaussian GAM |
| C_gm | True | True | Refitted ordinary Gaussian GAM |
| All oracle (benchmark) | True | True | Exact conditional expectation; reused |

The primary methods are the first four. The last row reuses the earlier all-oracle
scores on exactly matching datasets, rather than fitting a fifth procedure.
Oracle interventions diagnose components; they are not feasible model improvements.

## Definitions and package sequence

The true g and m are read from `scenarios/01_observation_heterogeneity/dgp.R`:

```text
g1(X) = expit(0.4 X1 - 0.4 X2),  g0(X) = 1 - g1(X)
m0(X) = expit(-0.5 + 0.5 X1 + 0.5 X2)
m1(X) = expit(0.5 X1 + 0.5 X2)
kappa(X,Y) = expit(c_s + s(0.4 X1 + 0.2 Y))
```

The pinned DRCMD commit remains `76dc26abdb921025a2710b2826e96efe9b9df800`.
The actual R/package versions and library locations are in `results/software.csv`
and `session_info.txt`. EEM and TMLE are disabled. Five outer folds, internal
five-fold CV, SL.gam (gam backend, deg.gam=2, cts.num=4) and cutoff 0.01 are unchanged.
True g and kappa are inside [0.01,0.99], so the original truncation rule leaves
them unchanged. Fitted g retains C's clipping. No m, score, RD or interval is clipped.

Within each original outer training fold, native `get_phi_hat` in
`software/drcmd/R/drcmd.R:558` computes

```text
plugin_a = mean(m_a(X)[training rows])
q_a = m_a(X) + I(A=a) (Y-m_a(X)) / g_a(X)
phi_a = q_a - plugin_a
```

Both the training and validation predictions are replaced when g or m is supplied
from truth. The plugin uses all training X rows, including missing-exposure rows,
and is recomputed using each version's m. Native `est_varphi_main` / `est_varphi`
(`software/drcmd/R/nuis.R:354`) fit Gaussian SL.gam regressions on (X1,X2,Y), using
the centered training pseudo-outcomes and weights R. This includes the unused
direct-contrast regression. It is distinct from EEM and from a weighted R/kappa
augmentation regression.

Native `est_psi` (`software/drcmd/R/drcmd.R:600`) calculates the held-out arm scores
as plugin + (R/kappa) phi - (R/kappa - 1) varphi. Uncentered h is varphi + plugin,
so the same score is h + (R/kappa)(q-h). The final RD uses the arm difference,
`psi_hat_ate`, with fold weights equal to held-out sample sizes. Native SEs and
fold results are retained, but this report concerns point estimation rather than
coverage under oracle interventions. Missing latent exposures are never used.

## Recovery of the original C fits and splitting

Inputs are the previous training-weight `C.rds` / `complete.rds`, the original
observed datasets and folds, and the earlier score-replacement all-oracle outputs.
The original C checkpoints did not retain every training prediction. A single
native C replay per dataset recovers the full upstream predictions and RNG states
at the entry to each h fit. It must reproduce C's estimate, SE, raw/held-out nuisance
predictions and all inner splits before any replacement is interpreted.

The original C estimate remains the reported reference. The replay's fitted g/m
are reused exactly, never refitted separately across interventions. The diagnostic
calls the pinned package's `get_phi_hat`, `est_varphi_main`, `est_psi` and
`est_ses_crossfit` functions directly. It is a local diagnostic orchestration of
those functions, not a new official package interface. For each version and fold,
the original h RNG state is restored, and actual internal CV row indices are
checked against C. The same C path is independently exercised on the smoke cases.

The C recovery calls the prior training-weight adapter, which replays and discards
the original fitted-kappa model solely to preserve the original RNG sequence.
Only true kappa enters C's training weights and score. Installed package files,
original checkpoints, and preceding reports are unchanged.

## Run from the project root

```bash
module load conda_R/4.4
Rscript diagnostics/drcmd_upstream_oracles/run.R smoke
Rscript diagnostics/drcmd_upstream_oracles/validate.R
bash diagnostics/drcmd_upstream_oracles/submit.sh
# After all 40 tasks complete:
Rscript diagnostics/drcmd_upstream_oracles/validate.R all
Rscript diagnostics/drcmd_upstream_oracles/summarize.R
Rscript diagnostics/drcmd_upstream_oracles/render.R
Rscript diagnostics/drcmd_upstream_oracles/verify_outputs.R
```

`run.R all` is a sequential alternative within a compute allocation. Each array
task covers ten datasets. Completed versions are skipped only when original input
and diagnostic source hashes match. Interrupted work resumes the same dataset and
seed; failed fits are saved rather than silently retried. The full array is
37974714; its logs and execution record are saved under `results/`.

## Outputs

- `report.Rmd`; `results/DRCMD_Upstream_Oracles.pdf` and `.html`: short English report.
- `results/replicates.csv`: 1,600 primary records plus 400 reused all-oracle values.
- `results/summary.csv`: ten setting/version rows with bias, ESD, RMSE, MCSEs,
  successful/attempted counts, outside-range estimates and failures.
- `results/paired_mse.csv`, `paired_records.csv`: C_g, C_m, C_gm versus C and
  C_g versus C_m; denominators, MCSEs, smaller-error fractions and extreme sensitivity.
- `results/top5.csv`: the same five largest absolute C errors used for every
  comparison within a setting. Every finite extreme stays in the primary analysis.
- `results/extreme_row_trace.csv`: both arms for the five largest individual
  score contributions in e05_r0180, across all four versions; also row 272 of
  e05_r0087. It includes g, m, q, uncentered h, final kappa, centering, signed arm
  and RD contributions, total RD and DGP truth for evaluation.
- `results/extreme_fold_trace.csv`, `extreme_replicates.csv`, `largest_C_rows.csv`:
  fold contributions, full-precision replicate estimates and baseline row ranking.
- `results/warnings.csv`, `runtime.csv`, `convergence.csv`: warning roles,
  failed fitting calls, runtimes and native convergence information when available.
  GAM fields not retained by the backend are marked unavailable, not assumed converged.
- `results/checkpoints/`: full fold-specific upstream inputs, pseudo-outcomes,
  centering, fitted h, scores, original splits, seeds and immutable input hashes.
- `results/validation.csv`, `VERIFIED`, `FINAL_VERIFIED`: reproducibility and
  independent score/summary checks.

Paired differences are first-version squared error minus second-version squared
error; negative favors the first. The top-five signed share can exceed 100% or
be negative if the other pairs offset it. Leave-five-out results are diagnostic
only. Monte Carlo intervals are approximate and can be unstable under heavy tails.
