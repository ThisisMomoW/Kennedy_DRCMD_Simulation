# Readability refactor and numerical verification

The repository root is `/users/mwang/CS/Thesis/Kennedy_DR_CMD_Simulation`, with remote
`git@github.com:ThisisMomoW/Kennedy_DRCMD_Simulation.git`. The starting commit is
recorded in `git_commit.txt`. Changes remain local.

The 33 tracked project-authored R, R Markdown and shell files were reviewed.
Installed packages, `software/drcmd/`, checkpoints and generated study outputs
were excluded. `original/` preserves the exact pre-edit source files and both
original manifests. `original_inventory.csv` records their hashes. No original
manifest, setting, random stream, checkpoint or simulation result was replaced.

`R/dgp.R` now separates treatment marginalization, summation over binary Y,
quadrature over X and the intercept root calculation. Estimator code names the
fold-specific regressions, lambda weights and individual score components.
Other scripts and report chunks use separate statements and expanded control
flow. Public entry points, output fields, numerical conventions and learners
are retained. The new source-compatibility check is the only runtime change;
it does not alter estimation.

## Verification

From the project root:

```bash
module load conda_R/4.4
Rscript maintenance/readability_20261203/validate.R
Rscript maintenance/readability_20261203/record_revision.R
```

The checks reproduce all 16 settings, including population-calibrated intercepts,
risks and 80/120-node integration checks. They reconstruct all 3,200 datasets and
truth objects exactly. Twenty fits replay five fixed datasets for all four
methods, including `e03_r0116` and `e05_r0087`, and compare estimates, SEs,
intervals, native folds, nuisance predictions and scores. Replays are saved here,
not in the study checkpoint directories. The independent Kennedy score/SE check,
64-row aggregation, paired EEM summaries and both report helpers also pass.

- `dataset_checks.csv`: 3,200 exact data-hash comparisons.
- `fit_checks.csv`: 20 estimate/SE/CI replay comparisons.
- `formatting_checks.csv`: parsed-expression comparisons for formatting changes;
  single-expression braces are normalized before comparison.
- `NUMERICALLY_VERIFIED`, `SOURCE_VERIFIED`: check outcomes.
- `source_revision.csv`, `validated_revision.rds`: explicit old/current hashes.

The initial EEM guard already differed from the current checkout: its estimator
file had lost two trailing newlines, and the generated file
`reports/Kennedy_DR_CMD_Simulation_Report.tex` was absent. Appending those two
newlines to the archived wrapper exactly recovers the historical source hash;
`historical_eem_estimator.R` preserves that version. The absent generated TeX file
is recorded explicitly. No statistical source difference was inferred from its
absence.

`verify_source_revision()` accepts only the exact historical and validated current
fingerprint sets and verifies the archived source hashes. Unknown changes still
fail. `record_revision.R` requires successful numerical checks and the hashes of
the source files actually tested; it cannot approve later edits using an old
validation marker. Old checkpoint source pins stay unchanged, while new EEM
checkpoints record the current source pins.
