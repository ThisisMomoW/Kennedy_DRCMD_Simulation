#!/bin/bash
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
module load conda_R/4.4
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
Rscript diagnostics/drcmd_feasible_logistic_g/run.R task "$SLURM_ARRAY_TASK_ID"
