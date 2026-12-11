#!/bin/bash
set -eo pipefail
test -f diagnostics/drcmd_feasible_logistic_g/results/SMOKE_VERIFIED
mkdir -p diagnostics/drcmd_feasible_logistic_g/results/logs
sbatch --parsable --job-name=drcmd_feasible_g --partition="${SIM_PARTITION:-shared}" \
  --array="${SIM_TASKS:-1-40}%${SIM_CONCURRENT_TASKS:-20}" --cpus-per-task=1 \
  --mem="${SIM_MEMORY:-3G}" --time="${SIM_WALLTIME:-01:00:00}" \
  --exclude="${SIM_EXCLUDE:-compute-124}" \
  --output=diagnostics/drcmd_feasible_logistic_g/results/logs/run_%A_%a.out \
  --error=diagnostics/drcmd_feasible_logistic_g/results/logs/run_%A_%a.err \
  diagnostics/drcmd_feasible_logistic_g/slurm.sh
