#!/bin/bash
# Run from the project root after all EEM tasks finish.
set -eo pipefail
module load conda_R/4.4
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript run.R eem summarize
Rscript scripts/render_four_method.R
Rscript scripts/verify_four_method_pdf.R
