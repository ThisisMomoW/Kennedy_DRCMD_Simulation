# Run from the project root: smoke, all, or task <1..40> (ten datasets per task).
source("R/load.R")
source("diagnostics/drcmd_training_weights/functions.R")
manifest <- check_study()
settings <- which(manifest$settings$group == 1 & manifest$settings$n == 500 &
  manifest$settings$level %in% c(1, 5))
indices <- which(manifest$jobs$setting %in% settings)
stopifnot(length(indices) == 400)
arguments <- commandArgs(TRUE)
mode <- if (length(arguments)) arguments[1] else "smoke"
if (mode == "smoke") {
  indices <- indices[manifest$jobs$key[indices] %in% c("e01_r0001", "e05_r0087")]
} else if (mode == "task") {
  task <- as.integer(arguments[2])
  stopifnot(task %in% 1:40)
  indices <- indices[ceiling(seq_along(indices) / 10) == task]
} else stopifnot(mode == "all")
start_weight_audit()
for (index in indices) run_weight_attempt(index, manifest)
