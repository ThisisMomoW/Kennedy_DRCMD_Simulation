# Run from the project root: Rscript run.R init|smoke|all|1|2|3|task TASK_ID
# EEM: Rscript run.R eem init|verify|all|1|2|3|task ID|summarize [--partial]|render
source("R/load.R")
arguments <- commandArgs(TRUE)
mode <- if (length(arguments)) arguments[1] else "all"

if (mode == "eem") {
  source("extensions/drcmd_eem/cli.R")
  eem_cli(arguments[-1])
  quit(status = 0)
}
if (mode == "init") {
  initialize_study()
  quit(status = 0)
}

manifest <- check_study()
start_observers()
attempt_indices <- if (mode == "all") {
  seq_len(nrow(manifest$jobs))
} else if (mode == "smoke") {
  which(manifest$jobs$rep == 1)
} else if (mode == "task") {
  which(manifest$jobs$task == as.integer(arguments[2]))
} else {
  which(manifest$jobs$group == as.integer(mode))
}
stopifnot(length(attempt_indices) > 0)
for (index in attempt_indices) {
  run_attempt(index, manifest)
}
if (mode == "smoke") {
  writeLines("16 settings completed end to end.", "validation/SMOKE_COMPLETE")
}
