source("R/load.R")
source("diagnostics/drcmd_feasible_logistic_g/functions.R")
invisible(check_study())
read_table <- function(name) read.csv(file.path(feasible_output, paste0(name, ".csv")))
records <- read_table("replicates")
summary <- read_table("summary")
paired <- read_table("paired_mse")
paired_records <- read_table("paired_records")
propensity <- read_table("propensity_by_replicate")
propensity_summary <- read_table("propensity_summary")
traces <- read_table("row_traces")
stopifnot(nrow(records) == 1200, nrow(summary) == 6, nrow(paired) == 2,
  length(unique(records$key)) == 400, all(table(records$s, records$version) == 200))
for (i in seq_len(nrow(summary))) {
  row <- summary[i, ]
  selected <- records[records$s == row$s & records$version == row$version, ]
  finite <- selected[is.finite(selected$estimate), ]
  error <- finite$estimate - finite$truth
  stopifnot(row$attempted == nrow(selected), row$successful == nrow(finite),
    row$outside == sum(abs(finite$estimate) > 1))
  close_numeric(row$bias, mean(error))
  close_numeric(row$empirical_sd, sd(finite$estimate))
  close_numeric(row$rmse, sqrt(mean(error^2)))
  close_numeric(row$bias_mcse, sd(error) / sqrt(length(error)))
  close_numeric(row$rmse_mcse, sd(error^2) / (2 * row$rmse * sqrt(length(error))))
}
old_summary <- read.csv(file.path(weight_output, "summary.csv"))
for (scale in c(1, 5)) {
  old <- old_summary[old_summary$s == scale & old_summary$version == "A", ]
  new <- summary[summary$s == scale & summary$version == "baseline", ]
  close_numeric(c(new$bias, new$empirical_sd, new$rmse), c(old$bias, old$empirical_sd, old$rmse))
  p <- paired_records[paired_records$s == scale, ]
  difference <- (p$modified - p$truth)^2 - (p$baseline - p$truth)^2
  close_numeric(difference, p$squared_error_change)
  row <- paired[paired$s == scale, ]
  stopifnot(row$paired_n == nrow(p), row$smaller_error_n == sum(abs(p$modified - p$truth) < abs(p$baseline - p$truth)))
  close_numeric(row$mse_difference, mean(difference))
  close_numeric(row$mcse, sd(difference) / sqrt(nrow(p)))
  close_numeric(row$top5_mse_contribution, sum(difference[p$baseline_top5]) / nrow(p))
  for (version in c("baseline", "logistic_g")) {
    p <- propensity[propensity$s == scale & propensity$version == version, ]
    row <- propensity_summary[propensity_summary$s == scale & propensity_summary$version == version, ]
    close_numeric(row$g_rmse, sqrt(sum(p$g_mse * p$heldout_n) / sum(p$heldout_n)))
    stopifnot(row$central_n == sum(p$central_n), row$boundary_n == sum(p$boundary_n))
  }
}
for (i in seq_len(nrow(traces))) {
  row <- traces[i, ]
  result <- readRDS(file.path(feasible_output, "checkpoints", row$key, "complete.rds"))
  prediction <- result$predictions[[row$version]][row$row, ]
  close_numeric(row$row_rd_contribution, prediction$score / 500)
  close_numeric(row$q1, prediction$q1)
  close_numeric(row$estimate, sum(result$predictions[[row$version]]$score) / 500)
}
writeLines(c("PASS: 400 original datasets, 800 primary records, 400 saved Kennedy references.",
  "All six performance rows recomputed from finite estimates; paired MSEs, MCSEs and top-five contributions checked.",
  "Feasible baseline summaries match the previous training-weight diagnostic.",
  "Propensity counts, RMSEs and both requested feasible row traces independently checked."),
  file.path(feasible_output, "OUTPUTS_VERIFIED"))
cat("Summary and paired-output verification passed.\n")
