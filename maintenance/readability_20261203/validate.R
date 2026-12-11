# Run from the repository root. Replays go here, never into study checkpoints.
source("R/load.R")
source("extensions/drcmd_eem/cli.R")
validation_dir <- "maintenance/readability_20261203"
source_inventory <- read.csv(file.path(validation_dir, "original_inventory.csv"))
tested_sources <- tools::md5sum(source_inventory$path)
manifest <- readRDS("results/manifest.rds")
eem_manifest <- readRDS("results/drcmd_eem_v1/manifest.rds")
stopifnot(identical(software_info()[, 1:3], manifest$software[, 1:3]))
stopifnot(identical(R.version.string, manifest$R))

settings <- population_settings(80)
fine_settings <- population_settings(120)
for (field in names(settings_grid())) {
  stopifnot(identical(settings_grid()[[field]], manifest$settings[[field]]))
}
for (field in c("c", "truth", "risk0", "risk1", "observation_rate")) {
  close_numeric(settings[[field]], manifest$settings[[field]], 1e-12)
  close_numeric(settings[[field]], fine_settings[[field]], 1e-11)
}
write.csv(settings, file.path(validation_dir, "settings.csv"), row.names = FALSE)

# Verify every existing random stream, not just a representative generated sample.
dataset_checks <- vector("list", nrow(manifest$jobs))
for (i in seq_len(nrow(manifest$jobs))) {
  job <- manifest$jobs[i, ]
  original <- readRDS(checkpoint_path(job, "data"))
  evaluation <- readRDS(checkpoint_path(job, "evaluation"))
  set_stream(manifest$seeds[[i]]$data)
  generated <- generate_dataset(manifest$settings[job$setting, ])
  stopifnot(identical(generated$observed, original$observed))
  stopifnot(identical(generated$evaluation, evaluation))
  stopifnot(identical(object_md5(generated$observed), original$hash))
  dataset_checks[[i]] <- data.frame(key = job$key, data_hash = original$hash, exact_match = TRUE)
}
write.csv(do.call(rbind, dataset_checks), file.path(validation_dir, "dataset_checks.csv"), row.names = FALSE)
cat("All 3200 datasets and evaluation truths reproduced exactly.\n")
flush.console()

# The score is checked independently on both missing and observed exposure rows.
data <- data.frame(Y = c(0, 1, 0, 1), R = c(1, 1, 0, 0), A_obs = c(0, 1, NA, NA))
kappa <- c(.2, .8, .3, .4)
lambda <- c(.1, .8, .2, .7)
gamma <- c(.4, .6, .3, .7)
beta0 <- (1 - gamma) * .3
beta1 <- gamma * .6
reference <- matrix(0, 4, 2)
for (row in 1:4) {
  for (arm in 0:1) {
    probability <- if (arm == 1) gamma[row] else 1 - gamma[row]
    imputation <- if (arm == 1) lambda[row] else 1 - lambda[row]
    mean_outcome <- if (arm == 1) .6 else .3
    residual <- if (data$R[row] == 1) (as.numeric(data$A_obs[row] == arm) - imputation) / kappa[row] else 0
    reference[row, arm + 1] <- mean_outcome + (data$Y[row] - mean_outcome) / probability * (imputation + residual)
  }
}
scores <- kennedy_score(data, kappa, lambda, gamma, beta0, beta1)
close_numeric(as.numeric(scores), as.numeric(reference))
close_numeric(kennedy_finish(scores)$se, sd(reference[, 2] - reference[, 1]) / sqrt(4))

# Ordinary and EEM wrappers still differ in exactly one estimator argument.
ordinary_call <- eem_package_call(drcmd_point)
eem_call <- ordinary_call
eem_call$eem_ind <- TRUE
stopifnot(identical(eem_call, eem_package_call(drcmd_eem_point)))

keys <- c("e01_r0001", "e07_r0001", "nl01_r0001", "e03_r0116", "e05_r0087")
fit_checks <- list()
for (key in keys) {
  index <- match(key, manifest$jobs$key)
  job <- manifest$jobs[index, ]
  observed <- readRDS(checkpoint_path(job, "data"))$observed
  folds <- readRDS(checkpoint_path(job, "folds"))
  saved_ratio <- readRDS(checkpoint_path(job, "original"))
  saved_direct <- readRDS(checkpoint_path(job, "direct_m_gam"))
  saved_ordinary <- readRDS(checkpoint_path(job, "drcmd"))
  saved_eem <- readRDS(file.path("results/drcmd_eem_v1/checkpoints", paste0(key, ".rds")))$fit

  start_observers()
  study_context$method <- "drcmd"
  audit <- get(".gam_audit", .GlobalEnv)
  audit$active <- TRUE
  set_stream(manifest$seeds[[index]]$drcmd)
  ordinary <- drcmd_point(observed)
  audit$active <- FALSE
  stopifnot(identical(ordinary$audit$folds, folds))
  close_numeric(as.matrix(ordinary$fit$value$results$nuis), as.matrix(saved_ordinary$fit$value$results$nuis))

  study_context$method <- "kennedy"
  study_context$fold <- 0L
  set_stream(manifest$seeds[[index]]$kennedy)
  ratio <- capture_fit(kennedy_fit(observed, folds))
  stopifnot(!is.null(ratio$value))
  close_numeric(ratio$value$scores, saved_ratio$value$scores)
  for (k in seq_along(folds)) {
    close_numeric(as.matrix(ratio$value$fold_details[[k]]$predictions),
                  as.matrix(saved_ratio$value$fold_details[[k]]$predictions))
    stopifnot(identical(ratio$value$fold_details[[k]]$fit_audit, saved_ratio$value$fold_details[[k]]$fit_audit))
  }
  direct <- kennedy_direct_fit(observed, folds, ratio)
  close_numeric(direct$scores, saved_direct$scores)

  eem_start_observers()
  study_context$method <- "drcmd"
  audit <- get(".gam_audit", .GlobalEnv)
  audit$active <- TRUE
  set_stream(manifest$seeds[[index]]$drcmd)
  eem <- drcmd_eem_point(observed)
  audit$active <- FALSE
  stopifnot(identical(eem$audit$folds, folds), eem$audit$counts["est_varphi_eem"] == 5)
  close_numeric(as.matrix(eem$fit$value$results$nuis), as.matrix(saved_eem$fit$value$results$nuis))

  actual <- list(drcmd = ordinary, original = ratio$value$result, direct_m_gam = direct$result, drcmd_eem = eem)
  expected <- list(drcmd = saved_ordinary, original = saved_ratio$value$result, direct_m_gam = saved_direct$result, drcmd_eem = saved_eem)
  for (method in names(actual)) {
    fields <- c("estimate", "se", "lower", "upper")
    values <- as.numeric(unlist(actual[[method]][fields]))
    saved_values <- as.numeric(unlist(expected[[method]][fields]))
    close_numeric(values, saved_values)
    fit_checks[[length(fit_checks) + 1L]] <- data.frame(key = key, method = method,
      estimate = values[1], se = values[2], max_difference = max(abs(values - saved_values)))
  }
  saveRDS(list(ordinary = ordinary, ratio = ratio, direct = direct, eem = eem), file.path(validation_dir, paste0(key, "_replay.rds")))
  cat("Four-method replay passed:", key, "\n")
  flush.console()
}
write.csv(do.call(rbind, fit_checks), file.path(validation_dir, "fit_checks.csv"), row.names = FALSE)

# Recompute the public summary functions without writing study results.
replicates <- read.csv("results/drcmd_eem_v1/comparison/replicates.csv")
summary <- read.csv("results/drcmd_eem_v1/comparison/summary.csv")
for (i in seq_len(nrow(summary))) {
  row <- summary[i, ]
  records <- replicates[replicates$scenario == row$scenario & replicates$method == row$method, ]
  setting <- manifest$settings[manifest$settings$scenario == row$scenario, ]
  actual <- eem_summary_row(records, setting, row$method)
  for (field in names(actual)) {
    if (is.numeric(actual[[field]])) close_numeric(actual[[field]], row[[field]])
    else stopifnot(identical(actual[[field]], row[[field]]))
  }
}
actual_pairs <- eem_paired(replicates, manifest$settings)$summary
expected_pairs <- read.csv("results/drcmd_eem_v1/comparison/paired_mse.csv")
for (field in names(actual_pairs)) {
  if (is.numeric(actual_pairs[[field]])) close_numeric(actual_pairs[[field]], expected_pairs[[field]])
  else stopifnot(identical(actual_pairs[[field]], expected_pairs[[field]]))
}

# Plot data and report calculations must also agree with the archived helpers.
for (helper in c("support.R", "support_eem.R")) {
  before <- new.env(parent = globalenv())
  after <- new.env(parent = globalenv())
  sys.source(file.path(validation_dir, "original/reports", helper), before)
  sys.source(file.path("reports", helper), after)
  expected <- before$read_report_data(getwd())
  actual <- after$read_report_data(getwd())
  stopifnot(isTRUE(all.equal(actual, expected)))
  for (group in 1:3) {
    expected_plot <- before$report_scenario_plot(expected, group)
    actual_plot <- after$report_scenario_plot(actual, group)
    stopifnot(isTRUE(all.equal(ggplot2::ggplot_build(actual_plot)$data,
                             ggplot2::ggplot_build(expected_plot)$data)))
  }
}
writeLines(c("PASS: all 16 settings, calibrated intercepts, risks and quadrature checks.",
  "PASS: all 3200 data hashes and evaluation objects reproduced exactly.",
  "PASS: 20 method replays, saved folds, estimate/SE/CI and nuisance/score predictions.",
  "PASS: independent Kennedy score and paired SE; EEM changes only eem_ind.",
  "PASS: three- and four-method report data and plot layers unchanged."),
  file.path(validation_dir, "NUMERICALLY_VERIFIED"))

stopifnot(identical(tested_sources, tools::md5sum(names(tested_sources))))
saveRDS(tested_sources, file.path(validation_dir, "tested_sources.rds"))
