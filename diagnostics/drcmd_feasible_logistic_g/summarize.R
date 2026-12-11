source("R/load.R")
source("diagnostics/drcmd_feasible_logistic_g/functions.R")
manifest <- check_study()
stopifnot(file.exists(file.path(feasible_output, "VERIFIED")))
keys <- list.files(file.path(feasible_output, "checkpoints"))
stopifnot(length(keys) == 400)
records <- propensity <- warnings <- convergence <- logistic_models <- runtime <- weights <- list()
traces <- list()
for (key in keys) {
  directory <- file.path(feasible_output, "checkpoints", key)
  saved <- readRDS(file.path(directory, "complete.rds"))
  stopifnot(identical(saved$source_hashes, feasible_sources()),
    identical(saved$input_hashes, tools::md5sum(names(saved$input_hashes))))
  records[[key]] <- saved$records
  scale <- saved$records$s[1]
  for (version in c("baseline", "logistic_g")) {
    file <- if (version == "baseline") "baseline_replay.rds" else "logistic_g.rds"
    fit <- readRDS(file.path(directory, file))$fit
    runtime[[length(runtime) + 1L]] <- data.frame(key = key, s = scale, version = version,
      seconds = fit$fit$seconds, error = fit$fit$error,
      augmentation_calls = fit$audit$counts["est_varphi"], cv_calls = length(fit$audit$cv))
    details <- fit$fit$warning_details
    if (length(details)) warnings[[length(warnings) + 1L]] <- data.frame(
      key = key, s = scale, version = version,
      fold = vapply(details, `[[`, 0, "fold"), stage = vapply(details, `[[`, "", "stage"),
      role = vapply(details, `[[`, "", "role"), message = vapply(details, `[[`, "", "message"))
    models <- fit$audit$gam_convergence
    if (length(models)) convergence[[length(convergence) + 1L]] <- data.frame(
      key = key, s = scale, version = version,
      fold = vapply(models, `[[`, 0, "fold"), stage = vapply(models, `[[`, "", "stage"),
      role = vapply(models, `[[`, "", "role"), n = vapply(models, `[[`, 0, "n"),
      converged = vapply(models, function(x) if (length(x$converged)) x$converged else NA, NA),
      iterations = vapply(models, function(x) if (length(x$iterations)) x$iterations else NA_real_, 0))
    for (fold in 1:5) {
      train <- saved$folds[[fold]]$train
      upstream <- fit$audit$full_nuisance[[fold]]
      if (is.null(upstream)) next
      weight <- saved$observed$R[train] / upstream$kappa_hat[train]
      weights[[length(weights) + 1L]] <- data.frame(key = key, s = scale, version = version,
        fold = fold, observed = sum(weight > 0), ess = sum(weight)^2 / sum(weight^2),
        maximum = max(weight), positive_minimum = min(weight[weight > 0]))
    }
    p <- saved$predictions[[version]]
    if (is.null(p)) next
    central <- saved$truth$g >= .4 & saved$truth$g <= .6
    boundary <- p$g1 <= .01 | p$g1 >= .99
    propensity[[length(propensity) + 1L]] <- data.frame(key = key, s = scale, version = version,
      heldout_n = nrow(p), g_mse = mean((p$g1 - saved$truth$g)^2),
      g_raw_mse = mean((p$g_raw - saved$truth$g)^2),
      central_n = sum(central), boundary_n = sum(central & boundary),
      lower_boundary_n = sum(central & p$g1 <= .01), upper_boundary_n = sum(central & p$g1 >= .99),
      all_boundary_n = sum(boundary))
    if (key %in% c("e05_r0180", "e05_r0087")) {
      row <- if (key == "e05_r0180") 110L else 272L
      one <- p[row, ]
      traces[[length(traces) + 1L]] <- data.frame(key = key, version = version,
        row = row, fold = one$fold, R = saved$observed$R[row], A_obs = saved$observed$A_obs[row],
        Y = saved$observed$Y[row], true_g1 = saved$truth$g[row], true_kappa = saved$truth$kappa[row],
        g1 = one$g1, g0 = one$g0, m1 = one$m1, m0 = one$m0, q1 = one$q1, q0 = one$q0,
        h1 = one$h1, h0 = one$h0, kappa = one$kappa,
        score1 = one$score1, score0 = one$score0,
        row_rd_contribution = one$score / nrow(p),
        estimate = saved$records$estimate[saved$records$version == version])
    }
  }
  modified <- readRDS(file.path(directory, "logistic_g.rds"))$fit
  models <- modified$audit$logistic_models
  if (length(models)) logistic_models[[key]] <- data.frame(key = key, s = scale,
    fold = vapply(models, `[[`, 0, "fold"), input_n = vapply(models, `[[`, 0, "input_n"),
    observed_n = vapply(models, `[[`, 0, "observed_n"),
    converged = vapply(models, `[[`, TRUE, "converged"),
    iterations = vapply(models, `[[`, 0, "iterations"), rank = vapply(models, `[[`, 0, "rank"),
    intercept = vapply(models, function(x) unname(x$coefficients[1]), 0),
    coefficient_X1 = vapply(models, function(x) unname(x$coefficients[2]), 0),
    coefficient_X2 = vapply(models, function(x) unname(x$coefficients[3]), 0))
}
records <- do.call(rbind, records)
propensity <- do.call(rbind, propensity)
stopifnot(nrow(records) == 1200, all(table(records$s, records$version) == 200),
  !anyDuplicated(records[c("key", "version")]))
write.csv(records, file.path(feasible_output, "replicates.csv"), row.names = FALSE)
write.csv(subset(records, !finite), file.path(feasible_output, "failures.csv"), row.names = FALSE)
write.csv(propensity, file.path(feasible_output, "propensity_by_replicate.csv"), row.names = FALSE)
for (name in c("warnings", "runtime", "convergence", "logistic_models", "weights", "traces")) {
  table <- do.call(rbind, get(name))
  if (is.null(table)) table <- data.frame()
  if (name == "warnings" && nrow(table)) {
    # Reused-kappa truncation runs outside est_kappa, so retain the trace label
    # and separately identify the stage from the exact native warning message.
    table$effective_stage <- table$stage
    table$effective_role <- table$role
    reused <- table$version == "logistic_g" & grepl("Complete case probabilities", table$message)
    table$effective_stage[reused] <- "reused_kappa_truncation"
    table$effective_role[reused] <- ""
  }
  filename <- if (name == "traces") "row_traces" else name
  write.csv(table, file.path(feasible_output, paste0(filename, ".csv")), row.names = FALSE)
}

summaries <- pairs <- paired_records <- top5 <- propensity_summary <- propensity_pairs <- list()
for (scale in c(1, 5)) {
  baseline <- subset(records, s == scale & version == "baseline" & finite)
  worst_keys <- baseline$key[head(order(abs(baseline$estimate - baseline$truth), decreasing = TRUE), 5)]
  top5[[as.character(scale)]] <- data.frame(s = scale, rank = 1:5, key = worst_keys)
  for (version in c("baseline", "logistic_g", "kennedy_direct")) {
    attempted <- records[records$s == scale & records$version == version, ]
    finite <- attempted[attempted$finite, ]
    error <- finite$estimate - finite$truth
    count <- length(error)
    rmse <- sqrt(mean(error^2))
    esd <- sd(finite$estimate)
    interval <- attempted[is.finite(attempted$lower) & is.finite(attempted$upper) &
      is.finite(attempted$estimate) & attempted$lower <= attempted$upper, ]
    covered <- interval$lower <= interval$truth & interval$upper >= interval$truth
    summaries[[length(summaries) + 1L]] <- data.frame(s = scale, version = version,
      attempted = nrow(attempted), successful = count, failures = nrow(attempted) - count,
      bias = mean(error), bias_mcse = sd(error) / sqrt(count), empirical_sd = esd,
      empirical_sd_mcse = sd((error - mean(error))^2) / (2 * esd * sqrt(count)),
      rmse = rmse, rmse_mcse = sd(error^2) / (2 * rmse * sqrt(count)),
      outside = sum(abs(finite$estimate) > 1), minimum = min(finite$estimate), maximum = max(finite$estimate),
      valid_intervals = nrow(interval), coverage = mean(covered),
      coverage_mcse = sd(as.numeric(covered)) / sqrt(length(covered)),
      own_top1_squared_error_share = max(error^2) / sum(error^2),
      own_top5_squared_error_share = sum(head(sort(error^2, decreasing = TRUE), 5)) / sum(error^2))
  }
  modified <- subset(records, s == scale & version == "logistic_g" & finite)
  paired <- merge(modified, baseline, by = "key", suffixes = c("_new", "_baseline"))
  stopifnot(identical(paired$data_hash_new, paired$data_hash_baseline),
    identical(paired$fold_hash_new, paired$fold_hash_baseline))
  error_new <- paired$estimate_new - paired$truth_new
  error_old <- paired$estimate_baseline - paired$truth_baseline
  change <- error_new^2 - error_old^2
  selected <- paired$key %in% worst_keys
  count <- length(change)
  pairs[[as.character(scale)]] <- data.frame(s = scale, paired_n = count,
    mse_difference = mean(change), mcse = sd(change) / sqrt(count),
    mc_lower = mean(change) - 1.96 * sd(change) / sqrt(count),
    mc_upper = mean(change) + 1.96 * sd(change) / sqrt(count),
    smaller_error_n = sum(abs(error_new) < abs(error_old)),
    smaller_error_fraction = mean(abs(error_new) < abs(error_old)),
    smaller_error_mcse = sd(as.numeric(abs(error_new) < abs(error_old))) / sqrt(count),
    baseline_top5_n = sum(selected), top5_mse_contribution = sum(change[selected]) / count,
    top5_signed_share = sum(change[selected]) / sum(change),
    remaining_n = sum(!selected), remaining_mse_change = mean(change[!selected]),
    remaining_mcse = sd(change[!selected]) / sqrt(sum(!selected)),
    baseline_rmse_without_top5 = sqrt(mean(error_old[!selected]^2)),
    modified_rmse_without_top5 = sqrt(mean(error_new[!selected]^2)))
  paired_records[[as.character(scale)]] <- data.frame(key = paired$key, s = scale,
    baseline = paired$estimate_baseline, modified = paired$estimate_new, truth = paired$truth_new,
    baseline_squared_error = error_old^2, modified_squared_error = error_new^2,
    squared_error_change = change, smaller_absolute_error = abs(error_new) < abs(error_old),
    baseline_top5 = selected)
  for (version in c("baseline", "logistic_g")) {
    p <- propensity[propensity$s == scale & propensity$version == version, ]
    pooled_rmse <- sqrt(weighted.mean(p$g_mse, p$heldout_n))
    propensity_summary[[length(propensity_summary) + 1L]] <- data.frame(
      s = scale, version = version, replicates = nrow(p), heldout_n = sum(p$heldout_n),
      g_rmse = pooled_rmse, g_rmse_mcse = sd(p$g_mse) / (2 * pooled_rmse * sqrt(nrow(p))),
      g_raw_rmse = sqrt(weighted.mean(p$g_raw_mse, p$heldout_n)),
      central_n = sum(p$central_n), boundary_n = sum(p$boundary_n),
      boundary_fraction = sum(p$boundary_n) / sum(p$central_n),
      lower_boundary_n = sum(p$lower_boundary_n), upper_boundary_n = sum(p$upper_boundary_n),
      all_boundary_n = sum(p$all_boundary_n))
  }
  prop_new <- subset(propensity, s == scale & version == "logistic_g")
  prop_old <- subset(propensity, s == scale & version == "baseline")
  p <- merge(prop_new, prop_old, by = "key", suffixes = c("_new", "_old"))
  delta <- p$g_mse_new - p$g_mse_old
  propensity_pairs[[as.character(scale)]] <- data.frame(s = scale, paired_n = nrow(p),
    g_mse_difference = mean(delta), mcse = sd(delta) / sqrt(length(delta)),
    improved_n = sum(delta < 0), improved_fraction = mean(delta < 0))
}
for (name in c("summaries", "pairs", "paired_records", "top5", "propensity_summary", "propensity_pairs")) {
  table <- do.call(rbind, get(name))
  filename <- switch(name, summaries = "summary", pairs = "paired_mse", name)
  write.csv(table, file.path(feasible_output, paste0(filename, ".csv")), row.names = FALSE)
}
summary <- do.call(rbind, summaries)
model_status <- do.call(rbind, logistic_models)
summary$nonconverged_g_subfits <- NA_integer_
summary$nonconverged_g_full_outer_fits <- NA_integer_
summary$replicates_with_nonconverged_g <- NA_integer_
for (scale in c(1, 5)) {
  flagged <- model_status[model_status$s == scale & !model_status$converged, ]
  row <- summary$s == scale & summary$version == "logistic_g"
  summary$nonconverged_g_subfits[row] <- nrow(flagged)
  summary$nonconverged_g_full_outer_fits[row] <- sum(flagged$input_n == 400)
  summary$replicates_with_nonconverged_g[row] <- length(unique(flagged$key))
}
write.csv(summary, file.path(feasible_output, "summary.csv"), row.names = FALSE)
stopifnot(round(summary$rmse[summary$version == "baseline" & summary$s == 1], 3) == .133,
  round(summary$rmse[summary$version == "baseline" & summary$s == 5], 3) == 2.575)
print(summary[, c("s", "version", "bias", "empirical_sd", "rmse", "outside", "failures")], row.names = FALSE)
print(do.call(rbind, pairs), row.names = FALSE)
