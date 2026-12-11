source("R/load.R")
source("diagnostics/drcmd_upstream_oracles/functions.R")
manifest <- check_study()
stopifnot(file.exists(file.path(oracle_output, "VERIFIED")))
keys <- list.files(file.path(oracle_output, "checkpoints"))
stopifnot(length(keys) == 400)
records <- warnings <- runtime <- convergence <- list()
for (key in keys) {
  directory <- file.path(oracle_output, "checkpoints", key)
  checkpoint <- readRDS(file.path(directory, "complete.rds"))
  stopifnot(identical(checkpoint$source_hashes, oracle_sources()),
    identical(checkpoint$input_hashes, tools::md5sum(names(checkpoint$input_hashes))))
  records[[key]] <- checkpoint$records
  for (version in oracle_versions[-1]) {
    fitted <- readRDS(file.path(directory, paste0(version, ".rds")))$fit
    runtime[[length(runtime) + 1L]] <- data.frame(key = key, version = version,
      seconds = fitted$fit$seconds, error = fitted$fit$error,
      native_augmentation_calls = fitted$audit$counts["est_varphi"])
    details <- fitted$fit$warning_details
    if (length(details)) {
      warnings[[length(warnings) + 1L]] <- data.frame(key = key, version = version,
        fold = vapply(details, `[[`, 0, "fold"), stage = vapply(details, `[[`, "", "stage"),
        role = vapply(details, `[[`, "", "role"), message = vapply(details, `[[`, "", "message"))
    }
    models <- fitted$audit$gam_convergence
    if (length(models)) {
      convergence[[length(convergence) + 1L]] <- data.frame(key = key, version = version,
        fold = vapply(models, `[[`, 0, "fold"), role = vapply(models, `[[`, "", "role"),
        n = vapply(models, `[[`, 0, "n"), family = vapply(models, `[[`, "", "family"),
        converged = vapply(models, function(x) if (length(x$converged)) x$converged else NA, NA),
        iterations = vapply(models, function(x) if (length(x$iterations)) x$iterations else NA_real_, 0))
    }
  }
}
records <- do.call(rbind, records)
stopifnot(nrow(records) == 2000, all(table(records$s, records$version) == 200))
stopifnot(!anyDuplicated(records[c("key", "version")]))
write.csv(records, file.path(oracle_output, "replicates.csv"), row.names = FALSE)
write.csv(subset(records, !finite), file.path(oracle_output, "failures.csv"), row.names = FALSE)
for (name in c("warnings", "runtime", "convergence")) {
  table <- do.call(rbind, get(name))
  if (is.null(table)) table <- data.frame()
  write.csv(table, file.path(oracle_output, paste0(name, ".csv")), row.names = FALSE)
}

summaries <- pairs <- paired_records <- top5 <- list()
for (scale in c(1, 5)) {
  baseline <- subset(records, s == scale & version == "C" & finite)
  baseline_errors <- abs(baseline$estimate - baseline$truth)
  worst_keys <- baseline$key[head(order(baseline_errors, decreasing = TRUE), 5)]
  top5[[as.character(scale)]] <- data.frame(s = scale, rank = 1:5, key = worst_keys)
  for (version in c(oracle_versions, "oracle")) {
    attempted <- records[records$s == scale & records$version == version, ]
    finite <- attempted[attempted$finite, ]
    error <- finite$estimate - finite$truth
    count <- length(error)
    esd <- sd(finite$estimate)
    rmse <- sqrt(mean(error^2))
    sorted <- sort(error^2, decreasing = TRUE)
    summaries[[length(summaries) + 1L]] <- data.frame(s = scale, version = version,
      attempted = nrow(attempted), successful = count, failures = nrow(attempted) - count,
      bias = mean(error), bias_mcse = sd(error) / sqrt(count), empirical_sd = esd,
      empirical_sd_mcse = sd((error - mean(error))^2) / (2 * esd * sqrt(count)),
      rmse = rmse, rmse_mcse = sd(error^2) / (2 * rmse * sqrt(count)),
      outside = sum(abs(finite$estimate) > 1), minimum = min(finite$estimate),
      maximum = max(finite$estimate), top1_share = sorted[1] / sum(sorted),
      top5_share = sum(head(sorted, 5)) / sum(sorted))
  }
  comparisons <- list(c("C_g", "C"), c("C_m", "C"), c("C_gm", "C"), c("C_g", "C_m"))
  for (comparison in comparisons) {
    first <- subset(records, s == scale & version == comparison[1] & finite)
    second <- subset(records, s == scale & version == comparison[2] & finite)
    matched <- merge(first, second, by = "key", suffixes = c("_first", "_second"))
    stopifnot(identical(matched$data_hash_first, matched$data_hash_second),
      identical(matched$fold_hash_first, matched$fold_hash_second))
    error1 <- matched$estimate_first - matched$truth_first
    error2 <- matched$estimate_second - matched$truth_second
    change <- error1^2 - error2^2
    count <- length(change)
    selected <- matched$key %in% worst_keys
    difference <- mean(change)
    mcse <- sd(change) / sqrt(count)
    pairs[[length(pairs) + 1L]] <- data.frame(s = scale,
      comparison = paste(comparison, collapse = "_minus_"), paired_n = count,
      mse_difference = difference, mcse = mcse,
      mc_lower = difference - 1.96 * mcse, mc_upper = difference + 1.96 * mcse,
      smaller_error_n = sum(abs(error1) < abs(error2)),
      smaller_error_fraction = mean(abs(error1) < abs(error2)),
      c_top5_paired_n = sum(selected), top5_mse_contribution = sum(change[selected]) / count,
      top5_signed_share = sum(change[selected]) / sum(change),
      remaining_n = sum(!selected), remaining_mse_change = mean(change[!selected]),
      remaining_mcse = sd(change[!selected]) / sqrt(sum(!selected)))
    paired_records[[length(paired_records) + 1L]] <- data.frame(key = matched$key,
      s = scale, comparison = paste(comparison, collapse = "_minus_"),
      first_estimate = matched$estimate_first, second_estimate = matched$estimate_second,
      squared_error_change = change, c_top5 = selected)
  }
}
for (name in c("summaries", "pairs", "paired_records", "top5")) {
  table <- do.call(rbind, get(name))
  filename <- switch(name, summaries = "summary", pairs = "paired_mse", name)
  write.csv(table, file.path(oracle_output, paste0(filename, ".csv")), row.names = FALSE)
}

high_c <- subset(records, s == 5 & version == "C" & finite)
extreme <- high_c$key[which.max(abs(high_c$estimate - high_c$truth))]
stopifnot(extreme == "e05_r0180")
extreme_checkpoint <- readRDS(file.path(oracle_output, "checkpoints", extreme, "complete.rds"))
largest_rows <- head(order(abs(extreme_checkpoint$predictions$C$score), decreasing = TRUE), 5)
traces <- folds <- totals <- list()
for (key in c(extreme, "e05_r0087")) {
  checkpoint <- readRDS(file.path(oracle_output, "checkpoints", key, "complete.rds"))
  selected_rows <- if (key == extreme) largest_rows else 272L
  data <- checkpoint$observed
  job <- manifest$jobs[match(key, manifest$jobs$key), ]
  truth <- population_nuisances(data, manifest$settings[job$setting, ])
  totals[[key]] <- checkpoint$records
  for (version in oracle_versions) {
    p <- checkpoint$predictions[[version]]
    estimate <- checkpoint$records$estimate[checkpoint$records$version == version]
    for (arm in 0:1) {
      traces[[length(traces) + 1L]] <- data.frame(key = key, row = selected_rows,
        rank_under_C = seq_along(selected_rows), fold = p$fold[selected_rows],
        version = version, arm = arm, A_obs = data$A_obs[selected_rows], Y = data$Y[selected_rows],
        g = p[[paste0("g", arm)]][selected_rows],
        m = p[[paste0("m", arm)]][selected_rows],
        q = p[[paste0("q", arm)]][selected_rows],
        h = p[[paste0("h", arm)]][selected_rows], kappa = p$kappa[selected_rows],
        center = p[[paste0("center", arm)]][selected_rows],
        arm_score_contribution = p[[paste0("score", arm)]][selected_rows] / nrow(data),
        signed_arm_contribution = (2 * arm - 1) * p[[paste0("score", arm)]][selected_rows] / nrow(data),
        rd_contribution = p$score[selected_rows] / nrow(data), replicate_estimate = estimate,
        true_g = if (arm == 1) truth$g[selected_rows] else 1 - truth$g[selected_rows],
        true_m = truth[[paste0("m", arm)]][selected_rows])
    }
    for (fold in 1:5) {
      ids <- which(p$fold == fold)
      folds[[length(folds) + 1L]] <- data.frame(key = key, version = version, fold = fold,
        contribution = sum(p$score[ids]) / nrow(data), largest_abs_score = max(abs(p$score[ids])))
    }
  }
}
write.csv(do.call(rbind, traces), file.path(oracle_output, "extreme_row_trace.csv"), row.names = FALSE)
write.csv(do.call(rbind, folds), file.path(oracle_output, "extreme_fold_trace.csv"), row.names = FALSE)
write.csv(do.call(rbind, totals), file.path(oracle_output, "extreme_replicates.csv"), row.names = FALSE)
write.csv(data.frame(key = extreme, row = largest_rows,
  rank = seq_along(largest_rows),
  C_contribution = extreme_checkpoint$predictions$C$score[largest_rows] / 500),
  file.path(oracle_output, "largest_C_rows.csv"), row.names = FALSE)
print(do.call(rbind, summaries))
print(do.call(rbind, pairs))
