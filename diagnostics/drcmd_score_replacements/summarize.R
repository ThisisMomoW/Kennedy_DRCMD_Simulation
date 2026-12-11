source("R/load.R")
source("diagnostics/drcmd_score_replacements/functions.R")
invisible(check_study())
output <- "diagnostics/drcmd_score_replacements/results"
files <- list.files(file.path(output, "checkpoints"), pattern = "\\.rds$", full.names = TRUE)
stopifnot(length(files) == 600)
records <- fold_records <- weights <- warning_records <- list()
for (i in seq_along(files)) {
  checkpoint <- readRDS(files[i])
  stopifnot(identical(checkpoint$input_hashes, tools::md5sum(names(checkpoint$input_hashes))))
  stopifnot(identical(checkpoint$source_hashes, tools::md5sum(names(checkpoint$source_hashes))))
  records[[i]] <- checkpoint$records
  fold_records[[i]] <- checkpoint$fold_diagnostics
  weights[[i]] <- checkpoint$upstream_weights
  for (warning in checkpoint$warnings) {
    warning_records[[length(warning_records) + 1L]] <- data.frame(key = checkpoint$records$key[1],
      fold = warning$fold, stage = warning$stage, role = warning$role, message = warning$message)
  }
}
records <- do.call(rbind, records)
stopifnot(nrow(records) == 3600, !anyDuplicated(records[c("key", "method")]))
stopifnot(all(table(records$s, records$method) == 200))
write.csv(records, file.path(output, "replicates.csv"), row.names = FALSE)
write.csv(do.call(rbind, fold_records), file.path(output, "fold_diagnostics.csv"), row.names = FALSE)
write.csv(do.call(rbind, weights), file.path(output, "upstream_weights.csv"), row.names = FALSE)
write.csv(do.call(rbind, warning_records), file.path(output, "warnings.csv"), row.names = FALSE)
write.csv(subset(records, !finite), file.path(output, "failures.csv"), row.names = FALSE)

summaries <- list()
paired <- list()
paired_records <- list()
extreme_records <- list()
for (scale in c(1, 3, 5)) {
  baseline <- subset(records, s == scale & method == "baseline" & finite)
  baseline$squared_error <- (baseline$estimate - baseline$truth)^2
  worst_keys <- baseline$key[head(order(baseline$squared_error, decreasing = TRUE), 5)]
  for (method in diagnostic_methods) {
    attempted <- records[records$s == scale & records$method == method, ]
    finite <- attempted[attempted$finite, ]
    error <- finite$estimate - finite$truth
    n <- length(error)
    rmse <- sqrt(mean(error^2))
    esd <- sd(finite$estimate)
    sorted_error <- sort(error^2, decreasing = TRUE)
    summaries[[length(summaries) + 1L]] <- data.frame(
      s = scale, method = method, attempted = nrow(attempted), finite_n = n,
      failures = nrow(attempted) - n,
      bias = mean(error), bias_mcse = sd(error) / sqrt(n),
      empirical_sd = esd,
      empirical_sd_mcse = sd((error - mean(error))^2) / (2 * esd * sqrt(n)),
      rmse = rmse, rmse_mcse = sd(error^2) / (2 * rmse * sqrt(n)),
      rd_outside = sum(abs(finite$estimate) > 1), minimum = min(finite$estimate), maximum = max(finite$estimate),
      top1_squared_error_fraction = sorted_error[1] / sum(sorted_error),
      top5_squared_error_fraction = sum(head(sorted_error, 5)) / sum(sorted_error)
    )
    if (method == "baseline") next
    matches <- merge(baseline, finite, by = "key", suffixes = c("_baseline", "_replacement"))
    stopifnot(identical(matches$data_hash_baseline, matches$data_hash_replacement),
              identical(matches$fold_hash_baseline, matches$fold_hash_replacement))
    baseline_error <- matches$estimate_baseline - matches$truth_baseline
    replacement_error <- matches$estimate_replacement - matches$truth_replacement
    difference <- replacement_error^2 - baseline_error^2
    extreme <- matches$key %in% worst_keys
    denominator <- length(difference)
    paired[[length(paired) + 1L]] <- data.frame(
      s = scale, method = method, paired_n = denominator,
      mse_difference = mean(difference), mcse = sd(difference) / sqrt(denominator),
      fraction_smaller_absolute_error = mean(abs(replacement_error) < abs(baseline_error)),
      baseline_top5_n = sum(extreme),
      top5_signed_share_of_difference = sum(difference[extreme]) / sum(difference),
      # This is an explicitly labeled diagnostic, not the primary result.
      excluding_baseline_top5_n = sum(!extreme),
      excluding_baseline_top5_difference = mean(difference[!extreme]),
      excluding_baseline_top5_mcse = sd(difference[!extreme]) / sqrt(sum(!extreme))
    )
    paired_records[[length(paired_records) + 1L]] <- data.frame(key = matches$key,
      s = scale, method = method, baseline_estimate = matches$estimate_baseline,
      replacement_estimate = matches$estimate_replacement, squared_error_difference = difference,
      in_baseline_top5 = extreme)
  }

  for (key in worst_keys) {
    checkpoint <- readRDS(file.path(output, "checkpoints", paste0(key, ".rds")))
    p <- checkpoint$predictions
    data <- checkpoint$observed
    score_table <- cbind(key = key, s = scale, data, p)
    for (method in colnames(checkpoint$scores)) {
      score_table[[paste0("score_", method)]] <- checkpoint$scores[, method]
    }
    for (arm in 0:1) {
      true_g <- if (arm == 1) p$true_g else 1 - p$true_g
      fitted_g <- if (arm == 1) p$g else 1 - p$g
      fitted_m <- p[[paste0("m", arm)]]
      true_m <- p[[paste0("true_m", arm)]]
      # Conditional bias of the fitted full-data q, evaluated on held-out X.
      score_table[[paste0("q_conditional_bias", arm)]] <-
        fitted_m + true_g / fitted_g * (true_m - fitted_m) - true_m
      correction <- numeric(nrow(data))
      observed <- which(data$R == 1)
      correction[observed] <- (p[[paste0("q", arm)]][observed] -
        p[[paste0("h", arm)]][observed]) / p$kappa[observed]
      score_table[[paste0("baseline_correction", arm)]] <- correction
      score_table[[paste0("baseline_arm_score", arm)]] <- p[[paste0("h", arm)]] + correction
    }
    close_numeric(score_table$baseline_arm_score1 - score_table$baseline_arm_score0,
                  checkpoint$scores[, "baseline"])
    score_table$baseline_contribution <- score_table$score_baseline / nrow(data)
    rank <- order(abs(score_table$score_baseline), decreasing = TRUE)
    write.csv(score_table[rank, ], file.path(output, paste0(key, "_individual_scores.csv")), row.names = FALSE)
    extreme_records[[length(extreme_records) + 1L]] <- checkpoint$records
  }
}
summary <- do.call(rbind, summaries)
paired <- do.call(rbind, paired)
write.csv(summary, file.path(output, "summary.csv"), row.names = FALSE)
write.csv(paired, file.path(output, "paired_mse.csv"), row.names = FALSE)
write.csv(do.call(rbind, paired_records), file.path(output, "paired_squared_errors.csv"), row.names = FALSE)
write.csv(do.call(rbind, extreme_records), file.path(output, "largest_errors.csv"), row.names = FALSE)
max_error <- max(records$baseline_reconstruction_error, na.rm = TRUE)
stopifnot(max_error < 1e-10)
writeLines(c("COMPLETE: 600 original datasets, 3600 diagnostic/context records, 18 summary rows.",
  paste("Maximum reconstructed-baseline discrepancy:", format(max_error, digits = 16)),
  "All original data/fold/seed identities checked; no estimator refits or new datasets.",
  "Paired difference = replacement squared error minus baseline squared error; negative favors replacement.",
  "All finite extreme estimates retained. Failures and paired denominators explicit."),
  file.path(output, "VERIFIED"))
print(summary[, c("s", "method", "finite_n", "bias", "empirical_sd", "rmse")], row.names = FALSE)
print(paired[, c("s", "method", "paired_n", "mse_difference", "mcse", "top5_signed_share_of_difference")], row.names = FALSE)
