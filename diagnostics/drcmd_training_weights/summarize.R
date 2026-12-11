source("R/load.R")
source("diagnostics/drcmd_training_weights/functions.R")
invisible(check_study())
keys <- list.files(file.path(weight_output, "checkpoints"))
stopifnot(length(keys) == 400, file.exists(file.path(weight_output, "VERIFIED")))
records <- predictions <- weights <- warnings <- convergence <- logistic <- list()
for (key in keys) {
  directory <- file.path(weight_output, "checkpoints", key)
  checkpoint <- readRDS(file.path(directory, "complete.rds"))
  stopifnot(identical(checkpoint$source_hashes, weight_source_hashes()))
  stopifnot(identical(checkpoint$input_hashes, tools::md5sum(names(checkpoint$input_hashes))))
  records[[key]] <- checkpoint$records
  scale <- checkpoint$records$s[1]
  for (version in c("A", "B", "C", "D")) {
    extracted <- checkpoint$extracted[[version]]
    predictions[[length(predictions) + 1L]] <- cbind(key = key, s = scale,
      version = version, extracted$predictions)
    if (!is.null(extracted$weights)) {
      weights[[length(weights) + 1L]] <- cbind(key = key, s = scale, extracted$weights)
    }
    if (version == "B") next
    fit <- readRDS(file.path(directory, paste0(version, ".rds")))$fit
    for (warning in fit$fit$warning_details) {
      purpose <- if (version != "A" && warning$stage == "est_kappa") {
        "unused_native_kappa_rng_replay"
      } else "estimation"
      warnings[[length(warnings) + 1L]] <- data.frame(key = key, s = scale,
        version = version, fold = warning$fold, stage = warning$stage,
        role = warning$role, purpose = purpose, message = warning$message)
    }
    for (model in fit$audit$gam_convergence) {
      value_or_na <- function(x) if (length(x)) x[1] else NA
      convergence[[length(convergence) + 1L]] <- data.frame(key = key, s = scale,
        version = version, fold = model$fold, stage = model$stage, role = model$role,
        n = model$n, family = model$family, converged = value_or_na(model$converged),
        iterations = value_or_na(model$iterations), rank = value_or_na(model$rank),
        positive_weights = model$positive_weights)
    }
    if (version == "D") {
      for (fold in seq_along(fit$kappa_details)) {
        model <- fit$kappa_details[[fold]]$model
        logistic[[length(logistic) + 1L]] <- data.frame(key = key, s = scale,
          fold = fold, converged = model$converged, iterations = model$iterations,
          intercept = unname(model$coefficients["(Intercept)"]),
          x1 = unname(model$coefficients["X1"]), y = unname(model$coefficients["Y"]))
      }
    }
  }
}
records <- do.call(rbind, records)
predictions <- do.call(rbind, predictions)
weights <- do.call(rbind, weights)
stopifnot(nrow(records) == 1600, !anyDuplicated(records[c("key", "version")]))
stopifnot(all(table(records$s, records$version) == 200))
write.csv(records, file.path(weight_output, "replicates.csv"), row.names = FALSE)
write.csv(subset(records, !finite), file.path(weight_output, "failures.csv"), row.names = FALSE)
write.csv(predictions, file.path(weight_output, "held_out_predictions.csv"), row.names = FALSE)
write.csv(weights, file.path(weight_output, "training_weights.csv"), row.names = FALSE)
for (name in c("warnings", "convergence", "logistic")) {
  table <- do.call(rbind, get(name))
  if (is.null(table)) table <- data.frame()
  write.csv(table, file.path(weight_output, paste0(name, ".csv")), row.names = FALSE)
}

summaries <- propensity <- ess <- pairs <- pair_records <- list()
baseline_top5 <- list()
for (scale in c(1, 5)) {
  baseline <- subset(records, s == scale & version == "A" & finite)
  baseline_error <- (baseline$estimate - baseline$truth)^2
  worst_keys <- baseline$key[head(order(baseline_error, decreasing = TRUE), 5)]
  baseline_top5[[as.character(scale)]] <- data.frame(s = scale, rank = 1:5, key = worst_keys)
  for (version in c("A", "B", "C", "D")) {
    attempted <- records[records$s == scale & records$version == version, ]
    finite <- attempted[attempted$finite, ]
    error <- finite$estimate - finite$truth
    count <- length(error)
    rmse <- sqrt(mean(error^2))
    sorted_error <- sort(error^2, decreasing = TRUE)
    summaries[[length(summaries) + 1L]] <- data.frame(s = scale, version = version,
      attempted = nrow(attempted), finite_n = count, failures = nrow(attempted) - count,
      bias = mean(error), bias_mcse = sd(error) / sqrt(count),
      empirical_sd = sd(finite$estimate), rmse = rmse,
      rmse_mcse = sd(error^2) / (2 * rmse * sqrt(count)),
      rd_outside = sum(abs(finite$estimate) > 1), minimum = min(finite$estimate),
      maximum = max(finite$estimate), top1_share = sorted_error[1] / sum(sorted_error),
      top5_share = sum(head(sorted_error, 5)) / sum(sorted_error))

    # Primary propensity diagnostic uses held-out rows from successful fits only.
    held_out <- predictions[predictions$s == scale & predictions$version == version &
      predictions$key %in% finite$key, ]
    central <- held_out$true_g >= .4 & held_out$true_g <= .6 & is.finite(held_out$g)
    lower <- sum(held_out$g[central] <= .01)
    upper <- sum(held_out$g[central] >= .99)
    propensity[[length(propensity) + 1L]] <- data.frame(s = scale, version = version,
      successful_replicates = count, lower_n = lower, upper_n = upper,
      boundary_n = lower + upper, denominator = sum(central),
      boundary_proportion = (lower + upper) / sum(central),
      g_mse = mean((held_out$g - held_out$true_g)^2))
    # m and g receive the same weights, so report one ESS per outer training fold.
    fold_weights <- weights[weights$s == scale & weights$version == version &
      weights$stage == "est_g" & weights$key %in% finite$key, ]
    ess[[length(ess) + 1L]] <- data.frame(s = scale, version = version,
      fold_n = nrow(fold_weights), mean_ess = mean(fold_weights$ess),
      median_ess = median(fold_weights$ess), min_ess = min(fold_weights$ess),
      p10_ess = unname(quantile(fold_weights$ess, .1)),
      mean_observed = mean(fold_weights$observed_n),
      maximum_weight = max(fold_weights$maximum))
  }

  for (comparison in list(c("C", "B"), c("D", "A"), c("D", "C"))) {
    first <- subset(records, s == scale & version == comparison[1] & finite)
    second <- subset(records, s == scale & version == comparison[2] & finite)
    matched <- merge(first, second, by = "key", suffixes = c("_first", "_second"))
    stopifnot(identical(matched$data_hash_first, matched$data_hash_second),
      identical(matched$fold_hash_first, matched$fold_hash_second))
    first_error <- matched$estimate_first - matched$truth_first
    second_error <- matched$estimate_second - matched$truth_second
    difference <- first_error^2 - second_error^2
    top5 <- matched$key %in% worst_keys
    count <- length(difference)
    pairs[[length(pairs) + 1L]] <- data.frame(s = scale,
      comparison = paste(comparison, collapse = "_minus_"), paired_n = count,
      mse_difference = mean(difference), mcse = sd(difference) / sqrt(count),
      smaller_absolute_error_n = sum(abs(first_error) < abs(second_error)),
      smaller_absolute_error_fraction = mean(abs(first_error) < abs(second_error)),
      baseline_top5_paired_n = sum(top5),
      top5_mse_contribution = sum(difference[top5]) / count,
      top5_signed_share = sum(difference[top5]) / sum(difference),
      remaining_paired_n = sum(!top5), remaining_mse_difference = mean(difference[!top5]),
      remaining_mcse = sd(difference[!top5]) / sqrt(sum(!top5)))
    pair_records[[length(pair_records) + 1L]] <- data.frame(key = matched$key, s = scale,
      comparison = paste(comparison, collapse = "_minus_"), difference = difference,
      baseline_top5 = top5)
  }
}
for (name in c("summaries", "propensity", "ess", "pairs", "pair_records", "baseline_top5")) {
  table <- do.call(rbind, get(name))
  filename <- switch(name, summaries = "summary", pairs = "paired_mse", name)
  write.csv(table, file.path(weight_output, paste0(filename, ".csv")), row.names = FALSE)
}

example <- subset(predictions, key == "e05_r0087" & row == 272)
example <- example[match(c("A", "B", "C", "D"), example$version), ]
estimates <- subset(records, key == "e05_r0087")
stopifnot(all(example$fold == 5), nrow(example) == 4)
row_table <- data.frame(version = example$version, fitted_g1 = example$g,
  fitted_m1 = example$m1, q1 = example$q1, fitted_h1 = example$h1,
  final_kappa = example$kappa, row_rd_contribution = example$score / 500,
  replicate_estimate = estimates$estimate[match(example$version, estimates$version)],
  true_g1 = example$true_g, true_kappa = example$true_kappa)
write.csv(row_table, file.path(weight_output, "row_272.csv"), row.names = FALSE)
extreme_keys <- unique(do.call(rbind, baseline_top5)$key)
write.csv(subset(predictions, key %in% extreme_keys),
  file.path(weight_output, "baseline_top5_individual_scores.csv"), row.names = FALSE)
print(do.call(rbind, summaries))
print(do.call(rbind, pairs))
print(row_table)
