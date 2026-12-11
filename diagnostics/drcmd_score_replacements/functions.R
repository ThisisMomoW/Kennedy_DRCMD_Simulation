# Diagnostic-only replacements. Truth never enters the original fitted estimators.
diagnostic_methods <- c("baseline", "true_kappa", "exact_h_fitted", "true_kappa_exact_h", "all_oracle", "kennedy_direct")
diagnostic_labels <- c(
  baseline = "DRCMD baseline",
  true_kappa = "True final kappa",
  exact_h_fitted = "Exact h of fitted q",
  true_kappa_exact_h = "True final kappa + exact h",
  all_oracle = "All true nuisances",
  kennedy_direct = "Kennedy direct GAM"
)

population_nuisances <- function(data, setting) {
  probabilities <- dgp_function(setting$group)(data, setting)
  outcome_probability <- probabilities$g * probabilities$m1 +
    (1 - probabilities$g) * probabilities$m0
  likelihood_a1 <- ifelse(data$Y == 1, probabilities$m1, 1 - probabilities$m1)
  likelihood <- ifelse(data$Y == 1, outcome_probability, 1 - outcome_probability)
  lambda1 <- probabilities$g * likelihood_a1 / likelihood
  kappa <- plogis(setting$c + probabilities$scale * (0.4 * data$X1 + 0.2 * data$Y))
  data.frame(g = probabilities$g, m0 = probabilities$m0, m1 = probabilities$m1,
             lambda1 = lambda1, kappa = kappa)
}

conditional_q <- function(y, m, g, lambda) {
  # Conditional on the training data, the fitted m and g are fixed functions.
  m + lambda * (y - m) / g
}

observed_q <- function(data, arm, m, g) {
  q <- rep(NA_real_, nrow(data))
  observed <- which(data$R == 1)
  q[observed] <- m[observed] + (data$A_obs[observed] == arm) *
    (data$Y[observed] - m[observed]) / g[observed]
  q
}

centered_arm_score <- function(data, q, h_centered, center, kappa) {
  # Keep the native plugin + R/kappa * phi - (R/kappa - 1) * varphi arithmetic.
  ratio <- data$R / kappa
  weighted_phi <- numeric(nrow(data))
  observed <- which(data$R == 1)
  weighted_phi[observed] <- ratio[observed] * (q[observed] - center[observed])
  center + weighted_phi - (ratio - 1) * h_centered
}

quantile_or_na <- function(x, probability) {
  if (!length(x)) return(NA_real_)
  unname(quantile(x, probability))
}

fold_diagnostics <- function(data, predictions, scores, key, scale) {
  rows <- list()
  for (fold in 1:5) {
    held_out <- which(predictions$fold == fold)
    training <- which(predictions$fold != fold)
    observed <- held_out[data$R[held_out] == 1]
    weight <- data$R[held_out] / predictions$kappa[held_out]
    for (arm in 0:1) {
      m <- predictions[[paste0("m", arm)]][held_out]
      true_m <- predictions[[paste0("true_m", arm)]][held_out]
      g <- if (arm == 1) predictions$g[held_out] else 1 - predictions$g[held_out]
      true_g <- if (arm == 1) predictions$true_g[held_out] else 1 - predictions$true_g[held_out]
      h_hat <- predictions[[paste0("h", arm)]][held_out]
      h_fitted <- predictions[[paste0("h_fitted", arm)]][held_out]
      h_oracle <- predictions[[paste0("h_oracle", arm)]][held_out]
      residual <- predictions[[paste0("q", arm)]][observed] -
        predictions[[paste0("h", arm)]][observed]
      correction <- residual / predictions$kappa[observed]
      rows[[length(rows) + 1L]] <- data.frame(
        key = key, s = scale, fold = fold, arm = arm,
        training_n = length(training), evaluation_n = length(held_out),
        training_observed0 = sum(data$R[training] == 1 & data$A_obs[training] == 0, na.rm = TRUE),
        training_observed1 = sum(data$R[training] == 1 & data$A_obs[training] == 1, na.rm = TRUE),
        evaluation_observed = length(observed),
        kappa_raw_min = min(predictions$kappa_raw[held_out]),
        kappa_raw_max = max(predictions$kappa_raw[held_out]),
        kappa_min = min(predictions$kappa[held_out]),
        true_kappa_min = min(predictions$true_kappa[held_out]),
        kappa_truncated = sum(predictions$kappa_raw[held_out] != predictions$kappa[held_out]),
        g_raw_min = min(predictions$g_raw[held_out]),
        g_raw_max = max(predictions$g_raw[held_out]),
        g_min = min(g),
        g_truncated = sum(predictions$g_raw[held_out] != predictions$g[held_out]),
        kappa_mse = mean((predictions$kappa[held_out] - predictions$true_kappa[held_out])^2),
        propensity_mse = mean((g - true_g)^2), outcome_mse = mean((m - true_m)^2),
        h_fitted_target_mse = mean((h_hat - h_fitted)^2),
        h_true_target_mse = mean((h_hat - h_oracle)^2),
        weight_max = max(weight), weight_p99 = quantile_or_na(weight, .99),
        effective_observed_n = if (sum(weight^2) > 0) sum(weight)^2 / sum(weight^2) else 0,
        q_residual_abs_max = if (length(residual)) max(abs(residual)) else NA_real_,
        weighted_residual_abs_max = if (length(correction)) max(abs(correction)) else NA_real_,
        baseline_score_abs_max = max(abs(scores[held_out, "baseline"])),
        baseline_signed_contribution = sum(scores[held_out, "baseline"]) / nrow(data)
      )
    }
  }
  do.call(rbind, rows)
}

diagnose_saved_attempt <- function(index, manifest, saved_results) {
  job <- manifest$jobs[index, ]
  setting <- manifest$settings[job$setting, ]
  paths <- vapply(c("data", "folds", "drcmd", "direct_m_gam", "complete"),
    function(part) checkpoint_path(job, part), "")
  input_hashes <- tools::md5sum(paths)
  data_checkpoint <- readRDS(paths["data"])
  data <- data_checkpoint$observed
  folds <- readRDS(paths["folds"])
  native <- readRDS(paths["drcmd"])
  metadata <- readRDS(paths["complete"])
  verify_folds(folds, nrow(data))
  stopifnot(identical(object_md5(data), metadata$data_hash),
            identical(object_md5(folds), metadata$fold_hash),
            identical(metadata$seeds, manifest$seeds[[index]]),
            identical(folds, native$audit$folds))
  truth <- population_nuisances(data, setting)
  n <- nrow(data)
  scores <- matrix(NA_real_, n, 5, dimnames = list(NULL, diagnostic_methods[1:5]))
  predictions <- data.frame(row = seq_len(n), fold = NA_integer_)
  predictions <- cbind(predictions, setNames(truth, paste0("true_", names(truth))))
  for (name in c("kappa", "g", "kappa_raw", "g_raw", "m0", "m1", "center0", "center1", "q0", "q1", "h0", "h1", "h_fitted0", "h_fitted1", "h_oracle0", "h_oracle1")) {
    predictions[[name]] <- NA_real_
  }

  # All-oracle benchmark: untruncated true g, kappa, m and E[q_true | X,Y].
  # The current DGP's true probabilities are inside the practical [.01,.99] cutoffs.
  oracle_scores <- matrix(NA_real_, n, 2)
  for (arm in 0:1) {
    true_g <- if (arm == 1) truth$g else 1 - truth$g
    true_lambda <- if (arm == 1) truth$lambda1 else 1 - truth$lambda1
    true_m <- truth[[paste0("m", arm)]]
    q <- observed_q(data, arm, true_m, true_g)
    h <- conditional_q(data$Y, true_m, true_g, true_lambda)
    center <- rep(setting[[paste0("risk", arm)]], n)
    oracle_scores[, arm + 1] <- centered_arm_score(data, q, h - center, center, truth$kappa)
    predictions[[paste0("h_oracle", arm)]] <- h
  }
  scores[, "all_oracle"] <- oracle_scores[, 2] - oracle_scores[, 1]

  baseline_ok <- is.finite(native$estimate) && !is.null(native$fit$value)
  reconstruction_error <- NA_real_
  upstream_weights <- list()
  if (baseline_ok) {
    for (fold in seq_along(folds)) {
      held_out <- folds[[fold]]$test
      fitted <- native$audit$fold_results[[fold]]
      centers <- native$audit$centering[[fold]]
      stopifnot(identical(fitted$idx, held_out), identical(centers$training_ids, folds[[fold]]$train))
      nuis <- fitted$nuis
      predictions$fold[held_out] <- fold
      predictions$kappa[held_out] <- nuis$kappa_hat
      predictions$g[held_out] <- nuis$g_hat
      predictions$m0[held_out] <- nuis$m_0_hat
      predictions$m1[held_out] <- nuis$m_1_hat
      for (target in c("truncate_r", "truncate_g")) {
        raw <- Filter(function(x) x$fold == fold && x$target == target, native$audit$raw)
        stopifnot(length(raw) == 1L)
        column <- if (target == "truncate_r") "kappa_raw" else "g_raw"
        predictions[[column]][held_out] <- raw[[1]]$raw[held_out]
      }
      data_fold <- data[held_out, ]
      truth_fold <- truth[held_out, ]
      arm_scores <- array(NA_real_, c(length(held_out), 2, 4))
      for (arm in 0:1) {
        mean_prediction <- nuis[[paste0("m_", arm, "_hat")]]
        propensity <- if (arm == 1) nuis$g_hat else 1 - nuis$g_hat
        lambda <- if (arm == 1) truth_fold$lambda1 else 1 - truth_fold$lambda1
        center <- rep(centers[[paste0("plugin", arm)]], length(held_out))
        q <- observed_q(data_fold, arm, mean_prediction, propensity)
        h_centered <- nuis[[paste0("varphi_", arm, "_hat")]]
        h_exact <- conditional_q(data_fold$Y, mean_prediction, propensity, lambda)

        # Independently enumerate A=a and A!=a for the fitted pseudo-outcome target.
        q_if_arm <- mean_prediction + (data_fold$Y - mean_prediction) / propensity
        enumerated_h <- lambda * q_if_arm + (1 - lambda) * mean_prediction
        close_numeric(h_exact, enumerated_h)
        observed <- which(data_fold$R == 1)
        close_numeric(q[observed] - center[observed],
                      nuis[[paste0("phi_", arm, "_hat")]][observed])

        true_kappa <- pmin(.99, pmax(.01, truth_fold$kappa))
        arm_scores[, arm + 1, 1] <- centered_arm_score(data_fold, q, h_centered, center, nuis$kappa_hat)
        arm_scores[, arm + 1, 2] <- centered_arm_score(data_fold, q, h_centered, center, true_kappa)
        arm_scores[, arm + 1, 3] <- centered_arm_score(data_fold, q, h_exact - center, center, nuis$kappa_hat)
        arm_scores[, arm + 1, 4] <- centered_arm_score(data_fold, q, h_exact - center, center, true_kappa)
        close_numeric(arm_scores[, arm + 1, 1], fitted$ics[[paste0("psi_", arm, "_ic")]] + center)
        predictions[[paste0("center", arm)]][held_out] <- center
        predictions[[paste0("q", arm)]][held_out] <- q
        predictions[[paste0("h", arm)]][held_out] <- h_centered + center
        predictions[[paste0("h_fitted", arm)]][held_out] <- h_exact
      }
      for (version in 1:4) scores[held_out, version] <- arm_scores[, 2, version] - arm_scores[, 1, version]
    }
    close_numeric(predictions$kappa, pmin(.99, pmax(.01, predictions$kappa_raw)))
    close_numeric(predictions$g, pmin(.99, pmax(.01, predictions$g_raw)))
    reconstruction_error <- abs(mean(scores[, "baseline"]) - native$estimate)
    close_numeric(mean(scores[, "baseline"]), native$estimate)
    original_row <- saved_results[saved_results$key == job$key & saved_results$method == "drcmd", ]
    close_numeric(native$estimate, original_row$estimate)
    close_numeric(native$se, original_row$se)
    for (fit in native$audit$sl) {
      if (!fit$stage %in% c("est_g", "est_m_a")) next
      weight <- fit$weights
      upstream_weights[[length(upstream_weights) + 1L]] <- data.frame(
        key = job$key, fold = fit$fold, stage = fit$stage, rows = length(weight),
        positive = sum(weight > 0), maximum = max(weight),
        p99 = quantile_or_na(weight, .99), effective_n = sum(weight)^2 / sum(weight^2)
      )
    }
  }

  estimates <- colMeans(scores)
  context <- saved_results[saved_results$key == job$key & saved_results$method == "direct_m_gam", ]
  stopifnot(nrow(context) == 1L, identical(context$data_hash, metadata$data_hash), identical(context$fold_hash, metadata$fold_hash))
  estimates <- c(estimates, kennedy_direct = context$estimate)
  failures <- rep("", length(estimates))
  failures[1:4] <- if (baseline_ok) "" else paste("original_drcmd_fit_failed:", native$fit$error)
  failures[6] <- if (context$point_valid) "" else paste(context$failure_type, context$error)
  records <- data.frame(
    key = job$key, scenario = setting$scenario, n = n, s = setting$level, rep = job$rep,
    truth = setting$truth, method = names(estimates), estimate = unname(estimates),
    finite = is.finite(estimates), failure_reason = failures,
    realized_missingness = mean(data$R == 0),
    observed0 = sum(data$R == 1 & data$A_obs == 0, na.rm = TRUE),
    observed1 = sum(data$R == 1 & data$A_obs == 1, na.rm = TRUE),
    data_hash = metadata$data_hash, fold_hash = metadata$fold_hash,
    generation_seed = paste(metadata$seeds$data, collapse = " "),
    drcmd_seed = paste(metadata$seeds$drcmd, collapse = " "),
    baseline_reconstruction_error = reconstruction_error,
    baseline_warning_count = length(native$fit$warnings)
  )
  list(records = records, scores = scores, predictions = predictions, observed = data,
       folds = folds, seeds = metadata$seeds, input_hashes = input_hashes,
       fold_diagnostics = if (baseline_ok) fold_diagnostics(data, predictions, scores, job$key, setting$level) else NULL,
       upstream_weights = if (length(upstream_weights)) do.call(rbind, upstream_weights) else NULL,
       warnings = native$fit$warning_details, original_failure = native$fit$error,
       native_runtime = native$fit$seconds)
}
