# Diagnostic adapters around the pinned native package. No installed file changes.
source("diagnostics/drcmd_score_replacements/functions.R")
weight_directory <- "diagnostics/drcmd_training_weights"
weight_output <- file.path(weight_directory, "results")

start_weight_audit <- function() {
  study_start_audit()
  # Save the actual inner validation row indices, not just their sizes.
  suppressMessages(trace("CVFolds", exit = quote({
    audit_environment <- get(".gam_audit", .GlobalEnv)
    if (audit_environment$active) {
      f <- returnValue()
      audit_environment$cv[[length(audit_environment$cv) + 1L]] <- list(
        fold = audit_environment$fold, stage = audit_environment$stage,
        role = audit_environment$role, n = N, requested_V = cvControl$V,
        actual_V = length(f), evaluation_counts = lengths(f),
        training_counts = N - lengths(f), valid_rows = f)
    }
  }), where = asNamespace("SuperLearner"), print = FALSE))
  suppressMessages(trace("SL.gam", exit = quote({
    e <- get(".gam_audit", .GlobalEnv)
    if (e$active) {
      model <- returnValue()$fit$object
      e$gam_convergence[[length(e$gam_convergence) + 1L]] <- list(
        fold = e$fold, stage = e$stage, role = e$role,
        n = length(Y), family = family$family,
        converged = model$converged, iterations = model$iter,
        rank = model$rank, positive_weights = sum(obsWeights > 0))
    }
  }), where = asNamespace("SuperLearner"), print = FALSE))
}

refit_weight_variant <- function(data, setting, seed, version) {
  stopifnot(version %in% c("A", "C", "D"))
  namespace <- asNamespace("drcmd")
  native_kappa <- get("est_kappa", namespace)
  kappa_details <- list()
  true_kappa <- population_nuisances(data, setting)$kappa

  replacement <- function(idx, Z, R, r_learners, cv_folds = 5) {
    # Replaying this otherwise unused fit preserves the native RNG consumption.
    # Its predictions are discarded for C/D; no fitted-kappa weights enter them.
    reference_prediction <- native_kappa(idx, Z, R, r_learners, cv_folds)
    e <- get(".gam_audit", .GlobalEnv)
    stopifnot(identical(as.integer(R), as.integer(data$R)))
    fold <- e$fold
    model_details <- NULL
    prediction <- true_kappa
    if (version == "D") {
      e$stage <- "diagnostic_glm_kappa"
      glm_data <- data.frame(R = R, X1 = Z$X1, Y = Z$y)
      stopifnot(identical(glm_data$Y, data$Y))
      model <- glm(R ~ X1 + Y, data = glm_data[idx, , drop = FALSE],
        family = binomial(link = "logit"))
      prediction <- as.numeric(predict(model, newdata = glm_data, type = "response"))
      model_details <- list(coefficients = coef(model), converged = model$converged,
        iterations = model$iter, rank = model$rank, formula = formula(model))
    }
    stopifnot(length(prediction) == nrow(data), all(is.finite(prediction)))
    kappa_details[[fold]] <<- list(training_ids = idx, raw = prediction,
      unused_native_raw = as.numeric(reference_prediction), model = model_details)
    prediction
  }

  if (version != "A") {
    unlockBinding("est_kappa", namespace)
    assign("est_kappa", replacement, envir = namespace)
    lockBinding("est_kappa", namespace)
    on.exit({
      unlockBinding("est_kappa", namespace)
      assign("est_kappa", native_kappa, envir = namespace)
      lockBinding("est_kappa", namespace)
    }, add = TRUE)
  }
  study_context$method <- "drcmd"
  study_audit_reset()
  e <- get(".gam_audit", .GlobalEnv)
  e$gam_convergence <- list()
  e$active <- TRUE
  set_stream(seed)
  fit <- drcmd_point(data)
  e$active <- FALSE
  fit$kappa_details <- kappa_details
  fit$rng_after <- .Random.seed
  fit$version <- version
  fit
}

check_native_replay <- function(replay, saved) {
  close_numeric(c(replay$estimate, replay$se, replay$lower, replay$upper),
    c(saved$estimate, saved$se, saved$lower, saved$upper))
  stopifnot(identical(replay$audit$folds, saved$audit$folds))
  stopifnot(identical(replay$audit$raw, saved$audit$raw))
  for (fold in 1:5) {
    close_numeric(as.matrix(replay$audit$fold_results[[fold]]$nuis),
      as.matrix(saved$audit$fold_results[[fold]]$nuis))
  }
  for (i in seq_along(saved$audit$cv)) {
    original_cv <- saved$audit$cv[[i]]
    stopifnot(identical(replay$audit$cv[[i]][names(original_cv)], original_cv))
  }
}

check_matching_splits <- function(fit, replay) {
  stopifnot(identical(fit$audit$folds, replay$audit$folds))
  for (i in seq_along(fit$audit$cv)) {
    current <- fit$audit$cv[[i]]
    baseline <- replay$audit$cv[[i]]
    stopifnot(identical(current, baseline))
  }
  if (is.finite(fit$estimate)) {
    stopifnot(length(fit$audit$cv) == 30L)
    stopifnot(identical(fit$rng_after, replay$rng_after))
  }
}

extract_weight_predictions <- function(fit, data, setting, version) {
  n <- nrow(data)
  truth <- population_nuisances(data, setting)
  predictions <- data.frame(row = seq_len(n), fold = NA_integer_,
    true_g = truth$g, true_kappa = truth$kappa)
  for (name in c("kappa", "g", "kappa_raw", "g_raw", "m0", "m1", "q0", "q1",
      "h0", "h1", "center0", "center1", "score0", "score1", "score")) {
    predictions[[name]] <- NA_real_
  }
  weights <- list()
  for (fold in seq_along(fit$audit$fold_results)) {
    held_out <- fit$audit$folds[[fold]]$test
    train <- fit$audit$folds[[fold]]$train
    fold_result <- fit$audit$fold_results[[fold]]
    center <- fit$audit$centering[[fold]]
    nuis <- fold_result$nuis
    stopifnot(identical(fold_result$idx, held_out), identical(center$training_ids, train))
    predictions$fold[held_out] <- fold
    predictions$kappa[held_out] <- nuis$kappa_hat
    predictions$g[held_out] <- nuis$g_hat
    for (target in c("truncate_r", "truncate_g")) {
      raw <- Filter(function(x) x$fold == fold && x$target == target, fit$audit$raw)[[1]]$raw
      column <- if (target == "truncate_r") "kappa_raw" else "g_raw"
      predictions[[column]][held_out] <- raw[held_out]
      if (target == "truncate_r") {
        training_kappa <- pmin(.99, pmax(.01, raw[train]))
        expected_weights <- data$R[train] / training_kappa
        for (stage in c("est_m_a", "est_g")) {
          sl <- Filter(function(x) x$fold == fold && x$stage == stage, fit$audit$sl)
          stopifnot(length(sl) == 1L)
          close_numeric(sl[[1]]$weights, expected_weights)
          weights[[length(weights) + 1L]] <- data.frame(version = version, fold = fold,
            stage = stage, training_n = length(train), observed_n = sum(data$R[train]),
            observed0 = sum(data$R[train] == 1 & data$A_obs[train] == 0, na.rm = TRUE),
            observed1 = sum(data$R[train] == 1 & data$A_obs[train] == 1, na.rm = TRUE),
            ess = sum(expected_weights)^2 / sum(expected_weights^2),
            maximum = max(expected_weights), kappa_min = min(training_kappa),
            kappa_truncated = sum(raw[train] != training_kappa))
        }
      }
    }
    if (version %in% c("C", "D")) {
      detail <- fit$kappa_details[[fold]]
      stopifnot(identical(detail$training_ids, train))
      close_numeric(nuis$kappa_hat, pmin(.99, pmax(.01, detail$raw[held_out])))
      if (version == "C") close_numeric(detail$raw, truth$kappa)
    }
    for (arm in 0:1) {
      m <- nuis[[paste0("m_", arm, "_hat")]]
      g <- if (arm == 1) nuis$g_hat else 1 - nuis$g_hat
      q <- observed_q(data[held_out, ], arm, m, g)
      plugin <- rep(center[[paste0("plugin", arm)]], length(held_out))
      h_centered <- nuis[[paste0("varphi_", arm, "_hat")]]
      score <- centered_arm_score(data[held_out, ], q, h_centered, plugin, nuis$kappa_hat)
      close_numeric(score, fold_result$ics[[paste0("psi_", arm, "_ic")]] + plugin)
      for (name in c("m", "q")) predictions[[paste0(name, arm)]][held_out] <- get(name)
      predictions[[paste0("h", arm)]][held_out] <- h_centered + plugin
      predictions[[paste0("center", arm)]][held_out] <- plugin
      predictions[[paste0("score", arm)]][held_out] <- score
    }
  }
  predictions$score <- predictions$score1 - predictions$score0
  if (is.finite(fit$estimate)) close_numeric(mean(predictions$score), fit$estimate)
  list(predictions = predictions, weights = if (length(weights)) do.call(rbind, weights) else NULL)
}

weight_source_hashes <- function() {
  tools::md5sum(c(file.path(weight_directory, c("functions.R", "run.R")),
    "diagnostics/drcmd_score_replacements/functions.R", names(source_fingerprints())))
}

run_weight_attempt <- function(index, manifest) {
  job <- manifest$jobs[index, ]
  setting <- manifest$settings[job$setting, ]
  directory <- file.path(weight_output, "checkpoints", job$key)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  previous_path <- file.path("diagnostics/drcmd_score_replacements/results/checkpoints",
    paste0(job$key, ".rds"))
  inputs <- c(previous_path, vapply(c("data", "folds", "drcmd", "complete"),
    function(part) checkpoint_path(job, part), ""))
  input_hashes <- tools::md5sum(inputs)
  source_hashes <- weight_source_hashes()
  final <- file.path(directory, "complete.rds")
  if (file.exists(final)) {
    cached <- readRDS(final)
    stopifnot(identical(cached$input_hashes, input_hashes), identical(cached$source_hashes, source_hashes))
    return(invisible(NULL))
  }
  previous <- readRDS(previous_path)
  original <- readRDS(checkpoint_path(job, "drcmd"))
  data_checkpoint <- readRDS(checkpoint_path(job, "data"))
  data <- data_checkpoint$observed
  folds <- readRDS(checkpoint_path(job, "folds"))
  seeds <- manifest$seeds[[index]]
  stopifnot(identical(data, previous$observed), identical(folds, previous$folds),
    identical(seeds, previous$seeds), identical(data_checkpoint$hash, object_md5(data)))
  close_numeric(original$estimate, previous$records$estimate[previous$records$method == "baseline"])
  close_numeric(mean(previous$scores[, "true_kappa"]),
    previous$records$estimate[previous$records$method == "true_kappa"])

  fits <- list()
  for (version in c("A", "C", "D")) {
    path <- file.path(directory, paste0(version, ".rds"))
    if (file.exists(path)) {
      checkpoint <- readRDS(path)
      stopifnot(identical(checkpoint$source_hashes, source_hashes),
        identical(checkpoint$input_hashes, input_hashes))
      fit <- checkpoint$fit
    } else {
      cat(format(Sys.time()), job$key, version, "start\n")
      flush.console()
      fit <- refit_weight_variant(data, setting, seeds$drcmd, version)
      atomic_save(list(fit = fit, source_hashes = source_hashes, input_hashes = input_hashes), path)
    }
    if (version == "A") check_native_replay(fit, original)
    if (version != "A") check_matching_splits(fit, fits$A)
    fits[[version]] <- fit
  }

  extracted <- lapply(names(fits), function(version) extract_weight_predictions(
    fits[[version]], data, setting, version))
  names(extracted) <- names(fits)
  # A and B estimates are reused, not replaced with the verification replay.
  extracted$B <- extracted$A
  extracted$B$weights$version <- "B"
  extracted$B$predictions$kappa <- pmin(.99, pmax(.01, previous$predictions$true_kappa))
  extracted$B$predictions$kappa_raw <- previous$predictions$true_kappa
  extracted$B$predictions$score <- previous$scores[, "true_kappa"]
  for (arm in 0:1) {
    p <- extracted$B$predictions
    extracted$B$predictions[[paste0("score", arm)]] <- centered_arm_score(data,
      p[[paste0("q", arm)]], p[[paste0("h", arm)]] - p[[paste0("center", arm)]],
      p[[paste0("center", arm)]], p$kappa)
  }
  close_numeric(extracted$A$predictions$score, previous$scores[, "baseline"])
  estimates <- c(A = original$estimate,
    B = previous$records$estimate[previous$records$method == "true_kappa"],
    C = fits$C$estimate, D = fits$D$estimate)
  records <- data.frame(key = job$key, s = setting$level, n = setting$n, rep = job$rep,
    truth = setting$truth, version = names(estimates), estimate = unname(estimates),
    finite = is.finite(estimates), failure_reason = c(original$fit$error, original$fit$error,
      fits$C$fit$error, fits$D$fit$error),
    seconds = c(0, 0, fits$C$fit$seconds, fits$D$fit$seconds),
    data_hash = object_md5(data), fold_hash = object_md5(folds),
    data_seed = paste(seeds$data, collapse = " "), fitting_seed = paste(seeds$drcmd, collapse = " "),
    missing_share = mean(data$R == 0),
    replay_error = abs(fits$A$estimate - original$estimate))
  for (version in c("A", "B", "C", "D")) {
    if (is.finite(estimates[version])) {
      close_numeric(mean(extracted[[version]]$predictions$score), unname(estimates[version]))
    }
  }
  stopifnot(identical(input_hashes, tools::md5sum(inputs)))
  atomic_save(list(records = records, extracted = extracted, folds = folds, seeds = seeds,
    input_hashes = input_hashes, source_hashes = source_hashes), final)
  cat(job$key, "A/B verified, C/D saved\n")
  flush.console()
}
