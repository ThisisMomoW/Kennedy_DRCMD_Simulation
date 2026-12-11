# Feasible propensity-learner comparison. Truth is used only after fitting.
source("diagnostics/drcmd_training_weights/functions.R")
feasible_directory <- "diagnostics/drcmd_feasible_logistic_g"
feasible_output <- file.path(feasible_directory, "results")

start_feasible_audit <- function() {
  start_weight_audit()
  suppressMessages(trace("get_nuisance_ests", exit = quote({
    e <- get(".gam_audit", .GlobalEnv)
    if (e$active) e$full_nuisance[[e$fold]] <- returnValue()
  }), where = asNamespace("drcmd"), print = FALSE))
  # Preserve the native stage/count trace when adding the RNG snapshot.
  suppressMessages(trace("est_g", tracer = quote({
    e <- get(".gam_audit", .GlobalEnv)
    if (e$active) {
      e$counts["est_g"] <- e$counts["est_g"] + 1L
      e$stage <- "est_g"
      e$role <- ""
      e$g_rng[[e$fold]] <- .Random.seed
    }
  }), where = asNamespace("drcmd"), print = FALSE))
  suppressMessages(trace("est_varphi_main", tracer = quote({
    e <- get(".gam_audit", .GlobalEnv)
    if (e$active) e$h_rng[[e$fold]] <- .Random.seed
  }), where = asNamespace("drcmd"), print = FALSE))
}

# The native est_g supplies R/kappa to SuperLearner. Remove zero-weight rows
# inside its learner, so every fitted logistic model uses observed A labels only.
SL.observed_weighted_glm <- function(Y, X, newX, family, obsWeights, ...) {
  stopifnot(identical(names(X), c("X1", "X2")),
    family$family == "binomial", family$link == "logit")
  observed <- which(obsWeights > 0)
  fitted <- SuperLearner::SL.glm(Y = Y[observed],
    X = X[observed, , drop = FALSE], newX = newX, family = family,
    obsWeights = obsWeights[observed])
  model <- fitted$fit$object
  close_numeric(as.numeric(model$prior.weights), as.numeric(obsWeights[observed]))
  stopifnot(identical(as.numeric(model$y), as.numeric(Y[observed])))
  e <- get(".gam_audit", .GlobalEnv)
  if (e$active) {
    e$logistic_models[[length(e$logistic_models) + 1L]] <- list(
      fold = e$fold, input_n = length(Y), observed_n = length(observed),
      row_ids = rownames(X)[observed], response = Y[observed],
      weights = obsWeights[observed], prior_weights = model$prior.weights,
      coefficients = coef(model), converged = model$converged,
      iterations = model$iter, rank = model$rank, formula = formula(model))
  }
  fitted
}

feasible_sources <- function() {
  tools::md5sum(c(file.path(feasible_directory, c("functions.R", "run.R")),
    "diagnostics/drcmd_training_weights/functions.R",
    "diagnostics/drcmd_score_replacements/functions.R", names(source_fingerprints())))
}

replay_feasible_baseline <- function(data, seed) {
  study_context$method <- "drcmd"
  study_audit_reset()
  e <- get(".gam_audit", .GlobalEnv)
  e$active <- TRUE
  set_stream(seed)
  fitted <- drcmd_point(data)
  e$active <- FALSE
  fitted$rng_after <- .Random.seed
  fitted
}

fit_feasible_logistic_g <- function(data, seed, replay) {
  namespace <- asNamespace("drcmd")
  native_upstream <- get("get_nuisance_ests", namespace)
  replacement <- function(idx, Y, A, X, Z, R, m_learners, g_learners,
      r_learners, Rprobs, cutoff, cv_folds = 5, quiet = TRUE) {
    e <- get(".gam_audit", .GlobalEnv)
    fold <- e$fold
    stopifnot(identical(idx, replay$audit$folds[[fold]]$train),
      identical(as.integer(R), as.integer(data$R)), cutoff == .01,
      identical(g_learners, "SL.observed_weighted_glm"), all(is.na(Rprobs)))
    upstream <- replay$audit$full_nuisance[[fold]]
    raw_kappa <- Filter(function(x) x$fold == fold && x$target == "truncate_r",
      replay$audit$raw)[[1]]$raw
    kappa <- get("truncate_r", namespace)(raw_kappa, cutoff)
    close_numeric(as.numeric(kappa), as.numeric(upstream$kappa_hat))
    # Skip unchanged kappa/m fits and restore the RNG immediately before g's CV.
    set_stream(replay$audit$g_rng[[fold]])
    g <- get("est_g", namespace)(idx, A, X, R, kappa, g_learners, cv_folds)
    g <- get("truncate_g", namespace)(g, cutoff)
    result <- list(kappa_hat = upstream$kappa_hat,
      m_a_hat = upstream$m_a_hat, g_hat = g)
    e$full_nuisance[[fold]] <- result
    result
  }
  unlockBinding("get_nuisance_ests", namespace)
  assign("get_nuisance_ests", replacement, envir = namespace)
  lockBinding("get_nuisance_ests", namespace)
  on.exit({
    unlockBinding("get_nuisance_ests", namespace)
    assign("get_nuisance_ests", native_upstream, envir = namespace)
    lockBinding("get_nuisance_ests", namespace)
  }, add = TRUE)
  study_context$method <- "drcmd"
  study_audit_reset()
  e <- get(".gam_audit", .GlobalEnv)
  e$active <- TRUE
  set_stream(seed)
  fit <- capture_fit(drcmd::drcmd(Y = data$Y, A = data$A_obs,
    X = data[, c("X1", "X2"), drop = FALSE], default_learners = "SL.gam",
    g_learners = "SL.observed_weighted_glm", eem_ind = FALSE, tml = FALSE,
    k = 5, cv_folds = 5, cutoff = .01, parallel = FALSE))
  e$active <- FALSE
  audit <- read_audit()
  estimate <- se <- NA_real_
  if (!is.null(fit$value)) {
    estimate <- as.numeric(fit$value$results$estimates$psi_hat_ate)
    se <- as.numeric(fit$value$results$ses$psi_hat_ate)
    stopifnot(identical(audit$h_rng, replay$audit$h_rng),
      identical(.Random.seed, replay$rng_after))
  }
  expected_cv <- Filter(function(x) x$stage %in% c("est_g", "est_varphi"),
    replay$audit$cv)
  stopifnot(identical(audit$cv, head(expected_cv, length(audit$cv))),
    identical(audit$folds, replay$audit$folds),
    audit$counts["est_varphi_eem"] == 0, audit$counts["est_psi_tml"] == 0,
    audit$counts["est_kappa"] == 0, audit$counts["est_m_a"] == 0)
  if (is.finite(estimate)) stopifnot(length(audit$cv) == 20L)
  list(estimate = estimate, se = se, lower = estimate - 1.96 * se,
    upper = estimate + 1.96 * se, fit = fit, audit = audit,
    inference_success = is.finite(estimate) && is.finite(se) && se >= 0)
}

extract_feasible_predictions <- function(fit, data) {
  if (!is.finite(fit$estimate)) return(NULL)
  predictions <- data.frame(row = seq_len(nrow(data)), fold = NA_integer_)
  for (name in c("kappa", "g1", "g0", "kappa_raw", "g_raw", "m0", "m1",
      "q0", "q1", "h0", "h1", "center0", "center1", "score0", "score1")) {
    predictions[[name]] <- NA_real_
  }
  for (fold in 1:5) {
    test <- fit$audit$folds[[fold]]$test
    result <- fit$audit$fold_results[[fold]]
    center <- fit$audit$centering[[fold]]
    nuisance <- result$nuis
    stopifnot(identical(test, result$idx))
    predictions$fold[test] <- fold
    predictions$kappa[test] <- nuisance$kappa_hat
    predictions$g1[test] <- nuisance$g_hat
    predictions$g0[test] <- 1 - nuisance$g_hat
    for (target in c("truncate_r", "truncate_g")) {
      raw <- Filter(function(x) x$fold == fold && x$target == target,
        fit$audit$raw)[[1]]$raw
      name <- if (target == "truncate_r") "kappa_raw" else "g_raw"
      predictions[[name]][test] <- raw[test]
    }
    for (arm in 0:1) {
      m <- nuisance[[paste0("m_", arm, "_hat")]]
      g <- if (arm == 1) nuisance$g_hat else 1 - nuisance$g_hat
      q <- observed_q(data[test, ], arm, m, g)
      plugin <- rep(center[[paste0("plugin", arm)]], length(test))
      h_centered <- nuisance[[paste0("varphi_", arm, "_hat")]]
      score <- centered_arm_score(data[test, ], q, h_centered, plugin, nuisance$kappa_hat)
      close_numeric(as.numeric(score), as.numeric(result$ics[[paste0("psi_", arm, "_ic")]] + plugin))
      predictions[[paste0("m", arm)]][test] <- m
      predictions[[paste0("q", arm)]][test] <- q
      predictions[[paste0("h", arm)]][test] <- h_centered + plugin
      predictions[[paste0("center", arm)]][test] <- plugin
      predictions[[paste0("score", arm)]][test] <- score
    }
  }
  predictions$score <- predictions$score1 - predictions$score0
  close_numeric(mean(predictions$score), fit$estimate)
  predictions
}

verify_logistic_weights <- function(fit, replay, data, independent = FALSE) {
  for (fold in seq_along(fit$audit$full_nuisance)) {
    upstream <- fit$audit$full_nuisance[[fold]]
    original <- replay$audit$full_nuisance[[fold]]
    stopifnot(identical(upstream$kappa_hat, original$kappa_hat),
      identical(upstream$m_a_hat, original$m_a_hat))
    train <- replay$audit$folds[[fold]]$train
    observed <- train[data$R[train] == 1]
    expected_weights <- as.numeric(1 / original$kappa_hat[observed])
    calls <- Filter(function(x) x$fold == fold && x$stage == "est_g", fit$audit$sl)
    close_numeric(calls[[1]]$weights, as.numeric(data$R[train] / original$kappa_hat[train]))
    models <- Filter(function(x) x$fold == fold && x$input_n == length(train),
      fit$audit$logistic_models)
    if (!length(models)) next
    stopifnot(length(models) == 1L, models[[1]]$observed_n == length(observed),
      identical(as.integer(models[[1]]$row_ids), observed),
      !any(observed %in% replay$audit$folds[[fold]]$test))
    close_numeric(as.numeric(models[[1]]$prior_weights), expected_weights)
    if (independent) {
      training <- data[observed, ]
      training$case_weight <- expected_weights
      reference <- suppressWarnings(glm(A_obs ~ X1 + X2, data = training,
        family = binomial(link = "logit"), weights = case_weight))
      close_numeric(unname(coef(reference)), unname(models[[1]]$coefficients))
      prediction <- pmin(.99, pmax(.01, predict(reference, newdata = data, type = "response")))
      close_numeric(as.numeric(prediction), as.numeric(upstream$g_hat))
    }
  }
}

run_feasible_attempt <- function(index, manifest, smoke = FALSE) {
  job <- manifest$jobs[index, ]
  setting <- manifest$settings[job$setting, ]
  previous_path <- file.path("diagnostics/drcmd_score_replacements/results/checkpoints",
    paste0(job$key, ".rds"))
  saved_a_path <- file.path(weight_output, "checkpoints", job$key, "A.rds")
  input_files <- c(previous_path, saved_a_path,
    vapply(c("data", "folds", "drcmd", "direct_m_gam"), function(x) checkpoint_path(job, x), ""))
  hashes <- tools::md5sum(input_files)
  sources <- feasible_sources()
  directory <- file.path(feasible_output, "checkpoints", job$key)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  final <- file.path(directory, "complete.rds")
  if (file.exists(final)) {
    cached <- readRDS(final)
    stopifnot(identical(cached$input_hashes, hashes), identical(cached$source_hashes, sources))
    return(invisible(NULL))
  }
  previous <- readRDS(previous_path)
  saved <- readRDS(checkpoint_path(job, "drcmd"))
  old_a <- readRDS(saved_a_path)$fit
  data <- readRDS(checkpoint_path(job, "data"))$observed
  folds <- readRDS(checkpoint_path(job, "folds"))
  seeds <- manifest$seeds[[index]]
  stopifnot(identical(data, previous$observed), identical(folds, previous$folds),
    identical(seeds, previous$seeds), identical(is.na(data$A_obs), data$R == 0))
  close_numeric(saved$estimate, previous$records$estimate[previous$records$method == "baseline"])
  fits <- list()
  for (version in c("baseline_replay", "logistic_g")) {
    path <- file.path(directory, paste0(version, ".rds"))
    if (file.exists(path)) {
      cached <- readRDS(path)
      stopifnot(identical(cached$input_hashes, hashes), identical(cached$source_hashes, sources))
      fitted <- cached$fit
    } else {
      cat(job$key, version, "\n")
      flush.console()
      fitted <- if (version == "baseline_replay") replay_feasible_baseline(data, seeds$drcmd) else
        fit_feasible_logistic_g(data, seeds$drcmd, fits$baseline_replay)
      atomic_save(list(fit = fitted, input_hashes = hashes, source_hashes = sources), path)
    }
    fits[[version]] <- fitted
    if (version == "baseline_replay") {
      check_native_replay(fitted, saved)
      check_native_replay(fitted, old_a)
      check_matching_splits(fitted, old_a)
      stopifnot(length(fitted$audit$full_nuisance) == 5, length(fitted$audit$g_rng) == 5)
    }
  }
  verify_logistic_weights(fits$logistic_g, fits$baseline_replay, data, independent = smoke)
  predictions <- lapply(fits, extract_feasible_predictions, data = data)
  names(predictions)[1] <- "baseline"
  close_numeric(predictions$baseline$score, previous$scores[, "baseline"])
  # All fitted quantities are completed before consulting known DGP functions.
  truth <- population_nuisances(data, setting)
  kennedy <- previous$records[previous$records$method == "kennedy_direct", ]
  kennedy_fit <- readRDS(checkpoint_path(job, "direct_m_gam"))$result
  versions <- c("baseline", "logistic_g", "kennedy_direct")
  estimates <- c(saved$estimate, fits$logistic_g$estimate, kennedy$estimate)
  records <- data.frame(key = job$key, s = setting$level, n = setting$n, rep = job$rep,
    truth = setting$truth, version = versions, estimate = estimates,
    se = c(saved$se, fits$logistic_g$se, kennedy_fit$se),
    lower = c(saved$lower, fits$logistic_g$lower, kennedy_fit$lower),
    upper = c(saved$upper, fits$logistic_g$upper, kennedy_fit$upper),
    finite = is.finite(estimates), failure_reason = c(saved$fit$error, fits$logistic_g$fit$error, ""),
    data_hash = object_md5(data), fold_hash = object_md5(folds),
    data_seed = paste(seeds$data, collapse = " "), fitting_seed = paste(seeds$drcmd, collapse = " "),
    missing_share = mean(data$R == 0), baseline_replay_error = abs(fits$baseline_replay$estimate - saved$estimate))
  stopifnot(identical(hashes, tools::md5sum(input_files)))
  atomic_save(list(records = records, predictions = predictions, truth = truth,
    observed = data, folds = folds, seeds = seeds, source_hashes = sources, input_hashes = hashes), final)
  cat(job$key, "complete:", paste(signif(estimates, 8), collapse = ", "), "\n")
}
