# Oracle substitutions are diagnostics, not feasible estimators or package fixes.
source("diagnostics/drcmd_training_weights/functions.R")
oracle_directory <- "diagnostics/drcmd_upstream_oracles"
oracle_output <- file.path(oracle_directory, "results")
oracle_versions <- c("C", "C_g", "C_m", "C_gm")

start_oracle_audit <- function() {
  start_weight_audit()
  suppressMessages(trace("get_nuisance_ests", exit = quote({
    e <- get(".gam_audit", .GlobalEnv)
    if (e$active) e$full_nuisance[[e$fold]] <- returnValue()
  }), where = asNamespace("drcmd"), print = FALSE))
  suppressMessages(trace("est_varphi_main", tracer = quote({
    e <- get(".gam_audit", .GlobalEnv)
    if (e$active) e$h_rng[[e$fold]] <- .Random.seed
  }), where = asNamespace("drcmd"), print = FALSE))
}

oracle_sources <- function() {
  tools::md5sum(c(file.path(oracle_directory, c("functions.R", "run.R")),
    "diagnostics/drcmd_training_weights/functions.R",
    "diagnostics/drcmd_score_replacements/functions.R", names(source_fingerprints())))
}

rebuild_h_fold <- function(data, native_data, truth, split, upstream, h_seed, version) {
  namespace <- asNamespace("drcmd")
  train <- split$train
  test <- split$test
  g <- upstream$g_hat
  m <- upstream$m_a_hat
  if (version %in% c("C_g", "C_gm")) {
    g <- get("truncate_g", namespace)(truth$g, cutoff = .01)
  }
  if (version %in% c("C_m", "C_gm")) {
    m <- list(m_1_hat = truth$m1, m_0_hat = truth$m0)
  }
  kappa <- upstream$kappa_hat
  close_numeric(as.numeric(kappa), pmin(.99, pmax(.01, truth$kappa)))

  # Recompute the native training plugin for this version's m, then phi=q-plugin.
  phi <- get("get_phi_hat", namespace)(native_data$Y, native_data$A, native_data$X,
    native_data$R, native_data$Z, g, m, kappa, idx = train)
  close_numeric(phi$plugin1, mean(m$m_1_hat[train]))
  close_numeric(phi$plugin0, mean(m$m_0_hat[train]))
  set_stream(h_seed)
  h_centered <- get("est_varphi_main", namespace)(train, native_data$R, native_data$Z,
    phi$phi_1_hat, phi$phi_0_hat, kappa, eem_ind = FALSE,
    po_learners = "SL.gam", Y = native_data$Y, cv_folds = 5, quiet = TRUE)
  result <- get("est_psi", namespace)(test, native_data$R, native_data$Z,
    kappa, phi, h_centered, y_bin = TRUE)
  result$idx <- test

  p <- data.frame(row = test, g1 = as.numeric(g[test]), g0 = 1 - as.numeric(g[test]),
    m1 = as.numeric(m$m_1_hat[test]), m0 = as.numeric(m$m_0_hat[test]),
    kappa = as.numeric(kappa[test]))
  for (arm in 0:1) {
    plugin <- phi[[paste0("plugin", arm)]]
    h <- as.numeric(h_centered[[paste0("varphi_", arm, "_hat")]][test])
    q <- observed_q(data[test, ], arm, p[[paste0("m", arm)]], p[[paste0("g", arm)]])
    score <- centered_arm_score(data[test, ], q, h, rep(plugin, length(test)), p$kappa)
    close_numeric(score, as.numeric(result$ics[[paste0("psi_", arm, "_ic")]]) + plugin)
    # Safe exposure residual: q is only meaningful where the exposure is observed.
    observed <- which(data$R[test] == 1)
    close_numeric(q[observed] - plugin,
      as.numeric(phi[[paste0("phi_", arm, "_hat")]][test[observed]]))
    p[[paste0("q", arm)]] <- q
    p[[paste0("h", arm)]] <- h + plugin
    p[[paste0("center", arm)]] <- plugin
    p[[paste0("score", arm)]] <- score
  }
  p$score <- p$score1 - p$score0
  close_numeric(mean(p$score), result$ests$psi_hat_ate)
  list(result = result, predictions = p, train = train, test = test,
    inputs = list(g = g, m = m, kappa = kappa), phi = phi, h_centered = h_centered,
    h_seed = h_seed)
}

refit_h_version <- function(data, setting, replay, version) {
  study_context$method <- "drcmd"
  study_audit_reset()
  e <- get(".gam_audit", .GlobalEnv)
  e$gam_convergence <- list()
  e$active <- TRUE
  native_data <- get("find_missing_pattern", asNamespace("drcmd"))(
    data$Y, data$A_obs, data[, c("X1", "X2"), drop = FALSE],
    data.frame(row.names = seq_len(nrow(data))), min_complete = 10L)
  native_data$A <- as.integer(native_data$A)
  native_data$R <- as.integer(native_data$R)
  stopifnot(identical(native_data$R, as.integer(data$R)))
  truth <- population_nuisances(data, setting)
  result <- capture_fit({
    pieces <- vector("list", 5)
    for (fold in 1:5) {
      e$fold <- fold
      pieces[[fold]] <- rebuild_h_fold(data, native_data, truth,
        replay$audit$folds[[fold]], replay$audit$full_nuisance[[fold]],
        replay$audit$h_rng[[fold]], version)
      pieces[[fold]]$predictions$fold <- fold
    }
    predictions <- do.call(rbind, lapply(pieces, `[[`, "predictions"))
    predictions <- predictions[order(predictions$row), ]
    native_results <- lapply(pieces, `[[`, "result")
    fold_estimates <- do.call(rbind, lapply(native_results, `[[`, "ests"))
    fold_sizes <- vapply(pieces, function(x) length(x$test), 1L)
    estimates <- colSums(fold_estimates * (fold_sizes / sum(fold_sizes)))
    estimates["psi_hat_ate"] <- estimates["psi_1_hat"] - estimates["psi_0_hat"]
    variance <- get("est_ses_crossfit", asNamespace("drcmd"))(
      native_results, estimates, y_bin = TRUE)
    estimate <- unname(estimates["psi_hat_ate"])
    close_numeric(mean(predictions$score), estimate)
    list(estimate = estimate, se = sqrt(variance$psi_hat_ate),
      predictions = predictions, pieces = pieces)
  })
  e$active <- FALSE
  audit <- read_audit()
  expected_cv <- Filter(function(x) x$stage == "est_varphi", replay$audit$cv)
  stopifnot(identical(audit$cv, head(expected_cv, length(audit$cv))))
  if (!is.null(result$value)) stopifnot(length(audit$cv) == 15L)
  stopifnot(audit$counts["est_varphi_eem"] == 0, audit$counts["est_psi_tml"] == 0)
  list(fit = result, audit = audit, version = version)
}

run_oracle_attempt <- function(index, manifest, smoke = FALSE) {
  job <- manifest$jobs[index, ]
  setting <- manifest$settings[job$setting, ]
  old_directory <- file.path(weight_output, "checkpoints", job$key)
  previous_path <- file.path("diagnostics/drcmd_score_replacements/results/checkpoints",
    paste0(job$key, ".rds"))
  input_files <- c(file.path(old_directory, c("C.rds", "complete.rds")), previous_path,
    checkpoint_path(job, "data"), checkpoint_path(job, "folds"))
  hashes <- tools::md5sum(input_files)
  sources <- oracle_sources()
  directory <- file.path(oracle_output, "checkpoints", job$key)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  final <- file.path(directory, "complete.rds")
  if (file.exists(final)) {
    cached <- readRDS(final)
    stopifnot(identical(cached$input_hashes, hashes), identical(cached$source_hashes, sources))
    return(invisible(NULL))
  }
  old <- readRDS(file.path(old_directory, "complete.rds"))
  saved_c <- readRDS(file.path(old_directory, "C.rds"))$fit
  previous <- readRDS(previous_path)
  data <- readRDS(checkpoint_path(job, "data"))$observed
  stopifnot(identical(data, previous$observed), identical(old$folds, previous$folds),
    identical(old$seeds, manifest$seeds[[index]]), identical(saved_c$audit$folds, old$folds))
  original_estimate <- old$records$estimate[old$records$version == "C"]
  close_numeric(saved_c$estimate, original_estimate)
  close_numeric(mean(old$extracted$C$predictions$score), original_estimate)
  source_c <- extract_weight_predictions(saved_c, data, setting, "C")
  close_numeric(source_c$predictions$score, old$extracted$C$predictions$score)

  # Recover unsaved training predictions once. C's original point estimate is retained.
  replay_path <- file.path(directory, "C_replay.rds")
  if (file.exists(replay_path)) {
    cached <- readRDS(replay_path)
    stopifnot(identical(cached$input_hashes, hashes), identical(cached$source_hashes, sources))
    replay <- cached$fit
  } else {
    cat(job$key, "C replay\n")
    flush.console()
    replay <- refit_weight_variant(data, setting, old$seeds$drcmd, "C")
    atomic_save(list(fit = replay, source_hashes = sources, input_hashes = hashes), replay_path)
  }
  check_native_replay(replay, saved_c)
  check_matching_splits(replay, saved_c)
  stopifnot(length(replay$audit$full_nuisance) == 5, length(replay$audit$h_rng) == 5)

  if (smoke) {
    reconstructed <- refit_h_version(data, setting, replay, "C")
    stopifnot(!is.null(reconstructed$fit$value))
    close_numeric(reconstructed$fit$value$estimate, saved_c$estimate)
    close_numeric(reconstructed$fit$value$se, saved_c$se)
    close_numeric(reconstructed$fit$value$predictions$score, source_c$predictions$score)
    atomic_save(reconstructed, file.path(directory, "C_path_check.rds"))
  }
  variants <- list()
  for (version in oracle_versions[-1]) {
    path <- file.path(directory, paste0(version, ".rds"))
    if (file.exists(path)) {
      cached <- readRDS(path)
      stopifnot(identical(cached$input_hashes, hashes), identical(cached$source_hashes, sources))
      variants[[version]] <- cached$fit
    } else {
      cat(job$key, version, "refit h\n")
      flush.console()
      fitted <- refit_h_version(data, setting, replay, version)
      atomic_save(list(fit = fitted, source_hashes = sources, input_hashes = hashes), path)
      variants[[version]] <- fitted
    }
  }
  estimates <- c(C = original_estimate, vapply(variants, function(x) {
    if (is.null(x$fit$value)) NA_real_ else x$fit$value$estimate
  }, 0))
  estimates <- c(estimates, oracle = previous$records$estimate[previous$records$method == "all_oracle"])
  errors <- c("", vapply(variants, function(x) x$fit$error, ""), "")
  records <- data.frame(key = job$key, s = setting$level, n = setting$n,
    rep = job$rep, truth = setting$truth, version = names(estimates),
    estimate = unname(estimates), finite = is.finite(estimates), failure_reason = errors,
    data_hash = object_md5(data), fold_hash = object_md5(old$folds),
    data_seed = paste(old$seeds$data, collapse = " "),
    fitting_seed = paste(old$seeds$drcmd, collapse = " "),
    missing_share = mean(data$R == 0), c_replay_error = abs(replay$estimate - original_estimate))
  predictions <- list(C = source_c$predictions)
  names(predictions$C)[names(predictions$C) == "g"] <- "g1"
  predictions$C$g0 <- 1 - predictions$C$g1
  for (version in names(variants)) predictions[[version]] <- variants[[version]]$fit$value$predictions
  stopifnot(identical(hashes, tools::md5sum(input_files)))
  atomic_save(list(records = records, predictions = predictions,
    observed = data, folds = old$folds, seeds = old$seeds,
    input_hashes = hashes, source_hashes = sources), final)
  cat(job$key, "complete\n")
  flush.console()
}
