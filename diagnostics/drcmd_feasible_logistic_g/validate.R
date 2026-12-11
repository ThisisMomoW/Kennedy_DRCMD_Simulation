source("R/load.R")
source("diagnostics/drcmd_feasible_logistic_g/functions.R")
manifest <- check_study()
arguments <- commandArgs(TRUE)
full <- length(arguments) && arguments[1] == "all"
keys <- if (full) list.files(file.path(feasible_output, "checkpoints")) else
  c("e01_r0001", "e05_r0087", "e05_r0180")
if (full) stopifnot(length(keys) == 400)

inspected <- new.env(parent = globalenv())
for (file in c("utils.R", "nuis.R", "drcmd.R")) {
  sys.source(file.path("software/drcmd/R", file), inspected, keep.source = FALSE)
}
for (name in c("get_nuisance_ests", "est_g", "est_m_a", "get_phi_hat",
    "est_varphi_main", "est_varphi", "est_psi", "est_ses_crossfit")) {
  installed <- get(name, asNamespace("drcmd"))
  stopifnot(identical(deparse(body(installed)), deparse(body(inspected[[name]]))),
    identical(formals(installed), formals(inspected[[name]])))
}
checks <- list()
for (key in keys) {
  directory <- file.path(feasible_output, "checkpoints", key)
  result <- readRDS(file.path(directory, "complete.rds"))
  stopifnot(identical(result$input_hashes, tools::md5sum(names(result$input_hashes))),
    identical(result$source_hashes, feasible_sources()))
  replay <- readRDS(file.path(directory, "baseline_replay.rds"))$fit
  modified <- readRDS(file.path(directory, "logistic_g.rds"))$fit
  job <- manifest$jobs[match(key, manifest$jobs$key), ]
  saved <- readRDS(checkpoint_path(job, "drcmd"))
  check_native_replay(replay, saved)
  verify_logistic_weights(modified, replay, result$observed, independent = !full)
  expected_cv <- Filter(function(x) x$stage %in% c("est_g", "est_varphi"), replay$audit$cv)
  stopifnot(identical(modified$audit$cv, head(expected_cv, length(modified$audit$cv))),
    modified$audit$counts["drcmd"] == 1, modified$audit$counts["est_varphi_eem"] == 0,
    modified$audit$counts["est_psi_tml"] == 0)
  for (version in c("baseline", "logistic_g")) {
    p <- result$predictions[[version]]
    if (is.null(p)) next
    observed <- which(result$observed$R == 1)
    arm_scores <- matrix(NA_real_, nrow(p), 2)
    for (arm in 0:1) {
      m <- p[[paste0("m", arm)]]
      g <- p[[paste0("g", arm)]]
      h <- p[[paste0("h", arm)]]
      residual <- numeric(nrow(p))
      q <- m[observed] + (result$observed$A_obs[observed] == arm) *
        (result$observed$Y[observed] - m[observed]) / g[observed]
      residual[observed] <- (q - h[observed]) / p$kappa[observed]
      arm_scores[, arm + 1] <- h + residual
      close_numeric(arm_scores[, arm + 1], p[[paste0("score", arm)]] )
    }
    close_numeric(mean(arm_scores[, 2] - arm_scores[, 1]),
      result$records$estimate[result$records$version == version])
  }
  for (model in modified$audit$logistic_models) {
    stopifnot(all(model$weights > 0))
    close_numeric(as.numeric(model$weights), as.numeric(model$prior_weights))
    split <- result$folds[[model$fold]]
    stopifnot(all(as.integer(model$row_ids) %in% split$train),
      all(result$observed$R[as.integer(model$row_ids)] == 1))
    if (model$input_n == length(split$train)) {
      design <- cbind(1, result$observed$X1, result$observed$X2)
      probability <- binomial()$linkinv(as.numeric(design %*% model$coefficients))
      probability <- pmin(.99, pmax(.01, probability))
      close_numeric(probability, as.numeric(modified$audit$full_nuisance[[model$fold]]$g_hat))
    }
  }
  checks[[key]] <- data.frame(key = key, baseline_replay_error = abs(saved$estimate - replay$estimate),
    modified_finite = is.finite(modified$estimate), logistic_fits = length(modified$audit$logistic_models),
    weights_verified = TRUE, outer_inner_splits_verified = TRUE,
    unchanged_kappa_m_verified = TRUE, independent_score_verified = TRUE)
}
checks <- do.call(rbind, checks)
write.csv(checks, file.path(feasible_output, if (full) "validation.csv" else "smoke_checks.csv"), row.names = FALSE)
write.csv(software_info(), file.path(feasible_output, "software.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(feasible_output, "session_info.txt"))
writeLines(capture.output(SuperLearner::SL.glm), file.path(feasible_output, "SL.glm_source.txt"))
writeLines(capture.output(formals(stats::glm.control)), file.path(feasible_output, "glm_control_defaults.txt"))
writeLines(c(paste("PASS:", length(keys), "paired datasets."),
  "Native package source, baseline reproduction, fitted kappa/m identity, actual positive weights checked.",
  "Native g and h internal splits and outer folds match baseline; EEM/TMLE disabled.",
  "Independent uncentered arm-score calculation agrees; original input hashes unchanged."),
  file.path(feasible_output, if (full) "VERIFIED" else "SMOKE_VERIFIED"))
cat("Validated", length(keys), "datasets; max baseline discrepancy", max(checks$baseline_replay_error), "\n")
