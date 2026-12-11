source("R/load.R")
source("diagnostics/drcmd_upstream_oracles/functions.R")
manifest <- check_study()
mode <- commandArgs(TRUE)
full <- length(mode) && mode[1] == "all"
keys <- if (full) list.files(file.path(oracle_output, "checkpoints")) else
  c("e01_r0001", "e05_r0087", "e05_r0180")
if (full) stopifnot(length(keys) == 400)
inspected <- new.env(parent = globalenv())
for (file in c("utils.R", "nuis.R", "drcmd.R")) {
  sys.source(file.path("software/drcmd/R", file), inspected, keep.source = FALSE)
}
for (name in c("get_phi_hat", "est_varphi_main", "est_varphi", "est_psi", "est_ses_crossfit")) {
  installed <- get(name, asNamespace("drcmd"))
  stopifnot(identical(deparse(body(installed)), deparse(body(inspected[[name]]))),
    identical(formals(installed), formals(inspected[[name]])))
}
checks <- vector("list", length(keys))
for (i in seq_along(keys)) {
  key <- keys[i]
  directory <- file.path(oracle_output, "checkpoints", key)
  result <- readRDS(file.path(directory, "complete.rds"))
  stopifnot(identical(result$input_hashes, tools::md5sum(names(result$input_hashes))),
    identical(result$source_hashes, oracle_sources()))
  replay <- readRDS(file.path(directory, "C_replay.rds"))$fit
  job <- manifest$jobs[match(key, manifest$jobs$key), ]
  setting <- manifest$settings[job$setting, ]
  truth <- population_nuisances(result$observed, setting)
  for (version in oracle_versions[-1]) {
    fitted <- readRDS(file.path(directory, paste0(version, ".rds")))$fit
    expected_cv <- Filter(function(x) x$stage == "est_varphi", replay$audit$cv)
    stopifnot(identical(fitted$audit$cv, head(expected_cv, length(fitted$audit$cv))))
    stopifnot(fitted$audit$counts["est_varphi_eem"] == 0,
      fitted$audit$counts["est_psi_tml"] == 0)
    if (is.null(fitted$fit$value)) next
    for (fold in 1:5) {
      piece <- fitted$fit$value$pieces[[fold]]
      upstream <- replay$audit$full_nuisance[[fold]]
      stopifnot(identical(piece$train, result$folds[[fold]]$train),
        identical(piece$test, result$folds[[fold]]$test))
      close_numeric(as.numeric(piece$inputs$kappa), truth$kappa)
      if (version %in% c("C_g", "C_gm")) {
        close_numeric(as.numeric(piece$inputs$g), truth$g)
      } else stopifnot(identical(piece$inputs$g, upstream$g_hat))
      if (version %in% c("C_m", "C_gm")) {
        close_numeric(as.numeric(piece$inputs$m$m_1_hat), truth$m1)
        close_numeric(as.numeric(piece$inputs$m$m_0_hat), truth$m0)
      } else stopifnot(identical(piece$inputs$m, upstream$m_a_hat))

      # Check each uncentered arm score without the production helper.
      p <- piece$predictions
      observed <- result$observed$R[p$row] == 1
      scores <- matrix(NA_real_, nrow(p), 2)
      for (arm in 0:1) {
        m <- p[[paste0("m", arm)]]
        g <- p[[paste0("g", arm)]]
        h <- p[[paste0("h", arm)]]
        residual <- numeric(nrow(p))
        a <- result$observed$A_obs[p$row[observed]]
        y <- result$observed$Y[p$row[observed]]
        q <- m[observed] + (a == arm) * (y - m[observed]) / g[observed]
        residual[observed] <- (q - h[observed]) / p$kappa[observed]
        scores[, arm + 1] <- h + residual
        close_numeric(scores[, arm + 1], p[[paste0("score", arm)]])
      }
      close_numeric(scores[, 2] - scores[, 1], p$score)
    }
  }
  checks[[i]] <- data.frame(key = key, c_replay_error = max(result$records$c_replay_error),
    finite_primary = sum(result$records$finite[result$records$version != "oracle"]),
    input_identity_verified = TRUE, training_and_test_substitutions_verified = TRUE,
    centering_and_inner_splits_verified = TRUE)
}
checks <- do.call(rbind, checks)
write.csv(checks, file.path(oracle_output, if (full) "validation.csv" else "smoke_checks.csv"), row.names = FALSE)
write.csv(software_info(), file.path(oracle_output, "software.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(oracle_output, "session_info.txt"))
writeLines(c(paste("PASS:", length(keys), "datasets, C reconstruction and native fitting/scoring."),
  "Truth from Scenario 1; replacements checked on both training and held-out rows.",
  "Unchanged fitted components are identical to C; h refitted with original inner splits.",
  "Independent uncentered arm-score calculation agrees; original inputs unchanged."),
  file.path(oracle_output, if (full) "VERIFIED" else "SMOKE_VERIFIED"))
cat("Validated", nrow(checks), "datasets; maximum C replay discrepancy:", max(checks$c_replay_error), "\n")
