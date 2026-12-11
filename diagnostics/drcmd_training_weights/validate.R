source("R/load.R")
source("diagnostics/drcmd_training_weights/functions.R")
invisible(check_study())
mode <- commandArgs(TRUE)
keys <- if (length(mode) && mode[1] == "all") {
  list.files(file.path(weight_output, "checkpoints"))
} else c("e01_r0001", "e05_r0087")
if (length(mode) && mode[1] == "all") stopifnot(length(keys) == 400)

# Verify that the inspected text is the code loaded by this pinned installation.
inspected <- new.env(parent = globalenv())
for (file in c("utils.R", "nuis.R", "drcmd.R")) {
  sys.source(file.path("software/drcmd/R", file), envir = inspected, keep.source = FALSE)
}
native_names <- c("get_nuisance_ests", "est_kappa", "est_m_a", "est_g", "get_phi_hat",
  "est_varphi", "drcmd_est_fold", "est_psi", "binary_cv_control", "create_folds")
for (name in native_names) {
  installed <- get(name, asNamespace("drcmd"))
  stopifnot(identical(deparse(body(installed)), deparse(body(inspected[[name]]))),
    identical(formals(installed), formals(inspected[[name]])))
}
checks <- list()
for (key in keys) {
  directory <- file.path(weight_output, "checkpoints", key)
  complete <- readRDS(file.path(directory, "complete.rds"))
  stopifnot(identical(complete$source_hashes, weight_source_hashes()))
  stopifnot(identical(complete$input_hashes, tools::md5sum(names(complete$input_hashes))))
  stopifnot(nrow(complete$records) == 4, identical(complete$records$version, c("A", "B", "C", "D")))
  replay <- readRDS(file.path(directory, "A.rds"))$fit
  for (version in c("C", "D")) {
    fit <- readRDS(file.path(directory, paste0(version, ".rds")))$fit
    check_matching_splits(fit, replay)
    stopifnot(fit$audit$counts["drcmd"] == 1,
      fit$audit$counts["est_varphi_eem"] == 0, fit$audit$counts["est_psi_tml"] == 0)
    for (fold in seq_along(fit$kappa_details)) {
      detail <- fit$kappa_details[[fold]]
      baseline_raw <- Filter(function(x) x$fold == fold && x$target == "truncate_r", replay$audit$raw)[[1]]$raw
      close_numeric(detail$unused_native_raw, baseline_raw)
      stopifnot(identical(detail$training_ids, complete$folds[[fold]]$train))
    }
  }
  checks[[length(checks) + 1L]] <- data.frame(key = key,
    replay_error = max(complete$records$replay_error),
    finite_versions = sum(complete$records$finite), data_fold_seed_verified = TRUE,
    inner_splits_verified = TRUE)
}
checks <- do.call(rbind, checks)
write.csv(checks, file.path(weight_output, if (length(keys) == 400) "validation.csv" else "smoke_checks.csv"), row.names = FALSE)
write.csv(software_info(), file.path(weight_output, "software.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(weight_output, "session_info.txt"))
source_files <- c(file.path(weight_directory, c("functions.R", "run.R", "validate.R")),
  file.path("software/drcmd/R", c("drcmd.R", "nuis.R", "utils.R")),
  "software/SL.gam_source.txt")
hashes <- tools::md5sum(source_files)
write.csv(data.frame(path = names(hashes), md5 = unname(hashes)),
  file.path(weight_output, "source_hashes.csv"), row.names = FALSE)
marker <- if (length(keys) == 400) "VERIFIED" else "SMOKE_VERIFIED"
writeLines(c(paste("Verified", length(keys), "paired datasets."),
  "Native code matches inspected pinned source; original A/B estimates retained.",
  "Outer and all applicable internal splits match; no EEM/TMLE; training weights checked.",
  "Source and original input hashes unchanged."), file.path(weight_output, marker))
print(checks)
