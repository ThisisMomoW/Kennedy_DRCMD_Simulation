source_fingerprints <- function() {
  f <- c(list.files("R", pattern = "\\.R$", full.names = TRUE), file.path(
    scenario_paths,
    "dgp.R"
  ))
  tools::md5sum(f)
}
initialize_study <- function() {
  path <- "results/manifest.rds"
  if (file.exists(path)) {
    return(readRDS(path))
  }
  settings <- population_settings(80)
  fine_grid_settings <- population_settings(120)
  close_numeric(settings$c, fine_grid_settings$c, 1e-11)
  close_numeric(settings$truth, fine_grid_settings$truth, 1e-12)
  stopifnot(all(abs(settings$observation_rate - 0.2) < 1e-12))
  checks <- data.frame(scenario = settings$scenario, c_error = settings$c - fine_grid_settings$c, truth_error = settings$truth -
    fine_grid_settings$truth)
  for (g in 1:3) {
    ref <- read.csv(sprintf("reference/scenario_%d_settings.csv", g))
    z <- settings[settings$group == g, ]
    close_numeric(z$c, ref$c)
    close_numeric(z$truth, ref$truth)
    write.csv(z, file.path(scenario_paths[g], "settings.csv"), row.names = FALSE)
  }
  write.csv(checks, "validation/integration_checks.csv", row.names = FALSE)
  jobs <- do.call(rbind, lapply(seq_len(nrow(settings)), function(i) data.frame(setting = i, rep = 1:200)))
  jobs$key <- sprintf("%s_r%04d", settings$scenario[jobs$setting], jobs$rep)
  jobs$group <- settings$group[jobs$setting]
  jobs$task <- ceiling(seq_len(nrow(jobs)) / 10)
  set.seed(20261123L)
  stream <- .Random.seed
  seeds <- vector("list", nrow(jobs))
  for (i in seq_len(nrow(jobs))) {
    drcmd_stream <- parallel::nextRNGSubStream(stream)
    kennedy_stream <- parallel::nextRNGSubStream(drcmd_stream)
    seeds[[i]] <- list(data = stream, drcmd = drcmd_stream, kennedy = kennedy_stream)
    stream <- parallel::nextRNGStream(stream)
  }
  software <- software_info()
  manifest <- list(
    settings = settings, jobs = jobs, seeds = seeds, seed = 20261123L, sources = source_fingerprints(),
    software = software, R = R.version.string, created = as.character(Sys.time())
  )
  write.csv(jobs, "results/attempt_plan.csv", row.names = FALSE)
  write.csv(software, "software/versions.csv", row.names = FALSE)
  writeLines(capture.output(sessionInfo()), "software/session_info.txt")
  writeLines(capture.output(SuperLearner::SL.gam), "software/SL.gam_source.txt")
  writeLines(capture.output(args(drcmd::drcmd)), "software/drcmd_interface.txt")
  atomic_save(manifest, path)
  manifest
}
check_study <- function() {
  manifest <- readRDS("results/manifest.rds")
  verify_source_revision(manifest$sources, source_fingerprints(), "base")
  loaded_software <- software_info()
  stopifnot(identical(loaded_software[, 1:3], manifest$software[, 1:3]), identical(R.version.string, manifest$R))
  manifest
}
start_observers <- function() {
  study_start_audit()
  dmg_start_audit()
}
checkpoint_path <- function(job, part) {
  file.path(
    scenario_paths[job$group], "results/checkpoints",
    job$key, paste0(part, ".rds")
  )
}
kennedy_direct_fit <- function(dat, folds, upstream) {
  if (is.null(upstream$value)) {
    return(list(
      result = NULL, error = upstream$error, failure_type = "upstream_kennedy_failure",
      warnings = upstream$warnings, seconds = 0
    ))
  }
  start_time <- proc.time()[3]
  upstream_fit <- upstream$value
  pieces <- list()
  scores <- matrix(NA_real_, nrow(dat), 2)
  for (k in seq_along(folds)) {
    split <- folds[[k]]
    upstream_fold <- upstream_fit$fold_details[[k]]
    stopifnot(identical(upstream_fold$train_ids, split$train), identical(upstream_fold$test_ids, split$test))
    study_context$method <- "direct_m_gam"
    study_context$fold <- k
    direct_fold <- dmg_fit_fold(dat[split$train, ], dat[split$test, ], upstream_fold$generated_training$lambda1)
    direct_fold$test_ids <- split$test
    pieces[[k]] <- direct_fold
    if (direct_fold$success) {
      predictions <- upstream_fold$predictions
      scores[split$test, ] <- kennedy_score(
        dat[split$test, ], predictions$kappa, predictions$lambda1, predictions$gamma1,
        (1 - predictions$gamma1) * direct_fold$m0, predictions$gamma1 * direct_fold$m1
      )
    }
  }
  fits <- unlist(lapply(pieces, `[[`, "fits"), recursive = FALSE)
  ok <- all(vapply(pieces, `[[`, TRUE, "success"))
  list(
    result = if (ok) kennedy_finish(scores) else NULL, scores = scores, fold_details = pieces,
    failure_type = if (ok) "" else "weighted_gam_failure", error = paste(unique(Filter(
      nzchar,
      vapply(fits, `[[`, "", "error")
    )), collapse = " | "), warnings = unique(unlist(lapply(
      fits,
      `[[`, "warnings"
    ))), seconds = unname(proc.time()[3] - start_time)
  )
}
run_attempt <- function(index, m = check_study()) {
  job <- m$jobs[index, ]
  setting <- m$settings[job$setting, ]
  seeds <- m$seeds[[index]]
  path <- function(part) checkpoint_path(job, part)
  if (file.exists(path("complete"))) {
    return(invisible(NULL))
  }
  dir.create(dirname(path("data")), recursive = TRUE, showWarnings = FALSE)
  cat(format(Sys.time()), "start", job$key, "\n")
  flush.console()
  # Resumption uses this exact stored dataset and method streams, never a replacement.
  if (!file.exists(path("data"))) {
    set_stream(seeds$data)
    generated <- generate_dataset(setting)
    atomic_save(generated$evaluation, path("evaluation"))
    atomic_save(list(
      observed = generated$observed, seed = seeds$data, hash = object_md5(generated$observed),
      setting = setting
    ), path("data"))
  }
  data_checkpoint <- readRDS(path("data"))
  dat <- data_checkpoint$observed
  stopifnot(identical(data_checkpoint$seed, seeds$data), identical(data_checkpoint$hash, object_md5(dat)), all(is.na(dat$A_obs) ==
    (dat$R == 0)))
  audit_event <- function(method) {
    cat(format(Sys.time()), Sys.getenv("SLURM_JOB_ID"), method,
      "start\n",
      file = file.path(dirname(path("data")), "execution.log"), append = TRUE
    )
  }
  if (!file.exists(path("drcmd"))) {
    audit_event("drcmd")
    study_context$method <- "drcmd"
    study_audit_reset()
    audit_environment <- get(".gam_audit", .GlobalEnv)
    audit_environment$active <- TRUE
    set_stream(seeds$drcmd)
    drcmd_fit <- drcmd_point(dat)
    audit_environment$active <- FALSE
    atomic_save(drcmd_fit, path("drcmd"))
  }
  drcmd_fit <- readRDS(path("drcmd"))
  folds <- drcmd_fit$audit$folds
  # A failure before native fold creation can still leave Kennedy eligible.
  if (is.null(folds)) {
    set_stream(seeds$drcmd)
    folds <- get("create_folds", asNamespace("drcmd"))(nrow(dat), 5)
  }
  verify_folds(folds, nrow(dat))
  atomic_save(folds, path("folds"))
  stopifnot(drcmd_fit$audit$counts["drcmd"] == 1, drcmd_fit$audit$counts["est_varphi_eem"] == 0, drcmd_fit$audit$counts["est_psi_tml"] ==
    0)
  if (!file.exists(path("original"))) {
    audit_event("original")
    study_context$method <- "kennedy"
    study_context$fold <- 0L
    set_stream(seeds$kennedy)
    kennedy_fit_result <- capture_fit(kennedy_fit(dat, folds))
    atomic_save(kennedy_fit_result, path("original"))
  }
  kennedy_fit_result <- readRDS(path("original"))
  if (!file.exists(path("direct_m_gam"))) {
    audit_event("direct_m_gam")
    set_stream(seeds$kennedy)
    before <- .Random.seed
    direct <- kennedy_direct_fit(dat, folds, kennedy_fit_result)
    stopifnot(identical(before, .Random.seed))
    atomic_save(direct, path("direct_m_gam"))
  }
  atomic_save(
    list(
      key = job$key, data_hash = data_checkpoint$hash, fold_hash = object_md5(folds), seeds = seeds,
      host = Sys.info()[["nodename"]], job = Sys.getenv("SLURM_JOB_ID"), time = as.character(Sys.time())
    ),
    path("complete")
  )
  cat(format(Sys.time()), "complete", job$key, "\n")
  flush.console()
  invisible(NULL)
}
