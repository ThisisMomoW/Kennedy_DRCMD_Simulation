eem_mean <- function(x) if (length(x)) mean(x) else NA_real_
eem_summary_row <- function(records, setting, method, planned = 200L) {
  finite_records <- records[records$point_valid, ]
  interval_records <- records[records$interval_valid, ]
  estimation_errors <- finite_records$estimate - finite_records$truth
  finite_n <- length(estimation_errors)
  interval_n <- nrow(interval_records)
  rmse <- sqrt(eem_mean(estimation_errors^2))
  coverage <- eem_mean(interval_records$lower <= interval_records$truth & interval_records$truth <= interval_records$upper)
  sorted_squared_errors <- sort(estimation_errors^2, decreasing = TRUE)
  data.frame(setting[, c("scenario", "group", "n", "level", "delta", "q", "truth")],
    method = method,
    attempted = nrow(records), point_n = finite_n, ci_n = interval_n, point_failures = nrow(records) - finite_n, interval_failures = nrow(records) -
      interval_n, rd_outside = sum(abs(finite_records$estimate) > 1), bias = eem_mean(estimation_errors), bias_mcse = if (finite_n >
      1) {
      sd(estimation_errors) / sqrt(finite_n)
    } else {
      NA_real_
    }, rmse = rmse, rmse_mcse = if (finite_n > 1 && rmse > 0) {
      sd(estimation_errors^2) / (2 * rmse * sqrt(finite_n))
    } else {
      NA_real_
    }, coverage = coverage, coverage_mcse = if (interval_n) {
      sqrt(coverage * (1 - coverage) / interval_n)
    } else {
      NA_real_
    }, minimum = if (finite_n) {
      min(finite_records$estimate)
    } else {
      NA_real_
    }, maximum = if (finite_n) {
      max(finite_records$estimate)
    } else {
      NA_real_
    }, top1_squared_error_fraction = if (finite_n && sum(sorted_squared_errors) > 0) {
      sorted_squared_errors[1] / sum(sorted_squared_errors)
    } else {
      NA_real_
    }, top5_squared_error_fraction = if (finite_n && sum(sorted_squared_errors) > 0) {
      sum(head(sorted_squared_errors, 5)) / sum(sorted_squared_errors)
    } else {
      NA_real_
    }, mean_missingness = eem_mean(records$realized_missingness), mean_seconds = eem_mean(records$seconds),
    planned = planned, pending = planned - nrow(records), fit_failures = sum(!records$point_valid),
    point_failure_rate = if (nrow(records)) {
      sum(!records$point_valid) / nrow(records)
    } else {
      NA_real_
    }, interval_failure_rate = if (nrow(records)) {
      sum(!records$interval_valid) / nrow(records)
    } else {
      NA_real_
    }
  )
}
eem_paired <- function(replicates, settings) {
  summaries <- list()
  records <- list()
  for (i in seq_len(nrow(settings))) {
    setting <- settings[i, ]
    ordinary_records <- subset(replicates, scenario == setting$scenario & method == "drcmd" & point_valid)
    eem_records <- subset(replicates, scenario == setting$scenario & method == "drcmd_eem" & point_valid)
    paired_records <- merge(ordinary_records, eem_records, by = "key", suffixes = c("_drcmd", "_eem"))
    stopifnot(identical(paired_records$data_hash_drcmd, paired_records$data_hash_eem), identical(
      paired_records$fold_hash_drcmd,
      paired_records$fold_hash_eem
    ), identical(paired_records$fitting_seed_drcmd, paired_records$fitting_seed_eem))
    squared_error_difference <- (paired_records$estimate_drcmd - paired_records$truth_drcmd)^2 - (paired_records$estimate_eem - paired_records$truth_eem)^2
    records[[i]] <- data.frame(
      key = paired_records$key, scenario = rep(setting$scenario, nrow(paired_records)), estimate_drcmd = paired_records$estimate_drcmd,
      estimate_eem = paired_records$estimate_eem, truth = paired_records$truth_drcmd, squared_error_difference = squared_error_difference
    )
    summaries[[i]] <- data.frame(setting[, c("scenario", "group", "n", "level", "delta")],
      paired_n = nrow(paired_records),
      difference = eem_mean(squared_error_difference), mcse = if (length(squared_error_difference) > 1) {
        sd(squared_error_difference) / sqrt(length(squared_error_difference))
      } else {
        NA_real_
      }, eem_smaller_absolute_error = eem_mean(abs(paired_records$estimate_eem - paired_records$truth_eem) <
        abs(paired_records$estimate_drcmd - paired_records$truth_drcmd))
    )
  }
  list(summary = do.call(rbind, summaries), replicates = do.call(rbind, records))
}
eem_summarize <- function(partial = FALSE) {
  x <- eem_guard()
  b <- check_study()
  original <- read.csv("results/replicates.csv")
  baseline <- read.csv("results/summary.csv")
  checks <- list()
  warn <- list()
  rows <- list()
  for (i in seq_len(nrow(x$jobs))) {
    job <- x$jobs[i, ]
    path <- eem_path("checkpoints", paste0(job$key, ".rds"))
    if (!file.exists(path)) {
      next
    }
    v <- readRDS(path)
    r <- v$record
    ref <- subset(original, key == job$key & method == "drcmd")
    stopifnot(
      nrow(r) == 1, nrow(ref) == 1, verify_source_revision(v$source_pin, eem_sources(), "eem"), isTRUE(v$fold_match),
      identical(r$data_hash, ref$data_hash), identical(r$fold_hash, ref$fold_hash), identical(
        r$fitting_seed,
        ref$fitting_seed
      ), identical(r$generation_seed, ref$generation_seed), identical(
        v$seed,
        b$seeds[[i]]$drcmd
      ), v$fit$audit$counts["drcmd"] == 1, v$fit$audit$counts["est_varphi"] ==
        0, v$fit$audit$counts["est_psi_tml"] == 0
    )
    stopifnot(identical(v$input_hashes, tools::md5sum(names(v$input_hashes))))
    if (!is.null(v$fit$fit$value)) {
      stopifnot(v$fit$audit$counts["est_varphi_eem"] == 5, isTRUE(v$fit$fit$value$params$eem_ind))
    }
    rows[[length(rows) + 1L]] <- r
    for (w in v$fit$fit$warning_details) {
      warn[[length(warn) + 1L]] <- data.frame(
        key = job$key,
        method = "drcmd_eem", fold = w$fold, stage = w$stage, role = w$role, message = w$message
      )
    }
    checks[[length(checks) + 1L]] <- data.frame(
      key = job$key, data_match = TRUE, fold_match = TRUE,
      seed_match = TRUE, eem_calls = unname(v$fit$audit$counts["est_varphi_eem"]), standard_augmentation_calls = unname(v$fit$audit$counts["est_varphi"])
    )
  }
  eem <- if (length(rows)) {
    do.call(rbind, rows)
  } else {
    original[FALSE, ]
  }
  if (!partial && nrow(eem) != 3200) {
    stop("EEM has ", nrow(eem), " of 3200 attempts. Use summarize --partial for explicitly incomplete tables.")
  }
  stopifnot(!anyDuplicated(eem$key), identical(names(eem), names(original)))
  r <- rbind(original, eem)
  stopifnot(!anyDuplicated(r[c("key", "method")]))
  methods <- c(method_ids, "drcmd_eem")
  summary <- list()
  matched_summary <- list()
  matched <- r[r$key %in% eem$key, ]
  for (i in seq_len(nrow(x$settings))) {
    for (mm in methods) {
      s <- x$settings[i, ]
      z <- r[r$scenario == s$scenario & r$method == mm, ]
      summary[[length(summary) + 1L]] <- eem_summary_row(z, s, mm)
      mz <- matched[matched$scenario == s$scenario & matched$method == mm, ]
      if (nrow(mz)) {
        matched_summary[[length(matched_summary) + 1L]] <- eem_summary_row(mz, s, mm, planned = sum(eem$scenario ==
          s$scenario))
      }
    }
  }
  summary <- do.call(rbind, summary)
  # Recompute the three original methods and require agreement with every saved summary
  # field.
  actual <- summary[summary$method != "drcmd_eem", ]
  expected <- baseline[match(paste(actual$scenario, actual$method), paste(
    baseline$scenario,
    baseline$method
  )), ]
  for (n in names(baseline)) {
    if (is.numeric(expected[[n]])) {
      close_numeric(actual[[n]], expected[[n]])
    } else {
      stopifnot(identical(actual[[n]], expected[[n]]))
    }
  }
  paired <- eem_paired(r, x$settings)
  out <- eem_path("comparison")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(eem, eem_path("eem_replicates.csv"), row.names = FALSE)
  write.csv(r, file.path(out, "replicates.csv"), row.names = FALSE)
  write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
  write.csv(matched, file.path(out, "matched_replicates.csv"), row.names = FALSE)
  write.csv(if (length(matched_summary)) {
    do.call(rbind, matched_summary)
  } else {
    summary[FALSE, ]
  }, file.path(out, "matched_summary.csv"), row.names = FALSE)
  write.csv(paired$summary, file.path(out, "paired_mse.csv"), row.names = FALSE)
  write.csv(paired$replicates, file.path(out, "paired_squared_errors.csv"), row.names = FALSE)
  write.csv(subset(eem, !point_valid | !interval_valid), file.path(out, "failures.csv"),
    row.names = FALSE
  )
  write.csv(if (length(warn)) {
    do.call(rbind, warn)
  } else {
    data.frame(
      key = character(), method = character(), fold = integer(), stage = character(),
      role = character(), message = character()
    )
  }, file.path(out, "warnings.csv"), row.names = FALSE)
  write.csv(if (length(checks)) {
    do.call(rbind, checks)
  } else {
    data.frame()
  }, file.path(out, "identity_checks.csv"), row.names = FALSE)
  for (g in 1:3) {
    p <- file.path(out, basename(scenario_paths[g]))
    dir.create(p, showWarnings = FALSE)
    write.csv(subset(r, group == g), file.path(p, "replicates.csv"), row.names = FALSE)
    write.csv(subset(summary, group == g), file.path(p, "summary.csv"), row.names = FALSE)
    write.csv(subset(paired$summary, group == g), file.path(p, "paired_mse.csv"), row.names = FALSE)
  }
  writeLines(c(
    if (nrow(eem) == 3200) "COMPLETE" else "PARTIAL", paste(
      "EEM attempts:", nrow(eem),
      "of 3200"
    ), "Original 9600 method records and 48 summaries preserved.", "Paired difference = squared error(drcmd) - squared error(drcmd_eem); positive favors EEM.",
    "Pending EEM fits are not counted as failures. Coverage uses valid intervals."
  ), file.path(
    out,
    "STATUS.txt"
  ))
  eem_guard()
  cat("Saved four-method tables:", nrow(eem), "EEM attempts,", nrow(summary), "planned setting-method rows.\n")
  invisible(list(replicates = r, summary = summary, paired = paired$summary))
}
