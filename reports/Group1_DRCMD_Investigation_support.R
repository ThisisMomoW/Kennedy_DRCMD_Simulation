# Read-only synthesis: no data generation, nuisance fitting, or simulation calls.
group1_table <- function(data, caption, banner = NULL, note = NULL) {
  escape_text <- function(text) {
    text <- gsub("_", "\\\\_", text)
    gsub("%", "\\\\%", text)
  }
  caption <- escape_text(caption)
  table <- knitr::kable(data, format = "latex", booktabs = TRUE, position = "H",
    linesep = "", row.names = FALSE, caption = caption)
  if (!is.null(banner)) {
    heading <- paste0("\\toprule\n\\multicolumn{", ncol(data),
      "}{l}{\\textbf{", escape_text(banner), "}}\\\\\n\\midrule")
    table <- sub("\\toprule", heading, table, fixed = TRUE)
  }
  if (!is.null(note)) {
    footer <- paste0("\\end{tabular}\n\\par\\vspace{4pt}\n",
      "\\begin{minipage}{\\linewidth}\\raggedright ", escape_text(note), "\\end{minipage}")
    table <- sub("\\end{tabular}", footer, table, fixed = TRUE)
  }
  # Keep each compact table together and use a readable nine-point table font.
  cat(sub("\\centering", "\\centering\n\\small", table, fixed = TRUE))
}

group1_inputs <- function(root) {
  paths <- c(
    original_summary = "results/drcmd_eem_v1/comparison/summary.csv",
    original_records = "results/drcmd_eem_v1/comparison/replicates.csv",
    settings = "scenarios/01_observation_heterogeneity/settings.csv")
  directories <- c(score = "drcmd_score_replacements", training = "drcmd_training_weights",
    upstream = "drcmd_upstream_oracles", feasible = "drcmd_feasible_logistic_g")
  for (name in names(directories)) {
    for (file in c("summary", "replicates", "paired_mse")) {
      paths[paste(name, file, sep = "_")] <- file.path("diagnostics", directories[name],
        "results", paste0(file, ".csv"))
    }
  }
  paths <- c(paths,
    score_pairs = "diagnostics/drcmd_score_replacements/results/paired_squared_errors.csv",
    training_pairs = "diagnostics/drcmd_training_weights/results/pair_records.csv",
    training_ess = "diagnostics/drcmd_training_weights/results/ess.csv",
    upstream_pairs = "diagnostics/drcmd_upstream_oracles/results/paired_records.csv",
    upstream_trace = "diagnostics/drcmd_upstream_oracles/results/extreme_row_trace.csv",
    feasible_pairs = "diagnostics/drcmd_feasible_logistic_g/results/paired_records.csv",
    feasible_trace = "diagnostics/drcmd_feasible_logistic_g/results/row_traces.csv",
    propensity = "diagnostics/drcmd_feasible_logistic_g/results/propensity_summary.csv",
    logistic_fits = "diagnostics/drcmd_feasible_logistic_g/results/logistic_models.csv")
  data <- lapply(paths, function(path) read.csv(file.path(root, path), check.names = FALSE))
  data$original_summary <- subset(data$original_summary, group == 1)
  data$original_records <- subset(data$original_records, group == 1)
  data$paths <- paths
  data$hashes <- tools::md5sum(file.path(root, paths))
  data
}

group1_verify <- function(data, output) {
  checks <- list()
  check <- function(label, first, second, tolerance = 1e-10) {
    stopifnot(length(first) == length(second), identical(is.na(first), is.na(second)))
    difference <- max(abs(first - second), na.rm = TRUE)
    stopifnot(is.finite(difference), difference < tolerance)
    checks[[length(checks) + 1L]] <<- data.frame(check = label,
      compared_values = length(first), maximum_difference = difference)
  }
  match_records <- function(first, second, label) {
    stopifnot(!anyDuplicated(first$key), !anyDuplicated(second$key),
      all(first$key %in% second$key))
    second <- second[match(first$key, second$key), ]
    stopifnot(identical(first$data_hash, second$data_hash),
      identical(first$fold_hash, second$fold_hash))
    check(label, first$estimate, second$estimate)
  }
  original <- data$original_records
  stopifnot(nrow(original) == 4800, length(unique(original$key)) == 1200,
    nrow(data$original_summary) == 24, all(table(original$scenario, original$method) == 200))
  for (i in seq_len(nrow(data$original_summary))) {
    summary <- data$original_summary[i, ]
    rows <- original[original$scenario == summary$scenario & original$method == summary$method, ]
    finite <- rows[is.finite(rows$estimate), ]
    stopifnot(nrow(finite) == summary$point_n, sum(!rows$point_valid) == summary$point_failures,
      sum(rows$interval_valid) == summary$ci_n, summary$point_n == 200, summary$ci_n == 200)
    check(paste("Original RMSE", summary$scenario, summary$method),
      sqrt(mean((finite$estimate - finite$truth)^2)), summary$rmse)
  }
  for (part in c("score", "training", "upstream", "feasible")) {
    summary <- data[[paste0(part, "_summary")]]
    records <- data[[paste0(part, "_replicates")]]
    method_column <- if (part == "score") "method" else "version"
    for (i in seq_len(nrow(summary))) {
      row <- summary[i, ]
      selected <- records[records$s == row$s & records[[method_column]] == row[[method_column]], ]
      finite <- selected[is.finite(selected$estimate), ]
      stopifnot(nrow(selected) == row$attempted, row$attempted == 200)
      error <- finite$estimate - finite$truth
      check(paste(part, "RMSE", row$s, row[[method_column]]), sqrt(mean(error^2)), row$rmse)
      check(paste(part, "bias", row$s, row[[method_column]]), mean(error), row$bias)
    }
  }
  score <- data$score_replicates
  training <- data$training_replicates
  upstream <- data$upstream_replicates
  feasible <- data$feasible_replicates
  match_records(subset(score, method == "baseline"), subset(original, method == "drcmd"),
    "Score baseline versus original ordinary DRCMD")
  match_records(subset(training, version == "A"), subset(score, method == "baseline"),
    "Training A versus fully estimated score baseline")
  match_records(subset(training, version == "B"), subset(score, method == "true_kappa"),
    "Training B versus true-final-kappa score replacement")
  match_records(subset(upstream, version == "C"), subset(training, version == "C"),
    "Upstream C versus true-training-and-final-kappa C")
  match_records(subset(upstream, version == "oracle"), subset(score, method == "all_oracle"),
    "All-oracle benchmark across diagnostics")
  match_records(subset(feasible, version == "baseline"), subset(training, version == "A"),
    "Feasible study returns to original fully estimated baseline")
  match_records(subset(feasible, version == "kennedy_direct"), subset(original, method == "direct_m_gam"),
    "Feasible Kennedy context versus original direct GAM")

  pair_columns <- c(score = "squared_error_difference", training = "difference",
    upstream = "squared_error_change", feasible = "squared_error_change")
  for (part in names(pair_columns)) {
    summary <- data[[paste0(part, "_paired_mse")]]
    pairs <- data[[paste0(part, "_pairs")]]
    for (i in seq_len(nrow(summary))) {
      selected <- pairs[pairs$s == summary$s[i], ]
      if (part == "score") selected <- selected[selected$method == summary$method[i], ]
      if (part %in% c("training", "upstream")) {
        selected <- selected[selected$comparison == summary$comparison[i], ]
      }
      delta <- selected[[pair_columns[part]]]
      stopifnot(length(delta) == summary$paired_n[i], length(delta) == 200)
      check(paste(part, "paired MSE", i), mean(delta), summary$mse_difference[i])
      check(paste(part, "paired MCSE", i), sd(delta) / sqrt(length(delta)), summary$mcse[i])
    }
  }
  # Independently reconstruct the observed-arm pseudo-outcome and row contribution.
  trace <- subset(data$upstream_trace, key == "e05_r0180" & row == 110)
  for (version in c("C", "C_g", "C_m", "C_gm")) {
    p <- trace[trace$version == version, ]
    q <- p$m + (p$A_obs == p$arm) * (p$Y - p$m) / p$g
    arm_score <- p$h + (q - p$h) / p$kappa
    check(paste("Row 110 q", version), q, p$q)
    difference <- arm_score[p$arm == 1] - arm_score[p$arm == 0]
    check(paste("Row 110 RD contribution", version), difference / 500, p$rd_contribution[1])
  }
  for (i in seq_len(nrow(data$feasible_trace))) {
    p <- data$feasible_trace[i, ]
    check(paste("Feasible q1", p$key, p$version), p$m1 + p$A_obs * (p$Y - p$m1) / p$g1, p$q1)
  }
  stopifnot(identical(data$hashes, tools::md5sum(names(data$hashes))))
  checks <- do.call(rbind, checks)
  write.csv(checks, file.path(output, "numerical_checks.csv"), row.names = FALSE)
  write.csv(data.frame(path = unname(data$paths), md5 = unname(data$hashes)),
    file.path(output, "input_manifest.csv"), row.names = FALSE)
  checks
}

group1_tables <- function(data) {
  format_number <- function(x, digits = 3) formatC(x, digits = digits, format = "f")
  uncertainty <- function(x, se) paste0(format_number(x), " (", format_number(se), ")")
  original <- data$original_summary
  settings <- data$settings[order(data$settings$n, data$settings$level), ]
  first <- data.frame(n = settings$n, s = settings$level)
  methods <- c("Kennedy ratio GAM" = "original", "Kennedy direct GAM" = "direct_m_gam",
    "Ordinary DRCMD" = "drcmd", "DRCMD + EEM" = "drcmd_eem")
  for (name in names(methods)) {
    rows <- original[original$method == methods[name], ]
    first[[name]] <- format_number(rows$rmse[match(settings$scenario, rows$scenario)])
  }
  score_names <- c(baseline = "Fully estimated DRCMD", true_kappa = "True final kappa only",
    exact_h_fitted = "Exact h of fitted q only", true_kappa_exact_h = "Both final replacements",
    all_oracle = "All oracle: true kappa, g, m, h")
  second <- data.frame(Version = unname(score_names))
  for (s in c(1, 3, 5)) {
    rows <- data$score_summary[data$score_summary$s == s, ]
    rows <- rows[match(names(score_names), rows$method), ]
    second[[paste0("s = ", s)]] <- uncertainty(rows$rmse, rows$rmse_mcse)
  }
  third <- data.frame(Version = c("A: fully estimated", "B: final oracle", "C: training + final oracle", "D: logistic kappa"),
    `Training kappa` = c("Fitted GAM", "Fitted GAM", "True", "Fitted logistic"),
    `Final kappa` = c("Fitted GAM", "True", "True", "Fitted logistic"), check.names = FALSE)
  for (s in c(1, 5)) {
    rows <- data$training_summary[data$training_summary$s == s, ]
    third[[paste0("RMSE, s = ", s)]] <- format_number(rows$rmse[match(c("A", "B", "C", "D"), rows$version)])
  }
  fourth <- data.frame(Version = c("C: fitted g and m", "C_g: true g, fitted m", "C_m: fitted g, true m",
    "C_gm: true g and m", "All oracle: exact h also"),
    h = c(rep("Estimated", 4), "Exact"))
  for (s in c(1, 5)) {
    rows <- data$upstream_summary[data$upstream_summary$s == s, ]
    rows <- rows[match(c("C", "C_g", "C_m", "C_gm", "oracle"), rows$version), ]
    fourth[[paste0("RMSE, s = ", s)]] <- format_number(rows$rmse)
    fourth[[paste0("Outside, s = ", s)]] <- rows$outside
  }
  rows <- subset(data$upstream_trace, key == "e05_r0180" & row == 110 & arm == 1)
  rows <- rows[match(c("C", "C_g", "C_m", "C_gm"), rows$version), ]
  fifth <- data.frame(Version = rows$version, g1 = format_number(rows$g, 5),
    m1 = format_number(rows$m, 5), q1 = format_number(rows$q, 3), h1 = format_number(rows$h, 3),
    `Row RD / 500` = format_number(rows$rd_contribution, 3),
    `Full RD` = format_number(rows$replicate_estimate, 3), check.names = FALSE)
  rows <- data$feasible_summary
  labels <- c(baseline = "DRCMD: GAM propensity", logistic_g = "DRCMD: logistic propensity", kennedy_direct = "Kennedy direct GAM")
  sixth <- data.frame(s = rows$s, Method = unname(labels[rows$version]),
    `Bias (MCSE)` = uncertainty(rows$bias, rows$bias_mcse),
    `RMSE (MCSE)` = uncertainty(rows$rmse, rows$rmse_mcse), Outside = rows$outside,
    Failures = rows$failures, check.names = FALSE)
  rows <- data$propensity
  seventh <- data.frame(s = rows$s,
    `Propensity learner` = ifelse(rows$version == "baseline", "Weighted GAM", "Weighted logistic"),
    `g RMSE` = format_number(rows$g_rmse),
    `Cutoff hits / eligible` = paste0(rows$boundary_n, " / ", rows$central_n),
    Percent = format_number(100 * rows$boundary_fraction, 2), check.names = FALSE)
  list(original = first, score = second, training = third, upstream = fourth,
    row110 = fifth, feasible = sixth, propensity = seventh)
}

group1_paired_figure <- function(pairs, output) {
  pairs$baseline_error <- abs(pairs$baseline - pairs$truth)
  pairs$modified_error <- abs(pairs$modified - pairs$truth)
  stopifnot(all(pairs$baseline_error > 0), all(pairs$modified_error > 0))
  pairs$highlight <- factor(ifelse(pairs$baseline_top5, "Five largest baseline errors", "Other paired datasets"),
    levels = c("Other paired datasets", "Five largest baseline errors"))
  bounds <- do.call(rbind, lapply(c(1, 5), function(s) {
    p <- pairs[pairs$s == s, ]
    range <- range(c(p$baseline_error, p$modified_error))
    data.frame(s = s, baseline_error = range, modified_error = range)
  }))
  figure <- ggplot2::ggplot(pairs, ggplot2::aes(baseline_error, modified_error)) +
    ggplot2::geom_blank(data = bounds) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey45", linewidth = .4) +
    ggplot2::geom_point(ggplot2::aes(colour = highlight), size = 1.5, alpha = .8) +
    ggplot2::facet_wrap(~s, scales = "free", labeller = ggplot2::label_both) +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::scale_colour_manual(values = c("#365F85", "#C04B24")) +
    ggplot2::labs(x = "Absolute RD error: original GAM propensity",
      y = "Absolute RD error: logistic propensity", colour = NULL) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
  ggplot2::ggsave(file.path(output, "paired_absolute_errors.pdf"), figure, width = 6.5, height = 3.3)
  ggplot2::ggsave(file.path(output, "paired_absolute_errors.png"), figure, width = 6.5, height = 3.3, dpi = 320)
  quantiles <- do.call(rbind, lapply(c(1, 5), function(s) {
    p <- pairs[pairs$s == s, ]
    probabilities <- c(.5, .9, .95, .99, 1)
    data.frame(s = s, quantile = probabilities,
      baseline = unname(quantile(p$baseline_error, probabilities)),
      modified = unname(quantile(p$modified_error, probabilities)))
  }))
  write.csv(quantiles, file.path(output, "absolute_error_quantiles.csv"), row.names = FALSE)
  list(figure = figure, quantiles = quantiles)
}
