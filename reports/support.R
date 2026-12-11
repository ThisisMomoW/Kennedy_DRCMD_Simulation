# Saved-result checks and graphics only; no estimator is called during rendering.
report_methods <- c("original", "direct_m_gam", "drcmd")
report_labels <- c(original = "Kennedy ratio GAM", direct_m_gam = "Kennedy direct GAM", drcmd = "DR-CMD")
report_colors <- c(original = "#B8411A", direct_m_gam = "#00867D", drcmd = "#2E5378")
report_paths <- c("scenarios/01_observation_heterogeneity", "scenarios/02_outcome_slope", "scenarios/03_nonlinear_outcome")
read_report_data <- function(root) {
  replicates <- read.csv(file.path(root, "results/replicates.csv"))
  performance <- read.csv(file.path(root, "results/summary.csv"))
  stopifnot(nrow(replicates) == 9600, nrow(performance) == 48, length(unique(replicates$key)) == 3200, all(performance$attempted ==
    200), setequal(unique(replicates$method), report_methods), !anyDuplicated(replicates[c("key", "method")]))
  checks <- list()
  for (i in seq_len(nrow(performance))) {
    records <- replicates[replicates$scenario == performance$scenario[i] & replicates$method == performance$method[i], ]
    estimation_errors <- records$estimate[is.finite(records$estimate)] - records$truth[is.finite(records$estimate)]
    interval_records <- records[records$interval_valid, ]
    covered <- interval_records$lower <= interval_records$truth & interval_records$truth <= interval_records$upper
    rmse <- sqrt(mean(estimation_errors^2))
    coverage <- mean(covered)
    vals <- c(bias = mean(estimation_errors), bias_mcse = sd(estimation_errors) / sqrt(length(estimation_errors)), rmse = rmse, rmse_mcse = sd(estimation_errors^2) / (2 *
      rmse * sqrt(length(estimation_errors))), coverage = coverage, coverage_mcse = sqrt(coverage * (1 - coverage) / length(covered)))
    err <- max(abs(vals - as.numeric(performance[i, names(vals)])))
    stopifnot(
      err < 1e-10 * (1 + max(abs(vals))), nrow(records) == 200, length(estimation_errors) == performance$point_n[i],
      nrow(interval_records) == performance$ci_n[i]
    )
    checks[[i]] <- data.frame(scenario = performance$scenario[i], method = performance$method[i], max_difference = err)
  }
  for (records in split(replicates, replicates$key)) {
    stopifnot(length(unique(records$data_hash)) == 1, length(unique(records$fold_hash)) ==
      1)
  }
  for (g in 1:3) {
    loc <- read.csv(file.path(root, report_paths[g], "results/summary.csv"))
    a <- performance[performance$group == g, ]
    b <- loc[match(paste(a$scenario, a$method), paste(loc$scenario, loc$method)), ]
    stopifnot(isTRUE(all.equal(a$rmse, b$rmse)), isTRUE(all.equal(a$coverage, b$coverage)))
  }
  paired <- read.csv(file.path(root, "results/paired_mse.csv"))
  for (i in seq_len(nrow(paired))) {
    records <- replicates[replicates$scenario == paired$scenario[i] & replicates$point_valid, ]
    a <- records[records$method == "drcmd", ]
    b <- records[records$method == paired$comparator[i], ]
    p <- merge(a, b, by = "key")
    d <- (p$estimate.x - p$truth.x)^2 - (p$estimate.y - p$truth.y)^2
    stopifnot(nrow(p) == paired$paired_n[i], abs(mean(d) - paired$difference[i]) < 1e-09 *
      (1 + abs(mean(d))), abs(sd(d) / sqrt(length(d)) - paired$mcse[i]) < 1e-09 * (1 +
      paired$mcse[i]))
  }
  totals <- do.call(rbind, lapply(report_methods, function(mm) {
    records <- replicates[replicates$method == mm, ]
    data.frame(
      method = mm, attempted = nrow(records), point_n = sum(records$point_valid), ci_n = sum(records$interval_valid),
      point_failures = sum(!records$point_valid), interval_failures = sum(!records$interval_valid),
      rd_outside = sum(abs(records$estimate[records$point_valid]) > 1)
    )
  }))
  coverage_lo <- min(pmax(0, performance$coverage - 1.96 * performance$coverage_mcse))
  limits <- list(
    rmse = range(pmax(.Machine$double.eps, performance$rmse - 1.96 * performance$rmse_mcse), performance$rmse +
      1.96 * performance$rmse_mcse), bias = range(performance$bias - 1.96 * performance$bias_mcse, performance$bias + 1.96 * performance$bias_mcse),
    coverage = c(min(0.88, floor(coverage_lo * 20) / 20), 1)
  )
  list(replicates = replicates, summary = performance, paired = paired, totals = totals, limits = limits, settings = lapply(
    report_paths,
    function(p) read.csv(file.path(root, p, "settings.csv"))
  ), checks = do.call(
    rbind,
    checks
  ), reference = read.csv(file.path(root, "results/reference_comparison.csv")))
}
report_scenario_plot <- function(data, group) {
  scenario_summary <- data$summary[data$summary$group == group, ]
  scenario_summary$method <- factor(scenario_summary$method, levels = report_methods)
  scenario_summary$sample_size <- factor(scenario_summary$n, levels = c(500, 1000), labels = c("n = 500", "n = 1,000"))
  panels <- list()
  for (metric in c("rmse", "bias", "coverage")) {
    plot_data <- scenario_summary
    plot_data$value <- plot_data[[metric]]
    plot_data$lo <- plot_data$value - 1.96 * plot_data[[paste0(metric, "_mcse")]]
    plot_data$hi <- plot_data$value + 1.96 * plot_data[[paste0(metric, "_mcse")]]
    if (metric == "rmse") {
      plot_data$lo <- pmax(.Machine$double.eps, plot_data$lo)
    }
    if (metric == "coverage") {
      plot_data$lo <- pmax(0, plot_data$lo)
      plot_data$hi <- pmin(1, plot_data$hi)
    }
    offset <- min(diff(sort(unique(plot_data$level)))) * 0.045
    panel <- ggplot2::ggplot(plot_data, ggplot2::aes(level, value,
      color = method, shape = method,
      linetype = method, group = method
    )) +
      ggplot2::geom_errorbar(ggplot2::aes(
        ymin = lo,
        ymax = hi
      ), width = offset, linewidth = 0.3, position = ggplot2::position_dodge(offset)) +
      ggplot2::geom_line(linewidth = 0.5, position = ggplot2::position_dodge(offset)) +
      ggplot2::geom_point(size = 1.7, position = ggplot2::position_dodge(offset)) +
      ggplot2::facet_wrap(~sample_size,
        nrow = 1
      ) +
      ggplot2::scale_color_manual(values = report_colors, labels = report_labels) +
      ggplot2::scale_shape_manual(
        values = c(original = 15, direct_m_gam = 16, drcmd = 18),
        labels = report_labels
      ) +
      ggplot2::scale_linetype_manual(values = c(
        original = "dashed",
        direct_m_gam = "solid", drcmd = "dotted"
      ), labels = report_labels) +
      ggplot2::scale_x_continuous(breaks = sort(unique(plot_data$level))) +
      ggplot2::labs(
        x = if (metric == "coverage") {
          if (group == 2) {
            "Outcome slope b"
          } else {
            "Observation-probability scale s"
          }
        } else {
          NULL
        }, y = c(rmse = "RMSE", bias = "Bias", coverage = "95% CI coverage")[[metric]],
        color = NULL, shape = NULL, linetype = NULL
      ) +
      ggplot2::theme_classic(base_size = 10) +
      ggplot2::theme(
        strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold"),
        legend.position = "bottom", panel.grid.major.y = ggplot2::element_line(
          color = "grey90",
          linewidth = 0.2
        ), axis.line = ggplot2::element_line(linewidth = 0.25)
      )
    if (metric == "rmse") {
      panel <- panel + ggplot2::scale_y_log10(limits = data$limits$rmse, breaks = c(
        0.05, 0.1,
        0.3, 1, 3, 10, 30
      ), labels = c("0.05", "0.1", "0.3", "1", "3", "10", "30"))
    }
    if (metric == "bias") {
      panel <- panel + ggplot2::geom_hline(yintercept = 0, linetype = 2, color = "grey55", linewidth = 0.3) +
        ggplot2::scale_y_continuous(
          trans = scales::pseudo_log_trans(sigma = 0.02),
          limits = data$limits$bias, breaks = c(-1, -0.1, 0, 0.1, 1)
        )
    }
    if (metric == "coverage") {
      panel <- panel + ggplot2::geom_hline(
        yintercept = 0.95, linetype = 2, color = "grey55",
        linewidth = 0.3
      ) + ggplot2::scale_y_continuous(
        limits = data$limits$coverage,
        breaks = c(0.9, 0.95, 1)
      )
    }
    if (metric != "coverage") {
      panel <- panel + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
    }
    if (metric != "rmse") {
      panel <- panel + ggplot2::theme(strip.text = ggplot2::element_blank(), strip.background = ggplot2::element_blank())
    }
    panels[[metric]] <- panel
  }
  patchwork::wrap_plots(panels, ncol = 1, guides = "collect") & ggplot2::theme(legend.position = "bottom")
}
report_cell <- function(data, id, method, field) {
  z <- data$summary[data$summary$scenario == id & data$summary$method == method, field]
  stopifnot(length(z) == 1)
  z
}
report_appendix_table <- function(data, group) {
  scenario_summary <- data$summary[data$summary$group == group, ]
  scenario_summary <- scenario_summary[order(scenario_summary$n, scenario_summary$level, match(scenario_summary$method, report_methods)), ]
  fmt <- function(x, se) sprintf("%.3f (%.3f)", x, se)
  table <- data.frame(n = format(scenario_summary$n, big.mark = ",", trim = TRUE), Parameter = scenario_summary$level, Estimator = unname(c(
    original = "Ratio GAM",
    direct_m_gam = "Direct GAM", drcmd = "DR-CMD"
  )[scenario_summary$method]), `Bias (MCSE)` = fmt(
    scenario_summary$bias,
    scenario_summary$bias_mcse
  ), `RMSE (MCSE)` = fmt(scenario_summary$rmse, scenario_summary$rmse_mcse), `Coverage (MCSE)` = fmt(
    scenario_summary$coverage,
    scenario_summary$coverage_mcse
  ), `CI n` = scenario_summary$ci_n, check.names = FALSE)
  names(table)[2] <- if (group == 2) {
    "b"
  } else {
    "s"
  }
  knitr::kable(table,
    format = "latex", booktabs = TRUE, longtable = TRUE, row.names = FALSE,
    caption = paste(c("Observation-probability heterogeneity", "Outcome slope", "Quadratic outcome logit")[group],
      ": numerical results.",
      sep = ""
    )
  )
}
