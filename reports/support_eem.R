# Four-method saved-result validation and plots. No fitting occurs here.
report_methods <- c("original", "direct_m_gam", "drcmd", "drcmd_eem")
report_labels <- c(
  original = "Kennedy ratio GAM", direct_m_gam = "Kennedy direct GAM", drcmd = "DRCMD",
  drcmd_eem = "DRCMD EEM"
)
report_colors <- c(original = "#B8411A", direct_m_gam = "#00867D", drcmd = "#2E5378", drcmd_eem = "#8E5BB7")
report_paths <- c("scenarios/01_observation_heterogeneity", "scenarios/02_outcome_slope", "scenarios/03_nonlinear_outcome")
report_close <- function(a, b) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  stopifnot(length(a) == length(b), identical(is.na(a), is.na(b)))
  keep <- !is.na(a)
  stopifnot(all(abs(a[keep] - b[keep]) <= 1e-10 * (1 + abs(b[keep]))))
}
read_report_data <- function(root) {
  base <- file.path(root, "results/drcmd_eem_v1/comparison")
  stopifnot(readLines(file.path(base, "STATUS.txt"))[1] == "COMPLETE")
  replicates <- read.csv(file.path(base, "replicates.csv"))
  performance <- read.csv(file.path(base, "summary.csv"))
  stopifnot(nrow(replicates) == 12800, nrow(performance) == 64, length(unique(replicates$key)) == 3200, all(performance$attempted ==
    200), all(performance$pending == 0), setequal(unique(replicates$method), report_methods), !anyDuplicated(replicates[c(
    "key",
    "method"
  )]))
  checks <- list()
  for (i in seq_len(nrow(performance))) {
    records <- replicates[replicates$scenario == performance$scenario[i] & replicates$method == performance$method[i], ]
    finite <- is.finite(records$estimate)
    valid <- finite & is.finite(records$se) & records$se >= 0 & is.finite(records$lower) & is.finite(records$upper) &
      records$lower <= records$upper
    stopifnot(identical(records$point_valid, finite), identical(records$interval_valid, valid))
    estimation_errors <- records$estimate[finite] - records$truth[finite]
    interval_records <- records[valid, ]
    finite_n <- length(estimation_errors)
    interval_n <- nrow(interval_records)
    rmse <- if (finite_n) {
      sqrt(mean(estimation_errors^2))
    } else {
      NA_real_
    }
    coverage <- if (interval_n) {
      mean(interval_records$lower <= interval_records$truth & interval_records$truth <= interval_records$upper)
    } else {
      NA_real_
    }
    vals <- c(
      bias = if (finite_n) mean(estimation_errors) else NA_real_, bias_mcse = if (finite_n > 1) sd(estimation_errors) / sqrt(finite_n) else NA_real_,
      rmse = rmse, rmse_mcse = if (finite_n > 1 && rmse > 0) sd(estimation_errors^2) / (2 * rmse * sqrt(finite_n)) else NA_real_,
      coverage = coverage, coverage_mcse = if (interval_n) sqrt(coverage * (1 - coverage) / interval_n) else NA_real_
    )
    report_close(vals, as.numeric(performance[i, names(vals)]))
    stopifnot(nrow(records) == performance$attempted[i], finite_n == performance$point_n[i], interval_n == performance$ci_n[i], sum(!finite) ==
      performance$point_failures[i], sum(!valid) == performance$interval_failures[i], sum(abs(records$estimate[finite]) >
      1) == performance$rd_outside[i])
    checks[[i]] <- data.frame(scenario = performance$scenario[i], method = performance$method[i], max_difference = max(c(
      0,
      abs(vals - as.numeric(performance[i, names(vals)]))
    ), na.rm = TRUE))
  }
  for (records in split(replicates, replicates$key)) {
    stopifnot(nrow(records) == 4, length(unique(records$data_hash)) == 1, length(unique(records$fold_hash)) ==
      1)
    d <- records[records$method %in% c("drcmd", "drcmd_eem"), ]
    stopifnot(length(unique(d$fitting_seed)) == 1)
  }
  original <- read.csv(file.path(root, "results/replicates.csv"))
  old <- replicates[replicates$method != "drcmd_eem", ]
  old <- old[match(paste(original$key, original$method), paste(old$key, old$method)), ]
  for (n in names(original)) {
    if (is.numeric(original[[n]])) {
      report_close(old[[n]], original[[n]])
    } else {
      stopifnot(identical(old[[n]], original[[n]]))
    }
  }
  paired <- read.csv(file.path(base, "paired_mse.csv"))
  for (i in seq_len(nrow(paired))) {
    records <- replicates[replicates$scenario == paired$scenario[i] & replicates$point_valid, ]
    a <- records[records$method == "drcmd", ]
    b <- records[records$method == "drcmd_eem", ]
    p <- merge(a, b, by = "key")
    d <- (p$estimate.x - p$truth.x)^2 - (p$estimate.y - p$truth.y)^2
    report_close(if (length(d)) {
      mean(d)
    } else {
      NA_real_
    }, paired$difference[i])
    report_close(if (length(d) > 1) {
      sd(d) / sqrt(length(d))
    } else {
      NA_real_
    }, paired$mcse[i])
    stopifnot(nrow(p) == paired$paired_n[i])
  }
  totals <- do.call(rbind, lapply(report_methods, function(mm) {
    records <- replicates[replicates$method == mm, ]
    data.frame(
      method = mm, attempted = nrow(records), point_n = sum(records$point_valid), ci_n = sum(records$interval_valid),
      point_failures = sum(!records$point_valid), interval_failures = sum(!records$interval_valid),
      rd_outside = sum(abs(records$estimate[records$point_valid]) > 1)
    )
  }))
  coverage_lo <- min(pmax(0, performance$coverage - 1.96 * performance$coverage_mcse), na.rm = TRUE)
  limits <- list(rmse = range(pmax(.Machine$double.eps, performance$rmse - 1.96 * performance$rmse_mcse), performance$rmse +
    1.96 * performance$rmse_mcse, na.rm = TRUE), bias = range(performance$bias - 1.96 * performance$bias_mcse, performance$bias +
    1.96 * performance$bias_mcse, na.rm = TRUE), coverage = c(
    min(0.88, floor(coverage_lo * 20) / 20),
    1
  ))
  list(replicates = replicates, summary = performance, paired = paired, totals = totals, limits = limits, settings = lapply(
    report_paths,
    function(p) read.csv(file.path(root, p, "settings.csv"))
  ), checks = do.call(
    rbind,
    checks
  ))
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
      ggplot2::scale_shape_manual(values = c(
        original = 15, direct_m_gam = 16, drcmd = 18,
        drcmd_eem = 17
      ), labels = report_labels) +
      ggplot2::scale_linetype_manual(values = c(
        original = "dashed",
        direct_m_gam = "solid", drcmd = "dotted", drcmd_eem = "dotdash"
      ), labels = report_labels) +
      ggplot2::scale_x_continuous(breaks = sort(unique(plot_data$level))) +
      ggplot2::labs(
        x = if (metric ==
          "coverage") {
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
  patchwork::wrap_plots(panels, ncol = 1, guides = "collect") & ggplot2::theme(
    legend.position = "bottom",
    legend.text = ggplot2::element_text(size = 8)
  )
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
  table <- data.frame(
    n = format(scenario_summary$n, big.mark = ",", trim = TRUE), Parameter = scenario_summary$level, Estimator = unname(c(
      original = "Ratio GAM",
      direct_m_gam = "Direct GAM", drcmd = "DRCMD", drcmd_eem = "DRCMD EEM"
    )[scenario_summary$method]),
    `Bias (MCSE)` = fmt(scenario_summary$bias, scenario_summary$bias_mcse), `RMSE (MCSE)` = fmt(scenario_summary$rmse, scenario_summary$rmse_mcse),
    `Coverage (MCSE)` = fmt(scenario_summary$coverage, scenario_summary$coverage_mcse), `CI n` = scenario_summary$ci_n, check.names = FALSE
  )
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
