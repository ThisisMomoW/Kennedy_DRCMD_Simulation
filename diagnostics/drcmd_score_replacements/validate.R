source("R/load.R")
source("diagnostics/drcmd_score_replacements/functions.R")
manifest <- check_study()
settings <- subset(manifest$settings, group == 1 & n == 500)
grid <- quad_grid(60)
checks <- list()
for (i in seq_len(nrow(settings))) {
  setting <- settings[i, ]
  base <- dgp_function(1)(grid, setting)
  population_score <- rep(0, nrow(grid))
  kappa_range <- c(Inf, -Inf)
  for (y in 0:1) {
    data <- data.frame(X1 = grid$X1, X2 = grid$X2, Y = y, R = 1, A_obs = 0)
    truth <- population_nuisances(data, setting)
    kappa_range <- range(kappa_range, truth$kappa, finite = TRUE)
    for (a in 0:1) {
      p_a <- if (a == 1) base$g else 1 - base$g
      m_a <- if (a == 1) base$m1 else base$m0
      p_y_given_a <- if (y == 1) m_a else 1 - m_a
      for (r in 0:1) {
        data$R <- r
        data$A_obs <- if (r == 1) a else NA_real_
        p_r <- if (r == 1) truth$kappa else 1 - truth$kappa
        arm_scores <- matrix(0, nrow(grid), 2)
        for (arm in 0:1) {
          g <- if (arm == 1) truth$g else 1 - truth$g
          lambda <- if (arm == 1) truth$lambda1 else 1 - truth$lambda1
          m <- truth[[paste0("m", arm)]]
          q <- observed_q(data, arm, m, g)
          h <- conditional_q(data$Y, m, g, lambda)
          center <- rep(setting[[paste0("risk", arm)]], nrow(grid))
          arm_scores[, arm + 1] <- centered_arm_score(data, q, h - center, center, truth$kappa)
        }
        population_score <- population_score + p_a * p_y_given_a * p_r * (arm_scores[, 2] - arm_scores[, 1])
      }
    }
  }
  oracle_ate <- sum(grid$weight * population_score)
  close_numeric(oracle_ate, setting$truth)
  checks[[i]] <- data.frame(s = setting$level, oracle_population_mean = oracle_ate,
    truth = setting$truth, error = abs(oracle_ate - setting$truth),
    true_kappa_min = min(kappa_range), true_kappa_max = max(kappa_range))
}
stopifnot(all(vapply(checks, function(x) x$true_kappa_min > .01 && x$true_kappa_max < .99, TRUE)))
write.csv(do.call(rbind, checks), "diagnostics/drcmd_score_replacements/results/population_checks.csv", row.names = FALSE)

# Missing-label safety and a row-permutation check using supplied fitted predictions.
checkpoint <- readRDS("diagnostics/drcmd_score_replacements/results/checkpoints/e05_r0087.rds")
data <- checkpoint$observed
p <- checkpoint$predictions
observed <- data$R == 1
q <- observed_q(data, 1, p$m1, p$g)
h <- p$h1 - p$center1
score <- centered_arm_score(data, q, h, p$center1, p$kappa)
permutation <- rev(seq_len(nrow(data)))
permuted <- centered_arm_score(data[permutation, ], q[permutation], h[permutation], p$center1[permutation], p$kappa[permutation])
close_numeric(score[permutation], permuted)
data$A_obs[!observed] <- 1
q_changed <- observed_q(data, 1, p$m1, p$g)
close_numeric(q[observed], q_changed[observed])
stopifnot(all(is.na(q_changed[!observed])))
close_numeric(score, centered_arm_score(data, q_changed, h, p$center1, p$kappa))
stopifnot(checkpoint$records$estimate[checkpoint$records$method == "baseline"] < -10)
writeLines("PASS: population oracle by exact A,Y,R enumeration; true denominators inside cutoff; missing-label safety; row alignment; finite extremes retained.",
  "diagnostics/drcmd_score_replacements/results/FORMULA_VERIFIED")

# Verify the saved native procedure, rather than inferring it from a file label.
selected <- which(manifest$jobs$setting %in% which(manifest$settings$scenario %in% settings$scenario))
configuration <- vector("list", length(selected))
for (j in seq_along(selected)) {
  job <- manifest$jobs[selected[j], ]
  native <- readRDS(checkpoint_path(job, "drcmd"))
  params <- native$fit$value$params
  stopifnot(identical(params$eem_ind, FALSE), identical(params$tml, FALSE),
    identical(params$default_learners, "SL.gam"), params$k == 5,
    native$audit$counts["est_varphi"] == 5,
    native$audit$counts["est_varphi_eem"] == 0,
    native$audit$counts["est_psi_tml"] == 0)
  configuration[[j]] <- data.frame(key = job$key, eem = params$eem_ind, tml = params$tml,
    outer_folds = length(native$audit$folds),
    ordinary_augmentation_calls = unname(native$audit$counts["est_varphi"]),
    gaussian_augmentation = all(vapply(Filter(function(x) x$stage == "est_varphi", native$audit$sl),
      function(x) x$family == "gaussian" && identical(x$library, "SL.gam"), TRUE)))
}
stopifnot(all(vapply(configuration, function(x) x$gaussian_augmentation, TRUE)))
write.csv(do.call(rbind, configuration), "diagnostics/drcmd_score_replacements/results/configuration_checks.csv", row.names = FALSE)
