# Native package EEM: the only estimation-argument change is eem_ind=TRUE.
drcmd_eem_point <- function(dat) {
  stopifnot(identical(is.na(dat$A_obs), dat$R == 0))
  reset_audit()
  fit <- capture_fit(drcmd::drcmd(
    Y = dat$Y, A = dat$A_obs, X = dat[, c("X1", "X2"), drop = FALSE],
    default_learners = "SL.gam", eem_ind = TRUE, tml = FALSE, k = 5, cv_folds = 5, cutoff = 0.01,
    parallel = FALSE
  ))
  native_fit <- fit$value
  se <- NA_real_
  estimate <- NA_real_
  risks <- c(NA_real_, NA_real_)
  if (!is.null(native_fit)) {
    stopifnot(all(is.na(native_fit$params$Rprobs)), identical(native_fit$U, "A"))
    estimate <- as.numeric(native_fit$results$estimates$psi_hat_ate)
    se <- as.numeric(native_fit$results$ses$psi_hat_ate)
    risks <- c(native_fit$results$estimates$psi_0_hat, native_fit$results$estimates$psi_1_hat)
  }
  list(
    estimate = estimate, se = se, lower = estimate - 1.96 * se, upper = estimate + 1.96 * se, risks = risks,
    fit = fit, audit = read_audit(), inference_success = all(is.finite(c(estimate, se))) &&
      se >= 0
  )
}
