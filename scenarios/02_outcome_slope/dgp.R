# X2 remains a supplied covariate although it has no generating effect.
dgp_parameters <- function(x, setting) {
  propensity <- plogis(0.4 * x$X1)
  risk0 <- plogis(-0.5 + setting$level * x$X1)
  risk1 <- plogis(setting$level * x$X1)
  list(g = propensity, m0 = risk0, m1 = risk1, scale = 1)
}
