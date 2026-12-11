# X1 and X2 are independent Uniform(-1,1); only the observation scale s varies.
dgp_parameters <- function(x, setting) {
  propensity <- plogis(0.4 * x$X1 - 0.4 * x$X2)
  risk0 <- plogis(-0.5 + 0.5 * x$X1 + 0.5 * x$X2)
  risk1 <- plogis(0.5 * x$X1 + 0.5 * x$X2)
  list(g = propensity, m0 = risk0, m1 = risk1, scale = setting$level)
}
