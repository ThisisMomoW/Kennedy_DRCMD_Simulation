# The quadratic term is in the outcome generator, not a supplied model feature.
dgp_parameters <- function(x, setting) {
  outcome_predictor <- 0.5 * x$X1 + 0.5 * x$X2 + 2 * (x$X1^2 - 1 / 3)
  propensity <- plogis(0.4 * x$X1 - 0.4 * x$X2)
  risk0 <- plogis(-0.5 + outcome_predictor)
  risk1 <- plogis(outcome_predictor)
  list(g = propensity, m0 = risk0, m1 = risk1, scale = setting$level)
}
