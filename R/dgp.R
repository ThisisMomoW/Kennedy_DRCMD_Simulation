dgp_function <- function(group) {
  scenario_environment <- new.env(parent = globalenv())
  scenario_file <- file.path(scenario_paths[group], "dgp.R")
  sys.source(scenario_file, envir = scenario_environment)
  scenario_environment$dgp_parameters
}

quad_grid <- function(N = 80L) {
  # Gauss-Legendre weights below integrate the Uniform(-1,1) distribution.
  index <- 1:(N - 1)
  jacobi_matrix <- matrix(0, N, N)
  off_diagonal <- index / sqrt(4 * index * index - 1)
  jacobi_matrix[cbind(index, index + 1)] <- off_diagonal
  jacobi_matrix[cbind(index + 1, index)] <- off_diagonal
  quadrature <- eigen(jacobi_matrix, symmetric = TRUE)
  grid <- expand.grid(X1 = quadrature$values, X2 = quadrature$values)
  uniform_weights <- quadrature$vectors[1, ]^2
  grid$weight <- as.vector(outer(uniform_weights, uniform_weights))
  grid
}

settings_grid <- function() {
  settings <- do.call(rbind, lapply(1:3, function(group) {
    parameter_levels <- switch(group, c(1, 3, 5), c(0.5, 1.5, 3), c(1, 5))
    scenario_settings <- expand.grid(n = c(500L, 1000L), level = parameter_levels)
    scenario_settings$group <- group
    scenario_settings$delta <- if (group == 3) 2 else 0
    scenario_settings
  }))
  settings$scenario <- c(sprintf("e%02d", 1:12), sprintf("nl%02d", 1:4))
  settings$q <- 0.8
  settings$attempted <- 200L
  settings
}

population_settings <- function(N = 80L) {
  grid <- quad_grid(N)
  settings <- settings_grid()
  calibrated_settings <- vector("list", nrow(settings))

  for (i in seq_len(nrow(settings))) {
    setting <- settings[i, ]
    truth <- dgp_function(setting$group)(grid, setting)

    # Marginalize A first: P(Y=1 | X) = g(X)m1(X) + {1-g(X)}m0(X).
    outcome_probability <- truth$g * truth$m1 + (1 - truth$g) * truth$m0
    observation_predictor_y0 <- truth$scale * 0.4 * grid$X1
    observation_predictor_y1 <- truth$scale * (0.4 * grid$X1 + 0.2)

    population_observation_rate <- function(intercept) {
      kappa_y0 <- plogis(intercept + observation_predictor_y0)
      kappa_y1 <- plogis(intercept + observation_predictor_y1)
      # Sum over binary Y, then average over the population distribution of X.
      observation_given_x <- (1 - outcome_probability) * kappa_y0 +
        outcome_probability * kappa_y1
      sum(grid$weight * observation_given_x)
    }

    target_observation_rate <- 1 - setting$q
    calibration_error <- function(intercept) {
      population_observation_rate(intercept) - target_observation_rate
    }
    intercept <- uniroot(calibration_error, c(-20, 20), tol = 1e-13)$root
    risk0 <- sum(grid$weight * truth$m0)
    risk1 <- sum(grid$weight * truth$m1)
    risk_difference <- sum(grid$weight * (truth$m1 - truth$m0))

    calibrated_settings[[i]] <- data.frame(
      setting,
      c = intercept,
      truth = risk_difference,
      risk0 = risk0,
      risk1 = risk1,
      observation_rate = population_observation_rate(intercept),
      integration_N = N
    )
  }
  do.call(rbind, calibrated_settings)
}

generate_dataset <- function(setting) {
  n <- setting$n
  observed <- data.frame(X1 = runif(n, -1, 1), X2 = runif(n, -1, 1))
  truth <- dgp_function(setting$group)(observed, setting)
  latent_exposure <- rbinom(n, 1, truth$g)
  outcome_given_exposure <- ifelse(latent_exposure == 1, truth$m1, truth$m0)
  observed$Y <- rbinom(n, 1, outcome_given_exposure)
  kappa <- plogis(setting$c + truth$scale * (0.4 * observed$X1 + 0.2 * observed$Y))
  observed$R <- rbinom(n, 1, kappa)
  observed$A_obs <- ifelse(observed$R == 1, latent_exposure, NA_real_)

  # Bayes' rule supplies evaluation truth, never an estimator input.
  outcome_probability <- truth$g * truth$m1 + (1 - truth$g) * truth$m0
  outcome_likelihood_a1 <- ifelse(observed$Y == 1, truth$m1, 1 - truth$m1)
  outcome_likelihood <- ifelse(observed$Y == 1, outcome_probability, 1 - outcome_probability)
  lambda <- truth$g * outcome_likelihood_a1 / outcome_likelihood

  list(
    observed = observed,
    evaluation = list(
      latent_A = latent_exposure,
      g = truth$g,
      m0 = truth$m0,
      m1 = truth$m1,
      kappa = kappa,
      lambda = lambda
    )
  )
}
