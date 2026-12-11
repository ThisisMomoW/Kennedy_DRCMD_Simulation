# Arm-specific outcome GAMs reuse the fold-specific exposure-imputation weights.  Use the
# installed SL.gam wrapper, not a reimplementation or mgcv substitute.
dmg_start_audit <- function() {
  assign(".dmg_audit", new.env(parent = emptyenv()), .GlobalEnv)
  suppressMessages(trace("gam.fit", tracer = quote({
    gam_audit <- get(".dmg_audit", .GlobalEnv)
    gam_audit$input_weights <- as.numeric(weights)
    gam_audit$family <- family$family
    gam_audit$link <- family$link
  }), exit = quote({
    gam_audit <- get(".dmg_audit", .GlobalEnv)
    gam_audit$termination <- list(
      iterations = iter, maxit = maxit, backfit_iterations = bf.iter,
      old_deviance = old.dev, new_deviance = new.dev, epsilon = epsilon, needs_another_iteration = one.more,
      criterion_met = is.finite(new.dev) && is.finite(old.dev) && !isTRUE(one.more),
      deviance_relative_change = abs(old.dev - new.dev) / (old.dev + 0.1)
    )
  }), where = asNamespace("gam"), print = FALSE))
}
dmg_fit_fold <- function(training, evaluation, lambda_train) {
  training_data <- training[, c("X1", "X2", "Y"), drop = FALSE]
  training_x <- training_data[, c("X1", "X2"), drop = FALSE]
  validation_x <- evaluation[, c("X1", "X2"), drop = FALSE]
  stopifnot(length(lambda_train) == nrow(training_data), all(is.finite(lambda_train)), all(lambda_train >=
    0 & lambda_train <= 1), all(vapply(training_x, function(x) length(unique(x)) > 4, TRUE)))
  fits <- list()
  arm_predictions <- vector("list", 2)
  for (a in 0:1) {
    lambda_weights <- if (a == 1) {
      lambda_train
    } else {
      1 - lambda_train
    }
    gam_audit <- get(".dmg_audit", .GlobalEnv)
    rm(list = ls(gam_audit), envir = gam_audit)
    captured_fit <- capture_fit({
      wrapper_fit <- SuperLearner::SL.gam(
        Y = training_data$Y, X = training_x, newX = validation_x, family = quasibinomial(link = "logit"),
        obsWeights = lambda_weights, deg.gam = 2, cts.num = 4
      )
      outcome_model <- wrapper_fit$fit$object
      mean_prediction <- as.numeric(wrapper_fit$pred)
      stopifnot(
        all(is.finite(mean_prediction)), length(mean_prediction) == nrow(validation_x), length(outcome_model$prior.weights) ==
          length(lambda_weights), identical(as.numeric(outcome_model$prior.weights), as.numeric(lambda_weights)), identical(
          gam_audit$input_weights,
          as.numeric(lambda_weights)
        ), outcome_model$family$family == "quasibinomial", outcome_model$family$link == "logit",
        gam_audit$family == "quasibinomial", gam_audit$link == "logit", identical(attr(
          terms(outcome_model),
          "term.labels"
        ), c("s(X1, 2)", "s(X2, 2)"))
      )
      list(
        prediction = mean_prediction, coefficients = coef(outcome_model), formula = paste(deparse(formula(outcome_model)),
          collapse = " "
        ), prior_weights = as.numeric(outcome_model$prior.weights), model_rows = nrow(outcome_model$model),
        control = outcome_model$control, nonlinear_df = outcome_model$nl.df, df_residual = outcome_model$df.residual, rank = outcome_model$rank,
        all_iter_fields = outcome_model[which(names(outcome_model) == "iter")], backfit_iterations = outcome_model$bf.iter,
        deviance = outcome_model$deviance, convergence = gam_audit$termination
      )
    })
    # Preserve failure-stage instrumentation even if fitting/prediction fails.
    captured_fit$gam_fit_audit <- as.list(gam_audit)
    captured_fit$weights <- lambda_weights
    captured_fit$arm <- a
    fits[[a + 1L]] <- captured_fit
    arm_predictions[a + 1L] <- list(captured_fit$value$prediction)
  }
  list(fits = fits, m0 = arm_predictions[[1]], m1 = arm_predictions[[2]], success = all(vapply(
    fits, function(x) !is.null(x$value),
    TRUE
  )))
}
