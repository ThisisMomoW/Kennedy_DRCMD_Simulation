# Read-only tracing. Estimator bodies and installed packages are unchanged.  Context
# capture adds warning provenance without changing warning handling or RNG.
study_context <- new.env(parent = emptyenv())
study_context$method <- ""
study_context$fold <- 0L
capture_fit <- function(expr) {
  messages <- character()
  warnings <- character()
  warning_details <- list()
  error_message <- ""
  start_time <- proc.time()[3]
  value <- NULL
  console <- capture.output({
    value <- tryCatch(withCallingHandlers(expr, warning = function(x) {
      message <- conditionMessage(x)
      warnings <<- c(warnings, message)
      audit_environment <- if (exists(".gam_audit", .GlobalEnv)) {
        get(".gam_audit", .GlobalEnv)
      } else {
        NULL
      }
      native <- study_context$method == "drcmd" && !is.null(audit_environment)
      warning_details[[length(warning_details) + 1L]] <<- list(
        method = study_context$method, fold = if (native) audit_environment$fold else study_context$fold,
        stage = if (native) audit_environment$stage else "native_or_local_fit", role = if (native) audit_environment$role else "",
        message = message
      )
      invokeRestart("muffleWarning")
    }, message = function(x) {
      messages <<- c(messages, conditionMessage(x))
      invokeRestart("muffleMessage")
    }), error = function(x) {
      error_message <<- conditionMessage(x)
      NULL
    })
  })
  list(
    value = value, warnings = warnings, warning_details = warning_details, messages = messages, error = error_message,
    console = console, seconds = unname(proc.time()[3] - start_time)
  )
}
study_audit_reset <- function() {
  assign(".gam_audit", new.env(parent = emptyenv()), .GlobalEnv)
  reset_audit()
  audit_environment <- get(".gam_audit", .GlobalEnv)
  audit_environment$active <- FALSE
  audit_environment$fold <- 0L
  audit_environment$role <- ""
  audit_environment$augmentation <- 0L
  audit_environment$fold_results <- list()
  audit_environment$centering <- list()
  audit_environment$raw <- list()
}
study_start_audit <- function() {
  study_audit_reset()
  for (n in c("drcmd", "est_kappa", "est_g", "est_m_a", "est_varphi", "est_varphi_eem", "est_psi_tml")) {
    expr <- substitute(
      {
        audit_environment <- get(".gam_audit", .GlobalEnv)
        if (audit_environment$active) {
          audit_environment$counts[N] <- audit_environment$counts[N] + 1L
          audit_environment$stage <- N
          audit_environment$role <- ""
          if (N == "est_varphi") audit_environment$augmentation <- 0L
        }
      },
      list(N = n)
    )
    suppressMessages(trace(n, tracer = expr, where = asNamespace("drcmd"), print = FALSE))
  }
  suppressMessages(trace("create_folds", exit = quote({
    audit_environment <- get(".gam_audit", .GlobalEnv)
    if (audit_environment$active) audit_environment$folds <- returnValue()
  }), where = asNamespace("drcmd"), print = FALSE))
  suppressMessages(trace("drcmd_est_fold", tracer = quote({
    audit_environment <- get(".gam_audit", .GlobalEnv)
    if (audit_environment$active) audit_environment$fold <- audit_environment$fold + 1L
  }), exit = quote({
    audit_environment <- get(".gam_audit", .GlobalEnv)
    if (audit_environment$active) audit_environment$fold_results[[audit_environment$fold]] <- returnValue()
  }), where = asNamespace("drcmd"), print = FALSE))
  suppressMessages(trace("get_phi_hat", exit = quote({
    audit_environment <- get(".gam_audit", .GlobalEnv)
    if (audit_environment$active) {
      v <- returnValue()
      audit_environment$centering[[audit_environment$fold]] <- list(plugin0 = v$plugin0, plugin1 = v$plugin1, training_ids = idx)
    }
  }), where = asNamespace("drcmd"), print = FALSE))
  suppressMessages(trace("fit_augmentation_sl", tracer = quote({
    audit_environment <- get(".gam_audit", .GlobalEnv)
    if (audit_environment$active) {
      audit_environment$augmentation <- audit_environment$augmentation + 1L
      audit_environment$role <- c("unused_direct_contrast", "arm1", "arm0")[audit_environment$augmentation]
    }
  }), where = asNamespace("drcmd"), print = FALSE))
  for (n in c("truncate_r", "truncate_g")) {
    expr <- substitute(
      {
        audit_environment <- get(".gam_audit", .GlobalEnv)
        if (audit_environment$active) {
          audit_environment$raw[[length(audit_environment$raw) + 1L]] <- list(
            fold = audit_environment$fold, target = N, raw = as.numeric(x),
            cutoff = cutoff
          )
          audit_environment$clipping[[length(audit_environment$clipping) + 1L]] <- list(
            fold = audit_environment$fold, function_name = N,
            n = length(x), clipped = sum(x < cutoff | x > 1 - cutoff), min = min(x),
            max = max(x), cutoff = cutoff
          )
        }
      },
      list(N = n)
    )
    suppressMessages(trace(n, tracer = expr, where = asNamespace("drcmd"), print = FALSE))
  }
  suppressMessages(trace("SuperLearner", tracer = quote({
    audit_environment <- get(".gam_audit", .GlobalEnv)
    if (audit_environment$active) {
      observation_weights <- obsWeights
      if (is.null(observation_weights)) observation_weights <- rep(1, length(Y))
      audit_environment$sl[[length(audit_environment$sl) + 1L]] <- list(
        fold = audit_environment$fold, stage = audit_environment$stage, role = audit_environment$role,
        n = length(Y), weights = as.numeric(observation_weights), response = as.numeric(Y), family = family$family,
        library = SL.library, requested_V = cvControl$V
      )
    }
  }), where = asNamespace("SuperLearner"), print = FALSE))
  suppressMessages(trace("CVFolds", exit = quote({
    audit_environment <- get(".gam_audit", .GlobalEnv)
    if (audit_environment$active) {
      f <- returnValue()
      audit_environment$cv[[length(audit_environment$cv) + 1L]] <- list(
        fold = audit_environment$fold, stage = audit_environment$stage, role = audit_environment$role,
        n = N, requested_V = cvControl$V, actual_V = length(f), evaluation_counts = lengths(f),
        training_counts = N - lengths(f)
      )
    }
  }), where = asNamespace("SuperLearner"), print = FALSE))
  suppressMessages(trace("kennedy_fold", tracer = quote({
    study_context$fold <- study_context$fold + 1L
  }), where = .GlobalEnv, print = FALSE))
}
