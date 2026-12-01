source("./experiments/Appendix_A/utils.R")
source("./experiments/Appendix_A/0_parameters.R")

load("./experiments/Appendix_A/res_data/instances.RData")

run_thresholds <- function(S, solver, start, tolerances, lambda, alpha) {
  if (!is.numeric(tolerances) || !is.null(dim(tolerances)) || length(tolerances) < 2L ||
      any(!is.finite(tolerances)) || any(tolerances <= 0) || any(diff(tolerances) >= 0)) {
    stop("Supply at least two finite positive tolerances in strictly decreasing order.")
  }
  solver_tol <- if (solver == "pcglasso") tolerances * pcglasso_tolerance_multiplier else tolerances
  fits <- tryCatch(fit_from_start(S, solver, start, solver_tol, lambda, alpha), error = identity)
  result <- data.frame(tolerance = tolerances, status = "not_reached", time = NA_real_,
                       f_end = NA_real_, n_iters = NA_integer_, error = NA_character_,
                       stringsAsFactors = FALSE)
  if (inherits(fits, "error")) {
    result$status <- "fail"
    result$error <- conditionMessage(fits)
    return(result)
  }

  for (i in seq_along(tolerances)) {
    fit <- fits[[i]]
    if (is.null(fit)) next
    result$time[i] <- as.numeric(fit$optimization_time, units = "secs")
    result$n_iters[i] <- as.integer(fit$n_iters)
    Sinv <- if (solver == "pcglasso") fit$Theta else fit$Sinv
    value <- tryCatch(pcglasso_goal_function(S, lambda, alpha, Sinv), error = identity)
    if (inherits(value, "error") || !is.finite(value)) {
      result$status[i] <- "fail"
      result$error[i] <- if (inherits(value, "error")) conditionMessage(value) else "Non-finite objective"
    } else {
      result$status[i] <- "ok"
      result$f_end[i] <- value
    }
  }
  result
}

run_one <- function(row) {
  p <- row$p
  lambda <- row$lambda
  alpha <- row$alpha
  K_structure <- row$K_structure
  solver <- row$solver
  starting_point <- row$starting_point
  tolerance <- row$tolerance

  if (!is.numeric(tolerance) || length(tolerance) != 1 || tolerance <= 0) stop("Bad tolerance")

  S <- instances[[K_structure]][[as.character(p)]]
  if (is.null(S)) stop("Missing S for: ", K_structure, " p=", p)

  if (solver == "pcglasso") {
    tolerance <- tolerance * pcglasso_tolerance_multiplier
  }

  res <- tryCatch(
    {
      t0 <- proc.time()[["elapsed"]]
      f_end <- value_after_optimization(S, solver, starting_point, tolerance, lambda, alpha)
      t1 <- proc.time()[["elapsed"]]
      list(status = "ok", time = t1 - t0, f_end = f_end, error = NA_character_)
    },
    error = function(e) {
      list(status = "fail", time = NA_real_, f_end = NA_real_, error = conditionMessage(e))
    }
  )

  c(as.list(row), res)
}
