source("./experiments/Appendix_A/utils.R")
source("./experiments/Appendix_A/0_parameters.R")

instances_file <- "./experiments/Appendix_A/res_data/instances.RData"
load(instances_file)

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
    return(list(raw = result, Theta = NULL))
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
  best <- which.min(result$f_end)
  Theta <- if (length(best)) {
    if (solver == "pcglasso") fits[[best]]$Theta else fits[[best]]$Sinv
  }
  list(raw = result, Theta = Theta)
}

run_one <- function(row, tolerances) {
  S <- instances[[row$K_structure]][[as.character(row$p)]][[row$m]]
  if (!is.matrix(S)) stop("Missing S for: ", row$K_structure, " p=", row$p, " m=", row$m,
                          ". Run 1_instances_construction.R with the current M.")

  results <- run_thresholds(S, row$solver, row$starting_point, tolerances, row$lambda, row$alpha)
  results$raw <- data.frame(row, results$raw, row.names = NULL)
  results
}
