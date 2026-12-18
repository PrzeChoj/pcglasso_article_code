source("./experiments/Appendix_A/utils.R")
source("./experiments/Appendix_A/0_parameters.R")

instances_file <- "./experiments/Appendix_A/res_data/instances.RData"
load(instances_file)

run_fit <- function(S, solver, start, lambda, alpha) {
  carter <- solver == "pcglasso"
  tol <- if (carter) threshold_carter else tolerance_fast

  # Carter warns at max_iter but returns the previous iterate.
  hit_limit <- FALSE
  fit <- withCallingHandlers(
    fit_from_start(S, solver, start, tol, lambda, alpha),
    warning = function(w) {
      if (carter && conditionMessage(w) == "Maximum number of iterations reached") {
        hit_limit <<- TRUE
        invokeRestart("muffleWarning")
      }
    }
  )
  history <- fit_history(fit, solver)
  if (carter) {
    Theta <- fit
    attr(Theta, "history") <- NULL
  } else {
    Theta <- fit$Sinv
    hit_limit <- fit$n_iters >= max_cycles
  }

  # Check the final matrix outside the timed optimization.
  f_end <- tail(history$objective, 1L)
  f_check <- pcglasso_goal_function(S, lambda, alpha, Theta)
  if (!is.finite(f_check) || !isTRUE(all.equal(f_end, f_check))) {
    stop("Final objective does not match the returned precision matrix.")
  }
  list(history = history, Theta = Theta, hit_limit = hit_limit)
}

run_one <- function(row) {
  tryCatch({
    S <- instances[[row$K_structure]][[as.character(row$p)]][[row$m]]
    if (!is.matrix(S)) stop("Missing S. Run 1_instances_construction.R with the current M.")

    fit <- run_fit(S, row$solver, row$starting_point, row$lambda, row$alpha)
    h <- fit$history
    diagnostics <- data.frame(row, status = if (fit$hit_limit) "max_cycles" else "ok",
                              error = NA_character_, n_iters = tail(h$cycle, 1L),
                              f_end = tail(h$objective, 1L), row.names = NULL)
    list(raw = data.frame(row, h, row.names = NULL), diagnostics = diagnostics, Theta = fit$Theta)
  }, error = function(e) {
    diagnostics <- data.frame(row, status = "fail", error = conditionMessage(e),
                              n_iters = NA_integer_, f_end = NA_real_, row.names = NULL)
    list(raw = NULL, diagnostics = diagnostics, Theta = NULL)
  })
}
