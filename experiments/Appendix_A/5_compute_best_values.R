# 80 seconds on 41 cores of AMD EPYC 7413

# Results distributed with the article.
data_dir <- "experiments/Appendix_A/res_data"
data_dir <- normalizePath(data_dir, mustWork = TRUE)

library(dplyr)
library(readr)
library(pbmcapply)

source("./experiments/Appendix_A/utils.R")
source("./experiments/Appendix_A/0_parameters.R")
load(file.path(data_dir, "instances.RData"))

grid <- expand.grid(
  p = p_vec, lambda = lambda_vec, alpha = alpha_vec, K_structure = graph_structure_vec,
  solver = solver_vec, starting_point = starting_point_vec,
  KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
)
expected_runs <- tidyr::expand_grid(grid, m = seq_len(M))
run_cols <- names(expected_runs)
instance_cols <- setdiff(run_cols, c("solver", "starting_point"))

raw_path <- file.path(data_dir, sprintf("raw_M%d.csv.gz", M))
meta_file <- file.path(data_dir, sprintf("metadata_M%d.rds", M))
matrices_path <- file.path(data_dir, sprintf("final_matrices_M%d.rds", M))
if (!file.exists(raw_path)) stop("Expected ", raw_path, " for M = ", M, " from 0_parameters.R.", call. = FALSE)

check_rows <- function(expected, observed, path) {
  keys <- names(expected)
  report <- function(rows, problem) {
    if (nrow(rows) == 0L) return()
    values <- unlist(rows[1L, keys, drop = FALSE], use.names = FALSE)
    stop(problem, " in ", path, ": ", paste(keys, values, sep = "=", collapse = ", "), call. = FALSE)
  }
  report(observed[duplicated(observed[keys]), , drop = FALSE], "Duplicate row")
  report(anti_join(observed, expected, by = keys), "Unexpected row")
  report(anti_join(expected, observed, by = keys), "Missing row")
}

meta <- readRDS(meta_file)
if (!all(c("status", "n_iters", "f_end") %in% names(meta$runs))) {
  stop("Missing run diagnostics in ", meta_file, ". Run 3_run_simulations.R first.", call. = FALSE)
}
settings <- list(M = M, tolerance_fast = tolerance_fast, threshold_carter = threshold_carter,
                 strict_tolerance = strict_tolerance, max_cycles = max_cycles)
for (key in names(settings)) {
  if (!isTRUE(meta[[key]] == settings[[key]])) {
    stop("Mismatch for ", key, " between 0_parameters.R and ", meta_file, call. = FALSE)
  }
}
check_rows(grid, meta$grid, meta_file)
check_rows(expected_runs, meta$runs, meta_file)
bad_runs <- meta$runs[!meta$runs$status %in% "ok", , drop = FALSE]
if (nrow(bad_runs)) {
  print(bad_runs, row.names = FALSE)
  stop("Resolve failed fits and cycle limits in script 3 before computing best values.", call. = FALSE)
}

# Reduce each history before matching it to the final matrix.
df_raw <- read_csv(raw_path, col_select = all_of(c(run_cols, "cycle", "step", "objective", "elapsed")),
                   show_col_types = FALSE)
run_summary <- df_raw %>%
  group_by(across(all_of(run_cols))) %>%
  summarise(
    valid = all(cycle == seq_len(n()) %/% 2L) &&
      identical(step, c("start", rep(c("D", "R"), length.out = n() - 1L))) &&
      all(is.finite(objective)) && all(is.finite(elapsed)) && first(elapsed) >= 0 && !is.unsorted(elapsed),
    last_cycle = last(cycle), last_objective = last(objective), history_min = min(objective),
    .groups = "drop"
  )
check_rows(expected_runs, run_summary, raw_path)

final_matrices <- readRDS(matrices_path)
check_rows(expected_runs, final_matrices, matrices_path)
valid_matrix <- function(Theta, p) {
  is.matrix(Theta) && is.numeric(Theta) && all(dim(Theta) == p) && all(is.finite(Theta))
}
runs_checked <- run_summary %>%
  left_join(meta$runs, by = run_cols) %>%
  left_join(final_matrices, by = run_cols, suffix = c("", "_matrix"))

# Both RDS files store the same f_end. CSV conversion may change its last digits.
bad <- runs_checked %>%
  filter(!coalesce(valid & mapply(valid_matrix, Theta, p) & last_cycle == n_iters &
                     is.finite(f_end) & f_end == f_end_matrix &
                     abs(last_objective - f_end) <= 8 * .Machine$double.eps * pmax(1, abs(f_end)), FALSE))
if (nrow(bad)) {
  print(bad[run_cols], n = Inf)
  stop("Inconsistent histories, diagnostics or final matrices from script 3.", call. = FALSE)
}

# Only final iterates have matrices. Earlier steps still contribute to the benchmark.
best_starts <- runs_checked %>%
  group_by(across(all_of(instance_cols))) %>%
  mutate(raw_min = min(history_min)) %>%
  slice_min(f_end, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(all_of(instance_cols), source_solver = solver, source_start = starting_point,
                source_f_end = f_end, raw_min, Theta)

load(file.path(data_dir, "instances.RData"))

compute_best_value_for_i <- function(i) {
  info <- best_starts[i, ]
  tryCatch({
    S <- instances[[info$K_structure]][[as.character(info$p)]][[info$m]]
    fit <- fit_from_start(
      S, "pcglassoFast_Dual", info$source_start, strict_tolerance, info$lambda, info$alpha,
      starting_matrix = info$Theta[[1L]]
    )
    history <- fit_history(fit, "pcglassoFast_Dual")
    if (!isTRUE(all.equal(history$objective[1L], info$source_f_end))) {
      stop("Initial Dual objective does not match the selected final matrix.")
    }
    reference_end <- tail(history$objective, 1L)
    f_check <- pcglasso_goal_function(S, info$lambda, info$alpha, fit$Sinv)
    if (!isTRUE(all.equal(reference_end, f_check))) {
      stop("Final Dual objective does not match the returned precision matrix.")
    }
    tibble::tibble(
      status = if (fit$n_iters >= max_cycles) "max_cycles" else "ok",
      error = NA_character_, n_iters = fit$n_iters,
      reference_min = min(history$objective), reference_end = reference_end,
      history = list(history), Theta = list(fit$Sinv)
    )
  }, error = function(e) {
    tibble::tibble(status = "fail", error = conditionMessage(e), n_iters = NA_integer_,
                   reference_min = NA_real_, reference_end = NA_real_,
                   history = list(NULL), Theta = list(NULL))
  })
}

n_cores <- min(nrow(best_starts), max(1L, parallel::detectCores(logical = FALSE) - 1L, na.rm = TRUE))

start_time <- Sys.time()
results <- pbmclapply(seq_len(nrow(best_starts)), compute_best_value_for_i, mc.cores = n_cores)
stopifnot(all(vapply(results, is.data.frame, logical(1))))
reference_fits <- bind_cols(dplyr::select(best_starts, -Theta), bind_rows(results)) %>%
  mutate(strict_tolerance = strict_tolerance, best_value = pmin(raw_min, reference_min))

# Preserve diagnostics and returned matrices even if the series needs to be repeated.
ref_path <- file.path(data_dir, sprintf("reference_fits_M%d.rds", M))
saveRDS(reference_fits, ref_path)
message("Saved: ", ref_path)
problems <- reference_fits %>%
  filter(status != "ok") %>%
  dplyr::select(all_of(instance_cols), source_solver, source_start, status, n_iters, error)
if (nrow(problems)) {
  print(problems, n = Inf, width = Inf)
  stop("Incomplete reference fits. See ", ref_path, ".",
       if (any(problems$status == "max_cycles"))
         " Increase max_cycles in 0_parameters.R and rerun the experiment.",
       call. = FALSE)
}

group_keys <- reference_fits %>% dplyr::select(all_of(instance_cols), best_value)

out_path <- file.path(data_dir, sprintf("group_keys_with_best_value_M%d.csv", M))
write_csv(group_keys, out_path)
message("Saved: ", out_path)

end_time <- Sys.time()
message("Done.")
print(end_time - start_time)
