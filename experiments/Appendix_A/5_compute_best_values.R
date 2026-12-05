# 40 seconds on 110 cores of AMD Rome 7742

# Results distributed with the article.
data_dir <- "experiments/Appendix_A/res_data"
data_dir <- normalizePath(data_dir, mustWork = TRUE)

library(dplyr)
library(readr)
library(future.apply)

source("./experiments/Appendix_A/4_functions_plot.R")

grid <- expand.grid(
  p = p_vec, lambda = lambda_vec, alpha = alpha_vec, K_structure = graph_structure_vec,
  solver = solver_vec, starting_point = starting_point_vec,
  KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
)
config_cols <- names(grid)
raw_path <- file.path(data_dir, sprintf("raw_M%d.csv", M))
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

# Allow for roundoff when comparing thresholds read from CSV with R values.
check_tolerances <- function(observed, expected, path) {
  if (length(observed) != length(expected) || any(!is.finite(observed)) ||
      any(abs(observed - expected) > 8 * .Machine$double.eps * abs(expected))) {
    stop("Tolerance mismatch in ", path, ". Expected: ", toString(expected),
         ". Found: ", toString(observed), call. = FALSE)
  }
}

meta_file <- list.files(data_dir, "^metadata_M[0-9]+\\.rds$", full.names = TRUE)
if (length(meta_file) > 1L) stop("Expected one metadata file, found: ", toString(meta_file), call. = FALSE)
if (length(meta_file) == 1L) {
  meta <- readRDS(meta_file)
  if (!isTRUE(meta$M == M)) stop("Expected M = ", M, ", found ", meta$M, " in ", meta_file, call. = FALSE)
  multiplier <- meta[["carter_multiplier"]]
  if (!is.numeric(multiplier) || !isTRUE(multiplier == pcglasso_tolerance_multiplier)) {
    stop("Expected carter_multiplier = ", pcglasso_tolerance_multiplier, ", found ", deparse1(multiplier),
         " in ", meta_file, call. = FALSE)
  }
  check_rows(grid, meta$grid, meta_file)
  check_tolerances(meta$tolerances, tolerance_list, meta_file)
}
if (length(meta_file) == 1L && "instances_md5" %in% names(meta)) {
  actual_md5 <- unname(tools::md5sum(instances_file))
  if (is.na(actual_md5) || !identical(actual_md5, meta$instances_md5)) {
    stop("MD5 mismatch for ", instances_file, ". Expected ", meta$instances_md5,
         " from ", meta_file, ", found ", actual_md5, ".", call. = FALSE)
  }
} else {
  message("No saved checksum for this run. Use the original instances.RData.")
}

df_raw <- read_csv(raw_path, col_select = all_of(c(config_cols, "tolerance", "m", "status", "time", "f_end")),
                   show_col_types = FALSE)

bad_status <- unique(df_raw$status[!df_raw$status %in% "ok"])
if (length(bad_status)) {
  stop("Incomplete run in ", raw_path, ". Found status: ", paste(bad_status, collapse = ", "), call. = FALSE)
}
if (any(!is.finite(df_raw$f_end)) || any(!is.finite(df_raw$time))) {
  stop("Non-finite objective or time in ", raw_path, call. = FALSE)
}
observed_tolerances <- sort(unique(df_raw$tolerance), na.last = TRUE)
check_tolerances(observed_tolerances, sort(tolerance_list), raw_path)
expected_rows <- tidyr::expand_grid(grid, m = seq_len(M), tolerance = observed_tolerances)
check_rows(expected_rows, df_raw[names(expected_rows)], raw_path)

best_starts_path <- file.path(data_dir, sprintf("best_starts_M%d.rds", M))
best_starts <- readRDS(best_starts_path)
raw_minima <- df_raw %>%
  group_by(p, lambda, alpha, K_structure, m) %>%
  summarise(raw_min = min(f_end), .groups = "drop")
instance_cols <- c("p", "lambda", "alpha", "K_structure", "m")
check_rows(raw_minima[instance_cols], best_starts[instance_cols], best_starts_path)
best_starts <- left_join(best_starts, raw_minima, by = instance_cols)
stopifnot(isTRUE(all.equal(best_starts$f_end, best_starts$raw_min)))
group_keys <- best_starts[instance_cols]
n_cores <- min(nrow(group_keys), max(1L, parallel::detectCores(logical = FALSE) - 1L, na.rm = TRUE))

start_time <- Sys.time()
plan(multisession, workers = n_cores)

best_values <- future_sapply(seq_len(nrow(group_keys)), compute_best_value_for_i)

stopifnot(all(is.finite(best_values)))

group_keys <- group_keys %>%
  mutate(best_value = pmin(as.numeric(best_values), best_starts$raw_min))

out_path <- file.path(data_dir, sprintf("group_keys_with_best_value_M%d.csv", M))
write_csv(group_keys, out_path)
message("Saved: ", out_path)

end_time <- Sys.time()
message("Done.")
print(end_time - start_time)
