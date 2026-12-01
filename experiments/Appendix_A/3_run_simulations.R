library(parallel)
library(pbmcapply)
library(dplyr)
library(readr)

source("./experiments/Appendix_A/0_parameters.R")
source("./experiments/Appendix_A/2_functions_simulations.R")

series_dir <- "./experiments/Appendix_A/res_data/jcgs"
data_dir <- tempfile(paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-"), tmpdir = series_dir)
if (!dir.create(data_dir, recursive = TRUE)) stop("Cannot create results directory: ", data_dir)
message("Saving this run in ", data_dir)

n_cores <- max(1L, detectCores(logical = FALSE) - 1L, na.rm = TRUE)

seed <- 1234L
set.seed(seed)
Sys.setenv(OMP_NUM_THREADS = 1)


param_grid <- expand.grid(
  p = p_vec,
  lambda = lambda_vec,
  alpha = alpha_vec,
  K_structure = graph_structure_vec,
  solver = solver_vec,
  starting_point = starting_point_vec,
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

param_grid_M <- param_grid[rep(seq_len(nrow(param_grid)), each = M), , drop = FALSE]
param_grid_M$m <- rep(seq_len(M), times = nrow(param_grid))
rownames(param_grid_M) <- NULL

param_grid_M <- param_grid_M %>%
  arrange(desc(p))

# Local installs may lack RemoteSha. Record checkout revisions separately from installed package metadata.
checkout_sha <- function(path) {
  if (!file.exists(file.path(path, ".git")) || !nzchar(Sys.which("git"))) return(NA_character_)
  sha <- suppressWarnings(system2("git", c("-C", shQuote(path), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE))
  if (length(sha) == 1L && is.null(attr(sha, "status"))) sha else NA_character_
}
checkouts <- c(article = ".", pcglassoFast = "../pcglassoFast", PCGLASSO = "../PCGLASSO")
packages <- c("pcglassoFast", "PCGLASSO")
saveRDS(list(
  grid = param_grid, M = M, tolerances = tolerance_list, carter_multiplier = pcglasso_tolerance_multiplier,
  seed = seed, n_cores = n_cores, omp_threads = Sys.getenv("OMP_NUM_THREADS"),
  checkout_sha = vapply(checkouts, checkout_sha, character(1)),
  package_paths = vapply(packages, find.package, character(1)),
  solver_calls = body(fit_from_start),
  solver_defaults = list(pcglassoFast = formals(pcglassoFast::pcglassoFast), PCGLASSO = formals(PCGLASSO::pcglasso)),
  session = sessionInfo()
), file.path(data_dir, sprintf("metadata_M%d.rds", M)))

start_time <- Sys.time()
raw_list <- pbmclapply(
  seq_len(nrow(param_grid_M)),
  function(i) run_one(param_grid_M[i, ], tolerance_list),
  mc.cores = n_cores, mc.set.seed = TRUE
)
raw <- bind_rows(raw_list)
end_time <- Sys.time()

print(end_time - start_time)
write_csv(raw, file.path(data_dir, sprintf("raw_M%d.csv", M)))

stopifnot(nrow(raw) == nrow(param_grid_M) * length(tolerance_list),
          !anyDuplicated(raw[c(names(param_grid_M), "tolerance")]))
if (any(raw$status == "fail")) stop("A fit failed. See the error column in the raw CSV.")
if (any(raw$status != "ok")) stop("Raw results saved. The current summary requires every threshold to be reached.")
stopifnot(all(is.finite(raw$time)), all(is.finite(raw$f_end)))

# summary
summary_data <- raw %>%
  group_by(p, lambda, alpha, K_structure, solver, starting_point, tolerance) %>%
  summarize(
    time_median = median(time),
    f_end_best = min(f_end),
    f_end_worst = max(f_end),
    f_end = mean(f_end),
    .groups = "drop"
  )

if (all(abs(summary_data$f_end_worst - summary_data$f_end_best) < 1e-10)) {
  message("All simuations arrived at the same point")
} else {
  message("There were simuations that arrived at different points!")
}

summary_data <- dplyr::select(summary_data, !starts_with("f_end_"))

write_csv(summary_data, file.path(data_dir, sprintf("summary_M%d.csv", M)))
