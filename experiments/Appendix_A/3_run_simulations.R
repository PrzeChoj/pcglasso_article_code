# 1 hour 15 minutes on 140 cores of Intel Xeon Platinum 8570

library(parallel)
library(pbmcapply)
library(dplyr)
library(readr)

source("./experiments/Appendix_A/2_functions_simulations.R")

data_dir <- "experiments/Appendix_A/res_data"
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
  arrange(desc(p)) %>%
  dplyr::select(K_structure, p, m, lambda, alpha, solver, starting_point)

packages <- c("pcglassoFast", "PCGLASSO")
metadata <- list(
  grid = param_grid, M = M, tolerance_fast = tolerance_fast, threshold_carter = threshold_carter,
  strict_tolerance = strict_tolerance, max_cycles = max_cycles,
  instances_md5 = unname(tools::md5sum(instances_file)),
  seed = seed, n_cores = n_cores, omp_threads = Sys.getenv("OMP_NUM_THREADS"),
  package_paths = vapply(packages, find.package, character(1)),
  solver_calls = body(fit_from_start),
  solver_defaults = list(pcglassoFast = formals(pcglassoFast::pcglassoFast), PCGLASSO = formals(PCGLASSO::pcglasso)),
  session = sessionInfo()
)

start_time <- Sys.time()
runs <- pbmclapply(
  seq_len(nrow(param_grid_M)),
  function(i) run_one(param_grid_M[i, ]),
  mc.cores = n_cores, mc.set.seed = TRUE
)
raw <- bind_rows(lapply(runs, "[[", "raw"))
metadata$runs <- bind_rows(lapply(runs, "[[", "diagnostics"))
end_time <- Sys.time()

print(end_time - start_time)
write_csv(raw, file.path(data_dir, sprintf("raw_M%d.csv", M)))
saveRDS(metadata, file.path(data_dir, sprintf("metadata_M%d.rds", M)))

stopifnot(!anyDuplicated(param_grid_M), identical(metadata$runs[names(param_grid_M)], param_grid_M))

# Keep every returned precision matrix, including fits that reached the cycle limit.
has_matrix <- metadata$runs$status != "fail"
final_matrices <- metadata$runs[has_matrix, c(names(param_grid_M), "f_end")]
final_matrices$Theta <- lapply(runs[has_matrix], "[[", "Theta")
saveRDS(final_matrices, file.path(data_dir, sprintf("final_matrices_M%d.rds", M)))

problems <- character()
if (any(!has_matrix)) {
  problems <- paste0("A fit failed. See runs$error in metadata_M", M, ".rds.")
}
at_limit <- param_grid_M[metadata$runs$status == "max_cycles", , drop = FALSE]
if (nrow(at_limit) > 0L) {
  message("The following fits reached the cycle limit.")
  print(at_limit, row.names = FALSE, max = prod(dim(at_limit)))
  problems <- c(problems, paste0(
    "The limit max_cycles = ", max_cycles, " was reached in ", nrow(at_limit), " of ",
    nrow(param_grid_M), " fits. ",
    "Increase max_cycles in 0_parameters.R and rerun the experiment."
  ))
}
if (length(problems)) stop(paste(problems, collapse = "\n"), call. = FALSE)
