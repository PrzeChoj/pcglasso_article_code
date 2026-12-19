# Appendix A: stationarity of the final matrices from scripts 3 and 4.
library(dplyr)
library(readr)
library(ggplot2)

source("./experiments/Appendix_A/5_functions_plot.R")
data_dir <- "experiments/Appendix_A/res_data"
plot_dir <- "experiments/Appendix_A/plots"

# S is the sample correlation matrix and Theta = diag(d) R diag(d).
kkt_components <- function(Theta, S, lambda, alpha) {
  stopifnot(isSymmetric(Theta, tol = 1e-10), all(diag(Theta) > 0),
            is.matrix(S), identical(dim(Theta), dim(S)))
  d <- sqrt(diag(Theta))
  R <- cov2cor(Theta)

  # D: half the gradient of the minimized objective with respect to d.
  r_D <- max(abs((S * R) %*% d - (1 - alpha) / d))

  # R: recompute the inverse independently of the solver. Diagonal entries are fixed.
  B <- chol2inv(chol(R)) - S * tcrossprod(d)
  upper <- upper.tri(R)
  r <- R[upper]
  b <- B[upper]
  active <- r != 0

  # At zero the subgradient ranges over [-lambda, lambda].
  # Include 0 in each maximum in case one set of edges is empty.
  r_active <- max(0, abs(b[active] - lambda * sign(r[active])))
  r_zero <- max(0, abs(b[!active]) - lambda)
  c(kkt_D = r_D, kkt_R_nonzero = r_active, kkt_R_zero = r_zero, n_edges = sum(active))
}

load(file.path(data_dir, "instances.RData"))
final <- readRDS(file.path(data_dir, sprintf("final_matrices_M%d.rds", M)))
ref <- readRDS(file.path(data_dir, sprintf("reference_fits_M%d.rds", M)))
best <- read_csv(file.path(data_dir, sprintf("group_keys_with_best_value_M%d.csv", M)),
                 show_col_types = FALSE)

# Each instance and penalty pair has one reference and six timed fits.
instances_grid <- tidyr::expand_grid(
  K_structure = graph_structure_vec, p = p_vec, m = seq_len(M),
  lambda = lambda_vec, alpha = alpha_vec
)
runs <- tidyr::expand_grid(instances_grid, solver = solver_vec, starting_point = starting_point_vec)
check_keys <- function(expected, observed) {
  stopifnot(nrow(expected) == nrow(observed),
            nrow(anti_join(expected, observed, by = names(expected))) == 0)
}
check_keys(instances_grid, best)
check_keys(instances_grid, ref)
check_keys(runs, final)
stopifnot(all(ref$status == "ok"), all(ref$strict_tolerance == strict_tolerance))

# Use the full precision of the RDS after checking it against the exported CSV.
keys <- names(instances_grid)
values <- ref |> dplyr::select(all_of(keys), best_value)
check <- left_join(values, best, by = keys, suffix = c("", "_csv"))
stopifnot(all(abs(check$best_value - check$best_value_csv) <=
                8 * .Machine$double.eps * pmax(1, abs(check$best_value))))

# Reference fits start at a saved matrix, not directly at C or I.
reference <- ref |>
  dplyr::select(all_of(keys), source_solver, source_start, f_end = reference_end, Theta) |>
  mutate(solver = "pcglassoFast_Dual", fit_type = "reference")
fits <- bind_rows(mutate(final, fit_type = "timed"), reference) |>
  left_join(values, by = keys) |>
  mutate(gap = f_end - best_value)
stopifnot(all(is.finite(fits$gap)), all(fits$gap >= 0))

components <- vector("list", nrow(fits))
for (i in seq_len(nrow(fits))) {
  S <- instances[[fits$K_structure[i]]][[as.character(fits$p[i])]][[fits$m[i]]]
  components[[i]] <- kkt_components(fits$Theta[[i]], S, fits$lambda[i], fits$alpha[i])
}

diagnostics <- bind_cols(dplyr::select(fits, -Theta), bind_rows(components)) |>
  mutate(kkt = pmax(kkt_D, kkt_R_nonzero, kkt_R_zero))
stopifnot(all(is.finite(diagnostics$kkt)))

# Only the timed fits enter the three panels. A point describes the final
# matrix, even if a smaller gap was reached earlier in its history.
make_kkt_plot <- function(diagnostics, target = target_gap) {
  timed <- diagnostics |>
    filter(fit_type == "timed") |>
    mutate(
      algorithm = factor(solver, levels = names(solver_labels), labels = solver_labels),
      group = if_else(gap < target, "below", starting_point),
      # Pool very small values, including zero, only for the log-scale display.
      x = pmax(kkt, 1e-7),
      y = pmax(gap, 1e-12)
    ) |>
    arrange(gap)

  counts <- timed |>
    summarise(below = sum(gap < target), total = n(), .by = algorithm)
  headers <- sprintf("%s    ·    %d/%d below target", counts$algorithm, counts$below, counts$total)
  names(headers) <- as.character(counts$algorithm)

  labels <- c(below = "Below target", I = "At or above target, start I", C = "At or above target, start C")
  for (key in names(labels)) {
    labels[key] <- sprintf("%s (%d)", labels[key], sum(timed$group == key))
  }
  ggplot(timed, aes(x, y)) +
    geom_hline(yintercept = target, linetype = "dashed", colour = target_color, linewidth = 0.6) +
    geom_point(aes(colour = solver, shape = group, alpha = group, size = group),
               fill = "white", stroke = 0.8, show.legend = TRUE) +
    scale_colour_manual(values = solver_colors, guide = "none") +
    scale_shape_manual(NULL, values = c(below = 16, start_shapes), limits = names(labels), labels = labels) +
    scale_alpha_manual(values = c(below = 0.31, C = 0.92, I = 1), guide = "none") +
    scale_size_manual(values = c(below = 0.85, C = 2.45, I = 2.5), guide = "none") +
    # The same symbols apply to all three solvers.
    guides(shape = guide_legend(override.aes = list(
      colour = c("#85919D", "#263543", "#263543"), size = c(1.35, 2.6, 2.6), stroke = 0.9
    ))) +
    scale_x_log10(breaks = 10^seq(-7, 0),
                  labels = expression("≤" * 10^-7, 10^-6, 10^-5, 10^-4, 10^-3, 10^-2, 10^-1, 1)) +
    scale_y_log10(breaks = 10^seq(-12, 2, by = 2),
                  labels = expression("≤" * 10^-12, 10^-10, 10^-8, 10^-6, 10^-4, 10^-2, 1, 10^2)) +
    facet_wrap(~algorithm, nrow = 1, labeller = as_labeller(headers)) +
    labs(
      title = "KKT residual and final objective gap",
      subtitle = bquote("Target objective gap" == 10^.(log10(target))),
      x = "KKT residual", y = expression("Final objective gap" ~~ (f[end] - f[best]))
    ) +
    theme_bw(base_size = 13) +
    theme(
      legend.position = "top", legend.justification = "right",
      legend.margin = margin(0, 0, 0, 0),
      # Align the legend with the subtitle at the exported width.
      plot.subtitle = element_text(margin = margin(b = -19)),
      strip.text = element_text(size = 11.5),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#E1E7EC", linewidth = 0.35),
      panel.border = element_rect(colour = "#A6B4BF", fill = NA),
      strip.background = element_rect(fill = "#EFF3F6", colour = NA),
      plot.title = element_text(face = "bold")
    )
}

write_csv(diagnostics, file.path(data_dir, sprintf("kkt_diagnostics_M%d.csv", M)))
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(plot_dir, "kkt_diagnostics.png"), make_kkt_plot(diagnostics),
       device = ragg::agg_png, width = 13, height = 5.7, dpi = 300)
