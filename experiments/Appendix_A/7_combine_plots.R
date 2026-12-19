# Appendix A: combined timing figures for the article.
library(ggplot2)
library(scales)
library(dplyr)
library(patchwork)

source("./experiments/Appendix_A/5_functions_plot.R")

data_dir <- "./experiments/Appendix_A/res_data"
out_dir <- "./outputs"

# Use the same first hitting times and medians as in 6_plot.R.
hitting_times <- compute_hitting_times(load_experiment_data(data_dir))
df_all <- summarize_hitting_times(hitting_times)
medians <- prepare_data_for_plot_type_2(hitting_times, df_all)$df_median_time

# Type 1: time to reach each objective gap for one choice of p, lambda and alpha.
p_fig <- 250
lambda_fig <- 0.1
alpha_fig <- 0
subtitle <- sprintf("p = %d    |    λ = %g    |    α = %g", p_fig, lambda_fig, alpha_fig)

graph_titles <- vapply(graph_structure_vec, K_val_to_title, character(1))
curves <- df_all |>
  filter(p == p_fig, lambda == lambda_fig, alpha == alpha_fig, is.finite(median_time)) |>
  mutate(graph = factor(K_structure, levels = graph_structure_vec, labels = graph_titles))
if (nrow(curves) == 0) stop("No finite median times for ", subtitle)

figure <- make_time_to_gap_plot(curves, subtitle)
# Facet only the main plot. The second element is the shared matrix legend.
figure[[1]] <- figure[[1]] +
  facet_wrap(~graph, ncol = 2, scales = "free_x") +
  theme(
    strip.text = element_text(size = 11.5, colour = "#222934", margin = margin(6, 0, 6, 0)),
    panel.spacing = grid::unit(12, "pt"),
    plot.margin = margin(10, 5, 3, 3)
  )

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stem <- sprintf("Appendix_A_p%d_lambda%g_alpha%g", p_fig, lambda_fig, alpha_fig)
filename <- file.path(out_dir, paste0(chartr(".", "_", stem), ".png"))
ggsave(filename, figure, device = ragg::agg_png, width = 10, height = 8, dpi = 300)
message("Saved: ", filename)

# Type 2: four graphs, each with a panel for every (lambda, alpha) pair.
panels <- lapply(graph_structure_vec, function(graph) {
  graph_data <- filter(medians, K_structure == graph)
  make_median_time_vs_p_plot(graph_data, graph, combined = TRUE) +
    theme(
      plot.title = element_text(size = 12.5, face = "bold", hjust = 0.5, colour = "#222934"),
      plot.margin = margin(7, 6, 5, 5),
      panel.spacing = grid::unit(7, "pt")
    )
})

combined <- wrap_plots(panels, ncol = 2, axis_titles = "collect") +
  plot_annotation(
    title = median_time_title(),
    theme = theme(
      plot.title = element_text(size = 17, margin = margin(15, 0, 16, 5)),
      plot.margin = margin(0, 0, 0, 0)
    )
  )
figure_2 <- wrap_elements(full = combined) + matrix_legend(2.6)

median_file <- file.path(out_dir, "Appendix_A_median_time_vs_p.png")
ggsave(median_file, figure_2, device = ragg::agg_png, width = 11.5, height = 12.3, dpi = 300)
message("Saved: ", median_file)
