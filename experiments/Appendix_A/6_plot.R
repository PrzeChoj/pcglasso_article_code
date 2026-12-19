# 15 seconds

start_time <- Sys.time()

library(ggplot2)
library(scales)
library(dplyr)
library(readr)

source("./experiments/Appendix_A/4_functions_plot.R")

data_dir <- "./experiments/Appendix_A/res_data"
plot_dir <- "./experiments/Appendix_A/plots"
dir.create(file.path(plot_dir, "type_1"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(plot_dir, "type_2"), showWarnings = FALSE, recursive = TRUE)

# Both plot types use the same first hitting times and medians.
hitting_times <- compute_hitting_times(load_experiment_data(data_dir))
df_all <- summarize_hitting_times(hitting_times)
type_2 <- prepare_data_for_plot_type_2(hitting_times, df_all)

write_csv(df_all, file.path(data_dir, sprintf("summary_M%d.csv", M)))
write_csv(type_2$df_median_time, file.path(data_dir, sprintf("time_to_target_M%d.csv", M)))

# Type 1: one panel per graph, dimension and penalty pair.
panel_keys <- distinct(df_all, p, lambda, alpha, K_structure)
for (i in seq_len(nrow(panel_keys))) {
  panel <- prepare_data_for_plot_type_1(panel_keys[i, ], df_all, plot_dir)
  plt <- make_time_to_gap_plot(panel$df, panel$subtitle)
  ggsave(panel$file, plt, device = ragg::agg_png, width = 9, height = 6, dpi = 150)
  message("Saved: ", panel$file)
}

# Type 2: median times and supplementary violin plots at the same target.
for (graph in graph_structure_vec) {
  medians <- filter(type_2$df_median_time, K_structure == graph)
  times <- filter(type_2$instance_times, K_structure == graph)

  median_file <- file.path(plot_dir, "type_2", sprintf("median_time_vs_p_%s.png", graph))
  violin_file <- file.path(plot_dir, "type_2", sprintf("violin_time_vs_p_%s.png", graph))

  ggsave(median_file, make_median_time_vs_p_plot(medians, graph),
         device = ragg::agg_png, width = 12, height = 7, dpi = 150)
  ggsave(violin_file, make_violin_time_vs_p_plot(times, graph),
         device = ragg::agg_png, width = 12, height = 7, dpi = 150)
  message("Saved: ", median_file, " and ", violin_file)
}

print(Sys.time() - start_time)
