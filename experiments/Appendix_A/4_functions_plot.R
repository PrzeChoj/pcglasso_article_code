source("./experiments/Appendix_A/utils.R")
source("./experiments/Appendix_A/0_parameters.R")

brighten <- function(cols, amount = 0.45) {
  rgb <- grDevices::col2rgb(cols)
  rgb2 <- rgb + (255 - rgb) * amount
  grDevices::rgb(rgb2[1, ], rgb2[2, ], rgb2[3, ], maxColorValue = 255)
}

make_matrix_legend <- function() {
  solvers <- c("pcglasso", "pcglassoFast_Dual", "pcglassoFast_Primal")

  base_cols <- setNames(scales::hue_pal()(length(solvers)), solvers)
  bright_cols <- setNames(brighten(base_cols, amount = 0.45), solvers)

  legend_df <- tibble::tibble(
    solver = factor(solvers, levels = solvers),
    C = unname(base_cols[solvers]),
    I = unname(bright_cols[solvers])
  ) %>%
    tidyr::pivot_longer(c(C, I), names_to = "start", values_to = "col") %>%
    mutate(start = factor(start, levels = c("C", "I")))

  ggplot(legend_df, aes(x = solver, y = start)) +
    geom_tile(aes(fill = col),
      width = 0.85, height = 0.85,
      color = "grey40", linewidth = 0.3
    ) +
    scale_fill_identity() +
    scale_y_discrete(limits = c("I", "C"), expand = expansion(mult = c(0, 0))) +
    scale_x_discrete(expand = expansion(mult = c(0.05, 0.05))) +
    coord_fixed(ratio = 1, clip = "off") +
    annotate("text",
      x = 2, y = 2.65, label = "starting point / algorithm",
      size = 4, hjust = 0.5
    ) +
    expand_limits(y = 2.8) +
    annotate("text", x = 1, y = 0.05, label = "pcglasso", angle = 90, size = 4) +
    annotate("text", x = 2, y = -0.5, label = "pcglassoFast_Dual", angle = 90, size = 4) +
    annotate("text", x = 3, y = -0.6, label = "pcglassoFast_Primal", angle = 90, size = 4) +
    expand_limits(y = 0.35) +
    theme_void(base_size = 11) +
    theme(
      axis.text.x = element_blank(),
      plot.margin = margin(0, 0, 0, 0),
      axis.text.y = element_text(margin = margin(r = 2), size = 12)
    )
}

add_lam_alp_label <- function(df_sub) {
  df_sub %>%
    mutate(
      lam_alp = factor(
        sprintf("lambda = %.2g, alpha = %.2g", lambda, alpha),
        levels = (df_sub %>% distinct(lambda, alpha) %>%
          arrange(lambda, alpha) %>%
          transmute(lab = sprintf("lambda = %.2g, alpha = %.2g", lambda, alpha)) %>%
          pull(lab))
      )
    )
}

summarize_type_1 <- function(df_raw, group_keys) {
  runs <- left_join(df_raw, group_keys, by = c("p", "lambda", "alpha", "K_structure", "m"),
                    relationship = "many-to-one")
  stopifnot(all(is.finite(runs$best_value)))

  runs %>%
    group_by(p, lambda, alpha, K_structure, solver, starting_point, tolerance) %>%
    summarise(time_median = median(time), gap_median = median(f_end - best_value),
              .groups = "drop")
}

prepare_data_for_plot_type_1 <- function(info) {
  df <- df_all %>%
    filter(
      p == info$p,
      lambda == info$lambda,
      alpha == info$alpha,
      K_structure == info$K_structure
    ) %>%
    mutate(value_shifted = pmax(gap_median, 1e-10))

  graph_label <- if (info$K_structure %in% c("hub_1", "hub_09")) "Graph hub" else sprintf("Graph %s", info$K_structure)
  part_cor_label <- if (info$K_structure %in% c("hub_1", "hub_09")) fmt_part_cor(info$K_structure) else NULL

  subtitle_txt <- paste(
    c(
      sprintf("p = %d", info$p),
      graph_label,
      part_cor_label,
      sprintf("lambda = %.1f", info$lambda),
      sprintf("alpha = %.1f", info$alpha)
    ),
    collapse = "   |   "
  )

  plot_file <- sprintf(
    "%s/type_1/plot_%s_p%d_lambda%s_alpha%s.png",
    plot_dir,
    info$K_structure,
    info$p,
    gsub("\\.", "_", as.character(info$lambda)),
    gsub("\\.", "_", as.character(info$alpha))
  )

  list(df = df, subtitle = subtitle_txt, file = plot_file)
}

prepare_data_for_plot_type_2 <- function(df_raw, group_keys, thr, M) {
  runs <- left_join(df_raw, group_keys, by = c("p", "lambda", "alpha", "K_structure", "m"),
                    relationship = "many-to-one") %>%
    mutate(gap = f_end - best_value, p = factor(p, levels = sort(unique(p))),
           solver = factor(solver), starting_point = factor(starting_point, levels = c("C", "I")))
  stopifnot(all(is.finite(runs$gap)), all(runs$gap >= 0))

  instance_times <- runs %>%
    group_by(p, lambda, alpha, K_structure, solver, starting_point, m) %>%
    summarise(
      tol_found = if (any(gap < thr)) max(tolerance[gap < thr]) else NA_real_,
      time = time[match(tol_found, tolerance)],
      .groups = "drop"
    )

  df_median_time <- instance_times %>%
    group_by(p, lambda, alpha, K_structure, solver, starting_point) %>%
    summarise(
      n_success = sum(!is.na(time)),
      n_instances = n(),
      median_time = median(time, na.rm = TRUE),
      .groups = "drop"
    )
  stopifnot(all(df_median_time$n_instances == M))

  list(instance_times = instance_times, df_median_time = df_median_time)
}

compute_best_value_for_i <- function(i) {
  info <- best_starts[i, ]
  S <- instances[[info$K_structure]][[as.character(info$p)]][[info$m]]
  refined_value <- value_after_optimization(
    S, "pcglassoFast_Dual", info$starting_point, strict_tolerance, info$lambda, info$alpha,
    starting_matrix = info$Theta[[1L]]
  )
  min(info$f_end, refined_value)
}

fmt_part_cor <- function(K_structure) {
  switch(as.character(K_structure),
    "hub_1" = "part_cor = 1 / sqrt(p)",
    "hub_09" = "part_cor = 0.9 / sqrt(p)",
    stop("Unknown K_structure: ", K_structure)
  )
}

K_val_to_title <- function(K_val) {
  switch(K_val,
    "hub_1" = "graph hub, partial correlation = 1 / sqrt(p)",
    "hub_09" = "graph hub, partial correlation = 0.9 / sqrt(p)",
    "AR2" = "graph AR2",
    "random" = "graph random",
    stop("Unknown K_structure: ", K_structure)
  )
}

make_median_time_vs_p_plot <- function(df_sub, K_val) {
  M <- unique(df_sub$n_instances)
  df_sub <- add_lam_alp_label(df_sub)

  ggplot(
    df_sub,
    aes(
      x = p,
      y = median_time,
      color = solver,
      linetype = starting_point,
      group = interaction(solver, starting_point)
    )
  ) +
    geom_line(linewidth = 0.9, na.rm = TRUE) +
    geom_point(size = 2.3, na.rm = TRUE) +
    ggrepel::geom_text_repel(
      data = filter(df_sub, n_success > 0, n_success < n_instances),
      aes(label = paste0(n_success, "/", n_instances)), hjust = 0, vjust = -0.7,
      nudge_x = 0.11, direction = "y", box.padding = 0.1, seed = 1,
      max.overlaps = Inf, segment.color = NA, bg.colour = "white",
      size = 3, show.legend = FALSE
    ) +
    facet_wrap(~lam_alp, ncol = 2, scales = "free_y") +
    labs(
      title = "Time vs p",
      subtitle = K_val_to_title(K_val),
      x = "p",
      y = "Median time [s]",
      caption = sprintf("Unlabelled points indicate %d/%d successes. Gaps indicate 0/%d.",
                        M, M, M),
      color = "solver",
      linetype = "start"
    ) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "right",
      strip.background = element_rect(fill = "grey92"),
      panel.grid.minor = element_blank()
    )
}

make_violin_time_vs_p_plot <- function(df_sub, K_val) {
  slot_width <- 0.85 / length(sol_order)
  df_sub <- add_lam_alp_label(df_sub) %>%
    mutate(
      sol_start = factor(interaction(solver, starting_point, sep = " / "), levels = sol_order),
      x = as.integer(p) + slot_width * (as.integer(sol_start) - (length(sol_order) + 1) / 2)
    ) %>%
    mutate(n_success = sum(!is.na(time)), .by = c(p, lam_alp, sol_start))

  sol_levels <- levels(df_sub$solver)
  base_cols <- setNames(hue_pal()(length(sol_levels)), sol_levels)
  bright_cols <- setNames(brighten(base_cols, amount = 0.45), sol_levels)

  col_map <- c(
    setNames(base_cols, paste0(sol_levels, " / C")),
    setNames(bright_cols, paste0(sol_levels, " / I"))
  )

  plt_main <- ggplot(df_sub, aes(x = x, y = time, fill = sol_start, col = sol_start,
                                 group = interaction(p, sol_start))) +
    geom_violin(
      data = filter(df_sub, n_success >= 2, !is.na(time)),
      width = slot_width, position = "identity", scale = "width", linewidth = 0.25,
      orientation = "x"
    ) +
    geom_point(data = filter(df_sub, n_success == 1, !is.na(time))) +
    scale_x_continuous(breaks = seq_len(nlevels(df_sub$p)), labels = levels(df_sub$p),
                       limits = c(0.5, nlevels(df_sub$p) + 0.5)) +
    facet_wrap(~lam_alp, ncol = 2) +
    scale_y_log10(labels = label_number()) +
    scale_fill_manual(values = col_map, limits = names(col_map)) +
    scale_color_manual(values = col_map, limits = names(col_map)) +
    labs(
      title = "Time vs p",
      subtitle = K_val_to_title(K_val),
      x = "p",
      y = "Time [s]",
      fill = "solver / start"
    ) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey92")
    )

  my_legend <- make_matrix_legend()

  plt_main + my_legend + plot_layout(widths = c(4.7, 1))
}
