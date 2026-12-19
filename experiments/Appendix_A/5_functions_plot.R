source("./experiments/Appendix_A/0_parameters.R")

# Shared plot settings
solver_colors <- c(pcglassoFast_Primal = "#355DB9", pcglassoFast_Dual = "#008074", pcglasso = "#BD4D18")
solver_labels <- c(pcglassoFast_Primal = "Primal", pcglassoFast_Dual = "Dual", pcglasso = "Carter")
start_shapes <- c(C = 16, I = 21)
target_color <- "#855400"

plot_theme <- function() {
  theme_bw(base_size = 13) +
    theme(
      legend.position = "none",
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "#EFF3F6", colour = NA),
      plot.title = element_text(face = "bold", margin = margin(b = 7)),
      plot.subtitle = element_text(size = 11.6, margin = margin(b = 18)),
      plot.margin = margin(10, 1, 1, 1)
    )
}

time_labels <- function(x) {
  format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
}

comparison_scales <- function() {
  list(
    scale_color_manual("Algorithm", values = solver_colors, breaks = names(solver_colors), labels = solver_labels),
    scale_linetype_manual("Start", values = c(C = "solid", I = "dashed")),
    scale_shape_manual("Start", values = start_shapes)
  )
}

comparison_points <- function(data, size) {
  # Draw hollow I points first so filled C points stay on top.
  data <- arrange(data, starting_point == "C")
  geom_point(data = data, aes(shape = starting_point), size = size,
             fill = "white", stroke = 0.9, na.rm = TRUE)
}

violin_colors <- function() {
  # The violins are paired by solver, with C before I in each pair.
  as.vector(rbind(solver_colors, scales::alpha(solver_colors, 0.5)))
}

matrix_legend <- function(point_size = NULL) {
  # Columns 2 to 4 are the solvers. Row 2 is C and row 1 is I.
  keys <- tidyr::expand_grid(solver = names(solver_labels), starting_point = c("C", "I"))
  keys$x <- 1 + match(keys$solver, names(solver_labels))
  keys$y <- ifelse(keys$starting_point == "C", 2, 1)

  legend <- ggplot(keys, aes(x, y)) +
    annotate("segment", x = 0.65, xend = 4.5, y = 2.5, yend = 2.5, colour = "#BBC4CD", linewidth = 0.28) +
    annotate("segment", x = 1.42, xend = 1.42, y = 0.5, yend = 3.5, colour = "#BBC4CD", linewidth = 0.28) +
    annotate("text", x = 1:4, y = 3, label = c("Start", solver_labels),
             fontface = "bold", size = 10.5, size.unit = "pt", colour = "#222934") +
    annotate("text", x = 1, y = 2:1, label = c("C", "I"),
             size = 10.8, size.unit = "pt", colour = "#222934") +
    coord_cartesian(xlim = c(0.65, 4.5), ylim = c(0.5, 3.5), expand = FALSE) +
    theme_void() +
    theme(legend.position = "none")

  if (is.null(point_size)) {
    legend <- legend + geom_tile(width = 0.7, height = 0.56, fill = violin_colors())
  } else {
    legend <- legend +
      aes(color = solver, linetype = starting_point) +
      geom_segment(aes(x = x - 0.36, xend = x + 0.36, yend = y), linewidth = 0.9) +
      comparison_points(keys, point_size) +
      comparison_scales()
  }

  # Keep the legend the same physical size on both plot widths.
  edge <- grid::unit(1, "npc")
  patchwork::inset_element(legend, align_to = "full", right = 1, top = 1,
                           left = edge - grid::unit(206, "pt"), bottom = edge - grid::unit(53, "pt"))
}

add_lam_alp_label <- function(df_sub) {
  df_sub |>
    arrange(lambda, alpha) |>
    mutate(lam_alp = sprintf("λ = %.2g     α = %.2g", lambda, alpha),
           lam_alp = factor(lam_alp, levels = unique(lam_alp)))
}

load_experiment_data <- function(data_dir = "./experiments/Appendix_A/res_data") {
  meta_file <- file.path(data_dir, sprintf("metadata_M%d.rds", M))
  raw_file <- file.path(data_dir, sprintf("raw_M%d.csv.gz", M))
  best_file <- file.path(data_dir, sprintf("group_keys_with_best_value_M%d.csv", M))

  meta <- readRDS(meta_file)
  settings <- list(M = M, tolerance_fast = tolerance_fast, threshold_carter = threshold_carter,
                   strict_tolerance = strict_tolerance, max_cycles = max_cycles)
  for (key in names(settings)) {
    if (!isTRUE(meta[[key]] == settings[[key]])) {
      stop("Expected ", key, " = ", settings[[key]], " but found ",
           deparse(meta[[key]]), " in ", meta_file, call. = FALSE)
    }
  }

  grid <- tidyr::expand_grid(K_structure = graph_structure_vec, p = p_vec,
                             lambda = lambda_vec, alpha = alpha_vec,
                             solver = solver_vec, starting_point = starting_point_vec)
  expected_runs <- tidyr::expand_grid(grid, m = seq_len(M))
  run_cols <- names(expected_runs)
  instance_cols <- setdiff(run_cols, c("solver", "starting_point"))

  check_keys <- function(expected, observed, file) {
    if (nrow(observed) != nrow(expected)) {
      stop("Expected ", nrow(expected), " rows but found ", nrow(observed), " in ", file, call. = FALSE)
    }
    missing <- dplyr::anti_join(expected, observed, by = names(expected))
    if (nrow(missing)) {
      stop("Missing key in ", file, ": ",
           paste(names(expected), unlist(missing[1, ]), sep = "=", collapse = ", "), call. = FALSE)
    }
  }
  check_keys(grid, meta$grid, meta_file)
  check_keys(expected_runs, meta$runs, meta_file)
  if (!all(c("status", "n_iters", "f_end") %in% names(meta$runs)) ||
      !isTRUE(all(meta$runs$status == "ok" & meta$runs$n_iters < max_cycles))) {
    stop("Missing diagnostics, failed fits or cycle limits in ", meta_file, call. = FALSE)
  }

  best <- readr::read_csv(best_file, show_col_types = FALSE)
  check_keys(unique(expected_runs[instance_cols]), best, best_file)
  raw <- readr::read_csv(raw_file, show_col_types = FALSE)
  histories <- raw |>
    dplyr::left_join(best, by = instance_cols, relationship = "many-to-one") |>
    dplyr::mutate(gap = objective - best_value)

  # A history can end after D or R. The clock can give tied readings, even at zero.
  checks <- histories |>
    dplyr::summarise(
      valid = all(cycle == seq_len(dplyr::n()) %/% 2L) &&
        identical(step, c("start", rep(c("D", "R"), length.out = dplyr::n() - 1L))) &&
        all(is.finite(elapsed)) && elapsed[1] >= 0 && !is.unsorted(elapsed) &&
        all(is.finite(gap) & gap >= 0),
      last_cycle = dplyr::last(cycle), last_objective = dplyr::last(objective),
      .by = dplyr::all_of(run_cols)
    ) |>
    dplyr::left_join(meta$runs, by = run_cols, relationship = "one-to-one") |>
    dplyr::mutate(
      # Allow for rounding when the objective is saved as CSV.
      valid = valid & last_cycle == n_iters & is.finite(f_end) &
        abs(last_objective - f_end) <= 8 * .Machine$double.eps * pmax(1, abs(f_end))
    )
  check_keys(expected_runs, checks, raw_file)
  if (!isTRUE(all(checks$valid))) {
    stop("Inconsistent histories, reference values or run diagnostics in ", data_dir, call. = FALSE)
  }
  histories
}

compute_hitting_times <- function(histories, targets = target_grid) {
  stopifnot(length(targets) > 0L, all(is.finite(targets)), all(targets > 0), !anyDuplicated(targets))

  # Count the initial records with running minimum >= epsilon. The next
  # record is the first strict hit, or one past the end for a missed target.
  histories |>
    dplyr::reframe(
      epsilon = targets,
      hit = findInterval(-epsilon, -cummin(gap)) + 1L,
      # Some times were saved as 0 ms, approximate those up to 1 ms.
      time = pmax(c(elapsed, Inf)[hit], 0.001),
      cycle = cycle[hit], step = step[hit],
      .by = c(K_structure, p, m, lambda, alpha, solver, starting_point)
    ) |>
    dplyr::select(-hit)
}

summarize_hitting_times <- function(hitting_times, expected_M = M) {
  # Keep missed targets in the median so all methods use the same instances.
  result <- hitting_times |>
    dplyr::summarise(
      median_time = median(time),
      n_success = sum(is.finite(time)),
      n_instances = dplyr::n(),
      .by = c(K_structure, p, lambda, alpha, solver, starting_point, epsilon)
    )
  stopifnot(all(result$n_instances == expected_M), !anyNA(result$median_time))
  result
}

prepare_data_for_plot_type_1 <- function(info, df_all, plot_dir) {
  df <- df_all |>
    dplyr::filter(
      p == info$p,
      lambda == info$lambda,
      alpha == info$alpha,
      K_structure == info$K_structure,
      is.finite(median_time)
    )

  subtitle_txt <- sprintf("%s  |  p = %d  |  λ = %g  |  α = %g",
                          K_val_to_title(info$K_structure), info$p, info$lambda, info$alpha)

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

prepare_data_for_plot_type_2 <- function(hitting_times, df_all, target = target_gap) {
  if (!target %in% df_all$epsilon) stop("Target gap missing from the analysis grid: ", target)
  at_target <- function(data) {
    data |>
      dplyr::filter(epsilon == target) |>
      dplyr::mutate(p = factor(p, levels = sort(unique(p))), solver = factor(solver),
                    starting_point = factor(starting_point, levels = c("C", "I")))
  }
  list(instance_times = at_target(hitting_times), df_median_time = at_target(df_all))
}

K_val_to_title <- function(K_val) {
  switch(K_val,
    "hub_1" = "Hub graph, partial correlation = 1 / √p",
    "hub_09" = "Hub graph, partial correlation = 0.9 / √p",
    "AR2" = "AR2 graph",
    "random" = "Random graph",
    stop("Unknown K_structure: ", K_val)
  )
}

make_time_to_gap_plot <- function(df_sub, subtitle) {
  point_size <- 2.8
  # Each curve ends at the smallest gap with a finite median time.
  df_sub <- arrange(df_sub, desc(epsilon))

  ggplot(df_sub, aes(median_time, epsilon, color = solver, linetype = starting_point)) +
    geom_hline(yintercept = target_gap, linetype = "dashed", color = target_color) +
    geom_path(linewidth = 0.9) +
    comparison_points(filter(df_sub, epsilon == target_gap), size = point_size) +
    scale_x_log10(breaks = breaks_log(n = 7), labels = time_labels,
                  expand = expansion(mult = c(0.03, 0.12))) +
    scale_y_log10(limits = range(target_grid), breaks = breaks_log(n = 12), labels = label_log()) +
    labs(
      title = "Time to reach each objective gap", subtitle = subtitle,
      x = "Median time [s]", y = "Target objective gap"
    ) +
    comparison_scales() +
    plot_theme() +
    matrix_legend(point_size)
}

median_time_title <- function() {
  bquote(bold("Median time to reach an objective gap below" ~ 10^.(log10(target_gap))))
}

make_median_time_vs_p_plot <- function(df_sub, K_val, combined = FALSE) {
  point_size <- 2.6
  df_sub <- add_lam_alp_label(df_sub)
  partial <- filter(df_sub, is.finite(median_time), n_success < n_instances)
  missed <- df_sub |>
    filter(!is.finite(median_time)) |>
    mutate(label = sprintf("%s / %s\n%d/%d  (∞)", solver_labels[as.character(solver)],
                           starting_point, n_success, n_instances))

  if (combined) {
    # Put counts above interior points and spread neighbouring labels at the right edge.
    partial <- partial |>
      arrange(median_time) |>
      mutate(label_y = if (n() == 1) 0.5 else seq(0.85, 0.15, length.out = n()),
             .by = c(lam_alp, p)) |>
      mutate(label_x = ifelse(p == max(p_vec), -0.22, 0.5),
             label_y = ifelse(p == max(p_vec), label_y, -0.5))
    x_padding <- c(0.46, 0.93)
    y_padding <- c(0.085, 0.25)
  } else {
    partial <- mutate(partial, label_x = 0, label_y = 0.5)
    x_padding <- c(0.3, 0.65)
    y_padding <- c(0.04, 0.18)
  }

  # Keep a gap in the line at each dimension with an infinite median.
  df_sub$median_time[is.infinite(df_sub$median_time)] <- NA_real_

  plot <- ggplot(df_sub, aes(p, median_time, color = solver, linetype = starting_point,
                             group = interaction(solver, starting_point))) +
    geom_line(linewidth = 0.9, na.rm = TRUE) +
    comparison_points(df_sub, size = point_size) +
    geom_label(
      data = partial, aes(label = paste0(n_success, "/", n_instances),
                          hjust = label_x, vjust = label_y),
      nudge_x = if (combined) 0 else 0.1, linewidth = 0, label.padding = grid::unit(0.08, "lines"),
      size = 3.5, show.legend = FALSE
    ) +
    geom_text(
      data = missed, aes(y = Inf, label = label), nudge_x = if (combined) 0 else 0.33,
      vjust = 1.18, lineheight = 0.9, size = 3.5, show.legend = FALSE
    ) +
    facet_wrap(~lam_alp, ncol = 2, scales = "free_y") +
    scale_x_discrete(expand = expansion(add = x_padding)) +
    scale_y_continuous(limits = c(0, NA), labels = time_labels,
                       expand = expansion(mult = y_padding)) +
    labs(x = "Dimension p", y = "Median time [s]") +
    comparison_scales() +
    plot_theme()

  # The combined figure has a single title and legend for all four graphs.
  if (combined) return(plot + labs(title = K_val_to_title(K_val)))

  plot +
    labs(title = median_time_title(), subtitle = K_val_to_title(K_val)) +
    matrix_legend(point_size)
}

make_violin_time_vs_p_plot <- function(df_sub, K_val) {
  df_sub <- add_lam_alp_label(df_sub)
  # Reserve a fixed slot for each solver and start, even for an empty group.
  solver <- factor(df_sub$solver, levels = names(solver_labels), labels = solver_labels)
  df_sub$method <- interaction(solver, df_sub$starting_point, sep = " / ", lex.order = TRUE)
  n_methods <- nlevels(df_sub$method)
  slot_width <- 0.85 / n_methods
  offset <- as.integer(df_sub$method) - (n_methods + 1) / 2
  df_sub$x <- as.integer(df_sub$p) + slot_width * offset

  df_sub <- df_sub |>
    mutate(n_success = sum(is.finite(time)), .by = c(lam_alp, method, p))
  times <- filter(df_sub, is.finite(time))
  counts <- distinct(df_sub, lam_alp, method, x, n_success)

  ggplot(times, aes(x, time, fill = method, group = interaction(x, method))) +
    geom_violin(data = filter(times, n_success >= 2), aes(color = method),
                width = slot_width, scale = "width", position = "identity",
                orientation = "x", linewidth = 0.3) +
    geom_point(data = filter(times, n_success == 1), shape = 21, show.legend = FALSE) +
    geom_text(data = filter(counts, n_success < M), aes(y = Inf, label = paste0(n_success, "/", M)),
              angle = 90, hjust = 1.25, size = 3, show.legend = FALSE) +
    scale_x_continuous(breaks = seq_along(levels(df_sub$p)), labels = levels(df_sub$p),
                       minor_breaks = seq_len(nlevels(df_sub$p) - 1) + 0.5) +
    scale_y_log10(labels = time_labels, expand = expansion(mult = c(0.05, 0.2))) +
    scale_fill_manual(values = violin_colors(), drop = FALSE) +
    scale_color_manual(values = violin_colors(), drop = FALSE) +
    facet_wrap(~lam_alp, ncol = 2) +
    labs(
      title = bquote(bold("Time to reach an objective gap below" ~ 10^.(log10(target_gap)))),
      subtitle = K_val_to_title(K_val), x = "Dimension p", y = "Time [s]"
    ) +
    plot_theme() +
    # Separate adjacent dimensions without drawing a line through the violins.
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_line(colour = "grey90", linewidth = 0.4)) +
    matrix_legend()
}
