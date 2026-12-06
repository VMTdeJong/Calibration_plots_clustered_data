# Create plot_well3, plot_coefficients3, and plot_intercept3 from the saved runs.
# Run from the Simulation_study directory after script 02.

invisible(list2env(local({
  results_dir <- "results"

  scenario_stems <- c(
    "Well calibrated" = "well_calibrated",
    "Miscalibrated coefficients" = "miscalibrated_coefficients",
    "Miscalibrated intercept" = "miscalibrated_intercept"
  )

  # Load exactly the reference selected by the Table 4 script.
  plot_reference <- readRDS(file.path(results_dir, "selected_reference.rds"))

  if (anyDuplicated(plot_reference[c("scenario", "p_grid")])) {
    stop("The reference contains duplicate scenario and probability grid pairs.")
  }

  method_labels <- c(
    "GEE" = "GEE",
    "One-step MA" = "One-step MA",
    "Stacking (GLM)" = "Stacking",
    "Two-step MA (par, mixmeta)" = "Two-step MA (parametric)",
    "Two-step MA (pointwise, mixmeta)" = "Two-step MA (pointwise)"
  )

  # Calculate the four measures at each grid point, as in the Table 4 script.
  perf_by_pi <- dplyr::bind_rows(lapply(scenario_stems, function(stem) {
    result_file <- file.path(results_dir, paste0(stem, "_results_R2000.rds"))
    saved_curves <- readRDS(result_file)$results |>
      dplyr::filter(method %in% names(method_labels)) |>
      dplyr::left_join(plot_reference, by = c("scenario", "p_grid"))

    if (anyNA(saved_curves$truth)) {
      stop("Some saved grid points did not match the reference in ", basename(result_file))
    }

    saved_curves |>
      dplyr::group_by(scenario, method, p_grid) |>
      dplyr::summarise(
        bias = mean(cal_hat - truth, na.rm = TRUE),
        emp_se = stats::sd(cal_hat, na.rm = TRUE),
        mse = mean((cal_hat - truth)^2, na.rm = TRUE),
        coverage = {
          valid <- !is.na(lower) & !is.na(upper)
          if (any(valid)) {
            mean(lower[valid] <= truth[valid] & truth[valid] <= upper[valid])
          } else {
            NA_real_
          }
        },
        .groups = "drop"
      )
  }))

  measure_labels <- c(
    bias = "Bias",
    emp_se = "Empirical SE",
    mse = "Mean Squared Error",
    coverage = "Coverage"
  )

  perf_plot_long <- perf_by_pi |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(names(measure_labels)),
      names_to = "measure",
      values_to = "value"
    ) |>
    dplyr::mutate(
      method = factor(method, levels = names(method_labels), labels = unname(method_labels)),
      measure = factor(measure, levels = names(measure_labels), labels = unname(measure_labels))
    )

  method_colours <- c(
    "GEE" = "#F8766D",
    "One-step MA" = "#A3A500",
    "Stacking" = "#00BA38",
    "Two-step MA (parametric)" = "#00B0F6",
    "Two-step MA (pointwise)" = "#E76BF3"
  )
  method_shapes <- c(
    "GEE" = 16,
    "One-step MA" = 17,
    "Stacking" = 15,
    "Two-step MA (parametric)" = 18,
    "Two-step MA (pointwise)" = 8
  )
  reference_lines <- tibble::tibble(
    measure = factor(unname(measure_labels), levels = unname(measure_labels)),
    reference = c(0, 0, 0, 0.95)
  )

  # Match the layout, colours, and larger legend used for the plots ending in 2.
  make_performance_plot3 <- function(scenario_name) {
    plot_data <- dplyr::filter(perf_plot_long, scenario == .env$scenario_name)
    if (!setequal(as.character(plot_data$method), unname(method_labels))) {
      stop("Expected the five Table 4 methods for ", scenario_name)
    }

    ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = p_grid, y = value, colour = method, shape = method, group = method)
    ) +
      ggplot2::geom_hline(
        data = reference_lines,
        ggplot2::aes(yintercept = reference),
        linetype = "dashed",
        colour = "grey35",
        linewidth = 0.5
      ) +
      ggplot2::geom_line(linewidth = 0.7) +
      ggplot2::geom_point(size = 1.6) +
      ggplot2::facet_wrap(~measure, ncol = 1, scales = "free_y") +
      ggplot2::scale_colour_manual(values = method_colours, drop = FALSE) +
      ggplot2::scale_shape_manual(values = method_shapes, drop = FALSE) +
      ggplot2::scale_x_continuous(breaks = c(0, 0.25, 0.50, 0.75, 1), limits = c(0, 1)) +
      ggplot2::labs(title = scenario_name, x = "Predicted probability", y = NULL,
                    colour = "Method", shape = "Method") +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::guides(colour = ggplot2::guide_legend(
        override.aes = list(linewidth = 1.2, size = 4)
      )) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 16),
        strip.text = ggplot2::element_text(size = 14),
        strip.background = ggplot2::element_rect(fill = "white", colour = "grey40"),
        legend.position = "right",
        legend.title = ggplot2::element_text(size = 16, face = "bold"),
        legend.text = ggplot2::element_text(size = 14),
        legend.key.width = grid::unit(1.5, "cm"),
        legend.key.height = grid::unit(0.9, "cm"),
        legend.spacing.y = grid::unit(0.25, "cm"),
        panel.grid.minor = ggplot2::element_blank()
      )
  }

  list(
    plot_well3 = make_performance_plot3("Well calibrated"),
    plot_coefficients3 = make_performance_plot3("Miscalibrated coefficients"),
    plot_intercept3 = make_performance_plot3("Miscalibrated intercept")
  )
}), envir = environment()))


print(plot_well3)
print(plot_coefficients3)
print(plot_intercept3)

