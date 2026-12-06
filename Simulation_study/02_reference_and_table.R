# Rebuild publication_table4 from the existing R = 2000 results.
# Use the archived N = 1,000,000 reference curves by default; optionally regenerate.
# The 2,000 simulation repetitions are NOT run again.


# Run from the Simulation_study directory. Existing R2000 results are inputs.
library(dplyr)
output_dir <- "results"

n_ref <- 1000000L
reference_study_sizes <- rep(10000L, 100L)

# TRUE: Table 4 uses the fitted large-sample reference curve.
# FALSE: Table 4 uses the exact analytical curve, as in the original scripts.
use_large_reference_for_table <- TRUE
regenerate_reference <- FALSE
archived_reference_file <- "reference_curves_N1000000.rds"

p_grid <- seq(0.02, 0.98, length.out = 40L)

methods_keep <- c(
  "GEE",
  "One-step MA",
  "Stacking (GLM)",
  "Stacking (GAM)",
  "Two-step MA (par, mixmeta)",
  "Two-step MA (pointwise, mixmeta)"
)

# If the checkpoint files are present, their scenario settings are checked
# against these values. Check them yourself if only final-result files remain.
scenarios <- tibble(
  scenario = c(
    "Well calibrated",
    "Miscalibrated coefficients",
    "Miscalibrated intercept"
  ),
  data_scenario = c("well", "slope", "intercept"),
  alpha_cal = c(0, 0, -0.5),
  slope_cal = c(1, 0.7, 1),
  stem = c(
    "well_calibrated",
    "miscalibrated_coefficients",
    "miscalibrated_intercept"
  )
) |>
  mutate(
    final_file = file.path(output_dir, paste0(stem, "_results_R2000.rds")),
    checkpoint_file = file.path(
      output_dir, paste0(stem, "_checkpoint_R2000.rds")
    )
  )

missing_files <- scenarios$final_file[!file.exists(scenarios$final_file)]
if (length(missing_files)) {
  stop("Missing final-result file(s):\n", paste(missing_files, collapse = "\n"))
}
if (sum(reference_study_sizes) != n_ref) stop("Incorrect reference size.")

# Same data-generating function as in the original simulation.
generate_sym_data <- function(
    study_sizes,
    scenario = c("well", "slope", "intercept"),
    beta0 = 0,
    beta_x = rep(c(-1, 1), 4),
    study_sd = 0,
    alpha_cal = -0.5,
    slope_cal = 0.7
) {
  scenario <- match.arg(scenario)
  out <- vector("list", length(study_sizes))

  for (k in seq_along(study_sizes)) {
    n_k <- study_sizes[k]
    x_cont <- replicate(4, rnorm(n_k, mean = 0, sd = 1))
    x_bin <- replicate(4, rbinom(n_k, size = 1, prob = 0.5) - 0.5)
    x <- cbind(x_cont, x_bin)
    colnames(x) <- paste0("x", 1:8)
    x <- as.data.frame(x)

    u_k <- rnorm(1, mean = 0, sd = study_sd)
    lp_hat <- beta0 + u_k + as.matrix(x) %*% beta_x
    p_hat <- plogis(lp_hat)

    p_true <- switch(
      scenario,
      well = p_hat,
      slope = plogis(slope_cal * lp_hat),
      intercept = plogis(alpha_cal + lp_hat)
    )
    y <- rbinom(n_k, size = 1, prob = p_true)

    out[[k]] <- data.frame(
      study = paste0("Study_", k),
      y = y,
      p_hat = as.numeric(p_hat),
      lp_hat = as.numeric(lp_hat),
      p_true = as.numeric(p_true),
      x
    )
  }

  dplyr::bind_rows(out)
}

check_checkpoint <- function(s) {
  if (!file.exists(s$checkpoint_file)) return(invisible(NULL))
  saved <- readRDS(s$checkpoint_file)$scenario
  if (is.null(saved) || nrow(saved) != 1L ||
      !identical(as.character(saved$data_scenario[[1]]), s$data_scenario) ||
      !isTRUE(all.equal(saved$alpha_cal[[1]], s$alpha_cal)) ||
      !isTRUE(all.equal(saved$slope_cal[[1]], s$slope_cal))) {
    stop("Scenario settings differ from the checkpoint for: ", s$scenario)
  }
  invisible(NULL)
}

# Validate available checkpoint settings regardless of reference source.
invisible(lapply(seq_len(nrow(scenarios)), function(i) check_checkpoint(scenarios[i, ])))
if (regenerate_reference || !file.exists(archived_reference_file)) {
  reference_curves <- bind_rows(lapply(seq_len(nrow(scenarios)), function(i) {
    s <- scenarios[i, ]
    check_checkpoint(s)
    set.seed(20261118L + i)

    ref_dat <- generate_sym_data(
      study_sizes = reference_study_sizes,
      scenario = s$data_scenario,
      beta0 = 0,
      beta_x = rep(c(-1, 1), 4),
      study_sd = 0,
      alpha_cal = s$alpha_cal,
      slope_cal = s$slope_cal
    )
    stopifnot(nrow(ref_dat) == n_ref)

    # The DGM is logistic in lp_hat. This fitted model estimates the
    # large-sample reference from the independently generated outcomes.
    fit <- glm(
      y ~ lp_hat,
      data = ref_dat[, c("y", "lp_hat")],
      family = binomial()
    )

    empirical <- as.numeric(predict(
      fit,
      newdata = data.frame(lp_hat = qlogis(p_grid)),
      type = "response"
    ))

    # Exact truth for the three scenarios as defined in generate_sym_data().
    analytical <- switch(
      s$data_scenario,
      well = p_grid,
      slope = plogis(s$slope_cal * qlogis(p_grid)),
      intercept = plogis(s$alpha_cal + qlogis(p_grid))
    )

    rm(ref_dat, fit)
    gc(verbose = FALSE)

    tibble(
      scenario = s$scenario,
      p_grid = p_grid,
      analytical = analytical,
      empirical = empirical
    )
  }))
} else {
  reference_curves <- readRDS(archived_reference_file)
}
# Check the archived/generated curve grid and values before use.
reference_cols <- c("scenario", "p_grid", "analytical", "empirical")
stopifnot(all(reference_cols %in% names(reference_curves)),
          nrow(reference_curves) == nrow(scenarios) * length(p_grid),
          !anyDuplicated(reference_curves[c("scenario", "p_grid")]),
          setequal(reference_curves$scenario, scenarios$scenario),
          all(is.finite(reference_curves$analytical)),
          all(is.finite(reference_curves$empirical)),
          all(reference_curves$empirical >= 0 & reference_curves$empirical <= 1))
for (label in scenarios$scenario) {
  stopifnot(setequal(reference_curves$p_grid[reference_curves$scenario == label], p_grid))
}

reference_check <- reference_curves |>
  group_by(scenario) |>
  summarise(
    max_abs_difference = max(abs(empirical - analytical)),
    mean_abs_difference = mean(abs(empirical - analytical)),
    .groups = "drop"
  )
print(reference_check)
saveRDS(reference_curves,
        file.path(output_dir, "reference_curves_N1000000.rds"))

truth_df <- reference_curves |>
  transmute(
    scenario,
    p_grid,
    truth = if (use_large_reference_for_table) empirical else analytical
  )

saveRDS(truth_df, file.path(output_dir, "selected_reference.rds"))

# These calculations reproduce Sections 4 and 5 of your original scripts.
# They use the saved curves and intervals, so none of the fitting methods run.
publication_table_all <- bind_rows(lapply(seq_len(nrow(scenarios)), function(i) {
  s <- scenarios[i, ]
  saved <- readRDS(s$final_file)
  dat <- saved$results

  needed <- c("scenario", "rep", "method", "p_grid",
              "cal_hat", "lower", "upper")
  if (!all(needed %in% names(dat))) {
    stop("Missing saved result columns in: ", s$final_file)
  }
  if (length(unique(dat$scenario)) != 1L ||
      unique(dat$scenario) != s$scenario) {
    stop("Unexpected scenario label in: ", s$final_file)
  }
  if (length(saved$settings$p_grid) != length(p_grid) ||
      !isTRUE(all.equal(saved$settings$p_grid, p_grid, tolerance = 0))) {
    stop("Saved grid differs from p_grid in: ", s$final_file)
  }
  if (saved$settings$R != 2000L || n_distinct(dat$rep) != 2000L) {
    stop("The saved results do not contain 2,000 repetitions: ", s$final_file)
  }

  dat <- left_join(dat, filter(truth_df, scenario == s$scenario),
                   by = c("scenario", "p_grid"))
  if (anyNA(dat$truth)) stop("Unmatched grid point in: ", s$final_file)

  perf_by_pi <- dat |>
    group_by(scenario, method, p_grid) |>
    summarise(
      n_success = sum(!is.na(cal_hat)),
      bias = mean(cal_hat - truth, na.rm = TRUE),
      emp_se = sd(cal_hat, na.rm = TRUE),
      mse = mean((cal_hat - truth)^2, na.rm = TRUE),
      coverage = {
        valid <- !is.na(lower) & !is.na(upper) & !is.na(truth)
        if (any(valid)) {
          mean(lower[valid] <= truth[valid] &
                 truth[valid] <= upper[valid])
        } else NA_real_
      },
      .groups = "drop"
    )

  summary_table <- perf_by_pi |>
    group_by(scenario, method) |>
    summarise(
      mean_bias = mean(bias, na.rm = TRUE),
      mean_abs_bias = mean(abs(bias), na.rm = TRUE),
      mean_emp_se = mean(emp_se, na.rm = TRUE),
      mean_mse = mean(mse, na.rm = TRUE),
      mean_coverage = if (all(is.na(coverage))) NA_real_ else
        mean(coverage, na.rm = TRUE),
      .groups = "drop"
    )

  summary_table |>
    filter(method %in% methods_keep) |>
    transmute(
      Scenario = scenario,
      Method = method,
      `Mean bias` = round(mean_bias, 4),
      `Mean absolute bias` = round(mean_abs_bias, 4),
      `Empirical SE` = round(mean_emp_se, 4),
      `Mean squared error` = round(mean_mse, 5),
      `Mean coverage` = round(mean_coverage, 3)
    )
})) |>
  mutate(
    Scenario = factor(Scenario, levels = scenarios$scenario),
    Method = factor(Method, levels = methods_keep)
  ) |>
  arrange(Scenario, Method) |>
  mutate(Scenario = as.character(Scenario), Method = as.character(Method))

# The original Table 4 drops Stacking (GAM) and renames the other rows.
methods_table3 <- c(
  "GEE", "One-step MA", "Stacking",
  "Two-step MA (parametric)", "Two-step MA (pointwise)"
)

publication_table3 <- publication_table_all |>
  filter(Method != "Stacking (GAM)") |>
  mutate(
    Method = recode(
      Method,
      "Stacking (GLM)" = "Stacking",
      "Two-step MA (par, mixmeta)" = "Two-step MA (parametric)",
      "Two-step MA (pointwise, mixmeta)" = "Two-step MA (pointwise)"
    ),
    Scenario = factor(Scenario, levels = scenarios$scenario),
    Method = factor(Method, levels = methods_table3)
  ) |>
  arrange(Scenario, Method) |>
  mutate(Scenario = as.character(Scenario), Method = as.character(Method))

if (nrow(publication_table3) != 15L) {
  stop("Expected 5 methods for each of the 3 scenarios in Table 4.")
}

publication_table4 <- publication_table3 |>
  flextable::flextable() |>
  flextable::autofit()

print(publication_table3)
publication_table4

saveRDS(publication_table3,
        file.path(output_dir, "publication_table3_data_updated.rds"))
saveRDS(publication_table4,
        file.path(output_dir, "publication_table4_updated.rds"))
