# Run from the Simulation_study directory.
# The original simulation fitting functions are in calibration_functions.R.
library(dplyr)

source("calibration_simulation_functions.R")
required <- c("generate_sym_data", "sym_scenarios", "safe_fit", "fit_gee_ind",
              "fit_onestep_meta", "fit_stacking_ns", "fit_stacking_gam",
              "fit_twostep_meta_par_mixmeta", "fit_twostep_meta_pw_mixmeta")
missing <- required[!vapply(required, exists, logical(1), inherits = TRUE)]
if (length(missing)) stop("Missing definitions: ", paste(missing, collapse = ", "))

output_dir <- "results"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
study_sizes <- rep(500, 12)
R <- 2000L
df_spline <- 8
p_grid <- seq(0.02, 0.98, length.out = 40)
progress_every <- 10L
checkpoint_every <- 50L

methods_keep <- c(
  "GEE",
  "One-step MA",
  "Stacking (GLM)",
  "Stacking (GAM)",
  "Two-step MA (par, mixmeta)",
  "Two-step MA (pointwise, mixmeta)"
)

format_seconds <- function(seconds) {
  seconds <- round(seconds)
  
  paste0(
    floor(seconds / 3600), "h ",
    floor((seconds %% 3600) / 60), "m ",
    seconds %% 60, "s"
  )
}


# Each row corresponds to one of the original scenario scripts.
scenario_settings <- tibble::tribble(
  ~scenario_id, ~scenario_label, ~stem, ~scenario_seed,
  "sym_well", "Well calibrated", "well_calibrated", 825000L,
  "sym_slope", "Miscalibrated coefficients", "miscalibrated_coefficients", 835000L,
  "sym_intercept", "Miscalibrated intercept", "miscalibrated_intercept", 845000L
)

run_scenario <- function(scenario_id, scenario_label, stem, scenario_seed) {
  scenario_row <- dplyr::filter(sym_scenarios, scenario == .env$scenario_id)
  if (nrow(scenario_row) != 1L) stop("Scenario not found or not unique: ", scenario_id)
  checkpoint_file <- file.path(output_dir, paste0(stem, "_checkpoint_R2000.rds"))
  final_file <- file.path(output_dir, paste0(stem, "_results_R2000.rds"))
  message("Running: ", scenario_label)
  curve_results <- vector(
    mode = "list",
    length = R
  )

  rep_seconds <- rep(NA_real_, R)

  run_start <- Sys.time()

  cat(
    "Simulation started:",
    format(run_start, "%Y-%m-%d %H:%M:%S"),
    "\n"
  )

  for (r in seq_len(R)) {
  
    rep_start <- Sys.time()
  
    # This makes each repetition independently reproducible
    set.seed(scenario_seed + r)
  
    dat <- generate_sym_data(
      study_sizes = study_sizes,
      scenario = scenario_row$data_scenario[[1]],
      beta0 = 0,
      beta_x = rep(c(-1, 1), 4),
      study_sd = 0,
      alpha_cal = scenario_row$alpha_cal[[1]],
      slope_cal = scenario_row$slope_cal[[1]]
    )
  
    curve_results[[r]] <- dplyr::bind_rows(
    
      safe_fit(
        method = "GEE",
        fit_object = fit_gee_ind(
          dat,
          p_grid,
          df = df_spline
        ),
        scenario_name = scenario_label,
        rep_id = r,
        p_grid = p_grid
      ),
    
      safe_fit(
        method = "One-step MA",
        fit_object = fit_onestep_meta(
          dat,
          p_grid,
          df = df_spline
        ),
        scenario_name = scenario_label,
        rep_id = r,
        p_grid = p_grid
      ),
    
      safe_fit(
        method = "Stacking (GLM)",
        fit_object = fit_stacking_ns(
          dat,
          p_grid,
          df = df_spline
        ),
        scenario_name = scenario_label,
        rep_id = r,
        p_grid = p_grid
      ),
    
      safe_fit(
        method = "Stacking (GAM)",
        fit_object = fit_stacking_gam(
          dat,
          p_grid
        ),
        scenario_name = scenario_label,
        rep_id = r,
        p_grid = p_grid
      ),
    
      safe_fit(
        method = "Two-step MA (par, mixmeta)",
        fit_object = fit_twostep_meta_par_mixmeta(
          dat = dat,
          p_grid = p_grid,
          study_col = "study",
          outcome_col = "y",
          pred_col = "p_hat",
          basis = "linear",
          method = "reml",
          bscov = "unstr"
        ),
        scenario_name = scenario_label,
        rep_id = r,
        p_grid = p_grid
      ),
    
      safe_fit(
        method = "Two-step MA (pointwise, mixmeta)",
        fit_object = fit_twostep_meta_pw_mixmeta(
          dat = dat,
          p_grid = p_grid,
          method = "reml"
        ),
        scenario_name = scenario_label,
        rep_id = r,
        p_grid = p_grid
      )
    )
  
    rep_end <- Sys.time()
  
    rep_seconds[r] <- as.numeric(
      difftime(rep_end, rep_start, units = "secs")
    )
  
    # Print progress and estimated completion time
    if (
      r == 1L ||
      r %% progress_every == 0L ||
      r == R
    ) {
    
      elapsed_seconds <- as.numeric(
        difftime(Sys.time(), run_start, units = "secs")
      )
    
      mean_seconds <- mean(
        rep_seconds[seq_len(r)],
        na.rm = TRUE
      )
    
      remaining_seconds <- mean_seconds * (R - r)
      estimated_finish <- Sys.time() + remaining_seconds
    
      cat(
        sprintf(
          paste0(
            "Finished %d of %d repetitions | ",
            "mean %.1f sec/rep | ",
            "elapsed %s | ",
            "estimated finish %s\n"
          ),
          r,
          R,
          mean_seconds,
          format_seconds(elapsed_seconds),
          format(
            estimated_finish,
            "%Y-%m-%d %H:%M:%S"
          )
        )
      )
    }
  
    # Save a checkpoint every 50 repetitions
    if (
      r %% checkpoint_every == 0L ||
      r == R
    ) {
    
      saveRDS(
        list(
          scenario = scenario_row,
          completed_repetitions = r,
          target_repetitions = R,
          p_grid = p_grid,
          methods = methods_keep,
          results = curve_results[seq_len(r)],
          rep_seconds = rep_seconds[seq_len(r)]
        ),
        file = checkpoint_file
      )
    }
  }


  # 3. Combine and check the results

  run_end <- Sys.time()

  total_seconds <- as.numeric(
    difftime(run_end, run_start, units = "secs")
  )

  timing <- tibble::tibble(
    scenario = scenario_label,
    repetitions = R,
    start_time = run_start,
    end_time = run_end,
    total_hours = total_seconds / 3600,
    mean_seconds_per_repetition = mean(
      rep_seconds,
      na.rm = TRUE
    )
  )

  print(timing)


  # Combine the simulation results
  curve_results_df <- dplyr::bind_rows(
    curve_results
  )

  completion_check <- curve_results_df |>
    dplyr::group_by(method) |>
    dplyr::summarise(
      n_repetitions = dplyr::n_distinct(rep),
      n_rows = dplyr::n(),
      expected_rows = R * length(p_grid),
      n_cal_hat = sum(!is.na(cal_hat)),
      n_lower = sum(!is.na(lower)),
      n_upper = sum(!is.na(upper)),
      percent_estimates_available =
        100 * mean(!is.na(cal_hat)),
      .groups = "drop"
    )

  print(completion_check)

  # Check whether any method failed
  failure_log <- curve_results_df |>
    dplyr::filter(!is.na(error_message)) |>
    dplyr::distinct(
      rep,
      method,
      error_message
    )

  print(failure_log)

  failure_log |>
    dplyr::count(
      method,
      error_message,
      sort = TRUE
    )


  # Save the final raw results together with the settings and timing
  saveRDS(
    list(
      results = curve_results_df,
      timing = timing,
      completion_check = completion_check,
      failure_log = failure_log,
      settings = list(
        R = R,
        study_sizes = study_sizes,
        df_spline = df_spline,
        p_grid = p_grid,
        scenario_seed = scenario_seed,
        methods = methods_keep
      )
    ),
    file = final_file
  )
}

# Running this script executes the full simulation, not merely post-processing.
# Existing result files are protected; use a fresh results directory to rerun.
existing <- file.path(output_dir, paste0(scenario_settings$stem, "_results_R2000.rds"))
if (any(file.exists(existing))) {
  stop("Existing results would be overwritten. Move them or choose a fresh output_dir.")
}
for (i in seq_len(nrow(scenario_settings))) {
  do.call(run_scenario, as.list(scenario_settings[i, ]))
}
