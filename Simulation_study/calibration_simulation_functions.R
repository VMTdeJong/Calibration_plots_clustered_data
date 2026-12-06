generate_sym_data <-
function(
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
    
    # Four continuous predictors
    x_cont <- replicate(
      4,
      rnorm(n_k, mean = 0, sd = 1)
    )
    
    # Four centred binary predictors
    x_bin <- replicate(
      4,
      rbinom(n_k, size = 1, prob = 0.5) - 0.5
    )
    
    x <- cbind(x_cont, x_bin)
    colnames(x) <- paste0("x", 1:8)
    x <- as.data.frame(x)
    
    # Optional study-specific intercept
    u_k <- rnorm(
      1,
      mean = 0,
      sd = study_sd
    )
    
    # Predictions made by the prediction model
    lp_hat <- beta0 + u_k + as.matrix(x) %*% beta_x
    p_hat <- plogis(lp_hat)
    
    # True outcome probability under each calibration scenario
    p_true <- switch(
      scenario,
      
      well = p_hat,
      
      slope = plogis(
        slope_cal * lp_hat
      ),
      
      intercept = plogis(
        alpha_cal + lp_hat
      )
    )
    
    y <- rbinom(
      n_k,
      size = 1,
      prob = p_true
    )
    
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
sym_scenarios <-
structure(list(scenario = c("sym_well", "sym_slope", "sym_intercept"
), data_scenario = c("well", "slope", "intercept"), alpha_cal = c(0, 
0, -0.5), slope_cal = c(1, 0.69999999999999996, 1)), class = c("tbl_df", 
"tbl", "data.frame"), row.names = c(NA, -3L))
safe_fit <-
function(
    method,
    fit_object,
    scenario_name,
    rep_id,
    p_grid) {
  
  tryCatch(
    {
      result_m <- fit_object
      
      # Standardise prediction-grid column
      if (
        "p" %in% names(result_m) &&
        !("p_grid" %in% names(result_m))
      ) {
        result_m <- result_m |>
          dplyr::rename(p_grid = p)
      }
      
      # If the grid column is absent but the number of rows is correct
      if (!("p_grid" %in% names(result_m))) {
        if (nrow(result_m) == length(p_grid)) {
          result_m$p_grid <- p_grid
        } else {
          stop("The fitted result does not contain p_grid.")
        }
      }
      
      # Standardise estimate column
      if (
        "estimate" %in% names(result_m) &&
        !("cal_hat" %in% names(result_m))
      ) {
        result_m <- result_m |>
          dplyr::rename(cal_hat = estimate)
      }
      
      if (!("cal_hat" %in% names(result_m))) {
        stop("The fitted result does not contain cal_hat or estimate.")
      }
      
      # Add interval columns if not returned by the method
      if (!("lower" %in% names(result_m))) {
        result_m$lower <- NA_real_
      }
      
      if (!("upper" %in% names(result_m))) {
        result_m$upper <- NA_real_
      }
      
      result_m |>
        dplyr::mutate(
          method = method,
          scenario = scenario_name,
          rep = rep_id,
          error_message = NA_character_
        )
    },
    
    error = function(e) {
      tibble::tibble(
        p_grid = p_grid,
        cal_hat = NA_real_,
        lower = NA_real_,
        upper = NA_real_,
        method = method,
        scenario = scenario_name,
        rep = rep_id,
        error_message = conditionMessage(e)
      )
    }
  )
}
fit_gee_ind <-
function(dat, p_grid, df = 5) {
  
  library(dplyr)
  library(splines)
  library(geepack)
  
  dat2 <- dat %>%
    mutate(
      study_num = as.integer(gsub("Study_", "", as.character(study)))
    ) %>%
    filter(!is.na(y), !is.na(p_hat), !is.na(study_num)) %>%
    arrange(study_num) %>%
    as.data.frame()
  
  # Create natural spline basis
  basis_train <- splines::ns(dat2$p_hat, df = df)
  
  spline_knots <- attr(basis_train, "knots")
  spline_boundary <- attr(basis_train, "Boundary.knots")
  
  colnames(basis_train) <- paste0("s", seq_len(ncol(basis_train)))
  
  dat2 <- cbind(dat2, basis_train)
  
  # Automatically create formula: y ~ s1 + s2 + ... + s_df
  spline_terms <- paste(colnames(basis_train), collapse = " + ")
  form_y <- as.formula(paste("y ~", spline_terms))
  form_x <- as.formula(paste("~", spline_terms))
  
  # Fit GEE
  fit <- geepack::geeglm(
    form_y,
    data = dat2,
    id = study_num,
    family = binomial(link = "logit"),
    corstr = "independence"
  )
  
  # Create spline basis for prediction grid using same knots
  basis_new <- splines::ns(
    p_grid,
    knots = spline_knots,
    Boundary.knots = spline_boundary
  )
  
  colnames(basis_new) <- paste0("s", seq_len(ncol(basis_new)))
  
  newdat <- as.data.frame(basis_new)
  
  X_new <- model.matrix(
    form_x,
    data = newdat
  )
  
  beta_hat <- coef(fit)
  V <- vcov(fit)
  
  # Ensure same column order as coefficients
  X_new <- X_new[, names(beta_hat), drop = FALSE]
  
  eta_hat <- as.numeric(X_new %*% beta_hat)
  se_eta <- sqrt(diag(X_new %*% V %*% t(X_new)))
  
  out <- data.frame(
    p_grid = p_grid,
    cal_hat = plogis(eta_hat),
    lower = plogis(eta_hat - 1.96 * se_eta),
    upper = plogis(eta_hat + 1.96 * se_eta)
  )
  
  return(out)
}
fit_onestep_meta <-
function(dat, p_grid, df = 5) {
  
  library(dplyr)
  library(splines)
  library(lme4)
  
  dat2 <- dat %>%
    filter(!is.na(y), !is.na(p_hat), !is.na(study)) %>%
    as.data.frame()
  
  # Create spline basis
  basis_train <- splines::ns(dat2$p_hat, df = df)
  
  spline_knots <- attr(basis_train, "knots")
  spline_boundary <- attr(basis_train, "Boundary.knots")
  
  colnames(basis_train) <- paste0("s", seq_len(ncol(basis_train)))
  
  dat2 <- cbind(dat2, basis_train)
  
  # Create formula automatically
  spline_terms <- paste(colnames(basis_train), collapse = " + ")
  form <- as.formula(
    paste("y ~", spline_terms, "+ (1 | study)")
  )
  
  fit <- lme4::glmer(
    form,
    family = binomial(link = "logit"),
    data = dat2,
    control = lme4::glmerControl(
      optimizer = "bobyqa"
    )
  )
  
  # Prediction basis using same knots
  basis_new <- splines::ns(
    p_grid,
    knots = spline_knots,
    Boundary.knots = spline_boundary
  )
  
  colnames(basis_new) <- paste0("s", seq_len(ncol(basis_new)))
  
  new_dat <- as.data.frame(basis_new)
  
  # Fixed-effect design matrix only
  fixed_form <- as.formula(
    paste("~", spline_terms)
  )
  
  X <- model.matrix(
    fixed_form,
    data = new_dat
  )
  
  beta_hat <- lme4::fixef(fit)
  V <- as.matrix(vcov(fit))
  
  X <- X[, names(beta_hat), drop = FALSE]
  
  fit_link <- as.numeric(X %*% beta_hat)
  
  se_link <- sqrt(
    rowSums((X %*% V) * X)
  )
  
  data.frame(
    p_grid = p_grid,
    cal_hat = plogis(fit_link),
    lower = plogis(fit_link - 1.96 * se_link),
    upper = plogis(fit_link + 1.96 * se_link)
  )
}
fit_stacking_ns <-
function(dat, p_grid, df = 5) {
  
  library(dplyr)
  library(splines)
  
  dat2 <- dat %>%
    filter(!is.na(y), !is.na(p_hat)) %>%
    as.data.frame()
  
  # Create natural spline basis
  basis_train <- splines::ns(dat2$p_hat, df = df)
  
  spline_knots <- attr(basis_train, "knots")
  spline_boundary <- attr(basis_train, "Boundary.knots")
  
  colnames(basis_train) <- paste0("s", seq_len(ncol(basis_train)))
  
  dat2 <- cbind(dat2, basis_train)
  
  # Create formula automatically: y ~ s1 + s2 + ... + s_df
  spline_terms <- paste(colnames(basis_train), collapse = " + ")
  form <- as.formula(paste("y ~", spline_terms))
  
  fit <- glm(
    form,
    data = dat2,
    family = binomial(link = "logit")
  )
  
  # Prediction basis using same knots
  basis_new <- splines::ns(
    p_grid,
    knots = spline_knots,
    Boundary.knots = spline_boundary
  )
  
  colnames(basis_new) <- paste0("s", seq_len(ncol(basis_new)))
  
  newdat <- as.data.frame(basis_new)
  
  pred <- predict(
    fit,
    newdata = newdat,
    type = "link",
    se.fit = TRUE
  )
  
  fit_link <- as.numeric(pred$fit)
  se_link  <- as.numeric(pred$se.fit)
  
  data.frame(
    p_grid = p_grid,
    cal_hat = plogis(fit_link),
    lower = plogis(fit_link - 1.96 * se_link),
    upper = plogis(fit_link + 1.96 * se_link)
  )
}
fit_stacking_gam <-
function(dat, p_grid) {
  
  fit <- mgcv::gam(
    y ~ s(p_hat, bs = "tp"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  
  pred <- predict(
    fit,
    newdata = data.frame(p_hat = p_grid),
    type = "link",
    se.fit = TRUE
  )
  
  fit_link <- as.numeric(pred$fit)
  se_link  <- as.numeric(pred$se.fit)
  
  data.frame(
    p_grid = p_grid,
    cal_hat = plogis(fit_link),
    lower = plogis(fit_link - 1.96 * se_link),
    upper = plogis(fit_link + 1.96 * se_link)
  )
}
fit_twostep_meta_par_mixmeta <-
function(
    dat,
    p_grid,
    study_col = "study",
    outcome_col = "y",
    pred_col = "pi",
    basis = c("linear", "ns"),
    df = 4,
    method = "reml",
    bscov = "unstr",
    level = 0.95,
    eps = 1e-6,
    return_fit = FALSE
) {
  
  basis <- match.arg(basis)
  
  # Check package
  if (!requireNamespace("mixmeta", quietly = TRUE)) {
    stop(
      "Package 'mixmeta' is required. ",
      "Install it using install.packages('mixmeta')."
    )
  }
  
  # Check column names
  required_cols <- c(study_col, outcome_col, pred_col)
  
  missing_cols <- setdiff(required_cols, names(dat))
  
  if (length(missing_cols) > 0) {
    stop(
      "The following columns are missing from dat: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  # Standardise internal names
  dat_internal <- data.frame(
    study = dat[[study_col]],
    y     = dat[[outcome_col]],
    pi    = dat[[pred_col]]
  )
  
  dat_internal <- dat_internal[
    stats::complete.cases(dat_internal),
    ,
    drop = FALSE
  ]
  
  if (!all(dat_internal$y %in% c(0, 1))) {
    stop("The outcome must be coded as 0 and 1.")
  }
  
  # Avoid infinite logits
  dat_internal$pi <- pmin(
    pmax(dat_internal$pi, eps),
    1 - eps
  )
  
  dat_internal$lp <- stats::qlogis(dat_internal$pi)
  
  # ----------------------------------------------------------
  # Define a common basis for every study
  # ----------------------------------------------------------
  
  if (basis == "linear") {
    
    make_basis <- function(x) {
      
      B <- matrix(
        x,
        ncol = 1,
        dimnames = list(NULL, "lp")
      )
      
      B
    }
    
  } else {
    
    # Construct the natural-spline basis once using all studies.
    # The same knots must be used in every study.
    basis_reference <- splines::ns(
      dat_internal$lp,
      df = df,
      intercept = FALSE
    )
    
    common_knots <- attr(basis_reference, "knots")
    
    common_boundary_knots <- attr(
      basis_reference,
      "Boundary.knots"
    )
    
    make_basis <- function(x) {
      
      B <- splines::ns(
        x,
        knots = common_knots,
        Boundary.knots = common_boundary_knots,
        intercept = FALSE
      )
      
      colnames(B) <- paste0(
        "ns",
        seq_len(ncol(B))
      )
      
      B
    }
  }
  
  # Add basis variables to the individual-level data
  basis_data <- make_basis(dat_internal$lp)
  
  basis_names <- colnames(basis_data)
  
  basis_df <- as.data.frame(basis_data)
  names(basis_df) <- basis_names
  
  model_data <- cbind(
    dat_internal,
    basis_df
  )
  
  calibration_formula <- stats::reformulate(
    termlabels = basis_names,
    response = "y"
  )
  
  # ----------------------------------------------------------
  # Step 1: study-specific calibration models
  # ----------------------------------------------------------
  
  data_by_study <- split(
    model_data,
    model_data$study,
    drop = TRUE
  )
  
  study_fits <- lapply(
    names(data_by_study),
    function(study_id) {
      
      study_data <- data_by_study[[study_id]]
      
      if (length(unique(study_data$y)) < 2) {
        stop(
          "Study ", study_id,
          " contains only one outcome category."
        )
      }
      
      fit <- stats::glm(
        formula = calibration_formula,
        data = study_data,
        family = stats::binomial()
      )
      
      if (!isTRUE(fit$converged)) {
        stop(
          "The study-specific model did not converge for study ",
          study_id
        )
      }
      
      coefficient_names <- c(
        "(Intercept)",
        basis_names
      )
      
      beta_k <- stats::coef(fit)[coefficient_names]
      
      covariance_k <- stats::vcov(fit)[
        coefficient_names,
        coefficient_names,
        drop = FALSE
      ]
      
      if (
        any(!is.finite(beta_k)) ||
        any(!is.finite(covariance_k))
      ) {
        stop(
          "Non-finite coefficients or covariance matrix in study ",
          study_id,
          ". This may indicate separation or model instability."
        )
      }
      
      list(
        study = study_id,
        coefficients = beta_k,
        covariance = covariance_k,
        glm_fit = fit
      )
    }
  )
  
  # Matrix with one row per study and one column per coefficient
  coefficient_matrix <- do.call(
    rbind,
    lapply(
      study_fits,
      function(x) x$coefficients
    )
  )
  
  rownames(coefficient_matrix) <- names(data_by_study)
  
  # Full within-study covariance matrices
  covariance_list <- lapply(
    study_fits,
    function(x) x$covariance
  )
  
  # ----------------------------------------------------------
  # Step 2: multivariate meta-analysis of coefficients
  # ----------------------------------------------------------
  
  meta_fit <- mixmeta::mixmeta(
    coefficient_matrix,
    S = covariance_list,
    method = method,
    bscov = bscov
  )
  
  if (
    method != "fixed" &&
    isFALSE(meta_fit$converged)
  ) {
    warning("The mixmeta model did not converge.")
  }
  
  # Pooled calibration coefficients
  pooled_beta <- as.numeric(
    stats::coef(meta_fit)
  )
  
  # Full covariance matrix of the pooled coefficients
  pooled_vcov <- as.matrix(
    stats::vcov(meta_fit)
  )
  
  # ----------------------------------------------------------
  # Reconstruct the pooled calibration curve
  # ----------------------------------------------------------
  
  p_grid_safe <- pmin(
    pmax(p_grid, eps),
    1 - eps
  )
  
  lp_grid <- stats::qlogis(p_grid_safe)
  
  grid_basis <- make_basis(lp_grid)
  
  design_grid <- cbind(
    "(Intercept)" = rep(1, length(p_grid)),
    grid_basis
  )
  
  eta_hat <- drop(
    design_grid %*% pooled_beta
  )
  
  # Var{x' beta} = x' Var(beta) x
  eta_variance <- rowSums(
    (design_grid %*% pooled_vcov) *
      design_grid
  )
  
  # Numerical protection against tiny negative values
  eta_se <- sqrt(
    pmax(eta_variance, 0)
  )
  
  z_value <- stats::qnorm(
    1 - (1 - level) / 2
  )
  
  result <- tibble::tibble(
    p_grid = p_grid,
    cal_hat = stats::plogis(eta_hat),
    lower = stats::plogis(
      eta_hat - z_value * eta_se
    ),
    upper = stats::plogis(
      eta_hat + z_value * eta_se
    )
  )
  
  if (return_fit) {
    
    return(
      list(
        curve = result,
        meta_fit = meta_fit,
        pooled_beta = pooled_beta,
        pooled_vcov = pooled_vcov,
        study_coefficients = coefficient_matrix,
        study_covariances = covariance_list,
        study_glm_fits = lapply(
          study_fits,
          function(x) x$glm_fit
        )
      )
    )
  }
  
  result
}
fit_twostep_meta_pw_mixmeta <-
function(
    dat,
    p_grid,
    method = "reml",
    level = 0.95,
    cc = 0.5
) {
  
  # Same bins as the original pointwise method
  mids <- p_grid
  
  breaks <- c(
    0,
    head(
      mids[-1] + mids[-length(mids)],
      -1
    ) / 2,
    1
  )
  
  breaks <- unique(breaks)
  
  dat2 <- dat |>
    dplyr::mutate(
      bin = cut(
        p_hat,
        breaks = breaks,
        include.lowest = TRUE,
        labels = FALSE
      )
    )
  
  # Same study-specific estimates as original method
  by_study_bin <- dat2 |>
    dplyr::group_by(study, bin) |>
    dplyr::summarise(
      p_mean = mean(p_hat, na.rm = TRUE),
      y_mean = mean(y, na.rm = TRUE),
      n = dplyr::n(),
      events = sum(y, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      p_var = (events + cc) / (n + 2 * cc),
      var_y = p_var * (1 - p_var) / n
    )
  
  z <- stats::qnorm(
    1 - (1 - level) / 2
  )
  
  bins <- sort(
    unique(by_study_bin$bin)
  )
  
  # Meta-analysis separately within each bin
  pooled_list <- lapply(
    bins,
    function(j) {
      
      d_j <- by_study_bin |>
        dplyr::filter(
          bin == j,
          is.finite(y_mean),
          is.finite(var_y),
          var_y > 0
        )
      
      if (nrow(d_j) < 2) {
        return(NULL)
      }
      
      # Same x-coordinate as old method
      p_pool_j <- stats::weighted.mean(
        d_j$p_mean,
        w = d_j$n,
        na.rm = TRUE
      )
      
      # mixmeta pooling
      fit_j <- try(
        mixmeta::mixmeta(
          y_mean ~ 1,
          S = var_y,
          data = d_j,
          method = method
        ),
        silent = TRUE
      )
      
      if (inherits(fit_j, "try-error")) {
        return(NULL)
      }
      
      mu_j <- as.numeric(
        stats::coef(fit_j)[1]
      )
      
      se_j <- sqrt(
        as.numeric(
          stats::vcov(fit_j)[1, 1]
        )
      )
      
      data.frame(
        p_pool = p_pool_j,
        y_pool = mu_j,
        lower = mu_j - z * se_j,
        upper = mu_j + z * se_j
      )
    }
  )
  
  pooled <- dplyr::bind_rows(
    pooled_list
  ) |>
    dplyr::arrange(p_pool)
  
  if (nrow(pooled) < 2) {
    stop("Fewer than two usable pooled bins.")
  }
  
  # Same interpolation approach as original method
  cal_hat <- stats::approx(
    x = pooled$p_pool,
    y = pooled$y_pool,
    xout = p_grid,
    rule = 2
  )$y
  
  lower <- stats::approx(
    x = pooled$p_pool,
    y = pooled$lower,
    xout = p_grid,
    rule = 2
  )$y
  
  upper <- stats::approx(
    x = pooled$p_pool,
    y = pooled$upper,
    xout = p_grid,
    rule = 2
  )$y
  
  data.frame(
    p_grid = p_grid,
    cal_hat = pmin(pmax(cal_hat, 0), 1),
    lower = pmin(pmax(lower, 0), 1),
    upper = pmin(pmax(upper, 0), 1)
  )
}
