# Classical ANOVA and ANCOVA (`jaspAnovaNg`) — R NG SDK.
# Wired 1:1 to upstream `Anova.qml` and `Ancova.qml` with full Classic JASP parity.

.anova_shared_option_defs <- function(include_covariates = FALSE) {
  defs <- list(
    dependent = jaspNg::opt_var(default = ""),
    fixed_factors = jaspNg::opt_vars(default = character(0), min_levels = 2L),
    random_factors = jaspNg::opt_vars(default = character(0), min_levels = 2L),
    wls_weights = jaspNg::opt_var(
      default = "",
      min_numeric_levels = if (isTRUE(include_covariates)) 2L else NULL
    ),
    model_terms = jaspNg::opt_list(default = list()),
    components = jaspNg::opt_list(default = list()),
    sum_of_squares = jaspNg::opt_enum(
      choices = c("type1", "type2", "type3"),
      default = "type3"
    ),

    # Display
    descriptives = jaspNg::opt_bool(default = FALSE),
    effect_size_estimates = jaspNg::opt_bool(default = FALSE),
    effect_size_eta_squared = jaspNg::opt_bool(default = TRUE),
    effect_size_partial_eta_squared = jaspNg::opt_bool(default = FALSE),
    effect_size_omega_squared = jaspNg::opt_bool(default = FALSE),
    effect_size_partial_omega_squared = jaspNg::opt_bool(default = FALSE),
    effect_size_general_eta_squared = jaspNg::opt_bool(default = FALSE),
    effect_size_ci = jaspNg::opt_bool(default = FALSE),
    effect_size_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
    vovk_sellke = jaspNg::opt_bool(default = FALSE),

    # Assumptions
    homogeneity_tests = jaspNg::opt_bool(default = FALSE),
    homogeneity_correction_none = jaspNg::opt_bool(default = TRUE),
    homogeneity_correction_brown = jaspNg::opt_bool(default = FALSE),
    homogeneity_correction_welch = jaspNg::opt_bool(default = FALSE),
    qq_plot = jaspNg::opt_bool(default = FALSE),
    qq_plot_ci = jaspNg::opt_bool(default = FALSE),
    qq_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),

    # Contrasts
    contrasts = jaspNg::opt_list(default = list()),
    custom_contrasts = jaspNg::opt_list(default = list()),
    contrast_ci = jaspNg::opt_bool(default = FALSE),
    contrast_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
    contrast_effect_size = jaspNg::opt_bool(default = FALSE),

    # Post Hoc
    post_hoc_terms = jaspNg::opt_list(default = list()),
    post_hoc_available_terms = jaspNg::opt_list(default = list()),
    post_hoc_type_standard = jaspNg::opt_bool(default = TRUE),
    post_hoc_type_standard_effect_size = jaspNg::opt_bool(default = FALSE),
    post_hoc_type_standard_bootstrap = jaspNg::opt_bool(default = FALSE),
    post_hoc_type_standard_bootstrap_samples = jaspNg::opt_int(default = 1000L, min = 2L, max = 100000L),
    post_hoc_type_games = jaspNg::opt_bool(default = FALSE),
    post_hoc_type_dunnet = jaspNg::opt_bool(default = FALSE),
    post_hoc_type_dunn = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_tukey = jaspNg::opt_bool(default = TRUE),
    post_hoc_correction_scheffe = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_bonferroni = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_holm = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_sidak = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_fdr = jaspNg::opt_bool(default = FALSE),
    post_hoc_ci = jaspNg::opt_bool(default = FALSE),
    post_hoc_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
    post_hoc_significance_flag = jaspNg::opt_bool(default = FALSE),
    post_hoc_conditional_table = jaspNg::opt_bool(default = FALSE),
    post_hoc_letter_table = jaspNg::opt_bool(default = FALSE),
    post_hoc_letter_alpha = jaspNg::opt_number(default = 0.05, min = 0.0001, max = 0.9999),

    # Marginal Means
    marginal_mean_terms = jaspNg::opt_list(default = list()),
    marginal_mean_available_terms = jaspNg::opt_list(default = list()),
    marginal_mean_compared_to_zero = jaspNg::opt_bool(default = FALSE),
    marginal_mean_ci_correction = jaspNg::opt_enum(
      choices = c("none", "bonferroni", "sidak"),
      default = "none"
    ),
    marginal_mean_bootstrap = jaspNg::opt_bool(default = FALSE),
    marginal_mean_bootstrap_samples = jaspNg::opt_int(default = 1000L, min = 2L, max = 100000L),

    # Simple Main Effects
    simple_main_effect_available_factors = jaspNg::opt_list(default = list()),
    simple_main_effect_factor = jaspNg::opt_var(default = ""),
    simple_main_effect_moderator_factor_one = jaspNg::opt_var(default = ""),
    simple_main_effect_moderator_factor_two = jaspNg::opt_var(default = ""),
    simple_effect_size_estimates = jaspNg::opt_bool(default = FALSE),
    simple_effect_size_partial_eta_squared = jaspNg::opt_bool(default = FALSE),
    simple_effect_size_partial_omega_squared = jaspNg::opt_bool(default = TRUE),
    simple_effect_size_ci = jaspNg::opt_bool(default = FALSE),
    simple_effect_size_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),

    # Nonparametrics
    kruskal_wallis_available_factors = jaspNg::opt_list(default = list()),
    kruskal_wallis_factors = jaspNg::opt_vars(default = character(0)),
    kruskal_effect_size_estimates = jaspNg::opt_bool(default = FALSE),
    kruskal_epsilon = jaspNg::opt_bool(default = TRUE),
    kruskal_eta = jaspNg::opt_bool(default = FALSE),
    kruskal_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),

    # Plots
    descriptive_plot_available_factors = jaspNg::opt_list(default = list()),
    descriptive_plot_horizontal_axis = jaspNg::opt_var(default = ""),
    descriptive_plot_separate_lines = jaspNg::opt_var(default = ""),
    descriptive_plot_separate_plot = jaspNg::opt_var(default = ""),
    descriptive_plot_error_bar = jaspNg::opt_bool(default = FALSE),
    descriptive_plot_error_bar_type = jaspNg::opt_enum(choices = c("ci", "se"), default = "ci"),
    descriptive_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
    normalize_error_bars_descriptives = jaspNg::opt_bool(default = TRUE),

    bar_plot_variables = jaspNg::opt_list(default = list()),
    bar_plot_horizontal_axis = jaspNg::opt_var(default = ""),
    bar_plot_separate_plots = jaspNg::opt_var(default = ""),
    bar_plot_error_bars = jaspNg::opt_bool(default = FALSE),
    bar_plot_error_bar_type = jaspNg::opt_enum(choices = c("ci", "se"), default = "ci"),
    bar_plot_ci_interval = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
    bar_plot_horizontal_zero_fix = jaspNg::opt_bool(default = TRUE),

    rain_cloud_available_factors = jaspNg::opt_list(default = list()),
    rain_cloud_horizontal_axis = jaspNg::opt_var(default = ""),
    rain_cloud_separate_plots = jaspNg::opt_var(default = ""),
    rain_cloud_horizontal_display = jaspNg::opt_bool(default = FALSE),
    rain_cloud_y_axis_label = jaspNg::opt_string(default = ""),

    # Export to data
    residuals_saved_to_data = jaspNg::opt_bool(default = FALSE),
    residuals_saved_to_data_column = jaspNg::opt_string(default = ""),
    residuals_saved_to_data_type = jaspNg::opt_enum(
      choices = c("raw", "standardized", "studentized"),
      default = "raw"
    ),
    predictions_saved_to_data = jaspNg::opt_bool(default = FALSE),
    predictions_saved_to_data_column = jaspNg::opt_string(default = ""),

    # Order restrictions / UI layout passthroughs
    restricted_models = jaspNg::opt_list(default = list()),
    restricted_available_coefficients = jaspNg::opt_bool(default = FALSE),
    restricted_bootstrap = jaspNg::opt_bool(default = FALSE),
    restricted_bootstrap_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
    restricted_bootstrap_samples = jaspNg::opt_int(default = 1000L, min = 2L, max = 100000L),
    restricted_heterogeneity_correction = jaspNg::opt_string(default = "none"),
    restricted_informed_hypothesis_test_for_all_models = jaspNg::opt_bool(default = FALSE),
    restricted_intercept_inclusion = jaspNg::opt_bool(default = FALSE),
    restricted_marginal_mean_for_all_models = jaspNg::opt_bool(default = FALSE),
    restricted_marginal_mean_terms = jaspNg::opt_list(default = list()),
    restricted_model_terms = jaspNg::opt_list(default = list()),
    restricted_model_comparison = jaspNg::opt_string(default = "complement"),
    restricted_model_comparison_coefficients = jaspNg::opt_bool(default = FALSE),
    restricted_model_comparison_coefficients_highlight = jaspNg::opt_bool(default = TRUE),
    restricted_model_comparison_matrix = jaspNg::opt_bool(default = FALSE),
    restricted_model_comparison_reference = jaspNg::opt_string(default = "Model 1"),
    restricted_model_comparison_weights = jaspNg::opt_bool(default = TRUE),
    restricted_model_summary_for_all_models = jaspNg::opt_bool(default = FALSE),
    informed_hypothesis_test = jaspNg::opt_bool(default = FALSE),
    marginal_mean = jaspNg::opt_bool(default = FALSE),
    summary = jaspNg::opt_bool(default = FALSE),
    syntax = jaspNg::opt_string(default = ""),

    plot_width = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
    plot_height = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L),
    plot_width_descriptives_plot_legend = jaspNg::opt_int(default = 430L, min = 50L, max = 4000L),
    plot_height_descriptives_plot_legend = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L),
    plot_width_descriptives_plot_no_legend = jaspNg::opt_int(default = 350L, min = 50L, max = 4000L),
    plot_height_descriptives_plot_no_legend = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L),
    plot_width_qq_plot = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L, alias = "plotWidthQQPlot"),
    plot_height_qq_plot = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L, alias = "plotHeightQQPlot")
  )
  if (isTRUE(include_covariates)) {
    defs$covariates <- jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L)
    defs$factor_covariate_independence_check <- jaspNg::opt_bool(default = FALSE)
  }
  do.call(jaspNg::jasp_options, defs)
}

AnovaOptions <- .anova_shared_option_defs(include_covariates = FALSE)
AncovaOptions <- .anova_shared_option_defs(include_covariates = TRUE)

# ---- Pure computation helpers & CAS steps ----

.anova_build_contrast_matrix <- function(lvls, contrast_type) {
  n_lvl <- length(lvls)
  if (n_lvl < 2L) return(NULL)
  contr <- switch(
    contrast_type,
    deviation = {
      m <- matrix(-1 / n_lvl, nrow = n_lvl, ncol = n_lvl - 1L)
      for (i in 2:n_lvl) m[i, i - 1L] <- (n_lvl - 1) / n_lvl
      m
    },
    simple = {
      m <- matrix(0, nrow = n_lvl, ncol = n_lvl - 1L)
      for (i in seq_len(n_lvl - 1L)) {
        m[1L, i] <- -1
        m[i + 1L, i] <- 1
      }
      m
    },
    Helmert = {
      m <- stats::contr.helmert(lvls)
      m <- apply(m, 2L, function(x) x / max(abs(x)))
      matrix(rev(m), ncol = ncol(m), nrow = nrow(m))
    },
    repeated = {
      m <- matrix(0, nrow = n_lvl, ncol = n_lvl - 1L)
      for (i in seq_len(n_lvl - 1L)) {
        m[i, i] <- 1
        m[i + 1L, i] <- -1
      }
      m
    },
    difference = {
      m <- stats::contr.helmert(lvls)
      apply(m, 2L, function(x) x / max(abs(x)))
    },
    polynomial = stats::contr.poly(lvls),
    NULL
  )
  if (is.null(contr)) return(NULL)
  contr <- as.matrix(contr)
  # Column labels matching Classic JASP `.anovaContrastCases`
  c_names <- switch(
    contrast_type,
    simple = paste(lvls[-1L], "-", lvls[1L]),
    repeated = paste(lvls[-n_lvl], "-", lvls[-1L]),
    deviation = paste(lvls[-1L], "- grand mean"),
    Helmert = vapply(seq_len(n_lvl - 1L), function(i) {
      paste(lvls[i], "-", paste(lvls[(i + 1L):n_lvl], collapse = ", "))
    }, character(1L)),
    difference = vapply(seq_len(n_lvl - 1L), function(i) {
      paste(lvls[i + 1L], "-", paste(lvls[seq_len(i)], collapse = ", "))
    }, character(1L)),
    polynomial = {
      poly_names <- c("linear", "quadratic", "cubic", "quartic", "quintic")
      vapply(seq_len(ncol(contr)), function(i) {
        if (i <= length(poly_names)) poly_names[i] else paste0("degree ", i)
      }, character(1L))
    },
    paste0("Contrast ", seq_len(ncol(contr)))
  )
  colnames(contr) <- c_names
  rownames(contr) <- lvls
  contr
}

.anova_reorder_terms <- function(term_comps) {
  ord <- vapply(term_comps, length, integer(1L))
  term_comps[order(ord)]
}

.anova_fit_lm <- function(df, dep_col, term_comps, wls_col = NULL) {
  old_contr <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(old_contr), add = TRUE)
  rhs <- paste(vapply(term_comps, .term_formula_str, character(1L)), collapse = " + ")
  form <- stats::as.formula(paste(.bt(dep_col), "~", rhs))
  if (!is.null(wls_col) && nzchar(wls_col) && wls_col %in% names(df)) {
    w_vec <- as.numeric(df[[wls_col]])
    stats::lm(form, data = df, weights = w_vec)
  } else {
    stats::lm(form, data = df)
  }
}

.anova_lm_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df, dep_col, term_comps, wls_col = "") {
    fit <- .anova_fit_lm(df, dep_col, term_comps, wls_col = wls_col)
    .anova_strip_formula_envs(jaspNg::jasp_strip_model_env(fit))
  }

.anova_rescale_lm <- function(fit, s) {
  fit_s <- fit
  fit_s$coefficients  <- fit$coefficients / s
  fit_s$residuals     <- fit$residuals / s
  fit_s$effects       <- fit$effects / s
  fit_s$fitted.values <- fit$fitted.values / s
  if (is.data.frame(fit$model) && ncol(fit$model) >= 1L) {
    fit_s$model[[1L]] <- fit$model[[1L]] / s
  }
  fit_s
}

.anova_compute_anova_obj <- function(fit, sum_of_squares) {
  if (is.null(fit$df.residual) || fit$df.residual <= 0L) {
    jaspNg::jasp_validation_error(
      "Residual degrees of freedom is 0 (no observations remain after fitting model parameters). Remove model terms or use factors with fewer levels."
    )
  }
  y_raw <- as.numeric(fit$model[[1L]])
  y_spread <- max(abs(y_raw - mean(y_raw)))
  if (!is.finite(y_spread) || y_spread == 0) {
    jaspNg::jasp_validation_error("The dependent variable has zero variance (all observations are identical).")
  }
  res_max <- max(abs(stats::residuals(fit)))
  if (!is.finite(res_max) || res_max <= 10 * .Machine$double.eps * max(abs(y_raw), y_spread)) {
    jaspNg::jasp_validation_error("Residual sum of squares is 0 (the model fits the data with zero residual variance).")
  }

  s <- if (y_spread < 1e-3 || y_spread > 1e3) y_spread else 1.0
  fit_use <- if (s != 1.0) .anova_rescale_lm(fit, s) else fit

  if (identical(sum_of_squares, "type1")) {
    res <- stats::anova(fit_use)
  } else if (identical(sum_of_squares, "type2")) {
    res <- tryCatch(
      car::Anova(fit_use, type = 2),
      error = function(e) jaspNg::jasp_validation_error(conditionMessage(e))
    )
    res <- res[res[["Df"]] > 0, , drop = FALSE]
    res[["Mean Sq"]] <- res[["Sum Sq"]] / res[["Df"]]
  } else {
    if (anyNA(stats::coef(fit_use))) {
      jaspNg::jasp_validation_error(
        "Your design contains empty cells. Please try a different type of sum of squares or remove an interaction effect from the model."
      )
    }
    res <- tryCatch(
      car::Anova(fit_use, type = 3, singular.ok = FALSE),
      error = function(e) jaspNg::jasp_validation_error(conditionMessage(e))
    )
    res <- res[-1L, , drop = FALSE]
    res[["Mean Sq"]] <- res[["Sum Sq"]] / res[["Df"]]
  }

  if (s != 1.0) {
    res[["Sum Sq"]]  <- res[["Sum Sq"]] * s * s
    res[["Mean Sq"]] <- res[["Mean Sq"]] * s * s
  }
  res
}

.anova_table_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, term_comps, sum_of_squares) {
    res <- .anova_compute_anova_obj(fit, sum_of_squares)
    rn_canon <- vapply(rownames(res), .term_key_canon, character(1L))
    want_canon <- c(vapply(term_comps, function(c) .term_key_canon(paste(c, collapse = ":")), character(1L)), "Residuals")
    idx <- match(want_canon, rn_canon)
    keep <- !is.na(idx)
    res_ord <- as.data.frame(res[idx[keep], , drop = FALSE])
    list(
      anova_obj      = res,
      res_ord        = res_ord,
      keep_pos       = which(keep),
      res_ms         = as.numeric(res_ord["Residuals", "Mean Sq"]),
      res_df         = as.numeric(res_ord["Residuals", "Df"]),
      raw_residuals  = as.numeric(stats::residuals(fit)),
      std_residuals  = tryCatch(as.numeric(stats::rstandard(fit)), error = function(e) as.numeric(scale(stats::residuals(fit)))),
      stud_residuals = tryCatch(as.numeric(stats::rstudent(fit)), error = function(e) as.numeric(scale(stats::residuals(fit)))),
      fitted         = as.numeric(stats::fitted(fit))
    )
  }

.anova_effect_sizes_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(anova_obj, ci_level) {
    list(
      eta_df  = tryCatch(suppressMessages(effectsize::eta_squared(anova_obj, ci = ci_level, alternative = "two.sided", partial = FALSE)), error = function(e) NULL),
      peta_df = tryCatch(suppressMessages(effectsize::eta_squared(anova_obj, ci = ci_level, alternative = "two.sided", partial = TRUE)), error = function(e) NULL),
      omg_df  = tryCatch(suppressMessages(effectsize::omega_squared(anova_obj, ci = ci_level, alternative = "two.sided", partial = FALSE)), error = function(e) NULL),
      pomg_df = tryCatch(suppressMessages(effectsize::omega_squared(anova_obj, ci = ci_level, alternative = "two.sided", partial = TRUE)), error = function(e) NULL)
    )
  }

.anova_levene_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, df_facs, fixed_factors) {
    inter <- paste(vapply(fixed_factors, .bt, character(1L)), collapse = ":")
    lev_df <- df_facs
    abs_r <- abs(stats::residuals(fit))
    sc <- max(abs_r)
    if (!is.finite(sc) || sc == 0) {
      return(list(f_val = NaN, df1 = NA_real_, df2 = NA_real_, p = NaN, mpr = NA_real_))
    }
    lev_df$.jasp_abs_res <- abs_r / sc
    lv_fit <- summary(stats::aov(stats::as.formula(paste(".jasp_abs_res ~", inter)), data = lev_df))[[1L]]
    p_lv <- as.numeric(lv_fit[["Pr(>F)"]][1L])
    list(
      f_val = as.numeric(lv_fit[["F value"]][1L]),
      df1   = as.numeric(lv_fit[["Df"]][1L]),
      df2   = as.numeric(lv_fit[["Df"]][2L]),
      p     = p_lv,
      mpr   = .vovk_sellke_mpr_a(p_lv)
    )
  }

.anova_brown_forsythe_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, dep_col, factor_col) {
    dat <- fit$model
    yv <- as.numeric(dat[[dep_col]])
    ys <- max(abs(yv - mean(yv)))
    if (is.finite(ys) && ys > 0) dat[[dep_col]] <- (yv - mean(yv)) / ys
    one_form <- stats::as.formula(paste(.bt(dep_col), "~", .bt(factor_col)))
    bf <- tryCatch(onewaytests::bf.test(one_form, data = dat, verbose = FALSE), error = function(e) NULL)
    if (is.null(bf)) return(NULL)
    list(
      df1   = as.numeric(bf$parameter[1L]),
      df2   = as.numeric(bf$parameter[2L]),
      f_val = as.numeric(bf$statistic),
      p     = as.numeric(bf$p.value)
    )
  }

.anova_welch_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, dep_col, factor_col) {
    dat <- fit$model
    yv <- as.numeric(dat[[dep_col]])
    ys <- max(abs(yv - mean(yv)))
    if (is.finite(ys) && ys > 0) dat[[dep_col]] <- (yv - mean(yv)) / ys
    one_form <- stats::as.formula(paste(.bt(dep_col), "~", .bt(factor_col)))
    wt <- tryCatch(stats::oneway.test(one_form, data = dat, var.equal = FALSE), error = function(e) NULL)
    if (is.null(wt)) return(NULL)
    list(
      df1   = as.numeric(wt$parameter[1L]),
      df2   = as.numeric(wt$parameter[2L]),
      f_val = as.numeric(wt$statistic),
      p     = as.numeric(wt$p.value)
    )
  }

.anova_independence_cov_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_sub, cov_col, f_terms, sum_of_squares, wls_col) {
    c_fit <- .anova_fit_lm(df_sub, cov_col, f_terms, wls_col = wls_col)
    res <- .anova_compute_anova_obj(c_fit, sum_of_squares)
    rn_canon <- vapply(rownames(res), .term_key_canon, character(1L))
    want_canon <- c(vapply(f_terms, function(c) .term_key_canon(paste(c, collapse = ":")), character(1L)), "Residuals")
    idx <- match(want_canon, rn_canon)
    keep <- !is.na(idx)
    res_ord <- as.data.frame(res[idx[keep], , drop = FALSE])
    list(
      keep_pos = which(keep),
      sum_sq   = as.numeric(res_ord[["Sum Sq"]]),
      df       = as.integer(res_ord[["Df"]]),
      mean_sq  = as.numeric(res_ord[["Mean Sq"]]),
      f_val    = as.numeric(res_ord[["F value"]]),
      p        = as.numeric(res_ord[["Pr(>F)"]])
    )
  }

.anova_normalize_contrast_coefs <- function(clist) {
  lapply(clist, function(coefs) {
    sc <- sum(abs(coefs)) / 2
    if (is.finite(sc) && sc > 0) coefs / sc else coefs
  })
}

.anova_contrast_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, lvls, v, ct) {
    cmat <- .anova_build_contrast_matrix(lvls, ct)
    if (is.null(cmat)) return(NULL)
    em <- suppressMessages(emmeans::emmeans(fit, stats::as.formula(paste("~", .bt(v)), env = baseenv())))
    clist <- lapply(seq_len(ncol(cmat)), function(j) as.numeric(cmat[, j]))
    names(clist) <- colnames(cmat)
    ct_obj <- emmeans::contrast(em, method = clist)
    list(
      em        = .anova_strip_formula_envs(em),
      ct_obj    = .anova_strip_formula_envs(ct_obj),
      clist     = clist,
      res_sigma = stats::sigma(fit),
      res_edf   = stats::df.residual(fit)
    )
  }

.anova_mm_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, vars) {
    form <- stats::as.formula(paste("~", paste(vapply(vars, .bt, character(1L)), collapse = ":")), env = baseenv())
    em <- suppressMessages(emmeans::emmeans(fit, form))
    .anova_strip_formula_envs(em)
  }

.anova_ph_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, vars) {
    form <- stats::as.formula(paste("~", paste(vapply(vars, .bt, character(1L)), collapse = ":")), env = baseenv())
    em <- suppressMessages(emmeans::emmeans(fit, form))
    pw <- suppressMessages(emmeans::contrast(em, method = "pairwise"))
    clean_ab <- .emmeans_pairwise_labels(em, pw, vars)
    list(
      em        = .anova_strip_formula_envs(em),
      pw        = .anova_strip_formula_envs(pw),
      clean_ab  = clean_ab,
      res_sigma = stats::sigma(fit),
      res_edf   = stats::df.residual(fit)
    )
  }

.anova_dunnett_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(em, vars) {
    dn_obj <- tryCatch(emmeans::contrast(em, method = "trt.vs.ctrl"), error = function(e) NULL)
    if (is.null(dn_obj)) return(NULL)
    dn_lbls <- .emmeans_dunnett_labels(em, dn_obj, vars)
    list(
      dn_obj  = .anova_strip_formula_envs(dn_obj),
      dn_lbls = dn_lbls
    )
  }

.anova_games_howell_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, g) {
    g <- as.factor(g)
    y <- as.numeric(y)
    lvls <- levels(g)
    k <- length(lvls)
    if (k < 2L) return(NULL)
    games_rows <- list()
    for (i in seq_len(k - 1L)) {
      for (j in (i + 1L):k) {
        yi <- y[g == lvls[i]]; yj <- y[g == lvls[j]]
        ni <- length(yi); nj <- length(yj)
        if (ni < 2L || nj < 2L) next
        mi <- mean(yi); mj <- mean(yj)
        vi <- stats::var(yi); vj <- stats::var(yj)
        se_ij <- sqrt(vi / ni + vj / nj)
        diff_ij <- mi - mj
        df_ij <- (vi / ni + vj / nj)^2 / ((vi / ni)^2 / (ni - 1) + (vj / nj)^2 / (nj - 1))
        t_ij <- if (se_ij > 0) diff_ij / se_ij else NA_real_
        q_ij <- abs(t_ij) * sqrt(2)
        p_ij <- if (is.finite(q_ij)) stats::ptukey(q_ij, nmeans = k, df = df_ij, lower.tail = FALSE) else NA_real_
        games_rows[[length(games_rows) + 1L]] <- list(
          contrast_a = lvls[i],
          contrast_b = lvls[j],
          estimate   = diff_ij,
          se         = se_ij,
          df         = df_ij,
          t_ratio    = t_ij,
          p_tukey    = p_ij
        )
      }
    }
    games_rows
  }

.anova_simple_effects_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df, dep_col, term_comps, sum_of_squares, wls_col,
           full_ms, full_df, simple_factor, mod1, mod2) {
    mods <- c(mod1, if (nzchar(mod2)) mod2)
    lvls_list <- lapply(mods, function(m) jaspNg::jasp_factor_levels(df[[m]], observed_only = TRUE))
    names(lvls_list) <- mods
    grid <- do.call(expand.grid, c(rev(lvls_list), list(stringsAsFactors = FALSE)))
    grid <- grid[, rev(seq_len(ncol(grid))), drop = FALSE]
    names(grid) <- mods

    # Drop any model term containing a moderator factor
    red_terms <- Filter(function(comps) !any(comps %in% mods), term_comps)
    if (length(red_terms) == 0L) red_terms <- list(simple_factor)

    rows <- vector("list", nrow(grid))
    for (r in seq_len(nrow(grid))) {
      mask <- rep(TRUE, nrow(df))
      row_obj <- list(mod1 = as.character(grid[[1L]][r]))
      if (length(mods) == 2L) row_obj$mod2 <- as.character(grid[[2L]][r])
      for (m in mods) mask <- mask & (as.character(df[[m]]) == as.character(grid[[m]][r]))
      sub_df <- droplevels(df[mask, , drop = FALSE])
      if (nrow(sub_df) < 2L || nlevels(as.factor(sub_df[[simple_factor]])) < 2L) {
        row_obj$sum_sq <- NA_real_; row_obj$df <- NA_real_; row_obj$mean_sq <- NA_real_
        row_obj$f_val <- NA_real_; row_obj$p <- NA_real_
        row_obj$partial_eta <- NA_real_; row_obj$partial_omega <- NA_real_
      } else {
        sfit <- .anova_fit_lm(sub_df, dep_col, red_terms, wls_col = wls_col)
        stab <- tryCatch(.anova_compute_anova_obj(sfit, sum_of_squares), error = function(e) NULL)
        if (is.null(stab)) {
          row_obj$sum_sq <- NA_real_; row_obj$df <- NA_real_; row_obj$mean_sq <- NA_real_
          row_obj$f_val <- NA_real_; row_obj$p <- NA_real_
          row_obj$partial_eta <- NA_real_; row_obj$partial_omega <- NA_real_
          rows[[r]] <- row_obj
          next
        }
        rn_c <- vapply(rownames(stab), .term_key_canon, character(1L))
        k <- match(.term_key_canon(simple_factor), rn_c)
        ss <- as.numeric(stab[k, "Sum Sq"])
        d1 <- as.numeric(stab[k, "Df"])
        ms <- as.numeric(stab[k, "Mean Sq"])
        fv <- ms / full_ms
        pv <- stats::pf(fv, d1, full_df, lower.tail = FALSE)
        row_obj$sum_sq <- ss
        row_obj$df <- d1
        row_obj$mean_sq <- ms
        row_obj$f_val <- fv
        row_obj$p <- pv
        row_obj$partial_eta <- (fv * d1) / (fv * d1 + full_df)
        row_obj$partial_omega <- max((d1 * (fv - 1)) / (d1 * (fv - 1) + full_df + d1 + 1), 0)
      }
      rows[[r]] <- row_obj
    }
    rows
  }

.anova_kruskal_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, g, fac) {
    y <- as.numeric(y)
    g <- droplevels(as.factor(g))
    n <- length(y)
    kt <- stats::kruskal.test(y ~ g)
    H <- as.numeric(kt$statistic)
    df_k <- as.integer(kt$parameter)
    k <- nlevels(g)
    list(
      factor     = fac,
      statistic  = H,
      df         = df_k,
      p          = as.numeric(kt$p.value),
      epsilon_sq = H / ((n^2 - 1) / (n + 1)),
      eta_sq     = max((H - k + 1) / (n - k), 0)
    )
  }

.anova_kw_eps_boot_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(y, g, ci_level) {
    y <- as.numeric(y)
    g <- droplevels(as.factor(g))
    tryCatch(
      {
        obj <- jaspNg::jasp_with_seed(
          1L,
          suppressMessages(effectsize::rank_epsilon_squared(
            y, g, ci = ci_level, alternative = "two.sided", iterations = 1000L
          ))
        )
        list(
          est = as.numeric(obj$rank_epsilon_squared[1L]),
          lo  = as.numeric(obj$CI_low[1L]),
          hi  = as.numeric(obj$CI_high[1L])
        )
      },
      error = function(e) NULL
    )
  }

.anova_kw_eta_boot_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(y, g, ci_level) {
    y <- as.numeric(y)
    g <- droplevels(as.factor(g))
    tryCatch(
      {
        obj <- jaspNg::jasp_with_seed(
          1L,
          suppressMessages(effectsize::rank_eta_squared(
            y, g, ci = ci_level, alternative = "two.sided", iterations = 1000L
          ))
        )
        list(
          est = as.numeric(obj$rank_eta_squared[1L]),
          lo  = as.numeric(obj$CI_low[1L]),
          hi  = as.numeric(obj$CI_high[1L])
        )
      },
      error = function(e) NULL
    )
  }

.anova_dunn_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, g, fac) {
    y <- as.numeric(y)
    g <- droplevels(as.factor(g))
    lvls <- levels(g)
    n_lvls <- length(lvls)
    if (n_lvls < 2L) return(NULL)
    n_per <- as.numeric(table(g))
    big_n <- sum(n_per)
    full_ranks <- rank(y)
    mean_r <- vapply(lvls, function(lv) mean(full_ranks[g == lv]), numeric(1L))
    tab <- table(full_ranks)
    ties <- tab[tab > 1L]
    n_ties <- if (length(ties) > 0L) sum(ties^3 - ties) else 0.0

    rows <- list()
    p_all <- numeric(0)
    for (i in seq_len(n_lvls - 1L)) {
      for (j in (i + 1L):n_lvls) {
        sigma_ab <- sqrt(((big_n * (big_n + 1)) / 12 - n_ties / (12 * (big_n - 1))) *
                         (1 / n_per[i] + 1 / n_per[j]))
        z_ab <- if (is.finite(sigma_ab) && sigma_ab > 0) (mean_r[i] - mean_r[j]) / sigma_ab else NA_real_
        p_ab <- if (is.finite(z_ab)) 2 * stats::pnorm(abs(z_ab), lower.tail = FALSE) else NA_real_
        yi <- y[g == lvls[i]]
        yj <- y[g == lvls[j]]
        u_stat <- suppressWarnings(stats::wilcox.test(yi, yj)$statistic)
        rbs <- as.numeric((2 * u_stat) / (n_per[i] * n_per[j]) - 1)
        p_all <- c(p_all, p_ab)
        rows[[length(rows) + 1L]] <- list(
          comparison = paste0(lvls[i], " - ", lvls[j]),
          z          = as.numeric(z_ab),
          w_i        = as.numeric(mean_r[i]),
          w_j        = as.numeric(mean_r[j]),
          rbs        = rbs,
          p          = as.numeric(p_ab)
        )
      }
    }
    p_bonf <- stats::p.adjust(p_all, method = "bonferroni")
    p_holm <- stats::p.adjust(p_all, method = "holm")
    for (idx in seq_along(rows)) {
      rows[[idx]]$p_bonf <- as.numeric(p_bonf[idx])
      rows[[idx]]$p_holm <- as.numeric(p_holm[idx])
    }
    list(factor = fac, rows = rows)
  }

.run_anova_ancova <- function(data, opts, is_ancova = FALSE) {
  report <- jaspNg::jasp_report()
  analysis_label <- if (is_ancova) "ANCOVA" else "ANOVA"
  covs <- if (is_ancova) opts$covariates else character(0)

  if (!nzchar(opts$dependent) || (length(opts$fixed_factors) == 0L && length(covs) == 0L)) {
    report$callout(
      id = "hint",
      content = sprintf("Assign a Dependent Variable and at least one Fixed Factor to run %s.", analysis_label),
      level = "info",
      title = analysis_label
    )
    return(report)
  }

  terms_parsed <- .parse_model_terms(opts$model_terms, default_factors = opts$fixed_factors, default_covs = covs)
  term_comps <- .anova_reorder_terms(lapply(terms_parsed, `[[`, "components"))
  if (length(term_comps) == 0L) {
    jaspNg::jasp_validation_error("At least one model term is required.")
  }

  dep_col <- opts$dependent
  dep_disp <- data$display_name(dep_col)
  wls_col <- if (nzchar(opts$wls_weights)) opts$wls_weights else ""

  req_cols <- unique(c(dep_col, opts$fixed_factors, covs, if (nzchar(wls_col)) wls_col))
  raw_df <- data$select(req_cols)$to_data_frame()
  raw_rids <- tryCatch(as.integer(data$row_ids()), error = function(e) seq_len(nrow(raw_df)))

  df <- raw_df
  ok <- rep(TRUE, nrow(df))
  df[[dep_col]] <- as.numeric(df[[dep_col]])
  ok <- ok & is.finite(df[[dep_col]])
  for (cv in covs) {
    df[[cv]] <- as.numeric(df[[cv]])
    ok <- ok & is.finite(df[[cv]])
  }
  if (nzchar(wls_col)) {
    df[[wls_col]] <- as.numeric(df[[wls_col]])
    ok <- ok & is.finite(df[[wls_col]]) & df[[wls_col]] > 0
  }
  for (fv in opts$fixed_factors) {
    df[[fv]] <- as.factor(df[[fv]])
    ok <- ok & !is.na(df[[fv]])
  }
  df_clean <- droplevels(df[ok, , drop = FALSE])
  rids_clean <- raw_rids[ok]

  if (nrow(df_clean) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete observations to fit the model.")
  }

  want_brown <- !is_ancova && isTRUE(opts$homogeneity_correction_brown)
  want_welch <- !is_ancova && isTRUE(opts$homogeneity_correction_welch)
  want_none  <- isTRUE(opts$homogeneity_correction_none) || (!want_brown && !want_welch)
  if ((want_brown || want_welch) && length(term_comps) > 1L) {
    jaspNg::jasp_validation_error("The Brown-Forsythe and Welch corrections are only available for one-way ANOVA.")
  }

  term_labels <- vapply(term_comps, function(c) .term_display_str(c, data), character(1L))
  es_ci_lvl <- .norm_ci_a(opts$effect_size_ci_level)

  lm_fit <- .anova_lm_fit_step(
    df         = df_clean,
    dep_col    = dep_col,
    term_comps = term_comps,
    wls_col    = wls_col
  )

  core <- .anova_table_step(
    fit            = lm_fit,
    term_comps     = term_comps,
    sum_of_squares = opts$sum_of_squares
  )

  es_res <- if (isTRUE(opts$effect_size_estimates)) {
    .anova_effect_sizes_step(anova_obj = core$anova_obj, ci_level = es_ci_lvl)
  } else NULL

  want_labels <- c(term_labels, "Residuals")
  lbls <- want_labels[core$keep_pos]
  res_ord <- core$res_ord
  rn_ord <- rownames(res_ord)
  ss_res <- as.numeric(res_ord["Residuals", "Sum Sq"])

  es_lookup <- function(es_df, param_rn) {
    if (is.null(es_df) || nrow(es_df) == 0L) return(c(NA_real_, NA_real_, NA_real_))
    p_canon <- vapply(as.character(es_df$Parameter), .term_key_canon, character(1L))
    k <- match(.term_key_canon(param_rn), p_canon)
    if (is.na(k)) return(c(NA_real_, NA_real_, NA_real_))
    c(as.numeric(es_df[[2L]][k]), as.numeric(es_df$CI_low[k]), as.numeric(es_df$CI_high[k]))
  }

  build_rows <- function(df_tab, corr_name) {
    out <- vector("list", nrow(df_tab))
    for (i in seq_len(nrow(df_tab))) {
      is_res <- identical(lbls[i], "Residuals")
      p_val <- if (is_res) NA_real_ else as.numeric(df_tab[i, "Pr(>F)"])
      e1 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else es_lookup(es_res$eta_df, rn_ord[i])
      e2 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else es_lookup(es_res$peta_df, rn_ord[i])
      o1 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else es_lookup(es_res$omg_df, rn_ord[i])
      o2 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else es_lookup(es_res$pomg_df, rn_ord[i])
      ss_i <- as.numeric(df_tab[i, "Sum Sq"])
      ges_i <- if (is_res) NA_real_ else ss_i / (ss_i + ss_res)
      out[[i]] <- list(
        correction       = if (i == 1L) corr_name else "",
        cases            = lbls[i],
        sum_sq           = ss_i,
        df               = as.numeric(df_tab[i, "Df"]),
        mean_sq          = as.numeric(df_tab[i, "Mean Sq"]),
        f_val            = if (is_res) NA_real_ else as.numeric(df_tab[i, "F value"]),
        p                = p_val,
        mpr              = if (is_res) NA_real_ else .vovk_sellke_mpr_a(p_val),
        eta              = e1[1L],
        eta_lo           = e1[2L],
        eta_hi           = e1[3L],
        partial_eta      = e2[1L],
        partial_eta_lo   = e2[2L],
        partial_eta_hi   = e2[3L],
        omega            = if (is.finite(o1[1L])) max(o1[1L], 0) else NA_real_,
        omega_lo         = o1[2L],
        omega_hi         = o1[3L],
        partial_omega    = if (is.finite(o2[1L])) max(o2[1L], 0) else NA_real_,
        partial_omega_lo = o2[2L],
        partial_omega_hi = o2[3L],
        gen_eta          = ges_i
      )
    }
    out
  }

  all_rows <- list()
  if (isTRUE(want_none)) {
    all_rows <- c(all_rows, build_rows(res_ord, "None"))
  }
  if (length(term_comps) == 1L && length(term_comps[[1L]]) == 1L) {
    one_fac <- term_comps[[1L]]
    if (isTRUE(want_brown)) {
      bf <- .anova_brown_forsythe_step(fit = lm_fit, dep_col = dep_col, factor_col = one_fac)
      if (!is.null(bf)) {
        bf_df <- res_ord
        bf_df[1L, "Df"] <- bf$df1
        bf_df[1L, "F value"] <- bf$f_val
        bf_df[1L, "Pr(>F)"] <- bf$p
        bf_df[nrow(bf_df), "Df"] <- bf$df2
        bf_df[["Mean Sq"]] <- bf_df[["Sum Sq"]] / bf_df[["Df"]]
        all_rows <- c(all_rows, build_rows(bf_df, "Brown-Forsythe"))
      }
    }
    if (isTRUE(want_welch)) {
      wt <- .anova_welch_step(fit = lm_fit, dep_col = dep_col, factor_col = one_fac)
      if (!is.null(wt)) {
        wt_df <- res_ord
        wt_df[1L, "Df"] <- wt$df1
        wt_df[1L, "F value"] <- wt$f_val
        wt_df[1L, "Pr(>F)"] <- wt$p
        wt_df[nrow(wt_df), "Df"] <- wt$df2
        wt_df[["Mean Sq"]] <- wt_df[["Sum Sq"]] / wt_df[["Df"]]
        all_rows <- c(all_rows, build_rows(wt_df, "Welch"))
      }
    }
  }

  # 1. Main ANOVA / ANCOVA table
  show_corr <- !is_ancova && (want_brown || want_welch)
  cols <- list()
  if (show_corr) cols <- c(cols, list(jaspNg::jasp_col("correction", "Homogeneity Correction", "string")))
  cols <- c(cols, list(
    jaspNg::jasp_col("cases", "Cases", "string"),
    jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
    jaspNg::jasp_col("df", "df", if (show_corr) "number" else "int"),
    jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
    jaspNg::jasp_col("f_val", "F", "number"),
    jaspNg::jasp_col("p", "p", "pvalue")
  ))
  if (isTRUE(opts$vovk_sellke)) {
    cols <- c(cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  }
  es_pct <- as.integer(round(es_ci_lvl * 100))
  if (isTRUE(opts$effect_size_estimates)) {
    if (isTRUE(opts$effect_size_eta_squared)) {
      cols <- c(cols, list(jaspNg::jasp_col("eta", "\u03B7\u00B2", "number")))
      if (isTRUE(opts$effect_size_ci)) {
        cols <- c(cols, list(
          jaspNg::jasp_col("eta_lo", sprintf("%d%% CI Lower (\u03B7\u00B2)", es_pct), "number"),
          jaspNg::jasp_col("eta_hi", sprintf("%d%% CI Upper (\u03B7\u00B2)", es_pct), "number")
        ))
      }
    }
    if (isTRUE(opts$effect_size_partial_eta_squared)) {
      cols <- c(cols, list(jaspNg::jasp_col("partial_eta", "\u03B7\u00B2\u209A", "number")))
      if (isTRUE(opts$effect_size_ci)) {
        cols <- c(cols, list(
          jaspNg::jasp_col("partial_eta_lo", sprintf("%d%% CI Lower (\u03B7\u00B2\u209A)", es_pct), "number"),
          jaspNg::jasp_col("partial_eta_hi", sprintf("%d%% CI Upper (\u03B7\u00B2\u209A)", es_pct), "number")
        ))
      }
    }
    if (isTRUE(opts$effect_size_omega_squared)) {
      cols <- c(cols, list(jaspNg::jasp_col("omega", "\u03C9\u00B2", "number")))
      if (isTRUE(opts$effect_size_ci)) {
        cols <- c(cols, list(
          jaspNg::jasp_col("omega_lo", sprintf("%d%% CI Lower (\u03C9\u00B2)", es_pct), "number"),
          jaspNg::jasp_col("omega_hi", sprintf("%d%% CI Upper (\u03C9\u00B2)", es_pct), "number")
        ))
      }
    }
    if (isTRUE(opts$effect_size_partial_omega_squared)) {
      cols <- c(cols, list(jaspNg::jasp_col("partial_omega", "\u03C9\u00B2\u209A", "number")))
      if (isTRUE(opts$effect_size_ci)) {
        cols <- c(cols, list(
          jaspNg::jasp_col("partial_omega_lo", sprintf("%d%% CI Lower (\u03C9\u00B2\u209A)", es_pct), "number"),
          jaspNg::jasp_col("partial_omega_hi", sprintf("%d%% CI Upper (\u03C9\u00B2\u209A)", es_pct), "number")
        ))
      }
    }
    if (isTRUE(opts$effect_size_general_eta_squared)) {
      cols <- c(cols, list(jaspNg::jasp_col("gen_eta", "\u03B7\u00B2G", "number")))
    }
  }

  keep_keys <- vapply(cols, `[[`, character(1L), "key")
  anova_rows <- lapply(all_rows, function(r) r[keep_keys])
  ss_roman <- switch(opts$sum_of_squares, type1 = "I", type2 = "II", "III")
  report$table(
    "anova",
    sprintf("%s - %s", analysis_label, dep_disp),
    columns = cols,
    rows = anova_rows,
    footnotes = .make_fn_a(sprintf("Type %s Sum of Squares", ss_roman))
  )

  # 2. Descriptives
  if (isTRUE(opts$descriptives) && length(opts$fixed_factors) > 0L) {
    d_rows <- .descriptives_grouped_df(df_clean[[dep_col]], df_clean[, opts$fixed_factors, drop = FALSE])
    d_cols <- c(
      lapply(opts$fixed_factors, function(fn) jaspNg::jasp_col(fn, data$display_name(fn), "string")),
      list(
        jaspNg::jasp_col("n", "N", "int"),
        jaspNg::jasp_col("mean", "Mean", "number"),
        jaspNg::jasp_col("sd", "SD", "number"),
        jaspNg::jasp_col("se", "SE", "number"),
        jaspNg::jasp_col("cv", "Coefficient of variation", "number")
      )
    )
    d_keys <- vapply(d_cols, `[[`, character(1L), "key")
    report$table(
      "descriptives",
      sprintf("Descriptives - %s", dep_disp),
      columns = d_cols,
      rows = lapply(d_rows, function(r) r[d_keys])
    )
  }

  # 3. Assumptions: Levene's test & Factor-Covariate Independence Check
  if (isTRUE(opts$homogeneity_tests) && length(opts$fixed_factors) > 0L) {
    lv_row <- .anova_levene_step(
      fit           = lm_fit,
      df_facs       = df_clean[, opts$fixed_factors, drop = FALSE],
      fixed_factors = opts$fixed_factors
    )
    lv_cols <- list(
      jaspNg::jasp_col("f_val", "F", "number"),
      jaspNg::jasp_col("df1", "df1", "number"),
      jaspNg::jasp_col("df2", "df2", "number"),
      jaspNg::jasp_col("p", "p", "pvalue")
    )
    if (isTRUE(opts$vovk_sellke)) {
      lv_cols <- c(lv_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
    } else {
      lv_row$mpr <- NULL
    }
    report$table(
      "assumptions/levene",
      "Test for Equality of Variances (Levene's)",
      columns = lv_cols,
      rows = list(lv_row)
    )
  }

  if (is_ancova && isTRUE(opts$factor_covariate_independence_check) && length(covs) > 0L && length(opts$fixed_factors) > 0L) {
    f_terms <- lapply(.parse_model_terms(list(), default_factors = opts$fixed_factors), `[[`, "components")
    f_lbls <- c(vapply(f_terms, function(c) .term_display_str(c, data), character(1L)), "Residuals")
    ind_cols <- list(
      jaspNg::jasp_col("cases", "Cases", "string"),
      jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
      jaspNg::jasp_col("f_val", "F", "number"),
      jaspNg::jasp_col("p", "p", "pvalue")
    )
    for (cv in covs) {
      cv_disp <- data$display_name(cv)
      sub_cols <- unique(c(cv, opts$fixed_factors, if (nzchar(wls_col)) wls_col))
      c_res <- .anova_independence_cov_step(
        df_sub         = df_clean[, sub_cols, drop = FALSE],
        cov_col        = cv,
        f_terms        = f_terms,
        sum_of_squares = opts$sum_of_squares,
        wls_col        = wls_col
      )
      c_lbls <- f_lbls[c_res$keep_pos]
      ind_rows <- lapply(seq_along(c_lbls), function(i) {
        is_res <- identical(c_lbls[i], "Residuals")
        list(
          cases   = c_lbls[i],
          sum_sq  = c_res$sum_sq[i],
          df      = c_res$df[i],
          mean_sq = c_res$mean_sq[i],
          f_val   = if (is_res) NA_real_ else c_res$f_val[i],
          p       = if (is_res) NA_real_ else c_res$p[i]
        )
      })
      report$table(
        sprintf("assumptions/independence_%s", jaspNg::jasp_slug_id(cv)),
        sprintf("Factor-Covariate Independence Check - %s", cv_disp),
        columns = ind_cols,
        rows = ind_rows
      )
    }
  }

  # 4. Contrasts (loop outside per contrast spec reusing lm_fit via STEP_REF:)
  contrasts_spec <- .parse_contrasts(opts$contrasts)
  if (length(contrasts_spec) > 0L) {
    c_ci_lvl <- .norm_ci_a(opts$contrast_ci_level)
    cpct <- as.integer(round(c_ci_lvl * 100))
    for (cs in contrasts_spec) {
      v <- cs$variable
      ct <- cs$contrast
      if (!(v %in% names(df_clean))) next
      lvls <- jaspNg::jasp_factor_levels(df_clean[[v]], observed_only = TRUE)
      c_raw <- .anova_contrast_item_step(fit = lm_fit, lvls = lvls, v = v, ct = ct)
      if (is.null(c_raw)) next
      sm <- as.data.frame(summary(c_raw$ct_obj, infer = c(TRUE, TRUE), level = c_ci_lvl))
      res_sigma <- c_raw$res_sigma
      res_edf <- c_raw$res_edf
      es_df <- if (isTRUE(opts$contrast_effect_size)) {
        tryCatch(
          as.data.frame(suppressMessages(emmeans::eff_size(
            c_raw$em, sigma = res_sigma, edf = res_edf,
            method = .anova_normalize_contrast_coefs(c_raw$clist), level = c_ci_lvl
          ))),
          error = function(e) NULL
        )
      } else NULL
      rows <- vector("list", nrow(sm))
      for (r in seq_len(nrow(sm))) {
        est <- as.numeric(sm$estimate[r])
        d_val <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$effect.size[r])
                 else if (is.finite(res_sigma) && res_sigma > 0) est / res_sigma else NA_real_
        d_lo  <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$lower.CL[r]) else NA_real_
        d_hi  <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$upper.CL[r]) else NA_real_
        rows[[r]] <- list(
          comparison = as.character(sm$contrast[r]),
          estimate   = est,
          se         = as.numeric(sm$SE[r]),
          df         = as.numeric(sm$df[r]),
          t_ratio    = as.numeric(sm$t.ratio[r]),
          p          = as.numeric(sm$p.value[r]),
          ci_lo      = as.numeric(sm$lower.CL[r]),
          ci_hi      = as.numeric(sm$upper.CL[r]),
          cohen_d    = d_val,
          cohen_d_lo = d_lo,
          cohen_d_hi = d_hi
        )
      }
      c_cols <- list(
        jaspNg::jasp_col("comparison", "Comparison", "string"),
        jaspNg::jasp_col("estimate", "Estimate", "number")
      )
      if (isTRUE(opts$contrast_ci)) {
        ov_c <- sprintf("%d%% CI for Mean Difference", cpct)
        c_cols <- c(c_cols, list(
          jaspNg::jasp_col("ci_lo", "Lower", "number", overtitle = ov_c),
          jaspNg::jasp_col("ci_hi", "Upper", "number", overtitle = ov_c)
        ))
      }
      c_cols <- c(c_cols, list(
        jaspNg::jasp_col("se", "SE", "number"),
        jaspNg::jasp_col("df", "df", "number"),
        jaspNg::jasp_col("t_ratio", "t", "number"),
        jaspNg::jasp_col("p", "p", "pvalue")
      ))
      c_fns <- character(0)
      if (isTRUE(opts$contrast_effect_size)) {
        c_cols <- c(c_cols, list(jaspNg::jasp_col("cohen_d", "Cohen's d", "number")))
        if (isTRUE(opts$contrast_ci)) {
          ov_d <- sprintf("%d%% CI for Cohen's d", cpct)
          c_cols <- c(c_cols, list(
            jaspNg::jasp_col("cohen_d_lo", "Lower", "number", overtitle = ov_d),
            jaspNg::jasp_col("cohen_d_hi", "Upper", "number", overtitle = ov_d)
          ))
        }
        c_fns <- c(c_fns, "Cohen's d is based on contrast weights rescaled so that the absolute weights sum to 2; it is therefore not affected by the scale of the specified weights.")
      }
      ck <- vapply(c_cols, `[[`, character(1L), "key")
      ct_title <- paste0(toupper(substr(ct, 1L, 1L)), substring(ct, 2L))
      report$table(
        sprintf("contrasts/%s_%s", ct, jaspNg::jasp_slug_id(v)),
        sprintf("%s Contrast - %s", ct_title, data$display_name(v)),
        columns = c_cols,
        rows = lapply(rows, function(r) r[ck]),
        footnotes = .make_fn_a(c_fns)
      )
    }
  }

  # 5. Post Hoc Comparisons (loop outside per term reusing lm_fit via STEP_REF:)
  ph_terms <- .parse_term_list(opts$post_hoc_terms)
  if (length(ph_terms) > 0L) {
    ph_ci_lvl <- .norm_ci_a(opts$post_hoc_ci_level)
    ph_pct <- as.integer(round(ph_ci_lvl * 100))
    want_tukey   <- isTRUE(opts$post_hoc_correction_tukey)
    want_scheffe <- isTRUE(opts$post_hoc_correction_scheffe)
    want_bonf    <- isTRUE(opts$post_hoc_correction_bonferroni)
    want_holm    <- isTRUE(opts$post_hoc_correction_holm)
    want_sidak   <- isTRUE(opts$post_hoc_correction_sidak)
    want_fdr     <- isTRUE(opts$post_hoc_correction_fdr)
    want_dunnet  <- isTRUE(opts$post_hoc_type_dunnet)
    want_games   <- isTRUE(opts$post_hoc_type_games)
    any_p_corr <- want_tukey || want_scheffe || want_bonf || want_holm || want_sidak || want_fdr

    for (vars in ph_terms) {
      vars <- vars[vars %in% names(df_clean)]
      if (length(vars) == 0L) next
      t_lbl <- .term_display_str(vars, data)
      t_id  <- jaspNg::jasp_slug_id(paste(vars, collapse = "_"))

      if (isTRUE(opts$post_hoc_type_standard)) {
        ph_raw <- .anova_ph_item_step(fit = lm_fit, vars = vars)
        pw <- ph_raw$pw
        em <- ph_raw$em
        clean_ab <- ph_raw$clean_ab
        res_sigma <- ph_raw$res_sigma
        res_edf <- ph_raw$res_edf

        sm_base <- as.data.frame(summary(pw, adjust = "tukey", infer = c(TRUE, TRUE), level = ph_ci_lvl))
        p_tukey   <- if (want_tukey)   as.numeric(sm_base$p.value) else NULL
        p_scheffe <- if (want_scheffe) as.numeric(as.data.frame(summary(pw, adjust = "scheffe"))$p.value) else NULL
        p_bonf    <- if (want_bonf)    as.numeric(as.data.frame(summary(pw, adjust = "bonferroni"))$p.value) else NULL
        p_holm    <- if (want_holm)    as.numeric(as.data.frame(summary(pw, adjust = "holm"))$p.value) else NULL
        p_sidak   <- if (want_sidak)   as.numeric(as.data.frame(summary(pw, adjust = "sidak"))$p.value) else NULL
        p_fdr     <- if (want_fdr)     as.numeric(as.data.frame(summary(pw, adjust = "fdr"))$p.value) else NULL

        es_df <- NULL
        if (isTRUE(opts$post_hoc_type_standard_effect_size)) {
          n_lvls <- nrow(as.data.frame(em))
          bonf_ci_lvl <- if (any_p_corr && n_lvls >= 2L && choose(n_lvls, 2L) > 1L) {
            1.0 - (1.0 - ph_ci_lvl) / choose(n_lvls, 2L)
          } else ph_ci_lvl
          es_df <- tryCatch(
            as.data.frame(suppressMessages(emmeans::eff_size(
              em, sigma = res_sigma, edf = res_edf, level = bonf_ci_lvl
            ))),
            error = function(e) NULL
          )
        }
        std_rows <- vector("list", nrow(sm_base))
        for (r in seq_len(nrow(sm_base))) {
          est <- as.numeric(sm_base$estimate[r])
          d_val <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$effect.size[r])
                   else if (is.finite(res_sigma) && res_sigma > 0) est / res_sigma else NA_real_
          d_lo  <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$lower.CL[r]) else NA_real_
          d_hi  <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$upper.CL[r]) else NA_real_
          row_obj <- list(
            contrast_a = clean_ab$a[r],
            contrast_b = clean_ab$b[r],
            estimate   = est,
            ci_lo      = as.numeric(sm_base$lower.CL[r]),
            ci_hi      = as.numeric(sm_base$upper.CL[r]),
            se         = as.numeric(sm_base$SE[r]),
            df         = as.numeric(sm_base$df[r]),
            t_ratio    = as.numeric(sm_base$t.ratio[r]),
            cohen_d    = d_val,
            cohen_d_lo = d_lo,
            cohen_d_hi = d_hi
          )
          if (!is.null(p_tukey))   row_obj$p_tukey   <- p_tukey[r]
          if (!is.null(p_scheffe)) row_obj$p_scheffe <- p_scheffe[r]
          if (!is.null(p_bonf))    row_obj$p_bonf    <- p_bonf[r]
          if (!is.null(p_holm))    row_obj$p_holm    <- p_holm[r]
          if (!is.null(p_sidak))   row_obj$p_sidak   <- p_sidak[r]
          if (!is.null(p_fdr))     row_obj$p_fdr     <- p_fdr[r]
          std_rows[[r]] <- row_obj
        }

        p_cols <- list(
          jaspNg::jasp_col("contrast_a", "", "string"),
          jaspNg::jasp_col("contrast_b", "", "string"),
          jaspNg::jasp_col("estimate", "Mean Difference", "number")
        )
        if (isTRUE(opts$post_hoc_ci)) {
          ov_ph <- sprintf("%d%% CI for Mean Difference", ph_pct)
          p_cols <- c(p_cols, list(
            jaspNg::jasp_col("ci_lo", "Lower", "number", overtitle = ov_ph),
            jaspNg::jasp_col("ci_hi", "Upper", "number", overtitle = ov_ph)
          ))
        }
        p_cols <- c(p_cols, list(
          jaspNg::jasp_col("se", "SE", "number"),
          jaspNg::jasp_col("df", "df", "number"),
          jaspNg::jasp_col("t_ratio", "t", "number")
        ))
        if (isTRUE(opts$post_hoc_type_standard_effect_size)) {
          p_cols <- c(p_cols, list(jaspNg::jasp_col("cohen_d", "Cohen's d", "number")))
          if (isTRUE(opts$post_hoc_ci)) {
            ov_pd <- sprintf("%d%% CI for Cohen's d", ph_pct)
            p_cols <- c(p_cols, list(
              jaspNg::jasp_col("cohen_d_lo", "Lower", "number", overtitle = ov_pd),
              jaspNg::jasp_col("cohen_d_hi", "Upper", "number", overtitle = ov_pd)
            ))
          }
        }
        if (want_tukey)   p_cols <- c(p_cols, list(jaspNg::jasp_col("p_tukey", "p_tukey", "pvalue")))
        if (want_scheffe) p_cols <- c(p_cols, list(jaspNg::jasp_col("p_scheffe", "p_scheffe", "pvalue")))
        if (want_bonf)    p_cols <- c(p_cols, list(jaspNg::jasp_col("p_bonf", "p_bonf", "pvalue")))
        if (want_holm)    p_cols <- c(p_cols, list(jaspNg::jasp_col("p_holm", "p_holm", "pvalue")))
        if (want_sidak)   p_cols <- c(p_cols, list(jaspNg::jasp_col("p_sidak", "p_sidak", "pvalue")))
        if (want_fdr)     p_cols <- c(p_cols, list(jaspNg::jasp_col("p_fdr", "p_fdr", "pvalue")))
        pk <- vapply(p_cols, `[[`, character(1L), "key")
        report$table(
          sprintf("posthoc/%s", t_id),
          sprintf("Post Hoc Comparisons - %s", t_lbl),
          columns = p_cols,
          rows = lapply(std_rows, function(r) r[pk])
        )
      }

      if (want_dunnet && length(vars) == 1L) {
        em_dn <- .anova_mm_item_step(fit = lm_fit, vars = vars)
        dn_raw <- .anova_dunnett_item_step(em = em_dn, vars = vars)
        if (!is.null(dn_raw)) {
          dn <- tryCatch(as.data.frame(summary(dn_raw$dn_obj, adjust = "dunnettx", infer = c(TRUE, TRUE), level = ph_ci_lvl)), error = function(e) NULL)
          if (!is.null(dn) && nrow(dn) > 0L) {
            dunnet_rows <- lapply(seq_len(nrow(dn)), function(r) {
              list(
                comparison = dn_raw$dn_lbls[r],
                estimate   = as.numeric(dn$estimate[r]),
                se         = as.numeric(dn$SE[r]),
                df         = as.numeric(dn$df[r]),
                t_ratio    = as.numeric(dn$t.ratio[r]),
                p_dunnet   = as.numeric(dn$p.value[r]),
                ci_lo      = as.numeric(dn$lower.CL[r]),
                ci_hi      = as.numeric(dn$upper.CL[r])
              )
            })
            dn_cols <- list(
              jaspNg::jasp_col("comparison", "Comparison", "string"),
              jaspNg::jasp_col("estimate", "Mean Difference", "number"),
              jaspNg::jasp_col("se", "SE", "number"),
              jaspNg::jasp_col("df", "df", "number"),
              jaspNg::jasp_col("t_ratio", "t", "number"),
              jaspNg::jasp_col("p_dunnet", "p_dunnett", "pvalue")
            )
            dk <- vapply(dn_cols, `[[`, character(1L), "key")
            report$table(
              sprintf("posthoc/dunnett_%s", t_id),
              sprintf("Dunnett Post Hoc Comparisons - %s", t_lbl),
              columns = dn_cols,
              rows = lapply(dunnet_rows, function(r) r[dk])
            )
          }
        }
      }

      if (want_games && length(vars) == 1L) {
        gh_rows <- .anova_games_howell_item_step(y = df_clean[[dep_col]], g = df_clean[[vars[1L]]])
        if (!is.null(gh_rows) && length(gh_rows) > 0L) {
          gh_cols <- list(
            jaspNg::jasp_col("contrast_a", "", "string"),
            jaspNg::jasp_col("contrast_b", "", "string"),
            jaspNg::jasp_col("estimate", "Mean Difference", "number"),
            jaspNg::jasp_col("se", "SE", "number"),
            jaspNg::jasp_col("df", "df", "number"),
            jaspNg::jasp_col("t_ratio", "t", "number"),
            jaspNg::jasp_col("p_tukey", "p_tukey", "pvalue")
          )
          gk <- vapply(gh_cols, `[[`, character(1L), "key")
          report$table(
            sprintf("posthoc/games_howell_%s", t_id),
            sprintf("Games-Howell Post Hoc Comparisons - %s", t_lbl),
            columns = gh_cols,
            rows = lapply(gh_rows, function(r) r[gk]),
            footnotes = .make_fn_a("Results based on uncorrected means.")
          )
        }
      }
    }
  }

  # 6. Marginal Means (loop outside per term reusing lm_fit via STEP_REF:)
  mm_terms <- .parse_term_list(opts$marginal_mean_terms)
  if (length(mm_terms) > 0L) {
    for (vars in mm_terms) {
      vars <- vars[vars %in% names(df_clean)]
      if (length(vars) == 0L) next
      em <- .anova_mm_item_step(fit = lm_fit, vars = vars)
      sm <- as.data.frame(summary(em, adjust = opts$marginal_mean_ci_correction, infer = c(TRUE, TRUE), level = 0.95))
      if (length(vars) > 1L) {
        ord_cols <- lapply(vars, function(v) match(as.character(sm[[v]]), jaspNg::jasp_factor_levels(df_clean[[v]], observed_only = TRUE)))
        sm <- sm[do.call(order, ord_cols), , drop = FALSE]
      }
      mm_rows <- vector("list", nrow(sm))
      for (r in seq_len(nrow(sm))) {
        row_obj <- list()
        for (v in vars) row_obj[[v]] <- as.character(sm[[v]][r])
        row_obj$lsmean  <- as.numeric(sm$emmean[r])
        row_obj$se      <- as.numeric(sm$SE[r])
        row_obj$df      <- as.numeric(sm$df[r])
        row_obj$ci_lo   <- as.numeric(sm$lower.CL[r])
        row_obj$ci_hi   <- as.numeric(sm$upper.CL[r])
        row_obj$t_ratio <- as.numeric(sm$t.ratio[r])
        row_obj$p       <- as.numeric(sm$p.value[r])
        mm_rows[[r]] <- row_obj
      }
      t_lbl <- .term_display_str(vars, data)
      t_id  <- jaspNg::jasp_slug_id(paste(vars, collapse = "_"))
      m_cols <- c(
        lapply(vars, function(v) jaspNg::jasp_col(v, data$display_name(v), "string")),
        list(
          jaspNg::jasp_col("lsmean", "Marginal Mean", "number"),
          jaspNg::jasp_col("ci_lo", "95% CI Lower", "number"),
          jaspNg::jasp_col("ci_hi", "95% CI Upper", "number"),
          jaspNg::jasp_col("se", "SE", "number")
        )
      )
      if (isTRUE(opts$marginal_mean_compared_to_zero)) {
        m_cols <- c(m_cols, list(
          jaspNg::jasp_col("t_ratio", "t", "number"),
          jaspNg::jasp_col("df", "df", "number"),
          jaspNg::jasp_col("p", "p", "pvalue")
        ))
      }
      mk <- vapply(m_cols, `[[`, character(1L), "key")
      report$table(
        sprintf("marginal_means/%s", t_id),
        sprintf("Marginal Means - %s", t_lbl),
        columns = m_cols,
        rows = lapply(mm_rows, function(r) r[mk])
      )
    }
  }

  # 7. Simple Main Effects
  if (nzchar(opts$simple_main_effect_factor) && nzchar(opts$simple_main_effect_moderator_factor_one) &&
      opts$simple_main_effect_factor %in% names(df_clean) &&
      opts$simple_main_effect_moderator_factor_one %in% names(df_clean)) {
    mod2 <- if (nzchar(opts$simple_main_effect_moderator_factor_two) &&
                opts$simple_main_effect_moderator_factor_two %in% names(df_clean)) {
      opts$simple_main_effect_moderator_factor_two
    } else ""
    se_rows <- .anova_simple_effects_step(
      df = df_clean, dep_col = dep_col, term_comps = term_comps,
      sum_of_squares = opts$sum_of_squares, wls_col = wls_col,
      full_ms = core$res_ms, full_df = core$res_df,
      simple_factor = opts$simple_main_effect_factor,
      mod1 = opts$simple_main_effect_moderator_factor_one,
      mod2 = mod2
    )
    se_cols <- list(
      jaspNg::jasp_col("mod1", sprintf("Level of %s", data$display_name(opts$simple_main_effect_moderator_factor_one)), "string")
    )
    if (nzchar(mod2)) {
      se_cols <- c(se_cols, list(
        jaspNg::jasp_col("mod2", sprintf("Level of %s", data$display_name(mod2)), "string")
      ))
    }
    se_cols <- c(se_cols, list(
      jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
      jaspNg::jasp_col("f_val", "F", "number"),
      jaspNg::jasp_col("p", "p", "pvalue")
    ))
    if (isTRUE(opts$simple_effect_size_estimates)) {
      if (isTRUE(opts$simple_effect_size_partial_eta_squared)) {
        se_cols <- c(se_cols, list(jaspNg::jasp_col("partial_eta", "\u03B7\u00B2\u209A", "number")))
      }
      if (isTRUE(opts$simple_effect_size_partial_omega_squared)) {
        se_cols <- c(se_cols, list(jaspNg::jasp_col("partial_omega", "\u03C9\u00B2\u209A", "number")))
      }
    }
    sk <- vapply(se_cols, `[[`, character(1L), "key")
    report$table(
      "simple_effects",
      sprintf("Simple Main Effects - %s", data$display_name(opts$simple_main_effect_factor)),
      columns = se_cols,
      rows = lapply(se_rows, function(r) r[sk])
    )
  }

  # 8. Kruskal-Wallis Nonparametric test & Dunn's Post Hoc Comparisons (per-factor loops outside)
  kw_model_vars <- unique(c(unlist(term_comps, use.names = FALSE), covs, opts$kruskal_wallis_factors))
  kw_model_vars <- kw_model_vars[nzchar(kw_model_vars)]
  kw_ignored_note <- if (length(kw_model_vars) >= 2L) {
    "Tests are conducted separately for each factor, without accounting for the other factors or covariates."
  } else NULL

  if (length(opts$kruskal_wallis_factors) > 0L) {
    kw_ci_lvl <- .norm_ci_a(opts$kruskal_ci_level)
    kw_pct <- as.integer(round(kw_ci_lvl * 100))
    want_kw_eps <- isTRUE(opts$kruskal_effect_size_estimates) && isTRUE(opts$kruskal_epsilon)
    want_kw_eta <- isTRUE(opts$kruskal_effect_size_estimates) && isTRUE(opts$kruskal_eta)
    y_kw <- df_clean[[dep_col]]
    kw_rows <- list()
    for (fac in opts$kruskal_wallis_factors) {
      if (!(fac %in% names(df_clean))) next
      g_kw <- df_clean[[fac]]
      r_kw <- .anova_kruskal_item_step(y = y_kw, g = g_kw, fac = fac)
      lo_eps <- hi_eps <- lo_eta <- hi_eta <- NA_real_
      if (want_kw_eps) {
        eps_obj <- .anova_kw_eps_boot_step(y = y_kw, g = g_kw, ci_level = kw_ci_lvl)
        if (!is.null(eps_obj)) {
          r_kw$epsilon_sq <- eps_obj$est
          lo_eps <- eps_obj$lo
          hi_eps <- eps_obj$hi
        }
      }
      if (want_kw_eta) {
        eta_obj <- .anova_kw_eta_boot_step(y = y_kw, g = g_kw, ci_level = kw_ci_lvl)
        if (!is.null(eta_obj)) {
          r_kw$eta_sq <- eta_obj$est
          lo_eta <- eta_obj$lo
          hi_eta <- eta_obj$hi
        }
      }
      r_kw$lower_epsi_ci <- lo_eps
      r_kw$upper_epsi_ci <- hi_eps
      r_kw$lower_eta_ci  <- lo_eta
      r_kw$upper_eta_ci  <- hi_eta
      kw_rows[[length(kw_rows) + 1L]] <- r_kw
    }
    if (length(kw_rows) > 0L) {
      kw_cols <- list(
        jaspNg::jasp_col("factor", "Factor", "string"),
        jaspNg::jasp_col("statistic", "Statistic", "number"),
        jaspNg::jasp_col("df", "df", "int"),
        jaspNg::jasp_col("p", "p", "pvalue")
      )
      if (isTRUE(opts$kruskal_effect_size_estimates)) {
        if (isTRUE(opts$kruskal_epsilon)) {
          ov_eps <- sprintf("%d%% CI for Rank \u03B5\u00B2", kw_pct)
          kw_cols <- c(kw_cols, list(
            jaspNg::jasp_col("epsilon_sq", "Rank \u03B5\u00B2", "number"),
            jaspNg::jasp_col("lower_epsi_ci", "Lower", "number", overtitle = ov_eps),
            jaspNg::jasp_col("upper_epsi_ci", "Upper", "number", overtitle = ov_eps)
          ))
        }
        if (isTRUE(opts$kruskal_eta)) {
          ov_eta <- sprintf("%d%% CI for Rank \u03B7\u00B2", kw_pct)
          kw_cols <- c(kw_cols, list(
            jaspNg::jasp_col("eta_sq", "Rank \u03B7\u00B2", "number"),
            jaspNg::jasp_col("lower_eta_ci", "Lower", "number", overtitle = ov_eta),
            jaspNg::jasp_col("upper_eta_ci", "Upper", "number", overtitle = ov_eta)
          ))
        }
      }
      kk <- vapply(kw_cols, `[[`, character(1L), "key")
      kw_rows <- lapply(kw_rows, function(r) {
        r$factor <- data$display_name(r$factor)
        r[kk]
      })
      report$table("kruskal", "Kruskal-Wallis Test", columns = kw_cols, rows = kw_rows,
                   footnotes = .make_fn_a(kw_ignored_note))
    }
  }

  if (isTRUE(opts$post_hoc_type_dunn)) {
    dunn_facs <- if (length(opts$kruskal_wallis_factors) > 0L) {
      opts$kruskal_wallis_factors
    } else {
      unique(unlist(Filter(function(v) length(v) == 1L, ph_terms), use.names = FALSE))
    }
    if (length(dunn_facs) > 0L) {
      y_dn <- df_clean[[dep_col]]
      dunn_fns <- c(
        "Rank-biserial correlation based on individual Mann-Whitney tests.",
        kw_ignored_note
      )
      for (fac in dunn_facs) {
        if (!(fac %in% names(df_clean))) next
        item <- .anova_dunn_item_step(y = y_dn, g = df_clean[[fac]], fac = fac)
        if (is.null(item)) next
        f_disp <- data$display_name(item$factor)
        f_id <- jaspNg::jasp_slug_id(item$factor)
        report$table(
          sprintf("dunn/%s", f_id),
          sprintf("Dunn's Post Hoc Comparisons - %s", f_disp),
          columns = list(
            jaspNg::jasp_col("comparison", "Comparison", "string"),
            jaspNg::jasp_col("z", "z", "number"),
            jaspNg::jasp_col("w_i", "W\u1d62", "number"),
            jaspNg::jasp_col("w_j", "W\u2c7c", "number"),
            jaspNg::jasp_col("rbs", "r_rb", "number"),
            jaspNg::jasp_col("p", "p", "pvalue"),
            jaspNg::jasp_col("p_bonf", "p_bonf", "pvalue"),
            jaspNg::jasp_col("p_holm", "p_holm", "pvalue")
          ),
          rows = item$rows,
          footnotes = .make_fn_a(dunn_fns)
        )
      }
    }
  }

  # 9. Export residuals / predictions columns to dataset
  if (isTRUE(opts$residuals_saved_to_data) && nzchar(opts$residuals_saved_to_data_column)) {
    full_vec <- rep(NA_real_, nrow(raw_df))
    rvec <- switch(
      opts$residuals_saved_to_data_type,
      standardized = core$std_residuals,
      studentized  = core$stud_residuals,
      core$raw_residuals
    )
    full_vec[ok] <- rvec
    report$output_column(
      key = "residuals", name = opts$residuals_saved_to_data_column,
      values = full_vec, target = data$id, column_type = "scale", row_ids = raw_rids
    )
  }
  if (isTRUE(opts$predictions_saved_to_data) && nzchar(opts$predictions_saved_to_data_column)) {
    full_vec <- rep(NA_real_, nrow(raw_df))
    full_vec[ok] <- core$fitted
    report$output_column(
      key = "predictions", name = opts$predictions_saved_to_data_column,
      values = full_vec, target = data$id, column_type = "scale", row_ids = raw_rids
    )
  }

  # 10. Plots (Vega-Lite v6 via jaspGraphsNg)
  plot_facs <- intersect(unique(c(opts$fixed_factors, opts$random_factors)), names(df_clean))
  .emit_anova_common_plots(
    report = report,
    y = df_clean[[dep_col]],
    fac_df = df_clean[, plot_facs, drop = FALSE],
    rids = rids_clean,
    y_label = dep_disp,
    data = data,
    desc_x = opts$descriptive_plot_horizontal_axis,
    desc_lines = opts$descriptive_plot_separate_lines,
    desc_sep = opts$descriptive_plot_separate_plot,
    desc_ci = isTRUE(opts$descriptive_plot_error_bar),
    desc_err_type = opts$descriptive_plot_error_bar_type,
    desc_ci_lvl = .norm_ci_a(opts$descriptive_plot_ci_level),
    bar_x = opts$bar_plot_horizontal_axis,
    bar_sep = opts$bar_plot_separate_plots,
    bar_err = isTRUE(opts$bar_plot_error_bars),
    bar_err_type = opts$bar_plot_error_bar_type,
    bar_ci_lvl = .norm_ci_a(opts$bar_plot_ci_interval),
    bar_zero = isTRUE(opts$bar_plot_horizontal_zero_fix),
    rc_x = opts$rain_cloud_horizontal_axis,
    rc_sep = opts$rain_cloud_separate_plots,
    rc_horiz = isTRUE(opts$rain_cloud_horizontal_display),
    rc_y_label = opts$rain_cloud_y_axis_label,
    qq_plot = isTRUE(opts$qq_plot),
    resid_vec = core$std_residuals,
    qq_ci_lvl = if (isTRUE(opts$qq_plot_ci)) .norm_ci_a(opts$qq_plot_ci_level) else NULL
  )

  report
}

#' Classical ANOVA (`jaspAnovaNg`).
#' @export
Anova <- jaspNg::jasp_analysis(
  "Anova",
  options = AnovaOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_anova_ancova(data, opts, is_ancova = FALSE)
}

#' Classical ANCOVA (`jaspAnovaNg`).
#' @export
Ancova <- jaspNg::jasp_analysis(
  "Ancova",
  options = AncovaOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_anova_ancova(data, opts, is_ancova = TRUE)
}
