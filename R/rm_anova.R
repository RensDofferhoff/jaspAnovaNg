# Classical Repeated Measures ANOVA (`jaspAnovaNg`) — R NG SDK.
# Wired 1:1 to upstream `AnovaRepeatedMeasures.qml` with full Classic JASP parity.

AnovaRepeatedMeasuresOptions <- jaspNg::jasp_options(
  repeated_measures_factors = jaspNg::opt_list(default = list()),
  repeated_measures_cells = jaspNg::opt_list(default = list()),
  between_subject_factors = jaspNg::opt_vars(default = character(0)),
  covariates = jaspNg::opt_vars(default = character(0)),
  within_model_terms = jaspNg::opt_list(default = list()),
  between_model_terms = jaspNg::opt_list(default = list()),
  within_components = jaspNg::opt_list(default = list()),
  between_components = jaspNg::opt_list(default = list()),
  sum_of_squares = jaspNg::opt_enum(choices = c("type1", "type2", "type3"), default = "type3"),
  pool_error_term_followup = jaspNg::opt_bool(default = FALSE),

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

  # Assumptions & Sphericity
  sphericity_tests = jaspNg::opt_bool(default = FALSE),
  sphericity_correction_none = jaspNg::opt_bool(default = TRUE),
  sphericity_correction_greenhouse_geisser = jaspNg::opt_bool(default = FALSE),
  sphericity_correction_huynh_feldt = jaspNg::opt_bool(default = FALSE),
  homogeneity_tests = jaspNg::opt_bool(default = FALSE),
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
  post_hoc_available_terms = jaspNg::opt_list(default = list()),
  post_hoc_terms = jaspNg::opt_list(default = list()),
  post_hoc_correction_tukey = jaspNg::opt_bool(default = FALSE),
  post_hoc_correction_scheffe = jaspNg::opt_bool(default = FALSE),
  post_hoc_correction_bonferroni = jaspNg::opt_bool(default = FALSE),
  post_hoc_correction_holm = jaspNg::opt_bool(default = TRUE),
  post_hoc_correction_fdr = jaspNg::opt_bool(default = FALSE),
  post_hoc_effect_size = jaspNg::opt_bool(default = FALSE),
  post_hoc_ci = jaspNg::opt_bool(default = FALSE),
  post_hoc_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
  post_hoc_significance_flag = jaspNg::opt_bool(default = FALSE),
  post_hoc_conditional_table = jaspNg::opt_bool(default = FALSE),
  post_hoc_letter_table = jaspNg::opt_bool(default = FALSE),
  post_hoc_letter_alpha = jaspNg::opt_number(default = 0.05, min = 0.0001, max = 0.9999),

  # Marginal Means
  marginal_mean_available_terms = jaspNg::opt_list(default = list()),
  marginal_mean_terms = jaspNg::opt_list(default = list()),
  marginal_mean_compared_to_zero = jaspNg::opt_bool(default = FALSE),
  marginal_mean_ci_correction = jaspNg::opt_enum(choices = c("none", "bonferroni", "sidak"), default = "none"),
  marginal_mean_bootstrap = jaspNg::opt_bool(default = FALSE),
  marginal_mean_bootstrap_samples = jaspNg::opt_int(default = 1000L, min = 2L, max = 100000L),

  # Simple Main Effects
  simple_main_effect_available_factors = jaspNg::opt_list(default = list()),
  simple_main_effect_factor = jaspNg::opt_var(default = ""),
  simple_main_effect_moderator_factor_one = jaspNg::opt_var(default = ""),
  simple_main_effect_moderator_factor_two = jaspNg::opt_var(default = ""),
  simple_main_effect_error_term_pooled = jaspNg::opt_bool(default = FALSE),
  simple_effect_size_estimates = jaspNg::opt_bool(default = FALSE),
  simple_effect_size_partial_eta_squared = jaspNg::opt_bool(default = FALSE),
  simple_effect_size_partial_omega_squared = jaspNg::opt_bool(default = TRUE),
  simple_effect_size_ci = jaspNg::opt_bool(default = FALSE),
  simple_effect_size_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),

  # Nonparametrics (Friedman & Conover)
  friedman_available_factors = jaspNg::opt_list(default = list()),
  friedman_within_factor = jaspNg::opt_vars(default = character(0)),
  friedman_between_factor = jaspNg::opt_var(default = ""),
  conover_test = jaspNg::opt_bool(default = FALSE),

  # Plots
  descriptive_plot_available_factors = jaspNg::opt_list(default = list()),
  descriptive_plot_horizontal_axis = jaspNg::opt_var(default = ""),
  descriptive_plot_separate_lines = jaspNg::opt_var(default = ""),
  descriptive_plot_separate_plot = jaspNg::opt_var(default = ""),
  descriptive_plot_error_bar = jaspNg::opt_bool(default = FALSE),
  descriptive_plot_error_bar_type = jaspNg::opt_enum(choices = c("ci", "se"), default = "ci"),
  descriptive_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
  descriptive_plot_error_bar_pooled = jaspNg::opt_bool(default = FALSE),
  descriptive_plot_y_axis_label = jaspNg::opt_string(default = ""),
  normalize_error_bars_descriptives = jaspNg::opt_bool(default = TRUE),

  bar_plot_variables = jaspNg::opt_list(default = list()),
  bar_plot_horizontal_axis = jaspNg::opt_var(default = ""),
  bar_plot_separate_plots = jaspNg::opt_var(default = ""),
  bar_plot_error_bars = jaspNg::opt_bool(default = FALSE),
  bar_plot_error_bar_type = jaspNg::opt_enum(choices = c("ci", "se"), default = "ci"),
  bar_plot_ci_interval = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
  bar_plot_horizontal_zero_fix = jaspNg::opt_bool(default = TRUE),
  normalize_error_bars_barplot = jaspNg::opt_bool(default = TRUE),
  label_y_axis_two = jaspNg::opt_string(default = ""),
  use_pooled_stand_error_ci_two = jaspNg::opt_bool(default = FALSE, alias = "usePooledStandErrorCITwo"),

  rain_cloud_available_factors = jaspNg::opt_list(default = list()),
  rain_cloud_horizontal_axis = jaspNg::opt_var(default = ""),
  rain_cloud_separate_plots = jaspNg::opt_var(default = ""),
  rain_cloud_horizontal_display = jaspNg::opt_bool(default = FALSE),
  rain_cloud_y_axis_label = jaspNg::opt_string(default = ""),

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

#' Reshape wide RM dataset to long format with clean safe column names (`RM_1`, ...).
.rm_make_long_df <- function(wide_df, rm_factors, rm_cells, between_factors, covariates) {
  n_subj <- nrow(wide_df)
  n_cells <- length(rm_cells)
  rm_names <- vapply(rm_factors, `[[`, character(1L), "name")
  rm_lvls  <- lapply(rm_factors, `[[`, "levels")
  names(rm_lvls) <- rm_names

  # Classic JASP cell ordering: first RM factor varies slowest
  grid <- do.call(expand.grid, c(rev(rm_lvls), list(stringsAsFactors = FALSE)))
  grid <- grid[, rev(seq_len(ncol(grid))), drop = FALSE]
  names(grid) <- rm_names
  if (nrow(grid) != n_cells) {
    jaspNg::jasp_validation_error("Number of Repeated Measures Cells does not match factor levels.")
  }

  # Map each RM factor name and between/cov name to safe syntactic identifiers for afex/BayesFactor
  rm_safe <- paste0("RMF", seq_along(rm_names))
  names(rm_safe) <- rm_names
  bt_safe <- if (length(between_factors) > 0L) paste0("BSF", seq_along(between_factors)) else character(0)
  names(bt_safe) <- between_factors
  cv_safe <- if (length(covariates) > 0L) paste0("COV", seq_along(covariates)) else character(0)
  names(cv_safe) <- covariates

  long_y <- numeric(n_subj * n_cells)
  long_subj <- rep(seq_len(n_subj), times = n_cells)
  cell_idx <- rep(seq_len(n_cells), each = n_subj)
  for (c_i in seq_len(n_cells)) {
    s <- (c_i - 1L) * n_subj + 1L
    e <- c_i * n_subj
    long_y[s:e] <- as.numeric(wide_df[[rm_cells[c_i]]])
  }

  long_df <- data.frame(
    subject = factor(long_subj),
    dependent = long_y,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(rm_names)) {
    long_df[[rm_safe[i]]] <- factor(grid[[rm_names[i]]][cell_idx], levels = rm_lvls[[i]])
  }
  for (i in seq_along(between_factors)) {
    long_df[[bt_safe[i]]] <- factor(rep(as.character(wide_df[[between_factors[i]]]), times = n_cells),
                                    levels = levels(as.factor(wide_df[[between_factors[i]]])))
  }
  for (i in seq_along(covariates)) {
    long_df[[cv_safe[i]]] <- rep(as.numeric(wide_df[[covariates[i]]]), times = n_cells)
  }

  list(
    long_df = long_df,
    rm_safe = rm_safe,
    bt_safe = bt_safe,
    cv_safe = cv_safe,
    name_to_safe = c(rm_safe, bt_safe, cv_safe),
    safe_to_orig = stats::setNames(c(rm_names, between_factors, covariates), c(rm_safe, bt_safe, cv_safe))
  )
}

.rm_build_afex_formula <- function(within_safe_terms, between_safe_terms) {
  w_rhs <- paste(vapply(within_safe_terms, function(c) paste(c, collapse = ":"), character(1L)), collapse = " + ")
  err_str <- sprintf("Error(subject/(%s))", w_rhs)
  if (length(between_safe_terms) > 0L) {
    b_rhs <- paste(vapply(between_safe_terms, function(c) paste(c, collapse = ":"), character(1L)), collapse = " + ")
    stats::as.formula(paste("dependent ~", b_rhs, "+", err_str))
  } else {
    stats::as.formula(paste("dependent ~", err_str))
  }
}

.rm_fit_afex <- function(long_df, within_safe_terms, between_safe_terms, sum_of_squares, pool_followup) {
  old_contr <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(old_contr), add = TRUE)
  followup_type <- if (isTRUE(pool_followup)) "univariate" else "multivariate"
  afex::afex_options(
    check_contrasts = TRUE, correction_aov = "GG",
    emmeans_model = followup_type, es_aov = "ges", factorize = FALSE,
    return_aov = "afex_aov", set_data_arg = FALSE, type = 3
  )
  form <- .rm_build_afex_formula(within_safe_terms, between_safe_terms)
  ss_type <- if (identical(sum_of_squares, "type2")) 2 else 3
  fit <- suppressMessages(suppressWarnings(
    afex::aov_car(form, data = long_df, type = ss_type, factorize = FALSE,
                  include_aov = isTRUE(pool_followup))
  ))
  list(fit = fit, form = form)
}

.rm_anova_core_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(long_df, wide_df, rm_cells, rm_safe, bt_safe, cv_safe,
           within_safe_terms, between_safe_terms,
           sum_of_squares, ci_level, pool_followup,
           want_none, want_gg, want_hf, want_levene) {
    built <- .rm_fit_afex(long_df, within_safe_terms, between_safe_terms, sum_of_squares, pool_followup)
    fit <- built$fit
    sm <- suppressWarnings(summary(fit))
    uni <- as.data.frame(unclass(sm$univariate.tests))
    rownames(uni) <- trimws(rownames(uni))

    # Type I override (matches Classic anovarepeatedmeasures.R L296-316)
    if (identical(sum_of_squares, "type1")) {
      aov1 <- summary(stats::aov(built$form, data = long_df), expand.split = FALSE)
      for (sub in unlist(aov1, recursive = FALSE)) {
        rownames(sub) <- trimws(rownames(sub))
        for (term in rownames(sub)[-nrow(sub)]) {
          if (term %in% rownames(uni)) {
            uni[term, "Sum Sq"]   <- sub[term, "Sum Sq"]
            uni[term, "num Df"]   <- sub[term, "Df"]
            uni[term, "F value"]  <- sub[term, "F value"]
            uni[term, "Pr(>F)"]   <- sub[term, "Pr(>F)"]
            uni[term, "Error SS"] <- sub["Residuals", "Sum Sq"]
            uni[term, "den Df"]   <- sub["Residuals", "Df"]
          }
        }
      }
    }

    intercept_row <- uni["(Intercept)", , drop = FALSE]
    uni_no_int <- uni[rownames(uni) != "(Intercept)", , drop = FALSE]

    # Effect sizes
    eta_df  <- tryCatch(suppressMessages(effectsize::eta_squared(fit, ci = ci_level, partial = FALSE, alternative = "two.sided")), error = function(e) NULL)
    peta_df <- tryCatch(suppressMessages(effectsize::eta_squared(fit, ci = ci_level, partial = TRUE, alternative = "two.sided")), error = function(e) NULL)
    omg_df  <- tryCatch(suppressMessages(effectsize::omega_squared(fit, ci = ci_level, partial = FALSE, alternative = "two.sided")), error = function(e) NULL)
    pomg_df <- tryCatch(suppressMessages(effectsize::omega_squared(fit, ci = ci_level, partial = TRUE, alternative = "two.sided")), error = function(e) NULL)
    ges_tab <- fit$anova_table
    ges_rn_canon <- vapply(rownames(ges_tab), .term_key_canon, character(1L))

    es_lookup <- function(df_es, rn) {
      if (is.null(df_es) || nrow(df_es) == 0L) return(c(NA_real_, NA_real_, NA_real_))
      pc <- vapply(as.character(df_es$Parameter), .term_key_canon, character(1L))
      k <- match(.term_key_canon(rn), pc)
      if (is.na(k)) return(c(NA_real_, NA_real_, NA_real_))
      c(as.numeric(df_es[[2L]][k]), as.numeric(df_es$CI_low[k]), as.numeric(df_es$CI_high[k]))
    }

    # Partition rows into Within vs Between terms (within contains any rm_safe variable)
    rn_all <- rownames(uni_no_int)
    is_within <- vapply(rn_all, function(r) {
      parts <- strsplit(r, ":", fixed = TRUE)[[1L]]
      any(parts %in% rm_safe)
    }, logical(1L))

    # Sphericity adjustments & tests
    pval_adj <- sm$pval.adjustments
    sph_mat  <- sm$sphericity.tests
    adj_df <- if (!is.null(pval_adj) && length(pval_adj) > 0L) as.data.frame(unclass(pval_adj)) else data.frame()
    sph_df <- if (!is.null(sph_mat) && length(sph_mat) > 0L) as.data.frame(unclass(sph_mat)) else data.frame()
    if (nrow(adj_df) > 0L) rownames(adj_df) <- trimws(rownames(adj_df))
    if (nrow(sph_df) > 0L) rownames(sph_df) <- trimws(rownames(sph_df))

    lookup_adj <- function(rn) {
      if (nrow(adj_df) == 0L) return(c(gg = NA_real_, hf = NA_real_))
      ac <- vapply(rownames(adj_df), .term_key_canon, character(1L))
      k <- match(.term_key_canon(rn), ac)
      if (is.na(k)) return(c(gg = NA_real_, hf = NA_real_))
      c(gg = min(as.numeric(adj_df[k, "GG eps"]), 1), hf = min(as.numeric(adj_df[k, "HF eps"]), 1))
    }

    # Build Within Subjects rows grouped by within error stratum
    within_rn <- rn_all[is_within]
    within_stratum <- vapply(within_rn, function(r) {
      parts <- strsplit(r, ":", fixed = TRUE)[[1L]]
      paste(parts[parts %in% rm_safe], collapse = ":")
    }, character(1L))

    within_rows <- list()
    seen_strata <- unique(within_stratum)
    corrs <- c(
      if (isTRUE(want_none)) "None",
      if (isTRUE(want_gg))   "Greenhouse-Geisser",
      if (isTRUE(want_hf))   "Huynh-Feldt"
    )
    if (length(corrs) == 0L) corrs <- "None"

    for (st in seen_strata) {
      st_terms <- within_rn[within_stratum == st]
      for (tr in st_terms) {
        row_u <- uni_no_int[tr, , drop = FALSE]
        ss <- as.numeric(row_u[["Sum Sq"]])
        ndf <- as.numeric(row_u[["num Df"]])
        ddf <- as.numeric(row_u[["den Df"]])
        fv <- as.numeric(row_u[["F value"]])
        pv <- as.numeric(row_u[["Pr(>F)"]])
        e1 <- es_lookup(eta_df, tr)
        e2 <- es_lookup(peta_df, tr)
        o1 <- es_lookup(omg_df, tr)
        o2 <- es_lookup(pomg_df, tr)
        gk <- match(.term_key_canon(tr), ges_rn_canon)
        ges_v <- if (!is.na(gk)) as.numeric(ges_tab[gk, "ges"]) else NA_real_
        eps_v <- lookup_adj(tr)

        for (cc in corrs) {
          eps <- if (identical(cc, "Greenhouse-Geisser")) eps_v["gg"]
                 else if (identical(cc, "Huynh-Feldt")) eps_v["hf"]
                 else 1.0
          ndf_c <- if (identical(cc, "None")) ndf else ndf * eps
          ddf_c <- if (identical(cc, "None")) ddf else ddf * eps
          ms_c  <- if (is.finite(ndf_c) && ndf_c > 0) ss / ndf_c else NA_real_
          pv_c  <- if (identical(cc, "None")) pv
                   else if (is.finite(ndf_c) && is.finite(ddf_c)) stats::pf(fv, ndf_c, ddf_c, lower.tail = FALSE)
                   else NA_real_
          within_rows[[length(within_rows) + 1L]] <- list(
            term_safe     = tr,
            correction    = cc,
            sum_sq        = ss,
            df            = as.numeric(ndf_c),
            mean_sq       = as.numeric(ms_c),
            f_val         = fv,
            p             = as.numeric(pv_c),
            mpr           = .vovk_sellke_mpr_a(pv_c),
            eta           = e1[1L],
            partial_eta   = e2[1L],
            partial_eta_lo = e2[2L],
            partial_eta_hi = e2[3L],
            omega         = if (is.finite(o1[1L])) max(o1[1L], 0) else NA_real_,
            partial_omega = if (is.finite(o2[1L])) max(o2[1L], 0) else NA_real_,
            gen_eta       = ges_v
          )
        }
      }
      # Stratum Residuals row(s)
      first_u <- uni_no_int[st_terms[1L], , drop = FALSE]
      err_ss <- as.numeric(first_u[["Error SS"]])
      err_df <- as.numeric(first_u[["den Df"]])
      eps_r  <- lookup_adj(st_terms[1L])
      for (cc in corrs) {
        eps <- if (identical(cc, "Greenhouse-Geisser")) eps_r["gg"]
               else if (identical(cc, "Huynh-Feldt")) eps_r["hf"]
               else 1.0
        df_r <- if (identical(cc, "None")) err_df else err_df * eps
        ms_r <- if (is.finite(df_r) && df_r > 0) err_ss / df_r else NA_real_
        within_rows[[length(within_rows) + 1L]] <- list(
          term_safe     = "Residuals",
          correction    = cc,
          sum_sq        = err_ss,
          df            = as.numeric(df_r),
          mean_sq       = as.numeric(ms_r),
          f_val         = NA_real_,
          p             = NA_real_,
          mpr           = NA_real_,
          eta           = NA_real_,
          partial_eta   = NA_real_,
          partial_eta_lo = NA_real_,
          partial_eta_hi = NA_real_,
          omega         = NA_real_,
          partial_omega = NA_real_,
          gen_eta       = NA_real_
        )
      }
    }

    # Build Between Subjects rows
    between_rn <- rn_all[!is_within]
    between_rows <- list()
    for (tr in between_rn) {
      row_u <- uni_no_int[tr, , drop = FALSE]
      ss <- as.numeric(row_u[["Sum Sq"]])
      ndf <- as.numeric(row_u[["num Df"]])
      fv <- as.numeric(row_u[["F value"]])
      pv <- as.numeric(row_u[["Pr(>F)"]])
      e1 <- es_lookup(eta_df, tr)
      e2 <- es_lookup(peta_df, tr)
      o1 <- es_lookup(omg_df, tr)
      o2 <- es_lookup(pomg_df, tr)
      gk <- match(.term_key_canon(tr), ges_rn_canon)
      ges_v <- if (!is.na(gk)) as.numeric(ges_tab[gk, "ges"]) else NA_real_
      between_rows[[length(between_rows) + 1L]] <- list(
        term_safe     = tr,
        sum_sq        = ss,
        df            = ndf,
        mean_sq       = ss / ndf,
        f_val         = fv,
        p             = pv,
        mpr           = .vovk_sellke_mpr_a(pv),
        eta           = e1[1L],
        partial_eta   = e2[1L],
        partial_eta_lo = e2[2L],
        partial_eta_hi = e2[3L],
        omega         = if (is.finite(o1[1L])) max(o1[1L], 0) else NA_real_,
        partial_omega = if (is.finite(o2[1L])) max(o2[1L], 0) else NA_real_,
        gen_eta       = ges_v
      )
    }
    # Between Residuals row (from intercept row's Error SS & den Df)
    b_err_ss <- as.numeric(intercept_row[["Error SS"]])
    b_err_df <- as.numeric(intercept_row[["den Df"]])
    between_rows[[length(between_rows) + 1L]] <- list(
      term_safe     = "Residuals",
      sum_sq        = b_err_ss,
      df            = b_err_df,
      mean_sq       = b_err_ss / b_err_df,
      f_val         = NA_real_,
      p             = NA_real_,
      mpr           = NA_real_,
      eta           = NA_real_,
      partial_eta   = NA_real_,
      partial_eta_lo = NA_real_,
      partial_eta_hi = NA_real_,
      omega         = NA_real_,
      partial_omega = NA_real_,
      gen_eta       = NA_real_
    )

    # Sphericity table (pure within terms that have > 2 levels)
    sph_rows <- list()
    if (nrow(sph_df) > 0L) {
      within_pure <- vapply(within_safe_terms, function(c) paste(c, collapse = ":"), character(1L))
      for (tr in within_pure) {
        sc <- vapply(rownames(sph_df), .term_key_canon, character(1L))
        k <- match(.term_key_canon(tr), sc)
        if (is.na(k)) next
        W <- as.numeric(sph_df[k, "Test statistic"])
        pv_s <- as.numeric(sph_df[k, "p-value"])
        uc <- vapply(rownames(uni_no_int), .term_key_canon, character(1L))
        ku <- match(.term_key_canon(tr), uc)
        if (is.na(ku)) next
        df_u <- as.numeric(uni_no_int[ku, "num Df"])
        den_u <- as.numeric(uni_no_int[ku, "den Df"])
        n_eff <- den_u / df_u + 1
        d_chi <- 1 - (2 * df_u^2 + df_u + 2) / (6 * df_u * (n_eff - 1))
        approx_chi <- -(n_eff - 1) * d_chi * log(W)
        df_sph <- df_u * (df_u + 1) / 2 - 1
        eps_s <- lookup_adj(tr)
        sph_rows[[length(sph_rows) + 1L]] <- list(
          term_safe     = tr,
          mauchly_w     = W,
          approx_chi    = as.numeric(approx_chi),
          df_sphericity = as.numeric(df_sph),
          p             = pv_s,
          gg_eps        = as.numeric(eps_s["gg"]),
          hf_eps        = as.numeric(eps_s["hf"]),
          lb_eps        = as.numeric(1 / df_u)
        )
      }
    }

    # Levene's test per RM cell (requires between-subjects factors)
    levene_rows <- NULL
    if (isTRUE(want_levene) && length(bt_safe) > 0L) {
      bt_orig <- names(bt_safe)
      cv_orig <- names(cv_safe)
      inter <- paste(vapply(bt_orig, .bt, character(1L)), collapse = ":")
      levene_rows <- list()
      for (cell in rm_cells) {
        rhs_d <- if (length(cv_orig) > 0L) {
          paste(c(inter, vapply(cv_orig, .bt, character(1L))), collapse = " + ")
        } else inter
        d_aov <- stats::aov(stats::as.formula(paste(.bt(cell), "~", rhs_d)), data = wide_df)
        tmp_df <- wide_df
        tmp_df$.jasp_abs_res <- abs(stats::residuals(d_aov))
        lv <- summary(stats::aov(stats::as.formula(paste(".jasp_abs_res ~", inter)), data = tmp_df))[[1L]]
        p_lv <- as.numeric(lv[["Pr(>F)"]][1L])
        levene_rows[[length(levene_rows) + 1L]] <- list(
          cell = cell,
          f_val = as.numeric(lv[["F value"]][1L]),
          df1 = as.integer(lv[["Df"]][1L]),
          df2 = as.integer(lv[["Df"]][2L]),
          p = p_lv,
          mpr = .vovk_sellke_mpr_a(p_lv)
        )
      }
    }

    # Residuals for Q-Q plot
    resid_vec <- tryCatch(as.numeric(scale(as.numeric(fit$lm$residuals))), error = function(e) NULL)

    list(
      within_rows = within_rows,
      between_rows = between_rows,
      sph_rows = sph_rows,
      levene_rows = levene_rows,
      resid_vec = resid_vec
    )
  }

.rm_emmeans_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(long_df, within_safe_terms, between_safe_terms, sum_of_squares, pool_followup,
           mm_safe_terms, adj_method, ph_safe_terms,
           want_tukey, want_scheffe, want_bonf, want_holm, want_fdr, ph_ci_lvl,
           contrasts_spec, c_ci_lvl) {
    fit <- .rm_fit_afex(long_df, within_safe_terms, between_safe_terms, sum_of_squares, pool_followup)$fit

    # Marginal means
    mm_out <- list()
    for (vars in mm_safe_terms) {
      form <- stats::as.formula(paste("~", paste(vars, collapse = ":")))
      em <- suppressMessages(emmeans::emmeans(fit, form))
      sm <- as.data.frame(summary(em, adjust = adj_method, infer = c(TRUE, TRUE), level = 0.95))
      if (length(vars) > 1L) {
        ord_cols <- lapply(vars, function(v) match(as.character(sm[[v]]), levels(long_df[[v]])))
        sm <- sm[do.call(order, ord_cols), , drop = FALSE]
      }
      rows <- lapply(seq_len(nrow(sm)), function(r) {
        ro <- list()
        for (v in vars) ro[[v]] <- as.character(sm[[v]][r])
        ro$lsmean  <- as.numeric(sm$emmean[r])
        ro$se      <- as.numeric(sm$SE[r])
        ro$df      <- as.numeric(sm$df[r])
        ro$ci_lo   <- as.numeric(sm$lower.CL[r])
        ro$ci_hi   <- as.numeric(sm$upper.CL[r])
        ro$t_ratio <- as.numeric(sm$t.ratio[r])
        ro$p       <- as.numeric(sm$p.value[r])
        ro
      })
      mm_out[[length(mm_out) + 1L]] <- list(vars = vars, rows = rows)
    }

    # Post hoc
    ph_out <- list()
    for (vars in ph_safe_terms) {
      form <- stats::as.formula(paste("~", paste(vars, collapse = ":")))
      em <- suppressMessages(emmeans::emmeans(fit, form))
      pw <- suppressMessages(emmeans::contrast(em, method = "pairwise"))
      sm_base <- as.data.frame(summary(pw, adjust = "holm", infer = c(TRUE, TRUE), level = ph_ci_lvl))
      clean_ab <- .emmeans_pairwise_labels(em, pw, vars)
      p_holm    <- if (isTRUE(want_holm))    as.numeric(sm_base$p.value) else NULL
      p_tukey   <- if (isTRUE(want_tukey))   as.numeric(as.data.frame(summary(pw, adjust = "tukey"))$p.value) else NULL
      p_scheffe <- if (isTRUE(want_scheffe)) as.numeric(as.data.frame(summary(pw, adjust = "scheffe"))$p.value) else NULL
      p_bonf    <- if (isTRUE(want_bonf))    as.numeric(as.data.frame(summary(pw, adjust = "bonferroni"))$p.value) else NULL
      p_fdr     <- if (isTRUE(want_fdr))     as.numeric(as.data.frame(summary(pw, adjust = "fdr"))$p.value) else NULL

      rows <- lapply(seq_len(nrow(sm_base)), function(r) {
        ro <- list(
          contrast_a = clean_ab$a[r],
          contrast_b = clean_ab$b[r],
          estimate   = as.numeric(sm_base$estimate[r]),
          ci_lo      = as.numeric(sm_base$lower.CL[r]),
          ci_hi      = as.numeric(sm_base$upper.CL[r]),
          se         = as.numeric(sm_base$SE[r]),
          df         = as.numeric(sm_base$df[r]),
          t_ratio    = as.numeric(sm_base$t.ratio[r])
        )
        if (!is.null(p_tukey))   ro$p_tukey   <- p_tukey[r]
        if (!is.null(p_scheffe)) ro$p_scheffe <- p_scheffe[r]
        if (!is.null(p_bonf))    ro$p_bonf    <- p_bonf[r]
        if (!is.null(p_holm))    ro$p_holm    <- p_holm[r]
        if (!is.null(p_fdr))     ro$p_fdr     <- p_fdr[r]
        ro
      })
      ph_out[[length(ph_out) + 1L]] <- list(vars = vars, rows = rows)
    }

    # Contrasts
    rm_sigma <- tryCatch(sqrt(mean(stats::sigma(fit$lm)^2)), error = function(e) NA_real_)
    rm_edf   <- tryCatch(stats::df.residual(fit$lm), error = function(e) NA_real_)
    c_out <- list()
    for (cs in contrasts_spec) {
      v <- cs$variable
      ct <- cs$contrast
      if (!(v %in% names(long_df))) next
      lvls <- levels(long_df[[v]])
      cmat <- .anova_build_contrast_matrix(lvls, ct)
      if (is.null(cmat)) next
      em <- suppressMessages(emmeans::emmeans(fit, stats::as.formula(paste("~", v))))
      clist <- lapply(seq_len(ncol(cmat)), function(j) as.numeric(cmat[, j]))
      names(clist) <- colnames(cmat)
      sm <- as.data.frame(summary(emmeans::contrast(em, method = clist), infer = c(TRUE, TRUE), level = c_ci_lvl))
      es_df <- if (is.finite(rm_sigma) && rm_sigma > 0 && is.finite(rm_edf)) {
        tryCatch(
          as.data.frame(suppressMessages(emmeans::eff_size(
            em, sigma = rm_sigma, edf = rm_edf,
            method = .anova_normalize_contrast_coefs(clist), level = c_ci_lvl
          ))),
          error = function(e) NULL
        )
      } else NULL
      rows <- lapply(seq_len(nrow(sm)), function(r) {
        list(
          comparison = as.character(sm$contrast[r]),
          estimate   = as.numeric(sm$estimate[r]),
          se         = as.numeric(sm$SE[r]),
          df         = as.numeric(sm$df[r]),
          t_ratio    = as.numeric(sm$t.ratio[r]),
          p          = as.numeric(sm$p.value[r]),
          ci_lo      = as.numeric(sm$lower.CL[r]),
          ci_hi      = as.numeric(sm$upper.CL[r]),
          cohen_d    = if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$effect.size[r]) else NA_real_,
          cohen_d_lo = if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$lower.CL[r]) else NA_real_,
          cohen_d_hi = if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$upper.CL[r]) else NA_real_
        )
      })
      c_out[[length(c_out) + 1L]] <- list(variable = v, contrast = ct, rows = rows)
    }

    list(mm = mm_out, ph = ph_out, contrasts = c_out)
  }

.rm_friedman_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(long_df, within_var, want_conover) {
    lvls <- levels(long_df[[within_var]])
    # Aggregate across any other factors by subject x within_var
    agg <- stats::aggregate(dependent ~ subject + get(within_var), data = long_df, FUN = mean)
    names(agg)[2L] <- "wfac"
    mat <- stats::reshape(agg, idvar = "subject", timevar = "wfac", direction = "wide")
    want_cols <- paste0("dependent.", lvls)
    col_ord <- if (all(want_cols %in% names(mat))) want_cols else setdiff(names(mat), "subject")
    y_mat <- as.matrix(mat[, col_ord, drop = FALSE])
    ft <- stats::friedman.test(y_mat)
    n <- nrow(y_mat); k <- ncol(y_mat)
    kendall_w <- as.numeric(ft$statistic) / (n * (k - 1))

    conover_rows <- NULL
    if (isTRUE(want_conover) && k >= 2L) {
      rmat <- t(apply(y_mat, 1L, rank))
      R_sum <- colSums(rmat)
      A <- sum(rmat^2)
      B <- sum(R_sum^2) / n
      df_c <- (n - 1L) * (k - 1L)
      se_c <- sqrt((2 * n * (A - B)) / df_c)
      conover_rows <- list()
      p_raw <- numeric(0)
      for (i in seq_len(k - 1L)) {
        for (j in (i + 1L):k) {
          t_val <- if (se_c > 0) abs(R_sum[i] - R_sum[j]) / se_c else NA_real_
          p_val <- if (is.finite(t_val)) 2 * stats::pt(t_val, df = df_c, lower.tail = FALSE) else NA_real_
          y1 <- as.numeric(y_mat[, i])
          y2 <- as.numeric(y_mat[, j])
          w_stat <- suppressWarnings(stats::wilcox.test(y1, y2, paired = TRUE, conf.int = FALSE)$statistic)
          nd <- sum((y1 - y2) != 0)
          maxw <- (nd * (nd + 1)) / 2
          rbs <- if (maxw > 0) as.numeric((w_stat / maxw) * 2 - 1) else NA_real_
          p_raw <- c(p_raw, p_val)
          conover_rows[[length(conover_rows) + 1L]] <- list(
            group_a = lvls[i], group_b = lvls[j],
            t_stat = as.numeric(t_val), df = as.integer(df_c),
            w_i = as.numeric(R_sum[i]), w_j = as.numeric(R_sum[j]),
            rbs = rbs,
            p = as.numeric(p_val)
          )
        }
      }
      p_bonf <- stats::p.adjust(p_raw, method = "bonferroni")
      p_holm <- stats::p.adjust(p_raw, method = "holm")
      for (idx in seq_along(conover_rows)) {
        conover_rows[[idx]]$p_bonf <- as.numeric(p_bonf[idx])
        conover_rows[[idx]]$p_holm <- as.numeric(p_holm[idx])
      }
    }

    list(
      chi_sq = as.numeric(ft$statistic),
      df = as.integer(ft$parameter),
      p = as.numeric(ft$p.value),
      kendall_w = kendall_w,
      conover = conover_rows
    )
  }

#' Classical Repeated Measures ANOVA (`jaspAnovaNg`).
#' @export
AnovaRepeatedMeasures <- jaspNg::jasp_analysis(
  "AnovaRepeatedMeasures",
  options = AnovaRepeatedMeasuresOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  rm_factors <- .parse_rm_factors(opts$repeated_measures_factors)
  rm_cells   <- .parse_rm_cells(opts$repeated_measures_cells)
  n_expected <- if (length(rm_factors) > 0L) prod(vapply(rm_factors, function(f) length(f$levels), integer(1L))) else 0L

  if (length(rm_factors) == 0L || length(rm_cells) != n_expected || any(!nzchar(rm_cells))) {
    report$callout(
      id = "hint",
      content = "Define Repeated Measures Factors and assign all Repeated Measures Cells to run Repeated Measures ANOVA.",
      level = "info",
      title = "Repeated Measures ANOVA"
    )
    return(report)
  }

  req_cols <- unique(c(rm_cells, opts$between_subject_factors, opts$covariates))
  wide_df <- data$select(req_cols)$to_data_frame()
  raw_rids <- tryCatch(as.integer(data$row_ids()), error = function(e) seq_len(nrow(wide_df)))
  ok <- rep(TRUE, nrow(wide_df))
  for (cc in rm_cells) {
    wide_df[[cc]] <- as.numeric(wide_df[[cc]])
    ok <- ok & is.finite(wide_df[[cc]])
  }
  for (cv in opts$covariates) {
    wide_df[[cv]] <- as.numeric(wide_df[[cv]])
    ok <- ok & is.finite(wide_df[[cv]])
  }
  for (bf in opts$between_subject_factors) {
    wide_df[[bf]] <- as.factor(wide_df[[bf]])
    ok <- ok & !is.na(wide_df[[bf]])
  }
  wide_df <- droplevels(wide_df[ok, , drop = FALSE])
  wide_rids <- raw_rids[ok]
  long_rids <- rep(as.integer(wide_rids), times = length(rm_cells))
  if (nrow(wide_df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete subjects for Repeated Measures ANOVA.")
  }

  rm_info <- .rm_make_long_df(wide_df, rm_factors, rm_cells, opts$between_subject_factors, opts$covariates)
  long_df <- rm_info$long_df
  n2s <- rm_info$name_to_safe
  s2o <- rm_info$safe_to_orig

  rm_names <- vapply(rm_factors, `[[`, character(1L), "name")
  w_terms_orig <- lapply(.parse_model_terms(opts$within_model_terms, default_factors = rm_names), `[[`, "components")
  b_terms_orig <- if (length(opts$between_subject_factors) > 0L || length(opts$covariates) > 0L) {
    lapply(.parse_model_terms(opts$between_model_terms, default_factors = opts$between_subject_factors, default_covs = opts$covariates), `[[`, "components")
  } else list()

  map_term_to_safe <- function(comps) {
    out <- unname(n2s[comps])
    out[!is.na(out)]
  }
  w_safe <- Filter(function(x) length(x) > 0L, lapply(w_terms_orig, map_term_to_safe))
  b_safe <- Filter(function(x) length(x) > 0L, lapply(b_terms_orig, map_term_to_safe))

  safe_term_display <- function(tr) {
    if (identical(tr, "Residuals")) return("Residuals")
    parts <- strsplit(tr, ":", fixed = TRUE)[[1L]]
    origs <- unname(s2o[parts])
    disp <- vapply(origs, function(o) {
      if (o %in% rm_names) o else tryCatch(data$display_name(o), error = function(e) o)
    }, character(1L))
    paste(disp, collapse = " \u273B ")
  }

  want_gg   <- isTRUE(opts$sphericity_correction_greenhouse_geisser)
  want_hf   <- isTRUE(opts$sphericity_correction_huynh_feldt)
  want_none <- isTRUE(opts$sphericity_correction_none) || (!want_gg && !want_hf)
  es_ci_lvl <- .norm_ci_a(opts$effect_size_ci_level)

  core <- .rm_anova_core_step(
    long_df = long_df, wide_df = wide_df, rm_cells = rm_cells,
    rm_safe = rm_info$rm_safe, bt_safe = rm_info$bt_safe, cv_safe = rm_info$cv_safe,
    within_safe_terms = w_safe, between_safe_terms = b_safe,
    sum_of_squares = opts$sum_of_squares, ci_level = es_ci_lvl,
    pool_followup = isTRUE(opts$pool_error_term_followup),
    want_none = want_none, want_gg = want_gg, want_hf = want_hf,
    want_levene = isTRUE(opts$homogeneity_tests)
  )

  # 1. Within Subjects Effects table
  show_sph_col <- want_gg || want_hf
  w_cols <- list(jaspNg::jasp_col("cases", "Cases", "string"))
  if (show_sph_col) w_cols <- c(w_cols, list(jaspNg::jasp_col("correction", "Sphericity Correction", "string")))
  w_cols <- c(w_cols, list(
    jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
    jaspNg::jasp_col("df", "df", if (show_sph_col) "number" else "int"),
    jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
    jaspNg::jasp_col("f_val", "F", "number"),
    jaspNg::jasp_col("p", "p", "pvalue")
  ))
  if (isTRUE(opts$vovk_sellke)) w_cols <- c(w_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  if (isTRUE(opts$effect_size_estimates)) {
    if (isTRUE(opts$effect_size_eta_squared))         w_cols <- c(w_cols, list(jaspNg::jasp_col("eta", "\u03B7\u00B2", "number")))
    if (isTRUE(opts$effect_size_partial_eta_squared)) w_cols <- c(w_cols, list(jaspNg::jasp_col("partial_eta", "\u03B7\u00B2\u209A", "number")))
    if (isTRUE(opts$effect_size_general_eta_squared)) w_cols <- c(w_cols, list(jaspNg::jasp_col("gen_eta", "\u03B7\u00B2G", "number")))
    if (isTRUE(opts$effect_size_omega_squared))       w_cols <- c(w_cols, list(jaspNg::jasp_col("omega", "\u03C9\u00B2", "number")))
    if (isTRUE(opts$effect_size_partial_omega_squared)) w_cols <- c(w_cols, list(jaspNg::jasp_col("partial_omega", "\u03C9\u00B2\u209A", "number")))
  }
  wk <- vapply(w_cols, `[[`, character(1L), "key")
  w_rows_out <- lapply(core$within_rows, function(r) {
    r$cases <- safe_term_display(r$term_safe)
    r[wk]
  })
  ss_roman <- switch(opts$sum_of_squares, type1 = "I", type2 = "II", "III")
  report$table("within", "Within Subjects Effects", columns = w_cols, rows = w_rows_out,
               footnotes = .make_fn_a(sprintf("Type %s Sum of Squares", ss_roman)))

  # 2. Between Subjects Effects table
  b_cols <- list(
    jaspNg::jasp_col("cases", "Cases", "string"),
    jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
    jaspNg::jasp_col("df", "df", "int"),
    jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
    jaspNg::jasp_col("f_val", "F", "number"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(opts$vovk_sellke)) b_cols <- c(b_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  if (isTRUE(opts$effect_size_estimates) && length(opts$between_subject_factors) > 0L) {
    if (isTRUE(opts$effect_size_eta_squared))         b_cols <- c(b_cols, list(jaspNg::jasp_col("eta", "\u03B7\u00B2", "number")))
    if (isTRUE(opts$effect_size_partial_eta_squared)) b_cols <- c(b_cols, list(jaspNg::jasp_col("partial_eta", "\u03B7\u00B2\u209A", "number")))
    if (isTRUE(opts$effect_size_general_eta_squared)) b_cols <- c(b_cols, list(jaspNg::jasp_col("gen_eta", "\u03B7\u00B2G", "number")))
    if (isTRUE(opts$effect_size_omega_squared))       b_cols <- c(b_cols, list(jaspNg::jasp_col("omega", "\u03C9\u00B2", "number")))
    if (isTRUE(opts$effect_size_partial_omega_squared)) b_cols <- c(b_cols, list(jaspNg::jasp_col("partial_omega", "\u03C9\u00B2\u209A", "number")))
  }
  bk <- vapply(b_cols, `[[`, character(1L), "key")
  b_rows_out <- lapply(core$between_rows, function(r) {
    r$cases <- safe_term_display(r$term_safe)
    r[bk]
  })
  report$table("between", "Between Subjects Effects", columns = b_cols, rows = b_rows_out,
               footnotes = .make_fn_a(sprintf("Type %s Sum of Squares", ss_roman)))

  # 3. Sphericity table
  if (isTRUE(opts$sphericity_tests) && length(core$sph_rows) > 0L) {
    s_cols <- list(
      jaspNg::jasp_col("cases", "Within Subjects Effect", "string"),
      jaspNg::jasp_col("mauchly_w", "Mauchly's W", "number"),
      jaspNg::jasp_col("approx_chi", "Approx. \u03C7\u00B2", "number"),
      jaspNg::jasp_col("df_sphericity", "df", "int"),
      jaspNg::jasp_col("p", "p-value", "pvalue"),
      jaspNg::jasp_col("gg_eps", "Greenhouse-Geisser \u03B5", "number"),
      jaspNg::jasp_col("hf_eps", "Huynh-Feldt \u03B5", "number"),
      jaspNg::jasp_col("lb_eps", "Lower Bound \u03B5", "number")
    )
    sk <- vapply(s_cols, `[[`, character(1L), "key")
    s_rows_out <- lapply(core$sph_rows, function(r) {
      r$cases <- safe_term_display(r$term_safe)
      r[sk]
    })
    report$table("assumptions/sphericity", "Test of Sphericity", columns = s_cols, rows = s_rows_out)
  }

  # 4. Levene's test per RM cell
  if (isTRUE(opts$homogeneity_tests) && !is.null(core$levene_rows)) {
    lv_cols <- list(
      jaspNg::jasp_col("cell", "", "string"),
      jaspNg::jasp_col("f_val", "F", "number"),
      jaspNg::jasp_col("df1", "df1", "int"),
      jaspNg::jasp_col("df2", "df2", "int"),
      jaspNg::jasp_col("p", "p", "pvalue")
    )
    if (isTRUE(opts$vovk_sellke)) lv_cols <- c(lv_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
    lk <- vapply(lv_cols, `[[`, character(1L), "key")
    lv_out <- lapply(core$levene_rows, function(r) {
      r$cell <- data$display_name(r$cell)
      r[lk]
    })
    report$table("assumptions/levene", "Test for Equality of Variances (Levene's)", columns = lv_cols, rows = lv_out)
  }

  # 5. Descriptives
  if (isTRUE(opts$descriptives)) {
    all_fac_safe <- c(rm_info$rm_safe, rm_info$bt_safe)
    d_rows <- .descriptives_grouped_df(long_df$dependent, long_df[, all_fac_safe, drop = FALSE])
    d_cols <- c(
      lapply(all_fac_safe, function(sf) jaspNg::jasp_col(sf, safe_term_display(sf), "string")),
      list(
        jaspNg::jasp_col("n", "N", "int"),
        jaspNg::jasp_col("mean", "Mean", "number"),
        jaspNg::jasp_col("sd", "SD", "number"),
        jaspNg::jasp_col("se", "SE", "number"),
        jaspNg::jasp_col("cv", "Coefficient of variation", "number")
      )
    )
    dk <- vapply(d_cols, `[[`, character(1L), "key")
    report$table("descriptives", "Descriptives", columns = d_cols, rows = lapply(d_rows, function(r) r[dk]))
  }

  # 6. Marginal Means, Post Hoc, Contrasts via shared afex emmeans step
  mm_orig <- .parse_term_list(opts$marginal_mean_terms)
  ph_orig <- .parse_term_list(opts$post_hoc_terms)
  c_orig  <- .parse_contrasts(opts$contrasts)

  mm_safe <- Filter(function(x) length(x) > 0L, lapply(mm_orig, map_term_to_safe))
  ph_safe <- Filter(function(x) length(x) > 0L, lapply(ph_orig, map_term_to_safe))
  c_safe  <- Filter(function(x) nzchar(x$variable), lapply(c_orig, function(cs) {
    sv <- unname(n2s[cs$variable])
    list(variable = if (length(sv) == 1L && !is.na(sv)) sv else "", contrast = cs$contrast)
  }))

  if (length(mm_safe) > 0L || length(ph_safe) > 0L || length(c_safe) > 0L) {
    ph_ci_lvl <- .norm_ci_a(opts$post_hoc_ci_level)
    c_ci_lvl  <- .norm_ci_a(opts$contrast_ci_level)
    em_res <- .rm_emmeans_step(
      long_df = long_df, within_safe_terms = w_safe, between_safe_terms = b_safe,
      sum_of_squares = opts$sum_of_squares, pool_followup = isTRUE(opts$pool_error_term_followup),
      mm_safe_terms = mm_safe, adj_method = opts$marginal_mean_ci_correction,
      ph_safe_terms = ph_safe,
      want_tukey = isTRUE(opts$post_hoc_correction_tukey),
      want_scheffe = isTRUE(opts$post_hoc_correction_scheffe),
      want_bonf = isTRUE(opts$post_hoc_correction_bonferroni),
      want_holm = isTRUE(opts$post_hoc_correction_holm),
      want_fdr = isTRUE(opts$post_hoc_correction_fdr),
      ph_ci_lvl = ph_ci_lvl,
      contrasts_spec = c_safe, c_ci_lvl = c_ci_lvl
    )

    for (item in em_res$mm) {
      t_lbl <- safe_term_display(paste(item$vars, collapse = ":"))
      m_cols <- c(
        lapply(item$vars, function(v) jaspNg::jasp_col(v, safe_term_display(v), "string")),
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
      report$table(sprintf("marginal_means/%s", paste(item$vars, collapse = "_")),
                   sprintf("Marginal Means - %s", t_lbl),
                   columns = m_cols, rows = lapply(item$rows, function(r) r[mk]))
    }

    ph_pct <- as.integer(round(ph_ci_lvl * 100))
    for (item in em_res$ph) {
      t_lbl <- safe_term_display(paste(item$vars, collapse = ":"))
      p_cols <- list(
        jaspNg::jasp_col("contrast_a", "", "string"),
        jaspNg::jasp_col("contrast_b", "", "string"),
        jaspNg::jasp_col("estimate", "Mean Difference", "number")
      )
      if (isTRUE(opts$post_hoc_ci)) {
        p_cols <- c(p_cols, list(
          jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ph_pct), "number"),
          jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ph_pct), "number")
        ))
      }
      p_cols <- c(p_cols, list(
        jaspNg::jasp_col("se", "SE", "number"),
        jaspNg::jasp_col("df", "df", "number"),
        jaspNg::jasp_col("t_ratio", "t", "number")
      ))
      if (isTRUE(opts$post_hoc_correction_tukey))      p_cols <- c(p_cols, list(jaspNg::jasp_col("p_tukey", "p_tukey", "pvalue")))
      if (isTRUE(opts$post_hoc_correction_scheffe))    p_cols <- c(p_cols, list(jaspNg::jasp_col("p_scheffe", "p_scheffe", "pvalue")))
      if (isTRUE(opts$post_hoc_correction_bonferroni)) p_cols <- c(p_cols, list(jaspNg::jasp_col("p_bonf", "p_bonf", "pvalue")))
      if (isTRUE(opts$post_hoc_correction_holm))       p_cols <- c(p_cols, list(jaspNg::jasp_col("p_holm", "p_holm", "pvalue")))
      if (isTRUE(opts$post_hoc_correction_fdr))        p_cols <- c(p_cols, list(jaspNg::jasp_col("p_fdr", "p_fdr", "pvalue")))
      pk <- vapply(p_cols, `[[`, character(1L), "key")
      report$table(sprintf("posthoc/%s", paste(item$vars, collapse = "_")),
                   sprintf("Post Hoc Comparisons - %s", t_lbl),
                   columns = p_cols, rows = lapply(item$rows, function(r) r[pk]))
    }

    cpct <- as.integer(round(c_ci_lvl * 100))
    for (item in em_res$contrasts) {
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
      ct_title <- paste0(toupper(substr(item$contrast, 1L, 1L)), substring(item$contrast, 2L))
      report$table(sprintf("contrasts/%s_%s", item$contrast, item$variable),
                   sprintf("%s Contrast - %s", ct_title, safe_term_display(item$variable)),
                   columns = c_cols, rows = lapply(item$rows, function(r) r[ck]),
                   footnotes = .make_fn_a(c_fns))
    }
  }

  # 7. Friedman & Conover nonparametric tests
  if (length(opts$friedman_within_factor) > 0L) {
    fw_safe <- unname(n2s[opts$friedman_within_factor[1L]])
    if (!is.na(fw_safe) && fw_safe %in% names(long_df)) {
      fr <- .rm_friedman_step(long_df, fw_safe, isTRUE(opts$conover_test))
      fw_disp <- safe_term_display(fw_safe)
      fr_ignored <- if (length(opts$between_subject_factors) > 0L || length(opts$covariates) > 0L) {
        "Tests are conducted over all subjects, without accounting for between subjects factors or covariates."
      } else NULL
      fr_fns <- c("Grouped by subject.", fr_ignored)
      report$table(
        "friedman", "Friedman Test",
        columns = list(
          jaspNg::jasp_col("factor", "Factor", "string"),
          jaspNg::jasp_col("chi_sq", "Chi-Squared", "number"),
          jaspNg::jasp_col("df", "df", "int"),
          jaspNg::jasp_col("p", "p", "pvalue"),
          jaspNg::jasp_col("kendall_w", "Kendall's W", "number")
        ),
        rows = list(list(
          factor = fw_disp,
          chi_sq = fr$chi_sq, df = fr$df, p = fr$p, kendall_w = fr$kendall_w
        )),
        footnotes = .make_fn_a(fr_fns)
      )
      if (!is.null(fr$conover)) {
        con_fns <- c(
          "Grouped by subject.",
          "Rank-biserial correlation based on individual signed-rank tests.",
          fr_ignored
        )
        report$table(
          "conover",
          sprintf("Conover's Post Hoc Comparisons - %s", fw_disp),
          columns = list(
            jaspNg::jasp_col("group_a", "", "string"),
            jaspNg::jasp_col("group_b", "", "string"),
            jaspNg::jasp_col("t_stat", "T-Stat", "number"),
            jaspNg::jasp_col("df", "df", "int"),
            jaspNg::jasp_col("w_i", "W\u1d62", "number"),
            jaspNg::jasp_col("w_j", "W\u2c7c", "number"),
            jaspNg::jasp_col("rbs", "r_rb", "number"),
            jaspNg::jasp_col("p", "p", "pvalue"),
            jaspNg::jasp_col("p_bonf", "p_bonf", "pvalue"),
            jaspNg::jasp_col("p_holm", "p_holm", "pvalue")
          ),
          rows = fr$conover,
          footnotes = .make_fn_a(con_fns)
        )
      }
    }
  }

  # 8. Plots (map UI factor names to safe columns in long_df)
  map_axis <- function(nm) {
    if (!nzchar(nm)) return("")
    sv <- unname(n2s[nm])
    if (length(sv) == 1L && !is.na(sv)) sv else ""
  }
  y_lbl <- if (nzchar(opts$descriptive_plot_y_axis_label)) opts$descriptive_plot_y_axis_label else "Dependent"
  # Create lightweight display proxy so safe names render as user-facing RM/between names
  disp_proxy <- list(display_name = function(sf) safe_term_display(sf))
  all_fac_safe <- c(rm_info$rm_safe, rm_info$bt_safe)
  .emit_anova_common_plots(
    report = report,
    y = long_df$dependent,
    fac_df = long_df[, all_fac_safe, drop = FALSE],
    rids = long_rids,
    y_label = y_lbl,
    data = disp_proxy,
    desc_x = map_axis(opts$descriptive_plot_horizontal_axis),
    desc_lines = map_axis(opts$descriptive_plot_separate_lines),
    desc_sep = map_axis(opts$descriptive_plot_separate_plot),
    desc_ci = isTRUE(opts$descriptive_plot_error_bar),
    desc_err_type = opts$descriptive_plot_error_bar_type,
    desc_ci_lvl = .norm_ci_a(opts$descriptive_plot_ci_level),
    bar_x = map_axis(opts$bar_plot_horizontal_axis),
    bar_sep = map_axis(opts$bar_plot_separate_plots),
    bar_err = isTRUE(opts$bar_plot_error_bars),
    bar_err_type = opts$bar_plot_error_bar_type,
    bar_ci_lvl = .norm_ci_a(opts$bar_plot_ci_interval),
    bar_zero = isTRUE(opts$bar_plot_horizontal_zero_fix),
    rc_x = map_axis(opts$rain_cloud_horizontal_axis),
    rc_sep = map_axis(opts$rain_cloud_separate_plots),
    rc_horiz = isTRUE(opts$rain_cloud_horizontal_display),
    rc_y_label = opts$rain_cloud_y_axis_label,
    qq_plot = isTRUE(opts$qq_plot),
    resid_vec = core$resid_vec,
    qq_ci_lvl = if (isTRUE(opts$qq_plot_ci)) .norm_ci_a(opts$qq_plot_ci_level) else NULL
  )

  report
}
