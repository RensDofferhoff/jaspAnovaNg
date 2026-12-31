# Classical ANOVA and ANCOVA (`jaspAnovaNg`) — R NG SDK.
# Wired 1:1 to upstream `Anova.qml` and `Ancova.qml` with full Classic JASP parity.

.anova_shared_option_defs <- function(include_covariates = FALSE) {
  defs <- list(
    dependent      = jaspNg::opt_var(default = ""),
    fixed_factors  = jaspNg::opt_vars(default = character(0), min_levels = 2L),
    random_factors = jaspNg::opt_vars(default = character(0), min_levels = 2L),
    wls_weights    = jaspNg::opt_var(default = "", min_numeric_levels = if (isTRUE(include_covariates)) 2L else NULL),
    model_terms    = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    components     = jaspNg::opt_list(default = list()),
    sum_of_squares = jaspNg::opt_enum(choices = c("type1", "type2", "type3"), default = "type3"),

    # Assumptions
    homogeneity_tests             = jaspNg::opt_bool(default = FALSE),
    homogeneity_correction_none   = jaspNg::opt_bool(default = TRUE),
    homogeneity_correction_brown  = jaspNg::opt_bool(default = FALSE),
    homogeneity_correction_welch  = jaspNg::opt_bool(default = FALSE),
    qq_plot                       = jaspNg::opt_bool(default = FALSE),
    qq_plot_ci                    = jaspNg::opt_bool(default = FALSE),
    qq_plot_ci_level              = jaspNg::opt_ci(default = 0.95),

    # Post Hoc
    post_hoc_terms                           = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    post_hoc_available_terms                 = jaspNg::opt_list(default = list()),
    post_hoc_type_standard                   = jaspNg::opt_bool(default = TRUE),
    post_hoc_type_standard_effect_size       = jaspNg::opt_bool(default = FALSE),
    post_hoc_type_standard_bootstrap         = jaspNg::opt_bool(default = FALSE),
    post_hoc_type_standard_bootstrap_samples = jaspNg::opt_int(default = 1000L, min = 2L, max = 100000L),
    post_hoc_type_games                      = jaspNg::opt_bool(default = FALSE),
    post_hoc_type_dunnet                     = jaspNg::opt_bool(default = FALSE),
    post_hoc_type_dunn                       = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_tukey                = jaspNg::opt_bool(default = TRUE),
    post_hoc_correction_scheffe              = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_bonferroni           = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_holm                 = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_sidak                = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_fdr                  = jaspNg::opt_bool(default = FALSE),
    post_hoc_ci                              = jaspNg::opt_bool(default = FALSE),
    post_hoc_ci_level                        = jaspNg::opt_ci(default = 0.95),
    post_hoc_significance_flag               = jaspNg::opt_bool(default = FALSE),
    post_hoc_conditional_table               = jaspNg::opt_bool(default = FALSE),
    post_hoc_letter_table                    = jaspNg::opt_bool(default = FALSE),
    post_hoc_letter_alpha                    = jaspNg::opt_number(default = 0.05, min = 0.0001, max = 0.9999),

    # Nonparametrics
    kruskal_wallis_available_factors = jaspNg::opt_list(default = list()),
    kruskal_wallis_factors           = jaspNg::opt_vars(default = character(0)),
    kruskal_effect_size_estimates    = jaspNg::opt_bool(default = FALSE),
    kruskal_epsilon                  = jaspNg::opt_bool(default = TRUE),
    kruskal_eta                      = jaspNg::opt_bool(default = FALSE),
    kruskal_ci_level                 = jaspNg::opt_ci(default = 0.95),

    # Export to data
    residuals_saved_to_data        = jaspNg::opt_bool(default = FALSE),
    residuals_saved_to_data_column = jaspNg::opt_string(default = ""),
    residuals_saved_to_data_type   = jaspNg::opt_enum(choices = c("raw", "standardized", "studentized"), default = "raw"),
    predictions_saved_to_data        = jaspNg::opt_bool(default = FALSE),
    predictions_saved_to_data_column = jaspNg::opt_string(default = "")
  )
  if (isTRUE(include_covariates)) {
    defs$covariates <- jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L)
    defs$factor_covariate_independence_check <- jaspNg::opt_bool(default = FALSE)
  }
  do.call(jaspNg::jasp_options, c(
    defs,
    .anova_display_es_opts(),
    .anova_followup_opts(include_rm_pooled = FALSE),
    .anova_desc_plot_opts(classical = TRUE),
    .anova_bar_raincloud_plot_opts(),
    .anova_restricted_opts(),
    .anova_plot_size_opts()
  ))
}

AnovaOptions  <- .anova_shared_option_defs(include_covariates = FALSE)
AncovaOptions <- .anova_shared_option_defs(include_covariates = TRUE)

# ---- Pure computation helpers & CAS steps ----

.anova_reorder_terms <- function(term_comps) {
  term_comps[order(vapply(term_comps, length, integer(1L)))]
}

.anova_fit_lm <- function(df, dep_col, term_comps, wls_col = NULL) {
  old_contr <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(old_contr), add = TRUE)
  form <- jaspNg::jasp_safe_formula(lhs = dep_col, rhs_terms = term_comps, env = environment())
  if (!is.null(wls_col) && nzchar(wls_col) && wls_col %in% names(df)) {
    w_vec <- as.numeric(df[[wls_col]])
    stats::lm(form, data = df, weights = w_vec)
  } else {
    stats::lm(form, data = df)
  }
}

.anova_lm_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df, dep_col, term_comps, wls_col = "") {
    jaspNg::jasp_strip_model_env(.anova_fit_lm(df, dep_col, term_comps, wls_col = wls_col))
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
      jaspNg::jasp_with_sandbox_guards(car::Anova(fit_use, type = 2)),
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
      jaspNg::jasp_with_sandbox_guards(car::Anova(fit_use, type = 3, singular.ok = FALSE)),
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
    .compute_effect_size_dfs(anova_obj, ci_level)
  }

.anova_levene_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, df_facs, fixed_factors) {
    .levene_on_residuals(stats::residuals(fit), df_facs, fixed_factors, int_df = FALSE)
  }

.anova_brown_forsythe_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, dep_col, factor_col) {
    dat <- fit$model
    yv <- as.numeric(dat[[dep_col]])
    g <- droplevels(as.factor(dat[[factor_col]]))
    ys <- max(abs(yv - mean(yv)))
    if (is.finite(ys) && ys > 0) yv <- (yv - mean(yv)) / ys
    n <- length(yv)
    y_n <- as.numeric(tapply(yv, g, length))
    if (length(y_n) < 2L || any(y_n < 2L)) return(NULL)
    y_means <- as.numeric(tapply(yv, g, mean))
    y_vars <- as.numeric(tapply(yv, g, stats::var))
    w_num <- (1.0 - y_n / n) * y_vars
    denom <- sum(w_num)
    if (!is.finite(denom) || denom <= 0.0) return(NULL)
    m <- w_num / denom
    f_val <- sum(y_n * (y_means - mean(yv))^2) / denom
    df1 <- as.numeric(length(y_n) - 1L)
    df2 <- 1.0 / sum(m^2 / (y_n - 1.0))
    list(df1 = df1, df2 = df2, f_val = as.numeric(f_val),
         p = as.numeric(stats::pf(f_val, df1, df2, lower.tail = FALSE)))
  }

.anova_welch_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, dep_col, factor_col) {
    dat <- fit$model
    yv <- as.numeric(dat[[dep_col]])
    ys <- max(abs(yv - mean(yv)))
    if (is.finite(ys) && ys > 0) dat[[dep_col]] <- (yv - mean(yv)) / ys
    one_form <- jaspNg::jasp_safe_formula(lhs = dep_col, rhs_terms = factor_col)
    wt <- tryCatch(stats::oneway.test(one_form, data = dat, var.equal = FALSE), error = function(e) NULL)
    if (is.null(wt)) return(NULL)
    list(df1 = as.numeric(wt$parameter[1L]), df2 = as.numeric(wt$parameter[2L]),
         f_val = as.numeric(wt$statistic), p = as.numeric(wt$p.value))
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

.anova_contrast_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, lvls, v, ct) {
    cmat <- .anova_build_contrast_matrix(lvls, ct)
    if (is.null(cmat)) return(NULL)
    em <- jaspNg::jasp_with_sandbox_guards(
      emmeans::emmeans(fit, jaspNg::jasp_safe_formula(rhs_terms = v)),
      quiet = TRUE
    )
    clist <- stats::setNames(lapply(seq_len(ncol(cmat)), function(j) as.numeric(cmat[, j])), colnames(cmat))
    ct_obj <- emmeans::contrast(em, method = clist)
    list(
      em     = .anova_strip_formula_envs(em),
      ct_obj = .anova_strip_formula_envs(ct_obj),
      clist  = clist,
      sigma  = stats::sigma(fit),
      edf    = stats::df.residual(fit)
    )
  }

.anova_mm_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, vars) {
    em <- jaspNg::jasp_with_sandbox_guards(
      emmeans::emmeans(fit, jaspNg::jasp_safe_formula(rhs_terms = list(vars))),
      quiet = TRUE
    )
    .anova_strip_formula_envs(em)
  }

.anova_ph_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit, vars) {
    em <- jaspNg::jasp_with_sandbox_guards(
      emmeans::emmeans(fit, jaspNg::jasp_safe_formula(rhs_terms = list(vars))),
      quiet = TRUE
    )
    pw <- jaspNg::jasp_with_sandbox_guards(emmeans::contrast(em, method = "pairwise"), quiet = TRUE)
    list(
      em        = .anova_strip_formula_envs(em),
      pw        = .anova_strip_formula_envs(pw),
      clean_ab  = jaspStatsNg::js_emmeans_pairwise_labels(pw_obj = pw, emm_obj = em, vars = vars),
      res_sigma = stats::sigma(fit),
      res_edf   = stats::df.residual(fit)
    )
  }

.anova_dunnett_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(em, vars) {
    dn_obj <- tryCatch(emmeans::contrast(em, method = "trt.vs.ctrl"), error = function(e) NULL)
    if (is.null(dn_obj)) return(NULL)
    list(
      dn_obj  = .anova_strip_formula_envs(dn_obj),
      dn_lbls = jaspStatsNg::js_emmeans_dunnett_labels(pw_obj = dn_obj, emm_obj = em, vars = vars)
    )
  }

.anova_games_howell_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, g) {
    g <- as.factor(g); y <- as.numeric(y)
    lvls <- levels(g); k <- length(lvls)
    if (k < 2L) return(NULL)
    games_rows <- list()
    for (i in seq_len(k - 1L)) {
      for (j in (i + 1L):k) {
        yi <- y[g == lvls[i]]; yj <- y[g == lvls[j]]
        ni <- length(yi); nj <- length(yj)
        if (ni < 2L || nj < 2L) next
        vi <- stats::var(yi); vj <- stats::var(yj)
        se_ij <- sqrt(vi / ni + vj / nj)
        diff_ij <- mean(yi) - mean(yj)
        df_ij <- (vi / ni + vj / nj)^2 / ((vi / ni)^2 / (ni - 1) + (vj / nj)^2 / (nj - 1))
        t_ij <- if (se_ij > 0) diff_ij / se_ij else NA_real_
        q_ij <- abs(t_ij) * sqrt(2)
        p_ij <- if (is.finite(q_ij)) stats::ptukey(q_ij, nmeans = k, df = df_ij, lower.tail = FALSE) else NA_real_
        games_rows[[length(games_rows) + 1L]] <- list(
          contrast_a = lvls[i], contrast_b = lvls[j],
          estimate = diff_ij, se = se_ij, df = df_ij, t_ratio = t_ij, p_tukey = p_ij
        )
      }
    }
    games_rows
  }

.anova_simple_effects_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df, dep_col, term_comps, sum_of_squares, wls_col,
           full_ms, full_df, simple_factor, mod1, mod2) {
    mods <- c(mod1, if (nzchar(mod2)) mod2)
    lvls_list <- stats::setNames(
      lapply(mods, function(m) jaspNg::jasp_factor_levels(df[[m]], observed_only = TRUE)),
      mods
    )
    grid <- .jasp_expand_grid(lvls_list)
    red_terms <- Filter(function(comps) !any(comps %in% mods), term_comps)
    if (length(red_terms) == 0L) red_terms <- list(simple_factor)

    na_stats <- list(sum_sq = NA_real_, df = NA_real_, mean_sq = NA_real_,
                     f_val = NA_real_, p = NA_real_, partial_eta = NA_real_, partial_omega = NA_real_)
    lapply(seq_len(nrow(grid)), function(r) {
      mask <- rep(TRUE, nrow(df))
      row_obj <- list(mod1 = as.character(grid[[1L]][r]))
      if (length(mods) == 2L) row_obj$mod2 <- as.character(grid[[2L]][r])
      for (m in mods) mask <- mask & (as.character(df[[m]]) == as.character(grid[[m]][r]))
      sub_df <- droplevels(df[mask, , drop = FALSE])
      if (nrow(sub_df) < 2L || nlevels(as.factor(sub_df[[simple_factor]])) < 2L) {
        return(c(row_obj, na_stats))
      }
      stab <- tryCatch(.anova_compute_anova_obj(.anova_fit_lm(sub_df, dep_col, red_terms, wls_col = wls_col), sum_of_squares),
                       error = function(e) NULL)
      if (is.null(stab)) return(c(row_obj, na_stats))
      k <- match(.term_key_canon(simple_factor), vapply(rownames(stab), .term_key_canon, character(1L)))
      d1 <- as.numeric(stab[k, "Df"])
      ms <- as.numeric(stab[k, "Mean Sq"])
      fv <- ms / full_ms
      c(row_obj, list(
        sum_sq        = as.numeric(stab[k, "Sum Sq"]),
        df            = d1,
        mean_sq       = ms,
        f_val         = fv,
        p             = stats::pf(fv, d1, full_df, lower.tail = FALSE),
        partial_eta   = (fv * d1) / (fv * d1 + full_df),
        partial_omega = max((d1 * (fv - 1)) / (d1 * (fv - 1) + full_df + d1 + 1), 0)
      ))
    })
  }

.anova_kruskal_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, g, fac) {
    y <- as.numeric(y); g <- droplevels(as.factor(g))
    n <- length(y); kt <- stats::kruskal.test(y ~ g)
    H <- as.numeric(kt$statistic); k <- nlevels(g)
    list(
      factor     = fac,
      statistic  = H,
      df         = as.integer(kt$parameter),
      p          = as.numeric(kt$p.value),
      epsilon_sq = H / ((n^2 - 1) / (n + 1)),
      eta_sq     = max((H - k + 1) / (n - k), 0)
    )
  }

.anova_kw_eps_boot_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(y, g, ci_level) {
    tryCatch({
      obj <- jaspNg::jasp_with_seed(1L, jaspNg::jasp_with_sandbox_guards(
        effectsize::rank_epsilon_squared(as.numeric(y), droplevels(as.factor(g)),
                                         ci = ci_level, alternative = "two.sided", iterations = 1000L),
        quiet = TRUE
      ))
      list(est = as.numeric(obj$rank_epsilon_squared[1L]), lo = as.numeric(obj$CI_low[1L]), hi = as.numeric(obj$CI_high[1L]))
    }, error = function(e) NULL)
  }

.anova_kw_eta_boot_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(y, g, ci_level) {
    tryCatch({
      obj <- jaspNg::jasp_with_seed(1L, jaspNg::jasp_with_sandbox_guards(
        effectsize::rank_eta_squared(as.numeric(y), droplevels(as.factor(g)),
                                     ci = ci_level, alternative = "two.sided", iterations = 1000L),
        quiet = TRUE
      ))
      list(est = as.numeric(obj$rank_eta_squared[1L]), lo = as.numeric(obj$CI_low[1L]), hi = as.numeric(obj$CI_high[1L]))
    }, error = function(e) NULL)
  }

.anova_dunn_item_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, g, fac) {
    y <- as.numeric(y); g <- droplevels(as.factor(g))
    lvls <- levels(g); n_lvls <- length(lvls)
    if (n_lvls < 2L) return(NULL)
    n_per <- as.numeric(table(g)); big_n <- sum(n_per)
    full_ranks <- rank(y)
    mean_r <- vapply(lvls, function(lv) mean(full_ranks[g == lv]), numeric(1L))
    tab <- table(full_ranks); ties <- tab[tab > 1L]
    n_ties <- if (length(ties) > 0L) sum(ties^3 - ties) else 0.0

    rows <- list(); p_all <- numeric(0)
    for (i in seq_len(n_lvls - 1L)) {
      for (j in (i + 1L):n_lvls) {
        sigma_ab <- sqrt(((big_n * (big_n + 1)) / 12 - n_ties / (12 * (big_n - 1))) * (1 / n_per[i] + 1 / n_per[j]))
        z_ab <- if (is.finite(sigma_ab) && sigma_ab > 0) (mean_r[i] - mean_r[j]) / sigma_ab else NA_real_
        p_ab <- if (is.finite(z_ab)) 2 * stats::pnorm(abs(z_ab), lower.tail = FALSE) else NA_real_
        u_stat <- suppressWarnings(stats::wilcox.test(y[g == lvls[i]], y[g == lvls[j]])$statistic)
        p_all <- c(p_all, p_ab)
        rows[[length(rows) + 1L]] <- list(
          comparison = paste0(lvls[i], " - ", lvls[j]),
          z = as.numeric(z_ab), w_i = as.numeric(mean_r[i]), w_j = as.numeric(mean_r[j]),
          rbs = as.numeric((2 * u_stat) / (n_per[i] * n_per[j]) - 1), p = as.numeric(p_ab)
        )
      }
    }
    p_bonf <- jaspStatsNg::js_p_adjust(p_all, method = "bonferroni")
    p_holm <- jaspStatsNg::js_p_adjust(p_all, method = "holm")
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

  term_comps <- .anova_reorder_terms(jaspNg::jasp_parse_model_terms(
    opts$model_terms, default_factors = opts$fixed_factors, default_covs = covs, include_nuisance = FALSE
  ))
  if (length(term_comps) == 0L) {
    jaspNg::jasp_validation_error("At least one model term is required.")
  }

  dep_col <- opts$dependent
  dep_disp <- data$display_name(dep_col)
  wls_col <- if (nzchar(opts$wls_weights)) opts$wls_weights else ""

  clean <- .clean_anova_df(data, num_cols = c(dep_col, covs), fac_cols = opts$fixed_factors,
                           pos_cols = if (nzchar(wls_col)) wls_col else character(0))
  df_clean <- clean$df; ok <- clean$ok; rids_clean <- clean$rids; raw_rids <- clean$raw_rids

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
  es_ci_lvl <- opts$effect_size_ci_level

  lm_fit <- .anova_lm_fit_step(df = df_clean, dep_col = dep_col, term_comps = term_comps, wls_col = wls_col)
  core   <- .anova_table_step(fit = lm_fit, term_comps = term_comps, sum_of_squares = opts$sum_of_squares)
  es_res <- if (isTRUE(opts$effect_size_estimates)) .anova_effect_sizes_step(anova_obj = core$anova_obj, ci_level = es_ci_lvl) else NULL

  lbls <- c(term_labels, "Residuals")[core$keep_pos]
  res_ord <- core$res_ord
  rn_ord <- rownames(res_ord)
  ss_res <- as.numeric(res_ord["Residuals", "Sum Sq"])

  build_rows <- function(df_tab, corr_name) {
    lapply(seq_len(nrow(df_tab)), function(i) {
      is_res <- identical(lbls[i], "Residuals")
      p_val <- if (is_res) NA_real_ else as.numeric(df_tab[i, "Pr(>F)"])
      e1 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else .es_lookup(es_res$eta_df, rn_ord[i])
      e2 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else .es_lookup(es_res$peta_df, rn_ord[i])
      o1 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else .es_lookup(es_res$omg_df, rn_ord[i])
      o2 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else .es_lookup(es_res$pomg_df, rn_ord[i])
      ss_i <- as.numeric(df_tab[i, "Sum Sq"])
      list(
        correction       = if (i == 1L) corr_name else "",
        cases            = lbls[i],
        sum_sq           = ss_i,
        df               = as.numeric(df_tab[i, "Df"]),
        mean_sq          = as.numeric(df_tab[i, "Mean Sq"]),
        f_val            = if (is_res) NA_real_ else as.numeric(df_tab[i, "F value"]),
        p                = p_val,
        mpr              = if (is_res) NA_real_ else jaspStatsNg::js_vovk_sellke_mpr(p_val),
        eta              = e1[1L], eta_lo = e1[2L], eta_hi = e1[3L],
        partial_eta      = e2[1L], partial_eta_lo = e2[2L], partial_eta_hi = e2[3L],
        omega            = if (is.finite(o1[1L])) max(o1[1L], 0) else NA_real_, omega_lo = o1[2L], omega_hi = o1[3L],
        partial_omega    = if (is.finite(o2[1L])) max(o2[1L], 0) else NA_real_, partial_omega_lo = o2[2L], partial_omega_hi = o2[3L],
        gen_eta          = if (is_res) NA_real_ else ss_i / (ss_i + ss_res)
      )
    })
  }

  patch_oneway <- function(stat_obj, corr_name) {
    if (is.null(stat_obj)) return(list())
    df_t <- res_ord
    df_t[1L, "Df"] <- stat_obj$df1; df_t[1L, "F value"] <- stat_obj$f_val; df_t[1L, "Pr(>F)"] <- stat_obj$p
    df_t[nrow(df_t), "Df"] <- stat_obj$df2
    df_t[["Mean Sq"]] <- df_t[["Sum Sq"]] / df_t[["Df"]]
    build_rows(df_t, corr_name)
  }

  all_rows <- if (isTRUE(want_none)) build_rows(res_ord, "None") else list()
  if (length(term_comps) == 1L && length(term_comps[[1L]]) == 1L) {
    one_fac <- term_comps[[1L]]
    if (isTRUE(want_brown)) all_rows <- c(all_rows, patch_oneway(.anova_brown_forsythe_step(lm_fit, dep_col, one_fac), "Brown-Forsythe"))
    if (isTRUE(want_welch)) all_rows <- c(all_rows, patch_oneway(.anova_welch_step(lm_fit, dep_col, one_fac), "Welch"))
  }

  # 1. Main ANOVA / ANCOVA table
  show_corr <- !is_ancova && (want_brown || want_welch)
  cols <- c(
    if (show_corr) list(jaspNg::jasp_col("correction", "Homogeneity Correction", "string")),
    list(
      jaspNg::jasp_col("cases", "Cases", "string"),
      jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
      jaspNg::jasp_col("df", "df", if (show_corr) "number" else "int"),
      jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
      jaspNg::jasp_col("f_val", "F", "number"),
      jaspNg::jasp_col("p", "p", "pvalue")
    )
  )
  if (isTRUE(opts$vovk_sellke)) cols <- c(cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
  if (isTRUE(opts$effect_size_estimates)) {
    cols <- .append_es_cols(cols, opts, with_ci = isTRUE(opts$effect_size_ci),
                            es_pct = as.integer(round(es_ci_lvl * 100)), gen_eta_after_peta = FALSE)
  }
  ss_roman <- switch(opts$sum_of_squares, type1 = "I", type2 = "II", "III")
  .emit_table_cols(report, "anova", sprintf("%s - %s", analysis_label, dep_disp), cols, all_rows,
                   footnotes = sprintf("Type %s Sum of Squares", ss_roman))

  # 2. Descriptives
  if (isTRUE(opts$descriptives) && length(opts$fixed_factors) > 0L) {
    .emit_descriptives_table(
      report, df_clean[[dep_col]], df_clean[, opts$fixed_factors, drop = FALSE],
      disp_fn = function(fn) data$display_name(fn),
      title = sprintf("Descriptives - %s", dep_disp)
    )
  }

  # 3. Assumptions: Levene's test & Factor-Covariate Independence Check
  if (isTRUE(opts$homogeneity_tests) && length(opts$fixed_factors) > 0L) {
    lv_row <- .anova_levene_step(fit = lm_fit, df_facs = df_clean[, opts$fixed_factors, drop = FALSE], fixed_factors = opts$fixed_factors)
    lv_cols <- list(
      jaspNg::jasp_col("f_val", "F", "number"),
      jaspNg::jasp_col("df1", "df1", "number"),
      jaspNg::jasp_col("df2", "df2", "number"),
      jaspNg::jasp_col("p", "p", "pvalue")
    )
    if (isTRUE(opts$vovk_sellke)) lv_cols <- c(lv_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
    .emit_table_cols(report, "assumptions/levene", "Test for Equality of Variances (Levene's)", lv_cols, list(lv_row))
  }

  if (is_ancova && isTRUE(opts$factor_covariate_independence_check) && length(covs) > 0L && length(opts$fixed_factors) > 0L) {
    f_terms <- jaspNg::jasp_parse_model_terms(list(), default_factors = opts$fixed_factors, include_nuisance = FALSE)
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
      sub_cols <- unique(c(cv, opts$fixed_factors, if (nzchar(wls_col)) wls_col))
      c_res <- .anova_independence_cov_step(df_sub = df_clean[, sub_cols, drop = FALSE], cov_col = cv,
                                            f_terms = f_terms, sum_of_squares = opts$sum_of_squares, wls_col = wls_col)
      c_lbls <- f_lbls[c_res$keep_pos]
      ind_rows <- lapply(seq_along(c_lbls), function(i) {
        is_res <- identical(c_lbls[i], "Residuals")
        list(cases = c_lbls[i], sum_sq = c_res$sum_sq[i], df = c_res$df[i], mean_sq = c_res$mean_sq[i],
             f_val = if (is_res) NA_real_ else c_res$f_val[i], p = if (is_res) NA_real_ else c_res$p[i])
      })
      report$table(sprintf("assumptions/independence_%s", jaspNg::jasp_slug_id(cv)),
                   sprintf("Factor-Covariate Independence Check - %s", data$display_name(cv)),
                   columns = ind_cols, rows = ind_rows)
    }
  }

  # 4. Contrasts (per-item CAS loop outside)
  for (cs in .parse_contrasts(opts$contrasts)) {
    v <- cs$variable; ct <- cs$contrast
    if (!(v %in% names(df_clean))) next
    lvls <- jaspNg::jasp_factor_levels(df_clean[[v]], observed_only = TRUE)
    c_raw <- .anova_contrast_item_step(fit = lm_fit, lvls = lvls, v = v, ct = ct)
    if (is.null(c_raw)) next
    ct_title <- paste0(toupper(substr(ct, 1L, 1L)), substring(ct, 2L))
    .emit_contrast_table(report, sprintf("contrasts/%s_%s", ct, jaspNg::jasp_slug_id(v)),
                         sprintf("%s Contrast - %s", ct_title, data$display_name(v)),
                         c_raw, opts, fallback_d = TRUE)
  }

  # 5. Post Hoc Comparisons (per-item CAS loop outside)
  ph_terms <- opts$post_hoc_terms
  if (length(ph_terms) > 0L) {
    ph_ci_lvl <- opts$post_hoc_ci_level
    for (vars in ph_terms) {
      vars <- vars[vars %in% names(df_clean)]
      if (length(vars) == 0L) next
      t_lbl <- .term_display_str(vars, data)
      t_id  <- jaspNg::jasp_slug_id(paste(vars, collapse = "_"))

      if (isTRUE(opts$post_hoc_type_standard)) {
        ph_raw <- .anova_ph_item_step(fit = lm_fit, vars = vars)
        .emit_emmeans_posthoc_table(report, sprintf("posthoc/%s", t_id), sprintf("Post Hoc Comparisons - %s", t_lbl),
                                    ph_raw, opts, base_adjust = "tukey", ci_overtitle = TRUE, allow_sidak = TRUE, allow_es = TRUE)
      }

      if (isTRUE(opts$post_hoc_type_dunnet) && length(vars) == 1L) {
        em_dn <- .anova_mm_item_step(fit = lm_fit, vars = vars)
        dn_raw <- .anova_dunnett_item_step(em = em_dn, vars = vars)
        if (!is.null(dn_raw)) {
          dn <- tryCatch(as.data.frame(summary(dn_raw$dn_obj, adjust = "dunnettx", infer = c(TRUE, TRUE), level = ph_ci_lvl)), error = function(e) NULL)
          if (!is.null(dn) && nrow(dn) > 0L) {
            dunnet_rows <- lapply(seq_len(nrow(dn)), function(r) list(
              comparison = dn_raw$dn_lbls[r], estimate = as.numeric(dn$estimate[r]), se = as.numeric(dn$SE[r]),
              df = as.numeric(dn$df[r]), t_ratio = as.numeric(dn$t.ratio[r]), p_dunnet = as.numeric(dn$p.value[r])
            ))
            report$table(
              sprintf("posthoc/dunnett_%s", t_id), sprintf("Dunnett Post Hoc Comparisons - %s", t_lbl),
              columns = list(
                jaspNg::jasp_col("comparison", "Comparison", "string"),
                jaspNg::jasp_col("estimate", "Mean Difference", "number"),
                jaspNg::jasp_col("se", "SE", "number"),
                jaspNg::jasp_col("df", "df", "number"),
                jaspNg::jasp_col("t_ratio", "t", "number"),
                jaspNg::jasp_col("p_dunnet", "p_dunnett", "pvalue")
              ),
              rows = dunnet_rows
            )
          }
        }
      }

      if (isTRUE(opts$post_hoc_type_games) && length(vars) == 1L) {
        gh_rows <- .anova_games_howell_item_step(y = df_clean[[dep_col]], g = df_clean[[vars[1L]]])
        if (!is.null(gh_rows) && length(gh_rows) > 0L) {
          report$table(
            sprintf("posthoc/games_howell_%s", t_id), sprintf("Games-Howell Post Hoc Comparisons - %s", t_lbl),
            columns = list(
              jaspNg::jasp_col("contrast_a", "", "string"),
              jaspNg::jasp_col("contrast_b", "", "string"),
              jaspNg::jasp_col("estimate", "Mean Difference", "number"),
              jaspNg::jasp_col("se", "SE", "number"),
              jaspNg::jasp_col("df", "df", "number"),
              jaspNg::jasp_col("t_ratio", "t", "number"),
              jaspNg::jasp_col("p_tukey", "p_tukey", "pvalue")
            ),
            rows = gh_rows,
            footnotes = "Results based on uncorrected means."
          )
        }
      }
    }
  }

  # 6. Marginal Means (per-item CAS loop outside)
  for (vars in opts$marginal_mean_terms) {
    vars <- vars[vars %in% names(df_clean)]
    if (length(vars) == 0L) next
    em <- .anova_mm_item_step(fit = lm_fit, vars = vars)
    .emit_marginal_means_table(
      report,
      sprintf("marginal_means/%s", jaspNg::jasp_slug_id(paste(vars, collapse = "_"))),
      sprintf("Marginal Means - %s", .term_display_str(vars, data)),
      em, vars, df_clean, disp_fn = function(v) data$display_name(v), opts = opts
    )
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
      mod1 = opts$simple_main_effect_moderator_factor_one, mod2 = mod2
    )
    se_cols <- c(
      list(jaspNg::jasp_col("mod1", sprintf("Level of %s", data$display_name(opts$simple_main_effect_moderator_factor_one)), "string")),
      if (nzchar(mod2)) list(jaspNg::jasp_col("mod2", sprintf("Level of %s", data$display_name(mod2)), "string")),
      list(
        jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
        jaspNg::jasp_col("df", "df", "int"),
        jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
        jaspNg::jasp_col("f_val", "F", "number"),
        jaspNg::jasp_col("p", "p", "pvalue")
      )
    )
    if (isTRUE(opts$simple_effect_size_estimates)) {
      if (isTRUE(opts$simple_effect_size_partial_eta_squared))   se_cols <- c(se_cols, list(jaspNg::jasp_col("partial_eta", "\u03B7\u00B2\u209A", "number")))
      if (isTRUE(opts$simple_effect_size_partial_omega_squared)) se_cols <- c(se_cols, list(jaspNg::jasp_col("partial_omega", "\u03C9\u00B2\u209A", "number")))
    }
    .emit_table_cols(report, "simple_effects", sprintf("Simple Main Effects - %s", data$display_name(opts$simple_main_effect_factor)),
                     se_cols, se_rows)
  }

  # 8. Kruskal-Wallis Nonparametric test & Dunn's Post Hoc Comparisons
  kw_model_vars <- unique(c(unlist(term_comps, use.names = FALSE), covs, opts$kruskal_wallis_factors))
  kw_model_vars <- kw_model_vars[nzchar(kw_model_vars)]
  kw_ignored_note <- if (length(kw_model_vars) >= 2L) {
    "Tests are conducted separately for each factor, without accounting for the other factors or covariates."
  } else NULL

  if (length(opts$kruskal_wallis_factors) > 0L) {
    kw_ci_lvl <- opts$kruskal_ci_level
    kw_pct <- as.integer(round(kw_ci_lvl * 100))
    want_kw_eps <- isTRUE(opts$kruskal_effect_size_estimates) && isTRUE(opts$kruskal_epsilon)
    want_kw_eta <- isTRUE(opts$kruskal_effect_size_estimates) && isTRUE(opts$kruskal_eta)
    y_kw <- df_clean[[dep_col]]
    kw_rows <- list()
    for (fac in opts$kruskal_wallis_factors) {
      if (!(fac %in% names(df_clean))) next
      g_kw <- df_clean[[fac]]
      r_kw <- .anova_kruskal_item_step(y = y_kw, g = g_kw, fac = fac)
      r_kw$lower_epsi_ci <- r_kw$upper_epsi_ci <- r_kw$lower_eta_ci <- r_kw$upper_eta_ci <- NA_real_
      if (want_kw_eps) {
        eps_obj <- .anova_kw_eps_boot_step(y = y_kw, g = g_kw, ci_level = kw_ci_lvl)
        if (!is.null(eps_obj)) { r_kw$epsilon_sq <- eps_obj$est; r_kw$lower_epsi_ci <- eps_obj$lo; r_kw$upper_epsi_ci <- eps_obj$hi }
      }
      if (want_kw_eta) {
        eta_obj <- .anova_kw_eta_boot_step(y = y_kw, g = g_kw, ci_level = kw_ci_lvl)
        if (!is.null(eta_obj)) { r_kw$eta_sq <- eta_obj$est; r_kw$lower_eta_ci <- eta_obj$lo; r_kw$upper_eta_ci <- eta_obj$hi }
      }
      r_kw$factor <- data$display_name(r_kw$factor)
      kw_rows[[length(kw_rows) + 1L]] <- r_kw
    }
    if (length(kw_rows) > 0L) {
      kw_cols <- list(
        jaspNg::jasp_col("factor", "Factor", "string"),
        jaspNg::jasp_col("statistic", "Statistic", "number"),
        jaspNg::jasp_col("df", "df", "int"),
        jaspNg::jasp_col("p", "p", "pvalue")
      )
      if (want_kw_eps) {
        ov_eps <- sprintf("%d%% CI for Rank \u03B5\u00B2", kw_pct)
        kw_cols <- c(kw_cols, list(
          jaspNg::jasp_col("epsilon_sq", "Rank \u03B5\u00B2", "number"),
          jaspNg::jasp_col("lower_epsi_ci", "Lower", "number", overtitle = ov_eps),
          jaspNg::jasp_col("upper_epsi_ci", "Upper", "number", overtitle = ov_eps)
        ))
      }
      if (want_kw_eta) {
        ov_eta <- sprintf("%d%% CI for Rank \u03B7\u00B2", kw_pct)
        kw_cols <- c(kw_cols, list(
          jaspNg::jasp_col("eta_sq", "Rank \u03B7\u00B2", "number"),
          jaspNg::jasp_col("lower_eta_ci", "Lower", "number", overtitle = ov_eta),
          jaspNg::jasp_col("upper_eta_ci", "Upper", "number", overtitle = ov_eta)
        ))
      }
      .emit_table_cols(report, "kruskal", "Kruskal-Wallis Test", kw_cols, kw_rows, footnotes = kw_ignored_note)
    }
  }

  if (isTRUE(opts$post_hoc_type_dunn)) {
    dunn_facs <- if (length(opts$kruskal_wallis_factors) > 0L) {
      opts$kruskal_wallis_factors
    } else {
      unique(unlist(Filter(function(v) length(v) == 1L, ph_terms), use.names = FALSE))
    }
    dunn_fns <- c("Rank-biserial correlation based on individual Mann-Whitney tests.", kw_ignored_note)
    for (fac in dunn_facs) {
      if (!(fac %in% names(df_clean))) next
      item <- .anova_dunn_item_step(y = df_clean[[dep_col]], g = df_clean[[fac]], fac = fac)
      if (is.null(item)) next
      report$table(
        sprintf("dunn/%s", jaspNg::jasp_slug_id(item$factor)),
        sprintf("Dunn's Post Hoc Comparisons - %s", data$display_name(item$factor)),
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
        footnotes = dunn_fns
      )
    }
  }

  # 9. Export residuals / predictions columns to dataset
  if (isTRUE(opts$residuals_saved_to_data) && nzchar(opts$residuals_saved_to_data_column)) {
    full_vec <- rep(NA_real_, clean$n_raw)
    full_vec[ok] <- switch(opts$residuals_saved_to_data_type,
                           standardized = core$std_residuals,
                           studentized  = core$stud_residuals,
                           core$raw_residuals)
    jaspNg::jasp_emit_output_column(
      report, target = data, key = "residuals", name = opts$residuals_saved_to_data_column,
      values = full_vec, row_ids = raw_rids, column_type = "scale"
    )
  }
  if (isTRUE(opts$predictions_saved_to_data) && nzchar(opts$predictions_saved_to_data_column)) {
    full_vec <- rep(NA_real_, clean$n_raw)
    full_vec[ok] <- core$fitted
    jaspNg::jasp_emit_output_column(
      report, target = data, key = "predictions", name = opts$predictions_saved_to_data_column,
      values = full_vec, row_ids = raw_rids, column_type = "scale"
    )
  }

  # 10. Plots (Vega-Lite v6 via jaspGraphsNg)
  plot_facs <- intersect(unique(c(opts$fixed_factors, opts$random_factors)), names(df_clean))
  .emit_anova_common_plots(
    report = report, y = df_clean[[dep_col]], fac_df = df_clean[, plot_facs, drop = FALSE],
    rids = rids_clean, y_label = dep_disp, data = data,
    desc_x = opts$descriptive_plot_horizontal_axis, desc_lines = opts$descriptive_plot_separate_lines,
    desc_sep = opts$descriptive_plot_separate_plot, desc_ci = isTRUE(opts$descriptive_plot_error_bar),
    desc_err_type = opts$descriptive_plot_error_bar_type, desc_ci_lvl = opts$descriptive_plot_ci_level,
    bar_x = opts$bar_plot_horizontal_axis, bar_sep = opts$bar_plot_separate_plots,
    bar_err = isTRUE(opts$bar_plot_error_bars), bar_err_type = opts$bar_plot_error_bar_type,
    bar_ci_lvl = opts$bar_plot_ci_interval, bar_zero = isTRUE(opts$bar_plot_horizontal_zero_fix),
    rc_x = opts$rain_cloud_horizontal_axis, rc_sep = opts$rain_cloud_separate_plots,
    rc_horiz = isTRUE(opts$rain_cloud_horizontal_display), rc_y_label = opts$rain_cloud_y_axis_label,
    qq_plot = isTRUE(opts$qq_plot), resid_vec = core$std_residuals,
    qq_ci_lvl = if (isTRUE(opts$qq_plot_ci)) opts$qq_plot_ci_level else NULL
  )

  report
}

#' Classical ANOVA (`jaspAnovaNg`).
#' @export
Anova <- jaspNg::jasp_analysis("Anova", options = AnovaOptions, input_mode = "single") %jasp%
  function(data, opts) .run_anova_ancova(data, opts, is_ancova = FALSE)

#' Classical ANCOVA (`jaspAnovaNg`).
#' @export
Ancova <- jaspNg::jasp_analysis("Ancova", options = AncovaOptions, input_mode = "single") %jasp%
  function(data, opts) .run_anova_ancova(data, opts, is_ancova = TRUE)
