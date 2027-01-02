# Classical Repeated Measures ANOVA (`jaspAnovaNg`) — R NG SDK.
# Wired 1:1 to upstream `AnovaRepeatedMeasures.qml` with full Classic JASP parity.

AnovaRepeatedMeasuresOptions <- do.call(jaspNg::jasp_options, c(
  list(
    repeated_measures_factors = jaspNg::opt_list(default = list()),
    repeated_measures_cells   = jaspNg::opt_list(default = list()),
    between_subject_factors   = jaspNg::opt_vars(default = character(0), min_levels = 2L),
    covariates                = jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L),
    within_model_terms        = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    between_model_terms       = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    within_components         = jaspNg::opt_list(default = list()),
    between_components        = jaspNg::opt_list(default = list()),
    sum_of_squares            = jaspNg::opt_enum(choices = c("type1", "type2", "type3"), default = "type3"),
    pool_error_term_followup  = jaspNg::opt_bool(default = FALSE),

    # Assumptions & Sphericity
    sphericity_tests                         = jaspNg::opt_bool(default = FALSE),
    sphericity_correction_none               = jaspNg::opt_bool(default = TRUE),
    sphericity_correction_greenhouse_geisser = jaspNg::opt_bool(default = FALSE),
    sphericity_correction_huynh_feldt        = jaspNg::opt_bool(default = FALSE),
    homogeneity_tests                        = jaspNg::opt_bool(default = FALSE),
    qq_plot                                  = jaspNg::opt_bool(default = FALSE),
    qq_plot_ci                               = jaspNg::opt_bool(default = FALSE),
    qq_plot_ci_level                         = jaspNg::opt_ci(default = 0.95),

    # Post Hoc
    post_hoc_available_terms       = jaspNg::opt_list(default = list()),
    post_hoc_terms                 = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    post_hoc_correction_tukey      = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_scheffe    = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_bonferroni = jaspNg::opt_bool(default = FALSE),
    post_hoc_correction_holm       = jaspNg::opt_bool(default = TRUE),
    post_hoc_correction_fdr        = jaspNg::opt_bool(default = FALSE),
    post_hoc_effect_size           = jaspNg::opt_bool(default = FALSE),
    post_hoc_ci                    = jaspNg::opt_bool(default = FALSE),
    post_hoc_ci_level              = jaspNg::opt_ci(default = 0.95),
    post_hoc_significance_flag     = jaspNg::opt_bool(default = FALSE),
    post_hoc_conditional_table     = jaspNg::opt_bool(default = FALSE),
    post_hoc_letter_table          = jaspNg::opt_bool(default = FALSE),
    post_hoc_letter_alpha          = jaspNg::opt_number(default = 0.05, min = 0.0001, max = 0.9999),

    # Nonparametrics (Friedman & Conover)
    friedman_available_factors = jaspNg::opt_list(default = list()),
    friedman_within_factor     = jaspNg::opt_vars(default = character(0)),
    friedman_between_factor    = jaspNg::opt_var(default = ""),
    conover_test               = jaspNg::opt_bool(default = FALSE),

    # RM-specific plot options
    descriptive_plot_error_bar_pooled = jaspNg::opt_bool(default = FALSE),
    descriptive_plot_y_axis_label     = jaspNg::opt_string(default = ""),
    normalize_error_bars_barplot      = jaspNg::opt_bool(default = TRUE),
    label_y_axis_two                  = jaspNg::opt_string(default = ""),
    use_pooled_stand_error_ci_two     = jaspNg::opt_bool(default = FALSE, alias = "usePooledStandErrorCITwo")
  ),
  .anova_display_es_opts(),
  .anova_followup_opts(include_rm_pooled = TRUE),
  .anova_desc_plot_opts(classical = TRUE),
  .anova_bar_raincloud_plot_opts(),
  .anova_restricted_opts(),
  .anova_plot_size_opts()
))

#' Reshape wide RM dataset to long format with clean safe column names (`RMF1`, `BSF1`, `COV1`).
.rm_make_long_df <- function(wide_df, rm_factors, rm_cells, between_factors, covariates) {
  n_subj <- nrow(wide_df)
  n_cells <- length(rm_cells)
  rm_names <- vapply(rm_factors, `[[`, character(1L), "name")
  rm_lvls  <- stats::setNames(lapply(rm_factors, `[[`, "levels"), rm_names)

  grid <- .jasp_expand_grid(rm_lvls)
  if (nrow(grid) != n_cells) {
    jaspNg::jasp_validation_error("Number of Repeated Measures Cells does not match factor levels.")
  }

  rm_map <- jaspNg::jasp_alias_map(rm_names, prefix = "RMF")
  bt_map <- jaspNg::jasp_alias_map(between_factors, prefix = "BSF")
  cv_map <- jaspNg::jasp_alias_map(covariates, prefix = "COV")

  long_y <- numeric(n_subj * n_cells)
  cell_idx <- rep(seq_len(n_cells), each = n_subj)
  for (c_i in seq_len(n_cells)) {
    long_y[((c_i - 1L) * n_subj + 1L):(c_i * n_subj)] <- as.numeric(wide_df[[rm_cells[c_i]]])
  }

  long_df <- data.frame(
    subject   = factor(rep(seq_len(n_subj), times = n_cells)),
    dependent = long_y,
    stringsAsFactors = FALSE
  )
  for (i in seq_along(rm_names)) {
    long_df[[rm_map$to_safe[i]]] <- factor(grid[[rm_names[i]]][cell_idx], levels = rm_lvls[[i]])
  }
  for (i in seq_along(between_factors)) {
    bf <- between_factors[i]
    long_df[[bt_map$to_safe[i]]] <- factor(rep(as.character(wide_df[[bf]]), times = n_cells),
                                           levels = jaspNg::jasp_factor_levels(wide_df[[bf]], observed_only = TRUE))
  }
  for (i in seq_along(covariates)) {
    long_df[[cv_map$to_safe[i]]] <- rep(as.numeric(wide_df[[covariates[i]]]), times = n_cells)
  }

  list(
    long_df      = long_df,
    rm_safe      = rm_map$to_safe,
    bt_safe      = bt_map$to_safe,
    cv_safe      = cv_map$to_safe,
    name_to_safe = c(rm_map$to_safe, bt_map$to_safe, cv_map$to_safe),
    safe_to_orig = c(rm_map$to_orig, bt_map$to_orig, cv_map$to_orig)
  )
}

.rm_build_afex_formula <- function(within_safe_terms, between_safe_terms) {
  w_rhs <- paste(vapply(within_safe_terms, paste, character(1L), collapse = ":"), collapse = " + ")
  err_str <- sprintf("Error(subject/(%s))", w_rhs)
  if (length(between_safe_terms) > 0L) {
    b_rhs <- paste(vapply(between_safe_terms, paste, character(1L), collapse = ":"), collapse = " + ")
    stats::as.formula(paste("dependent ~", b_rhs, "+", err_str))
  } else {
    stats::as.formula(paste("dependent ~", err_str))
  }
}

.rm_fit_afex <- function(long_df, within_safe_terms, between_safe_terms, ss_type, pool_followup) {
  old_contr <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(old_contr), add = TRUE)
  followup_type <- if (isTRUE(pool_followup)) "univariate" else "multivariate"
  old_afex <- afex::afex_options(
    check_contrasts = TRUE, correction_aov = "GG",
    emmeans_model = followup_type, es_aov = "ges", factorize = FALSE,
    return_aov = "afex_aov", set_data_arg = FALSE, type = 3
  )
  on.exit(afex::afex_options(old_afex), add = TRUE)
  form <- .rm_build_afex_formula(within_safe_terms, between_safe_terms)
  fit <- jaspNg::jasp_with_sandbox_guards(
    afex::aov_car(form, data = long_df, type = as.integer(ss_type), factorize = FALSE,
                  include_aov = isTRUE(pool_followup)),
    quiet = TRUE, suppress_warnings = TRUE
  )
  list(fit = jaspNg::jasp_strip_model_env(fit), form = jaspNg::jasp_strip_model_env(form))
}

.rm_fit_afex_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(long_df, within_safe_terms, between_safe_terms, ss_type, pool_followup) {
    .rm_fit_afex(long_df, within_safe_terms, between_safe_terms, ss_type, pool_followup)
  }

.rm_anova_tables_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(afex_res, long_df, rm_safe, within_safe_terms, sum_of_squares,
           between_safe_terms = list(), ss_type = 3L) {
    y_vec <- as.numeric(long_df$dependent)
    y_spread <- max(abs(y_vec - mean(y_vec)))
    if (!is.finite(y_spread) || y_spread == 0) {
      jaspNg::jasp_validation_error("The repeated measures dependent values have zero variance.")
    }
    scale_y <- if (y_spread < 1e-3 || y_spread > 1e3) y_spread else 1.0
    if (scale_y != 1.0) {
      long_df_use <- long_df
      long_df_use$dependent <- y_vec / scale_y
      afex_use <- .rm_fit_afex(long_df_use, within_safe_terms, between_safe_terms, ss_type, pool_followup = FALSE)
      fit <- afex_use$fit; form_use <- afex_use$form
    } else {
      long_df_use <- long_df; fit <- afex_res$fit; form_use <- afex_res$form
    }
    ss_mult <- scale_y * scale_y

    sm <- suppressWarnings(summary(fit))
    uni <- as.data.frame(unclass(sm$univariate.tests))
    rownames(uni) <- trimws(rownames(uni))

    if (identical(sum_of_squares, "type1")) {
      aov1 <- summary(stats::aov(form_use, data = long_df_use), expand.split = FALSE)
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
    ges_tab <- fit$anova_table
    ges_rn_canon <- vapply(rownames(ges_tab), .term_key_canon, character(1L))
    rn_all <- rownames(uni_no_int)
    is_within <- vapply(rn_all, function(r) any(strsplit(r, ":", fixed = TRUE)[[1L]] %in% rm_safe), logical(1L))

    adj_df <- if (!is.null(sm$pval.adjustments) && length(sm$pval.adjustments) > 0L) as.data.frame(unclass(sm$pval.adjustments)) else data.frame()
    sph_df <- if (!is.null(sm$sphericity.tests) && length(sm$sphericity.tests) > 0L) as.data.frame(unclass(sm$sphericity.tests)) else data.frame()
    if (nrow(adj_df) > 0L) rownames(adj_df) <- trimws(rownames(adj_df))
    if (nrow(sph_df) > 0L) rownames(sph_df) <- trimws(rownames(sph_df))

    lookup_adj <- function(rn) {
      if (nrow(adj_df) == 0L) return(c(gg = NA_real_, hf = NA_real_))
      k <- match(.term_key_canon(rn), vapply(rownames(adj_df), .term_key_canon, character(1L)))
      if (is.na(k)) return(c(gg = NA_real_, hf = NA_real_))
      c(gg = min(as.numeric(adj_df[k, "GG eps"]), 1), hf = min(as.numeric(adj_df[k, "HF eps"]), 1))
    }

    within_rn <- rn_all[is_within]
    within_stratum <- vapply(within_rn, function(r) {
      parts <- strsplit(r, ":", fixed = TRUE)[[1L]]
      paste(parts[parts %in% rm_safe], collapse = ":")
    }, character(1L))

    within_strata <- lapply(unique(within_stratum), function(st) {
      st_terms <- within_rn[within_stratum == st]
      term_items <- lapply(st_terms, function(tr) {
        row_u <- uni_no_int[tr, , drop = FALSE]
        gk <- match(.term_key_canon(tr), ges_rn_canon)
        eps_v <- lookup_adj(tr)
        list(
          term_safe = tr,
          sum_sq    = as.numeric(row_u[["Sum Sq"]]) * ss_mult,
          num_df    = as.numeric(row_u[["num Df"]]),
          den_df    = as.numeric(row_u[["den Df"]]),
          f_val     = as.numeric(row_u[["F value"]]),
          p         = as.numeric(row_u[["Pr(>F)"]]),
          gen_eta   = if (!is.na(gk)) as.numeric(ges_tab[gk, "ges"]) else NA_real_,
          eps_gg    = as.numeric(eps_v["gg"]),
          eps_hf    = as.numeric(eps_v["hf"])
        )
      })
      first_u <- uni_no_int[st_terms[1L], , drop = FALSE]
      eps_r <- lookup_adj(st_terms[1L])
      list(
        terms  = term_items,
        err_ss = as.numeric(first_u[["Error SS"]]) * ss_mult,
        err_df = as.numeric(first_u[["den Df"]]),
        eps_gg = as.numeric(eps_r["gg"]),
        eps_hf = as.numeric(eps_r["hf"])
      )
    })

    between_terms <- lapply(rn_all[!is_within], function(tr) {
      row_u <- uni_no_int[tr, , drop = FALSE]
      gk <- match(.term_key_canon(tr), ges_rn_canon)
      list(
        term_safe = tr,
        sum_sq    = as.numeric(row_u[["Sum Sq"]]) * ss_mult,
        num_df    = as.numeric(row_u[["num Df"]]),
        f_val     = as.numeric(row_u[["F value"]]),
        p         = as.numeric(row_u[["Pr(>F)"]]),
        gen_eta   = if (!is.na(gk)) as.numeric(ges_tab[gk, "ges"]) else NA_real_
      )
    })

    sph_rows <- list()
    if (nrow(sph_df) > 0L) {
      sc <- vapply(rownames(sph_df), .term_key_canon, character(1L))
      uc <- vapply(rownames(uni_no_int), .term_key_canon, character(1L))
      for (tr in vapply(within_safe_terms, paste, character(1L), collapse = ":")) {
        k <- match(.term_key_canon(tr), sc)
        ku <- match(.term_key_canon(tr), uc)
        if (is.na(k) || is.na(ku)) next
        W <- as.numeric(sph_df[k, "Test statistic"])
        df_u <- as.numeric(uni_no_int[ku, "num Df"])
        den_u <- as.numeric(uni_no_int[ku, "den Df"])
        n_eff <- den_u / df_u + 1
        d_chi <- 1 - (2 * df_u^2 + df_u + 2) / (6 * df_u * (n_eff - 1))
        eps_s <- lookup_adj(tr)
        sph_rows[[length(sph_rows) + 1L]] <- list(
          term_safe     = tr,
          mauchly_w     = W,
          approx_chi    = as.numeric(-(n_eff - 1) * d_chi * log(W)),
          df_sphericity = as.numeric(df_u * (df_u + 1) / 2 - 1),
          p             = as.numeric(sph_df[k, "p-value"]),
          gg_eps        = as.numeric(eps_s["gg"]),
          hf_eps        = as.numeric(eps_s["hf"]),
          lb_eps        = as.numeric(1 / df_u)
        )
      }
    }

    list(
      within_strata = within_strata,
      between_terms = between_terms,
      b_err_ss      = as.numeric(intercept_row[["Error SS"]]) * ss_mult,
      b_err_df      = as.numeric(intercept_row[["den Df"]]),
      sph_rows      = sph_rows,
      resid_vec     = tryCatch(as.numeric(scale(as.numeric(fit$lm$residuals))), error = function(e) NULL)
    )
  }

.rm_effect_sizes_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(afex_res, ci_level) {
    .compute_effect_size_dfs(afex_res$fit, ci_level)
  }

.rm_levene_cell_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(wide_sub, cell, bt_orig, cv_orig) {
    inter <- paste(jaspNg::jasp_backtick(bt_orig), collapse = ":")
    rhs_d <- if (length(cv_orig) > 0L) paste(c(inter, jaspNg::jasp_backtick(cv_orig)), collapse = " + ") else inter
    d_aov <- stats::aov(stats::as.formula(paste(jaspNg::jasp_backtick(cell), "~", rhs_d)), data = wide_sub)
    c(list(cell = cell), .levene_on_residuals(stats::residuals(d_aov), wide_sub[, bt_orig, drop = FALSE], bt_orig, int_df = TRUE))
  }

.rm_emmeans <- function(fit, form, followup_type) {
  jaspNg::jasp_with_sandbox_guards(
    if (identical(followup_type, "univariate") && !is.null(fit$data$long)) {
      emmeans::emmeans(fit, form, model = followup_type, data = fit$data$long)
    } else {
      emmeans::emmeans(fit, form, model = followup_type)
    },
    quiet = TRUE
  )
}

.rm_mm_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(afex_res, vars, pool_followup) {
    followup_type <- if (isTRUE(pool_followup)) "univariate" else "multivariate"
    em <- .rm_emmeans(afex_res$fit, jaspNg::jasp_safe_formula(rhs_terms = list(vars)), followup_type)
    .anova_strip_formula_envs(em)
  }

.rm_ph_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(afex_res, vars, pool_followup) {
    followup_type <- if (isTRUE(pool_followup)) "univariate" else "multivariate"
    em <- .rm_emmeans(afex_res$fit, jaspNg::jasp_safe_formula(rhs_terms = list(vars)), followup_type)
    pw <- jaspNg::jasp_with_sandbox_guards(emmeans::contrast(em, method = "pairwise"), quiet = TRUE)
    list(pw = .anova_strip_formula_envs(pw), clean_ab = jaspStatsNg::js_emmeans_pairwise_labels(pw_obj = pw, emm_obj = em, vars = vars))
  }

.rm_contrast_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(afex_res, lvls, v, ct, pool_followup) {
    cmat <- .anova_build_contrast_matrix(lvls, ct)
    if (is.null(cmat)) return(NULL)
    followup_type <- if (isTRUE(pool_followup)) "univariate" else "multivariate"
    em <- .rm_emmeans(afex_res$fit, jaspNg::jasp_safe_formula(rhs_terms = v), followup_type)
    clist <- stats::setNames(lapply(seq_len(ncol(cmat)), function(j) as.numeric(cmat[, j])), colnames(cmat))
    ct_obj <- jaspNg::jasp_with_sandbox_guards(emmeans::contrast(em, method = clist), quiet = TRUE)
    list(
      em     = .anova_strip_formula_envs(em),
      ct_obj = .anova_strip_formula_envs(ct_obj),
      clist  = clist,
      sigma  = tryCatch(sqrt(mean(stats::sigma(afex_res$fit$lm)^2)), error = function(e) NA_real_),
      edf    = tryCatch(stats::df.residual(afex_res$fit$lm), error = function(e) NA_real_)
    )
  }

.rm_friedman_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(long_df, within_var, want_conover) {
    lvls <- levels(long_df[[within_var]])
    agg <- stats::aggregate(dependent ~ subject + get(within_var), data = long_df, FUN = mean)
    names(agg)[2L] <- "wfac"
    mat <- stats::reshape(agg, idvar = "subject", timevar = "wfac", direction = "wide")
    want_cols <- paste0("dependent.", lvls)
    col_ord <- if (all(want_cols %in% names(mat))) want_cols else setdiff(names(mat), "subject")
    y_mat <- as.matrix(mat[, col_ord, drop = FALSE])
    ft <- stats::friedman.test(y_mat)
    n <- nrow(y_mat); k <- ncol(y_mat)

    conover_rows <- NULL
    if (isTRUE(want_conover) && k >= 2L) {
      rmat <- t(apply(y_mat, 1L, rank))
      R_sum <- colSums(rmat)
      df_c <- (n - 1L) * (k - 1L)
      se_c <- sqrt((2 * n * (sum(rmat^2) - sum(R_sum^2) / n)) / df_c)
      conover_rows <- list(); p_raw <- numeric(0)
      for (i in seq_len(k - 1L)) {
        for (j in (i + 1L):k) {
          t_val <- if (se_c > 0) abs(R_sum[i] - R_sum[j]) / se_c else NA_real_
          p_val <- if (is.finite(t_val)) 2 * stats::pt(t_val, df = df_c, lower.tail = FALSE) else NA_real_
          y1 <- as.numeric(y_mat[, i]); y2 <- as.numeric(y_mat[, j])
          w_stat <- suppressWarnings(stats::wilcox.test(y1, y2, paired = TRUE, conf.int = FALSE)$statistic)
          nd <- sum((y1 - y2) != 0); maxw <- (nd * (nd + 1)) / 2
          p_raw <- c(p_raw, p_val)
          conover_rows[[length(conover_rows) + 1L]] <- list(
            group_a = lvls[i], group_b = lvls[j],
            t_stat = as.numeric(t_val), df = as.integer(df_c),
            w_i = as.numeric(R_sum[i]), w_j = as.numeric(R_sum[j]),
            rbs = if (maxw > 0) as.numeric((w_stat / maxw) * 2 - 1) else NA_real_,
            p = as.numeric(p_val)
          )
        }
      }
      p_bonf <- jaspStatsNg::js_p_adjust(p_raw, method = "bonferroni")
      p_holm <- jaspStatsNg::js_p_adjust(p_raw, method = "holm")
      for (idx in seq_along(conover_rows)) {
        conover_rows[[idx]]$p_bonf <- as.numeric(p_bonf[idx])
        conover_rows[[idx]]$p_holm <- as.numeric(p_holm[idx])
      }
    }

    list(
      chi_sq = as.numeric(ft$statistic), df = as.integer(ft$parameter),
      p = as.numeric(ft$p.value), kendall_w = as.numeric(ft$statistic) / (n * (k - 1)),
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

  clean <- .clean_anova_df(data, num_cols = c(rm_cells, opts$covariates), fac_cols = opts$between_subject_factors)
  wide_df <- clean$df
  long_rids <- rep(as.integer(clean$rids), times = length(rm_cells))
  if (nrow(wide_df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete subjects for Repeated Measures ANOVA.")
  }

  rm_info <- .rm_make_long_df(wide_df, rm_factors, rm_cells, opts$between_subject_factors, opts$covariates)
  long_df <- rm_info$long_df
  n2s <- rm_info$name_to_safe
  s2o <- rm_info$safe_to_orig
  rm_names <- vapply(rm_factors, `[[`, character(1L), "name")

  w_terms_orig <- jaspNg::jasp_parse_model_terms(opts$within_model_terms, default_factors = rm_names, include_nuisance = FALSE)
  b_terms_orig <- if (length(opts$between_subject_factors) > 0L || length(opts$covariates) > 0L) {
    jaspNg::jasp_parse_model_terms(opts$between_model_terms, default_factors = opts$between_subject_factors,
                                   default_covs = opts$covariates, include_nuisance = FALSE)
  } else list()

  map_term_to_safe <- function(comps) { out <- unname(n2s[comps]); out[!is.na(out)] }
  w_safe <- Filter(function(x) length(x) > 0L, lapply(w_terms_orig, map_term_to_safe))
  b_safe <- Filter(function(x) length(x) > 0L, lapply(b_terms_orig, map_term_to_safe))

  safe_one_display <- function(p) {
    o <- jaspNg::jasp_safe_lookup(s2o, p, default = p)
    if (o %in% rm_names) o else data$display_name(o)
  }
  safe_term_display <- function(tr) {
    if (identical(tr, "Residuals")) return("Residuals")
    jaspNg::jasp_format_term(tr, data = safe_one_display, sep = " \u273B ")
  }

  want_gg   <- isTRUE(opts$sphericity_correction_greenhouse_geisser)
  want_hf   <- isTRUE(opts$sphericity_correction_huynh_feldt)
  want_none <- isTRUE(opts$sphericity_correction_none) || (!want_gg && !want_hf)
  pool_fu   <- isTRUE(opts$pool_error_term_followup)
  ss_type   <- if (identical(opts$sum_of_squares, "type2")) 2L else 3L

  afex_res <- .rm_fit_afex_step(long_df = long_df, within_safe_terms = w_safe,
                                between_safe_terms = b_safe, ss_type = ss_type, pool_followup = pool_fu)
  rm_tabs  <- .rm_anova_tables_step(afex_res = afex_res, long_df = long_df, rm_safe = rm_info$rm_safe,
                                    within_safe_terms = w_safe, sum_of_squares = opts$sum_of_squares,
                                    between_safe_terms = b_safe, ss_type = ss_type)
  es_res   <- if (isTRUE(opts$effect_size_estimates)) .rm_effect_sizes_step(afex_res = afex_res, ci_level = opts$effect_size_ci_level) else NULL

  make_effect_row <- function(term_safe, sum_sq, df, mean_sq, f_val, p, gen_eta = NA_real_, correction = NULL) {
    is_res <- identical(term_safe, "Residuals")
    e1 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else .es_lookup(es_res$eta_df, term_safe)
    e2 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else .es_lookup(es_res$peta_df, term_safe)
    o1 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else .es_lookup(es_res$omg_df, term_safe)
    o2 <- if (is_res || is.null(es_res)) c(NA_real_, NA_real_, NA_real_) else .es_lookup(es_res$pomg_df, term_safe)
    list(
      cases          = safe_term_display(term_safe),
      correction     = correction,
      sum_sq         = sum_sq,
      df             = as.numeric(df),
      mean_sq        = as.numeric(mean_sq),
      f_val          = if (is_res) NA_real_ else f_val,
      p              = if (is_res) NA_real_ else as.numeric(p),
      mpr            = if (is_res) NA_real_ else jaspStatsNg::js_vovk_sellke_mpr(p),
      eta            = e1[1L],
      partial_eta    = e2[1L],
      omega          = if (is.finite(o1[1L])) max(o1[1L], 0) else NA_real_,
      partial_omega  = if (is.finite(o2[1L])) max(o2[1L], 0) else NA_real_,
      gen_eta        = gen_eta
    )
  }

  corrs <- c(if (want_none) "None", if (want_gg) "Greenhouse-Geisser", if (want_hf) "Huynh-Feldt")
  if (length(corrs) == 0L) corrs <- "None"
  eps_for <- function(cc, gg, hf) if (identical(cc, "Greenhouse-Geisser")) gg else if (identical(cc, "Huynh-Feldt")) hf else 1.0

  within_rows <- list()
  for (st in rm_tabs$within_strata) {
    for (ti in st$terms) {
      for (cc in corrs) {
        eps <- eps_for(cc, ti$eps_gg, ti$eps_hf)
        ndf_c <- if (identical(cc, "None")) ti$num_df else ti$num_df * eps
        ddf_c <- if (identical(cc, "None")) ti$den_df else ti$den_df * eps
        ms_c  <- if (is.finite(ndf_c) && ndf_c > 0) ti$sum_sq / ndf_c else NA_real_
        pv_c  <- if (identical(cc, "None")) ti$p else if (is.finite(ndf_c) && is.finite(ddf_c)) stats::pf(ti$f_val, ndf_c, ddf_c, lower.tail = FALSE) else NA_real_
        within_rows[[length(within_rows) + 1L]] <- make_effect_row(ti$term_safe, ti$sum_sq, ndf_c, ms_c, ti$f_val, pv_c, ti$gen_eta, correction = cc)
      }
    }
    for (cc in corrs) {
      eps <- eps_for(cc, st$eps_gg, st$eps_hf)
      df_r <- if (identical(cc, "None")) st$err_df else st$err_df * eps
      ms_r <- if (is.finite(df_r) && df_r > 0) st$err_ss / df_r else NA_real_
      within_rows[[length(within_rows) + 1L]] <- make_effect_row("Residuals", st$err_ss, df_r, ms_r, NA_real_, NA_real_, NA_real_, correction = cc)
    }
  }

  between_rows <- c(
    lapply(rm_tabs$between_terms, function(bt) {
      make_effect_row(bt$term_safe, bt$sum_sq, bt$num_df, bt$sum_sq / bt$num_df, bt$f_val, bt$p, bt$gen_eta)
    }),
    list(make_effect_row("Residuals", rm_tabs$b_err_ss, rm_tabs$b_err_df, rm_tabs$b_err_ss / rm_tabs$b_err_df, NA_real_, NA_real_))
  )

  # 1 & 2. Within / Between Subjects Effects tables
  ss_roman <- switch(opts$sum_of_squares, type1 = "I", type2 = "II", "III")
  show_sph_col <- want_gg || want_hf
  build_rm_cols <- function(with_corr, with_es) {
    cs <- c(
      list(jaspNg::jasp_col("cases", "Cases", "string")),
      if (with_corr) list(jaspNg::jasp_col("correction", "Sphericity Correction", "string")),
      list(
        jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
        jaspNg::jasp_col("df", "df", if (with_corr) "number" else "int"),
        jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
        jaspNg::jasp_col("f_val", "F", "number"),
        jaspNg::jasp_col("p", "p", "pvalue")
      )
    )
    if (isTRUE(opts$vovk_sellke)) cs <- c(cs, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
    if (isTRUE(with_es)) cs <- .append_es_cols(cs, opts, with_ci = FALSE, gen_eta_after_peta = TRUE)
    cs
  }
  .emit_table_cols(report, "within", "Within Subjects Effects",
                   build_rm_cols(show_sph_col, isTRUE(opts$effect_size_estimates)),
                   within_rows, footnotes = sprintf("Type %s Sum of Squares", ss_roman))
  .emit_table_cols(report, "between", "Between Subjects Effects",
                   build_rm_cols(FALSE, isTRUE(opts$effect_size_estimates) && length(opts$between_subject_factors) > 0L),
                   between_rows, footnotes = sprintf("Type %s Sum of Squares", ss_roman))

  # 3. Sphericity table
  if (isTRUE(opts$sphericity_tests) && length(rm_tabs$sph_rows) > 0L) {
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
    s_rows_out <- lapply(rm_tabs$sph_rows, function(r) { r$cases <- safe_term_display(r$term_safe); r })
    .emit_table_cols(report, "assumptions/sphericity", "Test of Sphericity", s_cols, s_rows_out)
  }

  # 4. Levene's test per RM cell (independent per-cell steps)
  if (isTRUE(opts$homogeneity_tests) && length(rm_info$bt_safe) > 0L) {
    bt_orig <- names(rm_info$bt_safe); cv_orig <- names(rm_info$cv_safe)
    levene_rows <- lapply(rm_cells, function(cell) {
      r <- .rm_levene_cell_step(wide_df[, unique(c(cell, bt_orig, cv_orig)), drop = FALSE], cell, bt_orig, cv_orig)
      r$cell <- data$display_name(r$cell)
      r
    })
    lv_cols <- list(
      jaspNg::jasp_col("cell", "", "string"),
      jaspNg::jasp_col("f_val", "F", "number"),
      jaspNg::jasp_col("df1", "df1", "int"),
      jaspNg::jasp_col("df2", "df2", "int"),
      jaspNg::jasp_col("p", "p", "pvalue")
    )
    if (isTRUE(opts$vovk_sellke)) lv_cols <- c(lv_cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
    .emit_table_cols(report, "assumptions/levene", "Test for Equality of Variances (Levene's)", lv_cols, levene_rows)
  }

  # 5. Descriptives
  all_fac_safe <- c(rm_info$rm_safe, rm_info$bt_safe)
  if (isTRUE(opts$descriptives)) {
    .emit_descriptives_table(report, long_df$dependent, long_df[, all_fac_safe, drop = FALSE],
                             disp_fn = safe_term_display, title = "Descriptives")
  }

  # 6. Marginal Means, Post Hoc, Contrasts — per-item steps reusing cached afex_res
  mm_safe <- Filter(function(x) length(x) > 0L, lapply(opts$marginal_mean_terms, map_term_to_safe))
  ph_safe <- Filter(function(x) length(x) > 0L, lapply(opts$post_hoc_terms, map_term_to_safe))
  c_safe  <- Filter(function(x) nzchar(x$variable), lapply(.parse_contrasts(opts$contrasts), function(cs) {
    sv <- unname(n2s[cs$variable])
    list(variable = if (length(sv) == 1L && !is.na(sv)) sv else "", contrast = cs$contrast)
  }))

  for (vars in mm_safe) {
    em <- .rm_mm_step(afex_res = afex_res, vars = vars, pool_followup = pool_fu)
    .emit_marginal_means_table(
      report, sprintf("marginal_means/%s", paste(vars, collapse = "_")),
      sprintf("Marginal Means - %s", safe_term_display(paste(vars, collapse = ":"))),
      em, vars, long_df, disp_fn = safe_term_display, opts = opts
    )
  }

  for (vars in ph_safe) {
    ph_raw <- .rm_ph_step(afex_res = afex_res, vars = vars, pool_followup = pool_fu)
    .emit_emmeans_posthoc_table(
      report, sprintf("posthoc/%s", paste(vars, collapse = "_")),
      sprintf("Post Hoc Comparisons - %s", safe_term_display(paste(vars, collapse = ":"))),
      ph_raw, opts, base_adjust = "holm", ci_overtitle = FALSE, allow_sidak = FALSE, allow_es = FALSE
    )
  }

  for (cs in c_safe) {
    v <- cs$variable; ct <- cs$contrast
    if (!(v %in% names(long_df))) next
    c_raw <- .rm_contrast_step(afex_res = afex_res, lvls = levels(long_df[[v]]), v = v, ct = ct, pool_followup = pool_fu)
    if (is.null(c_raw)) next
    ct_title <- paste0(toupper(substr(ct, 1L, 1L)), substring(ct, 2L))
    .emit_contrast_table(report, sprintf("contrasts/%s_%s", ct, v),
                         sprintf("%s Contrast - %s", ct_title, safe_term_display(v)),
                         c_raw, opts, fallback_d = FALSE)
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
      report$table(
        "friedman", "Friedman Test",
        columns = list(
          jaspNg::jasp_col("factor", "Factor", "string"),
          jaspNg::jasp_col("chi_sq", "Chi-Squared", "number"),
          jaspNg::jasp_col("df", "df", "int"),
          jaspNg::jasp_col("p", "p", "pvalue"),
          jaspNg::jasp_col("kendall_w", "Kendall's W", "number")
        ),
        rows = list(list(factor = fw_disp, chi_sq = fr$chi_sq, df = fr$df, p = fr$p, kendall_w = fr$kendall_w)),
        footnotes = c("Grouped by subject.", fr_ignored)
      )
      if (!is.null(fr$conover)) {
        report$table(
          "conover", sprintf("Conover's Post Hoc Comparisons - %s", fw_disp),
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
          footnotes = c("Grouped by subject.", "Rank-biserial correlation based on individual signed-rank tests.", fr_ignored)
        )
      }
    }
  }

  # 8. Plots
  map_axis <- function(nm) {
    if (!nzchar(nm)) return("")
    sv <- unname(n2s[nm])
    if (length(sv) == 1L && !is.na(sv)) sv else ""
  }
  y_lbl <- if (nzchar(opts$descriptive_plot_y_axis_label)) opts$descriptive_plot_y_axis_label else "Dependent"
  .emit_anova_common_plots(
    report = report, y = long_df$dependent, fac_df = long_df[, all_fac_safe, drop = FALSE],
    rids = long_rids, y_label = y_lbl, data = list(display_name = safe_term_display),
    desc_x = map_axis(opts$descriptive_plot_horizontal_axis), desc_lines = map_axis(opts$descriptive_plot_separate_lines),
    desc_sep = map_axis(opts$descriptive_plot_separate_plot), desc_ci = isTRUE(opts$descriptive_plot_error_bar),
    desc_err_type = opts$descriptive_plot_error_bar_type, desc_ci_lvl = opts$descriptive_plot_ci_level,
    desc_normalize = isTRUE(opts$normalize_error_bars_descriptives),
    desc_pooled_se = isTRUE(opts$descriptive_plot_error_bar_pooled),
    bar_x = map_axis(opts$bar_plot_horizontal_axis), bar_sep = map_axis(opts$bar_plot_separate_plots),
    bar_err = isTRUE(opts$bar_plot_error_bars), bar_err_type = opts$bar_plot_error_bar_type,
    bar_ci_lvl = opts$bar_plot_ci_interval, bar_zero = isTRUE(opts$bar_plot_horizontal_zero_fix),
    bar_normalize = isTRUE(opts$normalize_error_bars_barplot),
    bar_pooled_se = isTRUE(opts$use_pooled_stand_error_ci_two),
    rc_x = map_axis(opts$rain_cloud_horizontal_axis), rc_sep = map_axis(opts$rain_cloud_separate_plots),
    rc_horiz = isTRUE(opts$rain_cloud_horizontal_display), rc_y_label = opts$rain_cloud_y_axis_label,
    qq_plot = isTRUE(opts$qq_plot), resid_vec = rm_tabs$resid_vec,
    qq_ci_lvl = if (isTRUE(opts$qq_plot_ci)) opts$qq_plot_ci_level else NULL,
    subject_ids = long_df$subject, within_factors = rm_info$rm_safe
  )

  report
}
