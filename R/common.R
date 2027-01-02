# Shared helpers, option blocks, table emitters, and plot builders for `jaspAnovaNg`.

# ---- QML, term, grid, and table helpers ----

.parse_contrasts <- function(raw) {
  val <- jaspNg::jasp_unwrap_qml(raw)
  out <- list()
  if (!is.list(val) || length(val) == 0L) return(out)
  for (el in val) {
    if (!is.list(el)) next
    v <- as.character(el$variable %||% "")[1L]
    ct <- as.character(el$contrast %||% "none")[1L]
    if (nzchar(v) && !identical(ct, "none")) {
      out[[length(out) + 1L]] <- list(variable = v, contrast = ct)
    }
  }
  out
}

.parse_rm_factors <- function(raw) {
  val <- jaspNg::jasp_unwrap_qml(raw)
  out <- list()
  if (!is.list(val) || length(val) == 0L) return(out)
  for (el in val) {
    if (!is.list(el)) next
    nm <- as.character(el$name %||% "")[1L]
    lvls <- as.character(unlist(el$levels, use.names = FALSE))
    lvls <- lvls[nzchar(lvls)]
    if (nzchar(nm) && length(lvls) >= 2L) {
      out[[length(out) + 1L]] <- list(name = nm, levels = lvls)
    }
  }
  out
}

.parse_rm_cells <- function(raw) {
  as.character(unlist(jaspNg::jasp_unwrap_qml(raw), use.names = FALSE))
}

.term_formula_str <- function(comps) {
  paste(jaspNg::jasp_backtick(comps), collapse = ":")
}

.term_display_str <- function(comps, data = NULL) {
  jaspNg::jasp_format_term(list(components = comps), data = data, sep = " \u273B ")
}

.term_key_canon <- function(term_str) {
  parts <- strsplit(gsub("`", "", term_str, fixed = TRUE), ":", fixed = TRUE)[[1L]]
  paste(sort(trimws(parts)), collapse = ":")
}

# Classic JASP factor-grid expansion (first factor varies slowest).
.jasp_expand_grid <- function(lvls_list) {
  grid <- do.call(expand.grid, c(rev(lvls_list), list(stringsAsFactors = FALSE)))
  grid <- grid[, rev(seq_len(ncol(grid))), drop = FALSE]
  if (!is.null(names(lvls_list))) names(grid) <- names(lvls_list)
  grid
}

# S4-aware wrapper for emmGrid objects (`jasp_strip_model_env` skips S4 slots).
.anova_strip_formula_envs <- function(x) {
  if (isS4(x)) {
    for (sn in intersect(methods::slotNames(x), c("model.info", "misc"))) {
      methods::slot(x, sn) <- jaspNg::jasp_strip_model_env(methods::slot(x, sn))
    }
    return(x)
  }
  jaspNg::jasp_strip_model_env(x)
}

.emit_table_cols <- function(report, id, title, cols, rows, footnotes = NULL) {
  keys <- vapply(cols, `[[`, character(1L), "key")
  report$table(id, title, columns = cols, rows = lapply(rows, function(r) r[keys]), footnotes = footnotes)
}

# Coerce numeric/positive/factor columns safely, drop incomplete rows, and return clean df + masks.
.clean_anova_df <- function(data, num_cols, fac_cols = character(0), pos_cols = character(0)) {
  req_cols <- unique(c(num_cols, pos_cols, fac_cols))
  raw_df <- data$select(req_cols)$to_data_frame()
  raw_rids <- tryCatch(as.integer(data$row_ids()), error = function(e) seq_len(nrow(raw_df)))
  df <- raw_df
  ok <- rep(TRUE, nrow(df))
  for (nc in unique(num_cols)) {
    df[[nc]] <- jaspNg::jasp_to_numeric(df[[nc]])
    ok <- ok & is.finite(df[[nc]])
  }
  for (pc in unique(pos_cols)) {
    df[[pc]] <- jaspNg::jasp_to_numeric(df[[pc]])
    ok <- ok & is.finite(df[[pc]]) & df[[pc]] > 0
  }
  for (fc in unique(fac_cols)) {
    df[[fc]] <- jaspNg::jasp_to_factor(df[[fc]])
    ok <- ok & !is.na(df[[fc]])
  }
  list(
    df       = droplevels(df[ok, , drop = FALSE]),
    ok       = ok,
    rids     = raw_rids[ok],
    raw_rids = raw_rids,
    n_raw    = nrow(raw_df)
  )
}

# ---- Shared QML option blocks ----

.anova_plot_size_opts <- function() {
  list(
    plot_width                              = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
    plot_height                             = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L),
    plot_width_descriptives_plot_legend     = jaspNg::opt_int(default = 430L, min = 50L, max = 4000L),
    plot_height_descriptives_plot_legend    = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L),
    plot_width_descriptives_plot_no_legend  = jaspNg::opt_int(default = 350L, min = 50L, max = 4000L),
    plot_height_descriptives_plot_no_legend = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L),
    plot_width_qq_plot                      = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L, alias = "plotWidthQQPlot"),
    plot_height_qq_plot                     = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L, alias = "plotHeightQQPlot")
  )
}

.anova_display_es_opts <- function() {
  list(
    descriptives                      = jaspNg::opt_bool(default = FALSE),
    effect_size_estimates             = jaspNg::opt_bool(default = FALSE),
    effect_size_eta_squared           = jaspNg::opt_bool(default = TRUE),
    effect_size_partial_eta_squared   = jaspNg::opt_bool(default = FALSE),
    effect_size_omega_squared         = jaspNg::opt_bool(default = FALSE),
    effect_size_partial_omega_squared = jaspNg::opt_bool(default = FALSE),
    effect_size_general_eta_squared   = jaspNg::opt_bool(default = FALSE),
    effect_size_ci                    = jaspNg::opt_bool(default = FALSE),
    effect_size_ci_level              = jaspNg::opt_ci(default = 0.95),
    vovk_sellke                       = jaspNg::opt_bool(default = FALSE)
  )
}

.anova_followup_opts <- function(include_rm_pooled = FALSE) {
  out <- list(
    contrasts                           = jaspNg::opt_list(default = list()),
    custom_contrasts                    = jaspNg::opt_list(default = list()),
    contrast_ci                         = jaspNg::opt_bool(default = FALSE),
    contrast_ci_level                   = jaspNg::opt_ci(default = 0.95),
    contrast_effect_size                = jaspNg::opt_bool(default = FALSE),
    marginal_mean_available_terms       = jaspNg::opt_list(default = list()),
    marginal_mean_terms                 = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    marginal_mean_compared_to_zero      = jaspNg::opt_bool(default = FALSE),
    marginal_mean_ci_correction         = jaspNg::opt_enum(choices = c("none", "bonferroni", "sidak"), default = "none"),
    marginal_mean_bootstrap             = jaspNg::opt_bool(default = FALSE),
    marginal_mean_bootstrap_samples     = jaspNg::opt_int(default = 1000L, min = 2L, max = 100000L),
    simple_main_effect_available_factors    = jaspNg::opt_list(default = list()),
    simple_main_effect_factor               = jaspNg::opt_var(default = ""),
    simple_main_effect_moderator_factor_one = jaspNg::opt_var(default = ""),
    simple_main_effect_moderator_factor_two = jaspNg::opt_var(default = ""),
    simple_effect_size_estimates            = jaspNg::opt_bool(default = FALSE),
    simple_effect_size_partial_eta_squared  = jaspNg::opt_bool(default = FALSE),
    simple_effect_size_partial_omega_squared = jaspNg::opt_bool(default = TRUE),
    simple_effect_size_ci                   = jaspNg::opt_bool(default = FALSE),
    simple_effect_size_ci_level             = jaspNg::opt_ci(default = 0.95)
  )
  if (isTRUE(include_rm_pooled)) {
    out$simple_main_effect_error_term_pooled <- jaspNg::opt_bool(default = FALSE)
  }
  out
}

.anova_desc_plot_opts <- function(classical = TRUE) {
  out <- list(
    descriptive_plot_available_factors = jaspNg::opt_list(default = list()),
    descriptive_plot_horizontal_axis   = jaspNg::opt_var(default = ""),
    descriptive_plot_separate_lines    = jaspNg::opt_var(default = ""),
    descriptive_plot_separate_plot     = jaspNg::opt_var(default = ""),
    descriptive_plot_ci_level          = jaspNg::opt_ci(default = 0.95)
  )
  if (isTRUE(classical)) {
    out$descriptive_plot_error_bar          <- jaspNg::opt_bool(default = FALSE)
    out$descriptive_plot_error_bar_type     <- jaspNg::opt_enum(choices = c("ci", "se"), default = "ci")
    out$normalize_error_bars_descriptives   <- jaspNg::opt_bool(default = TRUE)
  } else {
    out$descriptive_plot_ci <- jaspNg::opt_bool(default = TRUE)
  }
  out
}

.anova_bar_raincloud_plot_opts <- function() {
  list(
    bar_plot_variables             = jaspNg::opt_list(default = list()),
    bar_plot_horizontal_axis       = jaspNg::opt_var(default = ""),
    bar_plot_separate_plots        = jaspNg::opt_var(default = ""),
    bar_plot_error_bars            = jaspNg::opt_bool(default = FALSE),
    bar_plot_error_bar_type        = jaspNg::opt_enum(choices = c("ci", "se"), default = "ci"),
    bar_plot_ci_interval           = jaspNg::opt_ci(default = 0.95),
    bar_plot_horizontal_zero_fix   = jaspNg::opt_bool(default = TRUE),
    rain_cloud_available_factors   = jaspNg::opt_list(default = list()),
    rain_cloud_horizontal_axis     = jaspNg::opt_var(default = ""),
    rain_cloud_separate_plots      = jaspNg::opt_var(default = ""),
    rain_cloud_horizontal_display  = jaspNg::opt_bool(default = FALSE),
    rain_cloud_y_axis_label        = jaspNg::opt_string(default = "")
  )
}

.anova_restricted_opts <- function() {
  list(
    restricted_models                                  = jaspNg::opt_list(default = list()),
    restricted_available_coefficients                  = jaspNg::opt_bool(default = FALSE),
    restricted_bootstrap                               = jaspNg::opt_bool(default = FALSE),
    restricted_bootstrap_ci_level                      = jaspNg::opt_ci(default = 0.95),
    restricted_bootstrap_samples                       = jaspNg::opt_int(default = 1000L, min = 2L, max = 100000L),
    restricted_heterogeneity_correction                = jaspNg::opt_string(default = "none"),
    restricted_informed_hypothesis_test_for_all_models = jaspNg::opt_bool(default = FALSE),
    restricted_intercept_inclusion                     = jaspNg::opt_bool(default = FALSE),
    restricted_marginal_mean_for_all_models            = jaspNg::opt_bool(default = FALSE),
    restricted_marginal_mean_terms                     = jaspNg::opt_list(default = list()),
    restricted_model_terms                             = jaspNg::opt_list(default = list()),
    restricted_model_comparison                        = jaspNg::opt_string(default = "complement"),
    restricted_model_comparison_coefficients           = jaspNg::opt_bool(default = FALSE),
    restricted_model_comparison_coefficients_highlight = jaspNg::opt_bool(default = TRUE),
    restricted_model_comparison_matrix                 = jaspNg::opt_bool(default = FALSE),
    restricted_model_comparison_reference              = jaspNg::opt_string(default = "Model 1"),
    restricted_model_comparison_weights                = jaspNg::opt_bool(default = TRUE),
    restricted_model_summary_for_all_models            = jaspNg::opt_bool(default = FALSE),
    informed_hypothesis_test                           = jaspNg::opt_bool(default = FALSE),
    marginal_mean                                      = jaspNg::opt_bool(default = FALSE),
    summary                                            = jaspNg::opt_bool(default = FALSE),
    syntax                                             = jaspNg::opt_string(default = "")
  )
}

# ---- Shared statistical & inference helpers ----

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
      for (i in seq_len(n_lvl - 1L)) { m[1L, i] <- -1; m[i + 1L, i] <- 1 }
      m
    },
    Helmert = {
      m <- apply(stats::contr.helmert(lvls), 2L, function(x) x / max(abs(x)))
      matrix(rev(m), ncol = ncol(m), nrow = nrow(m))
    },
    repeated = {
      m <- matrix(0, nrow = n_lvl, ncol = n_lvl - 1L)
      for (i in seq_len(n_lvl - 1L)) { m[i, i] <- 1; m[i + 1L, i] <- -1 }
      m
    },
    difference = apply(stats::contr.helmert(lvls), 2L, function(x) x / max(abs(x))),
    polynomial = stats::contr.poly(lvls),
    NULL
  )
  if (is.null(contr)) return(NULL)
  contr <- as.matrix(contr)
  c_names <- switch(
    contrast_type,
    simple     = paste(lvls[-1L], "-", lvls[1L]),
    repeated   = paste(lvls[-n_lvl], "-", lvls[-1L]),
    deviation  = paste(lvls[-1L], "- grand mean"),
    Helmert    = vapply(seq_len(n_lvl - 1L), function(i) paste(lvls[i], "-", paste(lvls[(i + 1L):n_lvl], collapse = ", ")), character(1L)),
    difference = vapply(seq_len(n_lvl - 1L), function(i) paste(lvls[i + 1L], "-", paste(lvls[seq_len(i)], collapse = ", ")), character(1L)),
    polynomial = {
      poly_names <- c("linear", "quadratic", "cubic", "quartic", "quintic")
      vapply(seq_len(ncol(contr)), function(i) if (i <= length(poly_names)) poly_names[i] else paste0("degree ", i), character(1L))
    },
    paste0("Contrast ", seq_len(ncol(contr)))
  )
  colnames(contr) <- c_names
  rownames(contr) <- lvls
  contr
}

.anova_normalize_contrast_coefs <- function(clist) {
  lapply(clist, function(coefs) {
    sc <- sum(abs(coefs)) / 2
    if (is.finite(sc) && sc > 0) coefs / sc else coefs
  })
}

.compute_effect_size_dfs <- function(obj, ci_level) {
  jaspNg::jasp_with_sandbox_guards(
    list(
      eta_df  = tryCatch(effectsize::eta_squared(obj, ci = ci_level, alternative = "two.sided", partial = FALSE), error = function(e) NULL),
      peta_df = tryCatch(effectsize::eta_squared(obj, ci = ci_level, alternative = "two.sided", partial = TRUE), error = function(e) NULL),
      omg_df  = tryCatch(effectsize::omega_squared(obj, ci = ci_level, alternative = "two.sided", partial = FALSE), error = function(e) NULL),
      pomg_df = tryCatch(effectsize::omega_squared(obj, ci = ci_level, alternative = "two.sided", partial = TRUE), error = function(e) NULL)
    ),
    quiet = TRUE
  )
}

.es_lookup <- function(es_df, param_rn) {
  if (is.null(es_df) || nrow(es_df) == 0L) return(c(NA_real_, NA_real_, NA_real_))
  p_canon <- vapply(as.character(es_df$Parameter), .term_key_canon, character(1L))
  k <- match(.term_key_canon(param_rn), p_canon)
  if (is.na(k)) return(c(NA_real_, NA_real_, NA_real_))
  c(as.numeric(es_df[[2L]][k]), as.numeric(es_df$CI_low[k]), as.numeric(es_df$CI_high[k]))
}

.append_es_cols <- function(cols, opts, with_ci = FALSE, es_pct = 95L, gen_eta_after_peta = FALSE) {
  add_es <- function(cols, flag, key, sym, allow_ci = TRUE) {
    if (!isTRUE(flag)) return(cols)
    cols <- c(cols, list(jaspNg::jasp_col(key, sym, "number")))
    if (isTRUE(with_ci) && isTRUE(allow_ci)) {
      cols <- c(cols, list(
        jaspNg::jasp_col(paste0(key, "_lo"), sprintf("%d%% CI Lower (%s)", es_pct, sym), "number"),
        jaspNg::jasp_col(paste0(key, "_hi"), sprintf("%d%% CI Upper (%s)", es_pct, sym), "number")
      ))
    }
    cols
  }
  cols <- add_es(cols, opts$effect_size_eta_squared, "eta", "\u03B7\u00B2")
  cols <- add_es(cols, opts$effect_size_partial_eta_squared, "partial_eta", "\u03B7\u00B2\u209A")
  if (isTRUE(gen_eta_after_peta)) {
    cols <- add_es(cols, opts$effect_size_general_eta_squared, "gen_eta", "\u03B7\u00B2G", allow_ci = FALSE)
  }
  cols <- add_es(cols, opts$effect_size_omega_squared, "omega", "\u03C9\u00B2")
  cols <- add_es(cols, opts$effect_size_partial_omega_squared, "partial_omega", "\u03C9\u00B2\u209A")
  if (!isTRUE(gen_eta_after_peta)) {
    cols <- add_es(cols, opts$effect_size_general_eta_squared, "gen_eta", "\u03B7\u00B2G", allow_ci = FALSE)
  }
  cols
}

# Scale-invariant Levene's F-test on model residuals (matches Classic jaspAnova for ANOVA/ANCOVA/RM).
.levene_on_residuals <- function(resid_vec, fac_df, factors, int_df = FALSE) {
  abs_r <- abs(as.numeric(resid_vec))
  sc <- max(abs_r)
  if (!is.finite(sc) || sc == 0) {
    na_df <- if (isTRUE(int_df)) NA_integer_ else NA_real_
    return(list(f_val = NaN, df1 = na_df, df2 = na_df, p = NaN, mpr = NA_real_))
  }
  lev_df <- fac_df
  lev_df$.jasp_abs_res <- abs_r / sc
  inter <- paste(jaspNg::jasp_backtick(factors), collapse = ":")
  lv_fit <- summary(stats::aov(stats::as.formula(paste(".jasp_abs_res ~", inter)), data = lev_df))[[1L]]
  p_lv <- as.numeric(lv_fit[["Pr(>F)"]][1L])
  cast_df <- if (isTRUE(int_df)) as.integer else as.numeric
  list(
    f_val = as.numeric(lv_fit[["F value"]][1L]),
    df1   = cast_df(lv_fit[["Df"]][1L]),
    df2   = cast_df(lv_fit[["Df"]][2L]),
    p     = p_lv,
    mpr   = jaspStatsNg::js_vovk_sellke_mpr(p_lv)
  )
}

.descriptives_grouped_df <- function(y, fac_df, ci_level = 0.95) {
  make_stats <- function(vals) {
    ms <- jaspStatsNg::js_safe_mean_and_std(vals)
    n <- ms$n; m <- ms$mean; s <- ms$sd
    se <- if (n > 1L) s / sqrt(n) else NA_real_
    ci <- if (n > 1L) jaspStatsNg::js_t_ci(m, se, df = n - 1L, ci_level = ci_level) else c(NA_real_, NA_real_)
    list(
      n = as.integer(n), mean = as.numeric(m), sd = as.numeric(s), se = as.numeric(se),
      cv = if (is.finite(m) && m != 0 && is.finite(s)) as.numeric(s / m) else NA_real_,
      ci_lo = as.numeric(ci[1L]), ci_hi = as.numeric(ci[2L])
    )
  }
  if (ncol(fac_df) == 0L) return(list(make_stats(y)))

  fnames <- names(fac_df)
  lvls_list <- stats::setNames(
    lapply(fnames, function(fn) jaspNg::jasp_factor_levels(fac_df[[fn]], observed_only = TRUE)),
    fnames
  )
  grid <- .jasp_expand_grid(lvls_list)
  rows <- list()
  for (r in seq_len(nrow(grid))) {
    mask <- rep(TRUE, length(y))
    row_obj <- list()
    for (fn in fnames) {
      lv <- as.character(grid[[fn]][r])
      mask <- mask & (as.character(fac_df[[fn]]) == lv)
      row_obj[[fn]] <- lv
    }
    st <- make_stats(y[mask])
    if (st$n == 0L) next
    rows[[length(rows) + 1L]] <- c(row_obj, st)
  }
  rows
}

#' Cousineau-Morey within-subject cell descriptives matching Classic `jaspTTests::.summarySEwithin`.
.descriptives_grouped_within_df <- function(y, fac_df, plot_vars, within_vars, between_vars,
                                            subject_ids, ci_level = 0.95, use_pooled_se = FALSE) {
  y_num <- as.numeric(y)
  if (length(y_num) == 0L || length(plot_vars) == 0L || length(within_vars) == 0L) {
    return(.descriptives_grouped_df(y_num, fac_df[, plot_vars, drop = FALSE], ci_level = ci_level))
  }
  ok <- is.finite(y_num)
  if (!any(ok)) return(list())

  y_ok <- y_num[ok]
  subj_ok <- as.character(subject_ids)[ok]
  fac_ok <- fac_df[ok, plot_vars, drop = FALSE]

  max_abs <- max(abs(y_ok))
  y_scale <- if (is.finite(max_abs) && (max_abs >= 1e100 || (max_abs > 0 && max_abs <= 1e-100))) max_abs else 1.0
  y_s <- if (y_scale != 1.0) y_ok / y_scale else y_ok

  # Subject means across all RM observations grouped by (subject, between_vars)
  if (length(between_vars) > 0L) {
    s_key <- do.call(paste, c(list(subj_ok), lapply(between_vars, function(bv) as.character(fac_ok[[bv]])), list(sep = "\x1f")))
  } else {
    s_key <- subj_ok
  }
  subj_means <- stats::ave(y_s, s_key, FUN = mean)
  y_norm_s <- y_s - subj_means + mean(y_s)

  if (isTRUE(use_pooled_se)) {
    c_key <- do.call(paste, c(list(subj_ok), lapply(plot_vars, function(pv) as.character(fac_ok[[pv]])), list(sep = "\x1f")))
    first_idx <- !duplicated(c_key)
    y_cell_raw <- tapply(y_ok, c_key, mean)
    y_cell_norm <- tapply(y_norm_s, c_key, mean)
    keep_keys <- c_key[first_idx]
    y_ok <- as.numeric(y_cell_raw[keep_keys])
    y_norm_s <- as.numeric(y_cell_norm[keep_keys])
    fac_ok <- fac_ok[first_idx, , drop = FALSE]
  }

  lvls_list <- stats::setNames(
    lapply(plot_vars, function(fn) jaspNg::jasp_factor_levels(fac_df[[fn]], observed_only = TRUE)),
    plot_vars
  )
  grid <- .jasp_expand_grid(lvls_list)

  # Match Classic .summarySEwithin: product of distinct observed levels across within_vars
  n_within_groups <- 1.0
  for (wv in within_vars) {
    n_obs_w <- length(unique(as.character(fac_ok[[wv]])))
    n_within_groups <- n_within_groups * max(1.0, as.numeric(n_obs_w))
  }
  morey_cf <- if (n_within_groups > 1.0) sqrt(n_within_groups / (n_within_groups - 1.0)) else 1.0

  rows <- list()
  for (r in seq_len(nrow(grid))) {
    mask <- rep(TRUE, length(y_ok))
    row_obj <- list()
    for (fn in plot_vars) {
      lv <- as.character(grid[[fn]][r])
      mask <- mask & (as.character(fac_ok[[fn]]) == lv)
      row_obj[[fn]] <- lv
    }
    n <- sum(mask)
    if (n == 0L) next
    m <- jaspStatsNg::js_safe_mean(y_ok[mask])
    sd_norm <- if (n > 1L) stats::sd(y_norm_s[mask]) * y_scale * morey_cf else NA_real_
    se <- if (n > 1L && is.finite(sd_norm)) sd_norm / sqrt(n) else NA_real_
    ci <- if (n > 1L && is.finite(se)) jaspStatsNg::js_t_ci(m, se, df = n - 1L, ci_level = ci_level) else c(NA_real_, NA_real_)
    st <- list(
      n = as.integer(n), mean = as.numeric(m), sd = as.numeric(sd_norm), se = as.numeric(se),
      cv = if (is.finite(m) && m != 0 && is.finite(sd_norm)) as.numeric(sd_norm / m) else NA_real_,
      ci_lo = as.numeric(ci[1L]), ci_hi = as.numeric(ci[2L])
    )
    rows[[length(rows) + 1L]] <- c(row_obj, st)
  }
  rows
}

# ---- Shared table emitters (pure formatting over cached step results) ----

.emit_descriptives_table <- function(report, y, fac_df, disp_fn, title, ci_level = NULL) {
  d_rows <- .descriptives_grouped_df(y, fac_df, ci_level = if (is.null(ci_level)) 0.95 else ci_level)
  d_cols <- c(
    lapply(names(fac_df), function(fn) jaspNg::jasp_col(fn, disp_fn(fn), "string")),
    list(
      jaspNg::jasp_col("n", "N", "int"),
      jaspNg::jasp_col("mean", "Mean", "number"),
      jaspNg::jasp_col("sd", "SD", "number"),
      jaspNg::jasp_col("se", "SE", "number"),
      jaspNg::jasp_col("cv", "Coefficient of variation", "number")
    )
  )
  if (!is.null(ci_level)) {
    ci_pct <- as.integer(round(ci_level * 100))
    d_cols <- c(d_cols, list(
      jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ci_pct), "number"),
      jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ci_pct), "number")
    ))
  }
  .emit_table_cols(report, "descriptives", title, d_cols, d_rows)
}

.emit_contrast_table <- function(report, table_id, title, c_raw, opts, fallback_d = FALSE) {
  c_ci_lvl <- opts$contrast_ci_level
  cpct <- as.integer(round(c_ci_lvl * 100))
  sm <- as.data.frame(summary(c_raw$ct_obj, infer = c(TRUE, TRUE), level = c_ci_lvl))
  res_sigma <- c_raw$sigma
  res_edf <- c_raw$edf
  es_df <- if (isTRUE(opts$contrast_effect_size) && is.finite(res_sigma) && res_sigma > 0 && is.finite(res_edf)) {
    tryCatch(
      jaspNg::jasp_with_sandbox_guards(
        as.data.frame(emmeans::eff_size(
          c_raw$em, sigma = res_sigma, edf = res_edf,
          method = .anova_normalize_contrast_coefs(c_raw$clist), level = c_ci_lvl
        )),
        quiet = TRUE
      ),
      error = function(e) NULL
    )
  } else NULL

  rows <- lapply(seq_len(nrow(sm)), function(r) {
    est <- as.numeric(sm$estimate[r])
    d_val <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$effect.size[r])
             else if (isTRUE(fallback_d) && is.finite(res_sigma) && res_sigma > 0) est / res_sigma
             else NA_real_
    list(
      comparison = as.character(sm$contrast[r]),
      estimate   = est,
      se         = as.numeric(sm$SE[r]),
      df         = as.numeric(sm$df[r]),
      t_ratio    = as.numeric(sm$t.ratio[r]),
      p          = as.numeric(sm$p.value[r]),
      ci_lo      = as.numeric(sm$lower.CL[r]),
      ci_hi      = as.numeric(sm$upper.CL[r]),
      cohen_d    = d_val,
      cohen_d_lo = if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$lower.CL[r]) else NA_real_,
      cohen_d_hi = if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$upper.CL[r]) else NA_real_
    )
  })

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
  .emit_table_cols(report, table_id, title, c_cols, rows, footnotes = c_fns)
}

.emit_marginal_means_table <- function(report, table_id, title, em, vars, df_ref, disp_fn, opts) {
  sm <- as.data.frame(summary(em, adjust = opts$marginal_mean_ci_correction, infer = c(TRUE, TRUE), level = 0.95))
  if (length(vars) > 1L) {
    ord_cols <- lapply(vars, function(v) match(as.character(sm[[v]]), jaspNg::jasp_factor_levels(df_ref[[v]], observed_only = TRUE)))
    sm <- sm[do.call(order, ord_cols), , drop = FALSE]
  }
  rows <- lapply(seq_len(nrow(sm)), function(r) {
    ro <- stats::setNames(lapply(vars, function(v) as.character(sm[[v]][r])), vars)
    ro$lsmean  <- as.numeric(sm$emmean[r])
    ro$se      <- as.numeric(sm$SE[r])
    ro$df      <- as.numeric(sm$df[r])
    ro$ci_lo   <- as.numeric(sm$lower.CL[r])
    ro$ci_hi   <- as.numeric(sm$upper.CL[r])
    ro$t_ratio <- as.numeric(sm$t.ratio[r])
    ro$p       <- as.numeric(sm$p.value[r])
    ro
  })
  m_cols <- c(
    lapply(vars, function(v) jaspNg::jasp_col(v, disp_fn(v), "string")),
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
  .emit_table_cols(report, table_id, title, m_cols, rows)
}

.emit_emmeans_posthoc_table <- function(report, table_id, title, ph_raw, opts,
                                        base_adjust = "tukey", ci_overtitle = TRUE,
                                        allow_sidak = FALSE, allow_es = FALSE) {
  pw <- ph_raw$pw
  clean_ab <- ph_raw$clean_ab
  ph_ci_lvl <- opts$post_hoc_ci_level
  ph_pct <- as.integer(round(ph_ci_lvl * 100))

  want_map <- c(
    tukey      = isTRUE(opts$post_hoc_correction_tukey),
    scheffe    = isTRUE(opts$post_hoc_correction_scheffe),
    bonferroni = isTRUE(opts$post_hoc_correction_bonferroni),
    holm       = isTRUE(opts$post_hoc_correction_holm),
    sidak      = isTRUE(allow_sidak) && isTRUE(opts$post_hoc_correction_sidak),
    fdr        = isTRUE(opts$post_hoc_correction_fdr)
  )
  key_map <- c(tukey = "p_tukey", scheffe = "p_scheffe", bonferroni = "p_bonf",
               holm = "p_holm", sidak = "p_sidak", fdr = "p_fdr")

  sm_base <- as.data.frame(summary(pw, adjust = base_adjust, infer = c(TRUE, TRUE), level = ph_ci_lvl))
  p_vecs <- list()
  for (m in names(want_map)) {
    if (!want_map[[m]]) next
    p_vecs[[key_map[[m]]]] <- if (identical(m, base_adjust)) {
      as.numeric(sm_base$p.value)
    } else {
      as.numeric(as.data.frame(summary(pw, adjust = m))$p.value)
    }
  }

  want_es <- isTRUE(allow_es) && isTRUE(opts$post_hoc_type_standard_effect_size)
  es_df <- NULL
  res_sigma <- ph_raw$res_sigma %||% NA_real_
  if (want_es) {
    n_lvls <- nrow(as.data.frame(ph_raw$em))
    bonf_ci_lvl <- if (any(want_map) && n_lvls >= 2L && choose(n_lvls, 2L) > 1L) {
      1.0 - (1.0 - ph_ci_lvl) / choose(n_lvls, 2L)
    } else ph_ci_lvl
    es_df <- tryCatch(
      jaspNg::jasp_with_sandbox_guards(
        as.data.frame(emmeans::eff_size(ph_raw$em, sigma = res_sigma, edf = ph_raw$res_edf, level = bonf_ci_lvl)),
        quiet = TRUE
      ),
      error = function(e) NULL
    )
  }

  rows <- lapply(seq_len(nrow(sm_base)), function(r) {
    est <- as.numeric(sm_base$estimate[r])
    ro <- list(
      contrast_a = clean_ab$a[r],
      contrast_b = clean_ab$b[r],
      estimate   = est,
      ci_lo      = as.numeric(sm_base$lower.CL[r]),
      ci_hi      = as.numeric(sm_base$upper.CL[r]),
      se         = as.numeric(sm_base$SE[r]),
      df         = as.numeric(sm_base$df[r]),
      t_ratio    = as.numeric(sm_base$t.ratio[r])
    )
    if (want_es) {
      ro$cohen_d    <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$effect.size[r])
                       else if (is.finite(res_sigma) && res_sigma > 0) est / res_sigma else NA_real_
      ro$cohen_d_lo <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$lower.CL[r]) else NA_real_
      ro$cohen_d_hi <- if (!is.null(es_df) && r <= nrow(es_df)) as.numeric(es_df$upper.CL[r]) else NA_real_
    }
    for (pk in names(p_vecs)) ro[[pk]] <- p_vecs[[pk]][r]
    ro
  })

  p_cols <- list(
    jaspNg::jasp_col("contrast_a", "", "string"),
    jaspNg::jasp_col("contrast_b", "", "string"),
    jaspNg::jasp_col("estimate", "Mean Difference", "number")
  )
  if (isTRUE(opts$post_hoc_ci)) {
    if (isTRUE(ci_overtitle)) {
      ov_ph <- sprintf("%d%% CI for Mean Difference", ph_pct)
      p_cols <- c(p_cols, list(
        jaspNg::jasp_col("ci_lo", "Lower", "number", overtitle = ov_ph),
        jaspNg::jasp_col("ci_hi", "Upper", "number", overtitle = ov_ph)
      ))
    } else {
      p_cols <- c(p_cols, list(
        jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ph_pct), "number"),
        jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ph_pct), "number")
      ))
    }
  }
  p_cols <- c(p_cols, list(
    jaspNg::jasp_col("se", "SE", "number"),
    jaspNg::jasp_col("df", "df", "number"),
    jaspNg::jasp_col("t_ratio", "t", "number")
  ))
  if (want_es) {
    p_cols <- c(p_cols, list(jaspNg::jasp_col("cohen_d", "Cohen's d", "number")))
    if (isTRUE(opts$post_hoc_ci)) {
      ov_pd <- sprintf("%d%% CI for Cohen's d", ph_pct)
      p_cols <- c(p_cols, list(
        jaspNg::jasp_col("cohen_d_lo", "Lower", "number", overtitle = ov_pd),
        jaspNg::jasp_col("cohen_d_hi", "Upper", "number", overtitle = ov_pd)
      ))
    }
  }
  for (pk in names(p_vecs)) {
    p_cols <- c(p_cols, list(jaspNg::jasp_col(pk, pk, "pvalue")))
  }
  .emit_table_cols(report, table_id, title, p_cols, rows)
}

# ---- Shared Vega-Lite v6 plot emitters ----

.emit_anova_common_plots <- function(report, y, fac_df, rids, y_label, data,
                                     desc_x = NULL, desc_lines = NULL, desc_sep = NULL,
                                     desc_ci = TRUE, desc_err_type = "ci", desc_ci_lvl = 0.95,
                                     desc_normalize = TRUE, desc_pooled_se = FALSE,
                                     bar_x = NULL, bar_sep = NULL, bar_err = FALSE, bar_err_type = "ci",
                                     bar_ci_lvl = 0.95, bar_zero = TRUE,
                                     bar_normalize = TRUE, bar_pooled_se = FALSE,
                                     rc_x = NULL, rc_sep = NULL, rc_horiz = FALSE, rc_y_label = NULL,
                                     qq_plot = FALSE, resid_vec = NULL, qq_ci_lvl = NULL,
                                     subject_ids = NULL, within_factors = character(0)) {
  disp <- function(nm) tryCatch(data$display_name(nm), error = function(e) nm)
  has_subj <- !is.null(subject_ids) && length(subject_ids) == length(y)

  make_slices <- function(sep_col, exclude_cols) {
    if (!is.null(sep_col) && nzchar(sep_col) && (sep_col %in% names(fac_df)) && !(sep_col %in% exclude_cols)) {
      lvls <- jaspNg::jasp_factor_levels(fac_df[[sep_col]], observed_only = TRUE)
      sep_lbl <- disp(sep_col)
      lapply(seq_along(lvls), function(i) {
        lv <- lvls[i]
        list(
          id_for       = function(base) jaspNg::jasp_safe_slug_id(base, lv, idx = i),
          title_suffix = sprintf(" (%s: %s)", sep_lbl, lv),
          sep_lv       = lv,
          mask         = as.character(fac_df[[sep_col]]) == lv
        )
      })
    } else {
      list(list(id_for = function(base) base, title_suffix = "", sep_lv = NULL, mask = rep(TRUE, length(y))))
    }
  }

  # 1. Descriptives plot(s)
  if (!is.null(desc_x) && nzchar(desc_x) && desc_x %in% names(fac_df)) {
    has_lines <- !is.null(desc_lines) && nzchar(desc_lines) && desc_lines %in% names(fac_df) && !identical(desc_lines, desc_x)
    use_facs <- if (has_lines) c(desc_x, desc_lines) else desc_x
    sep_active <- if (!is.null(desc_sep) && nzchar(desc_sep) && (desc_sep %in% names(fac_df)) && !(desc_sep %in% use_facs)) desc_sep else ""
    plot_vars <- if (nzchar(sep_active)) c(use_facs, sep_active) else use_facs
    within_in_plot <- plot_vars[plot_vars %in% within_factors]
    between_in_plot <- plot_vars[!(plot_vars %in% within_factors)]
    use_within_desc <- has_subj && isTRUE(desc_normalize) && length(within_in_plot) > 0L
    all_desc_rows <- if (use_within_desc) {
      .descriptives_grouped_within_df(
        y, fac_df, plot_vars, within_in_plot, between_in_plot,
        subject_ids = subject_ids, ci_level = desc_ci_lvl, use_pooled_se = isTRUE(desc_pooled_se)
      )
    } else NULL
    slices <- make_slices(desc_sep, use_facs)
    err_lbl <- if (identical(desc_err_type, "se")) "SE" else sprintf("%d%% CI", as.integer(round(desc_ci_lvl * 100)))

    for (sl in slices) {
      rows <- if (!is.null(all_desc_rows)) {
        if (nzchar(sep_active) && !is.null(sl$sep_lv)) {
          Filter(function(r) identical(as.character(r[[sep_active]]), as.character(sl$sep_lv)), all_desc_rows)
        } else all_desc_rows
      } else {
        .descriptives_grouped_df(y[sl$mask], fac_df[sl$mask, use_facs, drop = FALSE], ci_level = desc_ci_lvl)
      }
      if (length(rows) == 0L) next
      est <- vapply(rows, `[[`, numeric(1L), "mean")
      if (!has_lines) {
        grps <- vapply(rows, function(r) as.character(r[[desc_x]]), character(1L))
        hw <- if (identical(desc_err_type, "se")) vapply(rows, `[[`, numeric(1L), "se")
              else est - vapply(rows, `[[`, numeric(1L), "ci_lo")
        hw[!is.finite(hw)] <- 0
        spec <- jaspGraphsNg::jg_descriptives_interval(
          groups = grps, estimates = est,
          ci_lower = if (isTRUE(desc_ci)) est - hw else est,
          ci_upper = if (isTRUE(desc_ci)) est + hw else est,
          group_label = disp(desc_x), value_label = y_label,
          interval_label = if (isTRUE(desc_ci)) err_lbl else "",
          width = 440L, height = 300L
        )
        p_w <- 460L
      } else {
        lo <- if (isTRUE(desc_ci)) vapply(rows, function(r) { v <- if (identical(desc_err_type, "se")) r$mean - r$se else r$ci_lo; if (is.finite(v)) v else r$mean }, numeric(1L)) else NULL
        hi <- if (isTRUE(desc_ci)) vapply(rows, function(r) { v <- if (identical(desc_err_type, "se")) r$mean + r$se else r$ci_hi; if (is.finite(v)) v else r$mean }, numeric(1L)) else NULL
        spec <- jaspGraphsNg::jg_multi_series_interval(
          x              = vapply(rows, function(r) as.character(r[[desc_x]]), character(1L)),
          estimates      = est,
          series         = vapply(rows, function(r) as.character(r[[desc_lines]]), character(1L)),
          ci_lower       = lo,
          ci_upper       = hi,
          x_order        = jaspNg::jasp_factor_levels(fac_df[[desc_x]], observed_only = TRUE),
          series_order   = jaspNg::jasp_factor_levels(fac_df[[desc_lines]], observed_only = TRUE),
          x_label        = disp(desc_x),
          value_label    = y_label,
          series_label   = disp(desc_lines),
          interval_label = if (isTRUE(desc_ci)) err_lbl else "",
          connect        = TRUE,
          width          = 460L, height = 300L
        )
        p_w <- 540L
      }
      report$plot(sl$id_for("plots/descriptives"), sprintf("Descriptives Plot \u2014 %s%s", y_label, sl$title_suffix),
                  spec, width = p_w, height = 320L)
    }
  }

  # 2. Bar plot(s)
  if (!is.null(bar_x) && nzchar(bar_x) && bar_x %in% names(fac_df)) {
    bar_sep_active <- if (!is.null(bar_sep) && nzchar(bar_sep) && (bar_sep %in% names(fac_df)) && !identical(bar_sep, bar_x)) bar_sep else ""
    bar_plot_vars <- if (nzchar(bar_sep_active)) c(bar_x, bar_sep_active) else bar_x
    bar_within_in_plot <- bar_plot_vars[bar_plot_vars %in% within_factors]
    bar_between_in_plot <- bar_plot_vars[!(bar_plot_vars %in% within_factors)]
    use_within_bar <- has_subj && isTRUE(bar_normalize) && length(bar_within_in_plot) > 0L
    all_bar_rows <- if (use_within_bar) {
      .descriptives_grouped_within_df(
        y, fac_df, bar_plot_vars, bar_within_in_plot, bar_between_in_plot,
        subject_ids = subject_ids, ci_level = bar_ci_lvl, use_pooled_se = isTRUE(bar_pooled_se)
      )
    } else NULL
    bar_int_lbl <- if (isTRUE(bar_err)) {
      if (identical(bar_err_type, "se")) "\u00B1 1 SE" else sprintf("%d%% CI", as.integer(round(bar_ci_lvl * 100)))
    } else ""
    for (sl in make_slices(bar_sep, bar_x)) {
      rows <- if (!is.null(all_bar_rows)) {
        if (nzchar(bar_sep_active) && !is.null(sl$sep_lv)) {
          Filter(function(r) identical(as.character(r[[bar_sep_active]]), as.character(sl$sep_lv)), all_bar_rows)
        } else all_bar_rows
      } else {
        .descriptives_grouped_df(y[sl$mask], fac_df[sl$mask, bar_x, drop = FALSE], ci_level = bar_ci_lvl)
      }
      if (length(rows) == 0L) next
      est <- vapply(rows, `[[`, numeric(1L), "mean")
      lo <- if (isTRUE(bar_err)) { if (identical(bar_err_type, "se")) est - vapply(rows, `[[`, numeric(1L), "se") else vapply(rows, `[[`, numeric(1L), "ci_lo") } else NULL
      hi <- if (isTRUE(bar_err)) { if (identical(bar_err_type, "se")) est + vapply(rows, `[[`, numeric(1L), "se") else vapply(rows, `[[`, numeric(1L), "ci_hi") } else NULL
      spec <- jaspGraphsNg::jg_bar_plot(
        groups = vapply(rows, function(r) as.character(r[[bar_x]]), character(1L)),
        estimates = est, ci_lower = lo, ci_upper = hi,
        group_label = disp(bar_x), value_label = y_label,
        interval_label = bar_int_lbl, fix_zero = isTRUE(bar_zero),
        width = 440L, height = 300L
      )
      report$plot(sl$id_for("plots/bar"), sprintf("Bar Plot \u2014 %s%s", y_label, sl$title_suffix),
                  spec, width = 460L, height = 320L)
    }
  }

  # 3. Raincloud plot(s)
  if (!is.null(rc_x) && nzchar(rc_x) && rc_x %in% names(fac_df)) {
    rc_ylbl <- if (!is.null(rc_y_label) && nzchar(rc_y_label)) rc_y_label else y_label
    rc_ord <- jaspNg::jasp_factor_levels(fac_df[[rc_x]], observed_only = TRUE)
    for (sl in make_slices(rc_sep, rc_x)) {
      if (sum(sl$mask) < 2L) next
      spec <- jaspGraphsNg::jg_raincloud(
        groups      = as.character(fac_df[[rc_x]][sl$mask]),
        values      = as.numeric(y[sl$mask]),
        row_ids     = if (!is.null(rids)) as.integer(rids[sl$mask]) else NULL,
        group_order = rc_ord,
        group_label = disp(rc_x),
        value_label = rc_ylbl,
        horizontal  = isTRUE(rc_horiz),
        selectable  = !is.null(rids)
      )
      report$plot(sl$id_for("plots/raincloud"), sprintf("Raincloud Plot \u2014 %s%s", rc_ylbl, sl$title_suffix),
                  spec, width = 480L, height = 340L)
    }
  }

  # 4. Q-Q plot of residuals
  if (isTRUE(qq_plot) && !is.null(resid_vec) && length(resid_vec) >= 3L && stats::sd(resid_vec, na.rm = TRUE) > 0) {
    has_rids <- !is.null(rids) && length(rids) == length(resid_vec)
    spec <- jaspGraphsNg::jg_qq_plot(
      residuals  = as.numeric(resid_vec),
      row_ids    = if (has_rids) as.integer(rids) else NULL,
      y_label    = "Standardized Residuals",
      ci_level   = qq_ci_lvl,
      selectable = has_rids
    )
    report$plot("plots/qq", "Q-Q Plot of Residuals", spec, width = 440L, height = 320L)
  }
}

#' Theme-free Bayesian Q-Q plot with posterior predictive residual CrI bars + `jasp_select`.
.anova_qq_cri_plot <- function(residuals, lower = NULL, upper = NULL, row_ids = NULL,
                               y_label = "Standardized Residuals", standardize = TRUE,
                               ci_level = 0.95, width = 440L, height = 320L) {
  has_rids <- !is.null(row_ids) && length(row_ids) == length(residuals)
  fallback_qq <- function() {
    jaspGraphsNg::jg_qq_plot(
      residuals = as.numeric(residuals), row_ids = if (has_rids) as.integer(row_ids) else NULL,
      y_label = y_label, standardize = isTRUE(standardize), selectable = has_rids,
      width = as.integer(width), height = as.integer(height)
    )
  }
  if (is.null(lower) || is.null(upper) || length(lower) != length(residuals) || length(upper) != length(residuals)) {
    return(fallback_qq())
  }
  vals <- as.numeric(residuals); lo_a <- as.numeric(lower); hi_a <- as.numeric(upper)
  rids <- if (has_rids) as.integer(row_ids) else seq.int(0L, length.out = length(vals))
  ok <- is.finite(vals) & is.finite(lo_a) & is.finite(hi_a)
  vals <- vals[ok]; lo_a <- lo_a[ok]; hi_a <- hi_a[ok]; rids <- rids[ok]
  n <- length(vals)
  if (n < 2L) return(fallback_qq())

  if (isTRUE(standardize)) {
    r_mu <- mean(vals); r_sd <- stats::sd(vals)
    if (is.finite(r_sd) && r_sd > 0) {
      vals <- (vals - r_mu) / r_sd; lo_a <- (lo_a - r_mu) / r_sd; hi_a <- (hi_a - r_mu) / r_sd
    }
  }
  ord <- order(vals)
  vals_s <- vals[ord]; lo_s <- lo_a[ord]; hi_s <- hi_a[ord]; rids_s <- rids[ord]
  theo <- stats::qnorm(jaspStatsNg::js_plotting_positions(n, if (n <= 10L) "blom" else "hazen"))

  q_theo <- stats::quantile(theo, probs = c(0.25, 0.75), names = FALSE)
  q_samp <- stats::quantile(vals_s, probs = c(0.25, 0.75), names = FALSE)
  slope <- if (abs(q_theo[2L] - q_theo[1L]) > 1e-12) (q_samp[2L] - q_samp[1L]) / (q_theo[2L] - q_theo[1L]) else 1.0
  intercept <- q_samp[1L] - slope * q_theo[1L]
  ref_df <- data.frame(x = c(min(theo), max(theo)), y = intercept + slope * c(min(theo), max(theo)))

  ci_pct <- as.integer(round(ci_level * 100))
  pts_df <- data.frame(`_row_id` = rids_s, theoretical = theo, sample = vals_s, lower = lo_s, upper = hi_s, check.names = FALSE)
  x_sc <- jaspGraphsNg::vl_scale(zero = FALSE)
  y_sc <- jaspGraphsNg::vl_scale(zero = FALSE)

  err_bars <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_rule(strokeWidth = 1.0, opacity = 0.55, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("theoretical", title = "Theoretical Quantiles", scale = x_sc),
      y  = jaspGraphsNg::vl_q("lower", title = y_label, scale = y_sc),
      y2 = jaspGraphsNg::vl_field("upper")
    )
  ref_line <- jaspGraphsNg::vl_chart(ref_df) |>
    jaspGraphsNg::vl_mark_line(strokeDash = c(5, 4), strokeWidth = 1.5, opacity = 0.75, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = "Theoretical Quantiles", scale = x_sc),
      y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_sc)
    )
  pts <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("theoretical", title = "Theoretical Quantiles", scale = x_sc),
      y       = jaspGraphsNg::vl_q("sample", title = y_label, scale = y_sc),
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.92, 0.25),
      size    = jaspGraphsNg::vl_cond("jasp_select", 55, 36),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
        jaspGraphsNg::vl_tooltip("theoretical:Q", format = ".3f", title = "Theoretical Quantiles"),
        jaspGraphsNg::vl_tooltip("sample:Q", format = ".3f", title = "Sample Quantiles"),
        jaspGraphsNg::vl_tooltip("lower:Q", format = ".3f", title = sprintf("Lower %d%% CrI", ci_pct)),
        jaspGraphsNg::vl_tooltip("upper:Q", format = ".3f", title = sprintf("Upper %d%% CrI", ci_pct))
      )
    ) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))

  jaspGraphsNg::vl_layer(list(err_bars, ref_line, pts)) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}
