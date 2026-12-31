# Shared Bayesian ANOVA / RM-ANOVA / ANCOVA engine (`jaspAnovaNg`).
# Uses `BayesFactor::lmBF` with per-model CAS caching and exact Classic JASP parity.

# Shift-invariant vectorized column sample variance (replaces `matrixStats::colVars`).
.banova_col_vars <- function(m) {
  n <- nrow(m)
  if (n < 2L) return(rep(NA_real_, ncol(m)))
  d <- m - rep(m[1L, ], each = n)
  dm <- colMeans(d)
  colSums((d - rep(dm, each = n))^2) / (n - 1.0)
}

.banova_recode_bf <- function(log_bf10, bf_type) {
  if (length(log_bf10) == 0L) return(numeric(0))
  jaspBayesNg::jb_recode_bf(NA_real_, bf_type, log_bf10 = log_bf10)
}

.banova_compute_interactions_matrix <- function(effects) {
  ne <- length(effects)
  mat <- matrix(FALSE, nrow = ne, ncol = ne, dimnames = list(effects, effects))
  if (ne > 1L) {
    comps <- strsplit(effects, ":", fixed = TRUE)
    for (e in seq_len(ne)) {
      mat[e, ] <- vapply(seq_len(ne), function(ee) all(comps[[e]] %in% comps[[ee]]), logical(1L))
    }
    diag(mat) <- FALSE
  }
  mat
}

.banova_compute_prior_probs <- function(model_formulas, nuisance_safe, opts) {
  n_mod <- length(model_formulas)
  mp <- opts$model_prior
  if (identical(mp, "uniform") || n_mod <= 1L) return(rep(1 / n_mod, n_mod))
  n_preds <- vapply(model_formulas, function(f) if (is.null(f)) 0L else length(attr(stats::terms(f), "term.labels")), integer(1L))
  k <- pmax(n_preds - n_preds[1L], 0L)
  n_tot <- max(k)
  if (n_tot == 0L) return(rep(1 / n_mod, n_mod))

  jaspBayesNg::jb_compute_model_prior_weights(
    n_terms_per_model = k, p_tested = n_tot, model_prior = mp,
    alpha = as.numeric(opts$beta_binomial_parameter_a), beta = as.numeric(opts$beta_binomial_parameter_b),
    lambda = as.numeric(opts$wilson_parameter_lambda), u = as.numeric(opts$castillo_parameter_u),
    p_bernoulli = as.numeric(opts$bernoulli_parameter)
  )
}

.banova_enumerate_models <- function(dep_safe, effect_terms, nuisance_terms,
                                     analysis_type, rm_safe,
                                     enforce_marg_fixed, enforce_marg_slopes, legacy) {
  full_form <- stats::as.formula(paste(dep_safe, "~", paste(c(effect_terms, nuisance_terms), collapse = " + ")))
  never_excl <- if (length(nuisance_terms) > 0L) paste0("^", nuisance_terms, "$") else NULL
  model_space <- BayesFactor::enumerateGeneralModels(
    full_form,
    whichModels  = if (isTRUE(enforce_marg_fixed)) "withmain" else "all",
    neverExclude = never_excl
  )

  nuis_slopes <- character(0)
  if (identical(analysis_type, "RM-ANOVA") && !isTRUE(legacy) && length(rm_safe) > 0L) {
    all_slopes <- labels(stats::terms(stats::as.formula(paste("y ~", paste(rm_safe, collapse = "*")))))
    all_slopes <- all_slopes[-length(all_slopes)]
    if (length(all_slopes) > 0L) {
      nuis_slopes <- paste0(all_slopes, ":subject")
      if (isTRUE(enforce_marg_slopes)) {
        for (i in seq_along(model_space)) {
          add_t <- intersect(all_slopes, labels(stats::terms(model_space[[i]])))
          if (length(add_t) > 0L) {
            upd <- stats::as.formula(paste("~ . +", paste(paste0(add_t, ":subject"), collapse = " + ")))
            model_space[[i]] <- stats::update.formula(model_space[[i]], new = upd)
          }
        }
      } else {
        upd <- stats::as.formula(paste("~ . +", paste(nuis_slopes, collapse = " + ")))
        model_space <- lapply(model_space, stats::update.formula, new = upd)
      }
      nuisance_terms <- c(nuisance_terms, nuis_slopes)
    }
  }

  models <- if (length(nuisance_terms) == 0L) {
    c(list(NULL), model_space)
  } else {
    n_ms <- length(model_space)
    c(list(model_space[[n_ms]]), model_space[-n_ms])
  }
  list(models = models, nuisance = nuisance_terms, nuisance_slopes = nuis_slopes)
}

#' Per-model `BayesFactor::lmBF` evaluator (`_impl` bypasses CAS when unseeded).
.banova_single_model_bf_impl <- function(formula_str, df_model, random_factors,
                                         rscale_fixed, rscale_random, rscale_cont,
                                         iterations, method, seed = NULL) {
  if (is.null(formula_str) || !nzchar(formula_str)) {
    return(list(log_bf = 0.0, error = 0.0, formula_str = ""))
  }
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, jaspNg::jasp_with_sandbox_guards({
    bf <- BayesFactor::lmBF(
      formula      = stats::as.formula(formula_str, env = baseenv()),
      data         = df_model,
      whichRandom  = if (length(random_factors) > 0L) random_factors else NULL,
      progress     = FALSE,
      posterior    = FALSE,
      rscaleFixed  = rscale_fixed,
      rscaleRandom = rscale_random,
      rscaleCont   = rscale_cont,
      iterations   = as.integer(iterations),
      method       = method
    )
    list(
      log_bf      = as.numeric(bf@bayesFactor[1L, "bf"]),
      error       = as.numeric(bf@bayesFactor[1L, "error"]),
      formula_str = formula_str
    )
  }, quiet = TRUE))
}

#' Per-model CAS-cached `BayesFactor::lmBF` evaluator (used only when seeded).
.banova_single_model_bf_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(formula_str, df_model, random_factors,
           rscale_fixed, rscale_random, rscale_cont,
           iterations, method, seed) {
    .banova_single_model_bf_impl(formula_str, df_model, random_factors,
                                 rscale_fixed, rscale_random, rscale_cont,
                                 iterations, method, seed)
  }

.banova_run_bf <- function(use_cache, ...) {
  if (isTRUE(use_cache)) .banova_single_model_bf_step(...) else .banova_single_model_bf_impl(...)
}

.banova_is_random_param <- function(param_name, random_safe) {
  if (length(random_safe) == 0L || identical(param_name, "mu")) return(FALSE)
  any(strsplit(sub("-.*$", "", param_name), ":", fixed = TRUE)[[1L]] %in% random_safe)
}

.banova_decode_param <- function(param_name, cov_safe, safe_display_fn) {
  if (identical(param_name, "mu")) return(list(term_key = "mu", variable = "Intercept", level = ""))
  lhs <- sub("-.*$", "", param_name)
  rhs <- if (grepl("-", param_name, fixed = TRUE)) sub("^[^-]+-", "", param_name) else lhs
  variable <- safe_display_fn(lhs)
  if (!grepl(":", lhs, fixed = TRUE)) {
    lvl <- if ((lhs %in% cov_safe) || identical(rhs, lhs)) "" else rhs
    return(list(term_key = lhs, variable = variable, level = lvl))
  }
  lhs_parts <- strsplit(lhs, ":", fixed = TRUE)[[1L]]
  rhs_parts <- strsplit(rhs, ".&.", fixed = TRUE)[[1L]]
  level <- if (length(rhs_parts) == length(lhs_parts)) {
    paste(vapply(seq_along(lhs_parts), function(k) {
      if (lhs_parts[k] %in% cov_safe && identical(rhs_parts[k], lhs_parts[k])) safe_display_fn(lhs_parts[k]) else rhs_parts[k]
    }, character(1L)), collapse = " & ")
  } else {
    gsub(".&.", " & ", rhs, fixed = TRUE)
  }
  list(term_key = lhs, variable = variable, level = level)
}

.banova_build_design_matrix <- function(pnames, df_model) {
  n_obs <- nrow(df_model); n_p <- length(pnames)
  Z <- matrix(0.0, nrow = n_obs, ncol = n_p, dimnames = list(NULL, pnames))
  cov_centered <- list()
  for (v in names(df_model)) {
    if (is.numeric(df_model[[v]])) { xv <- as.numeric(df_model[[v]]); cov_centered[[v]] <- xv - mean(xv) }
  }
  for (j in seq_len(n_p)) {
    pn <- pnames[j]
    if (identical(pn, "mu")) { Z[, j] <- 1.0; next }
    lhs <- sub("-.*$", "", pn)
    rhs <- if (grepl("-", pn, fixed = TRUE)) sub("^[^-]+-", "", pn) else lhs
    lhs_parts <- strsplit(lhs, ":", fixed = TRUE)[[1L]]
    rhs_parts <- strsplit(rhs, ".&.", fixed = TRUE)[[1L]]
    col_v <- rep(1.0, n_obs)
    for (k in seq_along(lhs_parts)) {
      v <- lhs_parts[k]
      if (!(v %in% names(df_model))) { col_v <- rep(0.0, n_obs); break }
      col_v <- col_v * if (!is.null(cov_centered[[v]])) {
        cov_centered[[v]]
      } else {
        as.numeric(as.character(df_model[[v]]) == (if (k <= length(rhs_parts)) rhs_parts[k] else ""))
      }
    }
    Z[, j] <- col_v
  }
  Z
}

#' Posterior sampling helper for a single model (`_impl` bypasses CAS when unseeded).
.banova_posterior_sample_impl <- function(formula_str, df_model, dep_name, random_factors,
                                          rscale_fixed, rscale_random, rscale_cont,
                                          iterations, seed = NULL) {
  jaspNg::jasp_with_optional_seed(!is.null(seed), seed, jaspNg::jasp_with_sandbox_guards({
    n_iter <- max(as.integer(iterations), 10L)
    y <- as.numeric(df_model[[dep_name]])
    n_obs <- length(y)

    # Intercept-only Null model (Jeffreys prior: mu | y ~ t_{n-1}(ybar, s/sqrt(n)), R² = 0)
    if (is.null(formula_str) || !nzchar(formula_str)) {
      ybar <- mean(y); s2 <- stats::var(y)
      se_mu <- if (is.finite(s2) && s2 > 0 && n_obs > 1L) sqrt(s2 / n_obs) else 0.0
      mu_draws <- if (se_mu > 0 && n_obs > 1L) ybar + se_mu * stats::rt(n_iter, df = n_obs - 1L) else rep(ybar, n_iter)
      preds <- matrix(rep(mu_draws, each = n_obs), nrow = n_obs, ncol = n_iter)
      return(list(fixed_mat = matrix(mu_draws, ncol = 1L, dimnames = list(NULL, "mu")),
                  rsq_samples = rep(0.0, n_iter), resid_mat = y - preds))
    }

    samp <- BayesFactor::lmBF(
      formula      = stats::as.formula(formula_str, env = baseenv()),
      data         = df_model,
      whichRandom  = if (length(random_factors) > 0L) random_factors else NULL,
      progress     = FALSE,
      posterior    = TRUE,
      rscaleFixed  = rscale_fixed,
      rscaleRandom = rscale_random,
      rscaleCont   = rscale_cont,
      iterations   = n_iter
    )
    mat <- as.matrix(samp)
    pmat <- mat[, !grepl("^g$|^g_|^sig2$", colnames(mat)), drop = FALSE]

    # Canonicalize bare covariate names (`COV1` -> `COV1-COV1`) so cov-only & mixed models align in BMA
    pnames <- colnames(pmat)
    bare_idx <- which(pnames != "mu" & !grepl("-", pnames, fixed = TRUE))
    if (length(bare_idx) > 0L) {
      pnames[bare_idx] <- paste0(pnames[bare_idx], "-", pnames[bare_idx])
      colnames(pmat) <- pnames
    }

    preds <- tcrossprod(.banova_build_design_matrix(pnames, df_model), pmat)
    resid_mat <- y - preds
    v_pred <- .banova_col_vars(preds)
    v_res  <- .banova_col_vars(resid_mat)
    denom  <- v_pred + v_res
    rsq <- ifelse(is.finite(denom) & denom > 0, v_pred / denom, 0.0)

    is_rand <- vapply(pnames, .banova_is_random_param, logical(1L), random_safe = random_factors)
    list(fixed_mat = pmat[, !is_rand, drop = FALSE], rsq_samples = as.numeric(rsq), resid_mat = resid_mat)
  }, quiet = TRUE))
}

#' Cached posterior sampling for a single model (seeded only).
.banova_posterior_sample_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(formula_str, df_model, dep_name, random_factors,
           rscale_fixed, rscale_random, rscale_cont,
           iterations, seed) {
    .banova_posterior_sample_impl(formula_str, df_model, dep_name, random_factors,
                                  rscale_fixed, rscale_random, rscale_cont,
                                  iterations, seed)
  }

.banova_run_post <- function(use_cache, ...) {
  if (isTRUE(use_cache)) .banova_posterior_sample_step(...) else .banova_posterior_sample_impl(...)
}

.banova_order_param_names <- function(param_names, term_order, df_safe, cov_safe) {
  if (length(param_names) <= 1L) return(param_names)
  get_term <- function(pn) if (identical(pn, "mu")) "mu" else sub("-.*$", "", pn)
  get_rhs  <- function(pn) if (identical(pn, "mu")) "" else if (grepl("-", pn, fixed = TRUE)) sub("^[^-]+-", "", pn) else pn
  terms_vec <- vapply(param_names, get_term, character(1L))

  ordered <- character(0)
  for (tr in unique(c("mu", term_order, terms_vec))) {
    sub_p <- param_names[terms_vec == tr]
    if (length(sub_p) == 0L) next
    if (length(sub_p) == 1L || identical(tr, "mu") || tr %in% cov_safe) {
      ordered <- c(ordered, sub_p)
      next
    }
    lvl_lists <- lapply(strsplit(tr, ":", fixed = TRUE)[[1L]], function(v) {
      if (v %in% names(df_safe) && is.factor(df_safe[[v]])) levels(df_safe[[v]])
      else if (v %in% names(df_safe) && !is.numeric(df_safe[[v]])) jaspNg::jasp_factor_levels(df_safe[[v]], observed_only = TRUE)
      else v
    })
    expected_rhs <- apply(.jasp_expand_grid(lvl_lists), 1L, paste, collapse = ".&.")
    got_rhs <- vapply(sub_p, get_rhs, character(1L))
    pos <- match(got_rhs, expected_rhs, nomatch = length(expected_rhs) + seq_along(got_rhs))
    ordered <- c(ordered, sub_p[order(pos)])
  }
  unique(c(ordered, param_names))
}

.banova_mix_draws <- function(draw_vecs, w, probs) {
  means_k <- vapply(draw_vecs, mean, numeric(1L))
  vars_k  <- vapply(draw_vecs, function(v) if (length(v) > 1L) stats::var(v) else 0.0, numeric(1L))
  mix_mean <- sum(w * means_k)
  mix_sd   <- sqrt(max(sum(w * (vars_k + (means_k - mix_mean)^2)), 0.0))
  vals_all <- unlist(draw_vecs, use.names = FALSE)
  wts_all  <- unlist(Map(function(v, wi) rep(wi / length(v), length(v)), draw_vecs, w), use.names = FALSE)
  qs <- jaspBayesNg::jb_weighted_quantiles(vals_all, wts_all, probs)
  list(mean = mix_mean, sd = mix_sd, ci_lo = qs[1L], ci_hi = qs[2L], values = vals_all, weights = wts_all)
}

.banova_combine_posterior <- function(sample_list, log_weights, ci_level, term_order,
                                      df_safe, cov_safe, safe_display_fn) {
  n_s <- length(sample_list)
  if (n_s == 0L) return(NULL)
  alpha <- (1 - ci_level) / 2
  probs <- c(alpha, 1 - alpha)

  w_all <- jaspBayesNg::jb_compute_php_from_log_bfs(log_weights)
  if (sum(w_all) <= 0) w_all <- rep(1 / n_s, n_s)

  all_pnames <- .banova_order_param_names(
    unique(unlist(lapply(sample_list, function(s) colnames(s$fixed_mat)), use.names = FALSE)),
    term_order, df_safe, cov_safe
  )

  # Conditional-on-inclusion BMA per non-random parameter
  items <- lapply(all_pnames, function(pn) {
    present <- which(vapply(sample_list, function(s) pn %in% colnames(s$fixed_mat), logical(1L)))
    w_p <- jaspBayesNg::jb_compute_php_from_log_bfs(log_weights[present])
    if (sum(w_p) <= 0) w_p <- rep(1 / length(present), length(present))
    mix <- .banova_mix_draws(lapply(present, function(m) as.numeric(sample_list[[m]]$fixed_mat[, pn])), w_p, probs)
    dec <- .banova_decode_param(pn, cov_safe, safe_display_fn)
    c(list(param_key = pn, term_key = dec$term_key, variable = dec$variable, level = dec$level), mix)
  })

  # Unconditional BMA Gelman R²
  rsq <- .banova_mix_draws(lapply(sample_list, function(s) as.numeric(s$rsq_samples)), w_all, probs)

  # Unconditional BMA per-observation residuals (mean + CrI for Bayesian Q-Q plot)
  n_obs <- nrow(sample_list[[1L]]$resid_mat)
  active_m <- which(w_all > 1e-12)
  if (length(active_m) == 1L) {
    rmat <- sample_list[[active_m[1L]]]$resid_mat
    resid_mean <- rowMeans(rmat)
    rqs <- t(apply(rmat, 1L, stats::quantile, probs = probs, names = FALSE))
    resid_lo <- as.numeric(rqs[, 1L]); resid_hi <- as.numeric(rqs[, 2L])
  } else {
    w_act <- w_all[active_m]; w_act <- w_act / sum(w_act)
    n_it <- vapply(active_m, function(j) ncol(sample_list[[j]]$resid_mat), integer(1L))
    w_cols <- unlist(Map(function(wk, nk) rep(wk / nk, nk), w_act, n_it), use.names = FALSE)
    rmat_all <- do.call(cbind, lapply(active_m, function(j) sample_list[[j]]$resid_mat))
    resid_mean <- as.numeric(rmat_all %*% w_cols)
    resid_lo <- numeric(n_obs); resid_hi <- numeric(n_obs)
    for (i in seq_len(n_obs)) {
      q_i <- jaspBayesNg::jb_weighted_quantiles(rmat_all[i, ], w_cols, probs)
      resid_lo[i] <- q_i[1L]; resid_hi[i] <- q_i[2L]
    }
  }
  r_mu <- mean(resid_mean); r_sd <- stats::sd(resid_mean)
  if (is.finite(r_sd) && r_sd > 0) {
    resid_mean <- (resid_mean - r_mu) / r_sd
    resid_lo   <- (resid_lo - r_mu) / r_sd
    resid_hi   <- (resid_hi - r_mu) / r_sd
  }

  list(items = items, rsq = rsq, resid_mean = resid_mean, resid_lo = resid_lo, resid_hi = resid_hi)
}

.banova_build_rsq_plot <- function(rsq_info, ci_level = 0.95, width = 460L, height = 300L) {
  vals <- as.numeric(rsq_info$values); wts <- as.numeric(rsq_info$weights)
  ok <- is.finite(vals) & is.finite(wts) & (wts > 0)
  vals <- vals[ok]; wts <- wts[ok]
  if (length(vals) < 5L || stats::sd(vals) <= 1e-12) return(NULL)
  wts <- wts / sum(wts)

  q_ext <- jaspBayesNg::jb_weighted_quantiles(vals, wts, c(0.002, 0.998))
  pad <- max(0.03, 0.75 * rsq_info$sd)
  x_lo <- max(0.0, min(q_ext[1L], rsq_info$ci_lo) - pad)
  x_hi <- min(1.0, max(q_ext[2L], rsq_info$ci_hi) + pad)
  if (x_hi - x_lo < 0.06) { mid <- 0.5 * (x_lo + x_hi); x_lo <- max(0.0, mid - 0.03); x_hi <- min(1.0, mid + 0.03) }

  # Logit-transformed bounded KDE on (0, 1) -> f(0) = f(1) = 0 (eliminates boundary spike)
  pos_mask <- vals > 1e-6 & vals < (1 - 1e-6)
  if (sum(pos_mask) < 5L) return(NULL)
  w_in <- wts[pos_mask]; mass_in <- sum(w_in); w_in <- w_in / mass_in
  z_in <- stats::qlogis(vals[pos_mask])
  dn_z <- suppressWarnings(stats::density(z_in, weights = w_in, bw = max(suppressWarnings(stats::bw.nrd0(z_in)), 0.05), n = 512L))

  xg <- seq(x_lo, x_hi, length.out = 200L)
  fx <- numeric(length(xg))
  inner <- xg > 1e-6 & xg < (1 - 1e-6)
  if (any(inner)) {
    fz <- stats::approx(dn_z$x, dn_z$y, xout = stats::qlogis(xg[inner]), yleft = 0.0, yright = 0.0)$y
    fx[inner] <- mass_in * fz / (xg[inner] * (1.0 - xg[inner]))
  }
  fx[!is.finite(fx) | fx < 0] <- 0.0
  if (x_lo <= 1e-6) fx[1L] <- 0.0
  if (x_hi >= 1.0 - 1e-6) fx[length(fx)] <- 0.0
  if (!is.finite(max(fx, na.rm = TRUE)) || max(fx, na.rm = TRUE) <= 0) return(NULL)

  jaspGraphsNg::jg_marginal_posterior(
    x = xg, density = fx, point_estimate = as.numeric(rsq_info$mean), point_label = "Mean R\u00B2",
    ci_lower = as.numeric(rsq_info$ci_lo), ci_upper = as.numeric(rsq_info$ci_hi), ci_level = ci_level,
    zero_line = FALSE, parameter_label = "R\u00B2", y_label = "Posterior Density",
    x_domain = NULL, width = as.integer(width), height = as.integer(height)
  )
}

.banova_emit_posterior_plots <- function(report, items, group_mode = "grouped", ci_level = 0.95,
                                         id_prefix = "plots/posterior",
                                         title_prefix = "Model Averaged Posterior") {
  if (length(items) == 0L) return(invisible(NULL))
  ci_pct <- as.integer(round(ci_level * 100))

  emit_single <- function(it, plot_id, plot_title) {
    vals <- it$values; wts <- it$weights
    if (length(vals) < 5L || stats::sd(vals) <= 1e-12) return(invisible(NULL))
    q_ext <- jaspBayesNg::jb_weighted_quantiles(vals, wts, c(0.002, 0.998))
    pad <- max(0.35 * it$sd, 1e-4)
    gx_lo <- min(q_ext[1L], it$ci_lo) - pad; gx_hi <- max(q_ext[2L], it$ci_hi) + pad
    dn <- suppressWarnings(stats::density(vals, weights = wts / sum(wts), from = gx_lo, to = gx_hi, n = 160L))
    fx <- pmax(as.numeric(dn$y), 0.0)
    if (!is.finite(max(fx, na.rm = TRUE)) || max(fx, na.rm = TRUE) <= 0) return(invisible(NULL))
    x_lbl <- if (nzchar(it$level)) sprintf("%s (%s)", it$variable, it$level) else it$variable
    spec <- jaspGraphsNg::jg_marginal_posterior(
      x = as.numeric(dn$x), density = fx, point_estimate = as.numeric(it$mean), point_label = "Mean",
      ci_lower = as.numeric(it$ci_lo), ci_upper = as.numeric(it$ci_hi), ci_level = ci_level,
      zero_line = !identical(it$term_key, "mu") && gx_lo < 0 && gx_hi > 0,
      parameter_label = x_lbl, y_label = "Posterior Density", x_domain = NULL, width = 460L, height = 300L
    )
    report$plot(plot_id, plot_title, spec, width = 460L, height = 300L)
  }

  for (tk in unique(vapply(items, `[[`, character(1L), "term_key"))) {
    grp_items <- Filter(function(it) identical(it$term_key, tk), items)
    if (length(grp_items) == 0L) next
    var_disp <- grp_items[[1L]]$variable
    tk_slug <- gsub("[^A-Za-z0-9_]+", "_", jaspNg::jasp_slug_id(tk))

    if (identical(group_mode, "grouped") && length(grp_items) > 1L) {
      lo_all <- min(vapply(grp_items, function(it) min(jaspBayesNg::jb_weighted_quantiles(it$values, it$weights, 0.002), it$ci_lo) - max(0.35 * it$sd, 1e-4), numeric(1L)))
      hi_all <- max(vapply(grp_items, function(it) max(jaspBayesNg::jb_weighted_quantiles(it$values, it$weights, 0.998), it$ci_hi) + max(0.35 * it$sd, 1e-4), numeric(1L)))
      lvl_ord <- vapply(grp_items, `[[`, character(1L), "level")
      line_chunks <- list(); max_d <- 0.0
      for (it in grp_items) {
        if (length(it$values) < 5L || stats::sd(it$values) <= 1e-12) next
        dn <- suppressWarnings(stats::density(it$values, weights = it$weights / sum(it$weights), from = lo_all, to = hi_all, n = 160L))
        dy <- pmax(as.numeric(dn$y), 0.0)
        max_d <- max(max_d, max(dy, na.rm = TRUE))
        line_chunks[[length(line_chunks) + 1L]] <- data.frame(x = as.numeric(dn$x), density = dy, level = rep(it$level, length(dn$x)), stringsAsFactors = FALSE)
      }
      if (length(line_chunks) == 0L || max_d <= 0) next
      lines_df <- do.call(rbind, line_chunks)
      n_lv <- length(grp_items)
      cri_df <- data.frame(
        level = lvl_ord,
        mean  = vapply(grp_items, `[[`, numeric(1L), "mean"),
        ci_lo = vapply(grp_items, `[[`, numeric(1L), "ci_lo"),
        ci_hi = vapply(grp_items, `[[`, numeric(1L), "ci_hi"),
        y     = max_d * seq(1.06, 1.06 + 0.055 * (n_lv - 1L), length.out = n_lv),
        stringsAsFactors = FALSE
      )

      x_sc <- jaspGraphsNg::vl_scale(zero = FALSE); y_sc <- jaspGraphsNg::vl_scale(zero = TRUE)
      col_enc <- jaspGraphsNg::vl_n("level", title = "Level", sort = lvl_ord, legend = jaspGraphsNg::vl_legend(title = "Level"))
      layers <- list()
      if (lo_all < 0 && hi_all > 0) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = 0.0)) |>
          jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), opacity = 0.65, strokeWidth = 1.2, clip = TRUE) |>
          jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = var_disp, scale = x_sc))
      }
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lines_df) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = var_disp, scale = x_sc),
          y = jaspGraphsNg::vl_q("density", title = "Posterior Density", scale = y_sc),
          color = col_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("level:N", title = "Level"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = var_disp),
            jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Posterior Density")
          )
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cri_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 1.8, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("ci_lo", title = var_disp, scale = x_sc), x2 = jaspGraphsNg::vl_field("ci_hi"),
          y = jaspGraphsNg::vl_q("y", title = "Posterior Density", scale = y_sc), color = col_enc
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cri_df) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 60, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("mean", title = var_disp, scale = x_sc),
          y = jaspGraphsNg::vl_q("y", title = "Posterior Density", scale = y_sc),
          color = col_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("level:N", title = "Level"),
            jaspGraphsNg::vl_tooltip("mean:Q", format = ".3f", title = "Mean"),
            jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = sprintf("Lower %d%% CrI", ci_pct)),
            jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = sprintf("Upper %d%% CrI", ci_pct))
          )
        )
      spec <- jaspGraphsNg::vl_layer(layers) |>
        jaspGraphsNg::vl_resolve_scale(color = "shared") |>
        jaspGraphsNg::vl_resolve_legend(color = "shared") |>
        jaspGraphsNg::vl_properties(width = 460L, height = 300L)
      report$plot(paste0(id_prefix, "/", tk_slug), sprintf("%s \u2014 %s", title_prefix, var_disp),
                  spec, width = 460L, height = 300L)
    } else {
      for (k in seq_along(grp_items)) {
        it <- grp_items[[k]]
        pid <- if (nzchar(it$level)) paste0(id_prefix, "/", tk_slug, "_", k) else paste0(id_prefix, "/", tk_slug)
        ptl <- if (nzchar(it$level)) sprintf("%s \u2014 %s (%s)", title_prefix, it$variable, it$level) else sprintf("%s \u2014 %s", title_prefix, it$variable)
        emit_single(it, pid, ptl)
      }
    }
  }
}

.banova_emit_posterior_section <- function(report, post_res, ci_lvl, rids,
                                           want_est, want_cri, want_rsq_plot, want_post_plot, want_qq,
                                           group_mode, ids, titles, footnote = NULL) {
  if (is.null(post_res)) return(invisible(NULL))
  ci_pct <- as.integer(round(ci_lvl * 100))

  if (isTRUE(want_est) && length(post_res$items) > 0L) {
    pe_rows <- lapply(post_res$items, function(it) {
      list(variable = it$variable, level = it$level, mean = as.numeric(it$mean),
           sd = as.numeric(it$sd), ci_lo = as.numeric(it$ci_lo), ci_hi = as.numeric(it$ci_hi))
    })
    report$table(
      ids$est, titles$est,
      columns = list(
        jaspNg::jasp_col("variable", "Variable", "string"),
        jaspNg::jasp_col("level", "Level", "string"),
        jaspNg::jasp_col("mean", "Mean", "number"),
        jaspNg::jasp_col("sd", "SD", "number"),
        jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ci_pct), "number"),
        jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ci_pct), "number")
      ),
      rows = pe_rows, footnotes = footnote
    )
  }

  if (isTRUE(want_cri) && !is.null(post_res$rsq)) {
    report$table(
      ids$rsq_tab, titles$rsq_tab,
      columns = list(
        jaspNg::jasp_col("mean", "Mean", "number"),
        jaspNg::jasp_col("sd", "SD", "number"),
        jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ci_pct), "number"),
        jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ci_pct), "number")
      ),
      rows = list(list(mean = as.numeric(post_res$rsq$mean), sd = as.numeric(post_res$rsq$sd),
                       ci_lo = as.numeric(post_res$rsq$ci_lo), ci_hi = as.numeric(post_res$rsq$ci_hi))),
      footnotes = footnote
    )
  }

  if (isTRUE(want_rsq_plot) && !is.null(post_res$rsq)) {
    spec_r2 <- .banova_build_rsq_plot(post_res$rsq, ci_level = ci_lvl, width = 460L, height = 300L)
    if (!is.null(spec_r2)) report$plot(ids$rsq_plot, titles$rsq_plot, spec_r2, width = 480L, height = 320L)
  }

  if (isTRUE(want_post_plot) && length(post_res$items) > 0L) {
    .banova_emit_posterior_plots(report, post_res$items, group_mode = group_mode, ci_level = ci_lvl,
                                 id_prefix = ids$post_prefix, title_prefix = titles$post_prefix)
  }

  if (isTRUE(want_qq) && length(post_res$resid_mean) >= 3L && stats::sd(post_res$resid_mean, na.rm = TRUE) > 0) {
    spec_qq <- .anova_qq_cri_plot(
      residuals = post_res$resid_mean, lower = post_res$resid_lo, upper = post_res$resid_hi,
      row_ids = rids, y_label = "Standardized Residuals", ci_level = ci_lvl, width = 440L, height = 320L
    )
    report$plot(ids$qq_plot, titles$qq_plot, spec_qq, width = 440L, height = 320L)
  }
}

#' Bayesian Post Hoc raw log-BF evaluator (`_impl` bypasses CAS when unseeded).
.banova_posthoc_impl <- function(y, grp_vec, paired, seed = NULL) {
  g <- if (is.factor(grp_vec)) droplevels(grp_vec) else jaspNg::jasp_to_factor(grp_vec)
  lvls <- levels(g); k <- length(lvls)
  if (k < 2L) return(list())

  rows <- list()
  for (i in seq_len(k - 1L)) {
    for (j in (i + 1L):k) {
      yi <- y[g == lvls[i]]; yj <- y[g == lvls[j]]
      use_paired <- isTRUE(paired) && length(yi) == length(yj)
      bf_obj <- jaspNg::jasp_with_optional_seed(!is.null(seed), seed, jaspNg::jasp_with_sandbox_guards(
        BayesFactor::ttestBF(x = yi, y = yj, paired = use_paired, rscale = 1 / sqrt(2)),
        quiet = TRUE
      ))
      rows[[length(rows) + 1L]] <- list(
        group_a   = lvls[i],
        group_b   = lvls[j],
        log_bf    = as.numeric(bf_obj@bayesFactor[1L, "bf"]),
        error_pct = as.numeric(bf_obj@bayesFactor[1L, "error"]) * 100
      )
    }
  }
  list(k = k, pairs = rows)
}

#' Cached Bayesian Post Hoc raw log-BF step (seeded only).
.banova_posthoc_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(y, grp_vec, paired, seed) {
    .banova_posthoc_impl(y = y, grp_vec = grp_vec, paired = paired, seed = seed)
  }

.banova_run_posthoc <- function(use_cache, ...) {
  if (isTRUE(use_cache)) .banova_posthoc_step(...) else .banova_posthoc_impl(...)
}

#' Core orchestrator shared by `AnovaBayesian`, `AncovaBayesian`, `AnovaRepeatedMeasuresBayesian`.
.run_banova_core <- function(report, df_safe, dep_safe, dep_disp,
                             effect_terms, nuisance_terms, random_safe,
                             rm_safe, fac_safe, safe_display_fn,
                             analysis_type, opts, rids = NULL) {
  if (length(effect_terms) == 0L) {
    report$callout(
      id = "hint",
      content = "Bayes factor is undefined -- all effects are specified as nuisance.",
      level = "warning",
      title = "Bayesian ANOVA"
    )
    return(report)
  }

  enum <- .banova_enumerate_models(
    dep_safe = dep_safe, effect_terms = effect_terms, nuisance_terms = nuisance_terms,
    analysis_type = analysis_type, rm_safe = rm_safe,
    enforce_marg_fixed = isTRUE(opts$enforce_principle_of_marginality_fixed_effects),
    enforce_marg_slopes = isTRUE(opts$enforce_principle_of_marginality_random_slopes),
    legacy = isTRUE(opts$legacy_results)
  )
  models <- enum$models; all_nuis <- enum$nuisance; nuis_slopes <- enum$nuisance_slopes
  n_models <- length(models); n_effects <- length(effect_terms)
  eff_canon <- vapply(effect_terms, .term_key_canon, character(1L))

  effects_mat <- matrix(FALSE, nrow = n_models, ncol = n_effects, dimnames = list(NULL, effect_terms))
  model_titles <- character(n_models)
  decode_nuis_lbl <- function(tr) if (identical(tr, "subject")) "subject" else safe_display_fn(tr)

  for (m in seq_len(n_models)) {
    f_m <- models[[m]]
    if (m == 1L) {
      if (length(all_nuis) == 0L) {
        model_titles[m] <- "Null model"
      } else if (identical(analysis_type, "RM-ANOVA") && !isTRUE(opts$legacy_results)) {
        base_lbls <- vapply(setdiff(all_nuis, nuis_slopes), decode_nuis_lbl, character(1L))
        model_titles[m] <- if (length(base_lbls) == 1L) {
          sprintf("Null model (incl. %s and random slopes)", base_lbls)
        } else {
          sprintf("Null model (incl. %s, and random slopes)", paste(base_lbls, collapse = ", "))
        }
      } else {
        model_titles[m] <- sprintf("Null model (incl. %s)", paste(vapply(all_nuis, decode_nuis_lbl, character(1L)), collapse = ", "))
      }
      next
    }
    m_canon <- vapply(attr(stats::terms(f_m), "term.labels"), .term_key_canon, character(1L))
    hit <- match(m_canon, eff_canon, nomatch = 0L)
    effects_mat[m, hit[hit > 0L]] <- TRUE
    shown <- if (isTRUE(opts$hide_nuisance_parameters)) effect_terms[effects_mat[m, ]]
             else c(effect_terms[effects_mat[m, ]], setdiff(all_nuis, nuis_slopes))
    model_titles[m] <- paste(vapply(shown, safe_display_fn, character(1L)), collapse = " + ")
  }
  rownames(effects_mat) <- model_titles

  prior_probs <- .banova_compute_prior_probs(models, all_nuis, opts)
  bf_iters  <- if (identical(opts$sampling_method_numeric_accuracy, "auto")) 10000L else as.integer(opts$samples_numeric_accuracy)
  bf_method <- if (identical(opts$integration_method, "automatic")) "auto" else "laplace"
  seeded    <- isTRUE(opts$set_seed)
  seed_val  <- if (seeded) as.integer(opts$seed) else NULL

  rscale_fixed  <- as.numeric(opts$cauchy_prior_scale_fixed_effects)
  rscale_random <- as.numeric(opts$cauchy_prior_scale_random_effects)
  rscale_cont   <- if (identical(analysis_type, "ANOVA")) "medium" else as.numeric(opts$cauchy_prior_scale_covariates)

  # Evaluate each candidate model via its own CAS-cached step (when seeded)
  raw_log_bf <- numeric(n_models); raw_err <- numeric(n_models); f_strs <- character(n_models)
  for (m in seq_len(n_models)) {
    f_m <- models[[m]]
    f_str <- if (is.null(f_m)) "" else paste(deparse(f_m, width.cutoff = 500L), collapse = " ")
    f_strs[m] <- f_str
    if (!nzchar(f_str)) next
    used_vars <- unique(all.vars(f_m))
    res_m <- .banova_run_bf(
      use_cache = seeded,
      formula_str = f_str, df_model = df_safe[, used_vars, drop = FALSE],
      random_factors = intersect(random_safe, used_vars),
      rscale_fixed = rscale_fixed, rscale_random = rscale_random, rscale_cont = rscale_cont,
      iterations = bf_iters, method = bf_method, seed = seed_val
    )
    raw_log_bf[m] <- res_m$log_bf
    raw_err[m]    <- res_m$error
  }

  any_nuis <- identical(analysis_type, "RM-ANOVA") || length(all_nuis) > 0L
  log_bf_vs_null <- raw_log_bf; err_vs_null <- raw_err
  if (any_nuis) {
    log_bf_vs_null <- raw_log_bf - raw_log_bf[1L]
    err_vs_null    <- sqrt(raw_err^2 + raw_err[1L]^2)
    err_vs_null[1L] <- 0.0
  }

  mp_res      <- jaspBayesNg::jb_compute_model_posteriors(log_bf_vs_null, prior_probs)
  prior_probs <- mp_res$prior_probs
  log_prior   <- mp_res$log_prior_probs
  log_post    <- mp_res$log_post_probs
  post_probs  <- mp_res$post_probs
  bfm_out     <- if (identical(opts$bayes_factor_type, "LogBF10")) mp_res$log_bf_m else mp_res$bf_m

  ord <- order(log_bf_vs_null, decreasing = TRUE)
  if (identical(opts$bayes_factor_order, "nullModelTop")) {
    ord <- c(1L, ord[-which(ord == 1L)])
    bf_disp <- .banova_recode_bf(log_bf_vs_null[ord], opts$bayes_factor_type)
    err_disp <- err_vs_null[ord] * 100
  } else {
    bf_disp <- .banova_recode_bf(log_bf_vs_null[ord] - log_bf_vs_null[ord[1L]], opts$bayes_factor_type)
    e_ord <- err_vs_null[ord]; e_ord[which(ord == 1L)] <- 0.0
    err_disp <- sqrt(e_ord^2 + e_ord[1L]^2) * 100
  }
  err_disp[1L] <- NA_real_

  n_show <- if (identical(opts$models_shown, "unlimited")) n_models else min(n_models, as.integer(opts$num_models_shown))
  bf_col_label  <- jaspBayesNg::jb_bf_header(opts$bayes_factor_type)
  bfm_col_label <- if (identical(opts$bayes_factor_type, "LogBF10")) "log(BF\u2098)" else "BF\u2098"

  mc_rows <- lapply(seq_len(n_show), function(i) {
    m <- ord[i]
    list(model = model_titles[m], p_m = prior_probs[m], p_m_data = post_probs[m],
         bfm = bfm_out[m], bf = bf_disp[i], error_pct = err_disp[i])
  })
  mc_fn <- character(0)
  if (any_nuis) {
    if (identical(analysis_type, "RM-ANOVA") && !isTRUE(opts$legacy_results)) {
      base_lbls <- vapply(setdiff(all_nuis, nuis_slopes), decode_nuis_lbl, character(1L))
      mc_fn <- c(mc_fn, sprintf("All models include %s, and random slopes for all repeated measures factors.", paste(base_lbls, collapse = ", ")))
    } else {
      mc_fn <- c(mc_fn, sprintf("All models include %s.", paste(vapply(all_nuis, decode_nuis_lbl, character(1L)), collapse = ", ")))
    }
  }
  if (n_show < n_models) {
    mc_fn <- c(mc_fn, sprintf("Table displays only a subset of models; to see all %d models, select 'No' under 'Limit No. Models Shown'.", n_models))
  }

  report$table(
    "model_comparison", "Model Comparison",
    columns = list(
      jaspNg::jasp_col("model", "Models", "string"),
      jaspNg::jasp_col("p_m", "P(M)", "number"),
      jaspNg::jasp_col("p_m_data", "P(M|data)", "number"),
      jaspNg::jasp_col("bfm", bfm_col_label, "number"),
      jaspNg::jasp_col("bf", bf_col_label, "number"),
      jaspNg::jasp_col("error_pct", "error %", "number")
    ),
    rows = mc_rows, footnotes = mc_fn
  )

  # 2. Analysis of Effects (`allModels` vs `matchedModels`, strictly in log-space)
  if (isTRUE(opts$effects)) {
    incl_res <- if (identical(opts$effects_type, "matchedModels")) {
      jaspBayesNg::jb_matched_inclusion_bfs(
        effects_mat, log_post, log_prior,
        interactions_mat = .banova_compute_interactions_matrix(effect_terms),
        normalize_matched = FALSE
      )
    } else {
      jaspBayesNg::jb_inclusion_bfs(effects_mat, log_post, log_prior)
    }
    bf_incl_disp <- .banova_recode_bf(incl_res$log_bf_incl, opts$bayes_factor_type)
    eff_rows <- lapply(seq_len(n_effects), function(i) {
      list(effect = safe_display_fn(effect_terms[i]),
           p_incl = incl_res$p_incl_prior[i], p_excl = incl_res$p_excl_prior[i],
           p_incl_data = incl_res$p_incl[i], p_excl_data = incl_res$p_excl[i],
           bf_incl = bf_incl_disp[i])
    })
    report$table(
      "effects", if (identical(analysis_type, "RM-ANOVA")) "Analysis of Effects" else sprintf("Analysis of Effects - %s", dep_disp),
      columns = list(
        jaspNg::jasp_col("effect", "Effects", "string"),
        jaspNg::jasp_col("p_incl", "P(incl)", "number"),
        jaspNg::jasp_col("p_excl", "P(excl)", "number"),
        jaspNg::jasp_col("p_incl_data", "P(incl|data)", "number"),
        jaspNg::jasp_col("p_excl_data", "P(excl|data)", "number"),
        jaspNg::jasp_col("bf_incl", jaspBayesNg::jb_bf_incl_header(opts$bayes_factor_type), "number")
      ),
      rows = eff_rows,
      footnotes = if (identical(opts$effects_type, "matchedModels")) {
        "Compares models that contain the effect to equivalent models stripped of the effect. Higher-order interactions are excluded. Analysis suggested by Sebastiaan Math\u00F4t."
      } else NULL
    )
  }

  # 3. Descriptives with Credible Interval
  ci_lvl <- opts$credible_interval
  if (isTRUE(opts$descriptives) && length(fac_safe) > 0L) {
    .emit_descriptives_table(
      report, df_safe[[dep_safe]], df_safe[, fac_safe, drop = FALSE],
      disp_fn = safe_display_fn,
      title = if (identical(analysis_type, "RM-ANOVA")) "Descriptives" else sprintf("Descriptives - %s", dep_disp),
      ci_level = ci_lvl
    )
  }

  # 4. Model-Averaged Posterior Summary / R² / Posterior Plots / Bayesian Q-Q Plot
  cov_safe <- opts$.cov_safe %||% character(0)
  mcmc_iters <- if (identical(opts$sampling_method_mcmc, "auto")) 1000L else as.integer(opts$samples_mcmc)

  if (isTRUE(opts$posterior_estimates) || isTRUE(opts$cri_table) ||
      isTRUE(opts$model_averaged_posterior_plot) || isTRUE(opts$qq_plot) || isTRUE(opts$rsq_plot)) {
    bma_sel <- jaspBayesNg::jb_select_bma_models(post_probs, effects_mat = effects_mat)
    sample_idx <- if (length(bma_sel$indices) > 0L) bma_sel$indices else ord[1L]
    bma_omitted_fn <- jaspBayesNg::jb_omitted_mass_footnote(length(sample_idx), n_models, bma_sel$omitted_mass)

    sample_list <- lapply(sample_idx, function(m) {
      f_str <- f_strs[m]
      used_v <- if (nzchar(f_str)) unique(all.vars(models[[m]])) else dep_safe
      .banova_run_post(
        use_cache = seeded,
        formula_str = f_str, df_model = df_safe[, used_v, drop = FALSE], dep_name = dep_safe,
        random_factors = if (nzchar(f_str)) intersect(random_safe, used_v) else character(0),
        rscale_fixed = rscale_fixed, rscale_random = rscale_random, rscale_cont = rscale_cont,
        iterations = mcmc_iters, seed = seed_val
      )
    })
    bma_res <- .banova_combine_posterior(
      sample_list = sample_list, log_weights = log_post[sample_idx], ci_level = ci_lvl,
      term_order = c(effect_terms, setdiff(all_nuis, c(random_safe, nuis_slopes))),
      df_safe = df_safe, cov_safe = cov_safe, safe_display_fn = safe_display_fn
    )
    .banova_emit_posterior_section(
      report, bma_res, ci_lvl, rids,
      want_est = opts$posterior_estimates, want_cri = opts$cri_table,
      want_rsq_plot = opts$rsq_plot, want_post_plot = opts$model_averaged_posterior_plot, want_qq = opts$qq_plot,
      group_mode = opts$group_posterior,
      ids = list(est = "posterior_estimates", rsq_tab = "posterior_rsq", rsq_plot = "plots/rsq",
                 post_prefix = "plots/posterior", qq_plot = "plots/qq"),
      titles = list(est = "Model Averaged Posterior Summary", rsq_tab = "Model Averaged R\u00B2",
                    rsq_plot = "Model Averaged Posterior R\u00B2", post_prefix = "Model Averaged Posterior",
                    qq_plot = "Q-Q Plot of Residuals"),
      footnote = bma_omitted_fn
    )
  }

  # 4b. Single Model Inference (SMI)
  smi_terms_safe <- opts$.smi_terms_safe %||% character(0)
  if (length(smi_terms_safe) > 0L && (isTRUE(opts$single_model_estimates) || isTRUE(opts$single_model_cri_table) ||
      isTRUE(opts$single_model_posterior_plot) || isTRUE(opts$single_model_qq_plot) || isTRUE(opts$single_model_rsq_plot))) {
    smi_all_terms <- if (identical(analysis_type, "RM-ANOVA")) unique(c(smi_terms_safe, "subject")) else unique(smi_terms_safe)
    smi_form_str <- paste(dep_safe, "~", paste(smi_all_terms, collapse = " + "))
    smi_used_v <- unique(all.vars(stats::as.formula(smi_form_str)))
    smi_sample <- .banova_run_post(
      use_cache = seeded,
      formula_str = smi_form_str, df_model = df_safe[, smi_used_v, drop = FALSE], dep_name = dep_safe,
      random_factors = intersect(random_safe, smi_used_v),
      rscale_fixed = rscale_fixed, rscale_random = rscale_random, rscale_cont = rscale_cont,
      iterations = mcmc_iters, seed = seed_val
    )
    smi_res <- .banova_combine_posterior(
      sample_list = list(smi_sample), log_weights = 0.0, ci_level = ci_lvl,
      term_order = smi_terms_safe, df_safe = df_safe, cov_safe = cov_safe, safe_display_fn = safe_display_fn
    )
    .banova_emit_posterior_section(
      report, smi_res, ci_lvl, rids,
      want_est = opts$single_model_estimates, want_cri = opts$single_model_cri_table,
      want_rsq_plot = opts$single_model_rsq_plot, want_post_plot = opts$single_model_posterior_plot, want_qq = opts$single_model_qq_plot,
      group_mode = opts$single_model_group_posterior,
      ids = list(est = "single_model/posterior_estimates", rsq_tab = "single_model/rsq", rsq_plot = "plots/single_model_rsq",
                 post_prefix = "plots/single_model_posterior", qq_plot = "plots/single_model_qq"),
      titles = list(est = "Single Model Posterior Summary", rsq_tab = "Single Model R\u00B2",
                    rsq_plot = "Single Model Posterior R\u00B2", post_prefix = "Single Model Posterior",
                    qq_plot = "Single Model Q-Q Plot of Residuals")
    )
  }

  # 5. Bayesian Post Hoc Comparisons (Westfall 1997 multiplicity adjustment)
  ph_terms <- jaspNg::jasp_parse_model_terms(opts$post_hoc_terms, include_nuisance = FALSE)
  if (length(ph_terms) > 0L) {
    ph_bf_lbl <- if (isTRUE(opts$post_hoc_null_control)) {
      if (identical(opts$bayes_factor_type, "LogBF10")) "log(BF\u2081\u2080, U)" else paste0(bf_col_label, ", U")
    } else bf_col_label

    for (tv in ph_terms) {
      sv <- tv[1L]
      if (!(sv %in% names(df_safe))) next
      is_paired <- identical(analysis_type, "RM-ANOVA") && (sv %in% rm_safe)
      if (identical(analysis_type, "RM-ANOVA") && ("subject" %in% names(df_safe))) {
        # Aggregate per (subject, group) so between-subject factors compare subject means and paired align by subject.
        agg <- stats::aggregate(stats::setNames(list(df_safe[[dep_safe]]), dep_safe),
                                by = list(subject = df_safe[["subject"]], grp = df_safe[[sv]]), FUN = mean)
        agg <- agg[order(agg$grp, agg$subject), , drop = FALSE]
        lvls_sv <- if (is.factor(df_safe[[sv]])) levels(df_safe[[sv]]) else jaspNg::jasp_factor_levels(df_safe[[sv]], observed_only = TRUE)
        y_ph <- as.numeric(agg[[dep_safe]])
        grp_ph <- factor(as.character(agg$grp), levels = lvls_sv)
      } else {
        y_ph <- df_safe[[dep_safe]]; grp_ph <- df_safe[[sv]]
      }
      ph_raw <- .banova_run_posthoc(use_cache = seeded, y = y_ph, grp_vec = grp_ph, paired = is_paired, seed = seed_val)
      if (length(ph_raw) == 0L || length(ph_raw$pairs) == 0L) next
      prior_odds_10 <- if (isTRUE(opts$post_hoc_null_control)) jaspBayesNg::jb_westfall_prior_odds(ph_raw$k) else 1.0
      is_bf01 <- identical(opts$bayes_factor_type, "BF01")
      prior_odds <- if (is_bf01) 1.0 / prior_odds_10 else prior_odds_10
      ph_rows <- lapply(ph_raw$pairs, function(pr) {
        list(
          group_a    = pr$group_a,
          group_b    = pr$group_b,
          prior_odds = prior_odds,
          post_odds  = jaspBayesNg::jb_safe_exp(log(prior_odds) + (if (is_bf01) -pr$log_bf else pr$log_bf)),
          bf         = .banova_recode_bf(pr$log_bf, opts$bayes_factor_type),
          error_pct  = pr$error_pct
        )
      })
      report$table(
        sprintf("posthoc/%s", sv), sprintf("Post Hoc Comparisons - %s", safe_display_fn(sv)),
        columns = list(
          jaspNg::jasp_col("group_a", "", "string"),
          jaspNg::jasp_col("group_b", "", "string"),
          jaspNg::jasp_col("prior_odds", "Prior Odds", "number"),
          jaspNg::jasp_col("post_odds", "Posterior Odds", "number"),
          jaspNg::jasp_col("bf", ph_bf_lbl, "number"),
          jaspNg::jasp_col("error_pct", "error %", "number")
        ),
        rows = ph_rows,
        footnotes = if (isTRUE(opts$post_hoc_null_control)) jaspBayesNg::jb_westfall_post_hoc_footnote() else NULL
      )
    }
  }

  # 6. Common Plots (Descriptives, Bar, Raincloud)
  .emit_anova_common_plots(
    report = report, y = df_safe[[dep_safe]], fac_df = df_safe[, fac_safe, drop = FALSE],
    rids = rids, y_label = dep_disp, data = list(display_name = safe_display_fn),
    desc_x = opts$.desc_x_safe %||% "", desc_lines = opts$.desc_lines_safe %||% "",
    desc_sep = opts$.desc_sep_safe %||% "", desc_ci = isTRUE(opts$descriptive_plot_ci),
    desc_err_type = "ci", desc_ci_lvl = opts$descriptive_plot_ci_level,
    bar_x = opts$.bar_x_safe %||% "", bar_sep = opts$.bar_sep_safe %||% "",
    bar_err = isTRUE(opts$bar_plot_error_bars), bar_err_type = opts$bar_plot_error_bar_type,
    bar_ci_lvl = opts$bar_plot_ci_interval, bar_zero = isTRUE(opts$bar_plot_horizontal_zero_fix),
    rc_x = opts$.rc_x_safe %||% "", rc_sep = opts$.rc_sep_safe %||% "",
    rc_horiz = isTRUE(opts$rain_cloud_horizontal_display), rc_y_label = opts$rain_cloud_y_axis_label,
    qq_plot = FALSE, resid_vec = NULL, qq_ci_lvl = NULL
  )

  report
}
