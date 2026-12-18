# Shared Bayesian ANOVA / RM-ANOVA / ANCOVA engine (`jaspAnovaNg`).
# Uses `BayesFactor::lmBF` with per-model CAS caching and exact Classic JASP parity.

.banova_log1mexp <- function(x) {
  a0 <- -0.69314718055994528623
  ifelse(x < a0, log1p(-exp(x)), log(-expm1(x)))
}

.banova_recode_bf <- function(log_bf10, bf_type) {
  if (identical(bf_type, "BF01")) {
    exp(-log_bf10)
  } else if (identical(bf_type, "LogBF10")) {
    log_bf10
  } else {
    exp(log_bf10)
  }
}

.banova_compute_interactions_matrix <- function(effects) {
  ne <- length(effects)
  mat <- matrix(FALSE, nrow = ne, ncol = ne, dimnames = list(effects, effects))
  if (ne > 1L) {
    comps <- strsplit(effects, ":", fixed = TRUE)
    for (e in seq_len(ne)) {
      mat[e, ] <- vapply(seq_len(ne), function(ee) {
        sum(comps[[e]] %in% comps[[ee]]) == length(comps[[e]])
      }, logical(1L))
    }
    diag(mat) <- FALSE
  }
  mat
}

.banova_compute_prior_probs <- function(model_formulas, nuisance_safe, opts) {
  n_mod <- length(model_formulas)
  mp <- opts$model_prior
  if (identical(mp, "uniform") || n_mod <= 1L) {
    return(rep(1 / n_mod, n_mod))
  }
  n_preds <- vapply(model_formulas, function(f) {
    if (is.null(f)) 0L else length(attr(stats::terms(f), "term.labels"))
  }, integer(1L))
  n_nuis <- n_preds[1L]
  k <- pmax(n_preds - n_nuis, 0L)
  n_tot <- max(k)
  if (n_tot == 0L) return(rep(1 / n_mod, n_mod))

  if (mp %in% c("betaBinomial", "Wilson", "Castillo")) {
    alpha <- if (identical(mp, "betaBinomial")) as.numeric(opts$beta_binomial_parameter_a) else 1.0
    beta  <- if (identical(mp, "betaBinomial")) {
      as.numeric(opts$beta_binomial_parameter_b)
    } else if (identical(mp, "Wilson")) {
      n_tot * as.numeric(opts$wilson_parameter_lambda)
    } else {
      n_tot ^ as.numeric(opts$castillo_parameter_u)
    }
    lp <- lbeta(k + alpha, n_tot - k + beta) - lbeta(alpha, beta)
    probs <- exp(lp)
  } else if (identical(mp, "Bernoulli")) {
    p <- as.numeric(opts$bernoulli_parameter)
    probs <- exp(k * log(p) + (n_tot - k) * log(1 - p))
  } else {
    probs <- rep(1 / n_mod, n_mod)
  }
  probs / sum(probs)
}

.banova_enumerate_models <- function(dep_safe, effect_terms, nuisance_terms,
                                     analysis_type, rm_safe,
                                     enforce_marg_fixed, enforce_marg_slopes, legacy) {
  all_terms <- c(effect_terms, nuisance_terms)
  rhs <- paste(all_terms, collapse = " + ")
  full_form <- stats::as.formula(paste(dep_safe, "~", rhs))
  never_excl <- if (length(nuisance_terms) > 0L) paste0("^", nuisance_terms, "$") else NULL

  which_m <- if (isTRUE(enforce_marg_fixed)) "withmain" else "all"
  model_space <- BayesFactor::enumerateGeneralModels(
    full_form,
    whichModels  = which_m,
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
          pres <- labels(stats::terms(model_space[[i]]))
          add_t <- intersect(all_slopes, pres)
          if (length(add_t) > 0L) {
            add_s <- paste0(add_t, ":subject")
            upd <- stats::as.formula(paste("~ . +", paste(add_s, collapse = " + ")))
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

  if (length(nuisance_terms) == 0L) {
    models <- c(list(NULL), model_space)
  } else {
    # Put null model (last in enumerateGeneralModels when neverExclude is set) first
    n_ms <- length(model_space)
    models <- c(list(model_space[[n_ms]]), model_space[-n_ms])
  }

  list(models = models, nuisance = nuisance_terms, nuisance_slopes = nuis_slopes)
}

#' Per-model CAS-cached `BayesFactor::lmBF` evaluator.
#' Returns `list(log_bf, error, formula_str)` so unchanged models hit CAS across UI edits!
.banova_single_model_bf_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(formula_str, df_model, random_factors,
           rscale_fixed, rscale_random, rscale_cont,
           iterations, method, seed) {
    if (is.null(formula_str) || !nzchar(formula_str)) {
      return(list(log_bf = 0.0, error = 0.0, formula_str = ""))
    }
    if (!is.null(seed) && is.finite(seed)) set.seed(as.integer(seed))
    form <- stats::as.formula(formula_str)
    rf <- if (length(random_factors) > 0L) random_factors else NULL
    bf <- BayesFactor::lmBF(
      formula      = form,
      data         = df_model,
      whichRandom  = rf,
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
  }

.banova_is_random_param <- function(param_name, random_safe) {
  if (length(random_safe) == 0L || identical(param_name, "mu")) return(FALSE)
  lhs <- sub("-.*$", "", param_name)
  parts <- strsplit(lhs, ":", fixed = TRUE)[[1L]]
  any(parts %in% random_safe)
}

.banova_decode_param <- function(param_name, cov_safe, safe_display_fn) {
  if (identical(param_name, "mu")) {
    return(list(term_key = "mu", variable = "Intercept", level = ""))
  }
  lhs <- sub("-.*$", "", param_name)
  rhs <- if (grepl("-", param_name, fixed = TRUE)) sub("^[^-]+-", "", param_name) else lhs
  variable <- safe_display_fn(lhs)
  if (!grepl(":", lhs, fixed = TRUE)) {
    if ((lhs %in% cov_safe) || identical(rhs, lhs)) {
      return(list(term_key = lhs, variable = variable, level = ""))
    }
    return(list(term_key = lhs, variable = variable, level = rhs))
  }
  lhs_parts <- strsplit(lhs, ":", fixed = TRUE)[[1L]]
  rhs_parts <- strsplit(rhs, ".&.", fixed = TRUE)[[1L]]
  if (length(rhs_parts) == length(lhs_parts)) {
    lvl_parts <- vapply(seq_along(lhs_parts), function(k) {
      if (lhs_parts[k] %in% cov_safe && identical(rhs_parts[k], lhs_parts[k])) {
        safe_display_fn(lhs_parts[k])
      } else {
        rhs_parts[k]
      }
    }, character(1L))
    level <- paste(lvl_parts, collapse = " & ")
  } else {
    level <- gsub(".&.", " & ", rhs, fixed = TRUE)
  }
  list(term_key = lhs, variable = variable, level = level)
}

.banova_build_design_matrix <- function(pnames, df_model) {
  n_obs <- nrow(df_model)
  n_p <- length(pnames)
  Z <- matrix(0.0, nrow = n_obs, ncol = n_p)
  colnames(Z) <- pnames
  cov_centered <- list()
  for (v in names(df_model)) {
    if (is.numeric(df_model[[v]])) {
      xv <- as.numeric(df_model[[v]])
      cov_centered[[v]] <- xv - mean(xv)
    }
  }
  for (j in seq_len(n_p)) {
    pn <- pnames[j]
    if (identical(pn, "mu")) {
      Z[, j] <- 1.0
      next
    }
    lhs <- sub("-.*$", "", pn)
    rhs <- if (grepl("-", pn, fixed = TRUE)) sub("^[^-]+-", "", pn) else lhs
    lhs_parts <- strsplit(lhs, ":", fixed = TRUE)[[1L]]
    rhs_parts <- strsplit(rhs, ".&.", fixed = TRUE)[[1L]]
    col_v <- rep(1.0, n_obs)
    for (k in seq_along(lhs_parts)) {
      v <- lhs_parts[k]
      if (!(v %in% names(df_model))) {
        col_v <- rep(0.0, n_obs)
        break
      }
      if (!is.null(cov_centered[[v]])) {
        col_v <- col_v * cov_centered[[v]]
      } else {
        lv <- if (k <= length(rhs_parts)) rhs_parts[k] else ""
        col_v <- col_v * as.numeric(as.character(df_model[[v]]) == lv)
      }
    }
    Z[, j] <- col_v
  }
  Z
}

.banova_weighted_quantiles <- function(values, weights, probs) {
  ok <- is.finite(values) & is.finite(weights) & (weights > 0)
  v <- values[ok]
  w <- weights[ok]
  if (length(v) == 0L) return(rep(NA_real_, length(probs)))
  if (length(v) == 1L) return(rep(v[1L], length(probs)))
  w <- w / sum(w)
  o <- order(v)
  vs <- v[o]
  ws <- w[o]
  cw <- cumsum(ws)
  mids <- cw - 0.5 * ws
  as.numeric(stats::approx(x = mids, y = vs, xout = probs, rule = 2, ties = "ordered")$y)
}

#' Cached posterior sampling for a single model (for BMA / SMI Posterior Summary, Gelman R², Q-Q).
.banova_posterior_sample_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(formula_str, df_model, dep_name, random_factors,
           rscale_fixed, rscale_random, rscale_cont,
           iterations, seed) {
    if (!is.null(seed) && is.finite(seed)) set.seed(as.integer(seed))
    n_iter <- max(as.integer(iterations), 10L)
    y <- as.numeric(df_model[[dep_name]])
    n_obs <- length(y)

    # Intercept-only Null model (Jeffreys prior: mu | y ~ t_{n-1}(ybar, s/sqrt(n)), R² = 0)
    if (is.null(formula_str) || !nzchar(formula_str)) {
      ybar <- mean(y)
      s2 <- stats::var(y)
      se_mu <- if (is.finite(s2) && s2 > 0 && n_obs > 1L) sqrt(s2 / n_obs) else 0.0
      mu_draws <- if (se_mu > 0 && n_obs > 1L) {
        ybar + se_mu * stats::rt(n_iter, df = n_obs - 1L)
      } else {
        rep(ybar, n_iter)
      }
      fixed_mat <- matrix(mu_draws, ncol = 1L, dimnames = list(NULL, "mu"))
      preds <- matrix(rep(mu_draws, each = n_obs), nrow = n_obs, ncol = n_iter)
      resid_mat <- y - preds
      return(list(
        fixed_mat   = fixed_mat,
        rsq_samples = rep(0.0, n_iter),
        resid_mat   = resid_mat
      ))
    }

    form <- stats::as.formula(formula_str)
    rf <- if (length(random_factors) > 0L) random_factors else NULL
    samp <- BayesFactor::lmBF(
      formula      = form,
      data         = df_model,
      whichRandom  = rf,
      progress     = FALSE,
      posterior    = TRUE,
      rscaleFixed  = rscale_fixed,
      rscaleRandom = rscale_random,
      rscaleCont   = rscale_cont,
      iterations   = n_iter
    )
    mat <- as.matrix(samp)
    cnames <- colnames(mat)
    keep_param <- !grepl("^g$|^g_|^sig2$", cnames)
    pmat <- mat[, keep_param, drop = FALSE]

    # Canonicalize bare covariate names (`COV1` -> `COV1-COV1`) so cov-only & mixed models align in BMA
    pnames <- colnames(pmat)
    bare_idx <- which(pnames != "mu" & !grepl("-", pnames, fixed = TRUE))
    if (length(bare_idx) > 0L) {
      pnames[bare_idx] <- paste0(pnames[bare_idx], "-", pnames[bare_idx])
      colnames(pmat) <- pnames
    }

    # Exact predictions (including random effects and centered covariates), residuals, and Gelman R²
    Z <- .banova_build_design_matrix(pnames, df_model)
    preds <- tcrossprod(Z, pmat)
    resid_mat <- y - preds
    v_pred <- matrixStats::colVars(preds)
    v_res  <- matrixStats::colVars(resid_mat)
    denom  <- v_pred + v_res
    rsq <- ifelse(is.finite(denom) & denom > 0, v_pred / denom, 0.0)

    # Strip random-effect columns (`subject-*`, `RMF*:subject-*`, user random factors) from fixed summary
    is_rand <- vapply(pnames, .banova_is_random_param, logical(1L), random_safe = random_factors)
    fixed_mat <- pmat[, !is_rand, drop = FALSE]

    list(
      fixed_mat   = fixed_mat,
      rsq_samples = as.numeric(rsq),
      resid_mat   = resid_mat
    )
  }

.banova_order_param_names <- function(param_names, term_order, df_safe, cov_safe) {
  if (length(param_names) <= 1L) return(param_names)
  # Build canonical lookup of desired level index within each term
  get_term <- function(pn) if (identical(pn, "mu")) "mu" else sub("-.*$", "", pn)
  get_rhs  <- function(pn) if (identical(pn, "mu")) "" else if (grepl("-", pn, fixed = TRUE)) sub("^[^-]+-", "", pn) else pn

  terms_vec <- vapply(param_names, get_term, character(1L))
  order_terms <- unique(c("mu", term_order, terms_vec))

  ordered <- character(0)
  for (tr in order_terms) {
    idx <- which(terms_vec == tr)
    if (length(idx) == 0L) next
    sub_p <- param_names[idx]
    if (length(sub_p) == 1L || identical(tr, "mu") || tr %in% cov_safe) {
      ordered <- c(ordered, sub_p)
      next
    }
    parts <- strsplit(tr, ":", fixed = TRUE)[[1L]]
    lvl_lists <- lapply(parts, function(v) {
      if (v %in% names(df_safe) && is.factor(df_safe[[v]])) {
        levels(df_safe[[v]])
      } else if (v %in% names(df_safe) && !is.numeric(df_safe[[v]])) {
        jaspNg::jasp_factor_levels(df_safe[[v]], observed_only = TRUE)
      } else {
        v
      }
    })
    grid <- do.call(expand.grid, c(rev(lvl_lists), list(stringsAsFactors = FALSE)))
    grid <- grid[, rev(seq_len(ncol(grid))), drop = FALSE]
    expected_rhs <- apply(grid, 1L, paste, collapse = ".&.")
    got_rhs <- vapply(sub_p, get_rhs, character(1L))
    pos <- match(got_rhs, expected_rhs, nomatch = length(expected_rhs) + seq_along(got_rhs))
    ordered <- c(ordered, sub_p[order(pos)])
  }
  unique(c(ordered, param_names))
}

.banova_combine_posterior <- function(sample_list, log_weights, ci_level, term_order,
                                      df_safe, cov_safe, safe_display_fn) {
  n_s <- length(sample_list)
  if (n_s == 0L) return(NULL)
  alpha <- (1 - ci_level) / 2
  probs <- c(alpha, 1 - alpha)

  # Global unconditional model weights across sampled models
  lse_all <- matrixStats::logSumExp(log_weights)
  w_all <- exp(log_weights - lse_all)
  w_all[!is.finite(w_all)] <- 0.0
  if (sum(w_all) <= 0) w_all <- rep(1 / n_s, n_s) else w_all <- w_all / sum(w_all)

  all_pnames <- unique(unlist(lapply(sample_list, function(s) colnames(s$fixed_mat)), use.names = FALSE))
  all_pnames <- .banova_order_param_names(all_pnames, term_order, df_safe, cov_safe)

  # Conditional-on-inclusion BMA per non-random parameter
  items <- vector("list", length(all_pnames))
  for (i in seq_along(all_pnames)) {
    pn <- all_pnames[i]
    present <- which(vapply(sample_list, function(s) pn %in% colnames(s$fixed_mat), logical(1L)))
    lse_p <- matrixStats::logSumExp(log_weights[present])
    w_p <- exp(log_weights[present] - lse_p)
    w_p[!is.finite(w_p)] <- 0.0
    if (sum(w_p) <= 0) w_p <- rep(1 / length(present), length(present)) else w_p <- w_p / sum(w_p)

    # Exact mixture mean & SD (law of total variance) + deterministic weighted quantiles
    means_k <- numeric(length(present))
    vars_k  <- numeric(length(present))
    val_chunks <- vector("list", length(present))
    wt_chunks  <- vector("list", length(present))
    for (j in seq_along(present)) {
      idx_m <- present[j]
      v_j <- as.numeric(sample_list[[idx_m]]$fixed_mat[, pn])
      means_k[j] <- mean(v_j)
      vars_k[j]  <- if (length(v_j) > 1L) stats::var(v_j) else 0.0
      val_chunks[[j]] <- v_j
      wt_chunks[[j]]  <- rep(w_p[j] / length(v_j), length(v_j))
    }
    mix_mean <- sum(w_p * means_k)
    mix_var  <- sum(w_p * (vars_k + (means_k - mix_mean)^2))
    mix_sd   <- sqrt(max(mix_var, 0.0))
    vals_all <- unlist(val_chunks, use.names = FALSE)
    wts_all  <- unlist(wt_chunks, use.names = FALSE)
    qs <- .banova_weighted_quantiles(vals_all, wts_all, probs)
    dec <- .banova_decode_param(pn, cov_safe, safe_display_fn)
    items[[i]] <- list(
      param_key = pn,
      term_key  = dec$term_key,
      variable  = dec$variable,
      level     = dec$level,
      mean      = mix_mean,
      sd        = mix_sd,
      ci_lo     = qs[1L],
      ci_hi     = qs[2L],
      values    = vals_all,
      weights   = wts_all
    )
  }

  # Unconditional BMA Gelman R²
  r2_means_k <- numeric(n_s)
  r2_vars_k  <- numeric(n_s)
  r2_vals_c  <- vector("list", n_s)
  r2_wts_c   <- vector("list", n_s)
  for (j in seq_len(n_s)) {
    rv <- as.numeric(sample_list[[j]]$rsq_samples)
    r2_means_k[j] <- mean(rv)
    r2_vars_k[j]  <- if (length(rv) > 1L) stats::var(rv) else 0.0
    r2_vals_c[[j]] <- rv
    r2_wts_c[[j]]  <- rep(w_all[j] / length(rv), length(rv))
  }
  r2_mean <- sum(w_all * r2_means_k)
  r2_sd   <- sqrt(max(sum(w_all * (r2_vars_k + (r2_means_k - r2_mean)^2)), 0.0))
  r2_vals <- unlist(r2_vals_c, use.names = FALSE)
  r2_wts  <- unlist(r2_wts_c, use.names = FALSE)
  r2_qs   <- .banova_weighted_quantiles(r2_vals, r2_wts, probs)

  # Unconditional BMA per-observation residuals (mean + CrI for Bayesian Q-Q plot)
  n_obs <- nrow(sample_list[[1L]]$resid_mat)
  resid_mean <- numeric(n_obs)
  resid_lo   <- numeric(n_obs)
  resid_hi   <- numeric(n_obs)
  active_m <- which(w_all > 1e-12)
  if (length(active_m) == 1L) {
    rmat <- sample_list[[active_m[1L]]]$resid_mat
    resid_mean <- rowMeans(rmat)
    rqs <- matrixStats::rowQuantiles(rmat, probs = probs)
    resid_lo <- as.numeric(rqs[, 1L])
    resid_hi <- as.numeric(rqs[, 2L])
  } else {
    w_act <- w_all[active_m]
    w_act <- w_act / sum(w_act)
    n_it_vec <- vapply(active_m, function(j) ncol(sample_list[[j]]$resid_mat), integer(1L))
    w_cols <- unlist(lapply(seq_along(active_m), function(k) rep(w_act[k] / n_it_vec[k], n_it_vec[k])), use.names = FALSE)
    rmat_all <- do.call(cbind, lapply(active_m, function(j) sample_list[[j]]$resid_mat))
    resid_mean <- as.numeric(rmat_all %*% w_cols)
    for (i in seq_len(n_obs)) {
      q_i <- .banova_weighted_quantiles(rmat_all[i, ], w_cols, probs)
      resid_lo[i] <- q_i[1L]
      resid_hi[i] <- q_i[2L]
    }
  }
  r_mu <- mean(resid_mean)
  r_sd <- stats::sd(resid_mean)
  if (is.finite(r_sd) && r_sd > 0) {
    resid_std_mean <- (resid_mean - r_mu) / r_sd
    resid_std_lo   <- (resid_lo - r_mu) / r_sd
    resid_std_hi   <- (resid_hi - r_mu) / r_sd
  } else {
    resid_std_mean <- resid_mean
    resid_std_lo   <- resid_lo
    resid_std_hi   <- resid_hi
  }

  list(
    items          = items,
    rsq            = list(mean = r2_mean, sd = r2_sd, ci_lo = r2_qs[1L], ci_hi = r2_qs[2L],
                          values = r2_vals, weights = r2_wts),
    resid_mean     = resid_std_mean,
    resid_lo       = resid_std_lo,
    resid_hi       = resid_std_hi
  )
}

.banova_build_rsq_plot <- function(rsq_info, ci_level = 0.95, width = 460L, height = 300L) {
  vals <- as.numeric(rsq_info$values)
  wts  <- as.numeric(rsq_info$weights)
  ok <- is.finite(vals) & is.finite(wts) & (wts > 0)
  vals <- vals[ok]; wts <- wts[ok]
  if (length(vals) < 5L || stats::sd(vals) <= 1e-12) return(NULL)
  wts <- wts / sum(wts)

  # Zoomed data-driven domain inside [0, 1]
  q_ext <- .banova_weighted_quantiles(vals, wts, c(0.002, 0.998))
  pad <- max(0.03, 0.75 * rsq_info$sd)
  x_lo <- max(0.0, min(q_ext[1L], rsq_info$ci_lo) - pad)
  x_hi <- min(1.0, max(q_ext[2L], rsq_info$ci_hi) + pad)
  if (x_hi - x_lo < 0.06) {
    mid <- 0.5 * (x_lo + x_hi)
    x_lo <- max(0.0, mid - 0.03)
    x_hi <- min(1.0, mid + 0.03)
  }

  # Logit-transformed bounded KDE on (0, 1) -> f(0) = f(1) = 0 (eliminates boundary spike!)
  pos_mask <- vals > 1e-6 & vals < (1 - 1e-6)
  if (sum(pos_mask) < 5L) return(NULL)
  v_in <- vals[pos_mask]
  w_in <- wts[pos_mask]
  mass_in <- sum(w_in)
  w_in <- w_in / mass_in
  z_in <- stats::qlogis(v_in)
  bw_z <- max(suppressWarnings(stats::bw.nrd0(z_in)), 0.05)
  dn_z <- suppressWarnings(stats::density(z_in, weights = w_in, bw = bw_z, n = 512L))

  xg <- seq(x_lo, x_hi, length.out = 200L)
  fx <- numeric(length(xg))
  inner <- xg > 1e-6 & xg < (1 - 1e-6)
  if (any(inner)) {
    zg <- stats::qlogis(xg[inner])
    fz <- stats::approx(dn_z$x, dn_z$y, xout = zg, yleft = 0.0, yright = 0.0)$y
    fx[inner] <- mass_in * fz / (xg[inner] * (1.0 - xg[inner]))
  }
  fx[!is.finite(fx) | fx < 0] <- 0.0
  # Guarantee exact zero at true boundaries [0, 1]
  if (x_lo <= 1e-6) fx[1L] <- 0.0
  if (x_hi >= 1.0 - 1e-6) fx[length(fx)] <- 0.0

  max_d <- max(fx, na.rm = TRUE)
  if (!is.finite(max_d) || max_d <= 0) return(NULL)
  y_bar <- max_d * 1.07
  y_top <- max_d * 1.18
  ci_pct <- as.integer(round(ci_level * 100))

  ddf <- data.frame(x = xg, density = fx)
  cri_df <- data.frame(
    mean  = rsq_info$mean,
    ci_lo = rsq_info$ci_lo,
    ci_hi = rsq_info$ci_hi,
    y     = y_bar
  )
  x_sc <- jaspGraphsNg::vl_scale(domain = c(x_lo, x_hi), nice = FALSE)
  y_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top), nice = FALSE)

  area_layer <- jaspGraphsNg::vl_chart(ddf) |>
    jaspGraphsNg::vl_mark_area(
      fillOpacity = 0.22,
      color = "#1f77b4",
      line = list(color = "#1f77b4", strokeWidth = 2.0),
      clip = TRUE
    ) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = "R\u00B2", scale = x_sc),
      y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_sc),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "R\u00B2"),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".3f", title = "Density")
      )
    )
  cri_rule <- jaspGraphsNg::vl_chart(cri_df) |>
    jaspGraphsNg::vl_mark_rule(color = "#0f172a", strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("ci_lo", title = "R\u00B2", scale = x_sc),
      x2 = jaspGraphsNg::vl_field("ci_hi"),
      y  = jaspGraphsNg::vl_q("y", title = "Density", scale = y_sc)
    )
  cri_lo_tick <- jaspGraphsNg::vl_chart(cri_df) |>
    jaspGraphsNg::vl_mark_tick(orient = "vertical", thickness = 2.0, size = 8, color = "#0f172a") |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("ci_lo", title = "R\u00B2", scale = x_sc),
      y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_sc)
    )
  cri_hi_tick <- jaspGraphsNg::vl_chart(cri_df) |>
    jaspGraphsNg::vl_mark_tick(orient = "vertical", thickness = 2.0, size = 8, color = "#0f172a") |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("ci_hi", title = "R\u00B2", scale = x_sc),
      y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_sc)
    )
  mean_pt <- jaspGraphsNg::vl_chart(cri_df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 70, color = "#0f172a") |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("mean", title = "R\u00B2", scale = x_sc),
      y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_sc),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("mean:Q", format = ".3f", title = "Mean R\u00B2"),
        jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = sprintf("Lower %d%% CrI", ci_pct)),
        jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = sprintf("Upper %d%% CrI", ci_pct))
      )
    )

  jaspGraphsNg::vl_layer(list(area_layer, cri_rule, cri_lo_tick, cri_hi_tick, mean_pt)) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

.banova_emit_posterior_plots <- function(report, items, group_mode = "grouped", ci_level = 0.95,
                                         id_prefix = "plots/posterior",
                                         title_prefix = "Model Averaged Posterior") {
  if (length(items) == 0L) return(invisible(NULL))
  ci_pct <- as.integer(round(ci_level * 100))
  term_keys <- unique(vapply(items, `[[`, character(1L), "term_key"))

  emit_single <- function(it, plot_id, plot_title) {
    vals <- it$values; wts <- it$weights
    if (length(vals) < 5L || stats::sd(vals) <= 1e-12) return(invisible(NULL))
    q_ext <- .banova_weighted_quantiles(vals, wts, c(0.002, 0.998))
    pad <- max(0.35 * it$sd, 1e-4)
    gx_lo <- min(q_ext[1L], it$ci_lo) - pad
    gx_hi <- max(q_ext[2L], it$ci_hi) + pad
    dn <- suppressWarnings(stats::density(vals, weights = wts / sum(wts), from = gx_lo, to = gx_hi, n = 160L))
    ddf <- data.frame(x = as.numeric(dn$x), density = pmax(as.numeric(dn$y), 0.0))
    max_d <- max(ddf$density, na.rm = TRUE)
    if (!is.finite(max_d) || max_d <= 0) return(invisible(NULL))
    y_bar <- max_d * 1.07
    y_top <- max_d * 1.18
    x_lbl <- if (nzchar(it$level)) sprintf("%s (%s)", it$variable, it$level) else it$variable
    x_sc <- jaspGraphsNg::vl_scale(domain = c(gx_lo, gx_hi), nice = FALSE)
    y_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top), nice = FALSE)

    layers <- list()
    if (!identical(it$term_key, "mu") && gx_lo < 0 && gx_hi > 0) {
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = 0.0)) |>
        jaspGraphsNg::vl_mark_rule(color = "#64748b", strokeDash = c(4, 3), strokeWidth = 1.0) |>
        jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc))
    }
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ddf) |>
      jaspGraphsNg::vl_mark_area(
        fillOpacity = 0.22, color = "#1f77b4",
        line = list(color = "#1f77b4", strokeWidth = 2.0), clip = TRUE
      ) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_sc),
        y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
          jaspGraphsNg::vl_tooltip("density:Q", format = ".3f", title = "Density")
        )
      )
    cri_df <- data.frame(mean = it$mean, ci_lo = it$ci_lo, ci_hi = it$ci_hi, y = y_bar)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cri_df) |>
      jaspGraphsNg::vl_mark_rule(color = "#0f172a", strokeWidth = 2.0, clip = TRUE) |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("ci_lo", title = x_lbl, scale = x_sc),
        x2 = jaspGraphsNg::vl_field("ci_hi"),
        y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_sc)
      )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cri_df) |>
      jaspGraphsNg::vl_mark_point(filled = TRUE, size = 70, color = "#0f172a") |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("mean", title = x_lbl, scale = x_sc),
        y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_sc),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("mean:Q", format = ".3f", title = "Mean"),
          jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = sprintf("Lower %d%% CrI", ci_pct)),
          jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = sprintf("Upper %d%% CrI", ci_pct))
        )
      )
    spec <- jaspGraphsNg::vl_layer(layers) |>
      jaspGraphsNg::vl_properties(width = 440L, height = 300L)
    report$plot(plot_id, plot_title, spec, width = 460L, height = 320L)
  }

  for (tk in term_keys) {
    grp_items <- Filter(function(it) identical(it$term_key, tk), items)
    if (length(grp_items) == 0L) next
    var_disp <- grp_items[[1L]]$variable
    tk_slug <- gsub("[^A-Za-z0-9_]+", "_", jaspNg::jasp_slug_id(tk))

    if (identical(group_mode, "grouped") && length(grp_items) > 1L) {
      # Shared x-domain across all levels in this term
      lo_all <- min(vapply(grp_items, function(it) {
        q <- .banova_weighted_quantiles(it$values, it$weights, 0.002)
        min(q, it$ci_lo) - max(0.35 * it$sd, 1e-4)
      }, numeric(1L)))
      hi_all <- max(vapply(grp_items, function(it) {
        q <- .banova_weighted_quantiles(it$values, it$weights, 0.998)
        max(q, it$ci_hi) + max(0.35 * it$sd, 1e-4)
      }, numeric(1L)))

      lvl_ord <- vapply(grp_items, `[[`, character(1L), "level")
      line_chunks <- list()
      max_d <- 0.0
      for (it in grp_items) {
        if (length(it$values) < 5L || stats::sd(it$values) <= 1e-12) next
        dn <- suppressWarnings(stats::density(
          it$values, weights = it$weights / sum(it$weights),
          from = lo_all, to = hi_all, n = 160L
        ))
        dy <- pmax(as.numeric(dn$y), 0.0)
        max_d <- max(max_d, max(dy, na.rm = TRUE))
        line_chunks[[length(line_chunks) + 1L]] <- data.frame(
          x = as.numeric(dn$x), density = dy, level = rep(it$level, length(dn$x)),
          stringsAsFactors = FALSE
        )
      }
      if (length(line_chunks) == 0L || max_d <= 0) next
      lines_df <- do.call(rbind, line_chunks)
      n_lv <- length(grp_items)
      y_bars <- max_d * seq(1.06, 1.06 + 0.055 * (n_lv - 1L), length.out = n_lv)
      y_top  <- max(y_bars) + max_d * 0.08
      cri_df <- data.frame(
        level = lvl_ord,
        mean  = vapply(grp_items, `[[`, numeric(1L), "mean"),
        ci_lo = vapply(grp_items, `[[`, numeric(1L), "ci_lo"),
        ci_hi = vapply(grp_items, `[[`, numeric(1L), "ci_hi"),
        y     = y_bars,
        stringsAsFactors = FALSE
      )

      x_sc <- jaspGraphsNg::vl_scale(domain = c(lo_all, hi_all), nice = FALSE)
      y_sc <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top), nice = FALSE)
      col_enc <- jaspGraphsNg::vl_n("level", title = "Level", sort = lvl_ord,
                                    legend = jaspGraphsNg::vl_legend(title = "Level"))

      layers <- list()
      if (lo_all < 0 && hi_all > 0) {
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(data.frame(x = 0.0)) |>
          jaspGraphsNg::vl_mark_rule(color = "#64748b", strokeDash = c(4, 3), strokeWidth = 1.0) |>
          jaspGraphsNg::vl_encode(x = jaspGraphsNg::vl_q("x", title = var_disp, scale = x_sc))
      }
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(lines_df) |>
        jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = var_disp, scale = x_sc),
          y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_sc),
          color = col_enc,
          tooltip = list(
            jaspGraphsNg::vl_tooltip("level:N", title = "Level"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = var_disp),
            jaspGraphsNg::vl_tooltip("density:Q", format = ".3f", title = "Density")
          )
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cri_df) |>
        jaspGraphsNg::vl_mark_rule(strokeWidth = 1.8, clip = TRUE) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("ci_lo", title = var_disp, scale = x_sc),
          x2 = jaspGraphsNg::vl_field("ci_hi"),
          y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_sc),
          color = col_enc
        )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(cri_df) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 55) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("mean", title = var_disp, scale = x_sc),
          y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_sc),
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
        jaspGraphsNg::vl_properties(width = 440L, height = 300L)
      report$plot(
        paste0(id_prefix, "/", tk_slug),
        sprintf("%s \u2014 %s", title_prefix, var_disp),
        spec, width = 540L, height = 320L
      )
    } else {
      for (k in seq_along(grp_items)) {
        it <- grp_items[[k]]
        pid <- if (nzchar(it$level)) {
          paste0(id_prefix, "/", tk_slug, "_", k)
        } else {
          paste0(id_prefix, "/", tk_slug)
        }
        ptl <- if (nzchar(it$level)) {
          sprintf("%s \u2014 %s (%s)", title_prefix, it$variable, it$level)
        } else {
          sprintf("%s \u2014 %s", title_prefix, it$variable)
        }
        emit_single(it, pid, ptl)
      }
    }
  }
}

#' Cached Bayesian Post Hoc comparisons with Westfall (1997) multiplicity control.
.banova_posthoc_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, grp_vec, paired, null_control, bf_type, seed) {
    g <- if (is.factor(grp_vec)) droplevels(grp_vec) else factor(as.character(grp_vec), levels = jaspNg::jasp_factor_levels(grp_vec, observed_only = TRUE))
    lvls <- levels(g)
    k <- length(lvls)
    if (k < 2L) return(list())

    # Westfall (1997) prior odds adjustment: P(all equal) = 0.5 => P(pair equal) = 0.5^(2/k)
    prior_odds_10 <- if (isTRUE(null_control)) {
      p_h0_pair <- 0.5^(2 / k)
      (1 - p_h0_pair) / p_h0_pair
    } else {
      1.0
    }
    is_bf01 <- identical(bf_type, "BF01")
    prior_odds <- if (is_bf01) 1.0 / prior_odds_10 else prior_odds_10

    rows <- list()
    for (i in seq_len(k - 1L)) {
      for (j in (i + 1L):k) {
        if (!is.null(seed) && is.finite(seed)) set.seed(as.integer(seed))
        yi <- y[g == lvls[i]]
        yj <- y[g == lvls[j]]
        bf_obj <- if (isTRUE(paired) && length(yi) == length(yj)) {
          BayesFactor::ttestBF(x = yi, y = yj, paired = TRUE, rscale = 1 / sqrt(2))
        } else {
          BayesFactor::ttestBF(x = yi, y = yj, paired = FALSE, rscale = 1 / sqrt(2))
        }
        log_bf <- as.numeric(bf_obj@bayesFactor[1L, "bf"])
        err    <- as.numeric(bf_obj@bayesFactor[1L, "error"]) * 100
        post_odds <- if (is_bf01) prior_odds * exp(-log_bf) else prior_odds * exp(log_bf)
        rows[[length(rows) + 1L]] <- list(
          group_a    = lvls[i],
          group_b    = lvls[j],
          prior_odds = prior_odds,
          post_odds  = post_odds,
          bf         = .banova_recode_bf(log_bf, bf_type),
          error_pct  = err
        )
      }
    }
    rows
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
    dep_safe = dep_safe,
    effect_terms = effect_terms,
    nuisance_terms = nuisance_terms,
    analysis_type = analysis_type,
    rm_safe = rm_safe,
    enforce_marg_fixed = isTRUE(opts$enforce_principle_of_marginality_fixed_effects),
    enforce_marg_slopes = isTRUE(opts$enforce_principle_of_marginality_random_slopes),
    legacy = isTRUE(opts$legacy_results)
  )
  models <- enum$models
  all_nuis <- enum$nuisance
  nuis_slopes <- enum$nuisance_slopes
  n_models <- length(models)
  n_effects <- length(effect_terms)

  eff_canon  <- vapply(effect_terms, .term_key_canon, character(1L))
  nuis_canon <- vapply(all_nuis, .term_key_canon, character(1L))

  # Build model titles & effects indicator matrix
  effects_mat <- matrix(FALSE, nrow = n_models, ncol = n_effects,
                        dimnames = list(NULL, effect_terms))
  model_titles <- character(n_models)

  decode_nuis_lbl <- function(tr) {
    if (identical(tr, "subject")) return("subject")
    safe_display_fn(tr)
  }

  for (m in seq_len(n_models)) {
    f_m <- models[[m]]
    if (m == 1L) {
      if (length(all_nuis) == 0L) {
        model_titles[m] <- "Null model"
      } else if (identical(analysis_type, "RM-ANOVA") && !isTRUE(opts$legacy_results)) {
        base_nuis <- setdiff(all_nuis, nuis_slopes)
        base_lbls <- vapply(base_nuis, decode_nuis_lbl, character(1L))
        model_titles[m] <- if (length(base_lbls) == 1L) {
          sprintf("Null model (incl. %s and random slopes)", base_lbls)
        } else {
          sprintf("Null model (incl. %s, and random slopes)", paste(base_lbls, collapse = ", "))
        }
      } else {
        n_lbls <- vapply(all_nuis, decode_nuis_lbl, character(1L))
        model_titles[m] <- sprintf("Null model (incl. %s)", paste(n_lbls, collapse = ", "))
      }
      next
    }
    m_terms <- attr(stats::terms(f_m), "term.labels")
    m_canon <- vapply(m_terms, .term_key_canon, character(1L))
    hit <- match(m_canon, eff_canon, nomatch = 0L)
    effects_mat[m, hit[hit > 0L]] <- TRUE

    # Keep non-nuisance terms in user effect order (matching Classic JASP)
    if (isTRUE(opts$hide_nuisance_parameters)) {
      shown <- effect_terms[effects_mat[m, ]]
    } else {
      shown <- c(effect_terms[effects_mat[m, ]], setdiff(all_nuis, nuis_slopes))
    }
    model_titles[m] <- paste(vapply(shown, safe_display_fn, character(1L)), collapse = " + ")
  }
  rownames(effects_mat) <- model_titles

  # Prior probabilities
  prior_probs <- .banova_compute_prior_probs(models, all_nuis, opts)

  # Integration & rscale settings
  bf_iters <- if (identical(opts$sampling_method_numeric_accuracy, "auto")) {
    10000L
  } else {
    as.integer(opts$samples_numeric_accuracy)
  }
  bf_method <- if (identical(opts$integration_method, "automatic")) "auto" else "laplace"
  seed_val <- if (isTRUE(opts$set_seed)) as.integer(opts$seed) else NULL

  rscale_fixed  <- as.numeric(opts$cauchy_prior_scale_fixed_effects)
  rscale_random <- as.numeric(opts$cauchy_prior_scale_random_effects)
  rscale_cont   <- if (identical(analysis_type, "ANOVA")) "medium" else as.numeric(opts$cauchy_prior_scale_covariates)

  # Evaluate each candidate model via its own CAS-cached step!
  raw_log_bf <- numeric(n_models)
  raw_err    <- numeric(n_models)
  f_strs     <- character(n_models)

  for (m in seq_len(n_models)) {
    f_m <- models[[m]]
    f_str <- if (is.null(f_m)) "" else paste(deparse(f_m, width.cutoff = 500L), collapse = " ")
    f_strs[m] <- f_str
    if (!nzchar(f_str)) {
      raw_log_bf[m] <- 0.0
      raw_err[m]    <- 0.0
    } else {
      used_vars <- unique(c(all.vars(f_m)))
      sub_df <- df_safe[, used_vars, drop = FALSE]
      rf_m <- intersect(random_safe, used_vars)
      res_m <- .banova_single_model_bf_step(
        formula_str    = f_str,
        df_model       = sub_df,
        random_factors = rf_m,
        rscale_fixed   = rscale_fixed,
        rscale_random  = rscale_random,
        rscale_cont    = rscale_cont,
        iterations     = bf_iters,
        method         = bf_method,
        seed           = seed_val
      )
      raw_log_bf[m] <- res_m$log_bf
      raw_err[m]    <- res_m$error
    }
  }

  # Compare against null model (m = 1) when nuisance terms exist (matches Classic L489-493)
  any_nuis <- identical(analysis_type, "RM-ANOVA") || length(all_nuis) > 0L
  log_bf_vs_null <- raw_log_bf
  err_vs_null    <- raw_err
  if (any_nuis) {
    log_bf_vs_null <- raw_log_bf - raw_log_bf[1L]
    err_vs_null    <- sqrt(raw_err^2 + raw_err[1L]^2)
    err_vs_null[1L] <- 0.0
  }

  # Posterior model probabilities & BFM (exact Classic `.BANOVAfinalizeInternalTable`)
  log_prior <- log(prior_probs)
  log_sum   <- matrixStats::logSumExp(log_bf_vs_null + log_prior)
  log_post  <- log_bf_vs_null + log_prior - log_sum
  post_probs <- exp(log_post)

  log_bfm <- log_post - .banova_log1mexp(log_post) + .banova_log1mexp(log_prior) - log_prior
  bfm_out <- if (identical(opts$bayes_factor_type, "LogBF10")) log_bfm else exp(log_bfm)

  # Ordering & reference row (bestModelTop vs nullModelTop)
  ord <- order(log_bf_vs_null, decreasing = TRUE)
  idx_null_in_ord <- which(ord == 1L)
  if (identical(opts$bayes_factor_order, "nullModelTop")) {
    ord <- c(1L, ord[-idx_null_in_ord])
    bf_disp <- .banova_recode_bf(log_bf_vs_null[ord], opts$bayes_factor_type)
    err_disp <- err_vs_null[ord] * 100
    err_disp[1L] <- NA_real_
  } else {
    top_idx <- ord[1L]
    rel_log_bf <- log_bf_vs_null[ord] - log_bf_vs_null[top_idx]
    bf_disp <- .banova_recode_bf(rel_log_bf, opts$bayes_factor_type)
    e_ord <- err_vs_null[ord]
    e_ord[which(ord == 1L)] <- 0.0
    err_disp <- sqrt(e_ord^2 + e_ord[1L]^2) * 100
    err_disp[1L] <- NA_real_
  }

  n_show <- if (identical(opts$models_shown, "unlimited")) {
    n_models
  } else {
    min(n_models, as.integer(opts$num_models_shown))
  }

  bf_col_label <- switch(
    opts$bayes_factor_type,
    BF01    = "BF01",
    LogBF10 = "Log(BF10)",
    "BF10"
  )
  bfm_col_label <- if (identical(opts$bayes_factor_type, "LogBF10")) "Log(BFM)" else "BFM"

  mc_rows <- lapply(seq_len(n_show), function(i) {
    m <- ord[i]
    list(
      model     = model_titles[m],
      p_m       = prior_probs[m],
      p_m_data  = post_probs[m],
      bfm       = bfm_out[m],
      bf        = bf_disp[i],
      error_pct = err_disp[i]
    )
  })

  mc_fn <- character(0)
  if (any_nuis) {
    if (identical(analysis_type, "RM-ANOVA") && !isTRUE(opts$legacy_results)) {
      base_lbls <- vapply(setdiff(all_nuis, nuis_slopes), decode_nuis_lbl, character(1L))
      mc_fn <- c(mc_fn, sprintf("All models include %s, and random slopes for all repeated measures factors.",
                                paste(base_lbls, collapse = ", ")))
    } else {
      n_lbls <- vapply(all_nuis, decode_nuis_lbl, character(1L))
      mc_fn <- c(mc_fn, sprintf("All models include %s.", paste(n_lbls, collapse = ", ")))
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
    rows = mc_rows,
    footnotes = .make_fn_a(mc_fn)
  )

  # 2. Analysis of Effects (`allModels` vs `matchedModels`)
  if (isTRUE(opts$effects)) {
    inter_mat <- .banova_compute_interactions_matrix(effect_terms)
    eff_rows <- vector("list", n_effects)
    for (i in seq_len(n_effects)) {
      eff <- effect_terms[i]
      if (identical(opts$effects_type, "matchedModels")) {
        idx1 <- inter_mat[eff, ]
        idx2 <- inter_mat[, eff]
        idx3 <- !matrixStats::rowAnys(effects_mat[, idx1, drop = FALSE])
        idx4 <- idx3 & effects_mat[, i]
        idx5 <- matrixStats::rowAlls(effects_mat[, idx2, drop = FALSE]) & idx3 & !effects_mat[, i]
        p_incl      <- sum(idx4 * prior_probs)
        p_incl_data <- sum(idx4 * post_probs)
        p_excl      <- sum(idx5 * prior_probs)
        p_excl_data <- sum(idx5 * post_probs)
      } else {
        incl <- effects_mat[, i]
        p_incl      <- sum(prior_probs[incl])
        p_incl_data <- sum(post_probs[incl])
        p_excl      <- sum(prior_probs[!incl])
        p_excl_data <- sum(post_probs[!incl])
      }
      bf_incl_raw <- if (p_incl > 0 && p_excl > 0 && p_excl_data > 0) {
        (p_incl_data / p_excl_data) / (p_incl / p_excl)
      } else NA_real_
      bf_incl_disp <- if (is.finite(bf_incl_raw) && bf_incl_raw > 0) {
        .banova_recode_bf(log(bf_incl_raw), opts$bayes_factor_type)
      } else bf_incl_raw

      eff_rows[[i]] <- list(
        effect      = safe_display_fn(eff),
        p_incl      = p_incl,
        p_excl      = p_excl,
        p_incl_data = p_incl_data,
        p_excl_data = p_excl_data,
        bf_incl     = bf_incl_disp
      )
    }
    bf_incl_lbl <- switch(opts$bayes_factor_type, BF01 = "BFexcl", LogBF10 = "Log(BFincl)", "BFincl")
    eff_title <- if (identical(analysis_type, "RM-ANOVA")) "Analysis of Effects" else sprintf("Analysis of Effects - %s", dep_disp)
    eff_fn <- if (identical(opts$effects_type, "matchedModels")) {
      "Compares models that contain the effect to equivalent models stripped of the effect. Higher-order interactions are excluded. Analysis suggested by Sebastiaan Math\u00F4t."
    } else NULL
    report$table(
      "effects", eff_title,
      columns = list(
        jaspNg::jasp_col("effect", "Effects", "string"),
        jaspNg::jasp_col("p_incl", "P(incl)", "number"),
        jaspNg::jasp_col("p_excl", "P(excl)", "number"),
        jaspNg::jasp_col("p_incl_data", "P(incl|data)", "number"),
        jaspNg::jasp_col("p_excl_data", "P(excl|data)", "number"),
        jaspNg::jasp_col("bf_incl", bf_incl_lbl, "number")
      ),
      rows = eff_rows,
      footnotes = .make_fn_a(eff_fn)
    )
  }

  # 3. Descriptives with Credible Interval
  if (isTRUE(opts$descriptives) && length(fac_safe) > 0L) {
    ci_lvl <- .norm_ci_a(opts$credible_interval)
    d_rows <- .descriptives_grouped_df(df_safe[[dep_safe]], df_safe[, fac_safe, drop = FALSE], ci_level = ci_lvl)
    ci_pct <- as.integer(round(ci_lvl * 100))
    d_cols <- c(
      lapply(fac_safe, function(sf) jaspNg::jasp_col(sf, safe_display_fn(sf), "string")),
      list(
        jaspNg::jasp_col("n", "N", "int"),
        jaspNg::jasp_col("mean", "Mean", "number"),
        jaspNg::jasp_col("sd", "SD", "number"),
        jaspNg::jasp_col("se", "SE", "number"),
        jaspNg::jasp_col("cv", "Coefficient of variation", "number"),
        jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ci_pct), "number"),
        jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ci_pct), "number")
      )
    )
    dk <- vapply(d_cols, `[[`, character(1L), "key")
    d_title <- if (identical(analysis_type, "RM-ANOVA")) "Descriptives" else sprintf("Descriptives - %s", dep_disp)
    report$table("descriptives", d_title, columns = d_cols, rows = lapply(d_rows, function(r) r[dk]))
  }

  # 4. Model-Averaged Posterior Summary / R² / Posterior Plots / Bayesian Q-Q Plot (True BMA)
  ci_lvl <- .norm_ci_a(opts$credible_interval)
  ci_pct <- as.integer(round(ci_lvl * 100))
  cov_safe <- opts$.cov_safe %||% character(0)
  mcmc_iters <- if (identical(opts$sampling_method_mcmc, "auto")) 1000L else as.integer(opts$samples_mcmc)

  need_post <- isTRUE(opts$posterior_estimates) || isTRUE(opts$cri_table) ||
    isTRUE(opts$model_averaged_posterior_plot) || isTRUE(opts$qq_plot) || isTRUE(opts$rsq_plot)
  if (need_post) {
    # Select models carrying posterior mass (>= 1e-4) PLUS best model per fixed effect for conditional BMA
    sample_idx <- which(post_probs >= 1e-4)
    if (length(sample_idx) == 0L) sample_idx <- ord[1L]
    for (ei in seq_len(n_effects)) {
      if (!any(effects_mat[sample_idx, ei])) {
        cand <- which(effects_mat[, ei])
        if (length(cand) > 0L) {
          best_e <- cand[which.max(log_post[cand])]
          sample_idx <- c(sample_idx, best_e)
        }
      }
    }
    sample_idx <- sort(unique(sample_idx))

    sample_list <- vector("list", length(sample_idx))
    for (k in seq_along(sample_idx)) {
      m <- sample_idx[k]
      f_m <- models[[m]]
      f_str <- f_strs[m]
      if (!nzchar(f_str)) {
        sub_df <- df_safe[, dep_safe, drop = FALSE]
        rf_m <- character(0)
      } else {
        used_v <- unique(all.vars(f_m))
        sub_df <- df_safe[, used_v, drop = FALSE]
        rf_m <- intersect(random_safe, used_v)
      }
      sample_list[[k]] <- .banova_posterior_sample_step(
        formula_str    = f_str,
        df_model       = sub_df,
        dep_name       = dep_safe,
        random_factors = rf_m,
        rscale_fixed   = rscale_fixed,
        rscale_random  = rscale_random,
        rscale_cont    = rscale_cont,
        iterations     = mcmc_iters,
        seed           = seed_val
      )
    }

    bma_term_order <- c(effect_terms, setdiff(all_nuis, c(random_safe, nuis_slopes)))
    bma_res <- .banova_combine_posterior(
      sample_list     = sample_list,
      log_weights     = log_post[sample_idx],
      ci_level        = ci_lvl,
      term_order      = bma_term_order,
      df_safe         = df_safe,
      cov_safe        = cov_safe,
      safe_display_fn = safe_display_fn
    )

    if (!is.null(bma_res)) {
      if (isTRUE(opts$posterior_estimates) && length(bma_res$items) > 0L) {
        pe_rows <- lapply(bma_res$items, function(it) {
          list(
            variable = it$variable,
            level    = it$level,
            mean     = as.numeric(it$mean),
            sd       = as.numeric(it$sd),
            ci_lo    = as.numeric(it$ci_lo),
            ci_hi    = as.numeric(it$ci_hi)
          )
        })
        report$table(
          "posterior_estimates", "Model Averaged Posterior Summary",
          columns = list(
            jaspNg::jasp_col("variable", "Variable", "string"),
            jaspNg::jasp_col("level", "Level", "string"),
            jaspNg::jasp_col("mean", "Mean", "number"),
            jaspNg::jasp_col("sd", "SD", "number"),
            jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ci_pct), "number"),
            jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ci_pct), "number")
          ),
          rows = pe_rows
        )
      }

      if (isTRUE(opts$cri_table) && !is.null(bma_res$rsq)) {
        report$table(
          "posterior_rsq", "Model Averaged R\u00B2",
          columns = list(
            jaspNg::jasp_col("mean", "Mean", "number"),
            jaspNg::jasp_col("sd", "SD", "number"),
            jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ci_pct), "number"),
            jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ci_pct), "number")
          ),
          rows = list(list(
            mean  = as.numeric(bma_res$rsq$mean),
            sd    = as.numeric(bma_res$rsq$sd),
            ci_lo = as.numeric(bma_res$rsq$ci_lo),
            ci_hi = as.numeric(bma_res$rsq$ci_hi)
          ))
        )
      }

      if (isTRUE(opts$rsq_plot) && !is.null(bma_res$rsq)) {
        spec_r2 <- .banova_build_rsq_plot(bma_res$rsq, ci_level = ci_lvl, width = 460L, height = 300L)
        if (!is.null(spec_r2)) {
          report$plot("plots/rsq", "Model Averaged Posterior R\u00B2", spec_r2, width = 480L, height = 320L)
        }
      }

      if (isTRUE(opts$model_averaged_posterior_plot) && length(bma_res$items) > 0L) {
        .banova_emit_posterior_plots(
          report       = report,
          items        = bma_res$items,
          group_mode   = opts$group_posterior,
          ci_level     = ci_lvl,
          id_prefix    = "plots/posterior",
          title_prefix = "Model Averaged Posterior"
        )
      }

      if (isTRUE(opts$qq_plot) && length(bma_res$resid_mean) >= 3L && stats::sd(bma_res$resid_mean, na.rm = TRUE) > 0) {
        spec_qq <- .anova_qq_cri_plot(
          residuals = bma_res$resid_mean,
          lower     = bma_res$resid_lo,
          upper     = bma_res$resid_hi,
          row_ids   = rids,
          y_label   = "Standardized Residuals",
          ci_level  = ci_lvl,
          width     = 440L,
          height    = 320L
        )
        report$plot("plots/qq", "Q-Q Plot of Residuals", spec_qq, width = 440L, height = 320L)
      }
    }
  }

  # 4b. Single Model Inference (SMI)
  smi_terms_safe <- opts$.smi_terms_safe %||% character(0)
  need_smi <- (isTRUE(opts$single_model_estimates) || isTRUE(opts$single_model_cri_table) ||
    isTRUE(opts$single_model_posterior_plot) || isTRUE(opts$single_model_qq_plot) ||
    isTRUE(opts$single_model_rsq_plot)) && length(smi_terms_safe) > 0L
  if (need_smi) {
    smi_all_terms <- if (identical(analysis_type, "RM-ANOVA")) {
      unique(c(smi_terms_safe, "subject"))
    } else {
      unique(smi_terms_safe)
    }
    smi_form_str <- paste(dep_safe, "~", paste(smi_all_terms, collapse = " + "))
    smi_form <- stats::as.formula(smi_form_str)
    smi_used_v <- unique(all.vars(smi_form))
    smi_rf <- intersect(random_safe, smi_used_v)

    smi_sample <- .banova_posterior_sample_step(
      formula_str    = smi_form_str,
      df_model       = df_safe[, smi_used_v, drop = FALSE],
      dep_name       = dep_safe,
      random_factors = smi_rf,
      rscale_fixed   = rscale_fixed,
      rscale_random  = rscale_random,
      rscale_cont    = rscale_cont,
      iterations     = mcmc_iters,
      seed           = seed_val
    )
    smi_res <- .banova_combine_posterior(
      sample_list     = list(smi_sample),
      log_weights     = 0.0,
      ci_level        = ci_lvl,
      term_order      = smi_terms_safe,
      df_safe         = df_safe,
      cov_safe        = cov_safe,
      safe_display_fn = safe_display_fn
    )

    if (!is.null(smi_res)) {
      if (isTRUE(opts$single_model_estimates) && length(smi_res$items) > 0L) {
        smi_rows <- lapply(smi_res$items, function(it) {
          list(
            variable = it$variable,
            level    = it$level,
            mean     = as.numeric(it$mean),
            sd       = as.numeric(it$sd),
            ci_lo    = as.numeric(it$ci_lo),
            ci_hi    = as.numeric(it$ci_hi)
          )
        })
        report$table(
          "single_model/posterior_estimates", "Single Model Posterior Summary",
          columns = list(
            jaspNg::jasp_col("variable", "Variable", "string"),
            jaspNg::jasp_col("level", "Level", "string"),
            jaspNg::jasp_col("mean", "Mean", "number"),
            jaspNg::jasp_col("sd", "SD", "number"),
            jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ci_pct), "number"),
            jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ci_pct), "number")
          ),
          rows = smi_rows
        )
      }

      if (isTRUE(opts$single_model_cri_table) && !is.null(smi_res$rsq)) {
        report$table(
          "single_model/rsq", "Single Model R\u00B2",
          columns = list(
            jaspNg::jasp_col("mean", "Mean", "number"),
            jaspNg::jasp_col("sd", "SD", "number"),
            jaspNg::jasp_col("ci_lo", sprintf("%d%% CI Lower", ci_pct), "number"),
            jaspNg::jasp_col("ci_hi", sprintf("%d%% CI Upper", ci_pct), "number")
          ),
          rows = list(list(
            mean  = as.numeric(smi_res$rsq$mean),
            sd    = as.numeric(smi_res$rsq$sd),
            ci_lo = as.numeric(smi_res$rsq$ci_lo),
            ci_hi = as.numeric(smi_res$rsq$ci_hi)
          ))
        )
      }

      if (isTRUE(opts$single_model_rsq_plot) && !is.null(smi_res$rsq)) {
        spec_smi_r2 <- .banova_build_rsq_plot(smi_res$rsq, ci_level = ci_lvl, width = 460L, height = 300L)
        if (!is.null(spec_smi_r2)) {
          report$plot("plots/single_model_rsq", "Single Model Posterior R\u00B2", spec_smi_r2, width = 480L, height = 320L)
        }
      }

      if (isTRUE(opts$single_model_posterior_plot) && length(smi_res$items) > 0L) {
        .banova_emit_posterior_plots(
          report       = report,
          items        = smi_res$items,
          group_mode   = opts$single_model_group_posterior,
          ci_level     = ci_lvl,
          id_prefix    = "plots/single_model_posterior",
          title_prefix = "Single Model Posterior"
        )
      }

      if (isTRUE(opts$single_model_qq_plot) && length(smi_res$resid_mean) >= 3L && stats::sd(smi_res$resid_mean, na.rm = TRUE) > 0) {
        spec_smi_qq <- .anova_qq_cri_plot(
          residuals = smi_res$resid_mean,
          lower     = smi_res$resid_lo,
          upper     = smi_res$resid_hi,
          row_ids   = rids,
          y_label   = "Standardized Residuals",
          ci_level  = ci_lvl,
          width     = 440L,
          height    = 320L
        )
        report$plot("plots/single_model_qq", "Single Model Q-Q Plot of Residuals", spec_smi_qq, width = 440L, height = 320L)
      }
    }
  }

  # 5. Bayesian Post Hoc Comparisons (Westfall 1997 multiplicity adjustment)
  ph_terms <- .parse_term_list(opts$post_hoc_terms)
  if (length(ph_terms) > 0L) {
    ph_bf_lbl <- switch(
      opts$bayes_factor_type,
      BF01    = if (isTRUE(opts$post_hoc_null_control)) "BF01, U" else "BF01",
      LogBF10 = if (isTRUE(opts$post_hoc_null_control)) "Log(BF10, U)" else "Log(BF10)",
      if (isTRUE(opts$post_hoc_null_control)) "BF10, U" else "BF10"
    )
    for (tv in ph_terms) {
      sv <- tv[1L]
      if (!(sv %in% names(df_safe))) next
      is_paired <- identical(analysis_type, "RM-ANOVA") && (sv %in% rm_safe)
      if (identical(analysis_type, "RM-ANOVA") && ("subject" %in% names(df_safe))) {
        # Aggregate per (subject, group) so between-subject factors compare subject means
        # (fixes pseudoreplication across repeated measures) and paired factors align cleanly by subject.
        agg <- stats::aggregate(
          stats::setNames(list(df_safe[[dep_safe]]), dep_safe),
          by  = list(subject = df_safe[["subject"]], grp = df_safe[[sv]]),
          FUN = mean
        )
        agg <- agg[order(agg$grp, agg$subject), , drop = FALSE]
        lvls_sv <- if (is.factor(df_safe[[sv]])) levels(df_safe[[sv]]) else jaspNg::jasp_factor_levels(df_safe[[sv]], observed_only = TRUE)
        y_ph   <- as.numeric(agg[[dep_safe]])
        grp_ph <- factor(as.character(agg$grp), levels = lvls_sv)
      } else {
        y_ph   <- df_safe[[dep_safe]]
        grp_ph <- df_safe[[sv]]
      }
      ph_rows <- .banova_posthoc_step(
        y            = y_ph,
        grp_vec      = grp_ph,
        paired       = is_paired,
        null_control = isTRUE(opts$post_hoc_null_control),
        bf_type      = opts$bayes_factor_type,
        seed         = seed_val
      )
      if (length(ph_rows) > 0L) {
        report$table(
          sprintf("posthoc/%s", sv),
          sprintf("Post Hoc Comparisons - %s", safe_display_fn(sv)),
          columns = list(
            jaspNg::jasp_col("group_a", "", "string"),
            jaspNg::jasp_col("group_b", "", "string"),
            jaspNg::jasp_col("prior_odds", "Prior Odds", "number"),
            jaspNg::jasp_col("post_odds", "Posterior Odds", "number"),
            jaspNg::jasp_col("bf", ph_bf_lbl, "number"),
            jaspNg::jasp_col("error_pct", "error %", "number")
          ),
          rows = ph_rows,
          footnotes = if (isTRUE(opts$post_hoc_null_control)) {
            .make_fn_a("The posterior odds have been corrected for multiple testing by fixing to 0.5 the prior probability that the null hypothesis holds across all comparisons (Westfall, Johnson, & Utts, 1997).")
          } else NULL
        )
      }
    }
  }

  # 6. Common Plots (Descriptives, Bar, Raincloud — Bayesian Q-Q already emitted above with CrI bars)
  disp_proxy <- list(display_name = function(sf) safe_display_fn(sf))
  .emit_anova_common_plots(
    report = report,
    y = df_safe[[dep_safe]],
    fac_df = df_safe[, fac_safe, drop = FALSE],
    rids = rids,
    y_label = dep_disp,
    data = disp_proxy,
    desc_x = opts$.desc_x_safe %||% "",
    desc_lines = opts$.desc_lines_safe %||% "",
    desc_sep = opts$.desc_sep_safe %||% "",
    desc_ci = isTRUE(opts$descriptive_plot_ci),
    desc_err_type = "ci",
    desc_ci_lvl = .norm_ci_a(opts$descriptive_plot_ci_level),
    bar_x = opts$.bar_x_safe %||% "",
    bar_sep = opts$.bar_sep_safe %||% "",
    bar_err = isTRUE(opts$bar_plot_error_bars),
    bar_err_type = opts$bar_plot_error_bar_type,
    bar_ci_lvl = .norm_ci_a(opts$bar_plot_ci_interval),
    bar_zero = isTRUE(opts$bar_plot_horizontal_zero_fix),
    rc_x = opts$.rc_x_safe %||% "",
    rc_sep = opts$.rc_sep_safe %||% "",
    rc_horiz = isTRUE(opts$rain_cloud_horizontal_display),
    rc_y_label = opts$rain_cloud_y_axis_label,
    qq_plot = FALSE,
    resid_vec = NULL,
    qq_ci_lvl = NULL
  )

  report
}
