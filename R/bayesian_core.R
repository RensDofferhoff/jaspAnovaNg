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

#' Cached posterior sampling for a single model (for Posterior Estimates / R² / Q-Q).
.banova_posterior_sample_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(formula_str, df_model, random_factors,
           rscale_fixed, rscale_random, rscale_cont,
           iterations, seed) {
    if (!is.null(seed) && is.finite(seed)) set.seed(as.integer(seed))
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
      iterations   = as.integer(iterations)
    )
    mat <- as.matrix(samp)
    # Exclude internal g_* columns and sig2 for parameter summary, keep sig2 for R²
    cnames <- colnames(mat)
    keep_param <- !grepl("^g_|^sig2$", cnames)
    pmat <- mat[, keep_param, drop = FALSE]
    y <- as.numeric(df_model[[all.vars(form)[1L]]])
    var_y <- stats::var(y)
    rsq <- if ("sig2" %in% cnames && is.finite(var_y) && var_y > 0) {
      pmax(1 - as.numeric(mat[, "sig2"]) / var_y, 0)
    } else numeric(0)

    # Approximate residuals from posterior mean prediction via lm fit
    resid_vec <- tryCatch({
      fit_lm <- stats::lm(form, data = df_model)
      as.numeric(scale(stats::residuals(fit_lm)))
    }, error = function(e) NULL)

    list(
      param_names = colnames(pmat),
      means       = colMeans(pmat),
      sds         = apply(pmat, 2L, stats::sd),
      q025        = apply(pmat, 2L, stats::quantile, probs = 0.025, names = FALSE),
      q975        = apply(pmat, 2L, stats::quantile, probs = 0.975, names = FALSE),
      samples_mat = pmat,
      rsq_samples = rsq,
      resid_vec   = resid_vec
    )
  }

#' Cached Bayesian Post Hoc comparisons with Westfall (1997) multiplicity control.
.banova_posthoc_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(y, grp_vec, paired, null_control, bf_type, seed) {
    g <- as.factor(grp_vec)
    lvls <- levels(g)
    k <- length(lvls)
    if (k < 2L) return(list())

    # Westfall (1997) prior odds adjustment: P(all equal) = 0.5 => P(pair equal) = 0.5^(2/k)
    prior_odds <- if (isTRUE(null_control)) {
      p_h0_pair <- 0.5^(2 / k)
      (1 - p_h0_pair) / p_h0_pair
    } else {
      1.0
    }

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
        bf_uncorr <- exp(log_bf)
        post_odds <- prior_odds * bf_uncorr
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

  # 4. Posterior Estimates / R² / Posterior Plots / Q-Q Plot (from best non-null model)
  need_post <- isTRUE(opts$posterior_estimates) || isTRUE(opts$cri_table) ||
    isTRUE(opts$model_averaged_posterior_plot) || isTRUE(opts$qq_plot) || isTRUE(opts$rsq_plot)
  resid_for_qq <- NULL
  if (need_post) {
    best_non_null <- ord[which(nzchar(f_strs[ord]))[1L]]
    if (!is.na(best_non_null) && nzchar(f_strs[best_non_null])) {
      mcmc_iters <- if (identical(opts$sampling_method_mcmc, "auto")) 1000L else as.integer(opts$samples_mcmc)
      f_best <- models[[best_non_null]]
      used_v <- unique(all.vars(f_best))
      post_res <- .banova_posterior_sample_step(
        formula_str    = f_strs[best_non_null],
        df_model       = df_safe[, used_v, drop = FALSE],
        random_factors = intersect(random_safe, used_v),
        rscale_fixed   = rscale_fixed,
        rscale_random  = rscale_random,
        rscale_cont    = rscale_cont,
        iterations     = mcmc_iters,
        seed           = seed_val
      )
      resid_for_qq <- post_res$resid_vec

      if (isTRUE(opts$posterior_estimates) && length(post_res$param_names) > 0L) {
        pe_rows <- lapply(seq_along(post_res$param_names), function(i) {
          list(
            param = post_res$param_names[i],
            mean  = as.numeric(post_res$means[i]),
            sd    = as.numeric(post_res$sds[i]),
            ci_lo = as.numeric(post_res$q025[i]),
            ci_hi = as.numeric(post_res$q975[i])
          )
        })
        report$table(
          "posterior_estimates", "Posterior Summary of Coefficients",
          columns = list(
            jaspNg::jasp_col("param", "Parameter", "string"),
            jaspNg::jasp_col("mean", "Mean", "number"),
            jaspNg::jasp_col("sd", "SD", "number"),
            jaspNg::jasp_col("ci_lo", "95% CI Lower", "number"),
            jaspNg::jasp_col("ci_hi", "95% CI Upper", "number")
          ),
          rows = pe_rows
        )
      }

      if (isTRUE(opts$cri_table) && length(post_res$rsq_samples) > 0L) {
        r2 <- post_res$rsq_samples
        report$table(
          "posterior_rsq", "Posterior Summary of R\u00B2",
          columns = list(
            jaspNg::jasp_col("mean", "Mean", "number"),
            jaspNg::jasp_col("sd", "SD", "number"),
            jaspNg::jasp_col("ci_lo", "95% CI Lower", "number"),
            jaspNg::jasp_col("ci_hi", "95% CI Upper", "number")
          ),
          rows = list(list(
            mean = mean(r2), sd = stats::sd(r2),
            ci_lo = as.numeric(stats::quantile(r2, 0.025)),
            ci_hi = as.numeric(stats::quantile(r2, 0.975))
          ))
        )
      }

      if (isTRUE(opts$rsq_plot) && length(post_res$rsq_samples) >= 5L) {
        dn <- stats::density(post_res$rsq_samples, from = 0, to = 1, n = 128L)
        ddf <- data.frame(x = as.numeric(dn$x), density = as.numeric(dn$y))
        spec_r2 <- jaspGraphsNg::vl_chart(ddf) |>
          jaspGraphsNg::vl_mark_area(fillOpacity = 0.25, line = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", title = "R\u00B2"),
            y = jaspGraphsNg::vl_q("density", title = "Density")
          ) |>
          jaspGraphsNg::vl_properties(width = 420L, height = 280L)
        report$plot("plots/rsq", "Posterior R\u00B2 Distribution", spec_r2)
      }

      if (isTRUE(opts$model_averaged_posterior_plot) && ncol(post_res$samples_mat) > 1L) {
        pnm <- post_res$param_names[2L]
        dn <- stats::density(as.numeric(post_res$samples_mat[, 2L]), n = 128L)
        ddf <- data.frame(x = as.numeric(dn$x), density = as.numeric(dn$y))
        spec_p <- jaspGraphsNg::vl_chart(ddf) |>
          jaspGraphsNg::vl_mark_area(fillOpacity = 0.25, line = TRUE) |>
          jaspGraphsNg::vl_encode(
            x = jaspGraphsNg::vl_q("x", title = pnm),
            y = jaspGraphsNg::vl_q("density", title = "Posterior Density")
          ) |>
          jaspGraphsNg::vl_properties(width = 420L, height = 280L)
        report$plot("plots/posterior", sprintf("Posterior Distribution \u2014 %s", pnm), spec_p)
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
      ph_rows <- .banova_posthoc_step(
        y            = df_safe[[dep_safe]],
        grp_vec      = as.character(df_safe[[sv]]),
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

  # 6. Common Plots (Descriptives, Bar, Raincloud, Q-Q)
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
    qq_plot = isTRUE(opts$qq_plot),
    resid_vec = resid_for_qq,
    qq_ci_lvl = NULL
  )

  report
}
