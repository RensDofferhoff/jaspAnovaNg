# Classical MANOVA (`jaspAnovaNg`) — R NG SDK.
# Wired 1:1 to upstream `Manova.qml` with full Classic numerical parity.

ManovaOptions <- jaspNg::jasp_options(
  dependent              = jaspNg::opt_vars(default = character(0)),
  fixed_factors          = jaspNg::opt_vars(default = character(0), min_levels = 2L),
  random_factors         = jaspNg::opt_vars(default = character(0), min_levels = 2L),
  model_terms            = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
  include_intercept      = jaspNg::opt_bool(default = FALSE),
  test_pillai            = jaspNg::opt_bool(default = TRUE),
  test_wilks             = jaspNg::opt_bool(default = FALSE),
  test_hotelling_lawley  = jaspNg::opt_bool(default = FALSE),
  test_roy               = jaspNg::opt_bool(default = FALSE),
  anova_tables           = jaspNg::opt_bool(default = FALSE),
  vovk_sellke            = jaspNg::opt_bool(default = FALSE),
  box_m_test             = jaspNg::opt_bool(default = FALSE),
  shapiro_test           = jaspNg::opt_bool(default = FALSE),
  components             = jaspNg::opt_list(default = list()),
  plot_width             = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height            = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L),
  plot_width_descriptives_plot_legend = jaspNg::opt_int(default = 430L, min = 50L, max = 4000L),
  plot_height_descriptives_plot_legend = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L),
  plot_width_descriptives_plot_no_legend = jaspNg::opt_int(default = 350L, min = 50L, max = 4000L),
  plot_height_descriptives_plot_no_legend = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L),
  plot_width_qq_plot     = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L, alias = "plotWidthQQPlot"),
  plot_height_qq_plot    = jaspNg::opt_int(default = 300L, min = 50L, max = 4000L, alias = "plotHeightQQPlot")
)

.manova_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(dep_mat, fac_df, term_list, tests, include_intercept, want_anova) {
    # Rescale each DV column by its spread so MANOVA eigen/SVD computations never
    # overflow (~1e99) or underflow (~1e-100); restore SS/MS for univariate ANOVA tables.
    p_dim <- ncol(dep_mat)
    col_scales <- rep(1.0, p_dim)
    dep_scaled <- dep_mat
    for (j in seq_len(p_dim)) {
      v <- dep_mat[, j]
      sp <- max(abs(v - mean(v)))
      if (!is.finite(sp) || sp == 0) {
        jaspNg::jasp_validation_error("One or more dependent variables have zero variance (constant values).")
      }
      if (sp < 1e-3 || sp > 1e3) {
        col_scales[j] <- sp
        dep_scaled[, j] <- v / sp
      }
    }

    rhs <- paste(vapply(term_list, .term_formula_str, character(1L)), collapse = " + ")
    form <- stats::terms(stats::as.formula(paste("dep_mat ~", rhs)), keep.order = TRUE)
    env <- list2env(as.list(fac_df), parent = baseenv())
    env$dep_mat <- dep_scaled
    environment(form) <- env
    fit <- stats::aov(form, data = fac_df)

    if (is.null(fit$df.residual) || fit$df.residual < p_dim) {
      jaspNg::jasp_validation_error(
        "Not enough residual degrees of freedom for MANOVA (residual df must be at least the number of dependent variables)."
      )
    }

    # Multivariate tests
    mv_out <- list()
    for (tt in tests) {
      sm <- tryCatch(
        stats::summary.manova(fit, test = tt, intercept = isTRUE(include_intercept)),
        error = function(e) {
          jaspNg::jasp_validation_error(sprintf(
            "MANOVA failed (%s). Dependent variables may be collinear or rank-deficient.",
            conditionMessage(e)
          ))
        }
      )
      st <- sm$stats
      rn <- trimws(rownames(st))
      rows <- vector("list", length(rn))
      for (i in seq_along(rn)) {
        is_res <- identical(rn[i], "Residuals")
        p_val <- if (is_res) NA_real_ else as.numeric(st[i, "Pr(>F)"])
        rows[[i]] <- list(
          cases     = rn[i],
          df        = as.integer(st[i, "Df"]),
          app_f     = if (is_res) NA_real_ else as.numeric(st[i, "approx F"]),
          test_stat = if (is_res) NA_real_ else as.numeric(st[i, tt]),
          df_num    = if (is_res) NA_real_ else as.numeric(st[i, "num Df"]),
          df_den    = if (is_res) NA_real_ else as.numeric(st[i, "den Df"]),
          p         = p_val,
          mpr       = if (is_res) NA_real_ else .vovk_sellke_mpr_a(p_val)
        )
      }
      mv_out[[tt]] <- rows
    }

    # Univariate response ANOVA tables
    uni_out <- list()
    if (isTRUE(want_anova)) {
      sa <- summary(fit, intercept = isTRUE(include_intercept))
      for (k in seq_along(sa)) {
        nm <- names(sa)[k]
        ss_mult <- if (k <= length(col_scales)) col_scales[k] * col_scales[k] else 1.0
        df_a <- as.data.frame(sa[[nm]])
        rn <- trimws(rownames(df_a))
        rows <- vector("list", length(rn))
        for (i in seq_along(rn)) {
          is_res <- identical(rn[i], "Residuals")
          p_val <- if (is_res) NA_real_ else as.numeric(df_a[i, "Pr(>F)"])
          rows[[i]] <- list(
            cases   = rn[i],
            sum_sq  = as.numeric(df_a[i, "Sum Sq"]) * ss_mult,
            df      = as.integer(df_a[i, "Df"]),
            mean_sq = as.numeric(df_a[i, "Mean Sq"]) * ss_mult,
            f_val   = if (is_res) NA_real_ else as.numeric(df_a[i, "F value"]),
            p       = p_val,
            mpr     = if (is_res) NA_real_ else .vovk_sellke_mpr_a(p_val)
          )
        }
        uni_out[[nm]] <- rows
      }
    }

    list(manova = mv_out, anova = uni_out)
  }

.manova_boxm_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(dep_mat, fac_df) {
    # Box's M test (exact biotools / Classic manova.R formula), scale-invariant via
    # column standardization + log-determinant (`determinant(..., logarithm = TRUE)`).
    grp <- factor(apply(as.matrix(fac_df), 1L, function(r) paste0(r, collapse = "")))
    p_dim <- ncol(dep_mat)
    nlev <- nlevels(grp)
    lev <- levels(grp)
    dfs <- as.numeric(tapply(grp, grp, length)) - 1
    if (nlev >= 2L && all(dfs >= p_dim)) {
      # Standardize each column so covariances are O(1) (Box's M is invariant to column scaling)
      dep_s <- dep_mat
      for (j in seq_len(p_dim)) {
        v <- dep_mat[, j]
        sp <- max(abs(v - mean(v)))
        if (!is.finite(sp) || sp == 0) {
          return(list(chi_sq = NA_real_, df = NA_integer_, p = NA_real_))
        }
        dep_s[, j] <- (v - mean(v)) / sp
      }
      safe_logdet <- function(m) {
        d <- determinant(m, logarithm = TRUE)
        if (!is.finite(d$modulus) || d$sign <= 0) return(NA_real_)
        as.numeric(d$modulus)
      }
      mats <- lapply(lev, function(lv) stats::cov(dep_s[grp == lv, , drop = FALSE]))
      aux <- Map(`*`, mats, dfs)
      pooled <- Reduce(`+`, aux) / sum(dfs)
      logdet <- vapply(mats, safe_logdet, numeric(1L))
      logdet_p <- safe_logdet(pooled)
      if (!is.finite(logdet_p) || any(!is.finite(logdet))) {
        return(list(chi_sq = NA_real_, df = NA_integer_, p = NA_real_))
      }
      minus2logM <- sum(dfs) * logdet_p - sum(logdet * dfs)
      co <- (((2 * p_dim^2) + (3 * p_dim) - 1) / (6 * (p_dim + 1) * (nlev - 1))) *
            (sum(1 / dfs) - (1 / sum(dfs)))
      chi_sq <- as.numeric(minus2logM * (1 - co))
      df_b <- as.integer((choose(p_dim, 2) + p_dim) * (nlev - 1))
      p_b <- as.numeric(stats::pchisq(chi_sq, df_b, lower.tail = FALSE))
      list(chi_sq = chi_sq, df = df_b, p = p_b)
    } else {
      list(chi_sq = NA_real_, df = NA_integer_, p = NA_real_)
    }
  }

.manova_shapiro_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(dep_mat) {
    # Uniformly rescale only on extreme magnitudes so normal-scale oracle parity is bit-exact
    centered <- sweep(dep_mat, 2L, colMeans(dep_mat), "-")
    sc <- max(abs(centered))
    dep_use <- if (is.finite(sc) && sc > 0 && (sc < 1e-3 || sc > 1e3)) dep_mat / sc else dep_mat
    sh <- tryCatch(mvShapiroTest::mvShapiro.Test(dep_use), error = function(e) NULL)
    if (!is.null(sh)) {
      list(w = as.numeric(sh$statistic), p = as.numeric(sh$p.value))
    } else {
      list(w = NA_real_, p = NA_real_)
    }
  }

#' Classical MANOVA (`jaspAnovaNg`).
#' @export
Manova <- jaspNg::jasp_analysis(
  "Manova",
  options = ManovaOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  if (length(opts$dependent) < 2L || length(opts$fixed_factors) == 0L) {
    report$callout(
      id = "hint",
      content = "Assign at least two Dependent Variables and at least one Fixed Factor to run MANOVA.",
      level = "info",
      title = "MANOVA"
    )
    return(report)
  }

  term_comps <- jaspNg::jasp_parse_model_terms(opts$model_terms, default_factors = opts$fixed_factors, include_nuisance = FALSE)
  if (length(term_comps) == 0L) {
    jaspNg::jasp_validation_error("At least one model term is required for MANOVA.")
  }

  all_cols <- unique(c(opts$dependent, opts$fixed_factors))
  df <- data$select(all_cols)$to_data_frame()
  ok <- rep(TRUE, nrow(df))
  for (dv in opts$dependent) {
    df[[dv]] <- as.numeric(df[[dv]])
    ok <- ok & is.finite(df[[dv]])
  }
  for (fv in opts$fixed_factors) {
    df[[fv]] <- as.factor(df[[fv]])
    ok <- ok & !is.na(df[[fv]])
  }
  df <- droplevels(df[ok, , drop = FALSE])
  if (nrow(df) < length(opts$dependent) + 2L) {
    jaspNg::jasp_validation_error("Not enough complete observations for MANOVA.")
  }

  dep_mat <- as.matrix(df[, opts$dependent, drop = FALSE])
  fac_df <- df[, opts$fixed_factors, drop = FALSE]

  decode_case_lbl <- function(raw_case) {
    if (raw_case %in% c("(Intercept)", "Residuals")) return(raw_case)
    parts <- strsplit(gsub("`", "", raw_case, fixed = TRUE), ":", fixed = TRUE)[[1L]]
    .term_display_str(trimws(parts), data)
  }

  all_tests <- c("Pillai", "Wilks", "Hotelling-Lawley", "Roy")
  sel_tests <- all_tests[c(isTRUE(opts$test_pillai), isTRUE(opts$test_wilks),
                           isTRUE(opts$test_hotelling_lawley), isTRUE(opts$test_roy))]
  if (length(sel_tests) == 0L) sel_tests <- "Pillai"

  res <- .manova_fit_step(
    dep_mat           = dep_mat,
    fac_df            = fac_df,
    term_list         = term_comps,
    tests             = sel_tests,
    include_intercept = opts$include_intercept,
    want_anova        = opts$anova_tables
  )

  stat_titles <- c(
    Pillai = "Pillai", Wilks = "Wilks",
    `Hotelling-Lawley` = "Hotelling-Lawley", Roy = "Roy"
  )
  for (tt in sel_tests) {
    cols <- list(
      jaspNg::jasp_col("cases", "Cases", "string"),
      jaspNg::jasp_col("df", "df", "int"),
      jaspNg::jasp_col("app_f", "Approx. F", "number"),
      jaspNg::jasp_col("test_stat", stat_titles[[tt]], "number"),
      jaspNg::jasp_col("df_num", "Num df", "number"),
      jaspNg::jasp_col("df_den", "Den df", "number"),
      jaspNg::jasp_col("p", "p", "pvalue")
    )
    rows <- lapply(res$manova[[tt]], function(r) {
      r$cases <- decode_case_lbl(r$cases)
      if (!isTRUE(opts$vovk_sellke)) r$mpr <- NULL
      r
    })
    if (isTRUE(opts$vovk_sellke)) {
      cols <- c(cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
    }
    report$table(sprintf("manova/%s", tt), sprintf("MANOVA: %s Test", tt), columns = cols, rows = rows)
  }

  if (isTRUE(opts$anova_tables) && length(res$anova) > 0L) {
    for (nm in names(res$anova)) {
      clean_nm <- trimws(sub("^\\s*Response\\s+", "", nm))
      disp_nm <- tryCatch(data$display_name(clean_nm), error = function(e) clean_nm)
      cols <- list(
        jaspNg::jasp_col("cases", "Cases", "string"),
        jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
        jaspNg::jasp_col("df", "df", "int"),
        jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
        jaspNg::jasp_col("f_val", "F", "number"),
        jaspNg::jasp_col("p", "p", "pvalue")
      )
      rows <- lapply(res$anova[[nm]], function(r) {
        r$cases <- decode_case_lbl(r$cases)
        if (!isTRUE(opts$vovk_sellke)) r$mpr <- NULL
        r
      })
      if (isTRUE(opts$vovk_sellke)) {
        cols <- c(cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
      }
      report$table(sprintf("anova/%s", jaspNg::jasp_slug_id(clean_nm)), sprintf("ANOVA: %s", disp_nm), columns = cols, rows = rows)
    }
  }

  if (isTRUE(opts$box_m_test)) {
    boxm <- .manova_boxm_step(dep_mat = dep_mat, fac_df = fac_df)
    report$table(
      "assumptions/boxm", "Box's M-test for Homogeneity of Covariance Matrices",
      columns = list(
        jaspNg::jasp_col("chi_sq", "\u03C7\u00B2", "number"),
        jaspNg::jasp_col("df", "df", "int"),
        jaspNg::jasp_col("p", "p", "pvalue")
      ),
      rows = list(boxm)
    )
  }

  if (isTRUE(opts$shapiro_test)) {
    mshapiro <- .manova_shapiro_step(dep_mat = dep_mat)
    report$table(
      "assumptions/shapiro", "Shapiro-Wilk Test for Multivariate Normality",
      columns = list(
        jaspNg::jasp_col("w", "Shapiro-Wilk", "number"),
        jaspNg::jasp_col("p", "p", "pvalue")
      ),
      rows = list(mshapiro)
    )
  }

  report
}
