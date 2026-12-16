# Classical MANOVA (`jaspAnovaNg`) — R NG SDK.
# Wired 1:1 to upstream `Manova.qml` with full Classic numerical parity.

ManovaOptions <- jaspNg::jasp_options(
  dependent              = jaspNg::opt_vars(default = character(0)),
  fixed_factors          = jaspNg::opt_vars(default = character(0)),
  random_factors         = jaspNg::opt_vars(default = character(0)),
  model_terms            = jaspNg::opt_list(default = list()),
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
  function(dep_mat, fac_df, term_list, term_labels, tests, include_intercept,
           want_anova, want_boxm, want_shapiro) {
    rhs <- paste(vapply(term_list, .term_formula_str, character(1L)), collapse = " + ")
    form <- stats::terms(stats::as.formula(paste("dep_mat ~", rhs)), keep.order = TRUE)
    env <- list2env(as.list(fac_df), parent = baseenv())
    env$dep_mat <- dep_mat
    environment(form) <- env
    fit <- stats::aov(form, data = fac_df)
    attr(fit$terms, "term.labels") <- term_labels

    # Multivariate tests
    mv_out <- list()
    for (tt in tests) {
      sm <- stats::summary.manova(fit, test = tt, intercept = isTRUE(include_intercept))
      st <- sm$stats
      rn <- rownames(st)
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
      for (nm in names(sa)) {
        df_a <- as.data.frame(sa[[nm]])
        rn <- trimws(rownames(df_a))
        rows <- vector("list", length(rn))
        for (i in seq_along(rn)) {
          is_res <- identical(rn[i], "Residuals")
          p_val <- if (is_res) NA_real_ else as.numeric(df_a[i, "Pr(>F)"])
          rows[[i]] <- list(
            cases   = rn[i],
            sum_sq  = as.numeric(df_a[i, "Sum Sq"]),
            df      = as.integer(df_a[i, "Df"]),
            mean_sq = as.numeric(df_a[i, "Mean Sq"]),
            f_val   = if (is_res) NA_real_ else as.numeric(df_a[i, "F value"]),
            p       = p_val,
            mpr     = if (is_res) NA_real_ else .vovk_sellke_mpr_a(p_val)
          )
        }
        uni_out[[nm]] <- rows
      }
    }

    # Box's M test (exact biotools / Classic manova.R formula)
    boxm <- NULL
    if (isTRUE(want_boxm)) {
      grp <- factor(apply(as.matrix(fac_df), 1L, function(r) paste0(r, collapse = "")))
      p_dim <- ncol(dep_mat)
      nlev <- nlevels(grp)
      lev <- levels(grp)
      dfs <- as.numeric(tapply(grp, grp, length)) - 1
      if (nlev >= 2L && all(dfs >= p_dim)) {
        mats <- lapply(lev, function(lv) stats::cov(dep_mat[grp == lv, , drop = FALSE]))
        aux <- Map(`*`, mats, dfs)
        pooled <- Reduce(`+`, aux) / sum(dfs)
        logdet <- vapply(mats, function(m) log(det(m)), numeric(1L))
        minus2logM <- sum(dfs) * log(det(pooled)) - sum(logdet * dfs)
        co <- (((2 * p_dim^2) + (3 * p_dim) - 1) / (6 * (p_dim + 1) * (nlev - 1))) *
              (sum(1 / dfs) - (1 / sum(dfs)))
        chi_sq <- as.numeric(minus2logM * (1 - co))
        df_b <- as.integer((choose(p_dim, 2) + p_dim) * (nlev - 1))
        p_b <- as.numeric(stats::pchisq(chi_sq, df_b, lower.tail = FALSE))
        boxm <- list(chi_sq = chi_sq, df = df_b, p = p_b)
      } else {
        boxm <- list(chi_sq = NA_real_, df = NA_integer_, p = NA_real_)
      }
    }

    # Multivariate Shapiro-Wilk test
    mshapiro <- NULL
    if (isTRUE(want_shapiro)) {
      sh <- tryCatch(mvShapiroTest::mvShapiro.Test(dep_mat), error = function(e) NULL)
      if (!is.null(sh)) {
        mshapiro <- list(w = as.numeric(sh$statistic), p = as.numeric(sh$p.value))
      } else {
        mshapiro <- list(w = NA_real_, p = NA_real_)
      }
    }

    list(manova = mv_out, anova = uni_out, boxm = boxm, shapiro = mshapiro)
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

  terms_parsed <- .parse_model_terms(opts$model_terms, default_factors = opts$fixed_factors)
  if (length(terms_parsed) == 0L) {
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
  colnames(dep_mat) <- vapply(opts$dependent, function(x) data$display_name(x), character(1L))
  fac_df <- df[, opts$fixed_factors, drop = FALSE]

  term_comps <- lapply(terms_parsed, `[[`, "components")
  term_lbls  <- vapply(term_comps, function(c) .term_display_str(c, data), character(1L))

  all_tests <- c("Pillai", "Wilks", "Hotelling-Lawley", "Roy")
  sel_tests <- all_tests[c(isTRUE(opts$test_pillai), isTRUE(opts$test_wilks),
                           isTRUE(opts$test_hotelling_lawley), isTRUE(opts$test_roy))]
  if (length(sel_tests) == 0L) sel_tests <- "Pillai"

  res <- .manova_fit_step(
    dep_mat           = dep_mat,
    fac_df            = fac_df,
    term_list         = term_comps,
    term_labels       = term_lbls,
    tests             = sel_tests,
    include_intercept = opts$include_intercept,
    want_anova        = opts$anova_tables,
    want_boxm         = opts$box_m_test,
    want_shapiro      = opts$shapiro_test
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
    rows <- res$manova[[tt]]
    if (isTRUE(opts$vovk_sellke)) {
      cols <- c(cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
    } else {
      rows <- lapply(rows, function(r) { r$mpr <- NULL; r })
    }
    report$table(sprintf("manova/%s", tt), sprintf("MANOVA: %s Test", tt), columns = cols, rows = rows)
  }

  if (isTRUE(opts$anova_tables) && length(res$anova) > 0L) {
    for (nm in names(res$anova)) {
      clean_nm <- trimws(sub("^\\s*Response\\s+", "", nm))
      cols <- list(
        jaspNg::jasp_col("cases", "Cases", "string"),
        jaspNg::jasp_col("sum_sq", "Sum of Squares", "number"),
        jaspNg::jasp_col("df", "df", "int"),
        jaspNg::jasp_col("mean_sq", "Mean Square", "number"),
        jaspNg::jasp_col("f_val", "F", "number"),
        jaspNg::jasp_col("p", "p", "pvalue")
      )
      rows <- res$anova[[nm]]
      if (isTRUE(opts$vovk_sellke)) {
        cols <- c(cols, list(jaspNg::jasp_col("mpr", "VS-MPR", "number")))
      } else {
        rows <- lapply(rows, function(r) { r$mpr <- NULL; r })
      }
      report$table(sprintf("anova/%s", clean_nm), sprintf("ANOVA: %s", clean_nm), columns = cols, rows = rows)
    }
  }

  if (isTRUE(opts$box_m_test) && !is.null(res$boxm)) {
    report$table(
      "assumptions/boxm", "Box's M-test for Homogeneity of Covariance Matrices",
      columns = list(
        jaspNg::jasp_col("chi_sq", "\u03C7\u00B2", "number"),
        jaspNg::jasp_col("df", "df", "int"),
        jaspNg::jasp_col("p", "p", "pvalue")
      ),
      rows = list(res$boxm)
    )
  }

  if (isTRUE(opts$shapiro_test) && !is.null(res$shapiro)) {
    report$table(
      "assumptions/shapiro", "Shapiro-Wilk Test for Multivariate Normality",
      columns = list(
        jaspNg::jasp_col("w", "Shapiro-Wilk", "number"),
        jaspNg::jasp_col("p", "p", "pvalue")
      ),
      rows = list(res$shapiro)
    )
  }

  report
}
