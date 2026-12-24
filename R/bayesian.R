# Bayesian ANOVA, Bayesian ANCOVA, and Bayesian Repeated Measures ANOVA (`jaspAnovaNg`).
# Wired 1:1 to upstream `AnovaBayesian.qml`, `AncovaBayesian.qml`, and
# `AnovaRepeatedMeasuresBayesian.qml` with full Classic JASP parity.

.banova_shared_option_defs <- function(kind = c("anova", "ancova", "rm")) {
  kind <- match.arg(kind)
  defs <- list()

  if (kind %in% c("anova", "ancova")) {
    defs$dependent      <- jaspNg::opt_var(default = "")
    defs$fixed_factors  <- jaspNg::opt_vars(default = character(0), min_levels = 2L)
    defs$random_factors <- jaspNg::opt_vars(default = character(0), min_levels = 2L)
  }
  if (kind == "ancova") {
    defs$covariates <- jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L)
  }
  if (kind == "rm") {
    defs$repeated_measures_factors <- jaspNg::opt_list(default = list())
    defs$repeated_measures_cells   <- jaspNg::opt_list(default = list())
    defs$between_subject_factors   <- jaspNg::opt_vars(default = character(0), min_levels = 2L)
    defs$covariates                <- jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L)
    defs$descriptive_plot_y_axis_label <- jaspNg::opt_string(default = "")
    defs$label_y_axis_two              <- jaspNg::opt_string(default = "")
  }

  shared <- list(
    model_terms = jaspNg::opt_list(default = list()),
    components  = jaspNg::opt_list(default = list()),
    components2 = jaspNg::opt_list(default = list()),
    single_model_terms = jaspNg::opt_list(default = list()),

    # DefaultOptions & BayesFactorOrder
    bayes_factor_type  = jaspNg::opt_enum(choices = c("BF10", "BF01", "LogBF10"), default = "BF10"),
    bayes_factor_order = jaspNg::opt_enum(choices = c("bestModelTop", "nullModelTop"), default = "bestModelTop"),
    models_shown       = jaspNg::opt_enum(choices = c("limited", "unlimited"), default = "limited"),
    num_models_shown   = jaspNg::opt_int(default = 10L, min = 1L, max = 10000L),
    effects            = jaspNg::opt_bool(default = FALSE),
    effects_type       = jaspNg::opt_enum(choices = c("allModels", "matchedModels"), default = "allModels"),
    descriptives       = jaspNg::opt_bool(default = FALSE),
    credible_interval  = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
    posterior_estimates = jaspNg::opt_bool(default = FALSE),
    cri_table          = jaspNg::opt_bool(default = FALSE),
    group_posterior    = jaspNg::opt_enum(choices = c("grouped", "individual"), default = "grouped"),
    model_averaged_posterior_plot = jaspNg::opt_bool(default = FALSE),
    qq_plot            = jaspNg::opt_bool(default = FALSE),
    rsq_plot           = jaspNg::opt_bool(default = FALSE),

    # Single Model Inference
    single_model_estimates       = jaspNg::opt_bool(default = FALSE),
    single_model_cri_table       = jaspNg::opt_bool(default = FALSE),
    single_model_group_posterior = jaspNg::opt_enum(choices = c("grouped", "individual"), default = "grouped"),
    single_model_posterior_plot  = jaspNg::opt_bool(default = FALSE),
    single_model_qq_plot         = jaspNg::opt_bool(default = FALSE),
    single_model_rsq_plot        = jaspNg::opt_bool(default = FALSE),

    # Post Hoc
    post_hoc_available_terms = jaspNg::opt_list(default = list()),
    post_hoc_terms           = jaspNg::opt_list(default = list()),
    post_hoc_null_control    = jaspNg::opt_bool(default = TRUE),

    # AdditionalOptions (priors, marginality, numerical accuracy, seed)
    prior_specification_mode = jaspNg::opt_enum(
      choices = c("acrossParameters", "perParameter"), default = "acrossParameters"
    ),
    custom_prior_specification = jaspNg::opt_list(default = list()),
    cauchy_prior_scale_fixed_effects  = jaspNg::opt_number(default = 0.5, min = 0.001, max = 100.0),
    cauchy_prior_scale_random_effects = jaspNg::opt_number(default = 1.0, min = 0.001, max = 100.0),
    cauchy_prior_scale_covariates     = jaspNg::opt_number(default = 0.354, min = 0.001, max = 100.0),
    model_prior = jaspNg::opt_enum(
      choices = c("uniform", "betaBinomial", "Bernoulli", "Wilson", "Castillo", "custom"),
      default = "uniform"
    ),
    beta_binomial_parameter_a = jaspNg::opt_number(default = 1.0, min = 0.001, max = 1000.0),
    beta_binomial_parameter_b = jaspNg::opt_number(default = 1.0, min = 0.001, max = 1000.0),
    bernoulli_parameter       = jaspNg::opt_number(default = 0.5, min = 0.001, max = 0.999),
    wilson_parameter_lambda   = jaspNg::opt_number(default = 1.0, min = 0.001, max = 1000.0),
    castillo_parameter_u      = jaspNg::opt_number(default = 1.0, min = 0.001, max = 1000.0),
    inclusion_probability     = jaspNg::opt_number(default = 0.5, min = 0.0, max = 1.0),
    scale_fixed_effects       = jaspNg::opt_number(default = 0.5, min = 0.001, max = 100.0),
    is_nuisance_value         = jaspNg::opt_bool(default = FALSE),
    enforce_principle_of_marginality_fixed_effects  = jaspNg::opt_bool(default = TRUE),
    enforce_principle_of_marginality_random_slopes  = jaspNg::opt_bool(default = FALSE),
    hide_nuisance_parameters  = jaspNg::opt_bool(default = TRUE),
    legacy_results            = jaspNg::opt_bool(default = FALSE),
    integration_method        = jaspNg::opt_enum(choices = c("automatic", "laplace"), default = "automatic"),
    sampling_method_numeric_accuracy = jaspNg::opt_enum(choices = c("auto", "manual"), default = "auto"),
    samples_numeric_accuracy  = jaspNg::opt_int(default = 10000L, min = 100L, max = 1000000L),
    sampling_method_mcmc      = jaspNg::opt_enum(choices = c("auto", "manual"), default = "auto"),
    samples_mcmc              = jaspNg::opt_int(default = 1000L, min = 100L, max = 1000000L),
    set_seed                  = jaspNg::opt_bool(default = FALSE),
    seed                      = jaspNg::opt_int(default = 1L, min = -2147483647L, max = 2147483647L),

    # Plots
    descriptive_plot_available_factors = jaspNg::opt_list(default = list()),
    descriptive_plot_horizontal_axis   = jaspNg::opt_var(default = ""),
    descriptive_plot_separate_lines    = jaspNg::opt_var(default = ""),
    descriptive_plot_separate_plot     = jaspNg::opt_var(default = ""),
    descriptive_plot_ci                = jaspNg::opt_bool(default = TRUE),
    descriptive_plot_ci_level          = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),

    bar_plot_variables          = jaspNg::opt_list(default = list()),
    bar_plot_horizontal_axis    = jaspNg::opt_var(default = ""),
    bar_plot_separate_plots     = jaspNg::opt_var(default = ""),
    bar_plot_error_bars         = jaspNg::opt_bool(default = FALSE),
    bar_plot_error_bar_type     = jaspNg::opt_enum(choices = c("ci", "se"), default = "ci"),
    bar_plot_ci_interval        = jaspNg::opt_number(default = 0.95, min = 0.01, max = 99.99),
    bar_plot_horizontal_zero_fix = jaspNg::opt_bool(default = TRUE),

    rain_cloud_available_factors   = jaspNg::opt_list(default = list()),
    rain_cloud_horizontal_axis     = jaspNg::opt_var(default = ""),
    rain_cloud_separate_plots      = jaspNg::opt_var(default = ""),
    rain_cloud_horizontal_display  = jaspNg::opt_bool(default = FALSE),
    rain_cloud_y_axis_label        = jaspNg::opt_string(default = ""),

    plot_width  = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
    plot_height = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
  )

  do.call(jaspNg::jasp_options, c(defs, shared))
}

AnovaBayesianOptions                 <- .banova_shared_option_defs("anova")
AncovaBayesianOptions                <- .banova_shared_option_defs("ancova")
AnovaRepeatedMeasuresBayesianOptions <- .banova_shared_option_defs("rm")

.run_banova_between <- function(data, opts, is_ancova = FALSE) {
  report <- jaspNg::jasp_report()
  analysis_type <- if (is_ancova) "ANCOVA" else "ANOVA"
  covs <- if (is_ancova) opts$covariates else character(0)
  all_facs <- unique(c(opts$fixed_factors, opts$random_factors))

  if (!nzchar(opts$dependent) || (length(all_facs) == 0L && length(covs) == 0L)) {
    report$callout(
      id = "hint",
      content = sprintf("Assign a Dependent Variable and at least one Factor to run Bayesian %s.", analysis_type),
      level = "info",
      title = sprintf("Bayesian %s", analysis_type)
    )
    return(report)
  }

  terms_parsed <- .parse_model_terms(opts$model_terms, default_factors = all_facs, default_covs = covs)
  if (length(terms_parsed) == 0L) {
    jaspNg::jasp_validation_error("At least one model term is required.")
  }

  dep_col <- opts$dependent
  dep_disp <- data$display_name(dep_col)
  req_cols <- unique(c(dep_col, all_facs, covs))
  df <- data$select(req_cols)$to_data_frame()
  rids <- tryCatch(as.integer(data$row_ids()), error = function(e) seq_len(nrow(df)))

  ok <- rep(TRUE, nrow(df))
  df[[dep_col]] <- as.numeric(df[[dep_col]])
  ok <- ok & is.finite(df[[dep_col]])
  for (cv in covs) {
    df[[cv]] <- as.numeric(df[[cv]])
    ok <- ok & is.finite(df[[cv]])
  }
  for (fv in all_facs) {
    lvls <- jaspNg::jasp_factor_levels(df[[fv]], observed_only = TRUE)
    df[[fv]] <- factor(as.character(df[[fv]]), levels = lvls)
    ok <- ok & !is.na(df[[fv]])
  }
  df <- droplevels(df[ok, , drop = FALSE])
  rids <- rids[ok]
  if (nrow(df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete observations for Bayesian ANOVA.")
  }

  # Map variable names to clean syntactic safe identifiers (BayesFactor formulas dislike backticks/tokens)
  all_vars <- c(dep_col, all_facs, covs)
  safe_names <- c("DEP", if (length(all_facs) > 0L) paste0("FAC", seq_along(all_facs)),
                  if (length(covs) > 0L) paste0("COV", seq_along(covs)))
  n2s <- stats::setNames(safe_names, all_vars)
  s2o <- stats::setNames(all_vars, safe_names)

  df_safe <- data.frame(DEP = df[[dep_col]], stringsAsFactors = FALSE)
  for (v in c(all_facs, covs)) df_safe[[n2s[[v]]]] <- df[[v]]

  effect_terms <- character(0)
  nuisance_terms <- character(0)
  for (tm in terms_parsed) {
    sv <- unname(n2s[tm$components])
    sv <- sv[!is.na(sv)]
    if (length(sv) == 0L) next
    tstr <- paste(sv, collapse = ":")
    if (isTRUE(tm$is_nuisance)) {
      nuisance_terms <- c(nuisance_terms, tstr)
    } else {
      effect_terms <- c(effect_terms, tstr)
    }
  }

  safe_display_fn <- function(tr) {
    parts <- strsplit(tr, ":", fixed = TRUE)[[1L]]
    origs <- unname(s2o[parts])
    disp <- vapply(origs, function(o) tryCatch(data$display_name(o), error = function(e) o), character(1L))
    paste(disp, collapse = " \u273B ")
  }

  # Map post-hoc & plot axes to safe names
  opts_mod <- opts
  map1 <- function(nm) { if (nzchar(nm) && nm %in% names(n2s)) n2s[[nm]] else "" }
  opts_mod$.desc_x_safe     <- map1(opts$descriptive_plot_horizontal_axis)
  opts_mod$.desc_lines_safe <- map1(opts$descriptive_plot_separate_lines)
  opts_mod$.desc_sep_safe   <- map1(opts$descriptive_plot_separate_plot)
  opts_mod$.bar_x_safe      <- map1(opts$bar_plot_horizontal_axis)
  opts_mod$.bar_sep_safe    <- map1(opts$bar_plot_separate_plots)
  opts_mod$.rc_x_safe       <- map1(opts$rain_cloud_horizontal_axis)
  opts_mod$.rc_sep_safe     <- map1(opts$rain_cloud_separate_plots)
  if (length(opts$post_hoc_terms) > 0L) {
    ph_orig <- .parse_term_list(opts$post_hoc_terms)
    opts_mod$post_hoc_terms <- Filter(function(x) length(x) > 0L, lapply(ph_orig, function(v) {
      sv <- unname(n2s[v]); sv[!is.na(sv)]
    }))
  }
  smi_parsed <- .parse_model_terms(opts$single_model_terms)
  smi_safe <- character(0)
  for (tm in smi_parsed) {
    sv <- unname(n2s[tm$components])
    sv <- sv[!is.na(sv)]
    if (length(sv) > 0L) smi_safe <- c(smi_safe, paste(sv, collapse = ":"))
  }
  opts_mod$.smi_terms_safe <- unique(smi_safe)
  opts_mod$.cov_safe <- unname(n2s[covs])

  .run_banova_core(
    report = report,
    df_safe = df_safe,
    dep_safe = "DEP",
    dep_disp = dep_disp,
    effect_terms = effect_terms,
    nuisance_terms = nuisance_terms,
    random_safe = unname(n2s[opts$random_factors]),
    rm_safe = character(0),
    fac_safe = unname(n2s[opts$fixed_factors]),
    safe_display_fn = safe_display_fn,
    analysis_type = analysis_type,
    opts = opts_mod,
    rids = rids
  )
}

#' Bayesian ANOVA (`jaspAnovaNg`).
#' @export
AnovaBayesian <- jaspNg::jasp_analysis(
  "AnovaBayesian",
  options = AnovaBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_banova_between(data, opts, is_ancova = FALSE)
}

#' Bayesian ANCOVA (`jaspAnovaNg`).
#' @export
AncovaBayesian <- jaspNg::jasp_analysis(
  "AncovaBayesian",
  options = AncovaBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  .run_banova_between(data, opts, is_ancova = TRUE)
}

#' Bayesian Repeated Measures ANOVA (`jaspAnovaNg`).
#' @export
AnovaRepeatedMeasuresBayesian <- jaspNg::jasp_analysis(
  "AnovaRepeatedMeasuresBayesian",
  options = AnovaRepeatedMeasuresBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()

  rm_factors <- .parse_rm_factors(opts$repeated_measures_factors)
  rm_cells   <- .parse_rm_cells(opts$repeated_measures_cells)
  n_expected <- if (length(rm_factors) > 0L) prod(vapply(rm_factors, function(f) length(f$levels), integer(1L))) else 0L

  if (length(rm_factors) == 0L || length(rm_cells) != n_expected || any(!nzchar(rm_cells))) {
    report$callout(
      id = "hint",
      content = "Define Repeated Measures Factors and assign all Repeated Measures Cells to run Bayesian Repeated Measures ANOVA.",
      level = "info",
      title = "Bayesian Repeated Measures ANOVA"
    )
    return(report)
  }

  req_cols <- unique(c(rm_cells, opts$between_subject_factors, opts$covariates))
  wide_df <- data$select(req_cols)$to_data_frame()
  raw_rids <- tryCatch(as.integer(data$row_ids()), error = function(e) seq_len(nrow(wide_df)))
  ok <- rep(TRUE, nrow(wide_df))
  for (cc in rm_cells) { wide_df[[cc]] <- as.numeric(wide_df[[cc]]); ok <- ok & is.finite(wide_df[[cc]]) }
  for (cv in opts$covariates) { wide_df[[cv]] <- as.numeric(wide_df[[cv]]); ok <- ok & is.finite(wide_df[[cv]]) }
  for (bf in opts$between_subject_factors) {
    lvls <- jaspNg::jasp_factor_levels(wide_df[[bf]], observed_only = TRUE)
    wide_df[[bf]] <- factor(as.character(wide_df[[bf]]), levels = lvls)
    ok <- ok & !is.na(wide_df[[bf]])
  }
  wide_df <- droplevels(wide_df[ok, , drop = FALSE])
  wide_rids <- raw_rids[ok]
  long_rids <- rep(as.integer(wide_rids), times = length(rm_cells))
  if (nrow(wide_df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete subjects for Bayesian Repeated Measures ANOVA.")
  }

  rm_info <- .rm_make_long_df(wide_df, rm_factors, rm_cells, opts$between_subject_factors, opts$covariates)
  long_df <- rm_info$long_df
  n2s <- rm_info$name_to_safe
  s2o <- rm_info$safe_to_orig
  rm_names <- vapply(rm_factors, `[[`, character(1L), "name")

  default_facs <- c(rm_names, opts$between_subject_factors)
  terms_parsed <- .parse_model_terms(opts$model_terms, default_factors = default_facs, default_covs = opts$covariates)

  effect_terms <- character(0)
  nuisance_terms <- character(0)
  for (tm in terms_parsed) {
    sv <- unname(n2s[tm$components])
    sv <- sv[!is.na(sv)]
    if (length(sv) == 0L) next
    tstr <- paste(sv, collapse = ":")
    if (isTRUE(tm$is_nuisance)) nuisance_terms <- c(nuisance_terms, tstr)
    else effect_terms <- c(effect_terms, tstr)
  }
  nuisance_terms <- unique(c(nuisance_terms, "subject"))

  safe_display_fn <- function(tr) {
    if (identical(tr, "subject")) return("subject")
    parts <- strsplit(tr, ":", fixed = TRUE)[[1L]]
    disp <- vapply(parts, function(p) {
      if (identical(p, "subject")) return("subject")
      o <- unname(s2o[p])
      if (is.na(o)) return(p)
      if (o %in% rm_names) o else tryCatch(data$display_name(o), error = function(e) o)
    }, character(1L))
    paste(disp, collapse = " \u273B ")
  }

  opts_mod <- opts
  map1 <- function(nm) { if (nzchar(nm) && nm %in% names(n2s)) n2s[[nm]] else "" }
  opts_mod$.desc_x_safe     <- map1(opts$descriptive_plot_horizontal_axis)
  opts_mod$.desc_lines_safe <- map1(opts$descriptive_plot_separate_lines)
  opts_mod$.desc_sep_safe   <- map1(opts$descriptive_plot_separate_plot)
  opts_mod$.bar_x_safe      <- map1(opts$bar_plot_horizontal_axis)
  opts_mod$.bar_sep_safe    <- map1(opts$bar_plot_separate_plots)
  opts_mod$.rc_x_safe       <- map1(opts$rain_cloud_horizontal_axis)
  opts_mod$.rc_sep_safe     <- map1(opts$rain_cloud_separate_plots)
  if (length(opts$post_hoc_terms) > 0L) {
    ph_orig <- .parse_term_list(opts$post_hoc_terms)
    opts_mod$post_hoc_terms <- Filter(function(x) length(x) > 0L, lapply(ph_orig, function(v) {
      sv <- unname(n2s[v]); sv[!is.na(sv)]
    }))
  }
  smi_parsed <- .parse_model_terms(opts$single_model_terms)
  smi_safe <- character(0)
  for (tm in smi_parsed) {
    sv <- unname(n2s[tm$components])
    sv <- sv[!is.na(sv)]
    if (length(sv) > 0L) smi_safe <- c(smi_safe, paste(sv, collapse = ":"))
  }
  opts_mod$.smi_terms_safe <- unique(smi_safe)
  opts_mod$.cov_safe <- unname(rm_info$cv_safe)

  y_lbl <- if (nzchar(opts$descriptive_plot_y_axis_label)) opts$descriptive_plot_y_axis_label else "Dependent"
  .run_banova_core(
    report = report,
    df_safe = long_df,
    dep_safe = "dependent",
    dep_disp = y_lbl,
    effect_terms = effect_terms,
    nuisance_terms = nuisance_terms,
    random_safe = "subject",
    rm_safe = unname(rm_info$rm_safe),
    fac_safe = c(unname(rm_info$rm_safe), unname(rm_info$bt_safe)),
    safe_display_fn = safe_display_fn,
    analysis_type = "RM-ANOVA",
    opts = opts_mod,
    rids = long_rids
  )
}
