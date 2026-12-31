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
    defs$repeated_measures_factors     <- jaspNg::opt_list(default = list())
    defs$repeated_measures_cells       <- jaspNg::opt_list(default = list())
    defs$between_subject_factors       <- jaspNg::opt_vars(default = character(0), min_levels = 2L)
    defs$covariates                    <- jaspNg::opt_vars(default = character(0), min_numeric_levels = 2L)
    defs$descriptive_plot_y_axis_label <- jaspNg::opt_string(default = "")
    defs$label_y_axis_two              <- jaspNg::opt_string(default = "")
  }

  shared <- list(
    model_terms        = jaspNg::opt_terms(default = list(), include_nuisance = TRUE),
    components         = jaspNg::opt_list(default = list()),
    components2        = jaspNg::opt_list(default = list()),
    single_model_terms = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),

    bayes_factor_type             = jaspNg::opt_enum(choices = c("BF10", "BF01", "LogBF10"), default = "BF10"),
    bayes_factor_order            = jaspNg::opt_enum(choices = c("bestModelTop", "nullModelTop"), default = "bestModelTop"),
    models_shown                  = jaspNg::opt_enum(choices = c("limited", "unlimited"), default = "limited"),
    num_models_shown              = jaspNg::opt_int(default = 10L, min = 1L, max = 10000L),
    effects                       = jaspNg::opt_bool(default = FALSE),
    effects_type                  = jaspNg::opt_enum(choices = c("allModels", "matchedModels"), default = "allModels"),
    descriptives                  = jaspNg::opt_bool(default = FALSE),
    credible_interval             = jaspNg::opt_ci(default = 0.95),
    posterior_estimates           = jaspNg::opt_bool(default = FALSE),
    cri_table                     = jaspNg::opt_bool(default = FALSE),
    group_posterior               = jaspNg::opt_enum(choices = c("grouped", "individual"), default = "grouped"),
    model_averaged_posterior_plot = jaspNg::opt_bool(default = FALSE),
    qq_plot                       = jaspNg::opt_bool(default = FALSE),
    rsq_plot                      = jaspNg::opt_bool(default = FALSE),

    single_model_estimates       = jaspNg::opt_bool(default = FALSE),
    single_model_cri_table       = jaspNg::opt_bool(default = FALSE),
    single_model_group_posterior = jaspNg::opt_enum(choices = c("grouped", "individual"), default = "grouped"),
    single_model_posterior_plot  = jaspNg::opt_bool(default = FALSE),
    single_model_qq_plot         = jaspNg::opt_bool(default = FALSE),
    single_model_rsq_plot        = jaspNg::opt_bool(default = FALSE),

    post_hoc_available_terms = jaspNg::opt_list(default = list()),
    post_hoc_terms           = jaspNg::opt_terms(default = list(), include_nuisance = FALSE),
    post_hoc_null_control    = jaspNg::opt_bool(default = TRUE),

    prior_specification_mode           = jaspNg::opt_enum(choices = c("acrossParameters", "perParameter"), default = "acrossParameters"),
    custom_prior_specification         = jaspNg::opt_list(default = list()),
    cauchy_prior_scale_fixed_effects   = jaspNg::opt_number(default = 0.5, min = 0.001, max = 100.0),
    cauchy_prior_scale_random_effects  = jaspNg::opt_number(default = 1.0, min = 0.001, max = 100.0),
    cauchy_prior_scale_covariates      = jaspNg::opt_number(default = 0.354, min = 0.001, max = 100.0),
    model_prior                        = jaspNg::opt_enum(choices = c("uniform", "betaBinomial", "Bernoulli", "Wilson", "Castillo", "custom"), default = "uniform"),
    beta_binomial_parameter_a          = jaspNg::opt_number(default = 1.0, min = 0.001, max = 1000.0),
    beta_binomial_parameter_b          = jaspNg::opt_number(default = 1.0, min = 0.001, max = 1000.0),
    bernoulli_parameter                = jaspNg::opt_number(default = 0.5, min = 0.001, max = 0.999),
    wilson_parameter_lambda            = jaspNg::opt_number(default = 1.0, min = 0.001, max = 1000.0),
    castillo_parameter_u               = jaspNg::opt_number(default = 1.0, min = 0.001, max = 1000.0),
    inclusion_probability              = jaspNg::opt_proportion(default = 0.5),
    scale_fixed_effects                = jaspNg::opt_number(default = 0.5, min = 0.001, max = 100.0),
    is_nuisance_value                  = jaspNg::opt_bool(default = FALSE),
    enforce_principle_of_marginality_fixed_effects = jaspNg::opt_bool(default = TRUE),
    enforce_principle_of_marginality_random_slopes = jaspNg::opt_bool(default = FALSE),
    hide_nuisance_parameters           = jaspNg::opt_bool(default = TRUE),
    legacy_results                     = jaspNg::opt_bool(default = FALSE),
    integration_method                 = jaspNg::opt_enum(choices = c("automatic", "laplace"), default = "automatic"),
    sampling_method_numeric_accuracy   = jaspNg::opt_enum(choices = c("auto", "manual"), default = "auto"),
    samples_numeric_accuracy           = jaspNg::opt_int(default = 10000L, min = 100L, max = 1000000L),
    sampling_method_mcmc               = jaspNg::opt_enum(choices = c("auto", "manual"), default = "auto"),
    samples_mcmc                       = jaspNg::opt_int(default = 1000L, min = 100L, max = 1000000L),
    set_seed                           = jaspNg::opt_bool(default = FALSE),
    seed                               = jaspNg::opt_int(default = 1L, min = -2147483647L, max = 2147483647L),
    plot_width                         = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
    plot_height                        = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
  )

  do.call(jaspNg::jasp_options, c(defs, shared, .anova_desc_plot_opts(classical = FALSE), .anova_bar_raincloud_plot_opts()))
}

AnovaBayesianOptions                 <- .banova_shared_option_defs("anova")
AncovaBayesianOptions                <- .banova_shared_option_defs("ancova")
AnovaRepeatedMeasuresBayesianOptions <- .banova_shared_option_defs("rm")

.banova_prepare_opts_and_terms <- function(opts, terms_parsed, n2s, cov_safe) {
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

  map1 <- function(nm) if (nzchar(nm) && nm %in% names(n2s)) n2s[[nm]] else ""
  opts_mod <- opts
  opts_mod$.desc_x_safe     <- map1(opts$descriptive_plot_horizontal_axis)
  opts_mod$.desc_lines_safe <- map1(opts$descriptive_plot_separate_lines)
  opts_mod$.desc_sep_safe   <- map1(opts$descriptive_plot_separate_plot)
  opts_mod$.bar_x_safe      <- map1(opts$bar_plot_horizontal_axis)
  opts_mod$.bar_sep_safe    <- map1(opts$bar_plot_separate_plots)
  opts_mod$.rc_x_safe       <- map1(opts$rain_cloud_horizontal_axis)
  opts_mod$.rc_sep_safe     <- map1(opts$rain_cloud_separate_plots)
  if (length(opts$post_hoc_terms) > 0L) {
    opts_mod$post_hoc_terms <- Filter(function(x) length(x) > 0L, lapply(opts$post_hoc_terms, function(v) {
      sv <- unname(n2s[v]); sv[!is.na(sv)]
    }))
  }
  smi_safe <- character(0)
  for (comps in opts$single_model_terms) {
    sv <- unname(n2s[comps]); sv <- sv[!is.na(sv)]
    if (length(sv) > 0L) smi_safe <- c(smi_safe, paste(sv, collapse = ":"))
  }
  opts_mod$.smi_terms_safe <- unique(smi_safe)
  opts_mod$.cov_safe <- unname(cov_safe)

  list(effect_terms = effect_terms, nuisance_terms = nuisance_terms, opts_mod = opts_mod)
}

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

  terms_parsed <- jaspNg::jasp_parse_model_terms(opts$model_terms, default_factors = all_facs, default_covs = covs, include_nuisance = TRUE)
  if (length(terms_parsed) == 0L) {
    jaspNg::jasp_validation_error("At least one model term is required.")
  }

  dep_col <- opts$dependent
  clean <- .clean_anova_df(data, num_cols = c(dep_col, covs), fac_cols = all_facs)
  df <- clean$df; rids <- clean$rids
  if (nrow(df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete observations for Bayesian ANOVA.")
  }

  # Map variable names to clean syntactic safe identifiers (BayesFactor formulas dislike backticks/tokens)
  fac_map <- jaspNg::jasp_alias_map(all_facs, prefix = "FAC")
  cov_map <- jaspNg::jasp_alias_map(covs, prefix = "COV")
  n2s <- c(stats::setNames("DEP", dep_col), fac_map$to_safe, cov_map$to_safe)
  s2o <- c(DEP = dep_col, fac_map$to_orig, cov_map$to_orig)

  df_safe <- data.frame(DEP = df[[dep_col]], stringsAsFactors = FALSE)
  for (v in c(all_facs, covs)) df_safe[[n2s[[v]]]] <- df[[v]]

  prep <- .banova_prepare_opts_and_terms(opts, terms_parsed, n2s, cov_map$to_safe)
  safe_one_display <- function(p) data$display_name(jaspNg::jasp_safe_lookup(s2o, p, default = p))
  safe_display_fn <- function(tr) jaspNg::jasp_format_term(tr, data = safe_one_display, sep = " \u273B ")

  .run_banova_core(
    report          = report,
    df_safe         = df_safe,
    dep_safe        = "DEP",
    dep_disp        = data$display_name(dep_col),
    effect_terms    = prep$effect_terms,
    nuisance_terms  = prep$nuisance_terms,
    random_safe     = unname(n2s[opts$random_factors]),
    rm_safe         = character(0),
    fac_safe        = unname(n2s[opts$fixed_factors]),
    safe_display_fn = safe_display_fn,
    analysis_type   = analysis_type,
    opts            = prep$opts_mod,
    rids            = rids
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

  clean <- .clean_anova_df(data, num_cols = c(rm_cells, opts$covariates), fac_cols = opts$between_subject_factors)
  wide_df <- clean$df
  long_rids <- rep(as.integer(clean$rids), times = length(rm_cells))
  if (nrow(wide_df) < 3L) {
    jaspNg::jasp_validation_error("Not enough complete subjects for Bayesian Repeated Measures ANOVA.")
  }

  rm_info <- .rm_make_long_df(wide_df, rm_factors, rm_cells, opts$between_subject_factors, opts$covariates)
  rm_names <- vapply(rm_factors, `[[`, character(1L), "name")
  terms_parsed <- jaspNg::jasp_parse_model_terms(
    opts$model_terms,
    default_factors = c(rm_names, opts$between_subject_factors),
    default_covs = opts$covariates,
    include_nuisance = TRUE
  )
  prep <- .banova_prepare_opts_and_terms(opts, terms_parsed, rm_info$name_to_safe, rm_info$cv_safe)

  safe_one_display <- function(p) {
    if (identical(p, "subject")) return("subject")
    o <- jaspNg::jasp_safe_lookup(rm_info$safe_to_orig, p, default = p)
    if (o %in% rm_names) o else data$display_name(o)
  }
  safe_display_fn <- function(tr) {
    if (identical(tr, "subject")) return("subject")
    jaspNg::jasp_format_term(tr, data = safe_one_display, sep = " \u273B ")
  }

  y_lbl <- if (nzchar(opts$descriptive_plot_y_axis_label)) opts$descriptive_plot_y_axis_label else "Dependent"
  .run_banova_core(
    report          = report,
    df_safe         = rm_info$long_df,
    dep_safe        = "dependent",
    dep_disp        = y_lbl,
    effect_terms    = prep$effect_terms,
    nuisance_terms  = unique(c(prep$nuisance_terms, "subject")),
    random_safe     = "subject",
    rm_safe         = unname(rm_info$rm_safe),
    fac_safe        = c(unname(rm_info$rm_safe), unname(rm_info$bt_safe)),
    safe_display_fn = safe_display_fn,
    analysis_type   = "RM-ANOVA",
    opts            = prep$opts_mod,
    rids            = long_rids
  )
}
