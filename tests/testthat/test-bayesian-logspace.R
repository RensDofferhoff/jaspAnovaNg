# Regression tests for log-space Bayesian Model Averaging (`BF_M`, `BF_incl`),
# overflow-safe BF recoding, Westfall prior odds, and BMA model selection in `jaspAnovaNg`.

test_that("Strong-evidence 1-factor Bayesian ANOVA preserves exact finite BF_M and BF_incl without 1-P cancellation", {
  td <- tempfile("jasp_anova_logspace_1f_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  set.seed(202601)
  n_per <- 40L
  df1 <- data.frame(
    y = c(stats::rnorm(n_per, mean = 0.0, sd = 1.0),
          stats::rnorm(n_per, mean = 10.0, sd = 1.0)),
    A = factor(rep(c("Low", "High"), each = n_per), levels = c("Low", "High")),
    stringsAsFactors = FALSE
  )
  ds1 <- jaspNg::jasp_dataset_from_df(df1, file.path(td, "df1.arrow"))

  base_opts <- list(
    dependent = "y",
    fixedFactors = list("A"),
    bayesFactorOrder = "nullModelTop",
    effects = TRUE,
    effectsType = "allModels",
    samplingMethodNumericAccuracy = "manual",
    samplesNumericAccuracy = 1000L,
    setSeed = TRUE,
    seed = 42L
  )

  # 1. LogBF10 scale: log_bf_a ~ 100 (exp(-log_bf_a) < eps so naive 1 - P(M|y) cancels to 0)
  res_log <- jaspNg::jasp_test_run(
    jaspAnovaNg::AnovaBayesian, ds1,
    modifyList(base_opts, list(bayesFactorType = "LogBF10"))
  )
  jaspNg::expect_valid_document(res_log$document)

  mc_log <- res_log$table("model_comparison")$rows
  ef_log <- res_log$table("effects")$rows[[1L]]
  expect_identical(mc_log[[1L]]$model, "Null model")
  expect_identical(mc_log[[2L]]$model, "A")

  log_bf_a <- mc_log[[2L]]$bf
  expect_true(is.finite(log_bf_a) && log_bf_a > 50.0 && log_bf_a < 700.0)

  # Exact leave-one-out log(BF_M): must equal +log_bf_a for A and -log_bf_a for Null (never Inf or NA)
  expect_true(is.finite(mc_log[[2L]]$bfm))
  expect_true(is.finite(mc_log[[1L]]$bfm))
  expect_equal(mc_log[[2L]]$bfm, log_bf_a, tolerance = 1e-10)
  expect_equal(mc_log[[1L]]$bfm, -log_bf_a, tolerance = 1e-10)

  # Exact log(BF_incl): must equal log_bf_a (never NA, never 0, never 1.0)
  expect_true(is.finite(ef_log$bf_incl))
  expect_equal(ef_log$bf_incl, log_bf_a, tolerance = 1e-10)

  # 2. BF10 scale: both BF_M and BF_incl must be exact finite exp(log_bf_a) (never Inf, NA, or 1.0)
  res_10 <- jaspNg::jasp_test_run(
    jaspAnovaNg::AnovaBayesian, ds1,
    modifyList(base_opts, list(bayesFactorType = "BF10"))
  )
  mc_10 <- res_10$table("model_comparison")$rows
  ef_10 <- res_10$table("effects")$rows[[1L]]
  expect_true(is.finite(mc_10[[2L]]$bfm) && mc_10[[2L]]$bfm > 1e20)
  expect_equal(mc_10[[2L]]$bfm, exp(log_bf_a), tolerance = 1e-8)
  expect_true(is.finite(ef_10$bf_incl) && ef_10$bf_incl > 1e20)
  expect_equal(ef_10$bf_incl, exp(log_bf_a), tolerance = 1e-8)

  # 3. BF01 scale: BF_M stays un-inverted (matching JASP table semantics), BF_excl = exp(-log_bf_a)
  res_01 <- jaspNg::jasp_test_run(
    jaspAnovaNg::AnovaBayesian, ds1,
    modifyList(base_opts, list(bayesFactorType = "BF01"))
  )
  mc_01 <- res_01$table("model_comparison")$rows
  ef_01 <- res_01$table("effects")$rows[[1L]]
  expect_equal(mc_01[[2L]]$bfm, exp(log_bf_a), tolerance = 1e-8)
  expect_true(is.finite(ef_01$bf_incl) && ef_01$bf_incl > 0 && ef_01$bf_incl < 1e-20)
  expect_equal(ef_01$bf_incl, exp(-log_bf_a), tolerance = 1e-8)
})

test_that("Extreme-evidence 2-factor Bayesian ANOVA keeps log(BF_M) and log(BF_incl) exact when P(excl|data) underflows to 0", {
  td <- tempfile("jasp_anova_logspace_2f_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  set.seed(202602)
  n_cell <- 80L
  A <- factor(rep(c("Low", "High"), each = 2L * n_cell), levels = c("Low", "High"))
  B <- factor(rep(rep(c("Ctrl", "Trt"), each = n_cell), times = 2L), levels = c("Ctrl", "Trt"))
  y <- 100.0 * as.numeric(A == "High") + 0.1 * as.numeric(B == "Trt") + stats::rnorm(length(A), 0.0, 0.5)
  df2 <- data.frame(y = y, A = A, B = B, stringsAsFactors = FALSE)
  ds2 <- jaspNg::jasp_dataset_from_df(df2, file.path(td, "df2.arrow"))

  base_opts <- list(
    dependent = "y",
    fixedFactors = list("A", "B"),
    bayesFactorOrder = "nullModelTop",
    effects = TRUE,
    samplingMethodNumericAccuracy = "manual",
    samplesNumericAccuracy = 1000L,
    setSeed = TRUE,
    seed = 7L
  )

  for (ef_type in c("allModels", "matchedModels")) {
    # LogBF10: verify P(excl|data) underflowed to 0 yet Log(BFincl) is exact & finite (> 750)
    res_log <- jaspNg::jasp_test_run(
      jaspAnovaNg::AnovaBayesian, ds2,
      modifyList(base_opts, list(bayesFactorType = "LogBF10", effectsType = ef_type))
    )
    jaspNg::expect_valid_document(res_log$document)

    mc_log <- res_log$table("model_comparison")$rows
    ef_log <- res_log$table("effects")$rows
    ef_a <- ef_log[[which(vapply(ef_log, `[[`, character(1L), "effect") == "A")]]

    # Confirm we genuinely hit the float64 underflow regime where naive probability ratios fail
    expect_equal(ef_a$p_excl_data, 0.0)
    expect_true(is.finite(ef_a$bf_incl) && ef_a$bf_incl > 750.0,
                info = sprintf("%s Log(BFincl) for A should be finite > 750, got %s", ef_type, format(ef_a$bf_incl)))
    expect_false(is.na(ef_a$bf_incl))
    expect_false(isTRUE(all.equal(ef_a$bf_incl, 1.0)))

    # Every model in Model Comparison must have a finite, non-NA Log(BFM)
    bfm_vals <- vapply(mc_log, `[[`, numeric(1L), "bfm")
    expect_true(all(is.finite(bfm_vals)),
                info = sprintf("%s all Log(BFM) should be finite", ef_type))

    # Cross-check exact log-space BFincl directly against jaspBayesNg oracle
    log_bfs_by_name <- stats::setNames(
      vapply(mc_log, `[[`, numeric(1L), "bf"),
      vapply(mc_log, `[[`, character(1L), "model")
    )
    mod_names <- c("Null model", "A", "B", "A + B", "A + B + A \u273B B")
    le_vec <- unname(log_bfs_by_name[mod_names])
    mp <- jaspBayesNg::jb_compute_model_posteriors(le_vec, rep(0.2, 5L))
    emat <- matrix(
      c(
        FALSE, FALSE, FALSE,
        TRUE,  FALSE, FALSE,
        FALSE, TRUE,  FALSE,
        TRUE,  TRUE,  FALSE,
        TRUE,  TRUE,  TRUE
      ),
      nrow = 5L, ncol = 3L, byrow = TRUE
    )
    imat <- matrix(
      c(
        FALSE, FALSE, TRUE,
        FALSE, FALSE, TRUE,
        FALSE, FALSE, FALSE
      ),
      nrow = 3L, ncol = 3L, byrow = TRUE
    )
    ref_incl <- if (identical(ef_type, "matchedModels")) {
      jaspBayesNg::jb_matched_inclusion_bfs(emat, mp$log_post_probs, mp$log_prior_probs,
                                            interactions_mat = imat, normalize_matched = FALSE)
    } else {
      jaspBayesNg::jb_inclusion_bfs(emat, mp$log_post_probs, mp$log_prior_probs)
    }
    expect_equal(ef_a$bf_incl, ref_incl$log_bf_incl[1L], tolerance = 1e-10)

    # BF10: extreme positive log_bf_incl overflows safely to Inf (serialized as "Inf"; never NULL/NA or 1.0)
    res_10 <- jaspNg::jasp_test_run(
      jaspAnovaNg::AnovaBayesian, ds2,
      modifyList(base_opts, list(bayesFactorType = "BF10", effectsType = ef_type))
    )
    ef_10 <- res_10$table("effects")$rows
    ef_a_10 <- ef_10[[which(vapply(ef_10, `[[`, character(1L), "effect") == "A")]]
    expect_false(is.null(ef_a_10$bf_incl))
    expect_false(is.na(ef_a_10$bf_incl))
    expect_true(identical(ef_a_10$bf_incl, "Inf") || (is.numeric(ef_a_10$bf_incl) && is.infinite(ef_a_10$bf_incl) && ef_a_10$bf_incl > 0))

    # BF01: extreme positive log_bf_incl recodes to BF_excl = 0.0 (never NULL/NA or 1.0)
    res_01 <- jaspNg::jasp_test_run(
      jaspAnovaNg::AnovaBayesian, ds2,
      modifyList(base_opts, list(bayesFactorType = "BF01", effectsType = ef_type))
    )
    ef_01 <- res_01$table("effects")$rows
    ef_a_01 <- ef_01[[which(vapply(ef_01, `[[`, character(1L), "effect") == "A")]]
    expect_false(is.null(ef_a_01$bf_incl))
    expect_false(is.na(ef_a_01$bf_incl))
    expect_equal(ef_a_01$bf_incl, 0.0)
  }
})
