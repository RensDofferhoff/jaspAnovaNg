# Regression tests for extreme-scale (1e99 / 1e-100) and degenerate data handling in `jaspAnovaNg`.

test_that("Anova and Ancova stay scale-invariant on 1e99 and 1e-100 and reject degenerate designs cleanly", {
  set.seed(101)
  n <- 60L
  y0 <- rnorm(n, mean = 1.0, sd = 1.5)
  c0 <- rnorm(n, mean = 0.5, sd = 1.0)
  df <- data.frame(
    y_base   = y0,
    y_wide   = y0 * 1e99,
    y_narrow = y0 * 1e-100,
    c_base   = c0,
    c_wide   = c0 * 1e99,
    c_narrow = c0 * 1e-100,
    same     = rep(12.3, n),
    fac      = factor(rep(paste0("G", 1:3), each = n / 3L)),
    uniq     = factor(paste0("U", seq_len(n)))
  )

  mk_anova <- function(dep) {
    list(
      dependent = dep, fixed_factors = list("fac"),
      homogeneity_tests = TRUE, homogeneity_correction_none = TRUE,
      homogeneity_correction_brown = TRUE, homogeneity_correction_welch = TRUE,
      effect_size_estimates = TRUE, effect_size_eta_squared = TRUE
    )
  }
  r_b <- jaspNg::jasp_test_run(jaspAnovaNg::Anova, df, mk_anova("y_base"))
  r_w <- jaspNg::jasp_test_run(jaspAnovaNg::Anova, df, mk_anova("y_wide"))
  r_n <- jaspNg::jasp_test_run(jaspAnovaNg::Anova, df, mk_anova("y_narrow"))

  for (r_e in list(r_w, r_n)) {
    tb <- r_b$table("anova")$rows
    te <- r_e$table("anova")$rows
    expect_equal(length(te), length(tb))
    for (i in seq_along(tb)) {
      if (is.null(tb[[i]]$f_val)) next
      expect_true(is.finite(te[[i]]$f_val))
      expect_equal(te[[i]]$f_val, tb[[i]]$f_val, tolerance = 1e-5)
      expect_equal(te[[i]]$p, tb[[i]]$p, tolerance = 1e-5)
    }
    expect_equal(r_e$table("assumptions/levene")$rows[[1L]]$f_val,
                 r_b$table("assumptions/levene")$rows[[1L]]$f_val, tolerance = 1e-5)
  }

  # Ancova on 1e-100 succeeds and matches scaled F & p
  ra_b <- jaspNg::jasp_test_run(jaspAnovaNg::Ancova, df, list(dependent = "y_base", fixed_factors = list("fac"), covariates = list("c_base")))
  ra_n <- jaspNg::jasp_test_run(jaspAnovaNg::Ancova, df, list(dependent = "y_narrow", fixed_factors = list("fac"), covariates = list("c_narrow")))
  expect_equal(ra_n$table("anova")$rows[[1L]]$f_val, ra_b$table("anova")$rows[[1L]]$f_val, tolerance = 1e-5)
  expect_equal(ra_n$table("anova")$rows[[2L]]$f_val, ra_b$table("anova")$rows[[2L]]$f_val, tolerance = 1e-5)

  # Constant dependent & zero residual df raise jasp_validation_error (not raw car::Anova crash)
  expect_error(
    jaspNg::jasp_test_run(jaspAnovaNg::Anova, df, list(dependent = "same", fixed_factors = list("fac"))),
    class = "jasp_validation_error"
  )
  expect_error(
    jaspNg::jasp_test_run(jaspAnovaNg::Anova, df, list(dependent = "y_base", fixed_factors = list("uniq"))),
    class = "jasp_validation_error"
  )
})

test_that("RM ANOVA sphericity (GG/HF) and MANOVA Box's M remain finite & invariant on 1e99 and 1e-100", {
  set.seed(102)
  n <- 50L
  m1 <- rnorm(n); m2 <- 0.5 * m1 + rnorm(n); m3 <- -0.3 * m1 + rnorm(n)
  df <- data.frame(
    t1 = m1, t2 = m2, t3 = m3,
    w1 = m1 * 1e99, w2 = m2 * 1e99, w3 = m3 * 1e99,
    n1 = m1 * 1e-100, n2 = m2 * 1e-100, n3 = m3 * 1e-100,
    eq1 = m1, eq2 = m1,
    grp = factor(rep(c("A", "B"), each = n / 2L))
  )

  mk_rm <- function(cells) {
    list(
      repeated_measures_factors = list(list(name = "Time", levels = list("T1", "T2", "T3"))),
      repeated_measures_cells = as.list(cells),
      sphericity_tests = TRUE, sphericity_correction_none = TRUE,
      sphericity_correction_greenhouse_geisser = TRUE, sphericity_correction_huynh_feldt = TRUE
    )
  }
  rm_b <- jaspNg::jasp_test_run(jaspAnovaNg::AnovaRepeatedMeasures, df, mk_rm(c("t1", "t2", "t3")))
  rm_w <- jaspNg::jasp_test_run(jaspAnovaNg::AnovaRepeatedMeasures, df, mk_rm(c("w1", "w2", "w3")))
  rm_n <- jaspNg::jasp_test_run(jaspAnovaNg::AnovaRepeatedMeasures, df, mk_rm(c("n1", "n2", "n3")))

  for (rm_e in list(rm_w, rm_n)) {
    wb <- rm_b$table("within")$rows
    we <- rm_e$table("within")$rows
    for (i in 1:3) {
      expect_true(is.finite(we[[i]]$df) && is.finite(we[[i]]$p))
      expect_equal(we[[i]]$df, wb[[i]]$df, tolerance = 1e-5)
      expect_equal(we[[i]]$p, wb[[i]]$p, tolerance = 1e-5)
    }
    sb <- rm_b$table("assumptions/sphericity")$rows[[1L]]
    se <- rm_e$table("assumptions/sphericity")$rows[[1L]]
    expect_equal(se$mauchly_w, sb$mauchly_w, tolerance = 1e-5)
    expect_equal(se$gg_eps, sb$gg_eps, tolerance = 1e-5)
    expect_equal(se$hf_eps, sb$hf_eps, tolerance = 1e-5)
  }

  # MANOVA Box's M & MV Shapiro scale invariance + collinear DV validation error
  man_b <- jaspNg::jasp_test_run(jaspAnovaNg::Manova, df, list(dependent = c("t1", "t2"), fixed_factors = list("grp"), box_m_test = TRUE, shapiro_test = TRUE))
  man_w <- jaspNg::jasp_test_run(jaspAnovaNg::Manova, df, list(dependent = c("w1", "w2"), fixed_factors = list("grp"), box_m_test = TRUE, shapiro_test = TRUE))
  man_n <- jaspNg::jasp_test_run(jaspAnovaNg::Manova, df, list(dependent = c("n1", "n2"), fixed_factors = list("grp"), box_m_test = TRUE, shapiro_test = TRUE))
  for (man_e in list(man_w, man_n)) {
    expect_true(is.finite(man_e$table("assumptions/boxm")$rows[[1L]]$chi_sq))
    expect_equal(man_e$table("assumptions/boxm")$rows[[1L]]$chi_sq,
                 man_b$table("assumptions/boxm")$rows[[1L]]$chi_sq, tolerance = 1e-5)
    expect_equal(man_e$table("assumptions/shapiro")$rows[[1L]]$w,
                 man_b$table("assumptions/shapiro")$rows[[1L]]$w, tolerance = 1e-5)
  }

  expect_error(
    jaspNg::jasp_test_run(jaspAnovaNg::Manova, df, list(dependent = c("eq1", "eq2"), fixed_factors = list("grp"))),
    class = "jasp_validation_error"
  )
})
