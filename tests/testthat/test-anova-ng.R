# Comprehensive 3-layer test suite for `jaspAnovaNg` (all 7 analyses).

test_that("Layer 1: jaspAnovaNg passes strict jasp_check() against all 7 upstream QML files", {
  warnings <- jaspNg::jasp_check(jaspAnovaNg::MODULE, check_qml_options = TRUE)
  expect_equal(warnings, character(0))
})

test_that("Layer 2: 10-case Classic JASP MCP oracle parity across ALL 7 analyses", {
  oracle <- jsonlite::fromJSON(
    testthat::test_path("fixtures/classic_anova_oracle.json"),
    simplifyVector = FALSE
  )
  df <- utils::read.csv(testthat::test_path("fixtures/debug.csv"), stringsAsFactors = FALSE)
  td <- tempfile("jasp_anova_oracle_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  ds <- jaspNg::jasp_dataset_from_df(df, file.path(td, "debug.arrow"))

  num_or_na <- function(x) {
    if (is.null(x) || length(x) == 0L || identical(x, "")) return(NA_real_)
    suppressWarnings(as.numeric(x))
  }
  expect_num <- function(got, want, tol = 1e-5, info = "") {
    g <- num_or_na(got); w <- num_or_na(want)
    if (is.na(w)) {
      expect_true(is.na(g), info = paste(info, "expected NA, got", format(g)))
    } else {
      expect_equal(g, w, tolerance = tol, info = paste(info, "got", format(g), "want", format(w)))
    }
  }
  run_case <- function(cname) {
    cobj <- oracle$cases[[cname]]
    aname <- cobj$analysis
    fn <- jaspAnovaNg::MODULE$analyses[[aname]]
    res <- jaspNg::jasp_test_run(fn, ds, cobj$options)
    jaspNg::expect_valid_document(res$document)
    list(cobj = cobj, res = res)
  }

  # 1. anova_oneway_full (Anova: Type III + None/BF/Welch + Levene + Simple Contrast + Descriptives + KW + MM + PostHoc)
  r1 <- run_case("anova_oneway_full")
  ct1 <- r1$cobj$tables
  nt_anova <- r1$res$table("anova")$rows
  co_anova <- ct1[["anovaContainer/collection/anovaContainer_anovaTable"]]$rows
  expect_equal(length(nt_anova), length(co_anova))
  for (i in seq_along(co_anova)) {
    expect_num(nt_anova[[i]]$sum_sq, co_anova[[i]][["Sum Sq"]], 1e-6, paste("oneway anova SS row", i))
    expect_num(nt_anova[[i]]$df, co_anova[[i]][["Df"]], 1e-5, paste("oneway anova df row", i))
    expect_num(nt_anova[[i]]$mean_sq, co_anova[[i]][["Mean Sq"]], 1e-5, paste("oneway anova MS row", i))
    expect_num(nt_anova[[i]]$f_val, co_anova[[i]][["F value"]], 1e-5, paste("oneway anova F row", i))
    expect_num(nt_anova[[i]]$p, co_anova[[i]][["Pr(>F)"]], 1e-5, paste("oneway anova p row", i))
    expect_num(nt_anova[[i]]$mpr, co_anova[[i]][["vovkSellke"]], 1e-5, paste("oneway anova MPR row", i))
    expect_num(nt_anova[[i]]$eta, co_anova[[i]][["eta"]], 1e-6, paste("oneway anova eta row", i))
    expect_num(nt_anova[[i]]$partial_eta, co_anova[[i]][["partialEta"]], 1e-6, paste("oneway anova pEta row", i))
    expect_num(nt_anova[[i]]$omega, co_anova[[i]][["omega"]], 1e-6, paste("oneway anova omega row", i))
  }

  # Levene's
  nt_lev <- r1$res$table("assumptions/levene")$rows[[1L]]
  co_lev <- ct1[["anovaContainer/collection/anovaContainer_assumptionsContainer/collection/anovaContainer_assumptionsContainer_leveneTable"]]$rows[[1L]]
  expect_num(nt_lev$f_val, co_lev$F, 1e-6, "oneway levene F")
  expect_num(nt_lev$df1, co_lev$df1, 1e-6, "oneway levene df1")
  expect_num(nt_lev$df2, co_lev$df2, 1e-6, "oneway levene df2")
  expect_num(nt_lev$p, co_lev$p, 1e-6, "oneway levene p")

  # Simple contrast
  nt_con <- r1$res$table("contrasts/simple_facFive")$rows
  co_con <- ct1[["anovaContainer/collection/anovaContainer_contrastContainer/collection/anovaContainer_contrastContainer_simpleContrast_facFive/collection/anovaContainer_contrastContainer_simpleContrast_facFive_contrastTable"]]$rows
  expect_equal(length(nt_con), length(co_con))
  for (i in seq_along(co_con)) {
    expect_num(nt_con[[i]]$estimate, co_con[[i]]$estimate, 1e-6, paste("contrast est", i))
    expect_num(nt_con[[i]]$se, co_con[[i]]$SE, 1e-6, paste("contrast SE", i))
    expect_num(nt_con[[i]]$t_ratio, co_con[[i]]$t.ratio, 1e-6, paste("contrast t", i))
    expect_num(nt_con[[i]]$p, co_con[[i]]$p.value, 1e-6, paste("contrast p", i))
  }

  # Descriptives
  nt_desc <- r1$res$table("descriptives")$rows
  co_desc <- ct1[["anovaContainer/collection/anovaContainer_descriptivesContainer/collection/anovaContainer_descriptivesContainer_tableDescriptives"]]$rows
  expect_equal(length(nt_desc), length(co_desc))
  for (i in seq_along(co_desc)) {
    expect_num(nt_desc[[i]]$n, co_desc[[i]]$N, 1e-12, paste("desc N", i))
    expect_num(nt_desc[[i]]$mean, co_desc[[i]]$Mean, 1e-6, paste("desc Mean", i))
    expect_num(nt_desc[[i]]$sd, co_desc[[i]]$SD, 1e-6, paste("desc SD", i))
    expect_num(nt_desc[[i]]$se, co_desc[[i]]$SE, 1e-6, paste("desc SE", i))
    expect_num(nt_desc[[i]]$cv, co_desc[[i]]$coefOfVariation, 1e-6, paste("desc CV", i))
  }

  # Kruskal-Wallis
  nt_kw <- r1$res$table("kruskal")$rows[[1L]]
  co_kw <- ct1[["anovaContainer/collection/anovaContainer_kruskalContainer/collection/anovaContainer_kruskalContainer_kruskalTable"]]$rows[[1L]]
  expect_num(nt_kw$statistic, co_kw$statistic, 1e-6, "KW H")
  expect_num(nt_kw$df, co_kw$df, 1e-12, "KW df")
  expect_num(nt_kw$p, co_kw$p, 1e-6, "KW p")

  # Marginal Means
  nt_mm <- r1$res$table("marginal_means/facFive")$rows
  co_mm <- ct1[["anovaContainer/collection/anovaContainer_marginalMeansContainer/collection/anovaContainer_marginalMeansContainer_facFive"]]$rows
  for (i in seq_along(co_mm)) {
    expect_num(nt_mm[[i]]$lsmean, co_mm[[i]]$lsmean, 1e-6, paste("MM est", i))
    expect_num(nt_mm[[i]]$se, co_mm[[i]]$SE, 1e-6, paste("MM SE", i))
    expect_num(nt_mm[[i]]$ci_lo, co_mm[[i]][["lower.CL"]], 1e-6, paste("MM lo", i))
    expect_num(nt_mm[[i]]$ci_hi, co_mm[[i]][["upper.CL"]], 1e-6, paste("MM hi", i))
  }

  # Post Hoc (Tukey, Bonf, Holm + CI)
  nt_ph <- r1$res$table("posthoc/facFive")$rows
  co_ph <- ct1[["anovaContainer/collection/anovaContainer_postHocContainer/collection/anovaContainer_postHocContainer_postHocStandardContainer/collection/anovaContainer_postHocContainer_postHocStandardContainer_facFive1"]]$rows
  expect_equal(length(nt_ph), length(co_ph))
  for (i in seq_along(co_ph)) {
    expect_num(nt_ph[[i]]$estimate, co_ph[[i]]$estimate, 1e-6, paste("PH est", i))
    expect_num(nt_ph[[i]]$se, co_ph[[i]]$SE, 1e-6, paste("PH SE", i))
    expect_num(nt_ph[[i]]$t_ratio, co_ph[[i]]$t.ratio, 1e-6, paste("PH t", i))
    expect_num(nt_ph[[i]]$p_tukey, co_ph[[i]]$tukey, 1e-5, paste("PH tukey", i))
    expect_num(nt_ph[[i]]$p_bonf, co_ph[[i]]$bonferroni, 1e-6, paste("PH bonf", i))
    expect_num(nt_ph[[i]]$p_holm, co_ph[[i]]$holm, 1e-6, paste("PH holm", i))
    expect_num(nt_ph[[i]]$ci_lo, co_ph[[i]][["lower.CL"]], 1e-5, paste("PH lo", i))
    expect_num(nt_ph[[i]]$ci_hi, co_ph[[i]][["upper.CL"]], 1e-5, paste("PH hi", i))
  }

  # 2. anova_factorial_type2 (Anova Type II + Levene + Descriptives + Simple Main Effects)
  r2 <- run_case("anova_factorial_type2")
  ct2 <- r2$cobj$tables
  nt2 <- r2$res$table("anova")$rows
  co2 <- ct2[["anovaContainer/collection/anovaContainer_anovaTable"]]$rows
  expect_equal(length(nt2), length(co2))
  for (i in seq_along(co2)) {
    expect_num(nt2[[i]]$sum_sq, co2[[i]][["Sum Sq"]], 1e-6, paste("type2 SS", i))
    expect_num(nt2[[i]]$f_val, co2[[i]][["F value"]], 1e-6, paste("type2 F", i))
    expect_num(nt2[[i]]$p, co2[[i]][["Pr(>F)"]], 1e-6, paste("type2 p", i))
    expect_num(nt2[[i]]$eta, co2[[i]]$eta, 1e-6, paste("type2 eta", i))
    expect_num(nt2[[i]]$partial_eta, co2[[i]]$partialEta, 1e-6, paste("type2 pEta", i))
    expect_num(nt2[[i]]$omega, co2[[i]]$omega, 1e-6, paste("type2 omega", i))
  }
  nt2_se <- r2$res$table("simple_effects")$rows
  co2_se <- ct2[["anovaContainer/collection/anovaContainer_simpleEffectsContainer/collection/anovaContainer_simpleEffectsContainer_simpleEffectsTable"]]$rows
  expect_equal(length(nt2_se), length(co2_se))
  for (i in seq_along(co2_se)) {
    expect_num(nt2_se[[i]]$sum_sq, co2_se[[i]][["Sum Sq"]], 1e-6, paste("SE SS", i))
    expect_num(nt2_se[[i]]$f_val, co2_se[[i]][["F value"]], 1e-6, paste("SE F", i))
    expect_num(nt2_se[[i]]$p, co2_se[[i]][["Pr(>F)"]], 1e-6, paste("SE p", i))
  }

  # 3. ancova_factorial (Ancova + Levene on residuals + Marginal Means + Post Hoc)
  r3 <- run_case("ancova_factorial")
  ct3 <- r3$cobj$tables
  nt3 <- r3$res$table("anova")$rows
  co3 <- ct3[["anovaContainer/collection/anovaContainer_anovaTable"]]$rows
  expect_equal(length(nt3), length(co3))
  for (i in seq_along(co3)) {
    expect_num(nt3[[i]]$sum_sq, co3[[i]][["Sum Sq"]], 1e-6, paste("ancova SS", i))
    expect_num(nt3[[i]]$f_val, co3[[i]][["F value"]], 1e-6, paste("ancova F", i))
    expect_num(nt3[[i]]$p, co3[[i]][["Pr(>F)"]], 1e-6, paste("ancova p", i))
    expect_num(nt3[[i]]$partial_eta, co3[[i]]$partialEta, 1e-6, paste("ancova pEta", i))
  }
  nt3_lv <- r3$res$table("assumptions/levene")$rows[[1L]]
  co3_lv <- ct3[["anovaContainer/collection/anovaContainer_assumptionsContainer/collection/anovaContainer_assumptionsContainer_leveneTable"]]$rows[[1L]]
  expect_num(nt3_lv$f_val, co3_lv$F, 1e-6, "ancova levene F")
  expect_num(nt3_lv$p, co3_lv$p, 1e-6, "ancova levene p")
  nt3_mm <- r3$res$table("marginal_means/facExperim")$rows
  co3_mm <- ct3[["anovaContainer/collection/anovaContainer_marginalMeansContainer/collection/anovaContainer_marginalMeansContainer_facExperim"]]$rows
  for (i in seq_along(co3_mm)) {
    expect_num(nt3_mm[[i]]$lsmean, co3_mm[[i]]$lsmean, 1e-6, paste("ancova MM", i))
    expect_num(nt3_mm[[i]]$se, co3_mm[[i]]$SE, 1e-6, paste("ancova MM SE", i))
  }

  # 4. rm_anova_mixed (Within None/GG/HF + Between + Mauchly Sphericity + Levene + MM + Post Hoc)
  r4 <- run_case("rm_anova_mixed")
  ct4 <- r4$cobj$tables
  nt4_w <- r4$res$table("within")$rows
  co4_w <- ct4[["rmAnovaContainer/collection/rmAnovaContainer_withinAnovaTable"]]$rows
  expect_equal(length(nt4_w), length(co4_w))
  for (i in seq_along(co4_w)) {
    expect_num(nt4_w[[i]]$sum_sq, co4_w[[i]][["Sum Sq"]], 1e-6, paste("RM within SS", i))
    expect_num(nt4_w[[i]]$df, co4_w[[i]][["num Df"]], 1e-5, paste("RM within df", i))
    expect_num(nt4_w[[i]]$mean_sq, co4_w[[i]][["Mean Sq"]], 1e-5, paste("RM within MS", i))
    expect_num(nt4_w[[i]]$f_val, co4_w[[i]][["F value"]], 1e-5, paste("RM within F", i))
    expect_num(nt4_w[[i]]$p, co4_w[[i]][["p"]], 1e-5, paste("RM within p", i))
    expect_num(nt4_w[[i]]$eta, co4_w[[i]]$eta, 1e-6, paste("RM within eta", i))
    expect_num(nt4_w[[i]]$partial_eta, co4_w[[i]]$partialEta, 1e-6, paste("RM within pEta", i))
    expect_num(nt4_w[[i]]$gen_eta, co4_w[[i]]$genEta, 1e-6, paste("RM within genEta", i))
    expect_num(nt4_w[[i]]$omega, co4_w[[i]]$omega, 1e-6, paste("RM within omega", i))
  }
  nt4_b <- r4$res$table("between")$rows
  co4_b <- ct4[["rmAnovaContainer/collection/rmAnovaContainer_betweenTable"]]$rows
  for (i in seq_along(co4_b)) {
    expect_num(nt4_b[[i]]$sum_sq, co4_b[[i]][["Sum Sq"]], 1e-6, paste("RM between SS", i))
    expect_num(nt4_b[[i]]$f_val, co4_b[[i]][["F value"]], 1e-6, paste("RM between F", i))
    expect_num(nt4_b[[i]]$p, co4_b[[i]][["Pr(>F)"]], 1e-6, paste("RM between p", i))
    expect_num(nt4_b[[i]]$gen_eta, co4_b[[i]]$genEta, 1e-6, paste("RM between genEta", i))
  }
  nt4_s <- r4$res$table("assumptions/sphericity")$rows[[1L]]
  co4_s <- ct4[["rmAnovaContainer/collection/rmAnovaContainer_assumptionsContainer/collection/rmAnovaContainer_assumptionsContainer_sphericityTable"]]$rows[[1L]]
  expect_num(nt4_s$mauchly_w, co4_s[["Test statistic"]], 1e-6, "RM Mauchly W")
  expect_num(nt4_s$approx_chi, co4_s$approxChi, 1e-5, "RM approxChi")
  expect_num(nt4_s$p, co4_s[["p-value"]], 1e-6, "RM sph p")
  expect_num(nt4_s$gg_eps, co4_s[["GG eps"]], 1e-6, "RM GG eps")
  expect_num(nt4_s$hf_eps, co4_s[["HF eps"]], 1e-6, "RM HF eps")
  expect_num(nt4_s$lb_eps, co4_s[["LB"]], 1e-6, "RM LB")

  nt4_lv <- r4$res$table("assumptions/levene")$rows
  co4_lv <- ct4[["rmAnovaContainer/collection/rmAnovaContainer_assumptionsContainer/collection/rmAnovaContainer_assumptionsContainer_rmAnovaLevenesTable"]]$rows
  for (i in seq_along(co4_lv)) {
    expect_num(nt4_lv[[i]]$f_val, co4_lv[[i]]$F, 1e-6, paste("RM levene F", i))
    expect_num(nt4_lv[[i]]$p, co4_lv[[i]]$p, 1e-6, paste("RM levene p", i))
  }
  nt4_ph <- r4$res$table("posthoc/RMF1")$rows
  co4_ph <- ct4[["rmAnovaContainer/collection/rmAnovaContainer_postHocStandardContainer/collection/rmAnovaContainer_postHocStandardContainer_RM Factor 11"]]$rows
  for (i in seq_along(co4_ph)) {
    expect_num(nt4_ph[[i]]$estimate, co4_ph[[i]]$estimate, 1e-6, paste("RM PH est", i))
    expect_num(nt4_ph[[i]]$se, co4_ph[[i]]$SE, 1e-6, paste("RM PH SE", i))
    expect_num(nt4_ph[[i]]$t_ratio, co4_ph[[i]]$t.ratio, 1e-6, paste("RM PH t", i))
    expect_num(nt4_ph[[i]]$p_holm, co4_ph[[i]]$holm, 1e-6, paste("RM PH holm", i))
  }

  # 5. rm_anova_friedman (1-way 3-level RM ANOVA)
  r5 <- run_case("rm_anova_friedman")
  ct5 <- r5$cobj$tables
  nt5_w <- r5$res$table("within")$rows
  co5_w <- ct5[["rmAnovaContainer/collection/rmAnovaContainer_withinAnovaTable"]]$rows
  expect_equal(length(nt5_w), length(co5_w))
  expect_num(nt5_w[[1L]]$f_val, co5_w[[1L]][["F value"]], 1e-6, "RM 1way F")
  expect_num(nt5_w[[2L]]$p, co5_w[[2L]]$p, 1e-6, "RM 1way GG p")

  # 6. manova_factorial (4 multivariate tests + 3 univariate ANOVAs)
  r6 <- run_case("manova_factorial")
  ct6 <- r6$cobj$tables
  for (tt in c("Pillai", "Wilks", "Hotelling-Lawley", "Roy")) {
    nt6 <- r6$res$table(paste0("manova/", tt))$rows
    co6 <- ct6[[paste0("manovaContainer/collection/manovaContainer_", tt)]]$rows
    expect_equal(length(nt6), length(co6))
    for (i in seq_along(co6)) {
      expect_num(nt6[[i]]$test_stat, co6[[i]]$testStat, 1e-6, paste("MANOVA", tt, "stat", i))
      expect_num(nt6[[i]]$app_f, co6[[i]]$appF, 1e-6, paste("MANOVA", tt, "F", i))
      expect_num(nt6[[i]]$p, co6[[i]]$p, 1e-6, paste("MANOVA", tt, "p", i))
    }
  }
  for (dv in c("contNormal", "contGamma", "contcor1")) {
    nt6u <- r6$res$table(paste0("anova/", dv))$rows
    co6u <- ct6[[paste0("anovaContainer/collection/anovaContainer_ Response ", dv)]]$rows
    expect_equal(length(nt6u), length(co6u))
    for (i in seq_along(co6u)) {
      expect_num(nt6u[[i]]$sum_sq, co6u[[i]][["Sum Sq"]], 1e-6, paste("MANOVA uni", dv, i))
      expect_num(nt6u[[i]]$f_val, co6u[[i]][["F value"]], 1e-6, paste("MANOVA uni F", dv, i))
    }
  }

  # 7. manova_assumptions (Box's M + Multivariate Shapiro-Wilk)
  r7 <- run_case("manova_assumptions")
  ct7 <- r7$cobj$tables
  nt7_bm <- r7$res$table("assumptions/boxm")$rows[[1L]]
  co7_bm <- ct7[["assumptionsContainer/collection/assumptionsContainer_boxMTable"]]$rows[[1L]]
  expect_num(nt7_bm$chi_sq, co7_bm$ChiSq, 1e-6, "Box M chi_sq")
  expect_num(nt7_bm$df, co7_bm$df, 1e-12, "Box M df")
  expect_num(nt7_bm$p, co7_bm$p, 1e-6, "Box M p")
  nt7_sh <- r7$res$table("assumptions/shapiro")$rows[[1L]]
  co7_sh <- ct7[["assumptionsContainer/collection/assumptionsContainer_shapiroTable"]]$rows[[1L]]
  expect_num(nt7_sh$w, co7_sh$W, 1e-6, "MV Shapiro W")
  expect_num(nt7_sh$p, co7_sh$p, 1e-6, "MV Shapiro p")

  # 8. bayes_anova_factorial (AnovaBayesian: Model Comparison + Analysis of Effects + Descriptives)
  r8 <- run_case("bayes_anova_factorial")
  ct8 <- r8$cobj$tables
  nt8_mc <- r8$res$table("model_comparison")$rows
  co8_mc <- ct8[["tableModelComparison"]]$rows
  expect_equal(length(nt8_mc), length(co8_mc))
  for (i in seq_along(co8_mc)) {
    expect_num(nt8_mc[[i]]$p_m, co8_mc[[i]][["P(M)"]], 1e-6, paste("BANOVA P(M)", i))
    expect_num(nt8_mc[[i]]$p_m_data, co8_mc[[i]][["P(M|data)"]], 2e-2, paste("BANOVA P(M|data)", i))
    expect_num(nt8_mc[[i]]$bfm, co8_mc[[i]]$BFM, 5e-2, paste("BANOVA BFM", i))
    expect_num(nt8_mc[[i]]$bf, co8_mc[[i]]$BF10, 2e-2, paste("BANOVA BF10", i))
  }
  nt8_ef <- r8$res$table("effects")$rows
  co8_ef <- ct8[["tableEffects"]]$rows
  expect_equal(length(nt8_ef), length(co8_ef))
  for (i in seq_along(co8_ef)) {
    expect_num(nt8_ef[[i]]$p_incl, co8_ef[[i]][["P(incl)"]], 1e-6, paste("BANOVA eff P(incl)", i))
    expect_num(nt8_ef[[i]]$p_excl, co8_ef[[i]][["P(excl)"]], 1e-6, paste("BANOVA eff P(excl)", i))
    expect_num(nt8_ef[[i]]$p_incl_data, co8_ef[[i]][["P(incl|data)"]], 2e-2, paste("BANOVA eff P(incl|data)", i))
    expect_num(nt8_ef[[i]]$bf_incl, co8_ef[[i]]$BFInclusion, 5e-2, paste("BANOVA eff BFincl", i))
  }
  nt8_d <- r8$res$table("descriptives")$rows
  co8_d <- ct8[["descriptivesContainer/collection/descriptivesContainer_tableDescriptives"]]$rows
  for (i in seq_along(co8_d)) {
    expect_num(nt8_d[[i]]$mean, co8_d[[i]]$Mean, 1e-6, paste("BANOVA desc Mean", i))
    expect_num(nt8_d[[i]]$ci_lo, co8_d[[i]]$Lower, 1e-6, paste("BANOVA desc Lower", i))
    expect_num(nt8_d[[i]]$ci_hi, co8_d[[i]]$Upper, 1e-6, paste("BANOVA desc Upper", i))
  }

  # 9. bayes_rm_anova (AnovaRepeatedMeasuresBayesian: exact seed match!)
  r9 <- run_case("bayes_rm_anova")
  ct9 <- r9$cobj$tables
  nt9_mc <- r9$res$table("model_comparison")$rows
  co9_mc <- ct9[["tableModelComparison"]]$rows
  expect_equal(length(nt9_mc), length(co9_mc))
  expect_identical(nt9_mc[[1L]]$model, co9_mc[[1L]]$Models)
  for (i in seq_along(co9_mc)) {
    expect_num(nt9_mc[[i]]$p_m_data, co9_mc[[i]][["P(M|data)"]], 1e-5, paste("BRM P(M|data)", i))
    expect_num(nt9_mc[[i]]$bfm, co9_mc[[i]]$BFM, 1e-4, paste("BRM BFM", i))
    expect_num(nt9_mc[[i]]$bf, co9_mc[[i]]$BF10, 1e-5, paste("BRM BF10", i))
  }
  nt9_ef <- r9$res$table("effects")$rows[[1L]]
  co9_ef <- ct9[["tableEffects"]]$rows[[1L]]
  expect_num(nt9_ef$bf_incl, co9_ef$BFInclusion, 1e-5, "BRM BFincl")

  # 10. bayes_ancova (AncovaBayesian)
  r10 <- run_case("bayes_ancova")
  ct10 <- r10$cobj$tables
  nt10_mc <- r10$res$table("model_comparison")$rows
  co10_mc <- ct10[["tableModelComparison"]]$rows
  expect_equal(length(nt10_mc), length(co10_mc))
  for (i in seq_along(co10_mc)) {
    expect_num(nt10_mc[[i]]$p_m_data, co10_mc[[i]][["P(M|data)"]], 2e-2, paste("BANCOVA P(M|data)", i))
    expect_num(nt10_mc[[i]]$bf, co10_mc[[i]]$BF10, 2e-2, paste("BANCOVA BF10", i))
  }
  nt10_ef <- r10$res$table("effects")$rows
  co10_ef <- ct10[["tableEffects"]]$rows
  for (i in seq_along(co10_ef)) {
    expect_num(nt10_ef[[i]]$bf_incl, co10_ef[[i]]$BFInclusion, 5e-2, paste("BANCOVA eff BFincl", i))
  }
})

test_that("Layer 3: QML envelopes, encoded display names, plots, export columns, and per-model CAS cache hits", {
  df <- utils::read.csv(testthat::test_path("fixtures/debug.csv"), stringsAsFactors = FALSE)
  td <- tempfile("jasp_anova_l3_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  enc_df <- data.frame(
    `Score (Normal)` = df$contNormal,
    contBinom        = df$contBinom,
    Condition        = df$facExperim,
    Gender           = df$facGender,
    check.names      = FALSE,
    stringsAsFactors = FALSE
  )
  enc <- jaspNg::jasp_make_encoded_dataset(enc_df, td)
  cas <- jaspNg::jasp_local_disk_cas(file.path(td, "cas"))

  # QML {types, value} wrapped payload + numeric-level factor posthoc + separate plots + export columns
  tok_bin  <- enc$display_to_token[["contBinom"]]
  tok_cond <- enc$display_to_token[["Condition"]]
  tok_gen  <- enc$display_to_token[["Gender"]]
  qml_opts <- list(
    dependent = list(types = list("scale"), value = enc$display_to_token[["Score (Normal)"]]),
    fixedFactors = list(
      types = list("nominal", "nominal", "nominal"),
      value = list(tok_bin, tok_cond, tok_gen)
    ),
    descriptives = TRUE,
    postHocTerms = list(
      types = list("nominal", list("nominal", "nominal")),
      value = list(
        list(variable = list(tok_bin)),
        list(variable = list(tok_bin, tok_cond))
      )
    ),
    postHocTypeStandard = TRUE,
    postHocTypeDunnet = TRUE,
    descriptivePlotHorizontalAxis = tok_bin,
    descriptivePlotSeparateLines = tok_cond,
    descriptivePlotSeparatePlot = tok_gen,
    descriptivePlotErrorBar = TRUE,
    barPlotHorizontalAxis = tok_bin,
    barPlotSeparatePlots = tok_gen,
    barPlotErrorBars = TRUE,
    rainCloudHorizontalAxis = tok_bin,
    rainCloudSeparatePlots = tok_gen,
    qqPlot = TRUE,
    qqPlotCi = TRUE,
    residualsSavedToData = TRUE,
    residualsSavedToDataColumn = "anova_resid",
    predictionsSavedToData = TRUE,
    predictionsSavedToDataColumn = "anova_pred"
  )
  out_enc <- jaspNg::jasp_run_analysis(jaspAnovaNg::Anova, enc$dataset, qml_opts, cache = cas, cas_threshold_ms = 0)
  jaspNg::expect_valid_document(out_enc$document)
  jaspNg::expect_no_leaked_tokens(out_enc$document, check_ids = TRUE)

  # Numeric-level factor post-hoc labels must be clean ("0", "1", "0, control", ...), never prefixed with encoded tokens
  ph_main <- Filter(function(n) identical(n$type, "table") && grepl("^Post Hoc Comparisons - contBinom$", n$title), out_enc$document$nodes)
  expect_equal(length(ph_main), 1L)
  expect_identical(ph_main[[1L]]$rows[[1L]]$contrast_a, "0")
  expect_identical(ph_main[[1L]]$rows[[1L]]$contrast_b, "1")

  ph_int <- Filter(function(n) identical(n$type, "table") && identical(n$title, "Post Hoc Comparisons - contBinom \u273B Condition"), out_enc$document$nodes)
  expect_equal(length(ph_int), 1L)
  expect_true(all(grepl("^[01], (control|experimental)$", vapply(ph_int[[1L]]$rows, `[[`, character(1L), "contrast_a"))))
  expect_true(all(grepl("^[01], (control|experimental)$", vapply(ph_int[[1L]]$rows, `[[`, character(1L), "contrast_b"))))

  ph_dn <- Filter(function(n) identical(n$type, "table") && grepl("^Dunnett", n$title), out_enc$document$nodes)
  expect_equal(length(ph_dn), 1L)
  expect_identical(ph_dn[[1L]]$rows[[1L]]$comparison, "1 - 0")

  plots <- Filter(function(n) identical(n$type, "plot"), out_enc$document$nodes)
  plot_ids <- vapply(plots, `[[`, character(1L), "id")
  expect_equal(sum(grepl("^plots/descriptives_", plot_ids)), 2L)
  expect_equal(sum(grepl("^plots/bar_", plot_ids)), 2L)
  expect_equal(sum(grepl("^plots/raincloud_", plot_ids)), 2L)
  expect_true("plots/qq" %in% plot_ids)
  expect_equal(length(out_enc$data_outputs), 2L)

  # Per-model CAS cache hits on Bayesian ANOVA when toggling BF10 -> BF01 + matchedModels -> allModels
  ds_plain <- jaspNg::jasp_dataset_from_df(df, file.path(td, "plain.arrow"))
  b_opts1 <- list(
    dependent = "contNormal",
    fixedFactors = list("facExperim", "facGender"),
    effects = TRUE,
    effectsType = "matchedModels",
    bayesFactorType = "BF10",
    samplingMethodNumericAccuracy = "manual",
    samplesNumericAccuracy = 1000L,
    setSeed = TRUE,
    seed = 42L,
    posteriorEstimates = TRUE,
    criTable = TRUE,
    rsqPlot = TRUE,
    modelAveragedPosteriorPlot = TRUE,
    qqPlot = TRUE,
    postHocTerms = list("facExperim")
  )
  r_cold <- jaspNg::jasp_run_analysis(jaspAnovaNg::AnovaBayesian, ds_plain, b_opts1, cache = cas, cas_threshold_ms = 0)
  jaspNg::expect_valid_document(r_cold$document)
  expect_gte(r_cold$stats$misses_persisted, 4L)

  b_opts2 <- b_opts1
  b_opts2$bayesFactorType <- "BF01"
  b_opts2$bayesFactorOrder <- "nullModelTop"
  b_opts2$effectsType <- "allModels"
  b_opts2$modelPrior <- "betaBinomial"
  r_warm <- jaspNg::jasp_run_analysis(jaspAnovaNg::AnovaBayesian, ds_plain, b_opts2, cache = cas, cas_threshold_ms = 0)
  jaspNg::expect_valid_document(r_warm$document)
  # All 4 lmBF models + posterior sample step hit CAS!
  expect_gte(r_warm$stats$hits, 5L)
})

test_that("Layer 4: Wave 2B P0 & P1 regression coverage across Classical, RM, and Bayesian ANOVA", {
  td <- tempfile("jasp_anova_l4_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  # 1. [Anova-R-P0-1, P1-1, P1-2, P1-4, P1-5c] Dunn's Post Hoc, KW 4 bootstrap CIs,
  #    Contrast & Post-Hoc Cohen's d CIs, Marginal Means df, Bar Plot (± 1 SE)
  set.seed(2026)
  df_fac <- data.frame(
    score = c(
      rnorm(12, 10, 2.0), rnorm(12, 14, 2.0), rnorm(12, 18, 2.0),
      rnorm(12, 12, 2.0), rnorm(12, 16, 2.0), rnorm(12, 20, 2.0)
    ),
    dose = factor(rep(rep(c("Placebo", "Low", "High"), each = 12L), times = 2L),
                  levels = c("Placebo", "Low", "High")),
    sex  = factor(rep(c("Male", "Female"), each = 36L), levels = c("Male", "Female")),
    stringsAsFactors = FALSE
  )
  ds_fac <- jaspNg::jasp_dataset_from_df(df_fac, file.path(td, "fac.arrow"))

  res_cl <- jaspNg::jasp_test_run(jaspAnovaNg::Anova, ds_fac, list(
    dependent = "score",
    fixedFactors = list("dose", "sex"),
    contrasts = list(list(variable = "dose", contrast = "Helmert")),
    contrastCi = TRUE,
    contrastEffectSize = TRUE,
    postHocTerms = list("dose"),
    postHocTypeStandard = TRUE,
    postHocTypeStandardEffectSize = TRUE,
    postHocCorrectionTukey = TRUE,
    postHocCorrectionHolm = TRUE,
    postHocCi = TRUE,
    postHocTypeDunn = TRUE,
    marginalMeanTerms = list("dose"),
    marginalMeanComparedToZero = TRUE,
    kruskalWallisFactors = list("dose"),
    kruskalEffectSizeEstimates = TRUE,
    kruskalEpsilon = TRUE,
    kruskalEta = TRUE,
    kruskalCiLevel = 0.95,
    barPlotHorizontalAxis = "dose",
    barPlotErrorBars = TRUE,
    barPlotErrorBarType = "se"
  ))
  jaspNg::expect_valid_document(res_cl$document)

  # KW 10 cols with Rank ε² / Rank η² + 4 bootstrap CI cols
  kw_t <- res_cl$table("kruskal")
  kw_lbls <- vapply(kw_t$columns, `[[`, character(1L), "label")
  expect_equal(length(kw_t$columns), 10L)
  expect_true(all(c("Rank \u03B5\u00B2", "Rank \u03B7\u00B2") %in% kw_lbls))
  kw_r <- kw_t$rows[[1L]]
  expect_true(kw_r$lower_epsi_ci >= 0 && kw_r$lower_epsi_ci <= kw_r$epsilon_sq && kw_r$epsilon_sq <= kw_r$upper_epsi_ci)
  expect_true(kw_r$lower_eta_ci >= 0 && kw_r$lower_eta_ci <= kw_r$eta_sq && kw_r$eta_sq <= kw_r$upper_eta_ci)

  # Dunn's Post Hoc (8 cols: Comparison, z, Wᵢ, Wⱼ, r_rb, p, p_bonf, p_holm)
  dunn_t <- res_cl$table("dunn/dose")
  expect_equal(dunn_t$title, "Dunn's Post Hoc Comparisons - dose")
  expect_equal(length(dunn_t$columns), 8L)
  expect_equal(length(dunn_t$rows), 3L)
  expect_identical(dunn_t$rows[[1L]]$comparison, "Placebo - Low")
  expect_equal(dunn_t$rows[[1L]]$p_bonf, min(1.0, dunn_t$rows[[1L]]$p * 3), tolerance = 1e-12)
  expect_true(all(abs(vapply(dunn_t$rows, `[[`, numeric(1L), "rbs")) <= 1.0))
  expect_true(any(grepl("Mann-Whitney", vapply(dunn_t$footnotes, `[[`, character(1L), "text"))))

  # Contrast Cohen's d CIs (11 cols) + Post-Hoc Cohen's d CIs (13 cols)
  con_t <- res_cl$table("contrasts/Helmert_dose")
  expect_equal(length(con_t$columns), 11L)
  expect_true(con_t$rows[[1L]]$cohen_d_lo < con_t$rows[[1L]]$cohen_d && con_t$rows[[1L]]$cohen_d < con_t$rows[[1L]]$cohen_d_hi)
  ph_t <- res_cl$table("posthoc/dose")
  expect_equal(length(ph_t$columns), 13L)
  expect_true(ph_t$rows[[1L]]$cohen_d_lo < ph_t$rows[[1L]]$cohen_d && ph_t$rows[[1L]]$cohen_d < ph_t$rows[[1L]]$cohen_d_hi)

  # Marginal Means includes df (8 cols)
  mm_t <- res_cl$table("marginal_means/dose")
  expect_equal(length(mm_t$columns), 8L)
  expect_equal(mm_t$rows[[1L]]$df, 66.0, tolerance = 1e-12)

  # Bar Plot y-axis title includes (± 1 SE)
  bar_p <- Filter(function(n) identical(n$type, "plot") && identical(n$id, "plots/bar"), res_cl$document$nodes)[[1L]]
  bar_json <- jsonlite::toJSON(bar_p$spec, auto_unbox = TRUE)
  expect_true(grepl("\u00B1 1 SE", bar_json, fixed = TRUE))

  # 2. [Anova-R-P1-3, P1-4, P1-5b] RM-ANOVA: no spurious Between-Subjects covariate effect sizes,
  #    Polynomial Contrast CIs, Conover r_rb/title/3 footnotes, Marginal Means df, RM Q-Q jasp_select
  set.seed(77)
  n_subj <- 30L
  base_v <- rnorm(n_subj, 50, 10)
  subj_eff <- rnorm(n_subj, 0, 2)
  df_rm <- data.frame(
    M1 = 10 + 0.1 * base_v + subj_eff + rnorm(n_subj, 0, 1),
    M2 = 13 + 0.1 * base_v + subj_eff + rnorm(n_subj, 0, 1),
    M3 = 17 + 0.1 * base_v + subj_eff + rnorm(n_subj, 0, 1),
    baseline = base_v,
    arm = factor(rep(c("Sham", "Active"), each = n_subj / 2L), levels = c("Sham", "Active")),
    stringsAsFactors = FALSE
  )
  ds_rm <- jaspNg::jasp_dataset_from_df(df_rm, file.path(td, "rm.arrow"))

  res_rm <- jaspNg::jasp_test_run(jaspAnovaNg::AnovaRepeatedMeasures, ds_rm, list(
    repeatedMeasuresFactors = list(list(name = "Session", levels = list("M1", "M2", "M3"))),
    repeatedMeasuresCells = list("M1", "M2", "M3"),
    covariates = list("baseline"),
    effectSizeEstimates = TRUE,
    effectSizeEtaSquared = TRUE,
    effectSizePartialEtaSquared = TRUE,
    effectSizeGenEtaSquared = TRUE,
    effectSizeOmegaSquared = TRUE,
    contrasts = list(list(variable = "Session", contrast = "polynomial")),
    contrastCi = TRUE,
    marginalMeanTerms = list("Session"),
    marginalMeanComparedToZero = TRUE,
    friedmanWithinFactor = list("Session"),
    conoverTest = TRUE,
    qqPlot = TRUE
  ))
  jaspNg::expect_valid_document(res_rm$document)

  expect_equal(length(res_rm$table("between")$columns), 6L)
  poly_t <- res_rm$table("contrasts/polynomial_RMF1")
  expect_equal(length(poly_t$columns), 8L)
  expect_true(poly_t$rows[[1L]]$ci_lo < poly_t$rows[[1L]]$estimate && poly_t$rows[[1L]]$estimate < poly_t$rows[[1L]]$ci_hi)

  conov_t <- res_rm$table("conover")
  expect_equal(conov_t$title, "Conover's Post Hoc Comparisons - Session")
  expect_equal(length(conov_t$columns), 10L)
  expect_true(all(abs(vapply(conov_t$rows, `[[`, numeric(1L), "rbs")) <= 1.0))
  expect_equal(length(conov_t$footnotes), 3L)

  rm_mm_t <- res_rm$table("marginal_means/RMF1")
  expect_equal(length(rm_mm_t$columns), 8L)
  expect_equal(rm_mm_t$rows[[1L]]$df, n_subj - 2L, tolerance = 1e-12)

  rm_qq <- Filter(function(n) identical(n$type, "plot") && identical(n$id, "plots/qq"), res_rm$document$nodes)[[1L]]
  expect_true(grepl("jasp_select", jsonlite::toJSON(rm_qq$spec, auto_unbox = TRUE), fixed = TRUE))

  # 3. [Anova-R-P0-2, P0-3, P0-4, P0-5a, P1-5a,b] Bayesian ANCOVA SMI + BF01 Post-Hoc Odds +
  #    BMA Posterior Summary + 4 Grouped Posterior Plots + Bounded R² KDE + Q-Q CrI
  df_ban <- df_fac
  df_ban$cov1 <- rnorm(nrow(df_ban), 0, 2)
  df_ban$score <- df_ban$score + 0.8 * df_ban$cov1
  ds_ban <- jaspNg::jasp_dataset_from_df(df_ban, file.path(td, "ban.arrow"))

  res_ban <- jaspNg::jasp_test_run(jaspAnovaNg::AncovaBayesian, ds_ban, list(
    dependent = "score",
    fixedFactors = list("dose", "sex"),
    covariates = list("cov1"),
    bayesFactorType = "BF01",
    samplingMethodNumericAccuracy = "manual",
    samplesNumericAccuracy = 500L,
    samplingMethodMCMC = "manual",
    samplesMCMC = 400L,
    setSeed = TRUE,
    seed = 1L,
    effects = TRUE,
    posteriorEstimates = TRUE,
    criTable = TRUE,
    modelAveragedPosteriorPlot = TRUE,
    groupPosterior = "grouped",
    rsqPlot = TRUE,
    qqPlot = TRUE,
    singleModelTerms = list(
      list(components = list("dose")),
      list(components = list("cov1"))
    ),
    singleModelEstimates = TRUE,
    singleModelCriTable = TRUE,
    singleModelPosteriorPlot = TRUE,
    singleModelRsqPlot = TRUE,
    singleModelQqPlot = TRUE,
    postHocTerms = list("dose"),
    postHocNullControl = TRUE
  ))
  jaspNg::expect_valid_document(res_ban$document)

  # BF01 Prior Odds = 1 / ((1 - 0.5^(2/3)) / 0.5^(2/3)) = 1.702414..., post_odds = prior_odds * bf
  bph <- res_ban$table("posthoc/FAC1")
  want_po_bf01 <- 1.0 / ((1 - 0.5^(2 / 3)) / 0.5^(2 / 3))
  expect_equal(bph$rows[[1L]]$prior_odds, want_po_bf01, tolerance = 1e-8)
  for (r in bph$rows) {
    expect_equal(r$post_odds, r$prior_odds * r$bf, tolerance = 1e-8)
  }

  # BMA Posterior Summary includes all 13 fixed rows (Intercept + 3 dose + 2 sex + 6 dose*sex + 1 cov1)
  bma_pe <- res_ban$table("posterior_estimates")
  expect_equal(length(bma_pe$rows), 13L)
  expect_identical(bma_pe$rows[[1L]]$variable, "Intercept")
  expect_true(any(vapply(bma_pe$rows, `[[`, character(1L), "variable") == "dose \u273B sex"))
  expect_true(any(vapply(bma_pe$rows, `[[`, character(1L), "variable") == "cov1"))
  expect_false(any(grepl("^FAC|^COV|^mu$", vapply(bma_pe$rows, `[[`, character(1L), "variable"))))

  # Single Model Inference tables & plots
  smi_pe <- res_ban$table("single_model/posterior_estimates")
  expect_equal(length(smi_pe$rows), 5L)
  expect_identical(vapply(smi_pe$rows, `[[`, character(1L), "variable"),
                   c("Intercept", "dose", "dose", "dose", "cov1"))
  expect_identical(vapply(smi_pe$rows, `[[`, character(1L), "level"),
                   c("", "Placebo", "Low", "High", ""))
  smi_r2 <- res_ban$table("single_model/rsq")$rows[[1L]]
  expect_true(smi_r2$ci_lo >= 0 && smi_r2$ci_lo < smi_r2$mean && smi_r2$mean < smi_r2$ci_hi && smi_r2$ci_hi <= 1)

  all_plots <- Filter(function(n) identical(n$type, "plot"), res_ban$document$nodes)
  p_ids <- vapply(all_plots, `[[`, character(1L), "id")
  expect_equal(sum(grepl("^plots/posterior/", p_ids)), 5L)
  expect_equal(sum(grepl("^plots/single_model_posterior/", p_ids)), 3L)
  expect_true(all(c("plots/rsq", "plots/qq", "plots/single_model_rsq", "plots/single_model_qq") %in% p_ids))
  expect_false(any(grepl(":", p_ids, fixed = TRUE)))

  # Bounded Posterior R² KDE: no x=0 boundary spike and zoomed domain
  r2_pl <- Filter(function(n) identical(n$id, "plots/rsq"), all_plots)[[1L]]
  r2_vals <- r2_pl$spec$layer[[1L]]$data$values
  expect_true(min(r2_vals$x) >= 0 && max(r2_vals$x) <= 1)
  if (r2_vals$x[1L] <= 1e-6) expect_equal(r2_vals$density[1L], 0.0)

  # Bayesian Q-Q plot has CrI error bars (`rule`) + `jasp_select`
  bqq_pl <- Filter(function(n) identical(n$id, "plots/qq"), all_plots)[[1L]]
  bqq_marks <- vapply(bqq_pl$spec$layer, function(l) if (is.list(l$mark)) l$mark$type else as.character(l$mark), character(1L))
  expect_true(all(c("rule", "line", "circle") %in% bqq_marks))
  expect_true(grepl("jasp_select", jsonlite::toJSON(bqq_pl$spec, auto_unbox = TRUE), fixed = TRUE))

  # 4. [Anova-R-P0-4, P0-5b, P1-5b] RM Bayesian under nullModelTop + D11 encoded names:
  #    zero subject-* leakage, all fixed effects preserved, subject-level between-subject post-hoc
  enc_rm_df <- data.frame(
    `Time 1` = df_rm$M1,
    `Time 2` = df_rm$M2,
    `Time 3` = df_rm$M3,
    `Arm (α/β)` = df_rm$arm,
    `Baseline [μ]` = df_rm$baseline,
    check.names = FALSE, stringsAsFactors = FALSE
  )
  enc_rm <- jaspNg::jasp_make_encoded_dataset(enc_rm_df, file.path(td, "enc_rm"))
  tk <- enc_rm$display_to_token

  res_brm <- jaspNg::jasp_test_run(jaspAnovaNg::AnovaRepeatedMeasuresBayesian, enc_rm$dataset, list(
    repeatedMeasuresFactors = list(list(name = "Session", levels = list("M1", "M2", "M3"))),
    repeatedMeasuresCells = list(tk[["Time 1"]], tk[["Time 2"]], tk[["Time 3"]]),
    betweenSubjectFactors = list(tk[["Arm (α/β)"]]),
    covariates = list(tk[["Baseline [μ]"]]),
    modelTerms = list(
      list(components = list("Session")),
      list(components = list(tk[["Arm (α/β)"]])),
      list(components = list(tk[["Baseline [μ]"]]))
    ),
    bayesFactorOrder = "nullModelTop",
    bayesFactorType = "BF10",
    samplingMethodNumericAccuracy = "manual",
    samplesNumericAccuracy = 500L,
    samplingMethodMCMC = "manual",
    samplesMCMC = 400L,
    setSeed = TRUE,
    seed = 1L,
    posteriorEstimates = TRUE,
    criTable = TRUE,
    qqPlot = TRUE,
    postHocTerms = list("Session", tk[["Arm (α/β)"]])
  ))
  jaspNg::expect_valid_document(res_brm$document)
  jaspNg::expect_no_leaked_tokens(res_brm$document, check_ids = TRUE)

  brm_pe <- res_brm$table("posterior_estimates")
  brm_vars <- vapply(brm_pe$rows, `[[`, character(1L), "variable")
  expect_false(any(grepl("subject", brm_vars, ignore.case = TRUE)))
  expect_equal(length(brm_pe$rows), 7L)
  expect_identical(unique(brm_vars), c("Intercept", "Session", "Arm (\u03B1/\u03B2)", "Baseline [\u03BC]"))

  # Subject-level between-subject post-hoc (exact match to ttestBF on subject means, NOT pseudoreplicated!)
  subj_means <- rowMeans(df_rm[, c("M1", "M2", "M3")])
  bf_subj_true <- exp(as.numeric(BayesFactor::ttestBF(
    x = subj_means[df_rm$arm == "Sham"],
    y = subj_means[df_rm$arm == "Active"],
    paired = FALSE, rscale = 1 / sqrt(2)
  )@bayesFactor[1L, "bf"]))
  brm_ph_arm <- res_brm$table("posthoc/BSF1")$rows[[1L]]
  expect_identical(brm_ph_arm$group_a, "Sham")
  expect_identical(brm_ph_arm$group_b, "Active")
  expect_equal(brm_ph_arm$bf, bf_subj_true, tolerance = 1e-6)

  brm_qq <- Filter(function(n) identical(n$type, "plot") && identical(n$id, "plots/qq"), res_brm$document$nodes)[[1L]]
  expect_true(grepl("jasp_select", jsonlite::toJSON(brm_qq$spec, auto_unbox = TRUE), fixed = TRUE))
})

test_that("Consolidated jaspNg/jaspBayesNg APIs: opt_ci, opt_proportion, and opt_terms data.frame/nuisance", {
  set.seed(202)
  df <- data.frame(
    y  = c(rnorm(12, 10, 1.5), rnorm(12, 12, 1.5), rnorm(12, 11, 1.5), rnorm(12, 14, 1.5)),
    f1 = factor(rep(c("Low", "High"), each = 24L)),
    f2 = factor(rep(rep(c("Ctrl", "Trt"), each = 12L), times = 2L))
  )

  # opt_ci() accepts 0.90, 90, and "90%" identically on Anova post-hoc CI
  ph_lo <- vapply(list(0.90, 90, "90%"), function(lv) {
    r <- jaspNg::jasp_test_run(
      jaspAnovaNg::Anova, df,
      list(
        dependent = "y",
        fixedFactors = list("f1"),
        modelTerms = data.frame(components = I(list("f1")), stringsAsFactors = FALSE),
        postHocTerms = list("f1"),
        postHocCi = TRUE,
        postHocCiLevel = lv
      )
    )
    jaspNg::expect_valid_document(r$document)
    as.numeric(r$table("posthoc/f1")$rows[[1L]]$ci_lo)
  }, numeric(1L))
  expect_equal(ph_lo, rep(ph_lo[[1L]], 3L), tolerance = 1e-12)

  # opt_terms(include_nuisance = TRUE) + opt_proportion("50%") on AnovaBayesian
  mt_df <- data.frame(
    components = I(list("f1", "f2")),
    isNuisance = c(TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  r_ba <- jaspNg::jasp_test_run(
    jaspAnovaNg::AnovaBayesian, df,
    list(
      dependent = "y",
      fixedFactors = list("f1", "f2"),
      modelTerms = mt_df,
      modelPrior = "betaBinomial",
      inclusionProbability = "50%",
      samplingMethodNumericAccuracy = "manual",
      samplesNumericAccuracy = 300L,
      setSeed = TRUE,
      seed = 1L
    )
  )
  jaspNg::expect_valid_document(r_ba$document)
  mc_rows <- r_ba$table("model_comparison")$rows
  expect_equal(length(mc_rows), 2L)
  p_m_data <- vapply(mc_rows, function(row) as.numeric(row$p_m_data), numeric(1L))
  expect_equal(sum(p_m_data), 1.0, tolerance = 1e-6)
  expect_true(any(grepl("Null model \\(incl\\. f1\\)", vapply(mc_rows, `[[`, character(1L), "model"))))
})

test_that("Seeded 2-level AnovaBayesian computes true joint Gelman R^2 without Classic 0.99 seed-reset collapse", {
  set.seed(605L)
  df <- data.frame(
    y = c(stats::rnorm(24L, 98.5, 11.8), stats::rnorm(24L, 111.7, 11.8)),
    arm = factor(rep(c("Zebra", "Alpha"), each = 24L), levels = c("Zebra", "Alpha"))
  )
  res <- jaspNg::jasp_test_run(
    jaspAnovaNg::AnovaBayesian, df,
    list(
      dependent = "y",
      fixedFactors = list("arm"),
      modelTerms = list(list(components = list("arm"), isNuisance = FALSE)),
      criTable = TRUE,
      rsqPlot = TRUE,
      samplingMethodNumericAccuracy = "manual",
      samplesNumericAccuracy = 1000L,
      samplingMethodMCMC = "manual",
      samplesMCMC = 400L,
      setSeed = TRUE,
      seed = 605L
    ),
    encoded = TRUE
  )
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)

  r2_row <- res$table("posterior_rsq")$rows[[1L]]
  expect_true(r2_row$ci_lo < r2_row$mean && r2_row$mean < r2_row$ci_hi)
  # Classic 0.99 collapsed CrI width to ~0.004 via repeated .setSeedJASP inside loop; true width > 0.15
  expect_gt(r2_row$ci_hi - r2_row$ci_lo, 0.15)

  r2_plot <- res$plot("plots/rsq")
  dens_df <- r2_plot$spec$layer[[1L]]$data$values
  peak_d <- max(dens_df$density)
  expect_true(peak_d > 1.5 && peak_d < 15.0)
  if (dens_df$x[1L] <= 1e-6) {
    expect_equal(dens_df$density[1L], 0.0)
  }
})

test_that("Wave 7: RM ANOVA descriptives plot uses Cousineau-Morey within-subject CI matching Classic", {
  set.seed(701L)
  n_s <- 24L
  subj_eff <- stats::rnorm(n_s, 30.0, 5.0)
  df_rm <- data.frame(
    cA_t1 = subj_eff + stats::rnorm(n_s, 0.0, 0.8),
    cA_t2 = subj_eff + 1.5 + stats::rnorm(n_s, 0.0, 0.8),
    cB_t1 = subj_eff + 1.2 + stats::rnorm(n_s, 0.0, 0.8),
    cB_t2 = subj_eff + 6.0 + stats::rnorm(n_s, 0.0, 0.8)
  )
  base_opts <- list(
    repeatedMeasuresFactors = list(
      list(name = "Condition", levels = list("CondA", "CondB")),
      list(name = "Time", levels = list("T1", "T2"))
    ),
    repeatedMeasuresCells = list("cA_t1", "cA_t2", "cB_t1", "cB_t2"),
    withinModelTerms = list(
      list(components = list("Condition")),
      list(components = list("Time")),
      list(components = list("Condition", "Time"))
    ),
    descriptivePlotHorizontalAxis = "Time",
    descriptivePlotSeparateLines = "Condition",
    descriptivePlotErrorBar = TRUE
  )
  r_norm <- jaspNg::jasp_test_run(jaspAnovaNg::AnovaRepeatedMeasures, df_rm,
                                  c(base_opts, list(normalizeErrorBarsDescriptives = TRUE)))
  r_raw  <- jaspNg::jasp_test_run(jaspAnovaNg::AnovaRepeatedMeasures, df_rm,
                                  c(base_opts, list(normalizeErrorBarsDescriptives = FALSE)))
  d_norm <- r_norm$plot("plots/descriptives")$spec$layer[[1L]]$data$values
  d_raw  <- r_raw$plot("plots/descriptives")$spec$layer[[1L]]$data$values
  expect_equal(d_norm$estimate, d_raw$estimate, tolerance = 1e-12)
  hw_norm <- 0.5 * (d_norm$ci_hi - d_norm$ci_lo)
  hw_raw  <- 0.5 * (d_raw$ci_hi - d_raw$ci_lo)
  expect_lt(max(hw_norm), 0.35 * min(hw_raw))
})
