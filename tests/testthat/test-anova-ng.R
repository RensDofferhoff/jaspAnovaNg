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
  jaspNg::expect_no_leaked_tokens(out_enc$document)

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
