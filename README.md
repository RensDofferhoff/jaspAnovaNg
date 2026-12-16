# jaspAnovaNg

Prototype port of **all 7 analyses** of Classic `jaspAnova` to the NEO JASP R Next-Generation SDK ([`RensDofferhoff/jaspNg`](https://github.com/RensDofferhoff/jaspNg) + [`RensDofferhoff/jaspGraphsNg`](https://github.com/RensDofferhoff/jaspGraphsNg)).

## Analyses Included
- **Classical:**
  - `Anova` & `Ancova` (`R/anova_ancova.R`) — Type I/II/III SS (`car::Anova`), WLS weights, effect sizes ($\eta^2$, partial $\eta^2$, $\omega^2$, partial $\omega^2$, general $\eta^2$), Vovk-Sellke MPR, Levene's homogeneity test, Welch & Brown-Forsythe corrections, Contrasts (deviation / simple / difference / Helmert / repeated / polynomial), Post Hoc Comparisons (`emmeans` with Tukey / Scheffé / Bonferroni / Holm / Šidák / FDR, Games-Howell, Dunnett), Marginal Means, Simple Main Effects, Kruskal-Wallis & Dunn's tests, residual/prediction output columns, and Descriptives / Bar / Raincloud / Q-Q plots (with Separate Lines & Separate Plots).
  - `AnovaRepeatedMeasures` (`R/rm_anova.R`) — Mixed within/between designs (`afex::aov_car`), Sphericity (Mauchly's $W$, Greenhouse-Geisser, Huynh-Feldt, Lower-Bound), Levene's test per cell, Post Hoc, Contrasts, Marginal Means, Simple Main Effects, Friedman & Conover tests, and plots.
  - `Manova` (`R/manova.R`) — Pillai, Wilks, Hotelling-Lawley, Roy multivariate tests, univariate follow-up ANOVAs, Box's M test, and Multivariate Shapiro-Wilk test.
- **Bayesian:**
  - `AnovaBayesian`, `AncovaBayesian`, `AnovaRepeatedMeasuresBayesian` (`R/bayesian_core.R`, `R/bayesian.R`) — `BayesFactor::lmBF` per-model evaluation with **per-model CAS caching** (toggling `BF10`/`BF01`, model prior, or matched-vs-all-models reuses cached models in ~60 ms), Model Comparison, Analysis of Effects (`P(incl)`, `P(incl|data)`, `BF_incl`), Posterior Estimates & CrI, Model-Averaged Posterior & $R^2$ plots, Post Hoc with Westfall multiplicity correction, Descriptives / Bar / Raincloud / Q-Q plots.

## Verification
- Wired 1:1 to all 7 upstream `jaspAnova` QML forms (`inst/qml/`, verified with 0 warnings via `jaspNg::jasp_check()`).
- Verified against a 10-case Classic JASP MCP oracle fixture (`tests/testthat/fixtures/classic_anova_oracle.json`, **566/566** `testthat` assertions passing) and live sandboxed `jasp-orchestrator` E2E.

## Installation & Testing

```r
remotes::install_github("RensDofferhoff/jaspNg")
remotes::install_github("RensDofferhoff/jaspGraphsNg")
remotes::install_github("RensDofferhoff/jaspAnovaNg")

# Run full test suite (includes strict QML check + 10-case Classic parity oracle)
testthat::test_local(".")
```
