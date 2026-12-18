# Shared helpers for all 7 analyses in `jaspAnovaNg` (Classical + Bayesian).

.norm_ci_a <- function(v) {
  v <- as.numeric(v)[1L]
  if (is.finite(v) && v > 1.0 && v < 100.0) v / 100.0 else v
}

.vovk_sellke_mpr_a <- function(p) {
  if (!is.finite(p) || p < 0) return(NA_real_)
  if (p == 0) return(Inf)
  if (p >= exp(-1)) return(1.0)
  1.0 / (-exp(1) * p * log(p))
}

.make_fn_a <- function(texts) {
  if (is.null(texts) || length(texts) == 0L) return(NULL)
  texts <- as.character(unlist(texts, use.names = FALSE))
  texts <- texts[nzchar(texts)]
  if (length(texts) == 0L) return(NULL)
  lapply(seq_along(texts), function(i) jaspNg::jasp_footnote(paste0("fn", i), texts[i]))
}

.unwrap_val <- function(x) {
  if (is.list(x) && !is.null(names(x)) && "value" %in% names(x)) x$value else x
}

#' Normalize JASP `modelTerms` / `withinModelTerms` / `marginalMeanTerms` / `postHocTerms` into
#' a list of character vectors of component names (plus optional `isNuisance` flag).
.parse_model_terms <- function(raw, default_factors = character(0), default_covs = character(0),
                               include_interactions = TRUE) {
  val <- .unwrap_val(raw)
  out <- list()
  if (is.list(val) && length(val) > 0L) {
    for (item in val) {
      if (is.list(item) && !is.null(names(item)) && "components" %in% names(item)) {
        comps <- as.character(unlist(item$components, use.names = FALSE))
        comps <- comps[nzchar(comps)]
        if (length(comps) > 0L) {
          out[[length(out) + 1L]] <- list(
            components = comps,
            is_nuisance = isTRUE(item$isNuisance)
          )
        }
      } else {
        comps <- as.character(unlist(.unwrap_val(item), use.names = FALSE))
        comps <- comps[nzchar(comps)]
        if (length(comps) > 0L) {
          out[[length(out) + 1L]] <- list(components = comps, is_nuisance = FALSE)
        }
      }
    }
  } else if (is.character(val) && length(val) > 0L) {
    for (nm in val[nzchar(val)]) {
      out[[length(out) + 1L]] <- list(components = nm, is_nuisance = FALSE)
    }
  }
  if (length(out) > 0L) return(out)

  # Default factorial expansion for fixed factors + additive covariates
  facs <- default_factors[nzchar(default_factors)]
  covs <- default_covs[nzchar(default_covs)]
  if (length(facs) > 0L) {
    max_ord <- if (isTRUE(include_interactions)) length(facs) else 1L
    for (k in seq_len(max_ord)) {
      cm <- utils::combn(facs, k, simplify = FALSE)
      for (cvec in cm) {
        out[[length(out) + 1L]] <- list(components = cvec, is_nuisance = FALSE)
      }
    }
  }
  for (cv in covs) {
    out[[length(out) + 1L]] <- list(components = cv, is_nuisance = FALSE)
  }
  out
}

.parse_term_list <- function(raw) {
  val <- .unwrap_val(raw)
  out <- list()
  if (is.character(val)) {
    for (s in val[nzchar(val)]) out[[length(out) + 1L]] <- s
    return(out)
  }
  if (is.list(val)) {
    for (el in val) {
      if (is.list(el) && !is.null(names(el)) && "components" %in% names(el)) {
        v <- as.character(unlist(el$components, use.names = FALSE))
      } else {
        v <- as.character(unlist(.unwrap_val(el), use.names = FALSE))
      }
      v <- v[nzchar(v)]
      if (length(v) > 0L) out[[length(out) + 1L]] <- v
    }
  }
  out
}

.parse_contrasts <- function(raw) {
  val <- .unwrap_val(raw)
  out <- list()
  if (!is.list(val) || length(val) == 0L) return(out)
  for (el in val) {
    if (!is.list(el)) next
    v <- as.character(el$variable %||% "")[1L]
    ct <- as.character(el$contrast %||% "none")[1L]
    if (nzchar(v) && !identical(ct, "none")) {
      out[[length(out) + 1L]] <- list(variable = v, contrast = ct)
    }
  }
  out
}

.parse_rm_factors <- function(raw) {
  val <- .unwrap_val(raw)
  out <- list()
  if (!is.list(val) || length(val) == 0L) return(out)
  for (el in val) {
    if (!is.list(el)) next
    nm <- as.character(el$name %||% "")[1L]
    lvls <- as.character(unlist(el$levels, use.names = FALSE))
    lvls <- lvls[nzchar(lvls)]
    if (nzchar(nm) && length(lvls) >= 2L) {
      out[[length(out) + 1L]] <- list(name = nm, levels = lvls)
    }
  }
  out
}

.parse_rm_cells <- function(raw) {
  val <- .unwrap_val(raw)
  as.character(unlist(val, use.names = FALSE))
}

.bt <- function(x) paste0("`", gsub("`", "", x, fixed = TRUE), "`")

.term_formula_str <- function(comps) {
  paste(vapply(comps, .bt, character(1L)), collapse = ":")
}

.term_display_str <- function(comps, data = NULL) {
  lbls <- if (!is.null(data)) {
    vapply(comps, function(c) tryCatch(data$display_name(c), error = function(e) c), character(1L))
  } else {
    comps
  }
  paste(lbls, collapse = " \u273B ")
}

.term_key_canon <- function(term_str) {
  parts <- strsplit(gsub("`", "", term_str, fixed = TRUE), ":", fixed = TRUE)[[1L]]
  paste(sort(trimws(parts)), collapse = ":")
}

.descriptives_grouped_df <- function(y, fac_df, ci_level = 0.95) {
  if (ncol(fac_df) == 0L) {
    ok <- is.finite(y); y <- y[ok]; n <- length(y)
    m <- mean(y); s <- stats::sd(y); se <- s / sqrt(n)
    tc <- if (n > 1L) stats::qt(0.5 + 0.5 * ci_level, df = n - 1L) else NA_real_
    return(list(list(
      n = n, mean = m, sd = s, se = se,
      cv = if (is.finite(m) && m != 0) s / m else NA_real_,
      ci_lo = m - tc * se, ci_hi = m + tc * se
    )))
  }
  fnames <- names(fac_df)
  lvls_list <- lapply(fnames, function(fn) levels(as.factor(fac_df[[fn]])))
  names(lvls_list) <- fnames
  # Preserve Classic JASP ordering (first factor varies slowest)
  grid <- do.call(expand.grid, c(rev(lvls_list), list(stringsAsFactors = FALSE)))
  grid <- grid[, rev(seq_len(ncol(grid))), drop = FALSE]
  names(grid) <- fnames

  rows <- list()
  for (r in seq_len(nrow(grid))) {
    mask <- rep(TRUE, length(y))
    row_obj <- list()
    for (fn in fnames) {
      lv <- as.character(grid[[fn]][r])
      mask <- mask & (as.character(fac_df[[fn]]) == lv)
      row_obj[[fn]] <- lv
    }
    sub_y <- y[mask & is.finite(y)]
    n <- length(sub_y)
    if (n == 0L) next
    m <- mean(sub_y)
    s <- if (n > 1L) stats::sd(sub_y) else NA_real_
    se <- if (n > 1L) s / sqrt(n) else NA_real_
    tc <- if (n > 1L) stats::qt(0.5 + 0.5 * ci_level, df = n - 1L) else NA_real_
    row_obj$n <- as.integer(n)
    row_obj$mean <- as.numeric(m)
    row_obj$sd <- as.numeric(s)
    row_obj$se <- as.numeric(se)
    row_obj$cv <- if (is.finite(m) && m != 0 && is.finite(s)) as.numeric(s / m) else NA_real_
    row_obj$ci_lo <- if (is.finite(tc)) as.numeric(m - tc * se) else NA_real_
    row_obj$ci_hi <- if (is.finite(tc)) as.numeric(m + tc * se) else NA_real_
    rows[[length(rows) + 1L]] <- row_obj
  }
  rows
}

.emmeans_grid_labels <- function(em, vars) {
  g <- em@grid
  vapply(seq_len(nrow(g)), function(r) {
    vals <- vapply(vars, function(v) as.character(g[[v]][r]), character(1L))
    paste(vals, collapse = ", ")
  }, character(1L))
}

#' Extract clean `(contrast_a, contrast_b)` labels from `emmeans::contrast(em, "pairwise")`
#' directly via `em@grid` + `coef(pw)` — completely avoiding `emmeans`'s numeric-level
#' column-name prefixing (which otherwise leaks `jasp_enc_hex_*0` tokens!).
.emmeans_pairwise_labels <- function(em, pw, vars) {
  grid_lbls <- .emmeans_grid_labels(em, vars)
  cmat <- tryCatch(as.data.frame(stats::coef(pw)), error = function(e) NULL)
  n_pairs <- nrow(as.data.frame(summary(pw)))
  out_a <- character(n_pairs)
  out_b <- character(n_pairs)
  if (!is.null(cmat) && ncol(cmat) >= length(vars) + n_pairs) {
    coef_cols <- cmat[, seq.int(ncol(cmat) - n_pairs + 1L, ncol(cmat)), drop = FALSE]
    for (r in seq_len(n_pairs)) {
      w <- as.numeric(coef_cols[[r]])
      ia <- which(w > 0)[1L]
      ib <- which(w < 0)[1L]
      out_a[r] <- if (!is.na(ia) && ia <= length(grid_lbls)) grid_lbls[ia] else ""
      out_b[r] <- if (!is.na(ib) && ib <= length(grid_lbls)) grid_lbls[ib] else ""
    }
    return(list(a = out_a, b = out_b))
  }
  # Lexicographic fallback matching emmeans pairwise ordering
  k <- 0L
  m <- length(grid_lbls)
  for (i in seq_len(m - 1L)) {
    for (j in (i + 1L):m) {
      k <- k + 1L
      if (k <= n_pairs) { out_a[k] <- grid_lbls[i]; out_b[k] <- grid_lbls[j] }
    }
  }
  list(a = out_a, b = out_b)
}

#' Extract clean comparison strings (`"lvl_i - lvl_1"`) from Dunnett `trt.vs.ctrl` contrast.
.emmeans_dunnett_labels <- function(em, dn, vars) {
  grid_lbls <- .emmeans_grid_labels(em, vars)
  n_cmp <- nrow(as.data.frame(summary(dn)))
  cmat <- tryCatch(as.data.frame(stats::coef(dn)), error = function(e) NULL)
  if (!is.null(cmat) && ncol(cmat) >= length(vars) + n_cmp) {
    coef_cols <- cmat[, seq.int(ncol(cmat) - n_cmp + 1L, ncol(cmat)), drop = FALSE]
    return(vapply(seq_len(n_cmp), function(r) {
      w <- as.numeric(coef_cols[[r]])
      ia <- which(w > 0)[1L]; ib <- which(w < 0)[1L]
      if (!is.na(ia) && !is.na(ib)) paste(grid_lbls[ia], "-", grid_lbls[ib]) else ""
    }, character(1L)))
  }
  if (length(grid_lbls) >= n_cmp + 1L) {
    return(paste(grid_lbls[seq.int(2L, n_cmp + 1L)], "-", grid_lbls[1L]))
  }
  as.character(as.data.frame(summary(dn))$contrast)
}

.emit_anova_common_plots <- function(report, y, fac_df, rids, y_label, data,
                                     desc_x = NULL, desc_lines = NULL, desc_sep = NULL,
                                     desc_ci = TRUE, desc_err_type = "ci", desc_ci_lvl = 0.95,
                                     bar_x = NULL, bar_sep = NULL, bar_err = FALSE, bar_err_type = "ci", bar_ci_lvl = 0.95, bar_zero = TRUE,
                                     rc_x = NULL, rc_sep = NULL, rc_horiz = FALSE, rc_y_label = NULL,
                                     qq_plot = FALSE, resid_vec = NULL, qq_ci_lvl = NULL) {
  disp <- function(nm) tryCatch(data$display_name(nm), error = function(e) nm)
  clean_id <- function(s) gsub("[^A-Za-z0-9_]+", "_", as.character(s))

  # Helper to slice data by an optional separate-plots factor
  make_slices <- function(sep_col, exclude_cols) {
    if (!is.null(sep_col) && nzchar(sep_col) && (sep_col %in% names(fac_df)) && !(sep_col %in% exclude_cols)) {
      lvls <- levels(as.factor(fac_df[[sep_col]]))
      sep_lbl <- disp(sep_col)
      lapply(seq_along(lvls), function(i) {
        lv <- lvls[i]
        m <- as.character(fac_df[[sep_col]]) == lv
        list(
          suffix = paste0("_", i, "_", clean_id(lv)),
          title_suffix = sprintf(" (%s: %s)", sep_lbl, lv),
          mask = m
        )
      })
    } else {
      list(list(suffix = "", title_suffix = "", mask = rep(TRUE, length(y))))
    }
  }

  # 1. Descriptives plot(s)
  if (!is.null(desc_x) && nzchar(desc_x) && desc_x %in% names(fac_df)) {
    has_lines <- !is.null(desc_lines) && nzchar(desc_lines) && desc_lines %in% names(fac_df) && !identical(desc_lines, desc_x)
    use_facs <- if (has_lines) c(desc_x, desc_lines) else desc_x
    slices <- make_slices(desc_sep, use_facs)
    err_lbl <- if (identical(desc_err_type, "se")) "SE" else sprintf("%d%% CI", as.integer(round(desc_ci_lvl * 100)))

    for (sl in slices) {
      y_sub <- y[sl$mask]
      f_sub <- fac_df[sl$mask, use_facs, drop = FALSE]
      rows <- .descriptives_grouped_df(y_sub, f_sub, ci_level = desc_ci_lvl)
      if (length(rows) == 0L) next
      if (!has_lines) {
        grps <- vapply(rows, function(r) as.character(r[[desc_x]]), character(1L))
        est  <- vapply(rows, `[[`, numeric(1L), "mean")
        hw   <- if (identical(desc_err_type, "se")) vapply(rows, `[[`, numeric(1L), "se")
                else est - vapply(rows, `[[`, numeric(1L), "ci_lo")
        hw[!is.finite(hw)] <- 0
        lo <- if (isTRUE(desc_ci)) est - hw else est
        hi <- if (isTRUE(desc_ci)) est + hw else est
        spec <- jaspGraphsNg::jg_descriptives_interval(
          groups = grps, estimates = est, ci_lower = lo, ci_upper = hi,
          group_label = disp(desc_x), value_label = y_label,
          interval_label = if (isTRUE(desc_ci)) err_lbl else ""
        )
        p_w <- 460L
      } else {
        pdf <- data.frame(
          x     = vapply(rows, function(r) as.character(r[[desc_x]]), character(1L)),
          line  = vapply(rows, function(r) as.character(r[[desc_lines]]), character(1L)),
          mean  = vapply(rows, `[[`, numeric(1L), "mean"),
          lo    = vapply(rows, function(r) {
            v <- if (identical(desc_err_type, "se")) r$mean - r$se else r$ci_lo
            if (is.finite(v)) v else r$mean
          }, numeric(1L)),
          hi    = vapply(rows, function(r) {
            v <- if (identical(desc_err_type, "se")) r$mean + r$se else r$ci_hi
            if (is.finite(v)) v else r$mean
          }, numeric(1L)),
          stringsAsFactors = FALSE
        )
        x_ord <- levels(as.factor(fac_df[[desc_x]]))
        l_ord <- levels(as.factor(fac_df[[desc_lines]]))
        l_lbl <- disp(desc_lines)
        x_lbl <- disp(desc_x)
        y_title <- if (isTRUE(desc_ci)) sprintf("%s (%s)", y_label, err_lbl) else y_label
        x_enc <- jaspGraphsNg::vl_n("x", title = x_lbl, sort = x_ord)
        col_enc <- jaspGraphsNg::vl_n("line", title = l_lbl, sort = l_ord, legend = jaspGraphsNg::vl_legend(title = l_lbl))
        y_scale <- jaspGraphsNg::vl_scale(zero = FALSE)

        layers <- list()
        if (isTRUE(desc_ci)) {
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
            jaspGraphsNg::vl_mark_rule(strokeWidth = 1.5) |>
            jaspGraphsNg::vl_encode(
              x     = x_enc,
              y     = jaspGraphsNg::vl_q("lo", title = y_title, scale = y_scale),
              y2    = jaspGraphsNg::vl_field("hi"),
              color = col_enc
            )
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
            jaspGraphsNg::vl_mark_tick(thickness = 1.5, size = 10, orient = "horizontal") |>
            jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("lo", title = y_title, scale = y_scale), color = col_enc)
          layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
            jaspGraphsNg::vl_mark_tick(thickness = 1.5, size = 10, orient = "horizontal") |>
            jaspGraphsNg::vl_encode(x = x_enc, y = jaspGraphsNg::vl_q("hi", title = y_title, scale = y_scale), color = col_enc)
        }
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
          jaspGraphsNg::vl_mark_line(strokeWidth = 2.0) |>
          jaspGraphsNg::vl_encode(
            x     = x_enc,
            y     = jaspGraphsNg::vl_q("mean", title = y_title, scale = y_scale),
            color = col_enc
          )
        layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(pdf) |>
          jaspGraphsNg::vl_mark_point(filled = TRUE, size = 70) |>
          jaspGraphsNg::vl_encode(
            x     = x_enc,
            y     = jaspGraphsNg::vl_q("mean", title = y_title, scale = y_scale),
            color = col_enc,
            tooltip = list(
              jaspGraphsNg::vl_tooltip("x:N", title = x_lbl),
              jaspGraphsNg::vl_tooltip("line:N", title = l_lbl),
              jaspGraphsNg::vl_tooltip("mean:Q", format = ".3f", title = "Mean"),
              jaspGraphsNg::vl_tooltip("lo:Q", format = ".3f", title = paste(err_lbl, "Lower")),
              jaspGraphsNg::vl_tooltip("hi:Q", format = ".3f", title = paste(err_lbl, "Upper"))
            )
          )
        spec <- jaspGraphsNg::vl_layer(layers) |>
          jaspGraphsNg::vl_resolve_scale(color = "shared") |>
          jaspGraphsNg::vl_resolve_legend(color = "shared") |>
          jaspGraphsNg::vl_properties(width = 440L, height = 300L)
        p_w <- 540L
      }
      report$plot(
        paste0("plots/descriptives", sl$suffix),
        sprintf("Descriptives Plot \u2014 %s%s", y_label, sl$title_suffix),
        spec,
        width = p_w, height = 320L
      )
    }
  }

  # 2. Bar plot(s)
  if (!is.null(bar_x) && nzchar(bar_x) && bar_x %in% names(fac_df)) {
    slices <- make_slices(bar_sep, bar_x)
    for (sl in slices) {
      rows <- .descriptives_grouped_df(y[sl$mask], fac_df[sl$mask, bar_x, drop = FALSE], ci_level = bar_ci_lvl)
      if (length(rows) == 0L) next
      grps <- vapply(rows, function(r) as.character(r[[bar_x]]), character(1L))
      est  <- vapply(rows, `[[`, numeric(1L), "mean")
      lo <- if (isTRUE(bar_err)) {
        if (identical(bar_err_type, "se")) est - vapply(rows, `[[`, numeric(1L), "se")
        else vapply(rows, `[[`, numeric(1L), "ci_lo")
      } else NULL
      hi <- if (isTRUE(bar_err)) {
        if (identical(bar_err_type, "se")) est + vapply(rows, `[[`, numeric(1L), "se")
        else vapply(rows, `[[`, numeric(1L), "ci_hi")
      } else NULL
      bar_int_lbl <- if (isTRUE(bar_err)) {
        if (identical(bar_err_type, "se")) "\u00B1 1 SE"
        else sprintf("%d%% CI", as.integer(round(bar_ci_lvl * 100)))
      } else ""
      spec <- jaspGraphsNg::jg_bar_plot(
        groups = grps, estimates = est, ci_lower = lo, ci_upper = hi,
        group_label = disp(bar_x), value_label = y_label,
        interval_label = bar_int_lbl,
        fix_zero = isTRUE(bar_zero)
      )
      report$plot(
        paste0("plots/bar", sl$suffix),
        sprintf("Bar Plot \u2014 %s%s", y_label, sl$title_suffix),
        spec,
        width = 460L, height = 320L
      )
    }
  }

  # 3. Raincloud plot(s)
  if (!is.null(rc_x) && nzchar(rc_x) && rc_x %in% names(fac_df)) {
    slices <- make_slices(rc_sep, rc_x)
    rc_ylbl <- if (!is.null(rc_y_label) && nzchar(rc_y_label)) rc_y_label else y_label
    for (sl in slices) {
      if (sum(sl$mask) < 2L) next
      spec <- jaspGraphsNg::jg_raincloud(
        groups      = as.character(fac_df[[rc_x]][sl$mask]),
        values      = as.numeric(y[sl$mask]),
        row_ids     = if (!is.null(rids)) as.integer(rids[sl$mask]) else NULL,
        group_label = disp(rc_x),
        value_label = rc_ylbl,
        horizontal  = isTRUE(rc_horiz),
        selectable  = !is.null(rids)
      )
      report$plot(
        paste0("plots/raincloud", sl$suffix),
        sprintf("Raincloud Plot \u2014 %s%s", rc_ylbl, sl$title_suffix),
        spec,
        width = 480L, height = 340L
      )
    }
  }

  # 4. Q-Q plot of residuals
  if (isTRUE(qq_plot) && !is.null(resid_vec) && length(resid_vec) >= 3L && stats::sd(resid_vec, na.rm = TRUE) > 0) {
    spec <- jaspGraphsNg::jg_qq_plot(
      residuals = as.numeric(resid_vec),
      row_ids   = if (!is.null(rids) && length(rids) == length(resid_vec)) as.integer(rids) else NULL,
      y_label   = "Standardized Residuals",
      ci_level  = qq_ci_lvl,
      selectable = !is.null(rids) && length(rids) == length(resid_vec)
    )
    report$plot("plots/qq", "Q-Q Plot of Residuals", spec, width = 440L, height = 320L)
  }
}

#' Bayesian Q-Q plot with posterior predictive residual credible interval bars + `jasp_select`.
.anova_qq_cri_plot <- function(residuals, lower = NULL, upper = NULL, row_ids = NULL,
                               y_label = "Standardized Residuals", ci_level = 0.95,
                               width = 440L, height = 320L) {
  if (is.null(lower) || is.null(upper) || length(lower) != length(residuals) || length(upper) != length(residuals)) {
    return(jaspGraphsNg::jg_qq_plot(
      residuals  = as.numeric(residuals),
      row_ids    = if (!is.null(row_ids) && length(row_ids) == length(residuals)) as.integer(row_ids) else NULL,
      y_label    = y_label,
      selectable = !is.null(row_ids) && length(row_ids) == length(residuals),
      width      = as.integer(width),
      height     = as.integer(height)
    ))
  }
  vals <- as.numeric(residuals)
  lo_a <- as.numeric(lower)
  hi_a <- as.numeric(upper)
  has_rids <- !is.null(row_ids) && length(row_ids) == length(vals)
  rids <- if (has_rids) as.integer(row_ids) else seq.int(0L, length.out = length(vals))
  ok <- is.finite(vals) & is.finite(lo_a) & is.finite(hi_a)
  vals <- vals[ok]; lo_a <- lo_a[ok]; hi_a <- hi_a[ok]; rids <- rids[ok]
  n <- length(vals)
  if (n < 2L) {
    return(jaspGraphsNg::jg_qq_plot(
      residuals = as.numeric(residuals),
      row_ids   = if (has_rids) as.integer(row_ids) else NULL,
      y_label   = y_label, selectable = has_rids,
      width     = as.integer(width), height = as.integer(height)
    ))
  }
  ord <- order(vals)
  vals_s <- vals[ord]; lo_s <- lo_a[ord]; hi_s <- hi_a[ord]; rids_s <- rids[ord]
  a <- if (n <= 10L) 0.375 else 0.5
  probs <- (seq_len(n) - a) / (n + 1 - 2 * a)
  theo <- stats::qnorm(probs)

  q_theo <- stats::quantile(theo, probs = c(0.25, 0.75), names = FALSE)
  q_samp <- stats::quantile(vals_s, probs = c(0.25, 0.75), names = FALSE)
  slope <- if (abs(q_theo[2L] - q_theo[1L]) > 1e-12) (q_samp[2L] - q_samp[1L]) / (q_theo[2L] - q_theo[1L]) else 1.0
  intercept <- q_samp[1L] - slope * q_theo[1L]
  x_min <- min(theo); x_max <- max(theo)
  ref_df <- data.frame(x = c(x_min, x_max), y = c(intercept + slope * x_min, intercept + slope * x_max))

  ci_pct <- as.integer(round(ci_level * 100))
  pts_df <- data.frame(
    `_row_id`   = rids_s,
    theoretical = theo,
    sample      = vals_s,
    lower       = lo_s,
    upper       = hi_s,
    check.names = FALSE
  )
  x_sc <- jaspGraphsNg::vl_scale(zero = FALSE)
  y_sc <- jaspGraphsNg::vl_scale(zero = FALSE)

  err_bars <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_rule(color = "#94a3b8", strokeWidth = 1.0, opacity = 0.7, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x  = jaspGraphsNg::vl_q("theoretical", title = "Theoretical Quantiles", scale = x_sc),
      y  = jaspGraphsNg::vl_q("lower", title = y_label, scale = y_sc),
      y2 = jaspGraphsNg::vl_field("upper")
    )
  ref_line <- jaspGraphsNg::vl_chart(ref_df) |>
    jaspGraphsNg::vl_mark_line(color = "#8B0000", strokeWidth = 1.5, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = "Theoretical Quantiles", scale = x_sc),
      y = jaspGraphsNg::vl_q("y", title = y_label, scale = y_sc)
    )
  tooltips <- list(
    jaspGraphsNg::vl_tooltip("_row_id:Q", title = "Row"),
    jaspGraphsNg::vl_tooltip("theoretical:Q", format = ".3f", title = "Theoretical Quantiles"),
    jaspGraphsNg::vl_tooltip("sample:Q", format = ".3f", title = "Sample Quantiles"),
    jaspGraphsNg::vl_tooltip("lower:Q", format = ".3f", title = sprintf("Lower %d%% CrI", ci_pct)),
    jaspGraphsNg::vl_tooltip("upper:Q", format = ".3f", title = sprintf("Upper %d%% CrI", ci_pct))
  )
  pts <- jaspGraphsNg::vl_chart(pts_df) |>
    jaspGraphsNg::vl_mark_circle(color = "#1f77b4", stroke = "#0f172a", strokeWidth = 0.6, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x       = jaspGraphsNg::vl_q("theoretical", title = "Theoretical Quantiles", scale = x_sc),
      y       = jaspGraphsNg::vl_q("sample", title = y_label, scale = y_sc),
      opacity = jaspGraphsNg::vl_cond("jasp_select", 0.92, 0.25),
      size    = jaspGraphsNg::vl_cond("jasp_select", 55, 36),
      tooltip = tooltips
    ) |>
    jaspGraphsNg::vl_params(jaspGraphsNg::vl_select_points("jasp_select", fields = "_row_id", toggle = TRUE))

  jaspGraphsNg::vl_layer(list(err_bars, ref_line, pts)) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}
