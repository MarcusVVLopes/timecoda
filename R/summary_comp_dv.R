# Module 3: summarizing a comp_dv object.
#
# `summary.comp_dv()` returns a `summary_comp_dv` object with two tables: the
# type III test of each term (`omnibus`, computed at fit time) and each
# coefficient on each part against the geometric mean of the remaining parts
# (`per_part`); a multilevel fit adds the variance share of each level. The
# per-part rows are linear combinations of the pivot-1 fit's coefficients, so
# no model is refitted. Printing the object shows a text report; `pub_ready()`
# builds the two publication `gt` tables from it.

#' Summarize a composition-as-outcome model
#'
#' Tabulates the type III multivariate test of each covariate of a [comp_dv()]
#' fit and each coefficient on each part against the geometric mean of the
#' remaining parts, `sqrt((D - 1) / D) * log(x_part / g(x_rest))`. Printing the
#' result shows a text report, as with [summary.lm()], and [pub_ready()] builds
#' two publication `gt` tables from it.
#'
#' @details The coefficient of a covariate on a part is its coefficient on the
#'   first pivot coordinate when that part is the pivot. It is computed from
#'   the one fitted model by rotating its coefficients and their covariance to
#'   that basis, which gives the same estimate, standard error and p-value as a
#'   refit with the part as pivot. Intervals and p-values use the t
#'   distribution on the model's residual degrees of freedom, with no
#'   adjustment for multiple comparisons.
#'
#'   With `ratio = TRUE` an estimate and its limits are given as
#'   `exp(estimate / sqrt((D - 1) / D))`: the factor by which the ratio of the
#'   part to the geometric mean of the remaining parts is multiplied, per unit
#'   of a numeric covariate or against the reference level of a factor. The
#'   p-values do not change.
#'
#'   A factor covariate has one row per level other than its first, its
#'   reference level. The rows of an ordered factor are its polynomial
#'   contrasts (`.L`, `.Q`, ...), and those of the first factor of a model
#'   without an intercept are its levels' own values, with no reference level
#'   in either case. In a model with an interaction, the rows of a covariate
#'   that is part of the interaction give its effect where the other covariate
#'   is 0 or at its reference level, for a factor with treatment contrasts.
#'   The test of such a covariate in `omnibus` is read in the same way.
#'
#'   For a fit with `random`, the tests are joint Wald F tests and the
#'   intervals and p-values use the t distribution on the denominator degrees
#'   of freedom of \pkg{nlme} (see [comp_dv()]). The summary adds the share of
#'   the composition's total variance at each grouping level: the trace of the
#'   level's random-intercept covariance matrix over the sum of the traces of
#'   every level's matrix and of the residual matrix. A trace does not depend
#'   on the ILR basis, so neither do the shares.
#'
#' @param object A `comp_dv` object from [comp_dv()].
#' @param conf_level Confidence level of the intervals, a single number in
#'   (0, 1). Default `0.95`.
#' @param ratio Logical; if `TRUE`, give each estimate and its interval as the
#'   ratio reading described in Details. Default `FALSE`.
#' @param ... Unused; present for S3 consistency.
#'
#' @return An object of class `summary_comp_dv`, printed as a text report by
#'   [print.summary_comp_dv()] and passed to [pub_ready()] for the `gt` tables.
#'   A list with elements
#'   \describe{
#'     \item{`omnibus`}{one row per term, as stored by [comp_dv()]: `term`,
#'       `statistic` (Pillai's trace), `approx_F`, `num_df`, `den_df` and
#'       `p.value`; for a fit with `random`, `term`, `F`, `num_df`, `den_df`
#'       and `p.value`.}
#'     \item{`per_part`}{one row per coefficient (other than the intercept) and
#'       part: `term`, `level` (the factor level or contrast the coefficient
#'       belongs to, as `lm()` names it; `NA` for a numeric term), `part`,
#'       `label` (the part's display label), `estimate`, `conf.low`,
#'       `conf.high` and `p.value`.}
#'     \item{`reference`}{one row per factor covariate that has a reference
#'       level: `term` and `level`, that reference level.}
#'   }
#'   and the metadata `parts`, `labels`, `covariates`, `conf_level`, `ratio`,
#'   `scale` (`sqrt((D - 1) / D)`), `test` (`"Pillai"`, or `"Wald"` with
#'   `random`), `n`, `n_dropped`, `df_residual` (with `random`, the
#'   denominator degrees of freedom of \pkg{nlme}), `total`, `units` and
#'   `has_interaction`. A fit with `random` adds `random`, `groups` (the
#'   grouping levels and their numbers of groups, as printed) and
#'   `variance_share`, a tibble with one row per grouping level and one for
#'   the residual: `level` and `share`.
#'
#' @references
#' Egozcue, J. J., Pawlowsky-Glahn, V., Mateu-Figueras, G., &
#'   Barceló-Vidal, C. (2003). Isometric logratio transformations for
#'   compositional data analysis. *Mathematical Geology*, 35(3), 279-300.
#'   \doi{10.1023/A:1023818214614}
#'
#' Filzmoser, P., Hron, K., & Templ, M. (2018). *Applied Compositional Data
#'   Analysis: With Worked Examples in R.* Springer.
#'   \doi{10.1007/978-3-319-96422-5}
#'
#' @examples
#' cd <- declare_composition(timeuse, c("MVPA", "LPA", "SB", "SPT"),
#'                           closure = 1440)
#' fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))
#' summary(fit)
#' summary(fit, ratio = TRUE)$per_part
#'
#' @seealso [comp_dv()] to fit the model; [pub_ready()] for the formatted
#'   `gt` tables; [predict_composition()] for predicted compositions;
#'   [predict_contrast()] for their differences.
#' @family composition as outcome
#' @export
summary.comp_dv <- function(object, conf_level = 0.95, ratio = FALSE, ...) {
  if (!is.numeric(conf_level) || length(conf_level) != 1 ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1) {
    cli::cli_abort("{.arg conf_level} must be a single number in (0, 1).")
  }
  if (!rlang::is_bool(ratio)) {
    cli::cli_abort("{.arg ratio} must be TRUE or FALSE, not {.obj_type_friendly {ratio}}.")
  }
  model <- object$model
  parts <- object$parts
  d <- length(parts)
  multilevel <- !is.null(object$random)
  # `view` is the model whose terms, coding and coefficient names the rows
  # follow: the fit itself, or the lm view of a multilevel fit.
  if (multilevel) {
    lv <- tc_dv_lm_view(model, object$covariates, object$data)
    view <- lv$view
    b1 <- matrix(nlme::fixef(model)[lv$idx], nrow(lv$idx),
                 dimnames = dimnames(lv$idx))
    vc <- stats::vcov(model)[as.vector(lv$idx), as.vector(lv$idx)]
    df_res <- min(model$fixDF$X)
  } else {
    view <- model
    b1 <- stats::coef(model)
    vc <- stats::vcov(model)
    df_res <- stats::df.residual(model)
  }
  p <- nrow(b1)
  crit <- stats::qt(1 - (1 - conf_level) / 2, df = df_res)
  scale <- sqrt((d - 1) / d)

  # Each coefficient row's term and factor level: the coefficient name is the
  # term's variables joined by ":", each followed by its level, if any, as
  # lm() names it (`.L`, `.Q` for an ordered factor, `1`, `2` for a basis
  # column). The name is read variable by variable, since a variable or a level
  # can itself hold ":" (`splines::ns(zbmi, 2)`).
  tt <- stats::terms(view)
  fac <- attr(tt, "factors")
  labs <- attr(tt, "term.labels")
  assign <- attr(stats::model.matrix(view), "assign")
  coef_rows <- which(assign > 0)
  term <- labs[assign[coef_rows]]
  pieces <- purrr::map2(rownames(b1)[coef_rows], term, function(nm, t) {
    vars <- rownames(fac)[fac[, t] > 0]
    lev <- character(length(vars))
    for (i in seq_along(vars)) {
      if (startsWith(nm, vars[i])) nm <- substring(nm, nchar(vars[i]) + 1L)
      if (i == length(vars)) {
        lev[i] <- nm
      } else {
        at <- regexpr(paste0(":", vars[i + 1]), nm, fixed = TRUE)
        if (at < 0) return(NULL)
        lev[i] <- substring(nm, 1L, at - 1L)
        nm <- substring(nm, at + 1L)
      }
    }
    rlang::set_names(lev, vars)
  })
  level <- purrr::map_chr(pieces, function(lev) {
    lev <- lev[nzchar(lev)]
    if (length(lev) == 0) NA_character_ else paste(lev, collapse = ":")
  })

  # Part k's coefficients are the pivot-1 coefficients rotated to the first
  # pivot-k coordinate: B1 %*% r with r = t(V1) %*% Vk[, 1], and the covariance
  # of vec(B1) (coordinate-major, as vcov() orders it) carried by kronecker().
  # Matrix algebra stays in base R.
  v1 <- tc_pivot_coords(exp(diag(d)), 1L)
  per_part <- purrr::map(seq_len(d), function(k) {
    r <- drop(crossprod(v1, tc_pivot_coords(exp(diag(d)), k)[, 1]))
    l <- kronecker(t(r), diag(p))
    est <- drop(l %*% as.vector(b1))
    se <- sqrt(diag(l %*% vc %*% t(l)))
    tibble::tibble(.row = coef_rows, .part = k, est = est[coef_rows],
                   se = se[coef_rows])
  }) |>
    purrr::list_rbind()
  per_part <- per_part[order(per_part$.row, per_part$.part), ]
  est <- per_part$est
  lo <- est - crit * per_part$se
  hi <- est + crit * per_part$se
  if (ratio) {
    est <- exp(est / scale)
    lo <- exp(lo / scale)
    hi <- exp(hi / scale)
  }
  per_part <- tibble::tibble(
    term = term[match(per_part$.row, coef_rows)],
    level = level[match(per_part$.row, coef_rows)],
    part = parts[per_part$.part],
    label = tc_part_labels(parts[per_part$.part], object$comp$labels),
    estimate = est,
    conf.low = lo,
    conf.high = hi,
    p.value = 2 * stats::pt(-abs(per_part$est / per_part$se), df = df_res)
  )

  # The reference level of each factor lm() coded by treatment contrasts: its
  # first level (FALSE for a logical column), unless a coefficient carries
  # that level, as the first factor of a model without an intercept does.
  # Under another coding the rows carry the coefficient names and no reference.
  ctr <- view$contrasts
  classes <- attr(tt, "dataClasses")
  # A model with no factor has no contrasts; as.character() still gives
  # `reference` its `term` column, with no rows.
  ref_vars <- as.character(names(ctr))[purrr::map_lgl(ctr, identical, "contr.treatment")]
  ref_vars <- ref_vars[ref_vars %in% names(view$xlevels) |
                         ref_vars %in% names(classes)[classes == "logical"]]
  first <- purrr::map_chr(ref_vars, function(v) {
    if (v %in% names(view$xlevels)) view$xlevels[[v]][1] else "FALSE"
  })
  coded <- purrr::map2_lgl(ref_vars, first, function(v, f) {
    any(purrr::map_lgl(pieces, function(lev) v %in% names(lev) && lev[[v]] == f))
  })
  reference <- tibble::tibble(term = ref_vars[!coded], level = first[!coded])

  n <- stats::nobs(view)
  out <- list(
    omnibus = object$omnibus,
    per_part = per_part,
    reference = reference,
    parts = parts,
    labels = tc_part_labels(parts, object$comp$labels),
    covariates = object$covariates,
    conf_level = conf_level,
    ratio = ratio,
    scale = scale,
    test = if (multilevel) "Wald" else "Pillai",
    n = n,
    n_dropped = nrow(object$comp$data_raw) - n,
    df_residual = df_res,
    total = object$total,
    units = object$comp$units,
    has_interaction = any(attr(tt, "order") > 1)
  )
  if (multilevel) {
    # The trace of each level's random-intercept matrix, sigma^2 times that of
    # its pdMatrix, and of the residual matrix, sigma^2 times the sum of the
    # squared varIdent weights; the correlations do not enter a trace.
    ms <- model$modelStruct
    sigma2 <- model$sigma^2
    traces <- c(
      purrr::map_dbl(nlme::pdMatrix(ms$reStruct), function(m) sigma2 * sum(diag(m))),
      sigma2 * sum(stats::coef(ms$varStruct, unconstrained = FALSE, allCoef = TRUE)^2)
    )
    out$random <- object$random
    out$groups <- tc_dv_random_line(object$data, object$random)
    out$variance_share <- tibble::tibble(
      level = c(object$random, "residual"),
      share = unname(traces / sum(traces))
    )
  }
  structure(out, class = "summary_comp_dv")
}

#' Print a composition-as-outcome summary
#'
#' Prints a [summary.comp_dv()] object as a text report, automatically at the
#' console, as base R's `print.summary.lm()` does. The report gives the parts,
#' the total and the observations used, the type III test of each covariate,
#' the coefficient of each covariate on each part with every row shown, the
#' reference level of each factor that has one, and for a fit with `random`
#' the share of the total variance at each grouping level.
#'
#' @param x A `summary_comp_dv` object, as returned by [summary.comp_dv()].
#' @param ... Unused; present for S3 consistency.
#'
#' @return `x`, invisibly.
#'
#' @examples
#' cd <- declare_composition(timeuse, c("MVPA", "LPA", "SB", "SPT"),
#'                           closure = 1440)
#' print(summary(comp_dv(cd, covariates = c("sex", "zbmi"))))
#'
#' @seealso [summary.comp_dv()] to build this object; [pub_ready()] for the
#'   formatted `gt` tables.
#' @export
print.summary_comp_dv <- function(x, ...) {
  multilevel <- !is.null(x$random)
  dropped <- if (x$n_dropped > 0 && multilevel) {
    glue::glue(", {x$n_dropped} with a missing covariate or grouping value left out")
  } else if (x$n_dropped > 0) {
    glue::glue(", {x$n_dropped} with a missing covariate left out")
  } else {
    ""
  }
  parts_line <- glue::glue(
    "{glue::glue_collapse(x$labels, sep = ', ')} (total = {tc_with_units(x$total, x$units)})"
  )
  if (multilevel) {
    print(glue::glue("
<comp_dv> compositional multivariate linear mixed model
  Parts: {parts_line}
  Random intercepts: {x$groups}
  Observations used: {x$n} compositions ({x$df_residual} denominator degrees of freedom, nlme containment{dropped})
"))
    cat("\n")
    print(glue::glue("Type III tests (joint Wald F): each covariate and the whole composition"))
  } else {
    print(glue::glue("
<comp_dv> compositional multivariate linear model
  Parts: {parts_line}
  Observations used: {x$n} ({x$df_residual} residual degrees of freedom{dropped})
"))
    cat("\n")
    print(glue::glue("Type III tests (Pillai's trace): each covariate and the whole composition"))
  }
  print(x$omnibus, n = Inf)
  cat("\n")
  reading <- if (x$ratio) "ratio" else "coefficient"
  print(glue::glue(
    "Each part against the geometric mean of the remaining parts ({reading}, {format(100 * x$conf_level)}% confidence interval)"
  ))
  print(x$per_part, n = Inf)
  if (nrow(x$reference) > 0) {
    refs <- glue::glue_collapse(glue::glue("{x$reference$term} = {x$reference$level}"),
                                sep = ", ")
    print(glue::glue("Reference levels: {refs}."))
  }
  d <- length(x$parts)
  if (x$ratio) {
    print(glue::glue(
      "Each estimate is the factor by which the ratio of the part to the geometric mean of the others is multiplied, per unit of a numeric covariate or against the reference level of a factor."
    ))
  } else {
    print(glue::glue(
      "Each estimate is the coefficient on sqrt({d - 1}/{d}) times the log of the part over the geometric mean of the others. summary(fit, ratio = TRUE) gives it as a ratio."
    ))
  }
  if (isTRUE(x$has_interaction)) {
    print(glue::glue(
      "The rows of a covariate in an interaction give its effect where the other covariate is 0 or at its reference level, for a factor with treatment contrasts."
    ))
  }
  if (multilevel) {
    vs <- x$variance_share
    where <- ifelse(vs$level == "residual", "within compositions (residual)",
                    glue::glue("between {vs$level} groups"))
    pct <- format(round(100 * vs$share, 1), nsmall = 1, trim = TRUE)
    cat("\n")
    print(glue::glue(
      "Share of the composition's total variance (trace of each covariance matrix over the sum of all traces)"
    ))
    print(glue::glue("  {where}: {pct}%"))
  }
  invisible(x)
}

# Build summary_comp_dv's two gt tables: `omnibus` (one row per term, the
# p-value column) and `per_part` (the wide layout: one column per part headed
# "<label> vs remaining", each term a bold row, its levels indented below it
# with a "Ref" row for the reference level, and no p-value column). The compact
# heading style uses absolute pixel sizes, because gt scales percentages
# unreliably in LaTeX. The styling is written out inline deliberately, so that
# no builder depends on a shared helper for it. Do not "de-duplicate" it.
tc_pub_ready_comp_dv <- function(x, digits = 2) {
  om <- x$omnibus
  if (identical(x$test, "Wald")) {
    om_disp <- tibble::tibble(
      term = om$term,
      F = tc_fmt(om$F, digits),
      df = glue::glue("{om$num_df}, {om$den_df}"),
      p.value = format.pval(om$p.value, digits = 3, eps = 0.001)
    )
    omnibus <- gt::gt(om_disp) |>
      gt::cols_label(term = "Covariate", F = "F", df = "df",
                     p.value = "p-value") |>
      gt::tab_source_note(
        "Joint Wald F tests of each covariate on every coordinate, with the denominator degrees of freedom of nlme (containment)."
      )
  } else {
    om_disp <- tibble::tibble(
      term = om$term,
      statistic = tc_fmt(om$statistic, digits),
      approx_F = tc_fmt(om$approx_F, digits),
      df = glue::glue("{om$num_df}, {om$den_df}"),
      p.value = format.pval(om$p.value, digits = 3, eps = 0.001)
    )
    omnibus <- gt::gt(om_disp) |>
      gt::cols_label(term = "Covariate", statistic = "Pillai's trace",
                     approx_F = "F", df = "df", p.value = "p-value") |>
      gt::tab_source_note("Multivariate tests by Pillai's trace, with the approximate F.")
  }
  omnibus <- omnibus |>
    gt::cols_align(align = "left", columns = "term") |>
    gt::tab_header(title = "Type III tests",
                   subtitle = "Each covariate and the whole composition")

  pp <- x$per_part
  parts <- x$parts
  cells <- paste0(tc_fmt(pp$estimate, digits), " (", tc_fmt(pp$conf.low, digits),
                  ", ", tc_fmt(pp$conf.high, digits), ")")
  # One display row per term or level, one column per part (in part order).
  row_of <- function(label, values) {
    tibble::as_tibble(c(list(row = label), as.list(rlang::set_names(values, parts))))
  }
  blank <- rep("", length(parts))
  blocks <- purrr::map(x$covariates, function(t) {
    in_t <- pp$term == t
    levels_t <- unique(pp$level[in_t])
    if (length(levels_t) == 1 && is.na(levels_t)) {
      return(list(rows = row_of(t, cells[in_t]), heading = TRUE))
    }
    ref <- x$reference$level[x$reference$term == t]
    rows <- c(
      list(row_of(t, blank)),
      if (length(ref) == 1) list(row_of(ref, rep("Ref", length(parts)))),
      purrr::map(levels_t, function(l) row_of(l, cells[in_t & pp$level %in% l]))
    )
    list(rows = purrr::list_rbind(rows),
         heading = c(TRUE, rep(FALSE, length(rows) - 1)))
  })
  disp <- purrr::list_rbind(purrr::map(blocks, "rows"))
  heading <- unlist(purrr::map(blocks, "heading"))
  d <- length(parts)
  note <- if (x$ratio) {
    "Each cell is the factor by which the ratio of the part in the column header to the geometric mean of the remaining parts is multiplied, per one-unit higher value of a numeric covariate or against the reference level of a factor"
  } else {
    glue::glue(
      "Each cell is the coefficient of the covariate for the part in the column header against the geometric mean of the remaining parts (the first pivot coordinate, \u221a({d - 1}/{d}) times their log ratio)"
    )
  }
  note <- glue::glue("{note}, with its {format(100 * x$conf_level)}% confidence interval.")
  per_part <- gt::gt(disp, rowname_col = "row")
  per_part <- do.call(
    gt::cols_label,
    c(list(per_part), rlang::set_names(as.list(paste(x$labels, "vs remaining")), parts))
  )
  per_part <- per_part |>
    gt::tab_style(style = gt::cell_text(weight = "bold"),
                  locations = gt::cells_stub(rows = which(heading))) |>
    gt::tab_stub_indent(rows = which(!heading), indent = 2) |>
    gt::tab_header(title = "Coefficients",
                   subtitle = "Each part versus the remaining composition") |>
    gt::tab_source_note(note)
  if (isTRUE(x$has_interaction)) {
    per_part <- gt::tab_source_note(
      per_part,
      "The rows of a covariate in an interaction give its effect where the other covariate is 0 or at its reference level, for a factor with treatment contrasts."
    )
  }
  style <- function(tab) {
    tab |>
      gt::tab_options(
        heading.title.font.size    = gt::px(13),
        heading.subtitle.font.size = gt::px(11),
        heading.padding            = gt::px(2)
      ) |>
      gt::tab_style(
        style = gt::cell_text(weight = "bold"),
        locations = gt::cells_title(groups = "title")
      ) |>
      gt::tab_style(
        style = gt::cell_text(color = "#6b6b6b"),
        locations = gt::cells_title(groups = "subtitle")
      )
  }
  list(omnibus = style(omnibus), per_part = style(per_part))
}
