# Module 3: predicted compositions from a comp_dv fit.
#
# `predict_composition()` predicts the composition at the levels of a factor,
# at values of a numeric covariate, or with every covariate held;
# `predict_contrast()` gives the differences from a reference, in the
# composition's units and in percent. Both go through `tc_dv_predict()`, which
# resolves the arguments and holds the other covariates; `tc_dv_scale()` is the
# one place that knows how the minutes get their intervals, and the plot
# methods call it too.

#' Predict compositions from a composition-as-outcome model
#'
#' Predicts the composition at each level of a factor covariate, or at chosen
#' values of a numeric covariate, from a [comp_dv()] fit. Each part is given in
#' the units of the composition, with a confidence interval. Without a
#' covariate, one composition is predicted, with every covariate held.
#'
#' @details The prediction at a level or value is the estimated marginal mean
#'   of the coordinates from \pkg{emmeans}, back-transformed to the closed
#'   composition. Other factor covariates are averaged over their levels with
#'   equal weights, and other numeric covariates are held at their mean, unless
#'   `at` pins them. The coordinates' estimates and covariance are converted to
#'   the log of each part by the delta method, through the derivative of the
#'   back-transformation. Each part's interval is computed on that log scale
#'   and is therefore positive. The predicted parts at a level or value sum to
#'   the closure. No interval is adjusted for multiple comparisons. For a fit
#'   with `random`, the predictions are those of the fixed effects, and the
#'   intervals use the denominator degrees of freedom of \pkg{nlme} (see
#'   [comp_dv()]).
#'
#'   When the covariate predicted interacts with another covariate in the
#'   model, the predictions are made at the other covariate's mean, or averaged
#'   over its levels, and a message says so. To predict at another value of
#'   that covariate, pin it with `at`, or give a factor to `by` for one result
#'   per level.
#'
#' @param object A `comp_dv` object from [comp_dv()].
#' @param covariate Optional; the covariate whose levels or values are
#'   predicted: a single variable name of the fitted model. Default `NULL`
#'   predicts one composition, with every covariate held.
#' @param at A named list of covariate values, as in \pkg{emmeans}. The
#'   covariate's own entry gives the levels or values predicted. For a factor
#'   it restricts the levels (default every level); for a numeric covariate it
#'   gives the values (default its mean over the rows the model used and one
#'   unit above it). The other entries pin covariates that are otherwise held
#'   at their mean or averaged, each to a single value. Several values for
#'   such a covariate are refused; to predict at several, name it in
#'   `covariate`, or name a factor in `by`.
#' @param by Optional name of a factor covariate: the predictions are given for
#'   each of its levels, stacked, with a column named after it. It cannot be
#'   `covariate` or a covariate named in `at`.
#' @param conf_level Confidence level of the intervals, a single number in
#'   (0, 1). Default `0.95`.
#' @param ... Not used. In `predict_composition()` an argument given here is
#'   an error; the print method ignores it.
#'
#' @return A `dv_composition` object, printed by its own method: a list with
#'   \describe{
#'     \item{`predictions`}{a tibble with one row per part at each level or
#'       value predicted. Its columns are one named after `by` (first, when
#'       given), one named after `covariate` (when given), `part`, and
#'       `estimate`, `conf.low` and `conf.high` in the units of the
#'       composition.}
#'     \item{`fit`}{the `comp_dv` object, which [plot()][plot.dv_composition]
#'       reads.}
#'   }
#'   The attribute `settings` records the call: `covariate`, `kind`
#'   (`"factor"`, `"numeric"`, or `"none"` without a covariate), `values` (the
#'   levels or values predicted), `at`, `by`, `held` (for each other
#'   covariate, a list of `how`, one of `"at"`, `"mean"`, `"by"` or
#'   `"averaged"`, and `value`), `weights`, `interval` and `conf_level`.
#'
#' @references
#' Lenth, R. V. emmeans: Estimated marginal means, aka least-squares means. R
#'   package. <https://CRAN.R-project.org/package=emmeans>
#'   \doi{10.32614/CRAN.package.emmeans}
#'
#' @examples
#' cd <- declare_composition(timeuse, c("MVPA", "LPA", "SB", "SPT"),
#'                           closure = 1440)
#' fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))
#'
#' # One composition, with every covariate held
#' predict_composition(fit)
#'
#' predict_composition(fit, "region")
#'
#' # zbmi at -1, 0 and 2
#' predict_composition(fit, "zbmi", at = list(zbmi = c(-1, 0, 2)))
#'
#' @seealso [comp_dv()] to fit the model; [plot.dv_composition()] to draw the
#'   result; [predict_contrast()] for the differences between predictions.
#' @family composition as outcome
#' @export
predict_composition <- function(object, covariate = NULL, at = NULL, by = NULL,
                                conf_level = 0.95, ...) {
  tc_check_plot_dots(
    "predict_composition", ...,
    .hint = "For differences from a reference, use {.fn predict_contrast}."
  )
  res <- tc_dv_predict(object, covariate, at, by, conf_level)
  out <- structure(
    list(predictions = res$predictions, fit = object),
    class = "dv_composition"
  )
  attr(out, "settings") <- list(
    covariate = covariate,
    kind = res$kind,
    values = res$keys,
    at = at,
    by = res$by,
    held = res$held,
    weights = "equal",
    interval = "delta method on the log scale of each part, through emmeans",
    conf_level = conf_level
  )
  out
}

#' @describeIn predict_composition Prints the settings, then the predictions,
#'   every row shown.
#' @param x A `dv_composition` object.
#' @export
print.dv_composition <- function(x, ...) {
  s <- attr(x, "settings")
  if (is.null(s$covariate)) {
    tc_dv_print_head(x$fit, s$held, "<dv_composition> predicted composition",
                     "Covariates")
  } else {
    tc_dv_print_head(
      x$fit, s$held,
      glue::glue("<dv_composition> predicted composition by {s$covariate}"),
      "Other covariates"
    )
  }
  cat("\n")
  df_note <- if (is.null(x$fit$random)) {
    ""
  } else {
    glue::glue(" ({min(x$fit$model$fixDF$X)} degrees of freedom, nlme containment)")
  }
  print(glue::glue(
    "Predicted composition, with {format(100 * s$conf_level)}% confidence intervals{df_note}"
  ))
  print(x$predictions, n = Inf)
  invisible(x)
}

#' Compare predicted compositions with a reference
#'
#' Compares the composition predicted from a [comp_dv()] fit at each level of a
#' factor covariate, or at chosen values of a numeric covariate, with the
#' composition predicted at a reference level or value. Each part's difference
#' is given in the units of the composition and in percent of the reference
#' value, with a confidence interval.
#'
#' @details The predictions are those of [predict_composition()]. Other factor
#'   covariates are averaged over their levels with equal weights, and other
#'   numeric covariates are held at their mean, unless `at` pins them. The
#'   coordinates' estimates and covariance are converted to the log of each
#'   part (the delta method, through the derivative of the
#'   back-transformation), and \pkg{emmeans} computes every interval and
#'   difference from there. A difference in the composition's units has a
#'   delta-method interval, and a difference in percent is the ratio of the two
#'   predictions minus one, with its interval from the log scale. The two
#'   intervals can disagree on whether a difference excludes zero; whether the
#'   part differs is read from the percent interval. No interval or difference
#'   is adjusted for multiple comparisons, and none carries a p-value; the
#'   tests are in [summary.comp_dv()]. For a fit with `random`, the intervals
#'   use the denominator degrees of freedom of \pkg{nlme} (see [comp_dv()]).
#'
#'   For a numeric covariate, the difference in the composition's units
#'   depends on the values compared, since the model is linear in the
#'   log-ratios and not in the parts. The ratio of each part to the geometric
#'   mean of the others changes by the same factor per unit everywhere, and
#'   [summary.comp_dv()] gives that factor with `ratio = TRUE`.
#'
#'   When the covariate compared interacts with another covariate in the model,
#'   the predictions are made at the other covariate's mean, or averaged over
#'   its levels, and a message says so. To compare at another value of that
#'   covariate, pin it with `at`, or give a factor to `by` for one result per
#'   level.
#'
#' @param object A `comp_dv` object from [comp_dv()].
#' @param covariate The covariate whose levels or values are compared: a
#'   single variable name of the fitted model.
#' @param ref The reference every other level or value is compared with. For a
#'   factor, a level (default the first level compared). For a numeric
#'   covariate, a value of the covariate (default its mean over the rows the
#'   model used). Unlike `ref` in \pkg{emmeans}, it is a value, not a position.
#' @param at A named list of covariate values, as in \pkg{emmeans}. The
#'   covariate's own entry gives the levels or values to compare: for a factor
#'   it restricts the levels compared (default every level), and for a numeric
#'   covariate it gives the values compared with `ref` (default one unit above
#'   `ref`). The other entries pin covariates that are otherwise held at their
#'   mean or averaged, each to a single value. Several values for such a
#'   covariate are refused; to compare within each level of a factor, name it
#'   in `by`.
#' @param pairwise Logical; if `TRUE`, every pair of the levels or values is
#'   compared as well. Default `FALSE`.
#' @param by Optional name of a factor covariate: the differences are given for
#'   each of its levels, stacked, with a column named after it. It cannot be
#'   `covariate` or a covariate named in `at`.
#' @param conf_level Confidence level of the intervals, a single number in
#'   (0, 1). Default `0.95`.
#'
#' @return A `dv_contrast` object, printed by its own method: a list with
#'   \describe{
#'     \item{`contrasts`}{a tibble with one row per comparison and part (with a
#'       column named after `by`, first, when given): `contrast`
#'       (`"<level> - <reference>"`), `part`, `estimate`, `conf.low` and
#'       `conf.high` (the difference in the units of the composition), and
#'       `pct`, `pct.low` and `pct.high` (the difference in percent of the
#'       reference's value).}
#'     \item{`fit`}{the `comp_dv` object, which [plot()][plot.dv_contrast]
#'       reads.}
#'   }
#'   The attribute `settings` records the call: `covariate`, `kind` (`"factor"`
#'   or `"numeric"`), `ref`, `compared` (the levels or values compared with
#'   `ref`), `at`, `by`, `pairwise`, `held` (for each other covariate, a list
#'   of `how`, one of `"at"`, `"mean"`, `"by"` or `"averaged"`, and `value`),
#'   `weights`, `interval` and `conf_level`.
#'
#' @references
#' Lenth, R. V. emmeans: Estimated marginal means, aka least-squares means. R
#'   package. <https://CRAN.R-project.org/package=emmeans>
#'   \doi{10.32614/CRAN.package.emmeans}
#'
#' @examples
#' cd <- declare_composition(timeuse, c("MVPA", "LPA", "SB", "SPT"),
#'                           closure = 1440)
#' fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))
#' predict_contrast(fit, "sex")
#'
#' # Region B as the reference, and every pair of regions
#' predict_contrast(fit, "region", ref = "B")
#' predict_contrast(fit, "region", pairwise = TRUE)
#'
#' # zbmi at -1, 1 and 2, each against zbmi = 0
#' predict_contrast(fit, "zbmi", ref = 0, at = list(zbmi = c(-1, 1, 2)))
#'
#' @seealso [comp_dv()] to fit the model; [predict_composition()] for the
#'   predicted compositions; [plot.dv_contrast()] to draw the result;
#'   [summary.comp_dv()] for the tests and the coefficients.
#' @family composition as outcome
#' @export
predict_contrast <- function(object, covariate, ref = NULL, at = NULL,
                             pairwise = FALSE, by = NULL, conf_level = 0.95) {
  if (!rlang::is_bool(pairwise)) {
    cli::cli_abort("{.arg pairwise} must be TRUE or FALSE, not {.obj_type_friendly {pairwise}}.")
  }
  if (missing(covariate)) covariate <- NULL
  res <- tc_dv_predict(object, covariate, at, by, conf_level,
                       compare = TRUE, ref = ref, pairwise = pairwise)
  out <- structure(
    list(contrasts = res$contrasts, fit = object),
    class = "dv_contrast"
  )
  attr(out, "settings") <- list(
    covariate = covariate,
    kind = res$kind,
    ref = res$ref,
    compared = res$keys[-res$ref_i],
    at = at,
    by = res$by,
    pairwise = pairwise,
    held = res$held,
    weights = "equal",
    interval = "delta method on the log scale of each part, through emmeans",
    conf_level = conf_level
  )
  out
}

#' @describeIn predict_contrast Prints the settings, then the differences,
#'   every row shown. For a numeric covariate a closing line points to the
#'   ratio reading of [summary.comp_dv()].
#' @param x A `dv_contrast` object.
#' @param ... Unused; present for S3 consistency.
#' @export
print.dv_contrast <- function(x, ...) {
  s <- attr(x, "settings")
  ref <- if (s$kind == "numeric") format(signif(s$ref, 4)) else s$ref
  tc_dv_print_head(
    x$fit, s$held,
    glue::glue("<dv_contrast> differences in the composition by {s$covariate} (reference {s$covariate} = {ref})"),
    "Other covariates"
  )
  cat("\n")
  df_note <- if (is.null(x$fit$random)) {
    ""
  } else {
    glue::glue(" ({min(x$fit$model$fixDF$X)} degrees of freedom, nlme containment)")
  }
  print(glue::glue(
    "Differences from the reference, in the units of the composition and in percent of the reference's value, with {format(100 * s$conf_level)}% confidence intervals{df_note}"
  ))
  print(x$contrasts, n = Inf)
  if (s$kind == "numeric") {
    print(glue::glue(
      "The differences in the units of the composition depend on the values compared; the ratio of each part to the geometric mean of the others changes by a constant factor per unit of {s$covariate} (summary(fit, ratio = TRUE))."
    ))
  }
  invisible(x)
}

# The heading of the two print methods: `title`, the parts, and how the other
# covariates are held, on a line headed by `label`.
tc_dv_print_head <- function(fit, held, title, label) {
  scale <- tc_with_units(fit$total, fit$comp$units)
  print(glue::glue("
{title}
  Parts: {glue::glue_collapse(tc_part_labels(fit$parts, fit$comp$labels), sep = ', ')} (total = {scale})
"))
  if (length(held) == 0) {
    return(invisible())
  }
  how <- purrr::imap_chr(held, function(h, nm) {
    value <- if (is.numeric(h$value)) format(signif(h$value, 4)) else h$value
    switch(h$how,
      at = glue::glue("{nm} = {glue::glue_collapse(value, sep = ', ')}"),
      mean = glue::glue("{nm} = {value} (mean)"),
      by = glue::glue("{nm}, each level"),
      averaged = glue::glue("{nm} averaged over its levels")
    )
  })
  print(glue::glue("  {label}: {glue::glue_collapse(how, sep = '; ')}"))
}

# The one prediction path of predict_composition() and predict_contrast():
# checks the shared arguments, resolves the levels or values of `covariate`
# (none when it is NULL: one composition), holds every other covariate (factors
# averaged with equal weights, numeric ones at their mean, unless `at` pins
# them; several values in `at` for a held covariate are refused), says once
# when a covariate interacting with the one predicted is held, and runs
# tc_dv_scale() once per level of `by`. With `compare = TRUE` it also resolves
# `ref` and the comparisons and returns the differences. Returns
# list(predictions, contrasts, kind, keys, ref, ref_i, held, by).
tc_dv_predict <- function(object, covariate, at, by, conf_level,
                          compare = FALSE, ref = NULL, pairwise = FALSE,
                          call = rlang::caller_env()) {
  if (!inherits(object, "comp_dv")) {
    cli::cli_abort("{.arg object} must be a {.cls comp_dv} object from {.fn comp_dv}.",
                   call = call)
  }
  # The covariates' terms: the model's own, or for a multilevel fit those of its
  # covariates, without the stacked `coord` and `ilr`.
  multilevel <- !is.null(object$random)
  tt <- if (multilevel) {
    stats::terms(stats::reformulate(object$covariates))
  } else {
    stats::terms(object$model)
  }
  model_vars <- all.vars(stats::delete.response(tt))
  if ((compare || !is.null(covariate)) &&
      (!is.character(covariate) || length(covariate) != 1 ||
         !covariate %in% model_vars)) {
    cli::cli_abort(
      "{.arg covariate} must name one covariate of the fitted model: {.val {model_vars}}.",
      call = call
    )
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1 ||
      is.na(conf_level) || conf_level <= 0 || conf_level >= 1) {
    cli::cli_abort("{.arg conf_level} must be a single number in (0, 1).", call = call)
  }
  # emmeans ignores an `at` name it does not know, so a typo would pass silently.
  if (!is.null(at) && (!is.list(at) || !rlang::is_named(at))) {
    cli::cli_abort("{.arg at} must be a named list of covariate values.", call = call)
  }
  unknown <- setdiff(names(at), model_vars)
  if (length(unknown) > 0) {
    cli::cli_abort(
      "{.arg at} names {.val {unknown}}, which {?is not a covariate/are not covariates} of the fitted model.",
      call = call
    )
  }
  several <- setdiff(names(at)[lengths(at) > 1], covariate)
  if (length(several) > 0) {
    first <- if (is.null(covariate)) {
      "{.arg at} gives {.var {several}} more than one value, and a held covariate takes a single value."
    } else {
      "{.arg at} gives {.var {several}} more than one value, and only {.var {covariate}} can take several."
    }
    cli::cli_abort(c(
      first,
      "i" = "Give one value for {.var {several}}, or drop a factor from {.arg at} and name it in {.arg by} for one result per level."
    ), call = call)
  }
  # A covariate is a factor when lm() coded it as one: a factor, ordered factor,
  # character or logical column (read from the column itself when it enters
  # the model only inside a call, or in a multilevel fit). tc_resolve_by()
  # reads the column's own type, so a logical column is shown to it as
  # character.
  classes <- attr(tt, "dataClasses")
  is_level <- function(v) {
    if (v %in% names(classes)) {
      return(classes[[v]] %in% c("factor", "ordered", "character", "logical"))
    }
    x <- object$data[[v]]
    is.factor(x) || is.character(x) || is.logical(x)
  }
  by_check <- object
  by_check$data[] <- purrr::map(by_check$data, function(x) {
    if (is.logical(x)) as.character(x) else x
  })
  by <- tc_resolve_by(by_check, by, at, call = call)
  if (!is.null(covariate) && identical(by, covariate)) {
    cli::cli_abort("{.arg by} cannot be the covariate compared, {.val {covariate}}.",
                   call = call)
  }

  # The rows the model used: the defaults are taken over them, as emmeans does.
  # A multilevel fit keeps only those rows.
  used <- if (multilevel) {
    object$data
  } else {
    object$data[rownames(stats::model.frame(object$model)), , drop = FALSE]
  }
  col <- if (!is.null(covariate)) used[[covariate]]
  kind <- if (is.null(covariate)) "none" else if (is_level(covariate)) "factor" else "numeric"
  keys <- NULL
  ref_i <- NULL
  if (kind == "factor") {
    levs <- object$model$xlevels[[covariate]]
    if (is.null(levs)) {
      levs <- if (is.factor(col)) levels(droplevels(col)) else as.character(sort(unique(col)))
    }
    keys <- if (is.null(at[[covariate]])) levs else as.character(at[[covariate]])
    bad <- setdiff(c(keys, ref), levs)
    if (length(bad) > 0) {
      cli::cli_abort(
        "{.val {bad}} {?is not a level/are not levels} of {.var {covariate}}: {.val {levs}}.",
        call = call
      )
    }
    if (compare) {
      if (is.null(ref)) ref <- keys[1]
      if (length(ref) != 1) {
        cli::cli_abort("{.arg ref} must be a single level of {.var {covariate}}.", call = call)
      }
      ref <- as.character(ref)
    }
    keys <- levs[levs %in% c(ref, keys)]
    key_labels <- keys
  } else if (kind == "numeric") {
    if (compare && is.null(ref)) ref <- mean(col)
    bad_ref <- compare && (!is.numeric(ref) || length(ref) != 1 || !is.finite(ref))
    centre <- if (compare) ref else mean(col)
    vals <- if (bad_ref) NA else if (is.null(at[[covariate]])) centre + 1 else at[[covariate]]
    if (bad_ref || !is.numeric(vals) || anyNA(vals)) {
      cli::cli_abort(
        if (compare) {
          "{.arg ref} and the values of {.var {covariate}} in {.arg at} must be numbers."
        } else {
          "The values of {.var {covariate}} in {.arg at} must be numbers."
        },
        call = call
      )
    }
    # Without `at`, the mean and one unit above it; with `at`, its values only.
    keys <- if (compare || is.null(at[[covariate]])) sort(c(centre, vals)) else sort(vals)
    keys <- keys[!duplicated(round(keys, 12))]
    # Four significant digits, or as many more as keep the values apart.
    digits <- 4
    repeat {
      key_labels <- format(signif(keys, digits), digits = digits, trim = TRUE,
                           drop0trailing = TRUE)
      if (!anyDuplicated(key_labels) || digits >= 15) break
      digits <- digits + 1
    }
  }

  # Each level or value against the reference; with `pairwise`, every other
  # pair too, the later level or larger value first.
  method <- NULL
  if (compare) {
    ref_i <- if (kind == "factor") match(ref, keys) else match(round(ref, 12), round(keys, 12))
    if (length(keys) < 2) {
      cli::cli_abort(
        "{.arg at} must give {.var {covariate}} at least one level or value other than {.arg ref} ({.val {key_labels[ref_i]}}).",
        call = call
      )
    }
    rest <- setdiff(seq_along(keys), ref_i)
    pairs <- purrr::map(rest, function(i) c(i, ref_i))
    if (pairwise && length(rest) >= 2) {
      pairs <- c(pairs, purrr::map(utils::combn(rest, 2, simplify = FALSE), rev))
    }
    method <- purrr::map(pairs, function(pr) {
      v <- numeric(length(keys))
      v[pr] <- c(1, -1)
      v
    })
    names(method) <- purrr::map_chr(pairs, function(pr) {
      paste(key_labels[pr[1]], "-", key_labels[pr[2]])
    })
  }
  at_grid <- at
  if (!is.null(covariate)) {
    at_grid[[covariate]] <- if (is.logical(col)) as.logical(keys) else keys
  }

  # How every other covariate is held, for the settings and the note below.
  others <- setdiff(model_vars, covariate)
  held <- purrr::map(rlang::set_names(others), function(v) {
    if (v %in% names(at)) {
      list(how = "at", value = at[[v]])
    } else if (identical(v, by)) {
      list(how = "by", value = NULL)
    } else if (is_level(v)) {
      list(how = "averaged", value = NULL)
    } else {
      list(how = "mean", value = mean(used[[v]]))
    }
  })
  # emmeans is silent when a covariate interacting with the one predicted is
  # held; this path says so once, in its own note.
  if (!is.null(covariate)) {
    fac <- attr(tt, "factors")
    row_vars <- purrr::map(rownames(fac), function(r) all.vars(str2lang(r)))
    with_cov <- purrr::map_lgl(row_vars, function(v) covariate %in% v)
    inter <- attr(tt, "order") > 1 &
      colSums(fac[with_cov, , drop = FALSE] > 0) > 0
    partners <- unique(unlist(row_vars[rowSums(fac[, inter, drop = FALSE] > 0) > 0]))
    partners <- setdiff(partners, c(covariate, names(at), by))
    if (length(partners) > 0) {
      how <- purrr::map_chr(partners, function(v) {
        if (held[[v]]$how == "averaged") {
          glue::glue("averaged over the levels of {v}")
        } else {
          glue::glue("at {v} = {format(signif(held[[v]]$value, 3))} (its mean)")
        }
      })
      cli::cli_inform(c(
        "{.var {covariate}} interacts with {.var {partners}} in this model, so the predictions are {how}.",
        "i" = "To predict at other values, pin them with {.arg at}, or give a factor to {.arg by}."
      ))
    }
  }

  run <- function(at_run) {
    res <- tc_dv_scale(object, covariate, keys, at_run, method, conf_level)
    key_col <- if (is.null(covariate)) {
      NULL
    } else {
      rlang::set_names(list(keys[res$predictions$.key]), covariate)
    }
    res$predictions <- dplyr::bind_cols(
      key_col, res$predictions[setdiff(names(res$predictions), ".key")]
    )
    res
  }
  res <- if (is.null(by)) {
    run(at_grid)
  } else {
    by_col <- used[[by]]
    by_levs <- if (is.factor(by_col)) levels(droplevels(by_col)) else sort(unique(by_col))
    # lapply(), not purrr::map(), so an abort inside keeps its own message.
    blocks <- lapply(by_levs, function(lev) {
      r <- run(c(at_grid, rlang::set_names(list(lev), by)))
      purrr::map(r, function(tab) {
        if (is.null(tab)) {
          return(NULL)
        }
        dplyr::bind_cols(rlang::set_names(list(rep(lev, nrow(tab))), by), tab)
      })
    })
    list(predictions = purrr::list_rbind(purrr::map(blocks, "predictions")),
         contrasts = if (compare) purrr::list_rbind(purrr::map(blocks, "contrasts")))
  }
  list(predictions = res$predictions, contrasts = res$contrasts, kind = kind,
       keys = keys, ref = ref, ref_i = ref_i, held = held, by = by)
}

# The predictions of the composition at `keys` of the covariate `key` (other
# covariates held by `at`; with `key` NULL, one composition with every
# covariate held), and the differences given by `method` (a named list of
# contrast vectors over `keys`, or NULL for none), in the closure's units and
# in percent. emmeans predicts the coordinates; their estimates and covariance
# are moved to the log of each part through the Jacobian of the
# back-transformation, (I - 1 p') V1, and handed back to emmeans as an emmobj
# on the log scale, which computes every interval and contrast. Grid rows are
# matched on the key rounded to 12 decimals, never by position. Returns
# list(predictions (`.key`, the position in `keys`), contrasts).
tc_dv_scale <- function(object, key, keys, at, method, conf_level) {
  tc_quiet_emmeans()
  parts <- object$parts
  d <- length(parts)
  coords <- tc_coord_names(d)
  # The stacked fit of a multilevel model has a factor `coord` of its own; its
  # grid needs no `mult.name`, and `nesting = NULL` drops emmeans' note on the
  # nesting of every covariate in `coord`, which changes no number. Its degrees
  # of freedom are nlme's, one number for every coefficient.
  multilevel <- !is.null(object$random)
  rg <- if (multilevel) {
    emmeans::ref_grid(object$model, at = at, nesting = NULL)
  } else {
    emmeans::ref_grid(object$model, mult.name = "coord", at = at)
  }
  emm <- emmeans::emmeans(rg, c(key, "coord"), weights = "equal")
  grid <- emm@grid
  theta <- summary(emm)$emmean
  v_theta <- stats::vcov(emm)
  is_key <- if (is.null(key)) {
    function(k) TRUE
  } else if (is.numeric(keys)) {
    function(k) round(grid[[key]], 12) == round(k, 12)
  } else {
    function(k) as.character(grid[[key]]) == k
  }
  if (is.null(key)) keys <- 1L
  idx <- purrr::map(keys, function(k) {
    purrr::map_int(coords, function(cc) which(is_key(k) & grid$coord == cc))
  })
  v1 <- tc_pivot_coords(exp(diag(d)), 1L)
  n_keys <- length(keys)
  est <- numeric(n_keys * d)
  jac <- matrix(0, n_keys * d, length(theta))
  # Matrix algebra stays in base R.
  for (i in seq_len(n_keys)) {
    z <- matrix(theta[idx[[i]]], nrow = 1, dimnames = list(NULL, coords))
    p <- unlist(ilr_backtransform(z, parts, total = 1))
    rows <- (i - 1) * d + seq_len(d)
    est[rows] <- log(p * object$total)
    jac[rows, idx[[i]]] <- (diag(d) - outer(rep(1, d), p)) %*% v1
  }
  # `linfct` is given, not left to its default, which emmeans has only had
  # since 1.4.8.
  obj <- emmeans::emmobj(
    bhat = est, V = jac %*% v_theta %*% t(jac),
    levels = list(part = parts, .key = paste0("k", seq_len(n_keys))),
    linfct = diag(length(est)),
    df = if (multilevel) min(object$model$fixDF$X) else stats::df.residual(object$model)
  )
  obj <- stats::update(obj, tran = "log")
  lv <- summary(obj, infer = c(TRUE, FALSE), level = conf_level, type = "response")
  predictions <- tibble::tibble(
    .key = rep(seq_len(n_keys), each = d),
    part = rep(parts, times = n_keys),
    estimate = lv$response,
    conf.low = lv$lower.CL,
    conf.high = lv$upper.CL
  )
  if (length(method) == 0) {
    return(list(predictions = predictions, contrasts = NULL))
  }
  # Rows come by part, the contrasts in `method` order within each part.
  dif <- summary(
    emmeans::contrast(emmeans::regrid(obj), method, by = "part", adjust = "none"),
    infer = c(TRUE, FALSE), level = conf_level
  )
  rat <- summary(
    emmeans::contrast(obj, method, by = "part", adjust = "none"),
    infer = c(TRUE, FALSE), level = conf_level, type = "response"
  )
  m <- length(method)
  contrasts <- tibble::tibble(
    .c = rep(seq_len(m), times = d),
    .p = rep(seq_len(d), each = m),
    estimate = dif$estimate,
    conf.low = dif$lower.CL,
    conf.high = dif$upper.CL,
    pct = 100 * (rat$ratio - 1),
    pct.low = 100 * (rat$lower.CL - 1),
    pct.high = 100 * (rat$upper.CL - 1)
  )
  contrasts <- contrasts[order(contrasts$.c, contrasts$.p), ]
  contrasts <- dplyr::bind_cols(
    tibble::tibble(contrast = names(method)[contrasts$.c],
                   part = parts[contrasts$.p]),
    contrasts[c("estimate", "conf.low", "conf.high", "pct", "pct.low", "pct.high")]
  )
  list(predictions = predictions, contrasts = contrasts)
}
