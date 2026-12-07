# Module 3: the composition as the outcome.
#
# `comp_dv()` fits one multivariate linear model of the pivot coordinates of a
# `compD` composition on covariates and stores the type II multivariate test of
# each term. The "part vs remaining" coefficients are rotations of this one fit
# (`summary_comp_dv.R`); the predicted compositions and their differences are
# `predict_composition()`'s and `predict_contrast()`'s (`predict_comp_dv.R`).

#' Model a composition as the outcome
#'
#' Fits one multivariate linear model of the `D - 1` pivot isometric log-ratio
#' (ILR) coordinates of a `compD` composition on covariates,
#' `lm(cbind(ilr1, ..., ilr{D-1}) ~ covariates)`, and tests each covariate
#' against the whole composition with a type II multivariate test (Pillai's
#' trace). The tests do not depend on the ILR basis or on the order of the
#' parts.
#'
#' @details The coordinates are the pivot coordinates of [ilr_transform()] with
#'   the first part as pivot. Every other ILR basis is an orthogonal rotation of
#'   this one. The multivariate test statistics are functions of the
#'   eigenvalues of `E^-1 H` (`E` and `H` the error and hypothesis
#'   sums-of-squares-and-products matrices), and no non-singular linear
#'   transformation of the response changes these eigenvalues.
#'
#'   The test of a term is type II: the model without the term and without
#'   every term that contains it is compared with the same model plus the term,
#'   against the error of the full model. A main effect is therefore adjusted
#'   for the other main effects, and an interaction for its main effects. The
#'   statistic is Pillai's trace with its F approximation; of the four classical
#'   statistics it is the most robust to unequal covariance matrices (Olson,
#'   1974). For a term with one degree of freedom the four give the same F.
#'
#'   Covariates and formulas go to [stats::lm()] as written: a character or
#'   logical column is coded as `lm()` codes it, an ordered factor gets
#'   polynomial contrasts, and a formula without an intercept is fitted without
#'   one. The tests and the predictions of [predict_composition()] and
#'   [predict_contrast()] do not depend on the contrasts that code a factor.
#'   Rows with a missing covariate are left out of the fit, and
#'   [print()][print.comp_dv] gives the number of observations used.
#'
#'   The covariates are given either as `covariates`, model terms as in
#'   [comp_iv()], or as a `formula` with the [ilr()] marker as its left-hand
#'   side, `ilr() ~ sex * zbmi + region`. Both describe the same model. Every
#'   variable must be a column of the `compD` data, and none may be a part or
#'   a coordinate of the composition.
#'
#'   [summary()][summary.comp_dv] gives each covariate's coefficient on each
#'   part against the geometric mean of the remaining parts,
#'   [predict_composition()] the predicted compositions and [predict_contrast()]
#'   their differences. The fit has no `plot()` method;
#'   `plot_ternary(fit$comp, group = "sex")` draws the observed compositions by
#'   group.
#'
#' @param comp A `compD` object from [declare_composition()], with at least
#'   three parts.
#' @param covariates A character vector of model terms, as in [comp_iv()]:
#'   column names (`"sex"`), interactions (`"sex * zbmi"`, `"sex:zbmi"`) or
#'   transformations (`"poly(zbmi, 2)"`). Give either `covariates` or
#'   `formula`.
#' @param formula A formula `ilr() ~ covariates`, with the [ilr()] marker as the
#'   whole left-hand side and the covariates on the right
#'   (`ilr() ~ sex * zbmi + region`). Give either `covariates` or `formula`.
#'
#' @return An object of class `comp_dv`: a list with elements
#'   \describe{
#'     \item{`model`}{the multivariate linear model (class `mlm`) of
#'       `cbind(ilr1, ..., ilr{D-1})` on the covariates. Its call holds the
#'       formula and the fitting data, so [stats::update()], [stats::anova()]
#'       and [emmeans::ref_grid()] work on it directly.}
#'     \item{`parts`, `total`}{the part names and the closure.}
#'     \item{`pivot`}{the pivot of the coordinates, `1`.}
#'     \item{`covariates`}{the model's term labels.}
#'     \item{`data`}{the fitting data: the closed parts, their pivot
#'       coordinates and the covariate columns.}
#'     \item{`comp`}{the input `compD` object.}
#'     \item{`omnibus`}{a tibble with one row per term: `term`, `statistic`
#'       (Pillai's trace), `approx_F`, `num_df`, `den_df` and `p.value`. With
#'       fewer residual degrees of freedom than coordinates, the tests cannot
#'       be computed and their values are `NA`, with a warning.}
#'   }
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
#' Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression*
#'   (3rd ed.). Sage.
#'
#' Olson, C. L. (1974). Comparative robustness of six tests in multivariate
#'   analysis of variance. *Journal of the American Statistical Association*,
#'   69(348), 894-908. \doi{10.1080/01621459.1974.10480224}
#'
#' Pillai, K. C. S. (1955). Some new test criteria in multivariate analysis.
#'   *The Annals of Mathematical Statistics*, 26(1), 117-121.
#'   \doi{10.1214/aoms/1177728599}
#'
#' @examples
#' cd <- declare_composition(timeuse, c("MVPA", "LPA", "SB", "SPT"),
#'                           closure = 1440)
#' fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))
#' fit$omnibus
#'
#' # The same kind of model written as a formula, with an interaction
#' comp_dv(cd, formula = ilr() ~ sex * zbmi + region)
#'
#' \donttest{
#' # The observed compositions by sex
#' plot_ternary(fit$comp, group = "sex")
#' }
#'
#' @seealso [declare_composition()] to build the `compD` input;
#'   [summary.comp_dv()] for the coefficients of each part;
#'   [predict_composition()] for predicted compositions; [predict_contrast()]
#'   for their differences; [fit_check()] for multivariate residual
#'   diagnostics; [ilr()] for the formula marker.
#' @family composition as outcome
#' @export
comp_dv <- function(comp, covariates = NULL, formula = NULL) {
  if (!inherits(comp, "compD")) {
    cli::cli_abort("{.arg comp} must be a {.cls compD} object from {.fn declare_composition}.")
  }
  parts <- comp$parts
  d <- length(parts)
  if (d < 3) {
    cli::cli_abort(c(
      "{.fn comp_dv} needs a composition with at least three parts; this one has {d}.",
      "i" = "A two-part composition has a single coordinate: model it with {.fn lm} on {.fn ilr_transform} directly."
    ))
  }
  if (!is.null(covariates) && !is.null(formula)) {
    cli::cli_abort("Supply either {.arg covariates} or {.arg formula}, not both.")
  }
  if (is.null(covariates) && is.null(formula)) {
    cli::cli_abort("Supply the covariates, as {.arg covariates} or as {.arg formula}.")
  }
  coords <- tc_coord_names(d)

  # Both ways of writing the model end in one right-hand side.
  if (!is.null(formula)) {
    if (!rlang::is_formula(formula) ||
        !identical(rlang::f_lhs(formula), quote(ilr()))) {
      cli::cli_abort(c(
        "{.arg formula} must have {.code ilr()} as its whole left-hand side.",
        "i" = "The composition is the outcome: write {.code ilr() ~ covariates}."
      ))
    }
    rhs <- rlang::f_rhs(formula)
  } else {
    # No covariate at all reaches the "at least one covariate" message below.
    rhs <- if (is.character(covariates) && length(covariates) == 0) {
      1
    } else if (is.character(covariates)) {
      tryCatch(rlang::f_rhs(stats::reformulate(covariates)),
               error = function(e) NULL)
    }
    if (is.null(rhs)) {
      cli::cli_abort(
        "{.arg covariates} must be a character vector of model terms, such as {.code \"sex\"} or {.code \"sex * zbmi\"}."
      )
    }
  }
  if (tc_expr_has_ilr(rhs)) {
    cli::cli_abort(c(
      "{.fn ilr} cannot be a covariate of {.fn comp_dv}.",
      "i" = "The composition is the outcome; {.fn ilr} stands on the left-hand side of {.arg formula} only."
    ))
  }
  vars <- all.vars(rhs)
  in_comp <- intersect(vars, c(parts, coords))
  if (length(in_comp) > 0) {
    cli::cli_abort(c(
      "A covariate must not be a part or a coordinate of the composition; {.val {in_comp}} {?is/are}.",
      "i" = "The composition is the outcome of {.fn comp_dv}."
    ))
  }
  # Only columns enter the model: the formula's environment holds nothing of
  # the caller's, so a vector of the caller's cannot be picked up in silence.
  absent <- setdiff(vars, names(comp$data_raw))
  if (length(absent) > 0) {
    cli::cli_abort("Column{?s} {.val {absent}} not found in the {.cls compD} data.")
  }
  rhs_terms <- stats::terms(rlang::new_formula(NULL, rhs))
  if (length(attr(rhs_terms, "term.labels")) == 0) {
    cli::cli_abort("The model needs at least one covariate.")
  }

  # The covariates enter as the data holds them, and lm() codes them.
  covs <- as.data.frame(comp$data_raw)[vars]
  df <- as.data.frame(dplyr::bind_cols(tc_comp_df(comp), covs))
  df[coords] <- as.data.frame(tc_pivot_coords(df[parts], 1L))

  # The formula gets a small environment parented on the package namespace, as
  # comp_iv()'s discrete path does, and the call holds the data as a value, so
  # update(), anova() and emmeans replay the fit anywhere.
  response <- str2lang(paste0("cbind(", paste(coords, collapse = ", "), ")"))
  f <- rlang::new_formula(
    response, rhs, env = rlang::new_environment(parent = topenv(environment()))
  )
  model <- eval(rlang::expr(stats::lm(!!f, data = !!df)))

  # Type II tests, refitted on the model frame with plain column names, so a
  # term such as poly(zbmi, 2) is the frame's column and not recomputed. Each
  # term is compared after every term that does not contain it, against the
  # full model's error; when no other term contains it, the larger model is
  # the full model itself, and the comparison has two models (three would
  # repeat the full model). Every refit keeps the model's intercept or its
  # absence.
  tt <- stats::terms(model)
  fac <- attr(tt, "factors")
  labs <- attr(tt, "term.labels")
  mf <- stats::model.frame(model)
  plain <- c(".y", paste0(".v", seq_len(ncol(mf) - 1L)))
  names(mf) <- plain
  plain_labs <- purrr::map_chr(labs, function(u) {
    paste(plain[fac[, u] > 0], collapse = ":")
  })
  refit <- function(idx) {
    rhs_txt <- if (length(idx) > 0) plain_labs[idx] else "1"
    stats::lm(stats::reformulate(rhs_txt, response = ".y",
                                 intercept = attr(tt, "intercept") == 1),
              data = mf)
  }
  full <- refit(seq_along(labs))
  # The tests need a full-rank residual covariance: more residual degrees of
  # freedom than coordinates. Without it the rows are NA, with a warning.
  if (stats::df.residual(full) < d - 1) {
    cli::cli_warn(c(
      "The type II tests need at least {d - 1} residual degrees of freedom; this model has {stats::df.residual(full)}.",
      "i" = "The rows of {.field omnibus} are {.val {NA}}."
    ))
  }
  omnibus <- purrr::map(seq_along(labs), function(j) {
    if (stats::df.residual(full) < d - 1) {
      return(tibble::tibble(term = labs[j], statistic = NA_real_,
                            approx_F = NA_real_, num_df = NA_real_,
                            den_df = NA_real_, p.value = NA_real_))
    }
    in_term <- fac[, j] > 0
    contains <- purrr::map_lgl(seq_along(labs), function(u) all(fac[in_term, u] > 0))
    reduced <- which(!contains)
    tab <- if (sum(contains) == 1) {
      stats::anova(refit(reduced), full, test = "Pillai")
    } else {
      stats::anova(refit(reduced), refit(c(reduced, j)), full, test = "Pillai")
    }
    tibble::tibble(
      term = labs[j], statistic = tab[["Pillai"]][2],
      approx_F = tab[["approx F"]][2], num_df = tab[["num Df"]][2],
      den_df = tab[["den Df"]][2], p.value = tab[["Pr(>F)"]][2]
    )
  }) |>
    purrr::list_rbind()

  structure(
    list(
      model = model,
      parts = parts,
      total = comp$closure,
      pivot = 1L,
      covariates = labs,
      data = df,
      comp = comp,
      omnibus = omnibus
    ),
    class = "comp_dv"
  )
}

#' Print a composition-as-outcome model
#'
#' Prints a [comp_dv()] fit: the parts and the total (with its unit label, when
#' one was declared), the covariates and the number of observations used,
#' followed by the multivariate linear model with its data shown as `data`.
#'
#' @param x A `comp_dv` object from [comp_dv()].
#' @param ... Unused; present for S3 consistency.
#'
#' @return `x`, invisibly.
#'
#' @examples
#' cd <- declare_composition(timeuse, c("MVPA", "LPA", "SB", "SPT"),
#'                           closure = 1440)
#' comp_dv(cd, covariates = c("sex", "zbmi"))
#'
#' @seealso [comp_dv()] to fit the model; [summary.comp_dv()] for the tests
#'   and the coefficients of each part.
#' @export
print.comp_dv <- function(x, ...) {
  n <- stats::nobs(x$model)
  n_dropped <- nrow(x$comp$data_raw) - n
  dropped <- if (n_dropped > 0) {
    glue::glue(" ({n_dropped} with a missing covariate left out)")
  } else {
    ""
  }
  print(glue::glue("
<comp_dv> compositional multivariate linear model
  Parts: {glue::glue_collapse(tc_part_labels(x$parts, x$comp$labels), sep = ', ')} (total = {tc_with_units(x$total, x$comp$units)})
  Covariates: {glue::glue_collapse(x$covariates, sep = ', ')}
  Observations used: {n}{dropped}
"))
  cat("\n")
  # The call holds the fitting data; name it, so the printed call stays short.
  shown <- x$model
  shown$call$data <- quote(data)
  print(shown)
  invisible(x)
}
