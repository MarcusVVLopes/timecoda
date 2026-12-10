# Module 3: the composition as the outcome.
#
# `comp_dv()` fits one multivariate linear model of the pivot coordinates of a
# `compD` composition on covariates and stores the type III multivariate test
# of each term; with `random` it fits the stacked multivariate linear mixed
# model in nlme and stores the joint Wald test of each term. The "part vs
# remaining" coefficients are rotations of this one fit (`summary_comp_dv.R`);
# the predicted compositions and their differences are
# `predict_composition()`'s and `predict_contrast()`'s (`predict_comp_dv.R`).

#' Model a composition as the outcome
#'
#' Fits one multivariate linear model of the `D - 1` pivot isometric log-ratio
#' (ILR) coordinates of a `compD` composition on covariates,
#' `lm(cbind(ilr1, ..., ilr{D-1}) ~ covariates)`, and tests each covariate
#' against the whole composition with a type III multivariate test (Pillai's
#' trace). With `random`, the model is the multivariate linear mixed model of
#' Miatke et al. (2026) for repeated or clustered compositions, and each
#' covariate has a joint Wald F test. The tests do not depend on the ILR basis
#' or on the order of the parts.
#'
#' @details The coordinates are the pivot coordinates of [ilr_transform()] with
#'   the first part as pivot. Every other ILR basis is an orthogonal rotation of
#'   this one.
#'
#'   The covariates are given either as `covariates`, model terms as in
#'   [comp_iv()], or as a `formula` with the [ilr()] marker as its left-hand
#'   side, `ilr() ~ sex * zbmi + region`. Both describe the same model. Every
#'   variable must be a column of the `compD` data, and none may be a part or
#'   a coordinate of the composition. Rows with a missing covariate are left
#'   out of the fit, and [print()][print.comp_dv] gives the number of
#'   observations used.
#'
#'   The test of a term is type III: it tests whether the term's coefficients
#'   are zero in the model as fitted, so each term is adjusted for every other
#'   term. Beside an interaction, the row of a main effect tests that covariate
#'   where the other covariate of the interaction is 0, or at its reference level
#'   for a factor with treatment contrasts. Its value therefore changes with the
#'   coding of a factor and the origin of a numeric covariate; the row of the
#'   interaction does not. The predictions of [predict_composition()] and
#'   [predict_contrast()], and the tests of a model without interactions, do not
#'   depend on the contrasts that code a factor. In a formula without an
#'   intercept, the first factor is coded in full, and its row tests whether the
#'   intercepts of all its levels are zero on every coordinate. That row does not
#'   test whether the factor is associated with the composition.
#'
#'   [summary()][summary.comp_dv] gives each covariate's coefficient on each
#'   part against the geometric mean of the remaining parts,
#'   [predict_composition()] the predicted compositions and [predict_contrast()]
#'   their differences. The fit has no `plot()` method;
#'   `plot_ternary(fit$comp, group = "sex")` draws the observed compositions by
#'   group.
#'
#' @section One composition per participant:
#'   Without `random`, the rows are taken as independent, one composition per
#'   participant. Covariates and formulas go to [stats::lm()] as written: a
#'   character or logical column is coded as `lm()` codes it, an ordered factor
#'   gets polynomial contrasts, and a formula without an intercept is fitted
#'   without one.
#'
#'   The statistic of the type III test is Pillai's trace with its F
#'   approximation; of the four classical statistics it is the most robust to
#'   unequal covariance matrices (Olson, 1974). For a term with one degree of
#'   freedom the four give the same F. The multivariate test statistics are
#'   functions of the eigenvalues of `E^-1 H` (`E` and `H` the error and
#'   hypothesis sums-of-squares-and-products matrices), and no non-singular
#'   linear transformation of the response changes these eigenvalues.
#'
#' @section Repeated measures and clustered data:
#'   With `random`, the coordinates of each composition are stacked in one
#'   column, `ilr`, beside a factor `coord` naming the coordinate, and
#'   [nlme::lme()] fits `ilr ~ 0 + coord + coord:(covariates)`, so every
#'   coordinate has its own intercept and slopes (Miatke et al., 2026). Each
#'   grouping level has one random intercept per coordinate, with a free
#'   covariance matrix (`pdSymm`). The residuals of one composition have a free
#'   covariance matrix too: a variance per coordinate (`varIdent`) and their
#'   correlations (`corSymm`, indexed by the coordinate). The levels must be
#'   nested, and only random intercepts are fitted, with no random slopes. Free
#'   matrices keep the model the same in every ILR basis. The residual matrix is
#'   the same at every occasion and in every group, and the compositions of one
#'   group are correlated only through their random intercepts, with no serial
#'   correlation between occasions.
#'
#'   The fit is by restricted maximum likelihood (REML), with `nlminb` and the
#'   iteration limits `maxIter = 200`, `msMaxIter = 200` and
#'   `msMaxEval = 1000` of [nlme::lmeControl()]. Rows with a missing grouping
#'   value are left out too. Every warning and error of \pkg{nlme} reaches the
#'   user unchanged. With few groups at a level, the fit can end on the boundary,
#'   with a correlation of +1 or -1 or a variance near zero, and \pkg{nlme} gives
#'   no warning; [print()][print.comp_dv] shows the estimated standard deviations
#'   and correlations. With a handful of groups, such as a few schools, the
#'   grouping is better entered as a factor covariate.
#'
#'   An identifier of an inner level must belong to one group of the level
#'   above it. Labels that restart within each group (child 1 of every school)
#'   are refused and must be made unique first, for instance with
#'   `paste(school, id)`. A level whose every group has a single row is
#'   refused, since its random intercepts cannot be told from the residuals.
#'   The model without that level has the other levels of `random`, or no
#'   `random` when there are none. Two levels with the same groups (each school
#'   holding a single child) are refused, as is a grouping column that is also
#'   a covariate, a part or a coordinate. The stacked data use the names
#'   `ilr`, `coord`, `.k` and `.obs`, and a column of the model with one of
#'   them is refused.
#'
#'   The test of a term is a joint Wald F test of its coefficients on every
#'   coordinate, type III as described in Details, with the denominator degrees
#'   of freedom of \pkg{nlme} ("containment"). In this stacked model that is one
#'   number for every term, close to the number of stacked rows, whether the
#'   covariate varies within or between groups. The tests and the intervals of
#'   [summary()][summary.comp_dv], [predict_composition()] and
#'   [predict_contrast()] all use it, so they are close to their large-sample
#'   versions and too generous when a level has few groups.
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
#'   A random-effect term such as `(1 | id)` is refused; the grouping goes in
#'   `random`.
#' @param random Optional; the names of the grouping columns of repeated or
#'   clustered compositions, outermost first: `"id"` for children measured
#'   several times, `c("school", "id")` for children measured several times in
#'   schools. Each level gets a random intercept per coordinate (see the
#'   section below). Needs the \pkg{nlme} package. Default `NULL` fits the
#'   multivariate linear model.
#'
#' @return An object of class `comp_dv`: a list with elements
#'   \describe{
#'     \item{`model`}{without `random`, the multivariate linear model (class
#'       `mlm`) of `cbind(ilr1, ..., ilr{D-1})` on the covariates. With
#'       `random`, the [nlme::lme()] fit of the stacked coordinates. Its call
#'       holds the formula and the fitting data, so [stats::update()],
#'       [stats::anova()] and [emmeans::ref_grid()] work on it directly.}
#'     \item{`parts`, `total`}{the part names and the closure.}
#'     \item{`pivot`}{the pivot of the coordinates, `1`.}
#'     \item{`covariates`}{the model's term labels.}
#'     \item{`data`}{the fitting data: the closed parts, their pivot
#'       coordinates and the covariate columns; with `random`, also the
#'       grouping columns, and only the rows used.}
#'     \item{`comp`}{the input `compD` object.}
#'     \item{`omnibus`}{a tibble with one row per term. Without `random`, its
#'       columns are `term`, `statistic` (Pillai's trace), `approx_F`,
#'       `num_df`, `den_df` and `p.value`. With fewer residual degrees of
#'       freedom than coordinates, the tests cannot be computed and their
#'       values are `NA`, with a warning. The same holds for a term whose
#'       columns are all aliased with the other terms. With `random`, its
#'       columns are `term`, `F` (the joint Wald F), `num_df`, `den_df` and
#'       `p.value`.}
#'     \item{`random`}{with `random` only, the grouping columns, outermost
#'       first.}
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
#' Miatke, A., Stanford, T., Olds, T., Fraysse, F., Maher, C.,
#'   Martín-Fernández, J. A., & Dumuid, D. (2026). When the outcome is
#'   compositional: A method for conducting compositional response linear mixed
#'   models for physical activity, sedentary behaviour and sleep research.
#'   *PLOS ONE*, 21(1), e0340373. \doi{10.1371/journal.pone.0340373}
#'
#' Olson, C. L. (1974). Comparative robustness of six tests in multivariate
#'   analysis of variance. *Journal of the American Statistical Association*,
#'   69(348), 894-908. \doi{10.1080/01621459.1974.10480224}
#'
#' Pillai, K. C. S. (1955). Some new test criteria in multivariate analysis.
#'   *The Annals of Mathematical Statistics*, 26(1), 117-121.
#'   \doi{10.1214/aoms/1177728599}
#'
#' Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and
#'   S-PLUS.* Springer. \doi{10.1007/b98882}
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
#' \donttest{
#' # Children measured at up to three waves: a random intercept per child
#' if (requireNamespace("nlme", quietly = TRUE)) {
#'   cw <- declare_composition(timeuse_waves, c("SPT", "SB", "LPA", "MVPA"),
#'                             closure = 1440)
#'   fit_w <- comp_dv(cw, covariates = c("wave", "sex", "zbmi"), random = "id")
#'   summary(fit_w)
#' }
#' }
#'
#' \dontrun{
#' # Children within schools: a random intercept per school and per child
#' comp_dv(cw, covariates = c("wave", "sex", "zbmi"),
#'         random = c("school", "id"))
#' }
#'
#' @seealso [declare_composition()] to build the `compD` input;
#'   [summary.comp_dv()] for the coefficients of each part;
#'   [predict_composition()] for predicted compositions; [predict_contrast()]
#'   for their differences; [fit_check()] for multivariate residual
#'   diagnostics; [ilr()] for the formula marker; [timeuse_waves] for repeated
#'   compositions.
#' @family composition as outcome
#' @export
comp_dv <- function(comp, covariates = NULL, formula = NULL, random = NULL) {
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
  if (!is.null(random) &&
      (!is.character(random) || length(random) == 0 || anyNA(random) ||
         anyDuplicated(random) > 0)) {
    cli::cli_abort(
      "{.arg random} must be the names of the grouping columns, outermost first, such as {.code \"id\"} or {.code c(\"school\", \"id\")}."
    )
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
  # lm() would read `|` as "or", in silence.
  if (length(reformulas::findbars(rhs)) > 0) {
    cli::cli_abort(c(
      "A random-effect term such as {.code (1 | id)} cannot be a covariate of {.fn comp_dv}.",
      "i" = "Give the grouping columns in {.arg random}, such as {.code random = \"id\"}."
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
  in_comp <- intersect(random, c(parts, coords))
  if (length(in_comp) > 0) {
    cli::cli_abort(c(
      "{.arg random} must name grouping columns, not a part or a coordinate of the composition; {.val {in_comp}} {?is/are}.",
      "i" = "The composition is the outcome of {.fn comp_dv}."
    ))
  }
  # A column both in the covariates and in `random` gives a model that cannot
  # be identified, or one whose coefficients the summary cannot read.
  both <- intersect(vars, random)
  if (length(both) > 0) {
    cli::cli_abort(c(
      "{.val {both}} {?is/are} named both as a covariate and in {.arg random}.",
      "i" = "A grouping column enters the model through {.arg random} only; leave it out of the covariates."
    ))
  }
  # Only columns enter the model: the formula's environment holds nothing of
  # the caller's, so a vector of the caller's cannot be picked up in silence.
  absent <- setdiff(c(vars, random), names(comp$data_raw))
  if (length(absent) > 0) {
    cli::cli_abort("Column{?s} {.val {absent}} not found in the {.cls compD} data.")
  }
  rhs_terms <- stats::terms(rlang::new_formula(NULL, rhs))
  labs <- attr(rhs_terms, "term.labels")
  if (length(labs) == 0) {
    cli::cli_abort("The model needs at least one covariate.")
  }

  # The covariates enter as the data holds them, and lm() codes them.
  covs <- as.data.frame(comp$data_raw)[unique(c(vars, random))]
  df <- as.data.frame(dplyr::bind_cols(tc_comp_df(comp), covs))
  df[coords] <- as.data.frame(tc_pivot_coords(df[parts], 1L))
  out <- list(parts = parts, total = comp$closure, pivot = 1L,
              covariates = labs, comp = comp)

  if (!is.null(random)) {
    fit <- tc_dv_fit_mixed(df, vars, labs, attr(rhs_terms, "intercept") == 1,
                           random, coords)
    out <- c(list(model = fit$model), out[c("parts", "total", "pivot", "covariates")],
             list(data = fit$data, comp = comp, omnibus = fit$omnibus,
                  random = random))
    return(structure(out, class = "comp_dv"))
  }

  # The formula gets a small environment parented on the package namespace, as
  # comp_iv()'s discrete path does, and the call holds the data as a value, so
  # update(), anova() and emmeans replay the fit anywhere.
  response <- str2lang(paste0("cbind(", paste(coords, collapse = ", "), ")"))
  f <- rlang::new_formula(
    response, rhs, env = rlang::new_environment(parent = topenv(environment()))
  )
  model <- eval(rlang::expr(stats::lm(!!f, data = !!df)))

  # Type III tests: the model as fitted against the same model without the
  # columns of one term, by anova(test = "Pillai") on its model matrix, so a
  # term is tested with the coding the data carry and a term such as
  # poly(zbmi, 2) is not recomputed.
  y <- stats::model.response(stats::model.frame(model))
  x <- stats::model.matrix(model)
  asg <- attr(x, "assign")
  refit <- function(keep) {
    if (any(keep)) stats::lm(y ~ 0 + x[, keep, drop = FALSE]) else stats::lm(y ~ 0)
  }
  full <- refit(rep(TRUE, ncol(x)))
  # The tests need a full-rank residual covariance: more residual degrees of
  # freedom than coordinates. Without it the rows are NA, with a warning.
  if (stats::df.residual(full) < d - 1) {
    cli::cli_warn(c(
      "The type III tests need at least {d - 1} residual degrees of freedom; this model has {stats::df.residual(full)}.",
      "i" = "The rows of {.field omnibus} are {.val {NA}}."
    ))
  }
  # A term whose columns are all aliased with the other terms adds nothing to
  # the fit, so it has no test: its row is NA, with a warning.
  reduced <- if (stats::df.residual(full) >= d - 1) {
    purrr::map(seq_along(labs), function(j) refit(asg != j))
  }
  aliased <- labs[purrr::map_lgl(reduced, function(m) m$rank == full$rank)]
  omnibus <- purrr::map(seq_along(labs), function(j) {
    if (is.null(reduced) || labs[j] %in% aliased) {
      return(tibble::tibble(term = labs[j], statistic = NA_real_,
                            approx_F = NA_real_, num_df = NA_real_,
                            den_df = NA_real_, p.value = NA_real_))
    }
    tab <- stats::anova(reduced[[j]], full, test = "Pillai")
    tibble::tibble(
      term = labs[j], statistic = tab[["Pillai"]][2],
      approx_F = tab[["approx F"]][2], num_df = tab[["num Df"]][2],
      den_df = tab[["den Df"]][2], p.value = tab[["Pr(>F)"]][2]
    )
  }) |>
    purrr::list_rbind()
  if (length(aliased) > 0) {
    cli::cli_warn(c(
      "The columns of {.var {aliased}} are aliased with the other terms of the model, so {?its/their} type III test{?s} cannot be computed.",
      "i" = "{cli::qty(length(aliased))}{?Its/Their} row{?s} of {.field omnibus} {?is/are} NA."
    ))
  }

  structure(
    c(list(model = model), out[c("parts", "total", "pivot", "covariates")],
      list(data = df, comp = comp, omnibus = omnibus)),
    class = "comp_dv"
  )
}

# The multilevel fit of comp_dv(): checks the grouping on the rows used, stacks
# the coordinates (one row per composition and coordinate, `ilr` and the factor
# `coord`, `.k` its number and `.obs` the composition), fits nlme::lme() with a
# pdSymm random intercept per level, varIdent and corSymm residuals, and
# computes the joint Wald F test of each term. The data stay out of the call
# while nlme fits, so an error of nlme prints a short call, and go into it
# afterwards, so update() and emmeans replay the fit anywhere. Returns
# list(model, data (the rows used), omnibus).
tc_dv_fit_mixed <- function(df, vars, labs, intercept, random, coords,
                            call = rlang::caller_env()) {
  rlang::check_installed("nlme", reason = "to fit `comp_dv()` with `random`.")
  reserved <- intersect(c(vars, random), c("ilr", "coord", ".k", ".obs"))
  if (length(reserved) > 0) {
    cli::cli_abort(
      "With {.arg random}, a column named {.val {reserved}} cannot enter the model: {.fn comp_dv} uses the name for the stacked coordinates.",
      call = call
    )
  }
  df <- df[stats::complete.cases(df[unique(c(vars, random))]), , drop = FALSE]
  # nlme splits an inner identifier found in two outer groups into two groups,
  # in silence.
  for (j in seq_along(random)[-1]) {
    n_outer <- tapply(as.character(df[[random[j - 1]]]),
                      as.character(df[[random[j]]]),
                      function(g) length(unique(g)))
    split_ids <- names(n_outer)[n_outer > 1]
    if (length(split_ids) > 0) {
      cli::cli_abort(c(
        "Each {.var {random[j]}} must belong to one {.var {random[j - 1]}}; {.val {split_ids}} belong{?s/} to several.",
        "i" = "If the labels of {.var {random[j]}} restart within each {.var {random[j - 1]}}, make them unique, for instance with {.code paste({random[j - 1]}, {random[j]})}."
      ), call = call)
    }
    # Two levels with the same groups split one variance between them, in
    # silence.
    if (length(unique(df[[random[j - 1]]])) == length(unique(df[[random[j]]]))) {
      cli::cli_abort(c(
        "Every {.var {random[j - 1]}} group holds a single {.var {random[j]}} group, so the two levels are the same grouping.",
        "i" = "Leave {.val {random[j - 1]}} out of {.arg random}."
      ), call = call)
    }
  }
  # With one row per group, the random intercepts cannot be told from the
  # residuals, and nlme fits such a model in silence.
  inner <- random[length(random)]
  if (all(table(as.character(df[[inner]])) == 1)) {
    cli::cli_abort(c(
      "Every {.var {inner}} group has a single row, so its random intercepts cannot be told from the residuals.",
      "i" = "Leave {.val {inner}} out of {.arg random}; with no other level, fit the model without {.arg random}."
    ), call = call)
  }

  n <- nrow(df)
  q <- length(coords)
  long <- data.frame(
    .obs = factor(rep(seq_len(n), each = q)),
    .k = rep(seq_len(q), times = n),
    coord = factor(rep(coords, times = n), levels = coords),
    ilr = as.vector(t(as.matrix(df[coords]))),
    df[rep(seq_len(n), each = q), unique(c(vars, random)), drop = FALSE],
    check.names = FALSE
  )
  rownames(long) <- NULL
  long[random] <- purrr::map(long[random], factor)

  # Every term enters crossed with `coord`; without an intercept the first
  # factor is coded in full, as lm() codes it.
  fixed_rhs <- paste0("coord:(", paste(labs, collapse = " + "), ")")
  env <- rlang::new_environment(list(.tc_data = long),
                                parent = topenv(environment()))
  fixed <- stats::terms(stats::as.formula(
    paste("ilr ~ 0 +", if (intercept) "coord +", fixed_rhs), env = env
  ))
  # A term computed from the data, such as poly(zbmi, 2), scale(zbmi) or
  # splines::ns(zbmi, 3), is computed once on the rows used, one per
  # composition, as the fit without `random` computes it, and not on the
  # stacked rows: the stacked terms carry the `predvars` of those rows, which
  # nlme, emmeans and update() then evaluate.
  per_comp <- attr(stats::model.frame(
    stats::reformulate(labs, intercept = intercept), data = df
  ), "terms")
  comp_vars <- as.list(attr(per_comp, "variables"))[-1]
  comp_pred <- as.list(attr(per_comp, "predvars"))[-1]
  attr(fixed, "predvars") <- as.call(c(
    quote(list),
    purrr::map(as.list(attr(fixed, "variables"))[-1], function(v) {
      i <- purrr::detect_index(comp_vars, identical, v)
      if (i > 0) comp_pred[[i]] else v
    })
  ))
  pd <- rlang::set_names(rep(list(quote(nlme::pdSymm(~ 0 + coord))),
                             length(random)), random)
  cor_form <- str2lang(paste("~ .k |", paste(c(random, ".obs"), collapse = "/")))
  model <- eval(rlang::call2(
    quote(nlme::lme), fixed = fixed, data = quote(.tc_data),
    random = rlang::call2("list", !!!pd),
    weights = quote(nlme::varIdent(form = ~ 1 | coord)),
    correlation = rlang::call2(quote(nlme::corSymm), form = cor_form),
    method = "REML", na.action = quote(stats::na.omit),
    control = quote(nlme::lmeControl(maxIter = 200, msMaxIter = 200,
                                     msMaxEval = 1000))
  ), env)
  # The stored call names nlme::lme(), not lme.formula(), which update() could
  # not find without nlme attached.
  model$call[[1]] <- quote(nlme::lme)
  model$call$data <- long

  # Each term's coefficients on every coordinate, tested jointly.
  beta <- nlme::fixef(model)
  v <- stats::vcov(model)
  lv <- tc_dv_lm_view(model, labs, df)
  asg <- attr(stats::model.matrix(lv$view), "assign")
  omnibus <- purrr::map(seq_along(labs), function(j) {
    cols <- as.vector(lv$idx[asg == j, , drop = FALSE])
    b <- beta[cols]
    w <- drop(crossprod(b, solve(v[cols, cols, drop = FALSE], b)))
    num_df <- length(cols)
    den_df <- min(model$fixDF$X[cols])
    tibble::tibble(term = labs[j], F = w / num_df, num_df = num_df,
                   den_df = den_df,
                   p.value = stats::pf(w / num_df, num_df, den_df,
                                       lower.tail = FALSE))
  }) |>
    purrr::list_rbind()
  list(model = model, data = df, omnibus = omnibus)
}

# The multivariate lm with the fixed part of a multilevel comp_dv() fit, on the
# rows it used, and `idx`, the position in fixef() of each of its coefficients
# (terms in rows, coordinates in columns). Its terms, coding and coefficient
# names are those of the stacked fit without the "coord<ilrJ>:" prefix, so the
# code written for the linear fit reads the multilevel one through it.
tc_dv_lm_view <- function(model, covariates, data) {
  beta <- nlme::fixef(model)
  coord_of <- as.integer(sub("^coordilr([0-9]+).*$", "\\1", names(beta)))
  coords <- tc_coord_names(max(coord_of) + 1L)
  intercept <- "coord" %in% attr(stats::terms(model), "term.labels")
  response <- str2lang(paste0("cbind(", paste(coords, collapse = ", "), ")"))
  view <- stats::lm(stats::reformulate(covariates, response = response,
                                       intercept = intercept),
                    data = data)
  row_of <- sub("^coordilr[0-9]+:?", "", names(beta))
  row_of[row_of == ""] <- "(Intercept)"
  rows <- rownames(stats::coef(view))
  idx <- matrix(NA_integer_, length(rows), length(coords),
                dimnames = list(rows, coords))
  idx[cbind(match(row_of, rows), coord_of)] <- seq_along(beta)
  if (anyNA(idx) || length(beta) != length(idx)) {
    cli::cli_abort(
      "The coefficients of the {.pkg nlme} fit do not match the terms of the model.",
      .internal = TRUE
    )
  }
  list(view = view, idx = idx)
}

#' Print a composition-as-outcome model
#'
#' Prints a [comp_dv()] fit: the parts and the total (with its unit label, when
#' one was declared), the covariates, the grouping levels with their numbers of
#' groups (with `random`) and the number of observations used, followed by the
#' fitted model with its data shown as `data`.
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
  multilevel <- !is.null(x$random)
  n <- if (multilevel) nrow(x$data) else stats::nobs(x$model)
  n_dropped <- nrow(x$comp$data_raw) - n
  dropped <- if (n_dropped > 0 && multilevel) {
    glue::glue(" ({n_dropped} with a missing covariate or grouping value left out)")
  } else if (n_dropped > 0) {
    glue::glue(" ({n_dropped} with a missing covariate left out)")
  } else {
    ""
  }
  parts_line <- glue::glue(
    "{glue::glue_collapse(tc_part_labels(x$parts, x$comp$labels), sep = ', ')} (total = {tc_with_units(x$total, x$comp$units)})"
  )
  covs_line <- glue::glue_collapse(x$covariates, sep = ", ")
  if (multilevel) {
    print(glue::glue("
<comp_dv> compositional multivariate linear mixed model
  Parts: {parts_line}
  Covariates: {covs_line}
  Random intercepts: {tc_dv_random_line(x$data, x$random)}
  Observations used: {n} compositions{dropped}
"))
  } else {
    print(glue::glue("
<comp_dv> compositional multivariate linear model
  Parts: {parts_line}
  Covariates: {covs_line}
  Observations used: {n}{dropped}
"))
  }
  cat("\n")
  # The call holds the fitting data, and with `random` the terms with their
  # `predvars`; show the name and the formula, so the printed call stays short.
  shown <- x$model
  shown$call$data <- quote(data)
  if (multilevel) shown$call$fixed <- stats::formula(x$model)
  print(shown)
  invisible(x)
}

# The grouping levels of a multilevel comp_dv() fit and their numbers of
# groups, for the print methods: "school (20 groups), id within school (240
# groups)".
tc_dv_random_line <- function(data, random) {
  n_groups <- purrr::map_int(random, function(v) length(unique(data[[v]])))
  within <- if (length(random) > 1) {
    c("", paste0(" within ", random[-length(random)]))
  } else {
    ""
  }
  glue::glue_collapse(glue::glue("{random}{within} ({n_groups} groups)"),
                      sep = ", ")
}
