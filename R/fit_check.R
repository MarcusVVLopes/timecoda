# Goodness-of-fit and residual diagnostics for comp_iv() and comp_dv() fits.
# fit_check.comp_iv() picks a tc_check_*() backend from the registry's
# `check_backend` field, and fit_check.comp_dv() always uses tc_check_mlm();
# every backend returns list(tests, raw, note), which new_fit_check() turns
# into the returned object.

#' Check the goodness of fit of a composition model
#'
#' Runs residual and goodness-of-fit diagnostics on a fitted [comp_iv()] or
#' [comp_dv()] model, with the diagnostic backend chosen from the model class.
#' Returns a `fit_check` list holding a tidy tibble of test statistics and the
#' raw backend object. With `plot = TRUE` it also draws the backend's
#' diagnostic plot and prints the report.
#'
#' @details The backend follows the model class:
#'   \describe{
#'     \item{`lm`, `glm`, `lmer`, `glmer`}{\pkg{DHARMa} simulation-based
#'       quantile residuals (KS uniformity, dispersion, and outlier tests).}
#'     \item{`cox`}{[survival::cox.zph()] (proportional-hazards test and
#'       Schoenfeld residual plots).}
#'     \item{ordinal `clm`}{\pkg{sure} surrogate residuals, drawn by
#'       \pkg{sure}'s own plot method as a Q-Q plot and a
#'       residuals-against-fitted plot, plus [ordinal::nominal_test()] (a
#'       likelihood-ratio test of proportional odds per term; Christensen,
#'       \pkg{ordinal}). The surrogate residuals are random draws made under a
#'       fixed seed (123) with the session's random state restored, so they
#'       repeat from call to call.}
#'     \item{robust `lmrob` / `rlmer`}{the robustness weights of the
#'       MM-estimate (Yohai 1987) or of the robust mixed fit (Koller 2016): the
#'       share of observations downweighted below 0.5 (half the full weight)
#'       and the smallest weight. A Shapiro-Wilk test of the residuals follows.}
#'     \item{mixed ordinal `clmm`, multinomial `mblogit`, mixed-effects Cox
#'       `coxme`}{fit statistics (AIC and log-likelihood) and a note only. No
#'       residual diagnostic is run for these classes, nor a proportional-odds
#'       test for `clmm` or a proportional-hazards test for `coxme`, and
#'       nothing is drawn. For `coxme` the log-likelihood is the penalized one
#'       that [stats::logLik()] returns, with the fit's effective degrees of
#'       freedom in the AIC. For an `mblogit` fit with a random effect, the
#'       convergence line shows \pkg{mclogit}'s own flag, which can read as
#'       converged although the inner iterations warned. The log-likelihood
#'       row is `NA`.}
#'     \item{`comp_dv` (multivariate `lm`)}{checks of the residuals as one
#'       multivariate sample: Mardia's (1970) skewness and kurtosis tests of
#'       multivariate normality, and the number of multivariate outliers. Below
#'       20 observations the skewness statistic carries Mardia's (1974)
#'       small-sample correction. The outliers are the observations whose
#'       robust Mahalanobis distance, computed by [robCompositions::outCoDa()]
#'       on the residuals (Filzmoser and Hron 2008), exceeds
#'       `sqrt(qchisq(0.975, D - 1))`. That search is random; it runs under a
#'       fixed seed (123) and then restores the session's random state, so the
#'       count repeats from call to call. The plot is one chi-square Q-Q plot:
#'       the residuals' squared Mahalanobis distances against their expected
#'       values under multivariate normality. None of these depends on the
#'       order of the parts, and no test or plot is made per part. When the
#'       residual covariance is singular (fewer residual degrees of freedom
#'       than parts minus one), the Mardia rows and the plot are left out with
#'       a note, and the outlier row likewise when the robust distances cannot
#'       be computed.}
#'     \item{`comp_dv` with `random` (\pkg{nlme})}{the same checks, first on
#'       the raw residuals within each composition (one row per composition),
#'       then on the estimated random intercepts of each grouping level (one
#'       row per group), with one Q-Q plot each. A level with fewer groups than
#'       parts is left out with a note, and its outlier row below
#'       `2 * (D - 1)` groups. The estimated random intercepts are shrunk
#'       towards zero, the more so in small groups, so their spread is smaller
#'       than that of the true group effects, and the tests on them are
#'       approximate.}
#'   }
#'   For a [comp_iv()] fit, the header of the printed report carries one line
#'   on the fit's convergence (`Convergence: converged` or
#'   `Convergence: NOT converged`) with the number of backend warnings
#'   captured at fit time. The line is left out when the backend reports no
#'   convergence state (`lm`, `cox` and `coxme` fits, and every [comp_dv()]
#'   fit). The same state is returned in the `convergence` element and has no
#'   row in `tests`.
#'
#'   \pkg{DHARMa}, \pkg{sure} (with \pkg{tinyplot} for its plots) and
#'   \pkg{robustlmm} are optional (Suggests) and checked at call time.
#'
#' @param object A `comp_iv` or `comp_dv` object.
#' @param plot Logical; if `TRUE` (default), draw the backend's diagnostic
#'   plot(s) and print the report. The tidy results are returned either way.
#'   The `clmm`, `mblogit` and `coxme` fits draw nothing.
#' @param ... Passed to [DHARMa::simulateResiduals()] for the DHARMa backend
#'   (e.g., `n`, the number of simulations, or `seed`); ignored by the other
#'   backends. DHARMa simulates under its own seed (123 by default) and then
#'   restores the session's random state. The results are therefore the same
#'   in a fresh session and after any [set.seed()]; only the arguments passed
#'   here, such as `seed` or `n`, change them.
#'
#' @return Invisibly, a `fit_check` object: a list with
#'   \describe{
#'     \item{`tests`}{a tibble with one row per check and columns `check`,
#'       `statistic`, `df` and `p.value` (`NA` where a check has none).}
#'     \item{`raw`}{the backend object: the \pkg{DHARMa} simulation, the
#'       [survival::cox.zph()] result, a list of the surrogate residuals and
#'       the [ordinal::nominal_test()] table (`clm`), or the robustness
#'       weights (`lmrob`, `rlmer`). For a [comp_dv()] fit it is a list of
#'       the residual matrix (`residuals`), the outlier table (`outliers`,
#'       with columns `.row`, `distance`, `limit` and `is_outlier`; `NULL`
#'       when the row is left out) and the points of the Q-Q plot (`qq`, with
#'       columns `.row`, `distance2` and `expected`; `NULL` when the plot is
#'       left out). With `random`, it also holds `levels`, one list per
#'       grouping level with the matrix of estimated random intercepts
#'       (`intercepts`) and the tables `outliers` and `qq`, with the group's
#'       label, `.group`, in place of `.row` (`NULL` for a level left out).
#'       It is `NULL` for `clmm`, `mblogit` and `coxme` fits. The
#'       diagnostic plot is drawn as a side effect of `plot = TRUE` and is not
#'       returned; `plot(x$raw)` re-draws it for the \pkg{DHARMa} and
#'       `cox.zph` backends only.}
#'     \item{`note`}{an explanatory note, or `NULL`.}
#'     \item{`backend`}{the backend used: `"dharma"`, `"coxzph"`,
#'       `"ordinal"`, `"robust"`, `"robust_mixed"`, `"limited"`, `"mlm"` or
#'       `"nlme"` (a [comp_dv()] fit with `random`).}
#'     \item{`model_type`}{the model class, `"mlm"` for a [comp_dv()] fit,
#'       `"lme"` for one with `random`.}
#'     \item{`convergence`}{for a [comp_iv()] fit, the fit's convergence
#'       state as [comp_iv()] stores it: a one-row tibble with `converged`
#'       (`TRUE`, `FALSE`, or `NA` when the backend reports none), `singular`
#'       and `n_warnings` (the number of backend warnings captured at fit
#'       time). It is `NULL` for a [comp_dv()] fit.}
#'     \item{`label`}{for a [comp_dv()] fit only, the model's name in the
#'       header of the printed report.}
#'   }
#'
#' @references
#' Christensen, R. H. B. ordinal: Regression models for ordinal data. R
#'   package. <https://CRAN.R-project.org/package=ordinal>
#'   \doi{10.32614/CRAN.package.ordinal}
#'
#' Dunn, P. K., & Smyth, G. K. (1996). Randomized quantile residuals.
#'   *Journal of Computational and Graphical Statistics*, 5(3), 236-244.
#'   \doi{10.1080/10618600.1996.10474708}
#'
#' Filzmoser, P., & Hron, K. (2008). Outlier detection for compositional data
#'   using robust methods. *Mathematical Geosciences*, 40, 233-248.
#'   \doi{10.1007/s11004-007-9141-5}
#'
#' Grambsch, P. M., & Therneau, T. M. (1994). Proportional hazards tests and
#'   diagnostics based on weighted residuals. *Biometrika*, 81(3), 515-526.
#'   \doi{10.1093/biomet/81.3.515}
#'
#' Greenwell, B. M., McCarthy, A. J., Boehmke, B. C., & Liu, D. (2018).
#'   Residuals and diagnostics for binary and ordinal regression models: An
#'   introduction to the sure package. *The R Journal*, 10(1).
#'   \doi{10.32614/RJ-2018-004}
#'
#' Hartig, F. DHARMa: Residual diagnostics for hierarchical (multi-level /
#'   mixed) regression models. R package.
#'   <https://CRAN.R-project.org/package=DHARMa>
#'   \doi{10.32614/CRAN.package.DHARMa}
#'
#' Koller, M. (2016). robustlmm: An R package for robust estimation of linear
#'   mixed-effects models. *Journal of Statistical Software*, 75(6), 1-24.
#'   \doi{10.18637/jss.v075.i06}
#'
#' Liu, D., & Zhang, H. (2018). Residuals and diagnostics for ordinal
#'   regression models: A surrogate approach. *Journal of the American
#'   Statistical Association*, 113(522), 845-854.
#'   \doi{10.1080/01621459.2017.1292915}
#'
#' Mardia, K. V. (1970). Measures of multivariate skewness and kurtosis with
#'   applications. *Biometrika*, 57(3), 519-530. \doi{10.1093/biomet/57.3.519}
#'
#' Mardia, K. V. (1974). Applications of some measures of multivariate
#'   skewness and kurtosis in testing normality and robustness studies.
#'   *Sankhya B*, 36(2), 115-128.
#'
#' Yohai, V. J. (1987). High breakdown-point and high efficiency robust
#'   estimates for regression. *The Annals of Statistics*, 15(2), 642-656.
#'   \doi{10.1214/aos/1176350366}
#'
#' @examples
#' cd <- declare_composition(timeuse, c("MVPA", "LPA", "SB", "SPT"),
#'                           closure = 1440)
#' m <- comp_iv(cd, outcome = "obesity", model = "glm", family = "binomial")
#' if (requireNamespace("DHARMa", quietly = TRUE)) {
#'   fc <- fit_check(m, plot = FALSE)
#'   fc$tests
#' }
#'
#' # A composition as the outcome
#' dv <- comp_dv(cd, covariates = c("sex", "zbmi"))
#' fit_check(dv, plot = FALSE)$tests
#'
#' @seealso [comp_iv()] and [comp_dv()], the model objects this diagnoses.
#' @export
fit_check <- function(object, plot = TRUE, ...) {
  if (!rlang::is_bool(plot)) {
    cli::cli_abort("{.arg plot} must be TRUE or FALSE, not {.obj_type_friendly {plot}}.")
  }
  UseMethod("fit_check")
}

#' @export
fit_check.default <- function(object, plot = TRUE, ...) {
  cli::cli_abort(
    "{.fn fit_check} works on {.cls comp_iv} or {.cls comp_dv} objects, not {.cls {class(object)[1]}}."
  )
}

#' @rdname fit_check
#' @export
fit_check.comp_iv <- function(object, plot = TRUE, ...) {
  backend <- tc_model_meta(object$model_type)$check_backend
  res <- switch(backend,
    dharma = tc_check_dharma(object$model, plot = plot, ...),
    coxzph = tc_check_coxzph(object$model, plot = plot),
    ordinal = tc_check_ordinal(object$model, plot = plot),
    robust = tc_check_robust(object$model, plot = plot),
    robust_mixed = tc_check_robust_mixed(object$model, plot = plot),
    tc_check_limited(object)
  )
  new_fit_check(res, backend = backend, model_type = object$model_type,
                display = plot, convergence = object$convergence)
}

#' @rdname fit_check
#' @export
fit_check.comp_dv <- function(object, plot = TRUE, ...) {
  if (is.null(object$random)) {
    res <- tc_check_mlm(stats::residuals(object$model), plot = plot)
    return(new_fit_check(res, backend = "mlm", model_type = "mlm", display = plot,
                         label = "multivariate linear model (comp_dv)"))
  }
  # A multilevel fit: the raw residuals within each composition (the stacked
  # rows reshaped by composition, in the order comp_dv() stacked them), then
  # each level's estimated random intercepts, a level being left out below
  # D groups (Mardia) and its outlier row below 2(D - 1) groups.
  model <- object$model
  coords <- tc_coord_names(length(object$parts))
  q <- length(coords)
  r <- stats::residuals(model, level = length(object$random))
  resid <- matrix(as.numeric(r), ncol = q, byrow = TRUE,
                  dimnames = list(rownames(object$data), coords))
  res <- tc_check_mlm(resid, plot = plot)
  re <- nlme::ranef(model)
  if (is.data.frame(re)) re <- list(re)
  names(re) <- object$random
  by_level <- purrr::imap(re, function(m, lev) {
    m <- as.matrix(m)
    colnames(m) <- coords
    if (nrow(m) < q + 1) {
      return(list(
        tests = tc_check_tibble(character(0)), raw = NULL,
        note = glue::glue(
          "Rows of the {lev} intercepts omitted: {nrow(m)} groups, and the Mardia rows need at least {q + 1}."
        )
      ))
    }
    tc_check_mlm(m, plot = plot, level = lev, outliers = nrow(m) >= 2 * q)
  })
  notes <- unlist(c(res$note, purrr::map(by_level, "note")))
  res <- list(
    tests = dplyr::bind_rows(c(list(res$tests), unname(purrr::map(by_level, "tests")))),
    raw = c(res$raw, list(levels = purrr::map(by_level, "raw"))),
    note = if (length(notes) > 0) paste(notes, collapse = " ")
  )
  new_fit_check(res, backend = "nlme", model_type = "lme", display = plot,
                label = "multivariate linear mixed model (comp_dv)")
}

# Constructor + print ----------------------------------------------------------

# Wrap a backend's list(tests, raw, note) as a fit_check, with the comp_iv
# fit's convergence tibble (NULL for comp_dv); print it when the diagnostic
# plot was requested. `label` names a model outside the registry, so a
# comp_iv report keeps exactly the elements it had.
new_fit_check <- function(res, backend, model_type, display,
                          convergence = NULL, label = NULL) {
  out <- list(tests = res$tests, raw = res$raw, note = res$note,
              backend = backend, model_type = model_type,
              convergence = convergence)
  if (!is.null(label)) out$label <- label
  out <- structure(out, class = "fit_check")
  if (isTRUE(display)) print(out)
  invisible(out)
}

#' @export
print.fit_check <- function(x, ...) {
  label <- if (is.null(x$label)) tc_report_meta(x$model_type)$label else x$label
  # The header, backend and note lines each end in a space; `{' '}` keeps it
  # where the line would otherwise end in whitespace.
  print(glue::glue("
<fit_check> {label}{' '}
  Backend: {x$backend}{' '}
"))
  # comp_iv fits only, and only where the backend reports a state (lm, cox
  # and coxme report none).
  status <- x$convergence
  if (!is.null(status) && !is.na(status$converged)) {
    state <- if (isTRUE(status$converged)) "converged" else "NOT converged"
    n <- status$n_warnings
    s <- if (n == 1) "" else "s"
    print(glue::glue("  Convergence: {state} ({n} backend warning{s})"))
  }
  if (!is.null(x$note)) print(glue::glue("  Note: {x$note} "))
  if (nrow(x$tests) > 0) {
    cat("\n")
    print(x$tests)
  }
  invisible(x)
}

# Evaluate `expr` under a fixed seed and put the session's random state back,
# so a randomized diagnostic gives the same result in a fresh session and after
# any set.seed(). The state is created first when the session has none.
tc_with_seed <- function(expr, seed = 123) {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    stats::runif(1)
  }
  old_seed <- get(".Random.seed", envir = globalenv())
  on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  set.seed(seed)
  expr
}

# A tidy one-check-per-row tibble with the package's fixed columns.
tc_check_tibble <- function(check, statistic = NA_real_, df = NA_real_,
                            p.value = NA_real_) {
  tibble::tibble(
    check = check,
    statistic = as.numeric(statistic),
    df = as.numeric(df),
    p.value = as.numeric(p.value)
  )
}

# Backends ---------------------------------------------------------------------

# DHARMa simulation-based quantile residuals: works for lm/glm/lmer/glmer.
tc_check_dharma <- function(model, plot = TRUE, n = 250, ...) {
  rlang::check_installed("DHARMa", reason = "for residual diagnostics of this model.")
  # One seeded block holds the simulation and the three tests: DHARMa seeds
  # its own simulation (123 unless `seed` is passed) and puts the state back,
  # so the bootstrapped outlier test would otherwise draw from whatever the
  # session's stream was. tc_with_seed() also makes sure a state exists first,
  # since DHARMa draws once after seeding when the session has none.
  res <- tc_with_seed({
    sr <- DHARMa::simulateResiduals(model, n = n, plot = FALSE, ...)
    list(
      sr = sr,
      u = DHARMa::testUniformity(sr, plot = FALSE),
      d = DHARMa::testDispersion(sr, plot = FALSE),
      o = DHARMa::testOutliers(sr, plot = FALSE)
    )
  })
  if (isTRUE(plot)) graphics::plot(res$sr)
  tests <- tc_check_tibble(
    check = c("KS uniformity", "Dispersion", "Outliers"),
    statistic = c(res$u$statistic, res$d$statistic, res$o$statistic),
    p.value = c(res$u$p.value, res$d$p.value, res$o$p.value)
  )
  list(tests = tests, raw = res$sr, note = NULL)
}

# survival::cox.zph proportional-hazards test + Schoenfeld residual plots.
tc_check_coxzph <- function(model, plot = TRUE) {
  z <- survival::cox.zph(model)
  if (isTRUE(plot)) graphics::plot(z)
  tab <- z$table
  tests <- tc_check_tibble(
    check = paste0("Proportional hazards: ", rownames(tab)),
    statistic = tab[, "chisq"], df = tab[, "df"], p.value = tab[, "p"]
  )
  list(tests = tests, raw = z, note = NULL)
}

# Ordinal clm: sure surrogate-residual plot + ordinal::nominal_test (the
# proportional-odds assumption). nominal_test's first row is the baseline model
# (no LR test), so only the per-term rows carry a p-value.
tc_check_ordinal <- function(model, plot = TRUE) {
  rlang::check_installed("sure", version = "0.3.0",
                         reason = "for ordinal surrogate residuals.")
  # Surrogate residuals are random draws: seeded, so a call is reproducible.
  sres <- tc_with_seed(sure::resids(model))
  if (isTRUE(plot)) {
    # sure's own plot() method (a Q-Q plot against the distribution the link
    # implies, and residuals against the fitted mean) draws with tinyplot.
    rlang::check_installed("tinyplot",
                           reason = "to draw the surrogate-residual plots.")
    graphics::plot(sres, what = c("qq", "fitted"), fit = model)
  }
  # Proportional-odds LR test, refitting once per term through the stored call.
  nt <- tryCatch(ordinal::nominal_test(model), error = function(e) NULL)
  po_rows <- tc_check_tibble(character(0))
  if (!is.null(nt)) {
    p_col <- grep("^Pr", names(nt), value = TRUE)[1]
    keep <- which(!is.na(nt[[p_col]]))
    if (length(keep) > 0) {
      po_rows <- tc_check_tibble(
        check = paste0("Proportional odds: ", rownames(nt)[keep]),
        statistic = nt[["LRT"]][keep], df = nt[["Df"]][keep],
        p.value = nt[[p_col]][keep]
      )
    }
  }
  note <- if (is.null(nt)) {
    "The proportional-odds test could not be run for this fit; re-run with `plot = TRUE` to inspect the surrogate-residual plot."
  } else if (nrow(po_rows) == 0) {
    "The proportional-odds test returned no estimable term; re-run with `plot = TRUE` to inspect the surrogate-residual plot."
  } else {
    "Proportional-odds rows: likelihood-ratio test of each term against a model letting its effect vary across the outcome thresholds; a small p-value is evidence that the proportional-odds assumption fails for that term."
  }
  fit_rows <- tc_check_tibble(
    check = c("AIC", "log-likelihood"),
    statistic = c(stats::AIC(model), as.numeric(stats::logLik(model)))
  )
  tests <- dplyr::bind_rows(po_rows, fit_rows)
  list(tests = tests, raw = list(surrogate = sres, nominal_test = nt),
       note = note)
}

# Robust lmrob: summarize the robustness weights (which observations the robust
# fit downweighted) plus a residual-normality check.
tc_check_robust <- function(model, plot = TRUE) {
  w <- model$rweights
  if (isTRUE(plot)) {
    tryCatch(graphics::plot(model, which = c(2, 3), ask = FALSE),
             error = function(e) NULL)
  }
  tc_check_robust_weights(w, stats::residuals(model))
}

# Robust rlmer: residual robustness weights (w_e) from robustlmm.
tc_check_robust_mixed <- function(model, plot = TRUE) {
  rlang::check_installed("robustlmm", reason = "for robust mixed-model diagnostics.")
  w <- robustlmm::getME(model, "w_e")
  if (isTRUE(plot)) {
    tryCatch(print(graphics::plot(model)), error = function(e) NULL)
  }
  tc_check_robust_weights(w, stats::residuals(model))
}

# Weight summary and residual Shapiro-Wilk test shared by both robust backends;
# the Shapiro-Wilk row is omitted when shapiro.test() refuses the residuals
# (fewer than 3 or more than 5000 of them, or all identical).
tc_check_robust_weights <- function(w, resid) {
  sw <- tryCatch(stats::shapiro.test(resid), error = function(e) NULL)
  tests <- tc_check_tibble(
    check = c("Downweighted obs (weight < 0.5)", "Minimum robustness weight"),
    statistic = c(mean(w < 0.5), min(w))
  )
  if (!is.null(sw)) {
    tests <- dplyr::bind_rows(
      tests,
      tc_check_tibble("Residual normality (Shapiro-Wilk)",
                      statistic = sw$statistic, p.value = sw$p.value)
    )
  }
  list(tests = tests, raw = w, note = NULL)
}

# Any registry row whose `check_backend` is "limited" (the default): AIC and
# log-likelihood rows plus the row's `limited_note`, or a generic one.
tc_check_limited <- function(object) {
  model <- object$model
  tests <- tc_check_tibble(
    check = c("AIC", "log-likelihood"),
    statistic = c(stats::AIC(model), as.numeric(stats::logLik(model)))
  )
  note <- tc_model_meta(object$model_type)$limited_note
  if (is.null(note)) {
    note <- "Residual diagnostics are not available for this model type; only fit statistics are reported."
  }
  list(tests = tests, raw = NULL, note = note)
}

# The multivariate checks of comp_dv(): a matrix of residuals in ILR
# coordinates is checked as one sample, so no row depends on the ILR basis or
# the order of the parts. Mardia's skewness and kurtosis, a robust outlier
# count, and one chi-square Q-Q plot of the squared Mahalanobis distances. A
# row that cannot be computed (singular covariance, too few rows) is left out
# with a note. With `level`, `x` holds a grouping level's estimated random
# intercepts, one row per group: the rows, the note and the plot name it, the
# tables carry `.group` (the group's label) in place of `.row`, and
# `outliers = FALSE` leaves the outlier row out with a note.
tc_check_mlm <- function(x, plot = TRUE, level = NULL, outliers = TRUE) {
  p <- ncol(x)
  intercepts <- !is.null(level)
  what <- if (intercepts) glue::glue("the {level} random intercepts") else "the residuals"
  id <- if (intercepts) {
    list(.group = rownames(x))
  } else {
    # The residual rows are named by their input row, so a row the model left
    # out (a missing covariate) keeps every later `.row` aligned.
    list(.row = as.integer(rownames(x)))
  }
  check <- if (intercepts) {
    c(glue::glue("Mardia skewness ({level} intercepts)"),
      glue::glue("Mardia kurtosis ({level} intercepts)"),
      glue::glue("Outlying {level} groups"))
  } else {
    c("Mardia skewness", "Mardia kurtosis", "Residual outliers")
  }
  mard <- tryCatch(tc_mardia(x), error = identity)
  # The rows are already ILR coordinates, hence coda = FALSE. A warning from
  # the MCD fit (too few rows) omits the row, as an error does.
  outl <- if (outliers) {
    tc_with_seed(tryCatch({
      res <- robCompositions::outCoDa(x, quantile = 0.975, coda = FALSE)
      if (anyNA(res$mahalDist)) {
        cli::cli_abort("the robust covariance estimate is singular")
      }
      res
    }, error = identity, warning = identity))
  }

  notes <- NULL
  qq <- NULL
  if (inherits(mard, "condition")) {
    notes <- if (intercepts) {
      glue::glue(
        "Mardia rows and plot of {what} omitted: their covariance is singular ({conditionMessage(mard)})."
      )
    } else {
      paste0(
        "Mardia rows and plot omitted: the residual covariance is singular (",
        conditionMessage(mard), ")."
      )
    }
    tests <- tc_check_tibble(character(0))
  } else {
    tests <- tc_check_tibble(
      check = check[1:2],
      statistic = c(mard$skew_stat, mard$kurt_stat),
      df = c(mard$skew_df, NA_real_),
      p.value = c(mard$skew_p, mard$kurt_p)
    )
    # Ordered squared distances against chi-square quantiles on D - 1 df.
    ord <- order(mard$distance2)
    qq <- dplyr::bind_cols(
      tibble::as_tibble(purrr::map(id, function(v) v[ord])),
      tibble::tibble(
        distance2 = mard$distance2[ord],
        expected = stats::qchisq(stats::ppoints(nrow(x)), df = p)
      )
    )
  }
  out_tab <- NULL
  if (!outliers) {
    notes <- c(notes, glue::glue(
      "Outlying {level} groups row omitted: {nrow(x)} groups, and the robust distances need at least {2 * p}."
    ))
  } else if (inherits(outl, "condition")) {
    notes <- c(notes, if (intercepts) {
      glue::glue(
        "Outlying {level} groups row omitted: outCoDa() could not compute robust distances ({conditionMessage(outl)})."
      )
    } else {
      paste0(
        "Residual outlier row omitted: outCoDa() could not compute robust distances (",
        conditionMessage(outl), ")."
      )
    })
  } else {
    out_tab <- dplyr::bind_cols(
      tibble::as_tibble(id),
      tibble::tibble(
        distance = as.numeric(outl$mahalDist),
        limit = outl$limit,
        is_outlier = as.logical(outl$outlierIndex)
      )
    )
    tests <- dplyr::bind_rows(
      tests,
      tc_check_tibble(check[3], statistic = sum(out_tab$is_outlier))
    )
  }
  if (isTRUE(plot) && !is.null(qq)) {
    graphics::plot(
      qq$expected, qq$distance2,
      xlab = glue::glue("Chi-square quantile ({p} df)"),
      ylab = glue::glue("Squared Mahalanobis distance of {what}"),
      main = glue::glue("Chi-square Q-Q plot of {what}")
    )
    graphics::abline(0, 1, lty = 2)
  }
  raw <- if (intercepts) {
    list(intercepts = x, outliers = out_tab, qq = qq)
  } else {
    list(residuals = x, outliers = out_tab, qq = qq)
  }
  list(
    tests = tests,
    raw = raw,
    note = if (length(notes) > 0) paste(notes, collapse = " ")
  )
}

# Mardia's (1970) multivariate skewness and kurtosis test for an n x p matrix,
# from whitened rows so no n x n matrix is formed; below 20 rows the skewness
# statistic carries Mardia's (1974) correction. Also returns each row's
# squared Mahalanobis distance from the mean, for the Q-Q plot.
tc_mardia <- function(x) {
  x <- as.matrix(x)
  n <- nrow(x)
  p <- ncol(x)
  xc <- scale(x, center = TRUE, scale = FALSE)
  # Whitened rows z_i: crossprod(z) / n = I, so z_i . z_j = g_ij, Mardia's
  # (x_i - m)' S^-1 (x_j - m) with the MLE covariance S. Factoring S^-1, not
  # S, keeps solve()'s error on a singular S, which chol(S) can miss.
  z <- xc %*% t(chol(solve(crossprod(xc) / n)))
  # sum_ij g_ij^3 = sum_klm (sum_i z_ik z_il z_im)^2, one p x p slice per k.
  b1 <- sum(purrr::map_dbl(seq_len(p), function(k) {
    sum(crossprod(z * z[, k], z)^2)
  })) / n^2
  distance2 <- rowSums(z^2)
  b2 <- mean(distance2^2)
  small_n <- if (n < 20) {
    (p + 1) * (n + 1) * (n + 3) / (n * ((n + 1) * (p + 1) - 6))
  } else {
    1
  }
  skew_stat <- n * small_n * b1 / 6
  skew_df <- p * (p + 1) * (p + 2) / 6
  kurt_stat <- (b2 - p * (p + 2)) * sqrt(n / (8 * p * (p + 2)))
  list(
    skew_stat = skew_stat, skew_df = skew_df,
    skew_p = stats::pchisq(skew_stat, df = skew_df, lower.tail = FALSE),
    kurt_stat = kurt_stat,
    kurt_p = 2 * stats::pnorm(-abs(kurt_stat)),
    distance2 = as.numeric(distance2)
  )
}
