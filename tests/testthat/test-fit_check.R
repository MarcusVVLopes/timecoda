# fit_check() goodness-of-fit diagnostics. Diagnostic backends are optional
# (Suggests), so each backend test skips when its package is absent. Plotting is
# a side effect; setup.R opens a null device so plots don't pollute the run.

parts <- c("MVPA", "LPA", "SB", "SPT")

make_fixture <- function(seed = 1) {
  set.seed(seed)
  d <- timeuse
  p <- tc_comp_df(declare_composition(d, parts, closure = 1440))
  lp <- 0.9 * log(p$MVPA / p$SB) - 0.4 * log(p$LPA / p$SPT) +
    as.numeric(d$school) * 0.1
  d$grade <- ordered(cut(lp + stats::rnorm(nrow(d)), 4, labels = FALSE))
  d$catf <- factor(ifelse(lp + stats::rnorm(nrow(d)) < -0.3, "lo",
                          ifelse(lp + stats::rnorm(nrow(d)) > 0.3, "hi", "mid")))
  d$rz <- lp + stats::rnorm(nrow(d))
  declare_composition(d, parts, closure = 1440)
}
cd <- make_fixture()

expect_fit_check <- function(fc, backend) {
  expect_s3_class(fc, "fit_check")
  expect_identical(fc$backend, backend)
  expect_s3_class(fc$tests, "tbl_df")
  expect_setequal(names(fc$tests), c("check", "statistic", "df", "p.value"))
}

test_that("registry assigns a check backend to every model type", {
  expect_identical(tc_model_meta("glm")$check_backend, "dharma")
  expect_identical(tc_model_meta("cox")$check_backend, "coxzph")
  expect_identical(tc_model_meta("clm")$check_backend, "ordinal")
  expect_identical(tc_model_meta("clmm")$check_backend, "limited")
  expect_identical(tc_model_meta("lmrob")$check_backend, "robust")
  expect_identical(tc_model_meta("rlmer")$check_backend, "robust_mixed")
  expect_identical(tc_model_meta("mblogit")$check_backend, "limited")
})

test_that("fit_check rejects non-model input", {
  expect_error(fit_check(1:5), "comp_iv|comp_dv")
})

test_that("DHARMa backend: glm / lm / lmer", {
  skip_if_not_installed("DHARMa")
  m <- comp_iv(cd, "obesity", model = "glm", family = "binomial")
  fc <- fit_check(m, plot = FALSE)
  expect_fit_check(fc, "dharma")
  # the table holds the backend's own checks; convergence is its own element
  expect_identical(fc$tests$check, c("KS uniformity", "Dispersion", "Outliers"))
  expect_identical(fc$convergence, m$convergence)
  expect_s3_class(fc$raw, "DHARMa")
  # plotting path runs without error (null device from setup.R)
  expect_no_error(quiet_smooth(fit_check(m, plot = TRUE)))

  ml <- comp_iv(cd, "zbmi", model = "lmer", random = "school")
  expect_fit_check(fit_check(ml, plot = FALSE), "dharma")
})

test_that("cox backend: proportional-hazards test with a GLOBAL row", {
  m <- comp_iv(cd, time = "time", event = "event", model = "cox")
  fc <- fit_check(m, plot = FALSE)
  expect_fit_check(fc, "coxzph")
  expect_true(any(grepl("GLOBAL", fc$tests$check)))
  # one row per ilr term plus GLOBAL
  expect_equal(nrow(fc$tests), length(parts) - 1 + 1)
})

test_that("ordinal backend: surrogate residuals + fit stats", {
  skip_if_not_installed("sure")
  skip_if_not_installed("ordinal")
  m <- comp_iv(cd, "grade", model = "clm")
  fc <- fit_check(m, plot = FALSE)
  expect_fit_check(fc, "ordinal")
  expect_true("AIC" %in% fc$tests$check)
  expect_true(is.numeric(fc$raw$surrogate) &&
                length(fc$raw$surrogate) == nrow(cd$data_raw))
  expect_true(is.character(fc$note) && grepl("Proportional-odds", fc$note))
  expect_match(fc$note, "is evidence that", fixed = TRUE)
  expect_no_match(fc$note, "means", fixed = TRUE)
  # The surrogate draws repeat and leave the session's random stream alone.
  set.seed(42)
  before <- .Random.seed
  again <- fit_check(m, plot = FALSE)
  expect_identical(.Random.seed, before)
  expect_identical(again$raw$surrogate, fc$raw$surrogate)
})

test_that("ordinal backend: the proportional-odds test has a row per ILR coordinate", {
  skip_if_not_installed("sure")
  skip_if_not_installed("ordinal")
  m <- comp_iv(cd, "grade", model = "clm")
  fc <- fit_check(m, plot = FALSE)
  po <- fc$tests[grepl("^Proportional odds: ", fc$tests$check), ]
  expect_identical(po$check, paste0("Proportional odds: ilr", 1:3))
  expect_true(all(is.finite(po$p.value)))
  # The same test run directly on the pivot coordinates. The data go into the
  # call itself, so the refits inside nominal_test() can find them.
  direct <- ordinal::nominal_test(do.call(
    ordinal::clm,
    list(formula = grade ~ ilr1 + ilr2 + ilr3, data = m$data, Hess = TRUE)
  ))
  expect_equal(po$p.value, direct[["Pr(>Chi)"]][-1], tolerance = 1e-6)
})

test_that("robust backends: weight summaries for lmrob and rlmer", {
  skip_if_not_installed("robustbase")
  lr <- comp_iv(cd, "rz", model = "lmrob")
  fc <- fit_check(lr, plot = FALSE)
  expect_fit_check(fc, "robust")
  expect_true(any(grepl("robustness weight", fc$tests$check, ignore.case = TRUE)))

  skip_if_not_installed("robustlmm")
  rl <- comp_iv(cd, "rz", model = "rlmer", random = "school")
  expect_fit_check(fit_check(rl, plot = FALSE), "robust_mixed")
})

test_that("limited backends (clmm, mblogit) return fit stats + a note", {
  skip_if_not_installed("ordinal")
  cm <- comp_iv(cd, "grade", model = "clmm", random = "school")
  fc <- fit_check(cm, plot = FALSE)
  expect_fit_check(fc, "limited")
  # fit stats only; the convergence state is its own element
  expect_identical(fc$tests$check, c("AIC", "log-likelihood"))
  expect_identical(fc$convergence, cm$convergence)
  expect_true(is.character(fc$note) && grepl("clmm|mixed ordinal", fc$note))

  skip_if_not_installed("mclogit")
  mb <- suppressWarnings(comp_iv(cd, "catf", model = "mblogit"))
  fcm <- fit_check(mb, plot = FALSE)
  expect_fit_check(fcm, "limited")
  expect_true(grepl("multinomial", fcm$note))
})

test_that("the convergence line is omitted for lm and reads NOT converged for a failed fit", {
  skip_if_not_installed("DHARMa")
  m <- comp_iv(cd, "zbmi", model = "lm")
  fc <- fit_check(m, plot = FALSE)
  expect_identical(fc$convergence, m$convergence)
  expect_true(is.na(fc$convergence$converged))
  expect_false(any(grepl("Convergence", fc$tests$check)))
  expect_false(any(grepl("Convergence", utils::capture.output(print(fc)))))

  ok <- fit_check(comp_iv(cd, "obesity", model = "glm", family = "binomial"),
                  plot = FALSE)
  expect_identical(utils::capture.output(print(ok))[3],
                   "  Convergence: converged (0 backend warnings)")

  starved <- suppressWarnings(
    comp_iv(cd, "obesity", model = "glm", family = "binomial",
            model_args = list(control = stats::glm.control(maxit = 1)))
  )
  fcs <- suppressWarnings(fit_check(starved, plot = FALSE))
  expect_false(any(grepl("Convergence", fcs$tests$check)))
  expect_identical(fcs$convergence, starved$convergence)
  n <- starved$convergence$n_warnings
  expect_identical(
    utils::capture.output(print(fcs))[3],
    paste0("  Convergence: NOT converged (", n, " backend warning",
           if (n == 1) "" else "s", ")")
  )
  # one warning reads in the singular
  one <- fcs
  one$convergence$n_warnings <- 1L
  expect_identical(utils::capture.output(print(one))[3],
                   "  Convergence: NOT converged (1 backend warning)")
})

test_that("n sets the number of DHARMa simulations", {
  skip_if_not_installed("DHARMa")
  m <- comp_iv(cd, "zbmi", model = "lm")
  expect_equal(fit_check(m, plot = FALSE, n = 50)$raw$nSim, 50)
  expect_equal(fit_check(m, plot = FALSE)$raw$nSim, 250)
})

test_that("print() reports the model, backend and note", {
  skip_if_not_installed("DHARMa")
  fc <- fit_check(comp_iv(cd, "zbmi", model = "lm"), plot = FALSE)
  out <- utils::capture.output(print(fc))
  expect_identical(out[1:3], c(
    "<fit_check> linear model ",
    "  Backend: dharma ",
    ""
  ))
  expect_false(any(grepl("Plot:", out)))
  expect_false(any(grepl("Note:", out)))
  expect_true(any(grepl("KS uniformity", out)))

  skip_if_not_installed("ordinal")
  fcl <- fit_check(comp_iv(cd, "grade", model = "clmm", random = "school"), plot = FALSE)
  lim_out <- utils::capture.output(print(fcl))
  expect_match(lim_out[3], "^  Convergence: ")
  expect_identical(lim_out[4], paste0("  Note: ", fcl$note, " "))
})

test_that("plot = TRUE prints the report; plot = FALSE prints nothing", {
  skip_if_not_installed("DHARMa")
  m <- comp_iv(cd, "obesity", model = "glm", family = "binomial")
  expect_identical(utils::capture.output(fit_check(m, plot = FALSE)), character(0))
  shown <- utils::capture.output(quiet_smooth(fit_check(m, plot = TRUE)))
  expect_identical(shown[1], "<fit_check> generalized linear model ")
})

test_that("plot = TRUE runs on the cox, ordinal, robust and limited backends", {
  m_cox <- comp_iv(cd, time = "time", event = "event", model = "cox")
  expect_no_error(utils::capture.output(fit_check(m_cox, plot = TRUE)))

  skip_if_not_installed("ordinal")
  cm <- comp_iv(cd, "grade", model = "clmm", random = "school")
  utils::capture.output(fc_plot <- fit_check(cm, plot = TRUE))
  expect_identical(fc_plot$tests, fit_check(cm, plot = FALSE)$tests)

  skip_if_not_installed("sure")
  m_clm <- comp_iv(cd, "grade", model = "clm")
  expect_no_error(utils::capture.output(fit_check(m_clm, plot = TRUE)))

  skip_if_not_installed("robustbase")
  lr <- comp_iv(cd, "rz", model = "lmrob")
  expect_no_error(utils::capture.output(fit_check(lr, plot = TRUE)))

  skip_if_not_installed("robustlmm")
  rl <- comp_iv(cd, "rz", model = "rlmer", random = "school")
  expect_no_error(utils::capture.output(fit_check(rl, plot = TRUE)))
})

test_that("plot must be a single TRUE or FALSE", {
  m <- comp_iv(cd, "zbmi", model = "lm")
  bad <- list("yes", 1, c(TRUE, FALSE))
  purrr::walk(bad, function(v) {
    expect_error(fit_check(m, plot = v), "plot. must be TRUE or FALSE, not")
  })
})

test_that("seed reaches DHARMa, whose own default seed is 123", {
  skip_if_not_installed("DHARMa")
  m <- comp_iv(cd, "zbmi", model = "lm")
  s1 <- fit_check(m, plot = FALSE, seed = 1)$tests
  s2 <- fit_check(m, plot = FALSE, seed = 2)$tests
  expect_false(identical(s1, s2))
  expect_identical(fit_check(m, plot = FALSE, seed = 123)$tests,
                   fit_check(m, plot = FALSE)$tests)
})

test_that("DHARMa results do not depend on whether the session has drawn a random number", {
  skip_if_not_installed("DHARMa")
  m <- comp_iv(cd, "obesity", model = "glm", family = "binomial",
               covariates = c("sex", "zbmi"))
  set.seed(1)
  used <- fit_check(m, plot = FALSE)$tests
  # A fresh session has no random state; DHARMa used to draw once more there.
  rm(".Random.seed", envir = globalenv())
  fresh <- fit_check(m, plot = FALSE)$tests
  expect_identical(fresh, used)
  set.seed(99)
  expect_identical(fit_check(m, plot = FALSE)$tests, used)
})

test_that("the bootstrapped outlier test runs under the fixed seed as well", {
  skip_if_not_installed("DHARMa")
  d <- timeuse
  d$count <- as.integer(round(exp(pmin(pmax(d$zbmi, -3), 3))))
  fit <- comp_iv(declare_composition(d, parts, closure = 1440), "count",
                 model = "glmer", family = "poisson", random = "school")
  set.seed(1)
  t1 <- fit_check(fit, plot = FALSE)$tests
  set.seed(2)
  t2 <- fit_check(fit, plot = FALSE)$tests
  # Only a fit with outliers exercises the bootstrap.
  expect_gt(t1$statistic[t1$check == "Outliers"], 0)
  expect_identical(t1, t2)
})

# comp_dv: the multivariate linear model -------------------------------------

dv <- comp_dv(declare_composition(timeuse, parts, closure = 1440),
              covariates = c("sex", "region", "zbmi"))

test_that("a comp_dv fit gets the Mardia and outlier rows, and no row per part", {
  fc <- fit_check(dv, plot = FALSE)
  expect_fit_check(fc, "mlm")
  expect_identical(fc$model_type, "mlm")
  expect_identical(fc$tests$check,
                   c("Mardia skewness", "Mardia kurtosis", "Residual outliers"))
  expect_equal(fc$tests$df[1], 3 * 4 * 5 / 6)
  expect_false(any(grepl(paste(parts, collapse = "|"), fc$tests$check)))
  expect_null(fc$convergence)
  expect_identical(nrow(fc$raw$outliers), 300L)
  expect_identical(fc$tests$statistic[3], as.numeric(sum(fc$raw$outliers$is_outlier)))
})

test_that("a fit with 2 residual degrees of freedom omits the rows with a note", {
  d <- timeuse[1:5, ]
  d$sex <- factor(c("female", "male", "female", "male", "female"))
  d$x <- c(0.3, -1.2, 0.8, 1.9, -0.4)
  expect_warning(
    small <- comp_dv(declare_composition(d, parts, closure = 1440),
                     covariates = c("sex", "x")),
    "at\\s+least\\s+3\\s+residual"
  )
  expect_true(all(is.na(small$omnibus$statistic)))
  expect_identical(stats::df.residual(small$model), 2L)
  expect_no_error(fc <- fit_check(small, plot = FALSE))
  expect_false(any(c("Mardia skewness", "Mardia kurtosis", "Residual outliers") %in%
                     fc$tests$check))
  expect_match(fc$note, "Mardia rows and plot omitted")
  expect_match(fc$note, "Residual outlier row omitted")
  expect_null(fc$raw$qq)
})

test_that("print() of a comp_dv check shows its label and no convergence line", {
  out <- capture.output(fit_check(dv, plot = FALSE) |> print())
  expect_match(out[1], "<fit_check> multivariate linear model (comp_dv)", fixed = TRUE)
  expect_true(any(grepl("Backend: mlm", out, fixed = TRUE)))
  expect_false(any(grepl("Convergence", out, fixed = TRUE)))
})

test_that("the Mardia rows do not depend on the order of the parts", {
  dv_rev <- comp_dv(declare_composition(timeuse, rev(parts), closure = 1440),
                    covariates = c("sex", "region", "zbmi"))
  t1 <- fit_check(dv, plot = FALSE)$tests
  t2 <- fit_check(dv_rev, plot = FALSE)$tests
  expect_equal(t2[1:2, ], t1[1:2, ], tolerance = 1e-8)
})

test_that("the default method's error names both model classes", {
  expect_error(fit_check(list()), "<comp_iv> or <comp_dv> objects, not <list>",
               fixed = TRUE)
})

test_that("the comp_dv plot is one chi-square Q-Q figure of the squared distances", {
  fc <- fit_check(dv, plot = FALSE)
  qq <- fc$raw$qq
  expect_named(qq, c(".row", "distance2", "expected"))
  expect_identical(nrow(qq), 300L)
  expect_false(is.unsorted(qq$distance2))
  expect_equal(qq$expected, stats::qchisq(stats::ppoints(300), df = 3))
  # The mean squared distance with the maximum-likelihood covariance is D - 1.
  expect_equal(mean(qq$distance2), 3, tolerance = 1e-10)
  dir <- withr::local_tempdir()
  grDevices::png(file.path(dir, "page%03d.png"))
  capture.output(fit_check(dv, plot = TRUE))
  grDevices::dev.off()
  expect_length(list.files(dir, pattern = "^page"), 1L)
})

# comp_dv with random: the multivariate linear mixed model ---------------------

if (requireNamespace("nlme", quietly = TRUE)) {
  w_parts <- c("SPT", "SB", "LPA", "MVPA")
  dv_w <- comp_dv(declare_composition(timeuse_waves, w_parts, closure = 1440),
                  covariates = c("wave", "sex", "zbmi"), random = "id")
}

test_that("a fit with random gets rows for the residuals and for each level's intercepts", {
  skip_if_not_installed("nlme")
  fc <- fit_check(dv_w, plot = FALSE)
  expect_fit_check(fc, "nlme")
  expect_identical(fc$model_type, "lme")
  expect_identical(fc$label, "multivariate linear mixed model (comp_dv)")
  expect_identical(fc$tests$check, c(
    "Mardia skewness", "Mardia kurtosis", "Residual outliers",
    "Mardia skewness (id intercepts)", "Mardia kurtosis (id intercepts)",
    "Outlying id groups"
  ))
  expect_named(fc$raw, c("residuals", "outliers", "qq", "levels"))
  expect_named(fc$raw$levels$id, c("intercepts", "outliers", "qq"))
  expect_named(fc$raw$levels$id$qq, c(".group", "distance2", "expected"))
  expect_null(fc$note)
  out <- capture.output(print(fc))
  expect_match(out[1], "<fit_check> multivariate linear mixed model (comp_dv)", fixed = TRUE)
})

test_that("the residual rows check the raw residuals of each composition", {
  skip_if_not_installed("nlme")
  fc <- fit_check(dv_w, plot = FALSE)
  m <- dv_w$model
  r <- m$data$ilr - stats::fitted(m, level = 1)
  expect_identical(dim(fc$raw$residuals), c(650L, 3L))
  expect_equal(as.vector(t(fc$raw$residuals)), as.numeric(r), tolerance = 1e-12)
  expect_identical(fc$raw$outliers$.row, seq_len(650))
})

test_that("the intercept rows are Mardia's statistics of nlme's estimated random intercepts", {
  skip_if_not_installed("nlme")
  fc <- fit_check(dv_w, plot = FALSE)
  u <- as.matrix(nlme::ranef(dv_w$model))
  expect_equal(unname(fc$raw$levels$id$intercepts), unname(u), tolerance = 1e-12)
  expect_identical(rownames(fc$raw$levels$id$intercepts), rownames(u))
  n <- nrow(u)
  uc <- sweep(u, 2, colMeans(u))
  z <- uc %*% solve(chol(crossprod(uc) / n))
  skew <- n * (sum(tcrossprod(z)^3) / n^2) / 6
  kurt <- (mean(rowSums(z^2)^2) - 15) / sqrt(8 * 15 / n)
  rows <- fc$tests[4:5, ]
  expect_equal(rows$statistic, c(skew, kurt), tolerance = 1e-10)
  expect_equal(rows$df[1], 10)
})

test_that("a level with few groups is left out with a note: all of it below D, its outlier row below 2(D - 1)", {
  skip_if_not_installed("nlme")
  d <- as.data.frame(timeuse_waves)
  d$active <- d$LPA + d$MVPA
  few <- function(k) {
    s <- d[d$school %in% levels(d$school)[seq_len(k)], ]
    s[c("school", "id")] <- lapply(s[c("school", "id")], droplevels)
    fit <- comp_dv(declare_composition(s, c("SPT", "SB", "active"), closure = 1440),
                   covariates = "wave", random = c("school", "id"))
    fit_check(fit, plot = FALSE)
  }
  f2 <- few(2)
  expect_false(any(grepl("school", f2$tests$check)))
  expect_match(f2$note, "Rows of the school intercepts omitted: 2 groups", fixed = TRUE)
  expect_null(f2$raw$levels$school)
  expect_identical(nrow(f2$raw$levels$id$intercepts), 24L)
  f3 <- few(3)
  expect_false("Outlying school groups" %in% f3$tests$check)
  expect_match(f3$note, "Outlying school groups row omitted: 3 groups", fixed = TRUE)
  expect_identical(dim(f3$raw$levels$school$intercepts), c(3L, 2L))
  expect_true("Outlying id groups" %in% f3$tests$check)
})
