# comp_dv() with `random`: the stacked multivariate linear mixed model of the
# pivot coordinates in nlme, its checks of the grouping and its joint Wald
# tests.

skip_if_not_installed("nlme")

parts <- c("SPT", "SB", "LPA", "MVPA")
cw <- declare_composition(timeuse_waves, parts, closure = 1440, units = "min/day")
fit_w <- comp_dv(cw, covariates = c("wave", "sex", "zbmi"), random = "id")

test_that("comp_dv() with random returns a comp_dv with an lme model and the grouping", {
  expect_s3_class(fit_w, "comp_dv")
  expect_named(fit_w, c("model", "parts", "total", "pivot", "covariates",
                        "data", "comp", "omnibus", "random"))
  expect_s3_class(fit_w$model, "lme")
  expect_identical(fit_w$random, "id")
  expect_identical(fit_w$covariates, c("wave", "sex", "zbmi"))
  expect_identical(nrow(fit_w$data), 650L)
  expect_named(fit_w$omnibus, c("term", "F", "num_df", "den_df", "p.value"))
  expect_identical(fit_w$omnibus$term, c("wave", "sex", "zbmi"))
})

test_that("the model is the stacked fit: free intercept, residual and correlation matrices, REML", {
  m <- fit_w$model
  expect_identical(deparse(stats::formula(m)),
                   "ilr ~ 0 + coord + coord:(wave + sex + zbmi)")
  expect_identical(m$method, "REML")
  expect_s3_class(m$modelStruct$reStruct[["id"]], "pdSymm")
  expect_s3_class(m$modelStruct$varStruct, "varIdent")
  expect_s3_class(m$modelStruct$corStruct, "corSymm")
  expect_identical(nrow(m$data), 3L * 650L)
  expect_identical(levels(m$data$coord), c("ilr1", "ilr2", "ilr3"))
  ctrl <- eval(m$call$control)
  expect_identical(c(ctrl$maxIter, ctrl$msMaxIter, ctrl$msMaxEval), c(200, 200, 1000))
  expect_identical(ctrl$opt, "nlminb")
})

test_that("the stacked rows are the pivot coordinates of each composition", {
  long <- fit_w$model$data
  z <- as.matrix(ilr_transform(tc_comp_df(cw), parts, pivot = 1)[, c("ilr1", "ilr2", "ilr3")])
  expect_equal(long$ilr, as.vector(t(z)), tolerance = 1e-12)
  expect_identical(as.character(long$id), rep(as.character(timeuse_waves$id), each = 3))
})

test_that("update() and emmeans replay the stored call, with nlme not attached", {
  expect_identical(fit_w$model$call[[1]], quote(nlme::lme))
  up <- stats::update(fit_w$model, . ~ . - coord:zbmi)
  expect_s3_class(up, "lme")
  expect_length(nlme::fixef(up), 12L)
  rg <- emmeans::ref_grid(fit_w$model, nesting = NULL)
  expect_s4_class(rg, "emmGrid")
  expect_true("coord" %in% names(rg@levels))
})

test_that("an error of nlme reaches the user with a short call", {
  d <- timeuse_waves
  d$k <- 1
  cdk <- declare_composition(d, parts, closure = 1440)
  err <- expect_error(comp_dv(cdk, covariates = c("sex", "k"), random = "id"))
  expect_lt(nchar(paste(deparse(conditionCall(err)), collapse = "")), 100)
})

test_that("a clean fit warns nothing, and a warning of nlme reaches the user unchanged", {
  expect_no_warning(comp_dv(cw, covariates = "sex", random = "id"))
  real_lme <- nlme::lme
  testthat::local_mocked_bindings(
    lme = function(...) {
      warning("a warning from nlme")
      real_lme(...)
    },
    .package = "nlme"
  )
  expect_warning(comp_dv(cw, covariates = "sex", random = "id"), "a warning from nlme")
})

test_that("random without nlme installed asks for it", {
  testthat::local_mocked_bindings(
    check_installed = function(pkg, ...) {
      if ("nlme" %in% pkg) stop("nlme is not installed")
    },
    .package = "rlang"
  )
  expect_error(comp_dv(cw, covariates = "sex", random = "id"), "nlme is not installed")
})

test_that("a random-effect term in the covariates is refused on both paths", {
  expect_error(comp_dv(cw, formula = ilr() ~ wave + (1 | id), random = "id"),
               "random-effect term")
  expect_error(comp_dv(cw, formula = ilr() ~ wave + (1 | id)), "random-effect term")
  expect_error(comp_dv(cw, covariates = c("wave", "(1 | id)")), "random-effect term")
})

test_that("a random name that is not a column, or not names at all, is refused", {
  expect_error(comp_dv(cw, covariates = "sex", random = "class"), "\"class\" not found")
  expect_error(comp_dv(cw, covariates = "sex", random = 1), "names of the grouping columns")
  expect_error(comp_dv(cw, covariates = "sex", random = c("id", "id")),
               "names of the grouping columns")
  d <- timeuse_waves
  d$coord <- d$zbmi
  expect_error(comp_dv(declare_composition(d, parts, closure = 1440),
                       covariates = "coord", random = "id"),
               "stacked coordinates")
})

test_that("random naming a part of the composition is refused as a grouping", {
  expect_error(comp_dv(cw, covariates = "sex", random = "SB"),
               "`random` must name grouping columns, not a part or a coordinate",
               fixed = TRUE)
})

test_that("a column both in the covariates and in random is refused, naming it", {
  d <- timeuse_waves
  d$idn <- as.integer(d$id)
  expect_error(comp_dv(declare_composition(d, parts, closure = 1440),
                       covariates = c("wave", "idn"), random = "idn"),
               "\"idn\" is named both as a covariate and in `random`", fixed = TRUE)
  expect_error(comp_dv(cw, formula = ilr() ~ wave + school, random = c("school", "id")),
               "\"school\" is named both as a covariate and in `random`", fixed = TRUE)
})

test_that("two levels with the same groups are refused, naming the level to leave out", {
  d <- timeuse_waves
  d$grp <- d$id
  err <- expect_error(comp_dv(declare_composition(d, parts, closure = 1440),
                              covariates = "wave", random = c("grp", "id")),
                      "Every `grp` group holds a single `id` group", fixed = TRUE)
  expect_match(conditionMessage(err), "Leave \"grp\" out of `random`", fixed = TRUE)
})

test_that("a level whose every group has one row is refused", {
  one <- timeuse_waves[!duplicated(timeuse_waves$id), ]
  expect_error(comp_dv(declare_composition(one, parts, closure = 1440),
                       covariates = "sex", random = "id"),
               "single row")
})

test_that("an inner identifier found in two outer groups is refused, naming it", {
  d <- timeuse_waves
  d$kid <- factor(as.integer(d$id) %% 12)
  expect_error(comp_dv(declare_composition(d, parts, closure = 1440),
                       covariates = "sex", random = c("school", "kid")),
               "Each `kid` must belong to one `school`")
})

test_that("rows with a missing covariate or grouping value are left out and counted", {
  d <- timeuse_waves
  d$zbmi[1:5] <- NA
  d$id[6] <- NA
  fd <- comp_dv(declare_composition(d, parts, closure = 1440), covariates = c("sex", "zbmi"),
                random = "id")
  expect_identical(nrow(fd$data), 644L)
  expect_identical(nrow(fd$model$data), 3L * 644L)
  out <- capture.output(print(fd))
  expect_true(any(grepl(
    "Observations used: 644 compositions (6 with a missing covariate or grouping value left out)",
    out, fixed = TRUE)))
})

test_that("print() names the mixed model, the levels and their groups", {
  out <- capture.output(res <- withVisible(print(fit_w)))
  expect_false(res$visible)
  expect_identical(out[1], "<comp_dv> compositional multivariate linear mixed model")
  expect_true(any(grepl("Parts: SPT, SB, LPA, MVPA (total = 1440 min/day)", out, fixed = TRUE)))
  expect_true(any(grepl("Random intercepts: id (240 groups)", out, fixed = TRUE)))
  expect_true(any(grepl("Data: data", out, fixed = TRUE)))
})

test_that("the joint Wald tests do not depend on the order of the parts", {
  rev_w <- comp_dv(declare_composition(timeuse_waves, rev(parts), closure = 1440),
                   covariates = c("wave", "sex", "zbmi"), random = "id")
  expect_equal(rev_w$omnibus$F, fit_w$omnibus$F, tolerance = 1e-4)
  expect_identical(rev_w$omnibus$den_df, fit_w$omnibus$den_df)
  expect_equal(stats::logLik(rev_w$model), stats::logLik(fit_w$model), tolerance = 1e-6)
})

test_that("two nested levels fit one pdSymm intercept per level, outermost first", {
  f2 <- comp_dv(cw, covariates = c("wave", "sex"), random = c("school", "id"))
  expect_true(all(purrr::map_lgl(f2$model$modelStruct$reStruct, inherits, "pdSymm")))
  expect_identical(names(nlme::pdMatrix(f2$model$modelStruct$reStruct)), c("school", "id"))
  expect_identical(deparse(attr(f2$model$modelStruct$corStruct, "formula")),
                   "~.k | school/id/.obs")
  out <- capture.output(print(f2))
  expect_true(any(grepl("Random intercepts: school (20 groups), id within school (240 groups)",
                        out, fixed = TRUE)))
})

test_that("a term computed from the data is computed on the compositions, as without random", {
  # poly(zbmi, 2) is computed on the rows used, one per composition. On the
  # stacked rows its basis would be sqrt(3) times smaller, and its coefficients
  # larger by as much.
  fp <- comp_dv(cw, formula = ilr() ~ wave + poly(zbmi, 2), random = "id")
  coords <- c("ilr1", "ilr2", "ilr3")
  pz <- stats::poly(fp$data$zbmi, 2)
  hand_fit <- function(pivot) {
    z <- as.matrix(ilr_transform(as.data.frame(fp$data[parts]), parts, pivot = pivot)[, coords])
    n <- nrow(z)
    long <- data.frame(
      obs = factor(rep(seq_len(n), each = 3)), k = rep(1:3, times = n),
      coord = factor(rep(coords, times = n)), ilr = as.vector(t(z)),
      id = factor(rep(as.character(fp$data$id), each = 3)),
      wave = rep(fp$data$wave, each = 3),
      p1 = rep(pz[, 1], each = 3), p2 = rep(pz[, 2], each = 3)
    )
    nlme::lme(ilr ~ 0 + coord + coord:(wave + p1 + p2), data = long,
              random = list(id = nlme::pdSymm(~ 0 + coord)),
              weights = nlme::varIdent(form = ~ 1 | coord),
              correlation = nlme::corSymm(form = ~ k | id/obs), method = "REML",
              control = nlme::lmeControl(maxIter = 200, msMaxIter = 200,
                                         msMaxEval = 1000))
  }
  b <- nlme::fixef(fp$model)
  h1 <- hand_fit(1)
  expect_equal(unname(b[paste0("coord", coords, ":poly(zbmi, 2)", rep(1:2, each = 3))]),
               unname(nlme::fixef(h1)[paste0("coord", coords, ":p", rep(1:2, each = 3))]),
               tolerance = 1e-4)

  # Each per-part row is the first coefficient of a refit with that part as
  # pivot, on the same basis.
  h3 <- hand_fit(3)
  pp <- summary(fp)$per_part
  rows <- pp[pp$term == "poly(zbmi, 2)" & pp$part == "LPA", ]
  est <- nlme::fixef(h3)[c("coordilr1:p1", "coordilr1:p2")]
  se <- sqrt(diag(stats::vcov(h3))[names(est)])
  crit <- stats::qt(0.975, min(h3$fixDF$X))
  expect_identical(rows$level, c("1", "2"))
  expect_equal(rows$estimate, unname(est), tolerance = 1e-4)
  expect_equal(c(rows$conf.low, rows$conf.high),
               unname(c(est - crit * se, est + crit * se)), tolerance = 1e-4)

  # The stacked basis spans the same functions, so the tests, predictions and
  # intervals are those it gives (values recorded from a fit on that basis).
  expect_equal(fp$omnibus$F, c(18.22079396, 5.032890361), tolerance = 1e-5)
  pc <- predict_composition(fp, "zbmi")$predictions
  expect_equal(pc$estimate, c(533.4696695, 614.2425847, 223.3300331, 68.95771281,
                              529.2267103, 637.2163972, 208.3582744, 65.1986181),
               tolerance = 1e-5)
  expect_equal(c(pc$conf.low, pc$conf.high),
               c(522.6994853, 602.9223974, 215.563352, 65.15762871, 516.1392521,
                 623.3213293, 199.4761071, 60.84957295, 544.4617725, 625.7753145,
                 231.3765453, 72.97942313, 542.64602, 651.4212137, 217.6359422,
                 69.85849852),
               tolerance = 1e-5)
  ct <- predict_contrast(fp, "zbmi")$contrasts
  expect_equal(c(ct$estimate, ct$conf.low, ct$conf.high),
               c(-4.242959122, 22.9738125, -14.97175867, -3.759094713,
                 -16.3428158, 10.18876817, -23.39769658, -7.924930189,
                 7.856897557, 35.75885683, -6.545820754, 0.4067407637),
               tolerance = 1e-5)

  # update() replays the fit on the same basis.
  expect_equal(nlme::fixef(stats::update(fp$model)), b, tolerance = 1e-8)
})

test_that("a formula without an intercept codes the first factor in full", {
  f0 <- comp_dv(cw, formula = ilr() ~ 0 + sex + zbmi, random = "id")
  expect_length(nlme::fixef(f0$model), 9L)
  expect_true("coordilr1:sexfemale" %in% names(nlme::fixef(f0$model)))
  s0 <- summary(f0)
  expect_identical(unique(s0$per_part$level[s0$per_part$term == "sex"]), c("female", "male"))
  expect_identical(nrow(s0$reference), 0L)
})
