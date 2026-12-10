# comp_dv(): the composition as the outcome of one multivariate linear model
# on the pivot coordinates, with type III Pillai tests of each covariate.

parts <- c("MVPA", "LPA", "SB", "SPT")
cd <- declare_composition(timeuse, parts, closure = 1440, units = "min/day")
fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))

test_that("comp_dv() returns a comp_dv object with the documented elements", {
  expect_s3_class(fit, "comp_dv")
  expect_false(inherits(fit, "timecoda_fit"))
  expect_named(fit, c("model", "parts", "total", "pivot", "covariates",
                      "data", "comp", "omnibus"))
  expect_identical(fit$parts, parts)
  expect_identical(fit$total, 1440)
  expect_identical(fit$pivot, 1L)
  expect_identical(fit$covariates, c("sex", "region", "zbmi"))
  expect_s3_class(fit$comp, "compD")
})

test_that("the model is one mlm on the pivot-1 coordinates", {
  expect_s3_class(fit$model, "mlm")
  y <- stats::model.response(stats::model.frame(fit$model))
  expect_identical(colnames(y), c("ilr1", "ilr2", "ilr3"))
  ref <- ilr_transform(tc_comp_df(cd), parts, pivot = 1)
  expect_equal(unname(y), unname(as.matrix(ref[, c("ilr1", "ilr2", "ilr3")])),
               tolerance = 1e-12)
})

test_that("3- and 5-part compositions give 2 and 4 coordinates", {
  d <- sim_parts(5)
  d$g <- factor(rep(c("a", "b"), 40))
  f3 <- comp_dv(declare_composition(d, paste0("p", 1:3)), covariates = "g")
  f5 <- comp_dv(declare_composition(d, paste0("p", 1:5)), covariates = "g")
  expect_identical(ncol(stats::coef(f3$model)), 2L)
  expect_identical(ncol(stats::coef(f5$model)), 4L)
})

test_that("a two-part composition is refused", {
  d <- sim_parts(2)
  d$g <- factor(rep(c("a", "b"), 40))
  expect_error(comp_dv(declare_composition(d, c("p1", "p2")), covariates = "g"),
               "at least three parts")
})

test_that("a covariate that is not a column is refused, naming it", {
  expect_error(comp_dv(cd, covariates = c("sex", "nope")), "nope")
  expect_error(comp_dv(cd, covariates = c("nope", "nada")), "Columns")
})

test_that("a part, a coordinate or ilr() as a covariate is refused", {
  expect_error(comp_dv(cd, covariates = c("sex", "MVPA")), "\"MVPA\"\\s+is\\.")
  expect_error(comp_dv(cd, covariates = c("ilr1", "MVPA")),
               "\"ilr1\"\\s+and\\s+\"MVPA\"\\s+are\\.")
  expect_error(comp_dv(cd, covariates = c("sex", "ilr()")), "cannot be a covariate")
})

test_that("\"sex * zbmi\" fits the interaction with its own omnibus row", {
  fi <- comp_dv(cd, covariates = "sex * zbmi")
  expect_identical(fi$omnibus$term, c("sex", "zbmi", "sex:zbmi"))
  expect_true("sexmale:zbmi" %in% rownames(stats::coef(fi$model)))
})

test_that("omnibus has one row per term with Pillai's trace, F, both df and p", {
  expect_s3_class(fit$omnibus, "tbl_df")
  expect_named(fit$omnibus, c("term", "statistic", "approx_F", "num_df",
                              "den_df", "p.value"))
  expect_identical(fit$omnibus$term, c("sex", "region", "zbmi"))
  expect_equal(fit$omnibus$num_df, c(3, 6, 3))
  expect_true(all(fit$omnibus$p.value > 0 & fit$omnibus$p.value <= 1))
})

test_that("beside an interaction, a main-effect row tests the model as fitted", {
  # Type III: the row of sex drops the sexmale columns only, so it depends on
  # where zbmi is 0; the row of the interaction does not.
  d <- timeuse
  d$zc <- d$zbmi - 1
  fz <- comp_dv(declare_composition(d, parts, closure = 1440), covariates = "sex * zc")
  fi <- comp_dv(cd, covariates = "sex * zbmi")
  y <- stats::model.response(stats::model.frame(fi$model))
  hand <- stats::lm(y ~ sex * zbmi, data = timeuse)
  x <- stats::model.matrix(hand)
  red <- stats::lm(y ~ 0 + x[, colnames(x) != "sexmale"])
  tab <- stats::anova(red, hand, test = "Pillai")
  expect_equal(fi$omnibus$statistic[1], tab[["Pillai"]][2], tolerance = 1e-10)
  expect_gt(abs(fz$omnibus$statistic[1] - fi$omnibus$statistic[1]), 1e-3)
  expect_equal(fz$omnibus$statistic[3], fi$omnibus$statistic[3], tolerance = 1e-10)
})

test_that("an additive and an interaction model fit with no warning", {
  expect_no_warning(comp_dv(cd, covariates = c("sex", "region", "zbmi")))
  expect_no_warning(comp_dv(cd, covariates = c("sex * zbmi", "region")))
})

test_that("a term whose columns are all aliased gets an NA row and one warning naming it", {
  catch <- function(expr) {
    msgs <- character()
    value <- withCallingHandlers(expr, warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    list(value = value, warnings = msgs)
  }
  d <- timeuse
  d$zb2 <- 2 * d$zbmi
  d$r2 <- as.numeric(d$region == levels(factor(d$region))[2])
  cd2 <- declare_composition(d, parts, closure = 1440)

  # Two terms: each is spanned by the other.
  two <- catch(comp_dv(cd2, covariates = c("zbmi", "zb2", "sex")))
  expect_length(two$warnings, 1L)
  expect_match(two$warnings, "columns of `zbmi` and `zb2` are aliased", fixed = TRUE)
  expect_match(two$warnings, "their type III tests cannot", fixed = TRUE)
  om <- two$value$omnibus
  expect_true(all(is.na(unlist(om[1:2, -1]))))
  expect_false(any(is.nan(unlist(om[, -1]))))
  expect_false(anyNA(unlist(om[3, -1])))

  # One term: r2 is spanned by region, but region is not spanned by r2.
  one <- catch(comp_dv(cd2, covariates = c("region", "r2")))
  expect_length(one$warnings, 1L)
  expect_match(one$warnings, "columns of `r2` are aliased", fixed = TRUE)
  expect_match(one$warnings, "its type III test cannot", fixed = TRUE)
  om <- one$value$omnibus
  expect_true(all(is.na(unlist(om[2, -1]))))
  expect_false(anyNA(unlist(om[1, -1])))

  out <- capture.output(print(summary(two$value)))
  expect_false(any(grepl("NaN", out, fixed = TRUE)))
  expect_true(any(grepl("zb2 +NA +NA +NA +NA +NA", out)))
})

test_that("omnibus does not change with the order of the parts", {
  cd2 <- declare_composition(timeuse, rev(parts), closure = 1440)
  fit2 <- comp_dv(cd2, covariates = c("sex", "region", "zbmi"))
  expect_equal(fit2$omnibus, fit$omnibus, tolerance = 1e-10)
})

test_that("print() shows the parts, total, covariates and rows used", {
  d <- timeuse
  d$zbmi[3] <- NA
  fd <- comp_dv(declare_composition(d, parts, closure = 1440, units = "min/day"),
                covariates = c("sex", "zbmi"))
  out <- capture.output(res <- withVisible(print(fd)))
  expect_false(res$visible)
  expect_match(out[1], "<comp_dv>")
  expect_true(any(grepl("MVPA, LPA, SB, SPT (total = 1440 min/day)", out, fixed = TRUE)))
  expect_true(any(grepl("Covariates: sex, zbmi", out, fixed = TRUE)))
  expect_true(any(grepl("Observations used: 299 (1 with a missing covariate left out)",
                        out, fixed = TRUE)))
})

test_that("a comp_dv object is refused by the reallocation functions", {
  expect_error(predict_realloc(fit), "timecoda_fit")
  expect_error(plot_realloc(fit), "timecoda_fit")
  expect_error(optimal_composition(fit), "timecoda_fit")
})

test_that("update() and emmeans::ref_grid() replay the stored call", {
  up <- stats::update(fit$model, . ~ . - region)
  expect_s3_class(up, "mlm")
  expect_identical(nrow(stats::coef(up)), 3L)
  rg <- emmeans::ref_grid(fit$model, mult.name = "coord")
  expect_s4_class(rg, "emmGrid")
  expect_true("coord" %in% names(rg@levels))
})

test_that("formula = ilr() ~ ... fits the same model as covariates", {
  ff <- comp_dv(cd, formula = ilr() ~ sex + region + zbmi)
  expect_identical(stats::coef(ff$model), stats::coef(fit$model))
  expect_identical(stats::vcov(ff$model), stats::vcov(fit$model))
  expect_identical(ff$omnibus, fit$omnibus)
})

test_that("both or neither of covariates and formula is refused", {
  expect_error(comp_dv(cd, covariates = "sex", formula = ilr() ~ sex), "not both")
  expect_error(comp_dv(cd), "Supply the covariates")
  expect_error(comp_dv(cd, covariates = character(0)), "at least one covariate")
})

test_that("a formula with ilr() on the right, or without it on the left, is refused", {
  expect_error(comp_dv(cd, formula = ilr() ~ sex + ilr()), "cannot be a covariate")
  expect_error(comp_dv(cd, formula = MVPA ~ sex), "left-hand side")
  expect_error(comp_dv(cd, formula = ~ sex), "left-hand side")
})

test_that("a formula with an interaction and poly() fits, from the data only", {
  # The linear column of poly(zbmi, 2) spans zbmi, so zbmi has no test of its own.
  expect_warning(fp <- comp_dv(cd, formula = ilr() ~ sex * zbmi + poly(zbmi, 2)),
                 "columns of `zbmi` are aliased", fixed = TRUE)
  expect_identical(fp$omnibus$term, c("sex", "zbmi", "poly(zbmi, 2)", "sex:zbmi"))
  expect_true(all(is.finite(fp$omnibus$statistic[-2])))
  expect_true(is.na(fp$omnibus$statistic[2]))
  # A vector in the caller's environment is not a column, so it cannot enter.
  extra <- stats::rnorm(nrow(timeuse))
  expect_error(comp_dv(cd, formula = ilr() ~ sex + extra), "extra")
})

# The pivot coordinates of `cd`, the response of every hand lm() below.
y_ilr <- as.matrix(
  ilr_transform(tc_comp_df(cd), parts, pivot = 1)[, c("ilr1", "ilr2", "ilr3")]
)

test_that("an ordered factor gets lm()'s polynomial contrasts, with no message", {
  d <- timeuse
  d$reg_o <- factor(d$region, ordered = TRUE)
  cdo <- declare_composition(d, parts, closure = 1440)
  expect_no_message(fo <- comp_dv(cdo, covariates = c("reg_o", "zbmi")))
  hand <- stats::lm(y_ilr ~ reg_o + zbmi, data = d)
  expect_identical(rownames(stats::coef(fo$model)),
                   c("(Intercept)", "reg_o.L", "reg_o.Q", "zbmi"))
  expect_equal(unname(stats::coef(fo$model)), unname(stats::coef(hand)),
               tolerance = 1e-12)
  expect_equal(unname(stats::vcov(fo$model)), unname(stats::vcov(hand)),
               tolerance = 1e-12)
  # The tests do not depend on the coding.
  fu <- comp_dv(cdo, covariates = c("region", "zbmi"))
  expect_equal(fo$omnibus$statistic, fu$omnibus$statistic, tolerance = 1e-12)
})

test_that("a model without an intercept is fitted as lm() fits it", {
  f0 <- comp_dv(cd, formula = ilr() ~ 0 + region + zbmi)
  hand <- stats::lm(y_ilr ~ 0 + region + zbmi, data = timeuse)
  expect_identical(rownames(stats::coef(f0$model)),
                   c("regionA", "regionB", "regionC", "zbmi"))
  expect_equal(unname(stats::coef(f0$model)), unname(stats::coef(hand)),
               tolerance = 1e-12)
  f1 <- comp_dv(cd, formula = ilr() ~ region + zbmi - 1)
  expect_identical(stats::coef(f1$model), stats::coef(f0$model))
  # The test of region compares the model without it, also without an
  # intercept, with the full model.
  tab <- stats::anova(stats::lm(y_ilr ~ 0 + zbmi, data = timeuse), hand,
                      test = "Pillai")
  expect_equal(f0$omnibus$statistic[1], tab[["Pillai"]][2], tolerance = 1e-10)
  expect_equal(f0$omnibus$p.value[1], tab[["Pr(>F)"]][2], tolerance = 1e-10)
})

test_that("character and logical covariates give the fit of their factor versions", {
  d <- timeuse
  d$sex_c <- as.character(d$sex)
  d$high <- d$zbmi > 0
  d$high_f <- factor(d$high)
  cdc <- declare_composition(d, parts, closure = 1440)
  fc <- comp_dv(cdc, covariates = c("sex_c", "high"))
  ff <- comp_dv(cdc, covariates = c("sex", "high_f"))
  expect_identical(rownames(stats::coef(fc$model)),
                   c("(Intercept)", "sex_cmale", "highTRUE"))
  expect_equal(unname(stats::coef(fc$model)), unname(stats::coef(ff$model)),
               tolerance = 1e-12)
  expect_equal(unname(stats::vcov(fc$model)), unname(stats::vcov(ff$model)),
               tolerance = 1e-12)
  expect_equal(fc$omnibus[-1], ff$omnibus[-1], tolerance = 1e-12)
  expect_type(fc$data$sex_c, "character")
  expect_type(fc$data$high, "logical")
})
