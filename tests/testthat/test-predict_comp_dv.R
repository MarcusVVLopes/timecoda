# predict_composition(): predicted compositions at the levels or values of one
# covariate of a comp_dv() fit, or with every covariate held; and
# predict_contrast(): their differences from a reference.

parts <- c("MVPA", "LPA", "SB", "SPT")
cd <- declare_composition(timeuse, parts, closure = 1440, units = "min/day")
fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))
p_sex <- predict_composition(fit, "sex")
r_sex <- predict_contrast(fit, "sex")

# predict_composition() ----------------------------------------------------------

test_that("a factor gives one prediction per level and part", {
  expect_s3_class(p_sex, "dv_composition")
  expect_named(p_sex, c("predictions", "fit"))
  expect_named(p_sex$predictions, c("sex", "part", "estimate", "conf.low", "conf.high"))
  expect_identical(p_sex$predictions$sex, rep(c("female", "male"), each = 4))
  expect_identical(p_sex$predictions$part, rep(parts, 2))
})

test_that("each level's predicted composition sums to the closure", {
  sums <- as.vector(tapply(p_sex$predictions$estimate, p_sex$predictions$sex, sum))
  expect_equal(sums, c(1440, 1440), tolerance = 1e-10)
})

test_that("with no other covariate the predictions are the per-group geometric means", {
  r <- predict_composition(comp_dv(cd, covariates = "sex"), "sex")
  for (g in c("female", "male")) {
    gm <- unlist(geom_mean_comp(tc_comp_df(cd)[timeuse$sex == g, ], parts,
                                total = 1440))
    expect_equal(r$predictions$estimate[r$predictions$sex == g], unname(gm),
                 tolerance = 1e-10)
  }
})

test_that("prediction intervals are positive and asymmetric for MVPA", {
  mv <- p_sex$predictions[p_sex$predictions$part == "MVPA", ]
  expect_true(all(mv$conf.low > 0))
  expect_true(all(mv$conf.high - mv$estimate > mv$estimate - mv$conf.low))
})

test_that("without a covariate, one composition is predicted with every covariate held", {
  p0 <- predict_composition(fit)
  expect_s3_class(p0, "dv_composition")
  expect_named(p0$predictions, c("part", "estimate", "conf.low", "conf.high"))
  expect_identical(p0$predictions$part, parts)
  expect_equal(sum(p0$predictions$estimate), 1440, tolerance = 1e-10)
  st <- attr(p0, "settings")
  expect_null(st$covariate)
  expect_identical(st$kind, "none")
  expect_identical(st$held$sex$how, "averaged")
  expect_identical(st$held$zbmi$how, "mean")
  # The same as zbmi at its mean, the factors averaged.
  pm <- predict_composition(fit, "zbmi", at = list(zbmi = mean(timeuse$zbmi)))
  expect_equal(p0$predictions, pm$predictions[-1], tolerance = 1e-10)
  # With sex alone, the closed geometric mean of the two groups' predictions.
  fs <- comp_dv(cd, covariates = "sex")
  ps <- predict_composition(fs, "sex")$predictions
  g <- exp(colMeans(log(matrix(ps$estimate, nrow = 2, byrow = TRUE))))
  expect_equal(predict_composition(fs)$predictions$estimate, 1440 * g / sum(g),
               tolerance = 1e-10)
})

test_that("a numeric covariate defaults to its mean and one unit above, and takes the values in at", {
  r <- predict_composition(fit, "zbmi")
  st <- attr(r, "settings")
  expect_identical(st$kind, "numeric")
  expect_equal(st$values, mean(timeuse$zbmi) + c(0, 1))
  expect_equal(unique(r$predictions$zbmi), mean(timeuse$zbmi) + c(0, 1))
  r2 <- predict_composition(fit, "zbmi", at = list(zbmi = c(2, -1, 0)))
  expect_equal(unique(r2$predictions$zbmi), c(-1, 0, 2))
  # One value is enough.
  r1 <- predict_composition(fit, "zbmi", at = list(zbmi = 1))
  expect_identical(nrow(r1$predictions), 4L)
  expect_identical(nrow(predict_composition(fit, "region", at = list(region = "A"))$predictions), 4L)
  expect_error(predict_composition(fit, "zbmi", at = list(zbmi = "a")), "must be numbers")
  expect_error(predict_composition(fit, "region", at = list(region = "Z")), "\"Z\"")
})

test_that("by stacks one block per level, with or without a covariate", {
  fi <- comp_dv(cd, covariates = c("sex * zbmi", "region"))
  r <- predict_composition(fi, "zbmi", by = "sex")
  expect_identical(names(r$predictions)[1:2], c("sex", "zbmi"))
  expect_identical(nrow(r$predictions), 16L)
  r0 <- predict_composition(fit, by = "region")
  expect_named(r0$predictions, c("region", "part", "estimate", "conf.low", "conf.high"))
  expect_identical(r0$predictions$region, rep(c("A", "B", "C"), each = 4))
  expect_equal(r0$predictions[-1],
               predict_composition(fit, "region")$predictions[-1], tolerance = 1e-10)
  expect_error(predict_composition(fit, "sex", by = "sex"), "cannot be the covariate compared")
  expect_error(predict_composition(fit, by = "sex", at = list(sex = "male")), "both name")
})

test_that("at pins another covariate, and a name outside the model is refused", {
  p1 <- predict_composition(fit, "sex", at = list(zbmi = 1))
  expect_identical(attr(p1, "settings")$held$zbmi$how, "at")
  expect_false(isTRUE(all.equal(p1$predictions$estimate, p_sex$predictions$estimate)))
  expect_error(predict_composition(fit, "nope"), "must name one covariate")
  expect_error(predict_composition(fit, at = list(nope = 1)),
               "\"nope\",\\s+which\\s+is\\s+not")
})

test_that("several values or levels for a held covariate in at are refused", {
  expect_error(predict_composition(fit, "sex", at = list(zbmi = c(0, 1))),
               "more\\s+than\\s+one\\s+value")
  expect_error(predict_composition(fit, at = list(region = c("A", "B"))),
               "more\\s+than\\s+one\\s+value")
})

test_that("an interaction names its held partners in one message, and none without a covariate", {
  fi <- comp_dv(cd, covariates = c("sex * zbmi", "region"))
  expect_message(predict_composition(fi, "zbmi"),
                 "averaged\\s+over\\s+the\\s+levels\\s+of\\s+sex")
  expect_silent(predict_composition(fi))
  expect_silent(predict_composition(fi, "zbmi", by = "sex"))
})

test_that("conf_level is honoured and settings holds the documented fields", {
  p90 <- predict_composition(fit, "sex", conf_level = 0.90)
  expect_true(all(p90$predictions$conf.high - p90$predictions$conf.low <
                    p_sex$predictions$conf.high - p_sex$predictions$conf.low))
  st <- attr(p90, "settings")
  expect_named(st, c("covariate", "kind", "values", "at", "by", "held",
                     "weights", "interval", "conf_level"))
  expect_identical(st$conf_level, 0.90)
  expect_identical(st$values, c("female", "male"))
  expect_error(predict_composition(fit, "sex", conf_level = 2), "conf_level")
})

test_that("an argument predict_composition() does not take is refused", {
  expect_error(predict_composition(fit, "sex", ref = "male"), "ref")
  expect_error(predict_composition(fit, "sex", pairwise = TRUE), "predict_contrast")
})

test_that("the predictions do not depend on the part order", {
  cd2 <- declare_composition(timeuse, rev(parts), closure = 1440)
  f2 <- comp_dv(cd2, covariates = c("sex", "region", "zbmi"))
  p2 <- predict_composition(f2, "zbmi", at = list(zbmi = c(-1, 0, 2)))$predictions
  p1 <- predict_composition(fit, "zbmi", at = list(zbmi = c(-1, 0, 2)))$predictions
  key <- function(tab) paste(tab$zbmi, tab$part)
  expect_equal(p2[order(key(p2)), ], p1[order(key(p1)), ], tolerance = 1e-10)
  q2 <- predict_composition(f2)$predictions
  q1 <- predict_composition(fit)$predictions
  expect_equal(q2[match(parts, q2$part), ], q1, tolerance = 1e-10)
})

test_that("an object that is not a comp_dv is refused", {
  m <- comp_iv(cd, "zbmi", model = "lm")
  expect_error(predict_composition(m, "sex"), "comp_dv")
  expect_error(predict_composition(fit$model), "comp_dv")
})

test_that("predict_composition() prints its settings and every row, invisibly", {
  out <- capture.output(res <- withVisible(print(p_sex)))
  expect_false(res$visible)
  expect_identical(res$value, p_sex)
  expect_match(out[1], "<dv_composition> predicted composition by sex")
  expect_true(any(grepl("Other covariates: region averaged over its levels; zbmi = ",
                        out, fixed = TRUE)))
  expect_identical(sum(grepl("# A tibble", out, fixed = TRUE)), 1L)
  out0 <- capture.output(print(predict_composition(fit)))
  expect_identical(out0[1], "<dv_composition> predicted composition")
  expect_true(any(grepl("Covariates: sex averaged over its levels; region averaged",
                        out0, fixed = TRUE)))
  pz <- predict_composition(fit, "zbmi", at = list(zbmi = c(-2, -1, 0, 1, 2)))
  outn <- capture.output(print(pz))
  expect_true(any(grepl("# A tibble: 20", outn, fixed = TRUE)))
  expect_false(any(grepl("more rows", outn, fixed = TRUE)))
})

test_that("an ordered and an unordered factor give the same predictions", {
  d <- timeuse
  d$reg_o <- factor(d$region, ordered = TRUE)
  cdo <- declare_composition(d, parts, closure = 1440)
  po <- predict_composition(comp_dv(cdo, covariates = c("reg_o", "zbmi")), "reg_o")
  pu <- predict_composition(comp_dv(cdo, covariates = c("region", "zbmi")), "region")
  expect_identical(po$predictions$reg_o, pu$predictions$region)
  expect_equal(po$predictions[-1], pu$predictions[-1], tolerance = 1e-10)
})

test_that("character, logical and intercept-free covariates predict as their factor versions", {
  d <- timeuse
  d$sex_c <- as.character(d$sex)
  d$high <- d$zbmi > 0
  d$high_f <- factor(d$high)
  cdc <- declare_composition(d, parts, closure = 1440)
  ff <- comp_dv(cdc, covariates = c("sex", "high_f", "region"))
  fc <- comp_dv(cdc, covariates = c("sex_c", "high", "region"))
  pf <- predict_composition(ff, "sex")
  pc <- predict_composition(fc, "sex_c")
  expect_equal(pc$predictions[-1], pf$predictions[-1], tolerance = 1e-10)
  expect_identical(attr(pc, "settings")$held$high$how, "averaged")
  expect_equal(predict_composition(fc)$predictions, predict_composition(ff)$predictions,
               tolerance = 1e-10)
  pf <- predict_composition(ff, "high_f", by = "region")
  pc <- predict_composition(fc, "high", by = "region")
  expect_identical(pc$predictions$high, pf$predictions$high_f)
  expect_equal(pc$predictions[-2], pf$predictions[-2], tolerance = 1e-10)
  pl <- predict_composition(fc, "region", by = "high")
  expect_identical(unique(pl$predictions$high), c(FALSE, TRUE))
  # The same model without an intercept gives the same predictions.
  f0 <- comp_dv(cdc, formula = ilr() ~ 0 + region + sex + zbmi)
  f1 <- comp_dv(cdc, formula = ilr() ~ region + sex + zbmi)
  expect_equal(predict_composition(f0, "region")$predictions,
               predict_composition(f1, "region")$predictions, tolerance = 1e-10)
  expect_equal(predict_composition(f0, "sex")$predictions,
               predict_composition(f1, "sex")$predictions, tolerance = 1e-10)
  expect_equal(predict_composition(f0)$predictions,
               predict_composition(f1)$predictions, tolerance = 1e-10)
})

test_that("the result keeps the fitted object", {
  expect_identical(p_sex$fit, fit)
})

# predict_contrast() -------------------------------------------------------------

test_that("a factor gives contrasts per comparison and part, and no predictions", {
  expect_s3_class(r_sex, "dv_contrast")
  expect_named(r_sex, c("contrasts", "fit"))
  expect_named(r_sex$contrasts, c("contrast", "part", "estimate", "conf.low",
                                  "conf.high", "pct", "pct.low", "pct.high"))
  expect_identical(r_sex$contrasts$contrast, rep("male - female", 4))
  expect_identical(r_sex$contrasts$part, parts)
})

test_that("the differences are those of the predicted compositions", {
  p <- p_sex$predictions
  expect_equal(r_sex$contrasts$estimate,
               p$estimate[p$sex == "male"] - p$estimate[p$sex == "female"],
               tolerance = 1e-8)
  expect_equal(r_sex$contrasts$pct,
               100 * (p$estimate[p$sex == "male"] / p$estimate[p$sex == "female"] - 1),
               tolerance = 1e-8)
})

test_that("the differences are not adjusted for multiplicity", {
  r3 <- predict_contrast(fit, "region")
  for (lev in c("B", "C")) {
    r2 <- predict_contrast(fit, "region", at = list(region = c("A", lev)))
    rows <- r3$contrasts[r3$contrasts$contrast == paste(lev, "- A"), ]
    expect_equal(rows[-1], r2$contrasts[-1], tolerance = 1e-10)
  }
})

test_that("ref sets the reference level and pairwise = TRUE adds every pair", {
  rb <- predict_contrast(fit, "region", ref = "B")
  expect_identical(unique(rb$contrasts$contrast), c("A - B", "C - B"))
  expect_identical(attr(rb, "settings")$ref, "B")
  rp <- predict_contrast(fit, "region", pairwise = TRUE)
  expect_identical(unique(rp$contrasts$contrast), c("B - A", "C - A", "C - B"))
  expect_identical(nrow(rp$contrasts), 12L)
  expect_error(predict_contrast(fit, "region", ref = "Z"), "\"Z\"")
  expect_error(predict_contrast(fit, "region", pairwise = "yes"), "pairwise")
})

test_that("a numeric covariate defaults to its mean against one unit above", {
  r <- predict_contrast(fit, "zbmi")
  st <- attr(r, "settings")
  expect_identical(st$kind, "numeric")
  expect_equal(st$ref, mean(timeuse$zbmi))
  expect_equal(st$compared, mean(timeuse$zbmi) + 1)
  expect_identical(nrow(r$contrasts), 4L)
})

test_that("ref = 0 with several values compares each with 0, the difference of the predictions", {
  r <- predict_contrast(fit, "zbmi", ref = 0, at = list(zbmi = c(-1, 1, 2)))
  expect_identical(unique(r$contrasts$contrast), c("-1 - 0", "1 - 0", "2 - 0"))
  p <- predict_composition(fit, "zbmi", at = list(zbmi = c(-1, 0, 1, 2)))$predictions
  for (v in c(-1, 1, 2)) {
    diff <- p$estimate[p$zbmi == v] - p$estimate[p$zbmi == 0]
    rows <- r$contrasts[r$contrasts$contrast == paste(v, "- 0"), ]
    expect_equal(rows$estimate, diff, tolerance = 1e-8)
    expect_equal(rows$pct, 100 * (p$estimate[p$zbmi == v] / p$estimate[p$zbmi == 0] - 1),
                 tolerance = 1e-8)
  }
  expect_error(predict_contrast(fit, "zbmi", ref = "a"), "must be numbers")
})

test_that("values that agree to four significant digits keep distinct labels", {
  r <- predict_contrast(fit, "zbmi", ref = 0, at = list(zbmi = c(1.1, 1.10004)))
  expect_identical(unique(r$contrasts$contrast), c("1.1 - 0", "1.10004 - 0"))
})

test_that("nothing to compare with the reference is refused", {
  msg <- "at least one level or value other than"
  expect_error(predict_contrast(fit, "zbmi", ref = 0, at = list(zbmi = 0)), msg)
  expect_error(predict_contrast(fit, "region", at = list(region = "A")), msg)
  expect_error(predict_contrast(fit, "region", ref = "B", at = list(region = "B")), msg)
})

test_that("at pins another covariate, and a name outside the model is refused", {
  r1 <- predict_contrast(fit, "sex", at = list(zbmi = 1))
  expect_identical(attr(r1, "settings")$held$zbmi$how, "at")
  expect_false(isTRUE(all.equal(r1$contrasts$estimate, r_sex$contrasts$estimate)))
  expect_error(predict_contrast(fit, "nope"), "must name one covariate")
  expect_error(predict_contrast(fit), "must name one covariate")
  expect_error(predict_contrast(fit, "sex", at = list(nope = 1)),
               "\"nope\",\\s+which\\s+is\\s+not")
  expect_error(predict_contrast(fit, "sex", at = list(nope = 1, nada = 2)),
               "which\\s+are\\s+not\\s+covariates")
})

test_that("several values or levels for a held covariate in at are refused", {
  expect_error(predict_contrast(fit, "sex", at = list(zbmi = c(0, 1))),
               "more\\s+than\\s+one\\s+value")
  expect_error(predict_contrast(fit, "zbmi", at = list(region = c("A", "B"))),
               "more\\s+than\\s+one\\s+value")
})

test_that("by stacks one block per level, and by may not be the covariate or an at name", {
  fi <- comp_dv(cd, covariates = c("sex * zbmi", "region"))
  r <- predict_contrast(fi, "zbmi", by = "sex")
  expect_identical(names(r$contrasts)[1:2], c("sex", "contrast"))
  expect_identical(nrow(r$contrasts), 8L)
  expect_identical(unique(r$contrasts$sex), c("female", "male"))
  expect_error(predict_contrast(fit, "sex", by = "sex"), "cannot be the covariate compared")
  expect_error(predict_contrast(fit, "zbmi", by = "sex", at = list(sex = "male")),
               "both name")
})

test_that("an interaction names its held partners in one message, and none otherwise", {
  fi <- comp_dv(cd, covariates = c("sex * zbmi", "region"))
  expect_message(predict_contrast(fi, "zbmi"),
                 "interacts\\s+with\\s+`sex`")
  expect_message(predict_contrast(fi, "zbmi"),
                 "averaged\\s+over\\s+the\\s+levels\\s+of\\s+sex")
  expect_message(predict_contrast(fi, "sex"), "at\\s+zbmi\\s+=\\s+\\S+\\s+\\(its\\s+mean\\)")
  f3 <- comp_dv(cd, covariates = "sex * zbmi * region")
  msg <- conditionMessage(expect_message(predict_contrast(f3, "zbmi")))
  expect_match(msg, "`sex`\\s+and\\s+`region`")
  expect_match(msg, "of\\s+sex\\s+and\\s+averaged\\s+over\\s+the\\s+levels\\s+of\\s+region")
  expect_silent(predict_contrast(fit, "sex"))
  expect_silent(predict_contrast(fi, "zbmi", by = "sex"))
})

test_that("conf_level is honoured and settings holds the documented fields", {
  r90 <- predict_contrast(fit, "sex", conf_level = 0.90)
  expect_true(all(r90$contrasts$conf.high - r90$contrasts$conf.low <
                    r_sex$contrasts$conf.high - r_sex$contrasts$conf.low))
  st <- attr(r90, "settings")
  expect_named(st, c("covariate", "kind", "ref", "compared", "at", "by",
                     "pairwise", "held", "weights", "interval", "conf_level"))
  expect_identical(st$conf_level, 0.90)
  expect_identical(st$weights, "equal")
  expect_identical(names(st$held), c("region", "zbmi"))
  expect_identical(st$held$region$how, "averaged")
  expect_identical(st$held$zbmi$how, "mean")
  expect_error(predict_contrast(fit, "sex", conf_level = 2), "conf_level")
})

test_that("the differences do not depend on the part order", {
  cd2 <- declare_composition(timeuse, rev(parts), closure = 1440)
  r2 <- predict_contrast(comp_dv(cd2, covariates = c("sex", "region", "zbmi")),
                         "zbmi", ref = 0, at = list(zbmi = c(-1, 2)))
  r1 <- predict_contrast(fit, "zbmi", ref = 0, at = list(zbmi = c(-1, 2)))
  key <- function(tab, cols) do.call(paste, tab[cols])
  c1 <- r1$contrasts[order(key(r1$contrasts, c("contrast", "part"))), ]
  c2 <- r2$contrasts[order(key(r2$contrasts, c("contrast", "part"))), ]
  expect_equal(c2, c1, tolerance = 1e-8)
})

test_that("an object that is not a comp_dv is refused", {
  m <- comp_iv(cd, "zbmi", model = "lm")
  expect_error(predict_contrast(m, "sex"), "comp_dv")
  expect_error(predict_contrast(fit$model, "sex"), "comp_dv")
})

test_that("the result keeps the fitted object", {
  expect_identical(r_sex$fit, fit)
})

test_that("print() shows the differences with every row and the numeric closing line, invisibly", {
  out <- capture.output(res <- withVisible(print(r_sex)))
  expect_false(res$visible)
  expect_match(out[1], "<dv_contrast> differences in the composition by sex \\(reference sex = female\\)")
  expect_true(any(grepl("Other covariates: region averaged over its levels; zbmi = ",
                        out, fixed = TRUE)))
  expect_identical(sum(grepl("# A tibble", out, fixed = TRUE)), 1L)
  expect_false(any(grepl("constant factor", out, fixed = TRUE)))
  rp <- predict_contrast(fit, "zbmi", ref = 0, at = list(zbmi = c(-2, -1, 1, 2)))
  outn <- capture.output(print(rp))
  expect_true(any(grepl("# A tibble: 16", outn, fixed = TRUE)))
  expect_false(any(grepl("more rows", outn, fixed = TRUE)))
  expect_true(any(grepl("constant factor per unit of zbmi", outn, fixed = TRUE)))
})

test_that("an ordered and an unordered factor give the same differences", {
  d <- timeuse
  d$reg_o <- factor(d$region, ordered = TRUE)
  cdo <- declare_composition(d, parts, closure = 1440)
  po <- predict_contrast(comp_dv(cdo, covariates = c("reg_o", "zbmi")), "reg_o")
  pu <- predict_contrast(comp_dv(cdo, covariates = c("region", "zbmi")), "region")
  expect_equal(po$contrasts, pu$contrasts, tolerance = 1e-10)
})

test_that("character, logical and intercept-free covariates compare as their factor versions", {
  d <- timeuse
  d$sex_c <- as.character(d$sex)
  d$high <- d$zbmi > 0
  d$high_f <- factor(d$high)
  cdc <- declare_composition(d, parts, closure = 1440)
  ff <- comp_dv(cdc, covariates = c("sex", "high_f", "region"))
  fc <- comp_dv(cdc, covariates = c("sex_c", "high", "region"))
  expect_equal(predict_contrast(fc, "sex_c")$contrasts,
               predict_contrast(ff, "sex")$contrasts, tolerance = 1e-10)
  pf <- predict_contrast(ff, "high_f", ref = "TRUE", by = "region")
  pc <- predict_contrast(fc, "high", ref = TRUE, by = "region")
  expect_equal(pc$contrasts, pf$contrasts, tolerance = 1e-10)
  f0 <- comp_dv(cdc, formula = ilr() ~ 0 + region + sex + zbmi)
  f1 <- comp_dv(cdc, formula = ilr() ~ region + sex + zbmi)
  expect_equal(predict_contrast(f0, "region")$contrasts,
               predict_contrast(f1, "region")$contrasts, tolerance = 1e-10)
  expect_equal(predict_contrast(f0, "sex")$contrasts,
               predict_contrast(f1, "sex")$contrasts, tolerance = 1e-10)
})

# A fit with random -------------------------------------------------------------

if (requireNamespace("nlme", quietly = TRUE)) {
  w_parts <- c("SPT", "SB", "LPA", "MVPA")
  fit_w <- comp_dv(declare_composition(timeuse_waves, w_parts, closure = 1440),
                   covariates = c("wave", "sex", "zbmi"), random = "id")
}

# The closed composition at pivot coordinates `z`, and the fixed-effect rows of
# the equal-weight grid of one sex level: wave averaged, zbmi at its mean.
w_closed <- function(z) {
  z <- matrix(z, nrow = 1, dimnames = list(NULL, paste0("ilr", 1:3)))
  x <- as.matrix(robCompositions::pivotCoordInv(z))
  as.vector(x / sum(x) * 1440)
}
w_rows <- function(sex) {
  b <- nlme::fixef(fit_w$model)
  zbar <- mean(timeuse_waves$zbmi)
  l <- matrix(0, 3, length(b), dimnames = list(NULL, names(b)))
  for (j in 1:3) {
    pre <- paste0("coordilr", j)
    l[j, pre] <- 1
    l[j, paste0(pre, c(":waveT2", ":waveT3"))] <- 1 / 3
    l[j, paste0(pre, ":sexmale")] <- as.numeric(sex == "male")
    l[j, paste0(pre, ":zbmi")] <- zbar
  }
  l
}

test_that("a fit with random predicts the fixed-effect composition, with nlme's df", {
  skip_if_not_installed("nlme")
  pr <- predict_composition(fit_w, "sex")$predictions
  b <- nlme::fixef(fit_w$model)
  v <- stats::vcov(fit_w$model)
  q <- stats::qt(0.975, min(fit_w$model$fixDF$X))
  for (g in c("female", "male")) {
    l <- w_rows(g)
    z <- drop(l %*% b)
    est <- w_closed(z)
    jac <- matrix(0, 4, 3)
    for (j in 1:3) {
      e <- rep(0, 3)
      e[j] <- 1e-6
      jac[, j] <- (log(w_closed(z + e)) - log(w_closed(z - e))) / 2e-6
    }
    se <- sqrt(diag(jac %*% l %*% v %*% t(l) %*% t(jac)))
    rows <- pr[pr$sex == g, ]
    expect_equal(rows$estimate, est, tolerance = 1e-10)
    expect_equal(rows$conf.low, exp(log(est) - q * se), tolerance = 1e-6)
    expect_equal(rows$conf.high, exp(log(est) + q * se), tolerance = 1e-6)
  }
})

test_that("leaving out emmeans' nesting note changes no number", {
  skip_if_not_installed("nlme")
  quiet <- emmeans::ref_grid(fit_w$model, nesting = NULL)
  noted <- suppressMessages(emmeans::ref_grid(fit_w$model))
  expect_identical(summary(quiet)$prediction, summary(noted)$prediction)
  expect_identical(stats::vcov(quiet), stats::vcov(noted))
  expect_identical(summary(quiet)$df, summary(noted)$df)
  expect_no_message(predict_composition(fit_w, "wave"))
})

test_that("a factor contrast of a fit with random is the difference of its predictions", {
  skip_if_not_installed("nlme")
  pr <- predict_composition(fit_w, "sex")$predictions
  co <- predict_contrast(fit_w, "sex")$contrasts
  expect_equal(co$estimate,
               pr$estimate[pr$sex == "male"] - pr$estimate[pr$sex == "female"],
               tolerance = 1e-10)
  expect_equal(co$pct,
               100 * (pr$estimate[pr$sex == "male"] / pr$estimate[pr$sex == "female"] - 1),
               tolerance = 1e-10)
})

test_that("a numeric contrast of a fit with random compares one unit above the mean", {
  skip_if_not_installed("nlme")
  res <- predict_contrast(fit_w, "zbmi")
  zbar <- mean(timeuse_waves$zbmi)
  pr <- predict_composition(fit_w, "zbmi", at = list(zbmi = c(zbar, zbar + 1)))$predictions
  expect_identical(unique(res$contrasts$contrast), "1.254 - 0.2538")
  expect_equal(zbar, 0.2538, tolerance = 1e-3)
  expect_equal(res$contrasts$estimate,
               pr$estimate[5:8] - pr$estimate[1:4], tolerance = 1e-10)
})

test_that("the prints of a fit with random name nlme's degrees of freedom", {
  skip_if_not_installed("nlme")
  df <- min(fit_w$model$fixDF$X)
  line <- paste0("(", df, " degrees of freedom, nlme containment)")
  expect_true(any(grepl(line, capture.output(print(predict_composition(fit_w, "sex"))),
                        fixed = TRUE)))
  expect_true(any(grepl(line, capture.output(print(predict_contrast(fit_w, "zbmi"))),
                        fixed = TRUE)))
})

test_that("a fit with random still refuses several values for a held covariate", {
  skip_if_not_installed("nlme")
  expect_error(predict_composition(fit_w, "sex", at = list(zbmi = c(0, 1))),
               "more\\s+than\\s+one\\s+value")
  expect_error(predict_contrast(fit_w, "sex", at = list(wave = c("T1", "T2"))),
               "more\\s+than\\s+one\\s+value")
})

test_that("plot() draws the predictions and contrasts of a fit with random", {
  skip_if_not_installed("nlme")
  expect_s3_class(plot(predict_composition(fit_w, "wave")), "patchwork")
  expect_s3_class(plot(predict_contrast(fit_w, "sex")), "ggplot")
})
