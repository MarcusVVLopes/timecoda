# Numerical benchmark of the composition-as-outcome analysis: comp_dv(),
# summary.comp_dv(), predict_composition(), predict_contrast() and fit_check()
# on a comp_dv fit.
# Every reference is computed here: hand stats::lm() fits on
# robCompositions::pivotCoord() coordinates, car::Manova() for the type III
# tests, hand equal-weight grids back-transformed with
# robCompositions::pivotCoordInv(), the delta method by hand and Mardia's
# statistics by hand.

skip_on_cran()

closure <- 1440
parts <- c("MVPA", "LPA", "SB", "SPT")
tu <- as.data.frame(timeuse)
tu$A <- tu$MVPA + tu$LPA
tu$B <- tu$SB
tu$C <- tu$SPT
cd4 <- declare_composition(tu, parts, closure = closure)
cd3 <- declare_composition(tu, c("A", "B", "C"), closure = closure)
x4 <- as.matrix(tu[parts]) / rowSums(tu[parts]) * closure
x3 <- as.matrix(tu[c("A", "B", "C")]) / rowSums(tu[c("A", "B", "C")]) * closure
rhs_add <- "sex + region + zbmi"
rhs_int <- "sex * zbmi + region"
fit_add <- comp_dv(cd4, covariates = c("sex", "region", "zbmi"))
fit_int <- comp_dv(cd4, formula = ilr() ~ sex * zbmi + region)

max_abs <- function(a, b) max(abs(as.numeric(unlist(a)) - as.numeric(unlist(b))))
pivot_coords <- function(x, k = 1) {
  z <- as.matrix(robCompositions::pivotCoord(as.data.frame(x), pivotvar = k))
  colnames(z) <- paste0("ilr", seq_len(ncol(z)))
  rownames(z) <- NULL
  z
}
inv_closed <- function(z) {
  z <- as.matrix(z)
  colnames(z) <- paste0("ilr", seq_len(ncol(z)))
  x <- as.matrix(robCompositions::pivotCoordInv(z))
  x / rowSums(x) * closure
}
# A hand lm on the coordinates, with the data held in the call so that car can
# replay it.
hand_fit <- function(x, rhs, k = 1, univariate = FALSE) {
  d <- tu[c("sex", "region", "zbmi")]
  rownames(d) <- NULL
  Y <- pivot_coords(x, k)
  if (univariate) {
    d$ilr1 <- Y[, 1]
    f <- stats::as.formula(paste("ilr1 ~", rhs), env = globalenv())
  } else {
    d$Y <- Y
    f <- stats::as.formula(paste("Y ~", rhs), env = globalenv())
  }
  eval(bquote(stats::lm(.(f), data = .(d))))
}
# The equal-weight reference grid by hand: model-matrix rows of every
# combination of the other factors, numeric covariates at their mean (unless
# pinned by `at`), averaged; the coordinates' estimates and joint covariance.
hand_grid <- function(m, focal, keys, at = list()) {
  d <- tu
  tt <- stats::delete.response(stats::terms(m))
  others <- setdiff(all.vars(tt), focal)
  held <- purrr::map(rlang::set_names(others), function(v) {
    if (v %in% names(at)) at[[v]] else if (is.factor(d[[v]])) levels(d[[v]]) else mean(d[[v]])
  })
  b <- stats::coef(m)
  p <- nrow(b)
  nc <- ncol(b)
  xbars <- purrr::map(keys, function(k) {
    nd <- expand.grid(c(rlang::set_names(list(k), focal), held),
                      stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
    for (v in intersect(names(nd), names(m$xlevels))) {
      nd[[v]] <- factor(nd[[v]], levels = m$xlevels[[v]])
    }
    mf <- stats::model.frame(tt, nd, xlev = m$xlevels)
    colMeans(stats::model.matrix(tt, mf, contrasts.arg = m$contrasts))
  })
  z <- t(vapply(xbars, function(xb) drop(xb %*% b), numeric(nc)))
  l <- matrix(0, length(keys) * nc, p * nc)
  for (i in seq_along(keys)) {
    for (j in seq_len(nc)) l[(i - 1) * nc + j, (j - 1) * p + seq_len(p)] <- xbars[[i]]
  }
  list(z = z, v = l %*% stats::vcov(m) %*% t(l), df = stats::df.residual(m))
}
num_jac <- function(g, theta, h = 1e-6) {
  g0 <- g(theta)
  out <- matrix(NA_real_, length(g0), length(theta))
  for (j in seq_along(theta)) {
    e <- rep(0, length(theta))
    e[j] <- h
    out[, j] <- (g(theta + e) - g(theta - e)) / (2 * h)
  }
  out
}
log_min <- function(z) log(inv_closed(matrix(z, nrow = 1))[1, ])

test_that("comp_dv coefficients and covariance equal a hand multivariate lm on pivot coordinates", {
  for (case in list(list(fit_add, x4, rhs_add), list(fit_int, x4, rhs_int),
                    list(comp_dv(cd3, covariates = c("sex", "region", "zbmi")), x3, rhs_add))) {
    hm <- hand_fit(case[[2]], case[[3]])
    expect_identical(dimnames(stats::coef(case[[1]]$model)), dimnames(stats::coef(hm)))
    expect_lte(max_abs(stats::coef(case[[1]]$model), stats::coef(hm)), 1e-10)
    expect_identical(dimnames(stats::vcov(case[[1]]$model)), dimnames(stats::vcov(hm)))
    expect_lte(max_abs(stats::vcov(case[[1]]$model), stats::vcov(hm)), 1e-10)
  }
})

test_that("the type III tests equal car::Manova for additive, interaction and polynomial models", {
  skip_if_not_installed("car")
  pillai <- function(h, e, q, dfe) {
    eig <- Re(eigen(solve(e, h), only.values = TRUE)$values)
    p <- length(eig)
    s <- min(p, q)
    m <- 0.5 * (abs(p - q) - 1)
    n <- 0.5 * (dfe - p - 1)
    stat <- sum(eig / (1 + eig))
    f <- ((2 * n + s + 1) / (2 * m + s + 1) * stat) / (s - stat)
    c(stat, f, s * (2 * m + s + 1), s * (2 * n + s + 1),
      stats::pf(f, s * (2 * m + s + 1), s * (2 * n + s + 1), lower.tail = FALSE))
  }
  for (rhs in c(rhs_add, rhs_int, "sex * region + zbmi", "poly(zbmi, 2) + sex")) {
    fit <- comp_dv(cd4, formula = stats::as.formula(paste("ilr() ~", rhs)))
    cm <- car::Manova(hand_fit(x4, rhs), type = 3)
    om <- fit$omnibus
    expect_setequal(om$term, setdiff(cm$terms, "(Intercept)"))
    ref <- t(vapply(om$term, function(t) pillai(cm$SSP[[t]], cm$SSPE, cm$df[[t]], cm$error.df),
                    numeric(5)))
    ours <- as.matrix(om[c("statistic", "approx_F", "num_df", "den_df", "p.value")])
    expect_lte(max_abs(ours, ref), 1e-10)
  }
})

test_that("the type III tests do not depend on the order of the parts", {
  rev_add <- comp_dv(declare_composition(tu, rev(parts), closure = closure),
                     covariates = c("sex", "region", "zbmi"))
  rev_int <- comp_dv(declare_composition(tu, rev(parts), closure = closure),
                     formula = ilr() ~ sex * zbmi + region)
  cols <- c("statistic", "approx_F", "num_df", "den_df", "p.value")
  expect_identical(rev_add$omnibus$term, fit_add$omnibus$term)
  expect_lte(max_abs(rev_add$omnibus[cols], fit_add$omnibus[cols]), 1e-10)
  expect_lte(max_abs(rev_int$omnibus[cols], fit_int$omnibus[cols]), 1e-10)
})

test_that("each per-part row equals a refit with that part as the pivot", {
  for (case in list(list(fit_add, rhs_add), list(fit_int, rhs_int))) {
    pp <- summary(case[[1]])$per_part
    for (k in seq_along(parts)) {
      rk <- hand_fit(x4, case[[2]], k = k, univariate = TRUE)
      ct <- stats::coef(summary(rk))[-1, , drop = FALSE]
      ci <- stats::confint(rk)[-1, , drop = FALSE]
      rows <- pp[pp$part == parts[k], ]
      expect_lte(max_abs(rows$estimate, ct[, "Estimate"]), 1e-12)
      expect_lte(max_abs(c(rows$conf.low, rows$conf.high), c(ci[, 1], ci[, 2])), 1e-12)
      expect_lte(max_abs(rows$p.value, ct[, "Pr(>|t|)"]), 1e-12)
      balance <- sqrt(3 / 4) * log(x4[, k] / exp(rowMeans(log(x4[, -k]))))
      expect_lte(max_abs(pivot_coords(x4, k)[, 1], balance), 1e-12)
    }
  }
})

test_that("the ratio reading equals the change in the ratio of a part to the geometric mean of the others", {
  hm <- hand_fit(x4, rhs_int)
  part_ratio <- function(nd) {
    x <- inv_closed(stats::predict(hm, newdata = nd))[1, ]
    purrr::map_dbl(seq_along(x), function(k) x[k] / exp(mean(log(x[-k]))))
  }
  base <- data.frame(sex = factor("female", levels = c("female", "male")),
                     region = factor("A", levels = c("A", "B", "C")), zbmi = 0)
  with_value <- function(nd, ...) {
    nd[names(list(...))] <- list(...)
    nd
  }
  male <- with_value(base, sex = factor("male", levels = c("female", "male")))
  hand <- c(
    part_ratio(male) / part_ratio(base),
    part_ratio(with_value(base, zbmi = 1)) / part_ratio(base),
    part_ratio(with_value(base, region = factor("B", levels = c("A", "B", "C")))) / part_ratio(base),
    part_ratio(with_value(base, region = factor("C", levels = c("A", "B", "C")))) / part_ratio(base),
    part_ratio(with_value(male, zbmi = 1)) * part_ratio(base) /
      (part_ratio(male) * part_ratio(with_value(base, zbmi = 1)))
  )
  pr <- summary(fit_int, ratio = TRUE)$per_part
  expect_identical(rownames(stats::coef(hm))[-1], c("sexmale", "zbmi", "regionB", "regionC", "sexmale:zbmi"))
  expect_lte(max_abs(pr$estimate, hand), 1e-10)
  lim <- purrr::map(seq_along(parts), function(k) {
    exp(stats::confint(hand_fit(x4, rhs_int, k = k, univariate = TRUE))[-1, ] / sqrt(3 / 4))
  })
  lo <- as.vector(t(vapply(lim, function(l) l[, 1], numeric(5))))
  hi <- as.vector(t(vapply(lim, function(l) l[, 2], numeric(5))))
  expect_lte(max_abs(c(pr$conf.low, pr$conf.high), c(lo, hi)), 1e-10)
})

test_that("predictions with no other covariate equal the closed geometric mean of each group", {
  for (case in list(list(cd4, x4), list(cd3, x3))) {
    for (focal in c("sex", "region")) {
      pr <- predict_composition(comp_dv(case[[1]], covariates = focal), focal)$predictions
      levs <- levels(tu[[focal]])
      gm <- unlist(purrr::map(levs, function(l) {
        g <- exp(colMeans(log(case[[2]][tu[[focal]] == l, , drop = FALSE])))
        g / sum(g) * closure
      }))
      expect_identical(pr[[focal]], rep(levs, each = ncol(case[[2]])))
      expect_lte(max_abs(pr$estimate, gm), 1e-10)
    }
  }
})

test_that("predictions with covariates equal a hand equal-weight prediction, back-transformed and closed", {
  cases <- list(
    list(fit_add, rhs_add, "sex", list()),
    list(fit_add, rhs_add, "region", list()),
    list(fit_add, rhs_add, "region", list(sex = "male")),
    list(fit_int, rhs_int, "sex", list()),
    list(fit_int, rhs_int, "region", list(zbmi = 1))
  )
  for (case in cases) {
    at <- if (length(case[[4]])) case[[4]] else NULL
    pr <- suppressMessages(predict_composition(case[[1]], case[[3]], at = at))$predictions
    keys <- unique(pr[[case[[3]]]])
    hg <- hand_grid(hand_fit(x4, case[[2]]), case[[3]], keys, case[[4]])
    expect_identical(pr$part, rep(parts, length(keys)))
    expect_lte(max_abs(pr$estimate, as.vector(t(inv_closed(hg$z)))), 1e-10)
  }
})

test_that("prediction and percent intervals equal a hand delta method with a numerical Jacobian", {
  for (conf_level in c(0.95, 0.9)) {
    pred <- predict_composition(fit_add, "region", conf_level = conf_level)$predictions
    res <- predict_contrast(fit_add, "region", pairwise = TRUE, conf_level = conf_level)
    keys <- unique(pred$region)
    hg <- hand_grid(hand_fit(x4, rhs_add), "region", keys)
    q <- stats::qt(1 - (1 - conf_level) / 2, hg$df)
    est <- unlist(purrr::map(seq_along(keys), function(i) log_min(hg$z[i, ])))
    jac <- matrix(0, 12, 9)
    for (i in seq_along(keys)) {
      jac[(i - 1) * 4 + 1:4, (i - 1) * 3 + 1:3] <- num_jac(log_min, hg$z[i, ])
    }
    v_log <- jac %*% hg$v %*% t(jac)
    se <- sqrt(diag(v_log))
    expect_lte(max_abs(c(pred$conf.low, pred$conf.high),
                       exp(c(est - q * se, est + q * se))), 1e-6)
    co <- res$contrasts
    ab <- purrr::map(strsplit(co$contrast, " - ", fixed = TRUE), match, keys)
    ia <- (purrr::map_int(ab, 1) - 1) * 4 + match(co$part, parts)
    ib <- (purrr::map_int(ab, 2) - 1) * 4 + match(co$part, parts)
    d <- est[ia] - est[ib]
    d_se <- sqrt(v_log[cbind(ia, ia)] + v_log[cbind(ib, ib)] - 2 * v_log[cbind(ia, ib)])
    expect_lte(max_abs(c(co$pct, co$pct.low, co$pct.high),
                       100 * (exp(c(d, d - q * d_se, d + q * d_se)) - 1)), 1e-6)
  }
})

test_that("differences in minutes equal a hand delta method on the minute scale", {
  res <- suppressMessages(predict_contrast(fit_int, "region", ref = "B", pairwise = TRUE))
  keys <- unique(predict_composition(fit_int, "region")$predictions$region)
  hg <- hand_grid(hand_fit(x4, rhs_int), "region", keys)
  basis <- pivot_coords(exp(diag(4)), 1)
  mins <- as.vector(t(inv_closed(hg$z)))
  jac <- matrix(0, 12, 9)
  for (i in seq_along(keys)) {
    p <- mins[(i - 1) * 4 + 1:4] / closure
    jac[(i - 1) * 4 + 1:4, (i - 1) * 3 + 1:3] <- closure * (diag(p) - outer(p, p)) %*% basis
  }
  v_min <- jac %*% hg$v %*% t(jac)
  co <- res$contrasts
  ab <- purrr::map(strsplit(co$contrast, " - ", fixed = TRUE), match, keys)
  ia <- (purrr::map_int(ab, 1) - 1) * 4 + match(co$part, parts)
  ib <- (purrr::map_int(ab, 2) - 1) * 4 + match(co$part, parts)
  d <- mins[ia] - mins[ib]
  d_se <- sqrt(v_min[cbind(ia, ia)] + v_min[cbind(ib, ib)] - 2 * v_min[cbind(ia, ib)])
  q <- stats::qt(0.975, hg$df)
  expect_identical(nrow(co), 12L)
  expect_lte(max_abs(c(co$estimate, co$conf.low, co$conf.high),
                     c(d, d - q * d_se, d + q * d_se)), 1e-8)
})

test_that("numeric contrasts equal the differences of hand back-transformed predictions", {
  cases <- list(
    list(fit_add, rhs_add, 0, list(zbmi = c(-1, 1, 2))),
    list(fit_add, rhs_add, 0.5, list(zbmi = c(-1.234, 2), sex = "male")),
    list(fit_int, rhs_int, 0, list(zbmi = c(-2, -1, 1, 2)))
  )
  for (case in cases) {
    res <- suppressMessages(predict_contrast(case[[1]], "zbmi", ref = case[[3]], at = case[[4]]))
    keys <- sort(c(case[[3]], case[[4]]$zbmi))
    at_pred <- case[[4]]
    at_pred$zbmi <- keys
    pred <- suppressMessages(predict_composition(case[[1]], "zbmi", at = at_pred))$predictions
    expect_equal(unique(pred$zbmi), keys)
    hg <- hand_grid(hand_fit(x4, case[[2]]), "zbmi", keys,
                    case[[4]][setdiff(names(case[[4]]), "zbmi")])
    mins <- inv_closed(hg$z)
    expect_lte(max_abs(pred$estimate, as.vector(t(mins))), 1e-10)
    ref_row <- mins[match(case[[3]], keys), ]
    others <- mins[-match(case[[3]], keys), , drop = FALSE]
    expect_lte(max_abs(res$contrasts$estimate, as.vector(t(sweep(others, 2, ref_row)))), 1e-10)
    expect_lte(max_abs(res$contrasts$pct, as.vector(t(100 * (sweep(others, 2, ref_row, "/") - 1)))), 1e-10)
  }
})

test_that("the Mardia rows equal a hand computation of Mardia's statistics", {
  hand_mardia <- function(r, small_sample) {
    n <- nrow(r)
    p <- ncol(r)
    rc <- sweep(r, 2, colMeans(r))
    z <- rc %*% solve(chol(crossprod(rc) / n))
    b1 <- sum(tcrossprod(z)^3) / n^2
    b2 <- mean(rowSums(z^2)^2)
    k <- if (small_sample) (p + 1) * (n + 1) * (n + 3) / (n * ((n + 1) * (p + 1) - 6)) else 1
    skew <- n * k * b1 / 6
    df <- p * (p + 1) * (p + 2) / 6
    kurt <- (b2 - p * (p + 2)) / sqrt(8 * p * (p + 2) / n)
    c(skew, kurt, df, stats::pchisq(skew, df, lower.tail = FALSE),
      2 * stats::pnorm(abs(kurt), lower.tail = FALSE))
  }
  rows15 <- c(4, 27, 51, 63, 88, 102, 130, 151, 177, 199, 214, 238, 260, 281, 296)
  small <- tu[rows15, ]
  cd_small <- declare_composition(small, parts, closure = closure)
  x_small <- as.matrix(small[parts]) / rowSums(small[parts]) * closure
  d_small <- small[c("sex", "zbmi")]
  rownames(d_small) <- NULL
  d_small$Y <- pivot_coords(x_small)
  cases <- list(
    list(fit_add, stats::residuals(hand_fit(x4, rhs_add)), FALSE),
    list(comp_dv(cd3, covariates = c("sex", "region", "zbmi")),
         stats::residuals(hand_fit(x3, rhs_add)), FALSE),
    list(comp_dv(cd_small, covariates = c("sex", "zbmi")),
         stats::residuals(stats::lm(Y ~ sex + zbmi, data = d_small)), TRUE)
  )
  for (case in cases) {
    tests <- fit_check(case[[1]], plot = FALSE)$tests
    ours <- tests[match(c("Mardia skewness", "Mardia kurtosis"), tests$check), ]
    expect_lte(max_abs(c(ours$statistic, ours$df[1], ours$p.value),
                       hand_mardia(case[[2]], case[[3]])), 1e-10)
  }
})
