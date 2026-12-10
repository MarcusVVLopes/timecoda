# Numerical benchmark of comp_dv() with `random`, the stacked multivariate
# linear mixed model of the pivot coordinates, on simulated compositions with
# known fixed effects and covariance matrices.
# Every reference is computed here: the coordinates by
# robCompositions::pivotCoord(), the stacked layout by hand, nlme::gls() and
# lme4::lmer() fits of it, and the delta method by hand on the gls estimates.

skip_on_cran()
skip_if_not_installed("nlme")
skip_if_not_installed("lme4")

closure <- 1440
parts <- c("sleep", "sedentary", "light", "mvpa")
covs <- c("time", "sex", "zbmi")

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
min_of <- function(z) inv_closed(matrix(z, nrow = 1))[1, ]
log_min <- function(z) log(min_of(z))
num_jac <- function(g, theta, h = 1e-6) {
  out <- matrix(NA_real_, length(g(theta)), length(theta))
  for (j in seq_along(theta)) {
    e <- rep(0, length(theta))
    e[j] <- h
    out[, j] <- (g(theta + e) - g(theta - e)) / (2 * h)
  }
  out
}
max_abs <- function(a, b) max(abs(as.numeric(unlist(a)) - as.numeric(unlist(b))))
# Relative to the size of each value, absolute below 1 (p-values, shares).
max_rel <- function(a, b) {
  a <- as.numeric(unlist(a))
  b <- as.numeric(unlist(b))
  max(abs(a - b) / pmax(abs(b), 1))
}

# `n_id` persons, each with a number of occasions drawn from `occasions`
# (1: one composition per person). Coordinates: fixed effects for time, sex
# and zbmi, a random intercept per person (several occasions only) and a
# residual, each with a free covariance matrix.
sim_comp <- function(seed, n_id, occasions) {
  set.seed(seed)
  q <- length(parts) - 1
  ar <- function(sds, rho) {
    m <- rho^abs(outer(seq_len(q), seq_len(q), "-"))
    diag(sds) %*% m %*% diag(sds)
  }
  b <- rbind(
    pivot_coords(matrix(c(540, 600, 240, 60), nrow = 1, dimnames = list(NULL, parts))),
    c(0.08, -0.05, 0.10), c(0.12, 0.03, -0.08), c(-0.06, 0.09, 0.05), c(0.03, -0.04, -0.07)
  )
  n_occ <- if (length(occasions) == 1) rep(occasions, n_id) else sample(occasions, n_id, replace = TRUE)
  person <- rep(seq_len(n_id), n_occ)
  time <- unlist(purrr::map(n_occ, function(m) sort(sample(c("T1", "T2", "T3"), m))))
  time <- factor(time, levels = c("T1", "T2", "T3"))
  sex <- factor(sample(c("F", "M"), n_id, replace = TRUE), levels = c("F", "M"))[person]
  zbmi <- round(stats::rnorm(n_id, 0.3, 1), 3)[person]
  x <- cbind(1, time == "T2", time == "T3", sex == "M", zbmi)
  z <- x %*% b +
    matrix(stats::rnorm(length(person) * q), ncol = q) %*% chol(ar(c(0.25, 0.185, 0.12), -0.4))
  if (max(occasions) > 1) {
    u <- matrix(stats::rnorm(n_id * q), ncol = q) %*% chol(ar(c(0.20, 0.275, 0.35), 0.5))
    z <- z + u[person, ]
  }
  comp <- inv_closed(z)
  colnames(comp) <- parts
  data.frame(id = sprintf("p%03d", person), time = time, sex = sex, zbmi = zbmi, comp)
}
# One row per composition and coordinate, the coordinates of part order `p`.
stack_by_hand <- function(dat, p) {
  x <- as.matrix(dat[p])
  z <- pivot_coords(x / rowSums(x) * closure)
  q <- ncol(z)
  long <- data.frame(
    obs = factor(rep(seq_len(nrow(z)), each = q)),
    k = rep(seq_len(q), times = nrow(z)),
    coord = factor(rep(colnames(z), times = nrow(z)), levels = colnames(z)),
    value = as.vector(t(z)),
    dat[rep(seq_len(nrow(z)), each = q), c("id", covs)]
  )
  long$id <- factor(long$id)
  long
}
# The equal-weight grid of the stacked fixed effects by hand: for each key of
# `focal` and each coordinate, the model-matrix rows over every level of the
# other factors, zbmi at its mean, averaged; then the delta method on the log
# and the minute scale, with t limits on `df`. Keys are compared with the
# first.
hand_predictions <- function(beta, v, data, focal, keys, df) {
  q <- length(parts) - 1
  coords <- paste0("ilr", seq_len(q))
  f <- ~ 0 + coord + coord:(time + sex + zbmi)
  held <- list(time = levels(data$time), sex = levels(data$sex), zbmi = mean(data$zbmi))
  held[[focal]] <- NULL
  l <- matrix(0, length(keys) * q, length(beta), dimnames = list(NULL, names(beta)))
  for (i in seq_along(keys)) {
    for (j in seq_len(q)) {
      nd <- expand.grid(c(rlang::set_names(list(keys[[i]]), focal), held, list(coord = coords[j])),
                        stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
      nd$coord <- factor(nd$coord, levels = coords)
      nd$time <- factor(nd$time, levels = levels(data$time))
      nd$sex <- factor(nd$sex, levels = levels(data$sex))
      l[(i - 1) * q + j, ] <- colMeans(stats::model.matrix(f, nd))[names(beta)]
    }
  }
  z <- matrix(drop(l %*% beta), nrow = length(keys), byrow = TRUE)
  vz <- l %*% v %*% t(l)
  d <- length(parts)
  nk <- length(keys)
  jl <- jm <- matrix(0, nk * d, nk * q)
  for (i in seq_len(nk)) {
    jl[(i - 1) * d + seq_len(d), (i - 1) * q + seq_len(q)] <- num_jac(log_min, z[i, ])
    jm[(i - 1) * d + seq_len(d), (i - 1) * q + seq_len(q)] <- num_jac(min_of, z[i, ])
  }
  v_log <- jl %*% vz %*% t(jl)
  v_min <- jm %*% vz %*% t(jm)
  est_log <- unlist(purrr::map(seq_len(nk), function(i) log_min(z[i, ])))
  crit <- stats::qt(0.975, df)
  se_log <- sqrt(diag(v_log))
  pred <- cbind(exp(est_log), exp(est_log - crit * se_log), exp(est_log + crit * se_log))
  con <- do.call(rbind, purrr::map(seq_len(nk)[-1], function(i) {
    ia <- (i - 1) * d + seq_len(d)
    ib <- seq_len(d)
    pse <- function(vm) sqrt(vm[cbind(ia, ia)] + vm[cbind(ib, ib)] - 2 * vm[cbind(ia, ib)])
    dif <- exp(est_log[ia]) - exp(est_log[ib])
    lr <- est_log[ia] - est_log[ib]
    cbind(dif, dif - crit * pse(v_min), dif + crit * pse(v_min),
          100 * (exp(lr) - 1), 100 * (exp(lr - crit * pse(v_log)) - 1),
          100 * (exp(lr + crit * pse(v_log)) - 1))
  }))
  list(pred = pred, con = con)
}

test_that("with one composition per person, comp_dv() equals the stacked generalized least squares fit", {
  dat <- sim_comp(11, 300, 1)
  lin <- comp_dv(declare_composition(dat, parts, closure = closure), covariates = covs)
  long <- stack_by_hand(dat, parts)
  g <- nlme::gls(value ~ 0 + coord + coord:(time + sex + zbmi), data = long,
                 weights = nlme::varIdent(form = ~ 1 | coord),
                 correlation = nlme::corSymm(form = ~ k | obs), method = "REML",
                 control = nlme::glsControl(maxIter = 200, msMaxIter = 200))
  b_lin <- stats::coef(lin$model)
  coords <- colnames(b_lin)
  stacked <- as.vector(outer(rownames(b_lin), coords, function(t, j) {
    ifelse(t == "(Intercept)", paste0("coord", j), paste0("coord", j, ":", t))
  }))
  in_lm <- as.vector(outer(rownames(b_lin), coords, function(t, j) paste0(j, ":", t)))
  expect_setequal(names(stats::coef(g)), stacked)
  expect_lte(max_abs(as.vector(b_lin), stats::coef(g)[stacked]), 1e-6)
  expect_lte(max_abs(stats::vcov(lin$model)[in_lm, in_lm], stats::vcov(g)[stacked, stacked]), 1e-6)

  df_res <- stats::df.residual(lin$model)
  for (focal in c("time", "zbmi")) {
    keys <- if (focal == "time") levels(dat$time) else mean(dat$zbmi) + 0:1
    h <- hand_predictions(stats::coef(g), stats::vcov(g), lin$data, focal, keys, df_res)
    pc <- predict_composition(lin, focal)$predictions
    ct <- predict_contrast(lin, focal)$contrasts
    expect_identical(pc$part, rep(parts, length(keys)))
    expect_identical(ct$part, rep(parts, length(keys) - 1))
    expect_lte(max_abs(pc$estimate, h$pred[, 1]), 1e-6)
    expect_lte(max_abs(c(pc$conf.low, pc$conf.high), h$pred[, 2:3]), 1e-3)
    expect_lte(max_abs(ct[c("estimate", "pct")], h$con[, c(1, 4)]), 1e-6)
    expect_lte(max_abs(ct[c("conf.low", "conf.high", "pct.low", "pct.high")], h$con[, c(2, 3, 5, 6)]), 1e-3)
  }
})

test_that("comp_dv() with random equals the lme4 form of the stacked model", {
  dat <- sim_comp(12, 150, 2:3)
  fit <- comp_dv(declare_composition(dat, parts, closure = closure), covariates = covs,
                 random = "id")
  m4 <- lme4::lmer(
    value ~ 0 + coord + coord:(time + sex + zbmi) + (0 + coord | id) + (0 + coord | obs),
    data = stack_by_hand(dat, parts), REML = TRUE,
    control = lme4::lmerControl(check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore",
                                optimizer = "bobyqa", calc.derivs = FALSE)
  )
  bn <- nlme::fixef(fit$model)
  expect_setequal(names(lme4::fixef(m4)), names(bn))
  expect_lte(max_abs(bn, lme4::fixef(m4)[names(bn)]), 1e-4)
  expect_lte(max_abs(stats::vcov(fit$model), as.matrix(stats::vcov(m4))[names(bn), names(bn)]), 1e-4)

  # The fit's matrices: sigma^2 times the pdMatrix, and the varIdent standard
  # deviations around the corSymm correlations (lower triangle by column).
  q <- length(parts) - 1
  ms <- fit$model$modelStruct
  sig <- fit$model$sigma
  g_id <- sig^2 * nlme::pdMatrix(ms$reStruct)$id
  w <- sig * stats::coef(ms$varStruct, unconstrained = FALSE, allCoef = TRUE)[paste0("ilr", seq_len(q))]
  cr <- diag(q)
  cr[lower.tri(cr)] <- stats::coef(ms$corStruct, unconstrained = FALSE)
  cr[upper.tri(cr)] <- t(cr)[upper.tri(cr)]
  r <- diag(w) %*% cr %*% diag(w)
  vc <- lme4::VarCorr(m4)
  g4 <- matrix(as.numeric(vc$id), q)
  r4 <- matrix(as.numeric(vc$obs), q) + diag(stats::sigma(m4)^2, q)
  expect_lte(max_abs(g_id, g4), 1e-4)
  expect_lte(max_abs(r, r4), 1e-4)
  shares <- summary(fit)$variance_share
  expect_identical(shares$level, c("id", "residual"))
  expect_lte(max_abs(shares$share, c(sum(diag(g4)), sum(diag(r4))) / sum(diag(g4) + diag(r4))), 1e-4)
})

test_that("comp_dv() with random gives the same tests, shares and predictions in another part order", {
  dat <- sim_comp(13, 150, 2:3)
  run <- function(p) {
    fit <- comp_dv(declare_composition(dat, p, closure = closure), covariates = covs,
                   random = "id")
    pp <- summary(fit)$per_part
    pc <- predict_composition(fit, "time")$predictions
    ct <- predict_contrast(fit, "zbmi")$contrasts
    list(
      omnibus = fit$omnibus[c("F", "num_df", "den_df", "p.value")],
      shares = summary(fit)$variance_share$share,
      per_part = pp[order(pp$term, pp$level, pp$part), c("estimate", "conf.low", "conf.high", "p.value")],
      predictions = pc[order(pc$time, pc$part), c("estimate", "conf.low", "conf.high")],
      contrasts = ct[order(ct$part), c("estimate", "conf.low", "conf.high", "pct", "pct.low", "pct.high")]
    )
  }
  a <- run(parts)
  b <- run(rev(parts))
  for (el in names(a)) {
    expect_lte(max_rel(b[[el]], a[[el]]), 1e-4)
  }
})
