# data-raw/timeuse_waves.R
#
# Generate `timeuse_waves`, a simulated dataset of repeated 24-hour time-use
# compositions of children nested in schools, used by the examples and tests
# of comp_dv() with `random`.
#
# Design:
#   * 20 schools, 12 children per school (240 children), three waves each
#     (T1, T2, T3), about 10% of child-waves missing at random, so children
#     have one to three rows and the groups are unbalanced.
#   * 4 movement-behaviour parts summing to 1440 min/day, with the names of
#     `timeuse`: SPT, SB, LPA, MVPA.
#   * Covariates: wave (within child), sex and zbmi (between child, zbmi at
#     baseline).
#   * The composition is generated on its pivot coordinates (order SPT, SB,
#     LPA, MVPA): fixed effects of wave, sex and zbmi; a school random
#     intercept vector, a child random intercept vector and a residual vector
#     per child-wave, each multivariate normal with a free covariance matrix
#     (the values are `B`, `G_school`, `G_child` and `R` below).
#
# The simulation is base R; tibble builds the table and usethis writes the .rda.
# Run with:  source("data-raw/timeuse_waves.R")

set.seed(20261209)

n_school <- 20L
n_child <- 12L
parts <- c("SPT", "SB", "LPA", "MVPA")

# Pivot coordinates and their inverse, written out so the script needs no
# package: z_j = sqrt((D-j)/(D-j+1)) * log(x_j / g(x_{j+1..D})).
pivot <- function(x) {
  D <- ncol(x)
  sapply(seq_len(D - 1), function(j) {
    rest <- x[, (j + 1):D, drop = FALSE]
    sqrt((D - j) / (D - j + 1)) * (log(x[, j]) - rowMeans(log(rest)))
  })
}
pivot_inv <- function(z, total) {
  D <- ncol(z) + 1
  V <- matrix(0, D, D - 1)
  for (j in seq_len(D - 1)) {
    V[j, j] <- sqrt((D - j) / (D - j + 1))
    V[(j + 1):D, j] <- -sqrt((D - j) / (D - j + 1)) / (D - j)
  }
  e <- exp(z %*% t(V))
  total * e / rowSums(e)
}
cov_ar <- function(sds, rho) {
  q <- length(sds)
  diag(sds) %*% (rho^abs(outer(seq_len(q), seq_len(q), "-"))) %*% diag(sds)
}
rmvn <- function(n, S) matrix(rnorm(n * ncol(S)), n) %*% chol(S)

base <- matrix(c(SPT = 560, SB = 560, LPA = 260, MVPA = 60), nrow = 1)
B <- rbind(
  intercept = pivot(base),
  waveT2 = c(-0.06, 0.08, -0.10),
  waveT3 = c(-0.10, 0.12, -0.15),
  sexmale = c(-0.04, -0.02, -0.20),
  zbmi = c(0.02, 0.05, -0.08)
)
G_school <- cov_ar(c(0.06, 0.08, 0.12), 0.3)
G_child <- cov_ar(c(0.15, 0.20, 0.30), 0.5)
R <- cov_ar(c(0.18, 0.15, 0.20), -0.3)

schools <- sprintf("school%02d", seq_len(n_school))
child <- data.frame(
  school = rep(schools, each = n_child),
  id = sprintf("c%03d", seq_len(n_school * n_child))
)
child$sex <- factor(sample(c("female", "male"), nrow(child), replace = TRUE),
                    levels = c("female", "male"))
child$zbmi <- round(rnorm(nrow(child), 0.3, 1), 2)

rows <- child[rep(seq_len(nrow(child)), each = 3), ]
rows$wave <- factor(rep(c("T1", "T2", "T3"), times = nrow(child)),
                    levels = c("T1", "T2", "T3"))
rows <- rows[runif(nrow(rows)) > 0.10, ]

X <- cbind(1, rows$wave == "T2", rows$wave == "T3", rows$sex == "male", rows$zbmi)
b_school <- rmvn(n_school, G_school)
b_child <- rmvn(nrow(child), G_child)
# Rows matched by position, so no label reaches the part columns as names.
Z <- X %*% B + b_school[match(rows$school, schools), ] +
  b_child[match(rows$id, child$id), ] + rmvn(nrow(rows), R)
comp <- pivot_inv(Z, 1440)
colnames(comp) <- parts
# One decimal place; SB takes the rounding so every row sums to 1440 exactly.
comp <- round(comp, 1)
comp[, "SB"] <- 1440 - rowSums(comp[, c("SPT", "LPA", "MVPA")])

timeuse_waves <- tibble::tibble(
  school = factor(rows$school, levels = schools),
  id = factor(rows$id),
  wave = rows$wave,
  sex = rows$sex,
  zbmi = rows$zbmi,
  SPT = comp[, "SPT"],
  SB = comp[, "SB"],
  LPA = comp[, "LPA"],
  MVPA = comp[, "MVPA"]
)

stopifnot(
  nrow(timeuse_waves) == 650L,
  nlevels(timeuse_waves$id) == 240L,
  all(abs(rowSums(timeuse_waves[parts]) - 1440) < 1e-6),
  all(timeuse_waves[parts] > 0),
  # the part columns are plain numbers, with no names
  !any(vapply(timeuse_waves[parts], function(x) !is.null(names(x)), logical(1))),
  # each child belongs to one school
  all(rowSums(table(timeuse_waves$id, timeuse_waves$school) > 0) == 1L)
)

usethis::use_data(timeuse_waves, overwrite = TRUE)
