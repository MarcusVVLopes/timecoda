# summary.comp_dv(): the type III tests and each covariate on each part against
# the geometric mean of the remaining parts; its print method and pub_ready().

parts <- c("MVPA", "LPA", "SB", "SPT")
cd <- declare_composition(timeuse, parts, closure = 1440, units = "min/day")
fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))
s <- summary(fit)

test_that("summary() returns a visible summary_comp_dv with its tables and metadata", {
  expect_true(withVisible(summary(fit))$visible)
  expect_s3_class(s, "summary_comp_dv")
  expect_named(s, c("omnibus", "per_part", "reference", "parts", "labels",
                    "covariates", "conf_level", "ratio", "scale", "test", "n",
                    "n_dropped", "df_residual", "total", "units",
                    "has_interaction"))
  expect_identical(s$omnibus, fit$omnibus)
  expect_identical(s$test, "Pillai")
  expect_equal(s$scale, sqrt(3 / 4))
  expect_identical(s$n, 300L)
  expect_identical(s$df_residual, 295L)
})

test_that("per_part has one row per non-intercept coefficient and part", {
  expect_named(s$per_part, c("term", "level", "part", "label", "estimate",
                             "conf.low", "conf.high", "p.value"))
  expect_identical(nrow(s$per_part), 4L * 4L)
  expect_identical(s$per_part$part, rep(parts, 4))
  expect_identical(unique(s$per_part$term), c("sex", "region", "zbmi"))
  expect_true(all(s$per_part$p.value > 0 & s$per_part$p.value <= 1))
})

test_that("each part's row equals the ilr1 row of a refit with that part as pivot", {
  crit <- stats::qt(0.975, df = 295)
  for (k in seq_along(parts)) {
    cdk <- declare_composition(timeuse, c(parts[k], parts[-k]), closure = 1440)
    mk <- comp_dv(cdk, covariates = c("sex", "region", "zbmi"))$model
    co <- stats::coef(summary(mk))[["Response ilr1"]][-1, ]
    rows <- s$per_part[s$per_part$part == parts[k], ]
    expect_equal(rows$estimate, unname(co[, "Estimate"]), tolerance = 1e-10)
    expect_equal(rows$conf.low, unname(co[, "Estimate"] - crit * co[, "Std. Error"]),
                 tolerance = 1e-10)
    expect_equal(rows$p.value, unname(co[, "Pr(>|t|)"]), tolerance = 1e-10)
  }
})

test_that("ratio = TRUE gives exp(estimate / sqrt((D - 1) / D)) with the same p-value", {
  sr <- summary(fit, ratio = TRUE)
  k <- sqrt(3 / 4)
  expect_equal(sr$per_part$estimate, exp(s$per_part$estimate / k))
  expect_equal(sr$per_part$conf.low, exp(s$per_part$conf.low / k))
  expect_equal(sr$per_part$conf.high, exp(s$per_part$conf.high / k))
  expect_identical(sr$per_part$p.value, s$per_part$p.value)
  expect_true(sr$ratio)
})

test_that("conf_level changes the intervals and a value outside (0, 1) is refused", {
  s90 <- summary(fit, conf_level = 0.90)
  expect_identical(s90$per_part$estimate, s$per_part$estimate)
  expect_true(all(s90$per_part$conf.high - s90$per_part$conf.low <
                    s$per_part$conf.high - s$per_part$conf.low))
  expect_error(summary(fit, conf_level = 1), "conf_level")
  expect_error(summary(fit, conf_level = 0), "conf_level")
})

test_that("a factor term carries its reference level and a numeric term none", {
  expect_identical(s$reference$term, c("sex", "region"))
  expect_identical(s$reference$level, c("female", "A"))
  expect_identical(unique(s$per_part$level[s$per_part$term == "region"]), c("B", "C"))
  expect_true(all(is.na(s$per_part$level[s$per_part$term == "zbmi"])))
})

test_that("an interaction term gives its own rows and its note", {
  si <- summary(comp_dv(cd, covariates = "sex * zbmi"))
  expect_true(si$has_interaction)
  rows <- si$per_part[si$per_part$term == "sex:zbmi", ]
  expect_identical(nrow(rows), 4L)
  expect_identical(unique(rows$level), "male")
  out <- capture.output(print(si))
  expect_true(any(grepl("The rows of a covariate in an interaction", out, fixed = TRUE)))
  expect_false(any(grepl("The rows of a covariate in an interaction",
                         capture.output(print(s)), fixed = TRUE)))
})

test_that("print() shows the header and both tables with every row, invisibly", {
  out <- capture.output(res <- withVisible(print(s)))
  expect_false(res$visible)
  expect_match(out[1], "<comp_dv>")
  expect_true(any(grepl("Type III tests (Pillai's trace)", out, fixed = TRUE)))
  expect_true(any(grepl("# A tibble: 16", out, fixed = TRUE)))
  expect_false(any(grepl("more rows", out, fixed = TRUE)))
  expect_true(any(grepl("Reference levels: sex = female, region = A.", out, fixed = TRUE)))
})

test_that("pub_ready() returns an omnibus table and a wide per_part table", {
  skip_if_not_installed("gt")
  g <- pub_ready(s)
  expect_named(g, c("omnibus", "per_part"))
  expect_s3_class(g$omnibus, "gt_tbl")
  expect_true("p.value" %in% names(g$omnibus[["_data"]]))
  pd <- g$per_part[["_data"]]
  expect_identical(names(pd), c("row", parts))
  heads <- unlist(g$per_part[["_boxhead"]]$column_label)
  expect_true(all(paste(parts, "vs remaining") %in% heads))
  expect_identical(unname(unlist(pd[pd$row == "female", parts])), rep("Ref", 4))
  expect_false("p.value" %in% names(pd))
})

test_that("the rendered cells follow digits and the footnote follows ratio", {
  skip_if_not_installed("gt")
  cell <- function(sx, dg) pub_ready(sx, digits = dg)$per_part[["_data"]]$MVPA[
    pub_ready(sx, digits = dg)$per_part[["_data"]]$row == "zbmi"]
  expect_match(cell(s, 2), "^-0\\.52 \\(-0\\.\\d{2}, -0\\.\\d{2}\\)$")
  expect_match(cell(s, 3), "^-0\\.518 \\(-0\\.\\d{3}, -0\\.\\d{3}\\)$")
  note <- function(sx) unlist(pub_ready(sx)$per_part[["_source_notes"]])
  expect_match(note(s)[1], "coefficient of the covariate")
  expect_match(note(summary(fit, ratio = TRUE))[1], "factor by which the ratio")
})

test_that("display labels head the columns", {
  skip_if_not_installed("gt")
  cdl <- declare_composition(timeuse, parts, closure = 1440,
                             labels = c(MVPA = "Exercise", SPT = "Sleep"))
  sl <- summary(comp_dv(cdl, covariates = c("sex", "zbmi")))
  expect_identical(unique(sl$per_part$label), c("Exercise", "LPA", "SB", "Sleep"))
  heads <- unlist(pub_ready(sl)$per_part[["_boxhead"]]$column_label)
  expect_true(all(c("Exercise vs remaining", "Sleep vs remaining") %in% heads))
})

test_that("rows follow lm()'s coefficient names, with no reference where lm() has none", {
  d <- timeuse
  d$reg_o <- factor(d$region, ordered = TRUE)
  d$high <- d$zbmi > 0
  cdo <- declare_composition(d, parts, closure = 1440)
  so <- summary(comp_dv(cdo, covariates = c("sex", "reg_o", "high")))
  expect_identical(unique(so$per_part$level[so$per_part$term == "reg_o"]),
                   c(".L", ".Q"))
  expect_identical(so$reference$term, c("sex", "high"))
  expect_identical(so$reference$level, c("female", "FALSE"))
  s0 <- summary(comp_dv(cd, formula = ilr() ~ 0 + region + sex + zbmi))
  expect_identical(unique(s0$per_part$level[s0$per_part$term == "region"]),
                   c("A", "B", "C"))
  expect_identical(s0$reference$term, "sex")
  expect_identical(s0$reference$level, "female")
  expect_true(any(grepl("Reference levels: sex = female.",
                        capture.output(print(s0)), fixed = TRUE)))
})

test_that("a namespaced basis or a level holding \":\" keeps its level in the rows", {
  skip_if_not_installed("gt")
  for (term in c("splines::ns(zbmi, 2)", "splines::bs(zbmi, 3)")) {
    sn <- summary(comp_dv(cd, covariates = c("sex", term)))
    k <- if (grepl("bs", term, fixed = TRUE)) 3L else 2L
    expect_identical(sn$per_part$level[sn$per_part$term == term],
                     rep(as.character(seq_len(k)), each = 4))
    expect_identical(pub_ready(sn)$per_part[["_data"]]$row,
                     c("sex", "female", "male", term, as.character(seq_len(k))))
  }
  d <- timeuse
  d$reg2 <- factor(paste0("r:", d$region))
  s2 <- summary(comp_dv(declare_composition(d, parts, closure = 1440),
                        covariates = c("reg2", "sex * zbmi")))
  expect_identical(unique(s2$per_part$level[s2$per_part$term == "reg2"]),
                   c("r:B", "r:C"))
  expect_identical(unique(s2$per_part$level[s2$per_part$term == "sex:zbmi"]), "male")
})

test_that("a model with no factor has an empty reference table and pub_ready() warns nothing", {
  skip_if_not_installed("gt")
  sp <- summary(comp_dv(cd, covariates = "poly(zbmi, 2)"))
  expect_named(sp$reference, c("term", "level"))
  expect_identical(nrow(sp$reference), 0L)
  expect_no_warning(g <- pub_ready(sp))
  expect_identical(g$per_part[["_data"]]$row, c("poly(zbmi, 2)", "1", "2"))
})

# A fit with random -------------------------------------------------------------

if (requireNamespace("nlme", quietly = TRUE)) {
  w_parts <- c("SPT", "SB", "LPA", "MVPA")
  fit_w <- comp_dv(declare_composition(timeuse_waves, w_parts, closure = 1440),
                   covariates = c("wave", "sex", "zbmi"), random = "id")
  s_w <- summary(fit_w)
}

test_that("summary() of a fit with random carries the Wald test, nlme's df and the shares", {
  skip_if_not_installed("nlme")
  expect_s3_class(s_w, "summary_comp_dv")
  expect_named(s_w, c("omnibus", "per_part", "reference", "parts", "labels",
                      "covariates", "conf_level", "ratio", "scale", "test", "n",
                      "n_dropped", "df_residual", "total", "units",
                      "has_interaction", "random", "groups", "variance_share"))
  expect_identical(s_w$test, "Wald")
  expect_identical(s_w$n, 650L)
  expect_identical(s_w$df_residual, min(fit_w$model$fixDF$X))
  expect_identical(s_w$groups, "id (240 groups)")
  expect_identical(s_w$reference$term, c("wave", "sex"))
})

test_that("each term's test is nlme's marginal F test of its coefficients on every coordinate", {
  skip_if_not_installed("nlme")
  ref <- stats::anova(fit_w$model, type = "marginal")
  rows <- paste0("coord:", s_w$omnibus$term)
  expect_equal(s_w$omnibus$F, ref[rows, "F-value"], tolerance = 1e-8)
  expect_equal(s_w$omnibus$num_df, ref[rows, "numDF"])
  expect_equal(s_w$omnibus$den_df, ref[rows, "denDF"])
  expect_equal(s_w$omnibus$p.value, ref[rows, "p-value"], tolerance = 1e-8)
  expect_false("coord" %in% s_w$omnibus$term)
})

test_that("the first part's rows are nlme's ilr1 coefficients, with its t tests", {
  skip_if_not_installed("nlme")
  tt <- summary(fit_w$model)$tTable
  rows <- grep("^coordilr1:", rownames(tt))
  first <- s_w$per_part[s_w$per_part$part == "SPT", ]
  expect_equal(first$estimate, unname(tt[rows, "Value"]), tolerance = 1e-12)
  crit <- stats::qt(0.975, tt[rows, "DF"])
  expect_equal(first$conf.high, unname(tt[rows, "Value"] + crit * tt[rows, "Std.Error"]),
               tolerance = 1e-10)
  expect_equal(first$p.value, unname(tt[rows, "p-value"]), tolerance = 1e-10)
})

test_that("another part's rows equal a refit with that part as the pivot", {
  skip_if_not_installed("nlme")
  rev_w <- comp_dv(declare_composition(timeuse_waves, rev(w_parts), closure = 1440),
                   covariates = c("wave", "sex", "zbmi"), random = "id")
  tt <- summary(rev_w$model)$tTable
  rows <- grep("^coordilr1:", rownames(tt))
  last <- s_w$per_part[s_w$per_part$part == "MVPA", ]
  expect_equal(last$estimate, unname(tt[rows, "Value"]), tolerance = 1e-4)
  expect_equal(last$p.value, unname(tt[rows, "p-value"]), tolerance = 1e-3)
  expect_equal(summary(rev_w)$variance_share$share, s_w$variance_share$share,
               tolerance = 1e-4)
})

test_that("the variance shares are traces of the estimated matrices over their sum", {
  skip_if_not_installed("nlme")
  vc <- nlme::VarCorr(fit_w$model)
  g <- sum(as.numeric(vc[c("coordilr1", "coordilr2", "coordilr3"), "Variance"]))
  w <- stats::coef(fit_w$model$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
  r <- fit_w$model$sigma^2 * sum(w^2)
  expect_identical(s_w$variance_share$level, c("id", "residual"))
  expect_equal(s_w$variance_share$share, c(g, r) / (g + r), tolerance = 1e-6)
  expect_equal(sum(s_w$variance_share$share), 1)
})

test_that("print() shows the mixed-model header, the Wald tests and the shares", {
  skip_if_not_installed("nlme")
  out <- capture.output(print(s_w))
  expect_identical(out[1], "<comp_dv> compositional multivariate linear mixed model")
  expect_true(any(grepl("Random intercepts: id (240 groups)", out, fixed = TRUE)))
  expect_true(any(grepl(
    "Observations used: 650 compositions (1696 denominator degrees of freedom, nlme containment)",
    out, fixed = TRUE)))
  expect_true(any(grepl("Type III tests (joint Wald F)", out, fixed = TRUE)))
  expect_true(any(grepl("Share of the composition's total variance", out, fixed = TRUE)))
  expect_true(any(grepl("^  between id groups: [0-9.]+%$", out)))
  expect_true(any(grepl("^  within compositions \\(residual\\): [0-9.]+%$", out)))
})

test_that("ratio = TRUE reads a fit with random as it reads a linear fit", {
  skip_if_not_installed("nlme")
  sr <- summary(fit_w, ratio = TRUE)
  expect_equal(sr$per_part$estimate, exp(s_w$per_part$estimate / sqrt(3 / 4)))
  expect_identical(sr$per_part$p.value, s_w$per_part$p.value)
})

test_that("pub_ready() of a fit with random gives its Wald table and the per-part table", {
  skip_if_not_installed("nlme")
  skip_if_not_installed("gt")
  g <- pub_ready(s_w)
  expect_named(g, c("omnibus", "per_part"))
  expect_identical(names(g$omnibus[["_data"]]), c("term", "F", "df", "p.value"))
  expect_match(unlist(g$omnibus[["_source_notes"]])[1], "nlme \\(containment\\)")
  expect_identical(g$omnibus[["_heading"]]$title, "Type III tests")
  expect_identical(names(g$per_part[["_data"]]), c("row", w_parts))
})

test_that("a namespaced basis in a fit with random keeps its level in the rows", {
  skip_if_not_installed("nlme")
  skip_if_not_installed("gt")
  sn <- summary(comp_dv(declare_composition(timeuse_waves, w_parts, closure = 1440),
                        covariates = c("wave", "splines::ns(zbmi, 2)"), random = "id"))
  expect_identical(sn$per_part$level[sn$per_part$term == "splines::ns(zbmi, 2)"],
                   rep(c("1", "2"), each = 4))
  expect_identical(pub_ready(sn)$per_part[["_data"]]$row,
                   c("wave", "T1", "T2", "T3", "splines::ns(zbmi, 2)", "1", "2"))
})
