# plot() of a predict_composition() result (parts on a log axis beside the
# stacked composition) and of a predict_contrast() result (the differences,
# one facet per part). Drawing goes to the null device opened by setup.R.

parts <- c("MVPA", "LPA", "SB", "SPT")
cd <- declare_composition(timeuse, parts, closure = 1440, units = "min/day")
fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))
p_reg <- predict_composition(fit, "region")
r_reg <- predict_contrast(fit, "region")
fig_p <- plot(p_reg)
fig_c <- plot(r_reg)

layer_geoms <- function(p) {
  unname(purrr::map_chr(p$layers, function(l) class(l$geom)[1]))
}

# plot.dv_composition() ------------------------------------------------------------

test_that("plot() of a predicted composition returns its patchwork invisibly", {
  expect_false(withVisible(plot(p_reg))$visible)
  expect_s3_class(fig_p, "patchwork")
  expect_error(plot(p_reg, colour = "red"), "colour")
})

test_that("a factor has a log y axis for the parts and bars that stack to the total", {
  parts_panel <- fig_p[[1]]
  whole <- fig_p[[2]]
  y_scale <- parts_panel$scales$get_scales("y")
  expect_identical(y_scale$get_transformation()$name, "log-10")
  expect_identical(layer_geoms(parts_panel), "GeomPointrange")
  expect_identical(layer_geoms(whole), "GeomCol")
  bars <- ggplot2::ggplot_build(whole)$data[[1]]
  tops <- as.vector(tapply(bars$ymax, bars$x, max))
  expect_equal(tops, rep(1440, 3), tolerance = 1e-10)
})

test_that("without a covariate, one position holds the parts and one stacked bar", {
  f <- plot(predict_composition(fit))
  expect_identical(layer_geoms(f[[1]]), "GeomPointrange")
  expect_identical(nlevels(f[[1]]$data$x), 1L)
  bars <- ggplot2::ggplot_build(f[[2]])$data[[1]]
  expect_equal(max(bars$ymax), 1440, tolerance = 1e-10)
  expect_identical(nrow(bars), 4L)
})

test_that("a numeric covariate is drawn over 41 values as lines with bands and one area", {
  p <- predict_composition(fit, "zbmi", at = list(zbmi = c(-2, 2)))
  f <- plot(p)
  parts_panel <- f[[1]]
  xs <- sort(unique(parts_panel$data$x))
  expect_length(xs, 41L)
  expect_equal(range(xs), c(-2, 2))
  expect_identical(layer_geoms(parts_panel), c("GeomRibbon", "GeomLine"))
  expect_identical(layer_geoms(f[[2]]), "GeomArea")
  # One value of a numeric covariate is drawn as a point.
  f1 <- plot(predict_composition(fit, "zbmi", at = list(zbmi = 1)))
  expect_identical(layer_geoms(f1[[1]]), "GeomPointrange")
})

test_that("the curves at the table's values equal the table's predictions", {
  p <- predict_composition(fit, "zbmi", at = list(zbmi = c(-1.234, 2)))
  d <- plot(p)[[1]]$data
  for (v in c(-1.234, 2)) {
    rows <- d[abs(d$x - v) < 1e-12, ]
    rows <- rows[match(parts, as.character(rows$part)), ]
    tab <- p$predictions[p$predictions$zbmi == v, ]
    expect_equal(rows$estimate, tab$estimate, tolerance = 1e-10)
    expect_equal(rows$conf.low, tab$conf.low, tolerance = 1e-10)
  }
})

test_that("by gives one row of two panels per group", {
  d <- sim_parts(3)
  d$g <- factor(rep(c("a", "b"), 40))
  d$x <- stats::rnorm(80)
  f3 <- comp_dv(declare_composition(d, paste0("p", 1:3)), covariates = "g * x")
  pb <- suppressMessages(plot(predict_composition(f3, "x", by = "g")))
  expect_length(pb, 4L)
  expect_length(plot(predict_composition(f3, by = "g")), 4L)
})

# plot.dv_contrast() --------------------------------------------------------------

test_that("plot() of the differences returns its ggplot invisibly", {
  expect_false(withVisible(plot(r_reg))$visible)
  expect_s3_class(fig_c, "ggplot")
  expect_error(plot(r_reg, colour = "red"), "colour")
})

test_that("the differences have one free-y facet per part holding the minute differences", {
  expect_true(fig_c$facet$params$free$y)
  built <- ggplot2::ggplot_build(fig_c)
  expect_identical(nrow(built$layout$layout), 4L)
  expect_identical(layer_geoms(fig_c), c("GeomHline", "GeomPointrange"))
  expect_equal(sort(built$data[[2]]$y), sort(r_reg$contrasts$estimate))
})

test_that("a numeric covariate's differences are drawn as lines with bands", {
  r <- predict_contrast(fit, "zbmi", ref = 0, at = list(zbmi = c(-2, 2)))
  f <- plot(r)
  xs <- sort(unique(f$data$x))
  expect_length(xs, 41L)
  expect_equal(range(xs), c(-2, 2))
  expect_identical(layer_geoms(f), c("GeomHline", "GeomRibbon", "GeomLine"))
})

test_that("the grid's differences at the table's values equal the table's", {
  r <- predict_contrast(fit, "zbmi", ref = 0, at = list(zbmi = c(-1.234, 2)))
  d <- plot(r)$data
  for (v in c(-1.234, 2)) {
    rows <- d[abs(d$x - v) < 1e-12, ]
    rows <- rows[match(parts, as.character(rows$part)), ]
    tab <- r$contrasts[r$contrasts$contrast == paste(v, "- 0"), ]
    expect_equal(rows$estimate, tab$estimate, tolerance = 1e-10)
    expect_equal(rows$conf.low, tab$conf.low, tolerance = 1e-10)
  }
  expect_true(any(abs(d$x - 0) < 1e-12 & d$estimate == 0))
})

test_that("a 3-part composition gives three facets, and by gives a parts-by-groups grid", {
  d <- sim_parts(3)
  d$g <- factor(rep(c("a", "b"), 40))
  d$x <- stats::rnorm(80)
  f3 <- comp_dv(declare_composition(d, paste0("p", 1:3)), covariates = "g * x")
  p3 <- suppressMessages(plot(predict_contrast(f3, "g")))
  expect_identical(nrow(ggplot2::ggplot_build(p3)$layout$layout), 3L)
  pb <- suppressMessages(plot(predict_contrast(f3, "x", by = "g")))
  layout <- ggplot2::ggplot_build(pb)$layout$layout
  expect_identical(nrow(layout), 6L)
  expect_identical(max(layout$ROW), 3L)
  expect_identical(max(layout$COL), 2L)
})

test_that("with pairwise = TRUE the figure shows every pair of the table", {
  rp <- predict_contrast(fit, "region", pairwise = TRUE)
  p <- plot(rp)
  expect_identical(levels(p$data$x), c("B - A", "C - A", "C - B"))
  expect_identical(nrow(p$data), nrow(rp$contrasts))
})
