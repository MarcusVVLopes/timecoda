# Module 4: the plots of predict_composition() and predict_contrast() results.
#
# `plot.dv_composition()` draws the predicted composition (every part on a log
# axis beside the composition as a whole); `plot.dv_contrast()` draws the
# differences from the reference, one facet per part. A factor is drawn from
# the result's own table; a numeric covariate is drawn as curves over a grid of
# values computed here through tc_dv_scale(), the route of the tables.

#' Plot predicted compositions
#'
#' Draws the result of [predict_composition()]: every part with its confidence
#' interval on a log axis, beside the composition as a whole, stacked to the
#' total.
#'
#' @details For a factor, the parts are points with interval bars and the
#'   composition as a whole is a stacked bar per level. Without a covariate,
#'   the one predicted composition is drawn in the same way, at a single
#'   position. For a numeric covariate, each part is drawn as a line with its
#'   confidence band and the composition as a whole as one stacked area. The
#'   curves run over 41 evenly spaced values from the smallest to the largest
#'   value in the result, together with the result's own values. They are
#'   computed in the same way as the table, with the same `at`, `by` and
#'   confidence level, so they pass through the table's numbers. A numeric
#'   covariate predicted at a single value is drawn as a factor level is. With
#'   `by`, the figure has one row per group.
#'
#'   The figure carries no caption. Its look is changed on the returned object
#'   with \pkg{ggplot2} and \pkg{patchwork} (see the examples).
#'
#' @param x A `dv_composition` object from [predict_composition()].
#' @param ... Not used; an argument given here is an error.
#'
#' @return Invisibly, a [patchwork][patchwork::wrap_plots] of the two panels
#'   (two per group with `by`), drawn as a side effect.
#'
#' @examples
#' cd <- declare_composition(timeuse, c("MVPA", "LPA", "SB", "SPT"),
#'                           closure = 1440)
#' fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))
#' fig <- plot(predict_composition(fit, "region"))
#'
#' # A numeric covariate is drawn as curves with bands
#' plot(predict_composition(fit, "zbmi", at = list(zbmi = c(-2, 2))))
#'
#' # The returned figure takes further ggplot2 layers
#' fig & ggplot2::labs(x = "Region")
#'
#' @seealso [predict_composition()] for the table this draws.
#' @family composition as outcome
#' @export
plot.dv_composition <- function(x, ...) {
  tc_check_plot_dots("plot", ...)
  s <- attr(x, "settings")
  fit <- x$fit
  cov <- s$covariate
  by <- s$by
  parts <- fit$parts
  labs <- tc_part_labels(parts, fit$comp$labels)
  units <- fit$comp$units
  y_pred <- if (is.null(units)) "Predicted value" else glue::glue("Predicted value ({units})")
  pal <- rlang::set_names(scales::viridis_pal()(length(parts)), labs)
  curves <- s$kind == "numeric" && length(s$values) > 1

  if (curves) {
    # The grid: 41 values over the result's range, plus the result's own values.
    vals <- s$values
    grid <- sort(c(seq(min(vals), max(vals), length.out = 41), vals))
    grid <- grid[!duplicated(round(grid, 12))]
    at_grid <- s$at
    at_grid[[cov]] <- grid
    groups <- if (is.null(by)) list(NULL) else as.list(unique(x$predictions[[by]]))
    # lapply(), not purrr::map(), so an abort inside keeps its own message.
    pred <- purrr::list_rbind(lapply(groups, function(lev) {
      at_run <- if (is.null(lev)) at_grid else c(at_grid, rlang::set_names(list(lev), by))
      p <- tc_dv_scale(fit, cov, grid, at_run, NULL, s$conf_level)$predictions
      p$x <- grid[p$.key]
      if (!is.null(lev)) p[[by]] <- lev
      p
    }))
  } else {
    pred <- x$predictions
    pred$x <- if (is.null(cov)) {
      factor(rep("", nrow(pred)))
    } else if (s$kind == "numeric") {
      factor(format(signif(pred[[cov]], 4)))
    } else {
      factor(pred[[cov]], levels = unique(pred[[cov]]))
    }
  }
  pred$part <- factor(tc_part_labels(pred$part, fit$comp$labels), levels = labs)
  if (!is.null(by)) {
    pred[[by]] <- factor(pred[[by]], levels = unique(x$predictions[[by]]))
  }

  # One row of two panels, or one row per group.
  panel_pair <- function(d, title) {
    parts_panel <- ggplot2::ggplot(
      d, ggplot2::aes(x = .data$x, y = .data$estimate, colour = .data$part)
    )
    whole <- ggplot2::ggplot(
      d, ggplot2::aes(x = .data$x, y = .data$estimate, fill = .data$part)
    )
    if (curves) {
      parts_panel <- parts_panel +
        ggplot2::geom_ribbon(
          ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high,
                       fill = .data$part),
          colour = NA, alpha = 0.2
        ) +
        ggplot2::geom_line()
      whole <- whole +
        ggplot2::geom_area(position = ggplot2::position_stack(reverse = TRUE)) +
        ggplot2::scale_x_continuous(expand = c(0, 0))
    } else {
      parts_panel <- parts_panel +
        ggplot2::geom_pointrange(
          ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high),
          position = ggplot2::position_dodge(width = 0.5)
        )
      whole <- whole +
        ggplot2::geom_col(width = 0.6,
                          position = ggplot2::position_stack(reverse = TRUE))
    }
    x_lab <- if (is.null(cov)) NULL else cov
    parts_panel <- parts_panel +
      ggplot2::scale_y_log10(breaks = scales::breaks_log(n = 6)) +
      ggplot2::scale_colour_manual(values = pal, guide = "none") +
      ggplot2::scale_fill_manual(values = pal, guide = "none") +
      ggplot2::labs(x = x_lab, y = y_pred, title = title) +
      ggplot2::theme_minimal()
    whole <- whole +
      ggplot2::scale_fill_manual(values = pal, name = NULL,
                                 guide = ggplot2::guide_legend(reverse = TRUE)) +
      ggplot2::labs(x = x_lab, y = y_pred) +
      ggplot2::theme_minimal()
    list(parts_panel, whole)
  }
  rows <- if (is.null(by)) {
    panel_pair(pred, NULL)
  } else {
    unlist(lapply(levels(pred[[by]]), function(lev) {
      panel_pair(pred[pred[[by]] == lev, ], glue::glue("{by}: {lev}"))
    }), recursive = FALSE)
  }
  figure <- patchwork::wrap_plots(rows, ncol = 2) +
    patchwork::plot_layout(guides = "collect")
  tc_draw_plots(figure)
}

#' Plot differences between predicted compositions
#'
#' Draws the result of [predict_contrast()]: each part's difference from the
#' reference, in the units of the composition, one facet per part with its own
#' y scale.
#'
#' @details For a factor, the figure draws the comparisons the table holds
#'   (every pair, with `pairwise = TRUE`) as points with interval bars. For a
#'   numeric covariate, each part's difference is drawn as a line with its
#'   confidence band. The curves run over 41 evenly spaced values from the
#'   smallest to the largest value in the result, together with the result's
#'   own values. They are computed in the same way as the table, with the same
#'   reference, `at`, `by` and confidence level, so they pass through the
#'   table's numbers. Only the differences against the reference are drawn as
#'   curves, and pairwise differences stay in the table. With `by`, the figure
#'   is a grid with the parts in rows and the groups in columns. The percent
#'   differences are not drawn; they are in the table.
#'
#'   The figure carries no caption. Its look is changed on the returned object
#'   with \pkg{ggplot2} (see the examples).
#'
#' @param x A `dv_contrast` object from [predict_contrast()].
#' @param ... Not used; an argument given here is an error.
#'
#' @return Invisibly, the `ggplot` of the differences, drawn as a side effect.
#'
#' @examples
#' cd <- declare_composition(timeuse, c("MVPA", "LPA", "SB", "SPT"),
#'                           closure = 1440)
#' fit <- comp_dv(cd, covariates = c("sex", "region", "zbmi"))
#' fig <- plot(predict_contrast(fit, "region"))
#'
#' # A numeric covariate is drawn as curves with bands
#' plot(predict_contrast(fit, "zbmi", ref = 0, at = list(zbmi = c(-2, 2))))
#'
#' # The returned figure takes further ggplot2 layers
#' fig + ggplot2::labs(x = "Region", y = "Difference (min/day)")
#'
#' @seealso [predict_contrast()] for the table this draws.
#' @family composition as outcome
#' @export
plot.dv_contrast <- function(x, ...) {
  tc_check_plot_dots("plot", ...)
  s <- attr(x, "settings")
  fit <- x$fit
  cov <- s$covariate
  by <- s$by
  parts <- fit$parts
  labs <- tc_part_labels(parts, fit$comp$labels)
  units <- fit$comp$units
  y_diff <- if (is.null(units)) "Difference" else glue::glue("Difference ({units})")
  pal <- rlang::set_names(scales::viridis_pal()(length(parts)), labs)
  numeric <- s$kind == "numeric"

  if (numeric) {
    # The grid: 41 values over the result's range, plus the result's own
    # values (the reference among them), each compared with the reference.
    vals <- c(s$ref, s$compared)
    grid <- sort(c(seq(min(vals), max(vals), length.out = 41), vals))
    grid <- grid[!duplicated(round(grid, 12))]
    ref_i <- match(round(s$ref, 12), round(grid, 12))
    method <- purrr::map(setdiff(seq_along(grid), ref_i), function(i) {
      v <- numeric(length(grid))
      v[c(i, ref_i)] <- c(1, -1)
      v
    })
    names(method) <- paste0("g", setdiff(seq_along(grid), ref_i))
    at_grid <- s$at
    at_grid[[cov]] <- grid
    groups <- if (is.null(by)) list(NULL) else as.list(unique(x$contrasts[[by]]))
    # lapply(), not purrr::map(), so an abort inside keeps its own message.
    cont <- purrr::list_rbind(lapply(groups, function(lev) {
      at_run <- if (is.null(lev)) at_grid else c(at_grid, rlang::set_names(list(lev), by))
      cont <- tc_dv_scale(fit, cov, grid, at_run, method, s$conf_level)$contrasts
      cont$x <- grid[as.integer(sub("^g", "", cont$contrast))]
      # The reference itself: a difference of zero, with no width.
      at_ref <- tibble::tibble(part = parts, x = s$ref, estimate = 0,
                               conf.low = 0, conf.high = 0)
      cont <- dplyr::bind_rows(cont[names(at_ref)], at_ref)
      if (!is.null(lev)) cont[[by]] <- lev
      cont
    }))
    cont <- cont[order(cont$x), ]
    x_diff <- glue::glue("{cov} (compared with {cov} = {format(signif(s$ref, 4))})")
  } else {
    cont <- x$contrasts
    cont$x <- factor(cont$contrast, levels = unique(cont$contrast))
    x_diff <- cov
  }
  cont$part <- factor(tc_part_labels(cont$part, fit$comp$labels), levels = labs)
  if (!is.null(by)) {
    cont[[by]] <- factor(cont[[by]], levels = unique(x$contrasts[[by]]))
  }

  # One facet per part (parts by groups with `by`).
  figure <- ggplot2::ggplot(
    cont, ggplot2::aes(x = .data$x, y = .data$estimate, colour = .data$part)
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed")
  figure <- if (numeric) {
    figure +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high,
                     fill = .data$part),
        colour = NA, alpha = 0.2
      ) +
      ggplot2::geom_line()
  } else {
    figure +
      ggplot2::geom_pointrange(
        ggplot2::aes(ymin = .data$conf.low, ymax = .data$conf.high)
      )
  }
  figure <- figure +
    if (is.null(by)) {
      ggplot2::facet_wrap(ggplot2::vars(.data$part), scales = "free_y")
    } else {
      ggplot2::facet_grid(
        rows = ggplot2::vars(.data$part), cols = ggplot2::vars(!!rlang::sym(by)),
        scales = "free_y", labeller = ggplot2::labeller(.cols = ggplot2::label_both)
      )
    }
  figure <- figure +
    ggplot2::scale_colour_manual(values = pal, guide = "none") +
    ggplot2::scale_fill_manual(values = pal, guide = "none") +
    ggplot2::labs(x = x_diff, y = y_diff) +
    ggplot2::theme_minimal()

  tc_draw_plots(figure)
}
