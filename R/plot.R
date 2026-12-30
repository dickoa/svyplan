#' Plot svyplan objects
#'
#' Draws the sampling fractions by stratum, a power curve or a budget
#' frontier from a svyplan result.
#'
#' @param x A svyplan object.
#' @param npoints Number of points in the grid: the power curve (default
#'   101) or the budget frontier (default 25, since each point is a solve).
#' @param newdata Optional one-column data frame of `budget` values for
#'   `plot.svyplan_alloc_joint()`. The default sweeps from the cheapest design
#'   that meets the hard targets up to twice the fitted budget.
#' @param solution For `plot.svyplan_alloc_joint()`, the solution drawn,
#'   `"integer"` (default) or `"continuous"`, for the frontier and for the
#'   fitted point.
#' @param ... Additional graphical parameters passed to [barplot()]
#'   (for strata) or [plot()] (for power and the budget frontier). They
#'   replace the defaults, for example `main`, `col`, `ylab`, `xlab` and
#'   `ylim`.
#'
#' @return `x`, invisibly.
#'
#' @details
#' `plot.svyplan_strata()` draws a bar chart of per-stratum sampling
#' fractions (`f = n / N`) with [barplot()]. Under Neyman allocation,
#' strata with a higher variance have higher fractions. A dashed horizontal line
#' marks the overall sampling fraction (`n / N`). Defaults:
#' `col = "grey40"`, `ylab = "Sampling fraction (f)"`, `las = 2`.
#'
#' `plot.svyplan_power()` draws the power-vs-sample-size curve using
#' [plot()]. The solved point is shown as a filled dot, with dashed
#' reference lines at the computed power and sample size, and a dotted
#' line at the significance level. Defaults: `ylim = c(0, 1)`,
#' `type = "l"`, `xlab = "Sample size (per group)"`, `ylab = "Power"`.
#'
#' `plot.svyplan_alloc_joint()` draws the budget frontier for a fixed-budget
#' joint allocation ([n_alloc_joint()] with `objective` and `budget`). It
#' shows the precision of the objective indicator at each budget, over the
#' budgets that meet the hard targets. The fitted design is a filled dot.
#' [predict()] returns the same curve as a table, with the exact values.
#' Without a finite population correction, the objective falls as
#' `1 / cost`, so each further unit of budget improves it less. The frontier
#' and the fitted point are those of `solution`. For other results, `plot()`
#' is an error that names the plottable classes.
#'
#' @examples
#' # Sampling fraction per stratum
#' set.seed(1907)
#' sb <- strata_bound(rlnorm(2000, 6, 1), n_strata = 4, n = 200,
#'                     method = "cumrootf")
#' plot(sb)
#'
#' # Custom color
#' plot(sb, col = "steelblue")
#'
#' # Power curve with defaults
#' pw <- power_prop(p1 = 0.30, p2 = 0.40, power = 0.80)
#' plot(pw)
#'
#' # Custom line width and color
#' plot(pw, lwd = 2, col = "darkred")
#'
#' # Budget frontier: the objective indicator at each budget
#' frame <- data.frame(
#'   stratum = c("A", "B", "C"),
#'   N = c(4000, 3000, 3000),
#'   unit_cost = c(1, 1.2, 1.5)
#' )
#' measures <- data.frame(
#'   stratum = rep(frame$stratum, 2),
#'   name = rep(c("vaccination", "income"), each = 3),
#'   p = c(0.5, 0.4, 0.6, rep(NA, 3)),
#'   mean = c(rep(NA, 3), 50, 55, 60),
#'   sd = c(rep(NA, 3), 10, 12, 15)
#' )
#' targets <- data.frame(name = "vaccination", cv = 0.05)
#' fit <- n_alloc_joint(frame, measures = measures, targets = targets,
#'                      objective = "income", budget = 4000)
#' plot(fit)
#'
#' @seealso [predict.svyplan] for the sensitivity grids these curves are
#'   drawn from, and [strata_bound()], [power_prop()], [n_alloc_joint()] for
#'   the results that are plottable.
#'
#' @name plot.svyplan
NULL

#' @rdname plot.svyplan
#' @export
plot.svyplan_strata <- function(x, ...) {
  strata <- x$strata
  if (!is.null(strata$lower) && !is.null(strata$upper)) {
    labels <- .strata_interval_labels(
      c(strata$lower[1L], strata$upper),
      !is.null(x$params$take_all_above)
    )
  } else {
    labels <- paste0("H", strata$stratum)
  }

  f_h <- strata$n / strata$N
  names(f_h) <- labels

  method_label <- switch(
    x$method,
    cumrootf = "Dalenius-Hodges",
    geo = "Geometric",
    lh = "LH-inspired coordinate search",
    kozak = "Kozak random search",
    given = "Given boundaries",
    x$method
  )

  defaults <- list(
    col = "grey40",
    main = sprintf("%s (%d strata, cv = %.4f)", method_label, x$n_strata, x$cv),
    ylab = "Sampling fraction (f)",
    las = 2
  )
  args <- modifyList(defaults, list(...))
  do.call(barplot, c(list(height = f_h), args))

  f_overall <- sum(strata$n) / sum(strata$N)
  abline(h = f_overall, lty = 2, col = "grey50")

  invisible(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_power <- function(x, npoints = 101L, ...) {
  .check_npoints(npoints)
  if (length(x$n) == 2L) {
    stop(
      "plot() does not support power objects with unequal-group n",
      call. = FALSE
    )
  }
  n <- .continuous(x)$n
  n_lo <- min(n, max(10, n * 0.1))
  n_hi <- .power_curve_reach(x, max(n, n_lo), n * 3)
  n_seq <- seq(n_lo, n_hi, length.out = npoints)

  pw_seq <- .power_curve_quiet(x, n_seq)

  type_label <- switch(
    x$type,
    proportion = "proportions",
    mean = "means",
    did_prop = "DiD proportions",
    did_mean = "DiD means",
    x$type
  )

  defaults <- list(
    type = "l",
    ylim = c(0, 1),
    xlab = "Sample size (per group)",
    ylab = "Power",
    main = sprintf("Power curve for %s", type_label)
  )
  args <- modifyList(defaults, list(...))
  do.call(plot, c(list(x = n_seq, y = pw_seq), args))

  abline(h = x$power, lty = 2, col = "grey50")
  abline(v = x$n, lty = 2, col = "grey50")
  abline(h = x$params$alpha, lty = 3, col = "grey70")
  points(x$n, x$power, pch = 19)

  invisible(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_n <- function(x, ...) {
  .refuse_plot(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_alloc <- function(x, ...) {
  .refuse_plot(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_cluster <- function(x, ...) {
  .refuse_plot(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_prec <- function(x, ...) {
  .refuse_plot(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_twophase <- function(x, ...) {
  .refuse_plot(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_varcomp <- function(x, ...) {
  .refuse_plot(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_deff <- function(x, ...) {
  .refuse_plot(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_df <- function(x, ...) {
  .refuse_plot(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_panel <- function(x, ...) {
  .refuse_plot(x)
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_schedule <- function(x, ...) {
  .refuse_plot(x)
}

#' The refusal of plot() on a result with nothing to draw
#' @keywords internal
#' @noRd
.refuse_plot <- function(x) {
  what <- sub("^svyplan_", "", class(x)[1L])
  predictable <- inherits(
    x,
    c(
      "svyplan_n",
      "svyplan_alloc",
      "svyplan_alloc_joint",
      "svyplan_cluster",
      "svyplan_prec",
      "svyplan_twophase"
    )
  )
  stop(
    sprintf(
      "there is no plot for a '%s' result. plot() draws strata_bound(), power_*(), design_overlap() and design_rotation() results, and the budget frontier of n_alloc_joint() with 'objective' and 'budget'%s",
      what,
      if (predictable) {
        ". predict() gives a sensitivity table for this one"
      } else {
        ""
      }
    ),
    call. = FALSE
  )
}

#' @rdname plot.svyplan
#' @export
plot.svyplan_alloc_joint <- function(
  x,
  npoints = 25L,
  newdata = NULL,
  ...,
  solution = "integer"
) {
  if (!identical(x$params$mode, "budget_objective")) {
    .refuse_plot(x)
  }
  .check_npoints(npoints)
  solution <- .match_solution(solution, several = FALSE)

  # One lonely-PSU warning per drawn budget is noise; predict() keeps them.
  fr <- withCallingHandlers(
    {
      if (is.null(newdata)) {
        newdata <- data.frame(budget = .budget_grid(x, npoints))
      }
      predict(x, newdata, solution = solution)
    },
    svyplan_warning_lonely_psu = function(w) invokeRestart("muffleWarning")
  )
  fr <- fr[!is.na(fr$.feasible) & fr$.feasible, , drop = FALSE]
  if (nrow(fr) < 2L) {
    stop(
      "too few feasible budgets to draw a frontier; supply 'newdata'",
      call. = FALSE
    )
  }

  defaults <- list(
    type = "l",
    xlab = "Cost",
    ylab = if (identical(x$params$objective_rule, "worst")) {
      if (all(x$objective$priority == 1)) {
        "Largest cv"
      } else {
        "Worst weighted cv"
      }
    } else {
      "Objective cv"
    },
    main = .frontier_title(x$params$objective)
  )
  args <- modifyList(defaults, list(...))
  xy <- .frontier_xy(x, fr, solution)
  do.call(plot, c(list(x = xy$cost, y = xy$cv), args))

  abline(h = xy$fitted[2], lty = 2, col = "grey50")
  abline(v = xy$fitted[1], lty = 2, col = "grey50")
  points(xy$fitted[1], xy$fitted[2], pch = 19)

  invisible(x)
}

#' Rotation chart of a rotation pattern
#'
#' Draws the rotation chart of a [design_rotation()] pattern, one row per
#' panel and one column per period, with a labeled cell wherever the panel
#' is interviewed. This is the figure of a rotation design in the
#' methodology report of a survey, and a check that a pattern is the
#' intended one. The chart is drawn from `as.data.frame(x)`, the table of
#' cells described on [print.svyplan_rotation()], which other tools, such
#' as ggplot2, can also draw.
#'
#' @param x A `svyplan_rotation` object from [design_rotation()].
#' @param start How the first panels enter. `"gradual"` selects one panel
#'   per period, so the sample builds up over a life. `"immediate"` selects,
#'   in the first period, one panel for each possible remaining life, so the
#'   full sample is in the field from period 1. Defaults to the start
#'   `panel_plan` was planned with, or to `"gradual"` when there is none.
#' @param horizon Periods to draw, a new panel entering at each one.
#'   Defaults to the life plus four.
#' @param panel_plan Optional [n_panel()] or [prec_panel()] result with
#'   `design = "rotating"`. Its `n_entrants` labels the rows and the total
#'   in units rather than in panel shares, and the cell table gains a column
#'   `n`. It must have been planned on the rotation drawn.
#' @param label What each cell shows. `"wave"` (default) writes `W1`, `W2`,
#'   and so on, `"none"` draws the cells without a label, any other column of the
#'   cell table writes its values, and a function of the cell table returns
#'   one label per row.
#' @param fill What the cell color shows. `"none"` (default) draws every
#'   cell in one color. A column of the cell table, such as
#'   `"rotation_group"` or `"wave"`, or a function of the cell table
#'   returning one value per row, gives each distinct value a different
#'   color. A legend for the colors is drawn below the chart unless `label`
#'   names the same column, in which case each cell shows its value.
#' @param col Cell colors. One color when `fill = "none"`, otherwise at
#'   least one color per distinct fill value, taken in sorted order of the
#'   values. Defaults to gray, and to a qualitative palette when `fill` is
#'   set.
#' @param rows `"panel"` (default) draws one row per panel.
#'   `"rotation_group"` draws one row per rotation group, with the panels
#'   that occupy the group one after another along the row.
#' @param period_labels Optional labels for the periods, one per period
#'   drawn, such as `toupper(month.abb)`.
#' @param marker `TRUE` (default) marks the first period with the full
#'   sample in the field.
#' @param main Chart title.
#' @param ... Not used. Any other argument is an error.
#'
#' @return `x`, invisibly.
#'
#' @details
#' Each row is a panel, the set of units that enter and leave the sample
#' together (Steel and McLaren, 2008). A cell is drawn in each period the
#' panel is interviewed, and by default its label is the wave, the place of
#' that interview in the rotation pattern. That is the meaning of wave in
#' Regulation (EU) 2019/2240, "the sub-sample of observation units due to
#' be interviewed for the same nth time according to the sample rotation
#' scheme", and the convention of the CPS month in sample and of the
#' Statistics Canada rotation chart (Statistics Canada, 2017, Figure 2.1).
#'
#' The wave and the interview number differ only for the panels of an
#' immediate start. Under `"6"`, the panel selected in period 1 with two
#' periods of its life left is first interviewed then, at wave 5.
#' `label = "visit"` shows the interview number instead, as Lynn (2012)
#' labels the samples of an immediate start in Figure 5. Attrition depends
#' on the interview number, in the charts and in [n_panel()].
#'
#' A rotation group is the slot a new panel occupies when the panel
#' before it rotates out (Steel and McLaren, 2008, and Statistics Canada,
#' 2017). Kalton (2009) and Hussmanns, Mehran and Verma (1990) also use the
#' term for a panel itself. Each new panel joins the lowest-numbered group
#' that is free at every one of its interviews. Under patterns such as
#' `"6"`, `"2-2-2"` and `"4-8-4"`, every group then has a panel in sample
#' at every period of a full sample. Under `"3-1-2"` and `"3-2-2"`, no
#' assignment achieves this, because no other panel can fill the period a
#' panel spends out of sample without overlapping it, so there are more
#' groups than panels in sample and each group has periods with none.
#'
#' The dotted line marks the first period with the full sample in the
#' field, with one panel at every stage of the life. A gradual start
#' reaches it once a whole life has passed, and an immediate start has it
#' from period 1. From that period on, the overlaps of [design_overlap()]
#' are those of the chart. Under an immediate start, the interview mix
#' still changes after that, because every start-up panel begins at its
#' first interview. [n_panel()] reports the period of equilibrium (Lynn,
#' 2012). Before it, in the start-up period (Kalton, 2009), response and
#' precision still change.
#'
#' A start-up panel whose remaining life starts out of sample is selected in
#' period 1 and first interviewed when its life returns to sample, as
#' [n_panel()] plans it.
#'
#' Figure 5 of Lynn labels Samples 1 to 10 only. Its total row of 1,800
#' through period 10 assumes that a new sample of 300 units enters in each
#' of periods 6 to 10. This chart also draws those panels, 11 to 15, so
#' every displayed total is the sum of the rows above it.
#'
#' A size that varies over the life shades its cell in proportion, so a
#' pattern that subsamples later waves shows in the chart.
#'
#' @references
#' Commission Implementing Regulation (EU) 2019/2240 of 16 December 2019
#' specifying the technical items of the data set, establishing the
#' technical formats for transmission of information and specifying the
#' detailed arrangements and content of the quality reports on the
#' organisation of a sample survey in the labour force domain in accordance
#' with Regulation (EU) 2019/1700 of the European Parliament and of the
#' Council. Article 2.
#'
#' Hussmanns, R., Mehran, F., and Verma, V. (1990). *Surveys of Economically
#' Active Population, Employment, Unemployment and Underemployment: An ILO
#' Manual on Concepts and Methods*. International Labour Office, Geneva.
#' Chapter 11.
#'
#' Kalton, G. (2009). Designs for surveys over time. In D. Pfeffermann and
#' C. R. Rao (eds.), *Handbook of Statistics 29A, Sample Surveys: Design,
#' Methods and Applications*, 89--108. Elsevier.
#'
#' Lynn, P. (2012). *Longitudinal Survey Methods for the Household Finances
#' and Consumption Survey*. Report prepared for the European Central Bank.
#' Figures 2 to 5 are charts of this kind.
#'
#' Statistics Canada (2017). *Methodology of the Canadian Labour Force
#' Survey*. Catalogue no. 71-526-X.
#'
#' Steel, D. and McLaren, C. (2008). *Design and Analysis of Repeated
#' Surveys*. Working Paper 11-08, Centre for Statistical and Survey
#' Methodology, University of Wollongong.
#'
#' @seealso [print.svyplan_rotation()] for the cell table,
#'   [design_overlap()] for the overlaps of the chart, and [n_panel()] for
#'   the recruitment.
#'
#' @examples
#' # Two waves in, two out, two in, gradual start
#' plot(design_rotation("1-1-0-0-1-1"))
#'
#' # Statistics Canada, Figure 2.1: six months in sample from January,
#' # colored by rotation group
#' plot(design_rotation("6"), start = "immediate", horizon = 12,
#'      fill = "rotation_group", period_labels = toupper(month.abb))
#'
#' # Rwanda LFS 2024, Annex 1: panel number and appearance letter
#' plot(design_rotation("2-2-2"), start = "immediate", horizon = 12,
#'      label = function(d) paste0(d$panel, LETTERS[d$wave]),
#'      fill = "wave")
#'
#' # The same design, one row per rotation group
#' plot(design_rotation("2-2-2"), start = "immediate", horizon = 12,
#'      rows = "rotation_group", label = "panel")
#'
#' # CPS 4-8-4, one row per monthly panel
#' plot(design_rotation("4-8-4"))
#'
#' # Lynn Figure 5: six 300-unit start-up samples, then 300 new units per
#' # period, labeled by interview number as Lynn labels them
#' lynn_target <- prec_prop(n = 1800, p = 0.5)
#' lynn_panel <- prec_panel(
#'   300, target = lynn_target, retention = rep(1, 5),
#'   design = "rotating", start = "immediate"
#' )
#' plot(design_rotation("6"), panel_plan = lynn_panel, horizon = 10,
#'      label = "visit", main = "1-1-1-1-1-1 rotating panel: immediate start")
#'
#' @export
plot.svyplan_rotation <- function(
  x,
  start = c("gradual", "immediate"),
  horizon = NULL,
  panel_plan = NULL,
  label = "wave",
  fill = "none",
  col = NULL,
  rows = c("panel", "rotation_group"),
  period_labels = NULL,
  marker = TRUE,
  main = NULL,
  ...
) {
  .check_unused_dots(...)
  rows <- match.arg(rows)
  cells <- as.data.frame(
    x,
    start = if (missing(start)) NULL else start,
    horizon = horizon,
    panel_plan = panel_plan
  )
  w <- as.double(x)
  horizon <- attr(cells, "horizon", exact = TRUE)
  entrants <- .chart_entrants(panel_plan, w)
  lab <- .chart_labels(cells, label)
  fill_col <- .chart_fill(cells, fill, col)
  axis_labels <- .chart_period_labels(period_labels, horizon)
  if (!is.logical(marker) || length(marker) != 1L || is.na(marker)) {
    stop("'marker' must be TRUE or FALSE", call. = FALSE)
  }
  if (is.null(main)) {
    main <- sprintf("Rotation chart (%s)", .fmt_rotation(w))
  }

  row_id <- cells[[rows]]
  n_row <- max(row_id)
  row_labels <- if (identical(rows, "panel")) {
    out <- paste0("Panel ", seq_len(n_row))
    if (!is.null(entrants)) {
      out <- paste0(out, "  (", format(entrants, trim = TRUE), ")")
    }
    out
  } else {
    paste0("Rotation group ", seq_len(n_row))
  }

  key <- .chart_needs_legend(fill_col, fill, label)
  op <- par(
    mar = c(2.6, max(6.5, 0.55 * max(nchar(row_labels)) + 1.5), 4.2, 1.2)
  )
  on.exit(par(op), add = TRUE)
  plot.new()
  plot.window(
    xlim = c(0.5, horizon + 0.5),
    ylim = c(if (key) -2.1 else -1.2, n_row + 0.5)
  )

  y <- n_row - row_id + 1
  share <- cells$size / max(w)
  rect(
    cells$period - 0.42,
    y - 0.32,
    cells$period + 0.42,
    y + 0.32,
    col = mapply(
      adjustcolor,
      as.vector(fill_col),
      alpha.f = 0.35 + 0.65 * share,
      USE.NAMES = FALSE
    ),
    border = "grey35"
  )
  if (key) {
    leg <- attr(fill_col, "legend", exact = TRUE)
    legend(
      x = (horizon + 1) / 2,
      y = -1.55,
      xjust = 0.5,
      yjust = 0.5,
      legend = format(leg$values, trim = TRUE),
      fill = leg$col,
      horiz = TRUE,
      bty = "n",
      cex = 0.75,
      border = "grey35",
      title = if (is.character(fill)) fill else NULL
    )
  }
  if (!is.null(lab)) {
    cell_cex <- min(1, 0.82 / max(strwidth(lab), 1e-8))
    if (cell_cex >= 0.45) {
      text(cells$period, y, lab, cex = cell_cex)
    }
  }

  in_sample <- vapply(
    seq_len(horizon),
    function(t) {
      sum(cells$size[cells$period == t])
    },
    numeric(1L)
  )
  totals <- if (is.null(entrants)) {
    .drop_trailing_zeros(in_sample)
  } else {
    format(round(in_sample * entrants), trim = TRUE)
  }
  text(seq_len(horizon), -0.25, totals, cex = 0.75, col = "grey25")

  axis(
    2,
    at = c(n_row:1, -0.25),
    labels = c(row_labels, "Total"),
    las = 1,
    tick = FALSE,
    line = -0.6,
    cex.axis = 0.8
  )
  axis(
    3,
    at = seq_len(horizon),
    labels = axis_labels,
    tick = FALSE,
    line = -0.9,
    cex.axis = 0.8
  )
  mtext("Period", side = 3, line = 0.9, cex = 0.9)
  title(main = main, line = 2.4)

  full <- attr(cells, "full_sample_from", exact = TRUE)
  if (marker && horizon >= full) {
    abline(v = full - 0.5, lty = 3, col = "grey55")
    text(
      max(full - 0.35, 0.6),
      -0.95,
      "full sample from here",
      adj = 0,
      cex = 0.7,
      col = "grey40"
    )
  }

  invisible(x)
}

#' Bar chart of the overlap at each lag
#'
#' Draws the overlap of a [design_overlap()] result as one bar per lag, the
#' profile that [print()] reports as a table. The axis label gives the
#' basis, issued units for a rotation and respondents for a panel plan.
#' [plot.svyplan_rotation()] draws the rotation chart of the overlap.
#'
#' @param x A `svyplan_overlap` object from [design_overlap()].
#' @param ... Graphical parameters passed to [barplot()]. They replace the
#'   defaults, `col = "grey40"`, `ylim = c(0, 1)`, and axis labels and a
#'   title that name the rotation.
#'
#' @return `x`, invisibly.
#'
#' @seealso [design_overlap()], and [plot.svyplan_rotation()] for the
#'   rotation chart.
#'
#' @examples
#' plot(design_overlap("1-1-0-0-1-1"))
#'
#' # The CPS 4-8-4 profile, with its 50 percent overlap at 12 months
#' plot(design_overlap("4-8-4"), col = "steelblue")
#'
#' @export
plot.svyplan_overlap <- function(x, ...) {
  passed <- names(match.call(expand.dots = FALSE)$...)
  chart <- intersect(
    passed,
    c(
      "type",
      "start",
      "horizon",
      "panel_plan",
      "label",
      "fill",
      "rows",
      "period_labels",
      "marker"
    )
  )
  if (length(chart) > 0L) {
    stop(
      sprintf(
        "'%s' is an argument of the rotation chart, which is drawn from the rotation: plot(x$rotation, ...)",
        chart[[1L]]
      ),
      call. = FALSE
    )
  }
  defaults <- list(
    col = "grey40",
    ylim = c(0, 1),
    xlab = "Lag (periods)",
    ylab = if (identical(.overlap_basis(x), "respondent")) {
      "Respondent overlap"
    } else {
      "Issued-sample overlap"
    },
    main = sprintf(
      "Overlap by lag (%s)",
      .fmt_rotation(as.double(.overlap_rotation(x)))
    )
  )
  args <- modifyList(defaults, list(...))
  do.call(
    barplot,
    c(list(height = as.double(x), names.arg = names(x)), args)
  )
  invisible(x)
}

#' The start a chart draws, inherited from a panel plan when not stated
#' @keywords internal
#' @noRd
.check_chart_start <- function(start, panel_plan = NULL) {
  if (is.null(start)) {
    start <- panel_plan$start %||% "gradual"
  }
  match.arg(start, c("gradual", "immediate"))
}

#' The cohorts of a start, in Lynn's Figure 5 order
#'
#' It is the one construction the chart, [n_panel()] and [design_schedule()]
#' read.
#' @keywords internal
#' @noRd
.rotation_cohorts <- function(w, start, horizon) {
  life <- length(w)
  entering <- lapply(seq_len(horizon), function(p) {
    list(entry = p, w = w)
  })
  if (identical(start, "gradual")) {
    return(entering)
  }
  startup <- lapply(seq.int(life, 1L), function(k) {
    list(entry = 1L, w = w[k:life])
  })
  c(startup, entering[-1L])
}

#' One row per interview the chart draws
#' @keywords internal
#' @noRd
.rotation_cells <- function(w, start, horizon, entrants = NULL) {
  life <- length(w)
  cohorts <- .rotation_cohorts(w, start, horizon)
  wave_at <- cumsum(w > 0)
  groups <- .rotation_groups(lapply(cohorts, function(co) {
    (co$entry + seq_along(co$w) - 1L)[co$w > 0]
  }))
  rows <- vector("list", length(cohorts))
  for (i in seq_along(cohorts)) {
    co <- cohorts[[i]]
    offset <- life - length(co$w)
    stage <- seq_along(co$w)
    period <- co$entry + stage - 1L
    on <- co$w > 0
    keep <- on & period <= horizon
    rows[[i]] <- data.frame(
      period = as.integer(period[keep]),
      panel = i,
      entry = as.integer(co$entry),
      startup = identical(start, "immediate") && i <= life,
      rotation_group = groups[[i]],
      wave = wave_at[offset + stage[keep]],
      visit = cumsum(on)[keep],
      life_stage = as.integer(offset + stage[keep]),
      size = co$w[keep]
    )
  }
  out <- do.call(rbind, rows)
  if (!is.null(entrants)) {
    out$n <- out$size * entrants
  }
  rownames(out) <- NULL
  out
}

#' The rotation group of each panel, panels taken in order
#'
#' A panel joins the lowest-numbered group free at every period it is
#' interviewed, over its whole life and not only a window, so widening a
#' window never moves a panel. The chart and [design_schedule()] both read
#' this, so their groups agree.
#' @keywords internal
#' @noRd
.rotation_groups <- function(occupancy) {
  busy <- list()
  out <- integer(length(occupancy))
  for (i in seq_along(occupancy)) {
    g <- 1L
    while (g <= length(busy) && any(occupancy[[i]] %in% busy[[g]])) {
      g <- g + 1L
    }
    busy[[g]] <- c(if (g <= length(busy)) busy[[g]], occupancy[[i]])
    out[[i]] <- g
  }
  out
}

#' The text of each cell
#' @keywords internal
#' @noRd
.chart_labels <- function(cells, label) {
  if (is.function(label)) {
    out <- label(cells)
    if (length(out) != nrow(cells)) {
      stop(
        sprintf(
          "'label' returned %d values for %d cells. A label function must return one per row of the cell table",
          length(out),
          nrow(cells)
        ),
        call. = FALSE
      )
    }
    return(as.character(out))
  }
  if (!is.character(label) || length(label) != 1L || is.na(label)) {
    stop(.chart_arg_message("label", "\"wave\", \"none\""), call. = FALSE)
  }
  if (identical(label, "none")) {
    return(NULL)
  }
  if (identical(label, "wave")) {
    return(paste0("W", cells$wave))
  }
  if (!label %in% names(cells)) {
    stop(.chart_arg_message("label", "\"wave\", \"none\""), call. = FALSE)
  }
  format(cells[[label]], trim = TRUE, drop0trailing = TRUE)
}

#' The color of each cell, before size shading
#' @keywords internal
#' @noRd
.chart_fill <- function(cells, fill, col) {
  if (is.character(fill) && length(fill) == 1L && identical(fill, "none")) {
    col <- col %||% "grey75"
    if (length(col) != 1L) {
      stop("'col' must be one color when 'fill' is \"none\"", call. = FALSE)
    }
    return(rep(col, nrow(cells)))
  }
  key <- if (is.function(fill)) {
    fill(cells)
  } else if (
    is.character(fill) &&
      length(fill) == 1L &&
      !is.na(fill) &&
      fill %in% names(cells)
  ) {
    cells[[fill]]
  } else {
    stop(.chart_arg_message("fill", "\"none\""), call. = FALSE)
  }
  if (length(key) != nrow(cells)) {
    stop(
      sprintf(
        "'fill' returned %d values for %d cells. A fill function must return one per row of the cell table",
        length(key),
        nrow(cells)
      ),
      call. = FALSE
    )
  }
  values <- sort(unique(key))
  col <- col %||% hcl.colors(length(values), "Set 2")
  if (length(col) < length(values)) {
    stop(
      sprintf(
        "'col' gives %d colors for %d fill values",
        length(col),
        length(values)
      ),
      call. = FALSE
    )
  }
  structure(
    col[match(key, values)],
    legend = list(values = values, col = col[seq_along(values)])
  )
}

#' Whether the fill needs a legend
#'
#' The colors can be read off the cells only when the labels print the
#' same variable.
#' @keywords internal
#' @noRd
.chart_needs_legend <- function(fill_col, fill, label) {
  !is.null(attr(fill_col, "legend", exact = TRUE)) &&
    !(is.character(fill) && is.character(label) && identical(fill, label))
}

#' @keywords internal
#' @noRd
.chart_arg_message <- function(arg, presets) {
  sprintf(
    "'%s' must be %s, a column of the cell table (period, panel, entry, startup, rotation_group, wave, visit, life_stage, size) or a function of it",
    arg,
    presets
  )
}

#' @keywords internal
#' @noRd
.chart_period_labels <- function(period_labels, horizon) {
  if (is.null(period_labels)) {
    return(seq_len(horizon))
  }
  if (length(period_labels) != horizon) {
    stop(
      sprintf(
        "'period_labels' has %d labels for %d periods",
        length(period_labels),
        horizon
      ),
      call. = FALSE
    )
  }
  as.character(period_labels)
}

#' Entrants per cohort for the chart labels, or NULL for cohort shares
#'
#' A panel may only scale the rotation it was planned on, or the label column
#' and the total row would describe two designs.
#' @keywords internal
#' @noRd
.chart_entrants <- function(panel_plan, w) {
  if (is.null(panel_plan)) {
    return(NULL)
  }
  if (!inherits(panel_plan, "svyplan_panel")) {
    stop(
      "'panel_plan' must be an n_panel() or prec_panel() result",
      call. = FALSE
    )
  }
  if (!identical(panel_plan$design, "rotating")) {
    stop(
      "'panel_plan' is a fixed panel, which recruits one cohort and has no rotation to chart; pass a result with design = \"rotating\"",
      call. = FALSE
    )
  }
  rot <- as.double(panel_plan$rotation)
  if (!isTRUE(all.equal(rot, as.numeric(w)))) {
    stop(
      sprintf(
        "'panel_plan' follows the rotation %s and the chart draws %s; they must describe the same design",
        .fmt_rotation(rot),
        .fmt_rotation(as.numeric(w))
      ),
      call. = FALSE
    )
  }
  # Must agree with print.svyplan_panel(), which issues whole units.
  .whole_count(.panel_recruit(panel_plan))
}

#' Whole-number plot argument with a default
#' @keywords internal
#' @noRd
.whole_arg <- function(value, name, default) {
  if (is.null(value)) {
    return(as.integer(default))
  }
  if (
    !is.numeric(value) ||
      length(value) != 1L ||
      is.na(value) ||
      value < 1 ||
      value > .Machine$integer.max ||
      value != trunc(value)
  ) {
    stop(
      sprintf("'%s' must be a finite whole number >= 1", name),
      call. = FALSE
    )
  }
  as.integer(value)
}

#' Cohort-share totals read better without the trailing zeros of a share
#' @keywords internal
#' @noRd
.drop_trailing_zeros <- function(v) {
  out <- format(v, trim = TRUE, drop0trailing = TRUE)
  sub("^0$", "", out)
}

#' The frontier's cost and cv, and the fitted design's, of one solution
#' @keywords internal
#' @noRd
.frontier_xy <- function(x, fr, solution = "integer") {
  v <- .solution_view(x, solution)
  by_cost <- order(fr$.cost)
  list(
    cost = fr$.cost[by_cost],
    cv = fr$.cv[by_cost],
    fitted = c(v$cost, sqrt(v$objective_value))
  )
}

#' Title for the frontier plot
#'
#' `objective` is the normalized component table, not a name, so a single
#' component is named and several are counted rather than concatenated into
#' a title too wide for the device.
#' @keywords internal
#' @noRd
.frontier_title <- function(objective) {
  if (is.null(objective) || nrow(objective) == 0L) {
    return("Budget frontier")
  }
  if (nrow(objective) == 1L) {
    return(sprintf("Budget frontier for %s", objective$component[1L]))
  }
  sprintf("Budget frontier (%d objective components)", nrow(objective))
}

#' Feasible budget sweep for the frontier plot
#'
#' Starts at the cheapest design meeting the hard targets rather than at an
#' arbitrary fraction of the fitted budget, so the grid contains no
#' infeasible points and the curve begins where the frontier actually does.
#' @keywords internal
#' @noRd
.budget_grid <- function(x, npoints) {
  p <- x$params
  targets <- if (is.null(p$targets) || nrow(p$targets) == 0L) {
    NULL
  } else {
    p$targets
  }
  lo <- NULL
  if (is.null(targets) && !is.null(p$cheapest_cost)) {
    lo <- p$cheapest_cost
  } else if (!is.null(targets)) {
    floor_fit <- tryCatch(
      n_alloc_joint.default(
        frame = p$frame,
        measures = p$measures,
        targets = targets,
        psu = p$psu,
        certainty_cutoff = p$certainty_cutoff,
        n_psu_per_zone = p$n_psu_per_zone,
        control = p[["control"]],
        unit_cost = p$unit_cost,
        alpha = p$alpha,
        deff = p$deff,
        resp_rate = p$resp_rate,
        eligibility_rate = p[["eligibility_rate"]] %||% 1,
        eligible_per_unit = p$eligible_per_unit %||% 1,
        df = p$df,
        min_n_stratum = p$min_n_stratum,
        max_n_stratum = p[["max_n_stratum"]],
        min_n_domain = p$min_n_domain,
        fpc = p$fpc %||% "unit",
        take_2_min = p[["take_2_min"]],
        take_2_max = p[["take_2_max"]],
        take_2_step = p[["take_2_step"]]
      ),
      error = function(e) NULL
    )
    # the integer solution is the true floor: the continuous solution is not
    # itself affordable in whole units
    if (!is.null(floor_fit)) lo <- floor_fit$cost
  } else if (!is.null(problem <- .joint_problem(x))) {
    # the cheapest whole design meeting the floors, which a fractional
    # floor rounds up, or every stratum at its lower bound
    lo <- tryCatch(
      .bethel_whole_targets(
        problem,
        .bethel_control(),
        .search_control(p[["control"]])$max_nodes
      )$cost,
      error = function(e) {
        sum(problem$cost * .bethel_floor_cheapest(problem))
      }
    )
  }
  hi <- 2 * p$budget
  if (is.null(lo) || !is.finite(lo) || lo >= hi) {
    lo <- 0.5 * p$budget
  }
  seq(lo, hi, length.out = as.integer(npoints))
}

#' The power grid, with each distinct warning raised once
#' @keywords internal
#' @noRd
.power_curve_quiet <- function(x, n_seq) {
  seen <- character(0L)
  out <- withCallingHandlers(
    .power_curve_grid(x, n_seq),
    svyplan_warning_did_effect_override = function(w) {
      invokeRestart("muffleWarning")
    },
    svyplan_warning_logodds_direction = function(w) {
      invokeRestart("muffleWarning")
    },
    warning = function(w) {
      seen <<- union(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  for (m in seen) {
    warning(m, call. = FALSE)
  }
  out
}

#' The largest size up to `hi` at which the power is still defined
#'
#' Beyond the population the solver refuses a size, so the curve stops at
#' the last size it accepts.
#' @keywords internal
#' @noRd
.power_curve_reach <- function(x, lo, hi) {
  ok <- function(n) !is.na(suppressWarnings(.power_curve_grid(x, n)))
  if (ok(hi) || !ok(lo)) {
    return(hi)
  }
  for (i in seq_len(40L)) {
    mid <- (lo + hi) / 2
    if (ok(mid)) lo <- mid else hi <- mid
  }
  lo
}

#' @keywords internal
#' @noRd
.power_curve_grid <- function(x, n_seq) {
  p <- x$params
  vapply(
    n_seq,
    function(ni) {
      tryCatch(
        {
          if (x$type == "proportion") {
            res <- power_prop(
              p1 = p$p1,
              p2 = p$p2,
              n = ni,
              power = NULL,
              alpha = p$alpha,
              N = p$N,
              deff = p$deff,
              resp_rate = p$resp_rate,
              eligibility_rate = p[["eligibility_rate"]] %||% 1,
              eligible_per_unit = p[["eligible_per_unit"]] %||% 1,
              alternative = p$alternative,
              overlap = p$overlap,
              overlap_cor = p$overlap_cor,
              overlap_draw = p$overlap_draw,
              method = p$method %||% "wald"
            )
          } else if (x$type %in% c("did_prop", "did_mean")) {
            res <- power_did(
              treat = p$treat,
              control = p$control,
              outcome = p$outcome,
              var = p$var,
              effect = x$effect,
              n = ni,
              power = NULL,
              alpha = p$alpha,
              N = p$N,
              deff = p$deff,
              resp_rate = p$resp_rate,
              eligibility_rate = p[["eligibility_rate"]] %||% 1,
              eligible_per_unit = p[["eligible_per_unit"]] %||% 1,
              alternative = p$alternative,
              overlap = p$overlap,
              overlap_cor = p$overlap_cor,
              overlap_draw = p$overlap_draw
            )
          } else {
            res <- power_mean(
              effect = x$effect,
              var = p$var,
              n = ni,
              power = NULL,
              alpha = p$alpha,
              N = p$N,
              deff = p$deff,
              resp_rate = p$resp_rate,
              eligibility_rate = p[["eligibility_rate"]] %||% 1,
              eligible_per_unit = p[["eligible_per_unit"]] %||% 1,
              alternative = p$alternative,
              overlap = p$overlap,
              overlap_cor = p$overlap_cor,
              overlap_draw = p$overlap_draw
            )
          }
          res$power
        },
        error = function(e) NA_real_
      )
    },
    numeric(1)
  )
}

#' A grid size for a plotted curve
#' @keywords internal
#' @noRd
.check_npoints <- function(npoints) {
  if (
    !is.numeric(npoints) ||
      length(npoints) != 1L ||
      is.na(npoints) ||
      !is.finite(npoints) ||
      npoints < 2
  ) {
    stop("'npoints' must be a single finite number >= 2", call. = FALSE)
  }
  invisible(TRUE)
}
