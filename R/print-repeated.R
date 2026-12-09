#' Print, format and coerce a rotation pattern
#'
#' A `svyplan_rotation` from [design_rotation()] is a numeric vector of takes,
#' one entry per period of a unit's life. `as.double()` gives that vector
#' bare. `as.data.frame()` lays the pattern out over time as the table of
#' cells [plot.svyplan_rotation()] draws, one row per interview of every
#' panel in the periods drawn.
#'
#' @param x A `svyplan_rotation` object.
#' @param e1,e2 Operands. Arithmetic and comparison return bare numerics,
#'   since moved takes no longer have the life, standing sample and spec the
#'   rotation records.
#' @param i,value Index and replacement value. A name reads a field, as `$`
#'   does, and a number reads a take. Replacement is refused: build the
#'   pattern you mean with [design_rotation()].
#' @param name Field to extract: `take` (the takes, as `as.double()` gives
#'   them), `spec`, `life`, `in_sample`, `unbroken` or `equal_take`.
#' @param row.names,optional,stringsAsFactors,validRN Standard
#'   `as.data.frame()` arguments.
#' @param start,horizon,panel_plan How the first panels enter, the
#'   periods covered and an optional [n_panel()] result, as for
#'   [plot.svyplan_rotation()].
#' @param ... Additional arguments are not supported and produce an error.
#' @return The method-specific result:
#' \describe{
#'   \item{`print()`}{Returns `x` invisibly.}
#'   \item{`format()`}{Returns a string.}
#'   \item{`as.double()`}{Returns the take vector.}
#'   \item{`as.list()`}{Returns the fields as a named list.}
#'   \item{`$` and `[[`}{Return one field of the pattern, or one take for a
#'     numeric `[[` index.}
#'   \item{`Ops()` and `Math()`}{Return bare numerics.}
#'   \item{`as.data.frame()`}{Returns one row per interview, ordered by
#'     panel and then period, with columns:
#'     \describe{
#'       \item{`period`}{The period of the interview.}
#'       \item{`panel`}{The panel, numbered in the chart's order: under an
#'         immediate start the start-up panels first, the one with the
#'         shortest remaining life first, then one new panel per period.
#'         Each panel here is one cohort, the units at the same wave at
#'         every period, so the chart needs no separate cohort column.}
#'       \item{`entry`}{The period the panel is selected. A start-up panel
#'         whose remaining life starts out of sample is selected in period 1
#'         and first interviewed later.}
#'       \item{`startup`}{`TRUE` for a panel of an immediate start.}
#'       \item{`rotation_group`}{The rotation group the panel takes over,
#'         as defined on [plot.svyplan_rotation()].}
#'       \item{`wave`}{The place of the interview in the rotation pattern,
#'         counting in-sample periods only.}
#'       \item{`visit`}{The interview number of the panel. Equal to `wave`
#'         except for a start-up panel.}
#'       \item{`life_stage`}{The period of the full life, out-of-sample
#'         periods counted.}
#'       \item{`take`}{The take at that period, 1 under an equal take.}
#'       \item{`n`}{Units interviewed, `take` times the panel's entrants.
#'         Present only when `panel_plan` is given.}
#'     }
#'     The attributes `rotation`, `start`, `horizon` and
#'     `full_sample_from`, the first period with the full sample in the
#'     field, describe the table.}
#' }
#'
#' @seealso [design_rotation()], which builds these objects,
#'   [plot.svyplan_rotation()] for the chart of the cell table, and
#'   [design_overlap()] for the lag profile one produces.
#'
#' @examples
#' cps <- design_rotation("4-8-4")
#' cps
#' as.double(cps)
#'
#' # The fields of the pattern
#' cps$life
#' cps$in_sample
#' cps$unbroken
#'
#' # Arithmetic returns plain takes, never a rotation with stale fields
#' 2 * cps
#'
#' # The cells of an immediate start: a start-up panel's first interview can
#' # be at a later wave
#' cells <- as.data.frame(design_rotation("2-2-2"), start = "immediate",
#'                        horizon = 8)
#' head(cells, 8)
#'
#' # Which panels are at their first wave in period 6
#' subset(cells, period == 6 & wave == 1)
#'
#' @name print.svyplan_rotation
NULL

#' @rdname print.svyplan_rotation
#' @export
print.svyplan_rotation <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_rotation(x), sep = "\n")
  invisible(x)
}

#' @rdname print.svyplan_rotation
#' @export
format.svyplan_rotation <- function(x, ...) {
  .check_unused_dots(...)
  sprintf(
    "svyplan_rotation [%s]",
    .fmt_rotation(as.double(x))
  )
}

#' @rdname print.svyplan_rotation
#' @export
as.double.svyplan_rotation <- function(x, ...) {
  .check_unused_dots(...)
  out <- unclass(x)
  attributes(out) <- NULL
  out
}

#' @rdname print.svyplan_rotation
#' @export
as.data.frame.svyplan_rotation <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  start = c("gradual", "immediate"),
  horizon = NULL,
  panel_plan = NULL,
  ...
) {
  .check_unused_dots(...)
  if (missing(start)) {
    start <- NULL
  }
  start <- .check_chart_start(start, panel_plan)
  w <- as.double(x)
  horizon <- .whole_arg(horizon, "horizon", length(w) + 4L)
  out <- .rotation_cells(w, start, horizon, .chart_take(panel_plan, w))
  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }
  structure(
    out,
    rotation = x,
    start = start,
    horizon = horizon,
    full_sample_from = if (identical(start, "immediate")) 1L else length(w)
  )
}

#' @rdname print.svyplan_rotation
#' @export
`$.svyplan_rotation` <- function(x, name) {
  .rotation_field(x, name)
}

#' @rdname print.svyplan_rotation
#' @export
`[[.svyplan_rotation` <- function(x, i, ...) {
  if (is.character(i)) {
    return(.rotation_field(x, i))
  }
  as.double(x)[[i, ...]]
}

#' @rdname print.svyplan_rotation
#' @export
as.list.svyplan_rotation <- function(x, ...) {
  .check_unused_dots(...)
  fields <- c("spec", "life", "in_sample", "unbroken", "equal_take")
  c(
    list(take = as.double(x)),
    stats::setNames(
      lapply(fields, function(f) attr(x, f, exact = TRUE)),
      fields
    )
  )
}

#' Look a rotation field up by name
#' @keywords internal
#' @noRd
.rotation_field <- function(x, name) {
  fields <- as.list(x)
  if (length(name) != 1L || !name %in% names(fields)) {
    stop(
      sprintf(
        "no field '%s' in a rotation pattern; available: %s",
        paste(name, collapse = ", "),
        paste(names(fields), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  fields[[name]]
}

#' @rdname print.svyplan_rotation
#' @export
Ops.svyplan_rotation <- .ops_svyplan_number

#' @rdname print.svyplan_rotation
#' @export
Math.svyplan_rotation <- function(x, ...) {
  do.call(.Generic, c(list(as.double(x)), list(...)))
}

#' @rdname print.svyplan_rotation
#' @export
`[<-.svyplan_rotation` <- function(x, i, value) {
  .no_replacement("rotation pattern", "design_rotation()")
}

#' @rdname print.svyplan_rotation
#' @export
`[[<-.svyplan_rotation` <- function(x, i, value) {
  .no_replacement("rotation pattern", "design_rotation()")
}

#' @rdname print.svyplan_rotation
#' @export
`$<-.svyplan_rotation` <- function(x, name, value) {
  .no_replacement("rotation pattern", "design_rotation()")
}

#' Print, format and coerce a rotation overlap
#'
#' A `svyplan_overlap` from [design_overlap()] is a numeric vector of
#' overlap fractions indexed by lag, so `x[1]` and `x[12]` are plain
#' numbers ready for an `overlap` argument. `$` reaches the counts and the
#' rotation behind them.
#'
#' @param x A `svyplan_overlap` object.
#' @param e1,e2 Operands. Arithmetic and comparison return bare numerics,
#'   the counts and the rotation describing the profile as computed and not
#'   whatever it was transformed into.
#' @param i Lag to extract, by position or by its name, so `x[12]` and
#'   `x[["12"]]` are both the twelve-period overlap. The result is a bare
#'   number, carrying neither the class nor the lag as a name. A field name
#'   in `[[` reads that field, as `$` does.
#' @param value Replacement value. Replacement is refused, an overlap being
#'   computed from a rotation rather than assembled.
#' @param name Field to extract: `overlap`, `shared`, `in_sample`,
#'   `basis`, `rotation`, `lag`, `life`, `window` or `visits`.
#' @param row.names,optional,stringsAsFactors,validRN Standard
#'   `as.data.frame()` arguments.
#' @param ... Additional arguments are not supported and produce an error.
#' @return The method-specific result:
#' \describe{
#'   \item{`print()`}{Returns `x` invisibly.}
#'   \item{`format()`}{Returns a string.}
#'   \item{`as.double()`}{Returns the overlap vector.}
#'   \item{`as.data.frame()`}{Returns one row per lag.}
#'   \item{`Ops()` and `Math()`}{Return bare numerics.}
#' }
#' Replacement is an error.
#'
#' @details
#' The values, the shared counts and the rotation describe one design, so
#' nothing may move the values while leaving the rest. Subsetting and
#' arithmetic return bare numerics, and replacement is an error. That also
#' settles `pmax()` and `pmin()`, which copy the attributes of their first
#' argument without dispatching to any method and would otherwise return
#' something still labeled an overlap whose counts no longer follow from its
#' values. They assign through `[<-`, so they are refused here too. Convert
#' with `as.double(x)` and they work as usual.
#'
#' @seealso [design_overlap()], which builds these objects,
#'   [design_rotation()] for the pattern behind them,
#'   [plot.svyplan_overlap()] for the bar chart by lag, and
#'   [print.svyplan_schedule()] for the operational schedule a rotation
#'   becomes.
#'
#' @examples
#' cps <- design_overlap("4-8-4")
#' cps
#'
#' # one lag, as a bare number, which is what the overlap arguments take
#' cps[1]
#' cps[["12"]]
#'
#' # the fields behind the values
#' cps$shared
#' cps$rotation
#' as.data.frame(cps)
#'
#' # arithmetic drops the class rather than carrying stale counts
#' as.double(cps)[1:3]
#'
#' @name print.svyplan_overlap
NULL

#' @rdname print.svyplan_overlap
#' @export
print.svyplan_overlap <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_overlap(x), sep = "\n")
  invisible(x)
}

#' The rotation a result was computed from
#'
#' One accessor, so a reader never has to know whether the life and the
#' takes ride on the overlap or on the rotation it came from.
#' @keywords internal
#' @noRd
.overlap_rotation <- function(x) attr(x, "rotation", exact = TRUE)

#' Whether an overlap counts issued units or expected respondents
#' @keywords internal
#' @noRd
.overlap_basis <- function(x) attr(x, "basis", exact = TRUE) %||% "issued"

#' Units, or expected respondents per entrant, in sample at one period
#' @keywords internal
#' @noRd
.overlap_in_sample <- function(x) {
  attr(x, "in_sample", exact = TRUE) %||%
    attr(.overlap_rotation(x), "in_sample", exact = TRUE)
}

#' Render a rotation as the spells a planner declared
#'
#' Run-length form, since that is how a rotation is named and argued about.
#' The per-period vector it expands to is what the arithmetic reads.
#' @keywords internal
#' @noRd
.fmt_rotation <- function(w) {
  r <- rle(w)
  paste(
    vapply(
      seq_along(r$lengths),
      function(i) {
        if (r$values[i] == 0) {
          sprintf("%d out", r$lengths[i])
        } else if (isTRUE(all.equal(r$values[i], 1))) {
          sprintf("%d in", r$lengths[i])
        } else {
          sprintf("%d in at %.4g", r$lengths[i], r$values[i])
        }
      },
      character(1L)
    ),
    collapse = ", "
  )
}

#' @rdname print.svyplan_overlap
#' @export
format.svyplan_overlap <- function(x, ...) {
  .check_unused_dots(...)
  sprintf(
    "svyplan_overlap [life %g, lag 1 = %.4g]",
    attr(.overlap_rotation(x), "life", exact = TRUE),
    unclass(x)[[1L]]
  )
}

#' @rdname print.svyplan_overlap
#' @export
as.double.svyplan_overlap <- function(x, ...) {
  .check_unused_dots(...)
  # unclass() drops only the class; the counts and the schedule ride along
  # as attributes and would surface in anything expecting a bare vector.
  out <- unclass(x)
  attributes(out) <- NULL
  out
}

#' @rdname print.svyplan_overlap
#' @export
as.list.svyplan_overlap <- function(x, ...) {
  .check_unused_dots(...)
  rot <- .overlap_rotation(x)
  list(
    overlap = as.double(x),
    shared = attr(x, "shared", exact = TRUE),
    in_sample = .overlap_in_sample(x),
    basis = .overlap_basis(x),
    rotation = rot,
    lag = as.integer(names(x)),
    life = attr(rot, "life", exact = TRUE),
    window = attr(x, "window", exact = TRUE) %||% NA_integer_,
    visits = attr(x, "visits", exact = TRUE) %||% NA_real_
  )
}

#' @rdname print.svyplan_overlap
#' @export
`[.svyplan_overlap` <- function(x, i) {
  # Names survive arithmetic, and a subset is no longer the profile the
  # counts and schedule describe, so both are dropped.
  v <- unclass(x)
  attributes(v) <- list(names = names(x))
  if (missing(i)) {
    return(unname(v))
  }
  unname(v[i])
}

#' @rdname print.svyplan_overlap
#' @export
Ops.svyplan_overlap <- .ops_svyplan_number

#' @rdname print.svyplan_overlap
#' @export
Math.svyplan_overlap <- function(x, ...) {
  do.call(.Generic, c(list(as.double(x)), list(...)))
}

#' @rdname print.svyplan_overlap
#' @export
`[[.svyplan_overlap` <- function(x, i) {
  if (is.character(i) && length(i) == 1L && !i %in% names(x)) {
    return(.overlap_field(x, i))
  }
  unname(unclass(x)[[i]])
}

#' @rdname print.svyplan_overlap
#' @export
`$.svyplan_overlap` <- function(x, name) {
  .overlap_field(x, name)
}

#' Look a rotation overlap field up by name
#' @keywords internal
#' @noRd
.overlap_field <- function(x, name) {
  fields <- as.list(x)
  if (length(name) != 1L || !name %in% names(fields)) {
    stop(
      sprintf(
        "no field '%s' in a rotation overlap; available: %s",
        paste(name, collapse = ", "),
        paste(names(fields), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  fields[[name]]
}

#' @rdname print.svyplan_overlap
#' @export
as.data.frame.svyplan_overlap <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  data.frame(
    lag = as.integer(names(x)),
    shared = attr(x, "shared", exact = TRUE),
    in_sample = .overlap_in_sample(x),
    overlap = as.double(x),
    row.names = row.names,
    stringsAsFactors = stringsAsFactors
  )
}

#' Print, summarize, format and coerce a panel recruitment
#'
#' Display and coercion methods for the object [n_panel()] and
#' [prec_panel()] return. `print()` gives the number to recruit, the
#' responding sample it is expected to leave, the precision at the target
#' and the wave-by-wave table. `summary()` adds what the design implies
#' around that answer: the standing sample a rotating design holds, the
#' response and retention it assumes, where the life's loss falls, and the
#' start-up a design passes through on its way to equilibrium.
#' The coercions return the recruitment count, which is a number of units to
#' release and not the analysis sample. Those differ by the whole of the
#' panel's attrition, and it is why `svyplan_panel` is a sibling of
#' `svyplan_n` rather than a subtype.
#'
#' @param x A `svyplan_panel` object, or the `summary.svyplan_panel` object
#'   `summary()` returns.
#' @param object A `svyplan_panel` object.
#' @param row.names,optional,stringsAsFactors,validRN Standard
#'   `as.data.frame()` arguments.
#' @param ... Additional arguments are not supported and produce an error.
#' @return The method-specific result:
#' \describe{
#'   \item{`print()`}{Returns its argument invisibly.}
#'   \item{`summary()`}{Returns a `summary.svyplan_panel` object carrying the
#'     plan, full wave table, the table by period, and the visits in sample
#'     at each period.}
#'   \item{`format()`}{Returns a string.}
#'   \item{`as.double()`}{Returns the recruitment count.}
#'   \item{`as.integer()`}{Returns the whole units to which the recruitment
#'     count rounds up.}
#'   \item{`as.data.frame()`}{Returns the wave table.}
#' }
#'
#' @examples
#' plan <- n_panel(
#'   n_prop(p = 0.5, moe = 0.031),
#'   retention = c(0.878, 0.963, 0.936, 0.956),
#'   resp_rate = 0.728
#' )
#' plan
#' summary(plan)
#'
#' # A rotating design reaching equilibrium: the table by period shows the
#' # start-up before it gets there
#' rot <- n_panel(
#'   n_prop(p = 0.5, moe = 0.031),
#'   retention = c(0.878, 0.963, 0.936, 0.956),
#'   resp_rate = 0.728,
#'   design = "rotating",
#'   start = "immediate"
#' )
#' summary(rot)$periods
#' summary(rot)$composition
#'
#' as.integer(plan)
#' as.data.frame(plan)
#'
#' @seealso [n_panel()] and [prec_panel()], which build these objects, and
#'   [print.svyplan_schedule()] for the operational schedule a rotating plan
#'   becomes.
#'
#' @name print.svyplan_panel
NULL

#' @rdname print.svyplan_panel
#' @export
print.svyplan_panel <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_panel(x), sep = "\n")
  invisible(x)
}

#' @rdname print.svyplan_panel
#' @export
summary.svyplan_panel <- function(object, ...) {
  .check_unused_dots(...)
  shown <- .panel_shown(object)
  structure(
    list(
      plan = object,
      recruit = shown$recruit,
      n_resp = round(shown$head),
      n_in_sample = shown$in_sample,
      waves = .panel_waves_table(object),
      periods = .panel_periods_table(object),
      composition = object$period_visits
    ),
    class = "summary.svyplan_panel"
  )
}

#' @rdname print.svyplan_panel
#' @export
print.summary.svyplan_panel <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_summary_panel(x), sep = "\n")
  invisible(x)
}

#' Counts for the units the printed block describes
#'
#' Every count in the printed block comes from the same recruitment as the
#' precision beside it, the whole units a planner would release, or the
#' continuous requirement when whole units do not fit the frame. The stored
#' fields stay continuous, which is what keeps the round trip exact.
#' @keywords internal
#' @noRd
.panel_shown <- function(x) {
  op <- .panel_operational(x)
  recruit <- .panel_recruit(op)
  wave <- recruit * x$waves$q
  list(
    recruit = recruit,
    whole = attr(op, "whole", exact = TRUE),
    wave = wave,
    head = if (identical(x$design, "fixed")) {
      wave[[x$target_wave]]
    } else {
      sum(wave)
    },
    in_sample = if (identical(x$design, "rotating")) recruit * x$n_cohorts
  )
}

#' The plan evaluated at the whole units it would release
#' @keywords internal
#' @noRd
.panel_operational <- function(x) {
  recruit <- .whole_count(.panel_recruit(x))
  if (recruit == .panel_recruit(x)) {
    return(structure(x, whole = TRUE))
  }
  tryCatch(
    structure(.panel_at(x, recruit, assurance = NULL), whole = TRUE),
    error = function(e) structure(x, whole = FALSE)
  )
}

#' The wave table as numbers, read at the whole recruitment
#' @keywords internal
#' @noRd
.panel_waves_table <- function(x, brief = FALSE) {
  w <- .panel_operational(x)$waves
  out <- data.frame(wave = w$wave, retention = w$retention)
  if (!brief) {
    out$q <- w$q
    out$loss <- w$loss_share
  }
  out$n_resp <- .panel_shown(x)$wave
  out$se <- w$se
  out$moe <- w$moe
  if (!brief && !all(is.na(w$cv))) {
    out$cv <- w$cv
  }
  if (!brief && !is.null(w$expected_cases)) {
    out$cases <- w$expected_cases
  }
  out
}

#' The start-up table as numbers, read at the whole recruitment
#' @keywords internal
#' @noRd
.panel_periods_table <- function(x) {
  if (is.null(x$periods)) {
    return(NULL)
  }
  l <- .panel_operational(x)$periods
  out <- data.frame(
    period = l$period,
    entrants = l$n_entrants,
    in_sample = l$n_in_sample,
    n_resp = l$n_resp,
    se = l$se,
    moe = l$moe
  )
  if (!all(is.na(l$cv))) {
    out$cv <- l$cv
  }
  out$equilibrium <- l$equilibrium
  out
}

#' @rdname print.svyplan_panel
#' @export
format.svyplan_panel <- function(x, ...) {
  .check_unused_dots(...)
  sprintf(
    "svyplan_panel [%s, %d waves, recruit %g]",
    x$design,
    nrow(x$waves),
    .panel_recruit(x)
  )
}

#' @rdname print.svyplan_panel
#' @export
as.double.svyplan_panel <- function(x, ...) {
  .check_unused_dots(...)
  .panel_recruit(x)
}

#' @rdname print.svyplan_panel
#' @export
as.integer.svyplan_panel <- function(x, ...) {
  .check_unused_dots(...)
  # Not $n_assured. Which count to field is the planner's call.
  .coerce_count(.whole_count(.panel_recruit(x)))
}

#' @rdname print.svyplan_panel
#' @export
as.data.frame.svyplan_panel <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  out <- x$waves
  if (!is.null(row.names)) {
    rownames(out) <- row.names
  }
  out
}

#' Refuse in-place modification of a computed planning quantity
#'
#' A replacement would change the values and leave the quantities they were
#' computed from, so the assignment is refused.
#' @keywords internal
#' @noRd
.no_replacement <- function(what, from) {
  stop(
    sprintf(
      "a %s cannot be modified in place: its values and the quantities behind them describe one design, and a replacement would leave them contradicting each other; recompute with %s, or take as.double(x) to work with the numbers",
      what,
      from
    ),
    call. = FALSE
  )
}

#' @rdname print.svyplan_overlap
#' @export
`[<-.svyplan_overlap` <- function(x, i, value) {
  .no_replacement("rotation overlap", "design_overlap()")
}

#' @rdname print.svyplan_overlap
#' @export
`[[<-.svyplan_overlap` <- function(x, i, value) {
  .no_replacement("rotation overlap", "design_overlap()")
}

#' @rdname print.svyplan_overlap
#' @export
`$<-.svyplan_overlap` <- function(x, name, value) {
  .no_replacement("rotation overlap", "design_overlap()")
}

#' @rdname print.svyplan_deff
#' @export
`[<-.svyplan_deff` <- function(x, i, value) {
  .no_replacement("planning design effect", "design_effect()")
}

#' @rdname print.svyplan_deff
#' @export
`[[<-.svyplan_deff` <- function(x, i, value) {
  .no_replacement("planning design effect", "design_effect()")
}

#' @rdname print.svyplan_deff
#' @export
`$<-.svyplan_deff` <- function(x, name, value) {
  .no_replacement("planning design effect", "design_effect()")
}

#' @rdname print.svyplan_df
#' @export
`[<-.svyplan_df` <- function(x, i, value) {
  .no_replacement("design degrees of freedom", "design_df()")
}

#' @rdname print.svyplan_df
#' @export
`[[<-.svyplan_df` <- function(x, i, value) {
  .no_replacement("design degrees of freedom", "design_df()")
}

#' @rdname print.svyplan_df
#' @export
`$<-.svyplan_df` <- function(x, name, value) {
  .no_replacement("design degrees of freedom", "design_df()")
}
