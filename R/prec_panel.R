#' Precision a panel recruitment delivers, wave by wave
#'
#' Computes the responding sample and the precision at each wave of the life
#' of a unit, for a given or budgeted recruitment. This is the inverse of
#' [n_panel()], with the same rates and the same embedded estimand, from a
#' size instead of to one.
#'
#' @param target For the default method, a `svyplan_n` or `svyplan_prec`
#'   result for a mean, a proportion or a ratio of totals, the same object
#'   [n_panel()] takes. It gives the estimand whose precision is computed at
#'   each wave and the responding sample the design is compared with. For a
#'   `svyplan_panel` object, a result of [n_panel()] or of this function.
#' @param n_recruit The units recruited, the whole issue to one cohort for a
#'   fixed panel and the entrants per period for a rotating one. Required in
#'   the default method.
#' @param retention Conditional retention, one value per wave transition,
#'   each in (0, 1\], as in [n_panel()].
#' @param ... Arguments passed to methods. An unused argument is an error.
#'   In the `svyplan_panel` method, named arguments replace the stored ones,
#'   so a stored plan can be assessed under a lower retention.
#' @param resp_rate Response rate among eligible units at recruitment, wave 1,
#'   in (0, 1\], 1 by default. The nonresponse section of [svyplan-package]
#'   defines the rate.
#' @param eligibility_rate Share of issued units in scope at recruitment, in
#'   (0, 1\], 1 by default. It does not change the population of a finite
#'   `N`, which is the population of the target, as in [n_panel()].
#' @param design `"fixed"` or `"rotating"`, as in [n_panel()].
#' @param target_wave The wave the headline precision is reported at,
#'   defaulting to the last. It must be absent for a rotating design, whose
#'   precision is that of the whole period.
#' @param start `"gradual"`, `"immediate"` or `NULL`, as in [n_panel()]. On
#'   a stored plan, it can be replaced, unlike `design`. It selects the
#'   start-up described and changes no stored quantity, since the
#'   recruitment is fixed before the start-up is computed.
#' @param rotation `NULL` or the rotation of the cohorts of a rotating
#'   design, as in [n_panel()]. On a stored plan, it can be replaced, as
#'   `start` can. It changes the start-up and the units held, and no stored
#'   quantity.
#' @param assurance Probability in (0, 1), or `NULL` (default). The result
#'   then gives the recruitment the target requires at that level, to
#'   compare with `n_recruit`. It is an error for a target with
#'   `eligible_per_unit` other than 1, as in [n_panel()].
#' @param solution For a result of [n_panel()], the solution assessed,
#'   `"integer"` (default), the plan at the whole recruitment, or
#'   `"continuous"`, the recruitment before the whole-unit requirement.
#'
#' @return A `svyplan_panel` object, the class [n_panel()] returns, with
#'   `$solved` absent because nothing was solved for. `$n_resp` and the
#'   headline `se`, `moe`, `cv` and `rmoe` describe the given recruitment,
#'   and `$n_target` the requirement it is compared with, so a recruitment
#'   below the requirement gives a `moe` above that of the target.
#'
#' @details
#' The precision at a wave is that of the embedded estimand at the expected
#' respondents of the wave, with `resp_rate = 1`, since the losses of the
#' panel are already applied. The design effect, population size, interval
#' method and degrees of freedom come from the target, so the round trip is
#' exact:
#' `prec_panel(n_panel(target, retention, target_wave = w), solution =
#' "continuous")` reproduces the target's own precision at wave `w`.
#'
#' A rotating panel has one precision rather than one per wave, since its
#' estimate combines every cohort alive at the period. The rows of `$waves`
#' still give the precision of an estimate from a single cohort, such as
#' the wave-1 estimate some rotating designs publish, and not the precision
#' of the period.
#'
#' @family repeated survey functions
#' @seealso [n_panel()] for the inverse, [design_schedule()] for the
#'   operational schedule of a rotating plan, and [prec_mean()] and
#'   [prec_prop()] for the single-period precision computed at each wave.
#'
#' @examples
#' target <- n_prop(p = 0.5, moe = 0.031)
#' ret <- c(0.878, 0.963, 0.936, 0.956)
#'
#' # A budget of 1500 addresses rather than the 1815 the target requires
#' short <- prec_panel(target, 1500, retention = ret, resp_rate = 0.728)
#' short
#'
#' # The round trip: precision at the wave the panel was sized for
#' plan <- n_panel(target, retention = ret, resp_rate = 0.728)
#' prec_panel(plan, solution = "continuous")$moe
#' target$continuous$moe
#' prec_panel(plan)$moe
#'
#' # A stored plan assessed under a lower retention
#' prec_panel(plan, retention = c(0.80, 0.90, 0.90, 0.92))$waves
#'
#' @export
prec_panel <- function(target, ...) {
  UseMethod("prec_panel")
}

#' @rdname prec_panel
#' @export
prec_panel.default <- function(
  target,
  n_recruit,
  retention,
  ...,
  resp_rate = 1,
  eligibility_rate = 1,
  design = c("fixed", "rotating"),
  target_wave = NULL,
  assurance = NULL,
  start = NULL,
  rotation = NULL
) {
  .check_unused_dots(...)
  .require_args("target", "n_recruit", "retention")
  if (is.numeric(target)) {
    stop(
      "'target' is a number. The target comes before the size, as in prec_panel(target, n_recruit, retention)",
      call. = FALSE
    )
  }
  if (inherits(n_recruit, "svyplan_panel")) {
    stop(
      "the target of a stored panel cannot be replaced. Use prec_panel(target, n_recruit, retention)",
      call. = FALSE
    )
  }
  design <- .check_panel_design(design)
  tgt <- .panel_target(target)
  q <- .panel_q(resp_rate, retention, eligibility_rate)
  target_wave <- .check_target_wave(target_wave, length(q), design)
  assurance <- .check_assurance(assurance)
  start <- .check_panel_start(start, design)
  rot <- .check_panel_rotation(rotation, design, length(q))

  .panel_result(
    tgt,
    n_recruit,
    resp_rate,
    retention,
    q,
    design,
    target_wave,
    assurance,
    start,
    rotation = rotation,
    rot = rot,
    eligibility_rate = eligibility_rate
  )
}

#' @rdname prec_panel
#' @export
prec_panel.svyplan_panel <- function(target, ..., solution = "integer") {
  x <- target
  dots <- list(...)
  solution <- .panel_solution(x, solution, missing(solution))
  p <- x$params
  # The stored count means different units under each design, so overriding
  # 'design' would reinterpret it rather than re-assume it.
  if ("design" %in% names(dots)) {
    stop(
      sprintf(
        "'design' cannot be overridden on a stored panel: its recruitment is %s, which is not the count of a %s design; give the intended count with prec_panel(target, n_recruit, ..., design = \"%s\")",
        if (identical(p$design, "fixed")) {
          "the whole issue to one cohort"
        } else {
          "the entrants per period"
        },
        if (identical(p$design, "fixed")) "rotating" else "fixed",
        if (identical(p$design, "fixed")) "rotating" else "fixed"
      ),
      call. = FALSE
    )
  }
  args <- list(
    n_recruit = .panel_recruit(
      if (is.null(solution)) x else .solution_view(x, solution)
    ),
    target = x$target,
    retention = p$retention,
    resp_rate = p$resp_rate,
    eligibility_rate = p[["eligibility_rate"]] %||% 1,
    design = p$design,
    target_wave = p$target_wave,
    assurance = p$assurance,
    # Unlike `design`, `start` may be overridden. It moves no stored quantity.
    start = p$start,
    rotation = p$rotation
  )
  out <- do.call(
    prec_panel.default,
    .roundtrip_args(args, dots, prec_panel.default)
  )
  if (is.null(solution)) out else .mark_solution(out, dots, solution)
}

#' The solution a reading of a panel takes
#'
#' `NULL` for an assessment of a panel, which has one solution.
#' @keywords internal
#' @noRd
.panel_solution <- function(x, solution, default, several = FALSE) {
  if (default && is.null(x$solved)) {
    return(NULL)
  }
  .refuse_solution(is.null(x$solved))
  solution <- .match_solution(solution, several = several)
  if (!several && .panel_fit_without_integer(x) && solution == "integer") {
    .stop_panel_no_integer()
  }
  solution
}

#' A panel fit whose whole recruitment exceeds a finite population
#' @keywords internal
#' @noRd
.panel_fit_without_integer <- function(x) {
  inherits(x, "svyplan_panel") &&
    !is.null(x[["continuous"]]) &&
    is.na(.panel_recruit(x))
}

#' Stop on a panel fit whose integer solution does not exist
#' @keywords internal
#' @noRd
.check_integer_panel <- function(x) {
  if (.panel_fit_without_integer(x)) {
    .stop_panel_no_integer()
  }
}

#' @keywords internal
#' @noRd
.stop_panel_no_integer <- function() {
  stop(errorCondition(
    paste0(.panel_no_integer_msg, ". Use solution = \"continuous\""),
    class = "svyplan_error_no_solution"
  ))
}

.panel_no_integer_msg <- "the whole recruitment of this panel exceeds the population, so it has no integer solution"

#' The recruitment count, whichever of the two names holds it
#'
#' The fixed and the rotating figures are different quantities and are
#' deliberately not stored under one name, so anything reading the count
#' back has to say which design it means.
#' @keywords internal
#' @noRd
.panel_recruit <- function(x) {
  if (identical(x$design, "fixed")) x$n_issued else x$n_entrants
}
