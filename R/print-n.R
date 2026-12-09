#' Print svyplan objects
#'
#' Display and coercion methods shared by every result the package returns.
#' `print()` gives the human-readable design, while `as.integer()`,
#' `as.double()`, and `as.data.frame()` extract it in the shapes a
#' downstream package can consume.
#'
#' @param x A svyplan object.
#' @param object A svyplan object, for `summary()`.
#' @param row.names,optional Standard [as.data.frame()] arguments.
#' @param stringsAsFactors Logical. Retained for compatibility when a result
#'   is converted through [data.frame()].
#' @param validRN Logical. Accepted for compatibility with [data.frame()] in
#'   R 4.7.0 and later. Svyplan results already have valid row names.
#' @param ... Additional arguments are not supported and produce an error.
#'
#' @return `print()` returns `x` invisibly. `format()` returns a character
#'   vector, `as.integer()` and `as.double()` return numeric vectors, and
#'   `as.data.frame()` returns a data frame. The shapes are described under
#'   Details. `summary()` of a size or a cluster design is described in
#'   [summary.svyplan_n]. A result type with no structured summary yet
#'   returns itself from `summary()`, so it prints as `print()` does.
#'
#' @details
#' ## Print and coercion
#'
#' Constrained designs (`n_cluster()`, `n_alloc()`)
#' carry two representations: the continuous design in the top-level
#' fields (`n`, `cv`, `cost`, ...) and the whole-unit field design in
#' `$operational`, whose cost and precision are recomputed from the
#' integer design. `print()` shows the field design. For `n_cluster()` the
#' continuous optimum is read in `summary()` (see [summary.svyplan_n]). For
#' `n_alloc()` the print also shows the allocation rule's continuous design
#' as a diagnostic, which a two-stage frame with a finite population
#' correction can improve on (see [n_alloc()]).
#'
#' `as.integer(x)` returns the operational design in the same shape as
#' `x$n`: the named integer stage vector for `svyplan_cluster` objects,
#' the operational total for allocation results, the sum of the ceiled
#' quotas for `n_multi()` with separate domain quotas, and the ceiled scalar
#' otherwise. A count past R's integer range has no integer form, and
#' `as.integer(x)` then stops with an error of class `svyplan_count_range`.
#' `x$operational$n` keeps such a field count as a double. A sizing function
#' refuses a solved size above `2^53`, where whole counts stop being exact,
#' with the same class. `as.double(x)`
#' returns the continuous counterpart of the same shape. For `svyplan_strata`, both coercions return the total sample
#' size. Boundary cutpoints remain available in `$boundaries`. For a
#' two-phase design, both return the named pair `n_phase1`, `n_phase2`,
#' the field design from `as.integer()` and the continuous optimum from
#' `as.double()`.
#'
#' `as.data.frame()` returns the tabular form of a result, intended as
#' the stable handoff to downstream packages. For `svyplan_alloc`
#' ([n_alloc()] results): the stratum allocation table (`$detail`). For
#' `svyplan_n`: the per-domain table (`$domains`, falling back
#' to `$detail`) for `n_multi()` results, and a one-row summary
#' (`n`, `n_int`, `se`, `moe`, `cv`, `rmoe`) otherwise, with an `occasion`
#' column and one row per occasion for a two-occasion `n_change()`. For
#' `svyplan_cluster`:
#' the per-domain table when domains are present, otherwise a stage
#' table with columns `stage`, `n`, and `n_int`, where `n` is the continuous
#' optimum and `n_int` is the constraint-preserving operational design.
#' For `svyplan_prec`, detail-bearing multi-indicator and allocation results
#' return `$detail`. Single-indicator results return their sample size and
#' precision measures in one row. For `svyplan_varcomp`, stratified results
#' return `$strata`, while unstratified results return one row containing the
#' two- or three-stage components. For `svyplan_power`, one row contains the
#' two group sizes, their integer counterparts, power, effect, type, and the
#' quantity that was solved for.
#'
#' A planning profile from [svyplan()] prints the defaults it holds, and
#' `format()` gives their count on one line. With the
#' survey package loaded, `survey::SE()` and `survey::cv()` return the
#' standard error and coefficient of variation stored in a result, and `NA`
#' when it has none.
#'
#' @seealso [confint.svyplan] for confidence intervals on a result.
#'
#' @examples
#' # print leads with the operational (whole-unit) design
#' n_cluster(stage_cost = c(500, 50), icc = 0.05, cv = 0.05,
#'           unit_relvar = (1 - 0.3) / 0.3)
#'
#' # the tabular handoff to downstream packages
#' as.data.frame(n_prop(p = 0.3, moe = 0.05))
#'
#' @name print.svyplan
NULL

#' Name the stages a cluster design loses units at
#'
#' Three rates acting at three stages are not interchangeable, so the print
#' says which one is set rather than showing a single netted figure.
#' Share of issued units expected to respond, response times eligibility
#' @keywords internal
#' @noRd
.net_rate <- function(p) {
  (p[["resp_rate"]] %||% 1) * .params_yield(p)
}

#' Format an expected yield, the whole count fielded times a net rate
#'
#' An expectation, so it keeps one decimal and is never rounded to a count.
#' It equals the respondents the summary reports for the same size.
#' @keywords internal
#' @noRd
.fmt_expected <- function(v) sprintf("%.1f", v)

#' The label of the net count, or NULL when it equals the issued one
#' @keywords internal
#' @noRd
.net_label <- function(p) {
  if (!is.null(p[["eligible_per_unit"]])) {
    "eligible respondents"
  } else if (.net_rate(p) < 1) {
    "net"
  }
}

#' Format a probability without letting it round onto a bound
#'
#' Rounding 0.999 to 1.00 would print a level the validators refuse. `fmt`
#' is the site's usual format, kept whenever the value stays off the bounds.
#' @keywords internal
#' @noRd
.fmt_prob <- function(p, fmt = "%.2f") {
  .off_bounds(p, sprintf(fmt, p))
}

#' Format a design parameter that may vary by stratum
#'
#' A single value prints as itself. Values that differ print as their range,
#' so the header stays one line however many strata there are. `fmt`
#' formats one value.
#' @keywords internal
#' @noRd
.fmt_by_stratum <- function(x, fmt) {
  u <- unique(x)
  if (length(u) == 1L) {
    return(fmt(u))
  }
  sprintf("%s to %s by stratum", fmt(min(x)), fmt(max(x)))
}

#' @rdname print.svyplan
#' @export
print.svyplan_n <- function(x, ...) {
  .check_unused_dots(...)
  if (x$type == "multi") {
    cat(.lines_multi_n(x), sep = "\n")
  } else if (x$type %in% c("change", "pooled")) {
    cat(.lines_repeated_n(x), sep = "\n")
  } else {
    .print_single_n(x)
  }
  invisible(x)
}

#' @rdname print.svyplan
#' @export
print.svyplan_alloc <- function(x, ...) {
  .check_unused_dots(...)
  .print_alloc_n(x)
  invisible(x)
}

#' Name the overlap draw only where it moves the result
#'
#' Independent draws change the finite population terms alone, so the
#' default prints nothing and an infinite population or a zero overlap,
#' where the two draws agree, prints nothing either.
#' @keywords internal
#' @noRd
.fmt_overlap_draw <- function(p) {
  if (
    identical(p$overlap_draw, "independent") &&
      any((p$overlap %||% 0) > 0) &&
      all(is.finite(p$N))
  ) {
    ", independent draws"
  } else {
    ""
  }
}

#' Share of the independent-samples variance at a fitted size, frame included
#' @keywords internal
#' @noRd
.change_overlap_share <- function(
  prec,
  n,
  inputs,
  N_pair,
  deff,
  rate,
  overlap_draw,
  alpha,
  df
) {
  indep <- .prec_engine_change(
    n,
    inputs$var_pair,
    inputs$change,
    N_pair,
    deff,
    rate,
    0,
    0,
    overlap_draw,
    alpha,
    df
  )
  if (!(indep$se > 0)) NA_real_ else prec$se^2 / indep$se^2
}

#' Share of the two-independent-samples variance the overlap leaves
#'
#' Reported without the finite population terms, which cancel at full
#' overlap and would otherwise make the percentage depend on `N` as well as
#' on the schedule the planner controls.
#' @keywords internal
#' @noRd
.change_var_share <- function(p) {
  v <- p$var
  ratio <- p$ratio %||%
    (if (length(p$n) == 2L) p$n[1L] / p$n[2L] else 1)
  base <- v[1L] / ratio + v[2L]
  cross <- 2 * p$overlap * p$overlap_cor * sqrt(v[1L] * v[2L])
  if (base <= 0) {
    return(NA_real_)
  }
  max(0, base - cross) / base
}

#' @keywords internal
#' @noRd
.print_single_n <- function(x) {
  cat(.lines_single_n(x), sep = "\n")
}

#' Title of a proportion, mean or ratio size, its method named
#' @keywords internal
#' @noRd
.single_n_title <- function(type, method) {
  method <- switch(
    method %||% "",
    wald = "Wald",
    wilson = "Wilson",
    method
  )
  sprintf(
    "Sample size for %s%s",
    type,
    if (is.null(method)) "" else sprintf(" (%s)", method)
  )
}

#' The precision target a size was solved for, on the user's scale
#' @keywords internal
#' @noRd
.single_n_target <- function(p) {
  scale <- c("moe", "rmoe", "cv")
  scale <- scale[!vapply(scale, function(s) is.null(p[[s]]), logical(1L))][1L]
  value <- .fmt_input(p[[scale]])
  if (scale != "cv") {
    value <- paste(value, .fmt_level(p[["alpha"]]))
  }
  stats::setNames(list(value), scale)
}

#' The inputs a single size rests on, as `arg = value` pairs
#' @keywords internal
#' @noRd
.single_n_assumptions <- function(x) {
  p <- x$params
  rr <- p[["resp_rate"]] %||% 1
  pair <- function(nm, v) if (!is.null(v)) sprintf("%s = %s", nm, v)
  c(
    if (identical(x$type, "proportion")) {
      pair("p", .fmt_prob(p[["p"]], "%.4g"))
    },
    if (identical(x$type, "mean")) {
      c(
        pair("var", .fmt_input(p[["var"]])),
        if (!is.null(p[["mu"]])) pair("mu", .fmt_input(p[["mu"]]))
      )
    },
    if (identical(x$type, "ratio")) {
      c(
        pair("r", .fmt_input(p[["r"]])),
        pair("unit_relvar", .fmt_input(p[["unit_relvar"]]))
      )
    },
    pair("deff", .fmt_input(p[["deff"]])),
    if (rr < 1) pair("resp_rate", .fmt_prob(rr, "%.4g")),
    if (!is.null(p[["eligibility_rate"]])) {
      pair("eligibility_rate", .fmt_prob(p[["eligibility_rate"]], "%.4g"))
    },
    if (!is.null(p[["eligible_per_unit"]])) {
      pair("eligible_per_unit", .fmt_input(p[["eligible_per_unit"]]))
    },
    if (!is.null(p[["min_cases"]]) && !identical(x$binding, "min_cases")) {
      pair("min_cases", .fmt_input(p[["min_cases"]]))
    },
    if (is.finite(p[["N"]] %||% Inf)) pair("N", .fmt_count_n(p[["N"]])),
    if (!is.null(p[["df"]])) pair("df", .fmt_input(p[["df"]]))
  )
}

#' Display lines of a proportion, mean or ratio size
#' @keywords internal
#' @noRd
.lines_single_n <- function(x) {
  p <- x$params
  field <- .whole_count(x$n)
  resp <- (p[["resp_rate"]] %||% 1) * (p[["eligibility_rate"]] %||% 1)
  epu <- p[["eligible_per_unit"]]
  rows <- c(
    list(
      n = .fmt_count_n(field),
      `expected respondents` = if (resp < 1) .fmt_expected(field * resp),
      `eligible respondents` = if (!is.null(epu)) {
        .fmt_expected(field * resp * epu)
      },
      `expected cases` = if (!is.null(x$expected_cases)) {
        .fmt_expected(x$expected_cases * field / x$n)
      },
      binding = if (identical(x$binding, "min_cases")) {
        sprintf("min_cases = %s", .fmt_input(p[["min_cases"]]))
      }
    ),
    .single_n_target(p),
    list(assumptions = .single_n_assumptions(x))
  )
  c(.single_n_title(x$type, x$method), .block_lines(rows))
}

#' Format continuous total sample size for display
#' @keywords internal
#' @noRd
.fmt_continuous_n <- function(x) {
  format(signif(x, 8), trim = TRUE, scientific = FALSE)
}

#' What an allocation assessment was computed on
#' @keywords internal
#' @noRd
.assessed_basis <- function(p) {
  if (isTRUE(p[["stored_field"]])) {
    "stored field design"
  } else if (isTRUE(p[["inputs_changed"]])) {
    "continuous allocation from the original fit"
  } else if (isTRUE(p[["continuous_optimum"]])) {
    "continuous optimum"
  } else {
    "supplied allocation"
  }
}

#' Header note for a fit read back at its continuous optimum
#' @keywords internal
#' @noRd
.continuous_optimum_note <- function(p) {
  if (!isTRUE(p[["continuous_optimum"]])) {
    return(NULL)
  }
  if (isTRUE(p[["inputs_changed"]])) {
    "continuous, from the original fit"
  } else {
    "continuous optimum"
  }
}

#' A count and its noun, singular for one
#' @keywords internal
#' @noRd
.fmt_count_noun <- function(n, singular, plural = paste0(singular, "s")) {
  sprintf("%d %s", as.integer(n), if (n == 1) singular else plural)
}

#' Format a count-like numeric value defensively
#' @keywords internal
#' @noRd
.fmt_count_n <- function(x) {
  if (length(x) != 1L || is.na(x)) {
    return("NA")
  }
  if (!is.finite(x)) {
    return(format(x, trim = TRUE))
  }
  format(x, trim = TRUE, scientific = FALSE)
}

#' Field size of a multi-indicator result
#'
#' Separate quotas are fielded one by one, so the total is the sum of the
#' whole quotas, which can exceed the rounded continuous total.
#' @keywords internal
#' @noRd
.multi_field_n <- function(x) {
  dom <- x$domains
  if (!is.null(dom) && !identical(x$params$domain_sampling, "natural")) {
    return(sum(.whole_count(dom$.n)))
  }
  .whole_count(x$n)
}

#' @rdname print.svyplan
#' @export
print.svyplan_cluster <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_cluster_n(x), sep = "\n")
  invisible(x)
}

#' Whether a cluster result was sized to a budget or to a precision target
#' @keywords internal
#' @noRd
.cluster_mode <- function(params) {
  params[["mode"]] %||% if (!is.null(params[["budget"]])) "budget" else "cv"
}

#' @rdname print.svyplan
#' @export
print.svyplan_prec <- function(x, ...) {
  .check_unused_dots(...)
  if (
    identical(x$type, "alloc_joint") ||
      (x$type == "alloc" && identical(x$method, "bethel"))
  ) {
    .print_bethel_prec(x)
  } else if (identical(x$type, "alloc")) {
    cat(.lines_alloc_prec(x), sep = "\n")
  } else if (identical(x$type, "cluster")) {
    cat(.lines_cluster_prec(x), sep = "\n")
  } else if (x$type == "multi") {
    cat(.lines_multi_prec(x), sep = "\n")
  } else if (x$type %in% c("change", "pooled")) {
    cat(.lines_repeated_prec(x), sep = "\n")
  } else if (x$type %in% c("proportion", "mean", "ratio")) {
    cat(.lines_single_prec(x), sep = "\n")
  } else {
    cat(.lines_twophase_prec(x), sep = "\n")
  }
  invisible(x)
}

#' @rdname print.svyplan
#' @export
print.svyplan_varcomp <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_varcomp(x), sep = "\n")
  invisible(x)
}

#' @rdname print.svyplan
#' @export
print.svyplan_power <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_power(x), sep = "\n")
  invisible(x)
}

#' @rdname print.svyplan
#' @export
format.svyplan_n <- function(x, ...) {
  .check_unused_dots(...)
  n_field <- if (identical(x$type, "multi")) .multi_field_n(x) else .field_n(x)
  paste0(
    "svyplan_n [n=",
    paste(n_field, collapse = " then "),
    ", ",
    x$type,
    "]"
  )
}

#' @rdname print.svyplan
#' @export
format.svyplan_alloc <- function(x, ...) {
  .check_unused_dots(...)
  n_field <- if (!is.null(x$operational)) x$operational$n else .whole_count(x$n)
  cls <- if (inherits(x, "svyplan_alloc_joint")) {
    "svyplan_alloc_joint"
  } else {
    "svyplan_alloc"
  }
  paste0(cls, " [n=", n_field, ", ", x$method, "]")
}

#' @rdname print.svyplan
#' @export
format.svyplan_cluster <- function(x, ...) {
  .check_unused_dots(...)
  total <- if (!is.null(x$operational)) {
    x$operational$total_n
  } else {
    prod(.whole_count(x$n))
  }
  paste0(
    "svyplan_cluster [",
    x$stages,
    "-stage, total_n=",
    .fmt_count_n(total),
    " (unrounded: ",
    .fmt_continuous_n(x$total_n),
    ")]"
  )
}

#' @rdname print.svyplan
#' @export
format.svyplan_prec <- function(x, ...) {
  .check_unused_dots(...)
  value <- if (is.na(x$se[1L]) && !is.na(x$cv[1L])) {
    sprintf("cv=%.4f", x$cv[1L])
  } else {
    sprintf("se=%.4f", x$se[1L])
  }
  paste0("svyplan_prec [", x$type, ", ", value, "]")
}

#' @rdname print.svyplan
#' @export
format.svyplan_twophase <- function(x, ...) {
  .check_unused_dots(...)
  o <- .twophase_shown(x)
  paste0(
    "svyplan_twophase [n_phase1=",
    .fmt_count_n(o$n[["n_phase1"]]),
    ", n_phase2=",
    .fmt_count_n(o$n[["n_phase2"]]),
    if (!is.na(o$cv)) paste0(", cv=", sprintf("%.4f", o$cv)),
    "]"
  )
}

#' @rdname print.svyplan
#' @export
format.svyplan_varcomp <- function(x, ...) {
  .check_unused_dots(...)
  paste0(
    "svyplan_varcomp [",
    x$stages,
    "-stage",
    if (identical(x$source, "deff")) ", from deff" else "",
    "]"
  )
}

#' @rdname print.svyplan
#' @export
format.svyplan_power <- function(x, ...) {
  .check_unused_dots(...)
  n_str <- paste(.field_n(x), collapse = ",")
  paste0("svyplan_power [", x$type, ", ", x$solved, ", n=", n_str, "]")
}

#' Compute method-specific confidence interval limits for a proportion
#' @keywords internal
#' @noRd
.prop_ci_limits <- function(
  p,
  n,
  alpha,
  N = Inf,
  deff = 1,
  resp_rate = 1,
  method = "wald",
  df = NULL
) {
  # One variance through n_eff, as .prec_engine_prop() does, so the interval
  # and the reported margin of error agree.
  n_net <- n * resp_rate
  n_eff <- .effective_from_n(n_net, N, deff)
  z <- .q_alpha(alpha, df)
  method <- match.arg(method, c("wald", "wilson", "logodds", "beta"))

  if (is.infinite(n_eff)) {
    return(c(p, p))
  }

  if (method == "wald") {
    se <- sqrt(p * (1 - p) / n_eff)
    lo <- p - z * se
    hi <- p + z * se
  } else if (method == "wilson") {
    den <- 1 + z^2 / n_eff
    center <- (p + z^2 / (2 * n_eff)) / den
    half <- z * sqrt(p * (1 - p) / n_eff + z^2 / (4 * n_eff^2)) / den
    lo <- center - half
    hi <- center + half
  } else if (method == "logodds") {
    eta <- qlogis(p)
    se_eta <- sqrt(1 / (n_eff * p * (1 - p)))
    lo <- plogis(eta - z * se_eta)
    hi <- plogis(eta + z * se_eta)
  } else {
    limits <- .beta_limits(p, .kg_effective(n_eff, n_net, alpha, df), alpha)
    lo <- limits[1L]
    hi <- limits[2L]
  }

  c(max(lo, 0), min(hi, 1))
}

#' Build CI matrix with standard labels
#' @keywords internal
#' @noRd
.ci_matrix <- function(lo, hi, alpha) {
  matrix(
    c(lo, hi),
    nrow = 1L,
    dimnames = list(
      "",
      c(
        sprintf("%.1f %%", 100 * alpha / 2),
        sprintf("%.1f %%", 100 * (1 - alpha / 2))
      )
    )
  )
}

#' Confidence intervals for svyplan results
#'
#' Compute a confidence interval for the parameter a sizing or precision
#' result was built around, at the planned sample size.
#'
#' @param object A sizing or precision result from [n_prop()]/[prec_prop()],
#'   [n_mean()]/[prec_mean()], [n_ratio()]/[prec_ratio()],
#'   [n_change()]/[prec_change()], or [n_pooled()]/[prec_pooled()].
#' @param parm Ignored (included for S3 consistency with [confint()]).
#' @param level Confidence level (default 0.95). This is independent of the
#'   `alpha` used to size the design, so a plan built at `alpha = 0.05` can
#'   be reported at any level.
#' @param ... Additional arguments are not supported and produce an error.
#'
#' @return A one-row, two-column matrix with the lower and upper confidence
#'   limits, named for the percentiles they correspond to.
#'
#' @details
#' For proportions, the interval type matches the `method` the result was
#' computed with (`"wald"`, `"wilson"`, `"logodds"`, or `"beta"`). All four
#' methods read a stored `df`. Beta applies it through effective-size scaling,
#' while the other three substitute the corresponding t quantile. Only the Wald interval is
#' symmetric about `p`, so for the other three the limits are not
#' `p` plus or minus the reported `moe`. `$moe` remains half the interval
#' width, and `confint()` is the way to read where the interval actually
#' sits. All four apply `deff`, `resp_rate`, and the finite population
#' correction through the same effective size the sizing functions use.
#'
#' For means, ratios, changes and pooled estimates the interval is symmetric
#' about the estimand, at the normal quantile or, when the result carries a
#' `df`, the t quantile it was built with. A mean requires `mu` in the
#' original call, since a size targeted on `moe` alone knows the spread but
#' not the level. A ratio always has `r`, so it needs nothing extra.
#'
#' A ratio interval is the first-order symmetric one, `r` plus or minus
#' `q * se`. It is not a Fieller interval and does not correct the ratio
#' estimator's bias.
#'
#' Multi-indicator results (`n_multi()`, `prec_multi()`) and allocation
#' results have no single parameter to bound, and error rather than
#' returning an interval for an arbitrary component.
#'
#' @seealso [n_prop()] and [prec_prop()] for the methods themselves,
#'   [print.svyplan] for printing and coercion.
#'
#' @examples
#' # confint on a proportion sample size
#' res <- n_prop(p = 0.3, moe = 0.05)
#' confint(res)
#'
#' # confint at 90% level
#' confint(res, level = 0.90)
#'
#' # confint on a mean (requires mu)
#' res_mean <- n_mean(var = 100, mu = 50, moe = 2)
#' confint(res_mean)
#'
#' # confint on a precision result
#' prec <- prec_prop(p = 0.3, n = 400)
#' confint(prec)
#'
#' # The Korn-Graubard interval is asymmetric for a rare outcome
#' confint(prec_prop(p = 0.02, n = 150, method = "beta"))
#'
#' # confint on a ratio, which always carries its center r
#' confint(n_ratio(r = 2, cv_num = 0.5, cv_den = 0.3,
#'                 component_cor = 0.4, cv = 0.05))
#'
#' # confint on a repeated-survey result, the pooled level here
#' confint(prec_pooled(var = 100, n = 300, occasions = 2, mu = 50))
#'
#' @name confint.svyplan
NULL

#' @rdname confint.svyplan
#' @export
confint.svyplan_alloc <- function(object, parm, level = 0.95, ...) {
  stop(
    sprintf(
      "confint not supported for an allocation, which has no single estimate. Its precision is in %s",
      if (inherits(object, "svyplan_alloc_joint")) {
        "summary(x)$constraints, one row per target"
      } else {
        "summary(x)$overall, and by stratum in summary(x)$precision"
      }
    ),
    call. = FALSE
  )
}

#' Refuse an allocation where a single-estimate result is expected
#' @keywords internal
#' @noRd
.refuse_alloc_object <- function(x, fn, type = NULL) {
  if (!inherits(x, "svyplan_alloc")) {
    return(invisible(NULL))
  }
  reader <- if (inherits(x, "svyplan_alloc_joint")) {
    "prec_alloc_joint()"
  } else {
    "prec_alloc()"
  }
  stop(
    sprintf(
      "%s. Read an allocation back with %s",
      if (is.null(type)) {
        sprintf("%s not supported for this type", fn)
      } else {
        sprintf("%s requires a svyplan_n of type '%s'", fn, type)
      },
      reader
    ),
    call. = FALSE
  )
}

#' @rdname confint.svyplan
#' @export
confint.svyplan_n <- function(object, parm, level = 0.95, ...) {
  .check_unused_dots(...)
  if (
    !is.numeric(level) ||
      length(level) != 1L ||
      is.na(level) ||
      level <= 0 ||
      level >= 1
  ) {
    stop("'level' must be a number in (0, 1)", call. = FALSE)
  }
  if (object$type == "multi" || is.na(object$se)) {
    stop(
      "confint requires a single-indicator svyplan_n object with computed SE",
      call. = FALSE
    )
  }

  p <- object$params
  if (object$type == "proportion") {
    alpha <- 1 - level
    ci <- .prop_ci_limits(
      p = p$p,
      n = object$n,
      alpha = alpha,
      N = (p$N %||% Inf) * .params_yield(p),
      deff = p$deff %||% 1,
      resp_rate = (p$resp_rate %||% 1) * .params_yield(p),
      method = object$method %||% "wald",
      df = p$df
    )
    return(.ci_matrix(ci[1L], ci[2L], alpha))
  } else if (object$type == "mean") {
    est <- p$mu
    if (is.null(est)) {
      stop(
        "'mu' is required to compute a confidence interval for a mean",
        call. = FALSE
      )
    }
  } else if (object$type == "ratio") {
    # Always present: a ratio cannot be built without it, unlike a mean's 'mu'.
    est <- p$r
  } else if (object$type == "change") {
    est <- .change_ci_estimand(p)
  } else if (object$type == "pooled") {
    est <- .pooled_ci_estimand(p)
  } else {
    stop("confint not supported for this type", call. = FALSE)
  }

  alpha <- 1 - level
  z <- .q_alpha(alpha, p$df)
  moe <- z * object$se

  lo <- est - moe
  hi <- est + moe
  .ci_matrix(lo, hi, alpha)
}

#' The change an interval on a change is centered on
#'
#' A change sized from `moe` alone has no known level, and the interval
#' would then be centered on nothing. The message names `change` rather than
#' the interval so the fix is the argument to add.
#' @keywords internal
#' @noRd
.change_ci_estimand <- function(p) {
  if (is.null(p$change)) {
    stop(
      "'change' (or 'p') is required to compute a confidence interval for a change",
      call. = FALSE
    )
  }
  p$change
}

#' The level an interval on a pooled estimate is centered on
#'
#' A size solved from `moe` alone knows the spread but not the level, and
#' the interval would then be centered on nothing. The message names `mu`
#' rather than the interval so the fix is the argument to add.
#' @keywords internal
#' @noRd
.pooled_ci_estimand <- function(p) {
  if (is.null(p$mu)) {
    stop(
      "'mu' (or 'p') is required to compute a confidence interval for a pooled estimate",
      call. = FALSE
    )
  }
  p$mu
}

#' @rdname confint.svyplan
#' @export
confint.svyplan_prec <- function(object, parm, level = 0.95, ...) {
  .check_unused_dots(...)
  if (
    !is.numeric(level) ||
      length(level) != 1L ||
      is.na(level) ||
      level <= 0 ||
      level >= 1
  ) {
    stop("'level' must be a number in (0, 1)", call. = FALSE)
  }
  p <- object$params
  if (object$type == "proportion") {
    alpha <- 1 - level
    ci <- .prop_ci_limits(
      p = p$p,
      n = p$n,
      alpha = alpha,
      N = (p$N %||% Inf) * .params_yield(p),
      deff = p$deff %||% 1,
      resp_rate = (p$resp_rate %||% 1) * .params_yield(p),
      method = object$method %||% "wald",
      df = p$df
    )
    return(.ci_matrix(ci[1L], ci[2L], alpha))
  } else if (object$type == "mean") {
    est <- p$mu
    if (is.null(est)) {
      stop(
        "'mu' is required to compute a confidence interval for a mean",
        call. = FALSE
      )
    }
  } else if (object$type == "ratio") {
    # Always present: a ratio cannot be built without it, unlike a mean's 'mu'.
    est <- p$r
  } else if (object$type == "change") {
    est <- .change_ci_estimand(p)
  } else if (object$type == "pooled") {
    est <- .pooled_ci_estimand(p)
  } else {
    stop("confint not supported for this precision type", call. = FALSE)
  }

  alpha <- 1 - level
  z <- .q_alpha(alpha, p$df)
  moe <- z * object$se

  lo <- est - moe
  hi <- est + moe
  .ci_matrix(lo, hi, alpha)
}

#' @rdname print.svyplan
#' @export
as.integer.svyplan_n <- function(x, ...) {
  .check_unused_dots(...)
  if (!is.null(x$operational)) {
    return(.coerce_count(x$operational$n))
  }
  if (identical(x$type, "multi")) {
    return(.coerce_count(.multi_field_n(x)))
  }
  .coerce_count(.field_n(x))
}

#' @rdname print.svyplan
#' @export
as.double.svyplan_n <- function(x, ...) {
  .check_unused_dots(...)
  x$n
}

#' @rdname print.svyplan
#' @export
as.integer.svyplan_alloc <- function(x, ...) {
  .check_unused_dots(...)
  if (!is.null(x$operational)) {
    return(.coerce_count(x$operational$n))
  }
  .coerce_count(.whole_count(x$n))
}

#' @rdname print.svyplan
#' @export
as.double.svyplan_alloc <- function(x, ...) {
  .check_unused_dots(...)
  x$n
}

#' @rdname print.svyplan
#' @export
as.data.frame.svyplan_alloc <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  as.data.frame(x$detail, row.names = row.names, optional = optional)
}

#' @rdname print.svyplan
#' @export
as.integer.svyplan_cluster <- function(x, ...) {
  .check_unused_dots(...)
  n <- if (!is.null(x$operational)) x$operational$n else .whole_count(x$n)
  setNames(.coerce_count(n), names(n))
}

#' @rdname print.svyplan
#' @export
as.double.svyplan_cluster <- function(x, ...) {
  .check_unused_dots(...)
  x$n
}

#' @rdname print.svyplan
#' @export
as.data.frame.svyplan_n <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  out <- if (identical(x$type, "multi")) {
    x$domains %||% x$detail
  } else {
    out <- data.frame(
      n = x$n,
      n_int = .count_column(
        if (is.null(x$operational)) .field_n(x) else x$operational$n
      ),
      se = x$se,
      moe = x$moe,
      cv = x$cv,
      rmoe = x[["rmoe"]] %||% NA_real_,
      stringsAsFactors = stringsAsFactors
    )
    if (nrow(out) == 2L) cbind(occasion = 1:2, out) else out
  }
  as.data.frame(out, row.names = row.names, optional = optional)
}

#' @rdname print.svyplan
#' @export
as.integer.svyplan_twophase <- function(x, ...) {
  .check_unused_dots(...)
  n <- .twophase_shown(x)$n
  setNames(.coerce_count(n), names(n))
}

#' @rdname print.svyplan
#' @export
as.double.svyplan_twophase <- function(x, ...) {
  .check_unused_dots(...)
  x$n
}

#' @rdname print.svyplan
#' @export
as.data.frame.svyplan_twophase <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  as.data.frame(x$detail, row.names = row.names, optional = optional)
}

#' @rdname print.svyplan
#' @export
as.data.frame.svyplan_prec <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  if (!is.null(x$detail)) {
    return(as.data.frame(x$detail, row.names = row.names, optional = optional))
  }

  if (identical(x$type, "cluster")) {
    stage_n <- x$params$n
    stage_names <- names(stage_n)
    if (is.null(stage_names) || any(!nzchar(stage_names))) {
      stage_names <- paste0("stage", seq_along(stage_n))
    }
    out <- as.data.frame(
      as.list(stats::setNames(as.numeric(stage_n), stage_names)),
      optional = optional,
      stringsAsFactors = stringsAsFactors
    )
    out$total_n <- prod(stage_n)
    out$se <- x$se
    out$moe <- x$moe
    out$cv <- x$cv
  } else {
    out <- data.frame(
      n = x$params$n,
      se = x$se,
      moe = x$moe,
      cv = x$cv,
      rmoe = x[["rmoe"]] %||% NA_real_,
      stringsAsFactors = stringsAsFactors
    )
    if (nrow(out) == 2L) out <- cbind(occasion = 1:2, out)
  }

  as.data.frame(out, row.names = row.names, optional = optional)
}

#' A whole count as an integer column, or as a double past the integer range
#' @keywords internal
#' @noRd
.count_column <- function(x) {
  if (all(is.na(x) | abs(x) <= .Machine$integer.max)) as.integer(x) else x
}

#' @rdname print.svyplan
#' @export
as.data.frame.svyplan_varcomp <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  out <- if (!is.null(x$strata)) {
    x$strata
  } else if (identical(x$source, "deff")) {
    data.frame(
      stages = x$stages,
      varb = x$varb,
      varw = x$varw,
      icc = x$icc,
      var_ratio = x$var_ratio,
      unit_relvar = x$unit_relvar,
      take = x$params$take %||% x$params$n_per_psu,
      source = x$source,
      stringsAsFactors = stringsAsFactors
    )
  } else if (x$stages == 2L) {
    data.frame(
      stages = x$stages,
      varb = x$varb,
      varw = x$varw,
      icc = x$icc,
      var_ratio = x$var_ratio,
      unit_relvar = x$unit_relvar,
      stringsAsFactors = stringsAsFactors
    )
  } else {
    n_b <- x$stages - 1L
    cols <- list(stages = x$stages, varb = x$varb)
    for (k in seq_len(n_b)) {
      cols[[paste0("varw_", k)]] <- unname(x$varw[k])
    }
    for (k in seq_len(n_b)) {
      cols[[paste0("icc_", k)]] <- unname(x$icc[k])
    }
    for (k in seq_len(n_b)) {
      cols[[paste0("var_ratio_", k)]] <- unname(x$var_ratio[k])
    }
    cols$unit_relvar <- x$unit_relvar
    as.data.frame(cols, stringsAsFactors = stringsAsFactors)
  }
  as.data.frame(out, row.names = row.names, optional = optional)
}

#' @rdname print.svyplan
#' @export
as.data.frame.svyplan_cluster <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  out <- if (!is.null(x$domains)) {
    x$domains
  } else {
    data.frame(
      stage = names(x$n),
      n = as.numeric(x$n),
      n_int = as.integer(x),
      stringsAsFactors = stringsAsFactors
    )
  }
  as.data.frame(out, row.names = row.names, optional = optional)
}

#' @rdname print.svyplan
#' @export
as.integer.svyplan_power <- function(x, ...) {
  .check_unused_dots(...)
  .coerce_count(.field_n(x))
}

#' @rdname print.svyplan
#' @export
as.double.svyplan_power <- function(x, ...) {
  .check_unused_dots(...)
  x$n
}

#' @rdname print.svyplan
#' @export
as.data.frame.svyplan_power <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  n_pair <- rep_len(x$n, 2L)
  whole <- rep_len(.field_n(x), 2L)
  out <- data.frame(
    n1 = unname(n_pair[1L]),
    n2 = unname(n_pair[2L]),
    n1_int = .count_column(whole[1L]),
    n2_int = .count_column(whole[2L]),
    power = x$power,
    effect = x$effect,
    type = x$type,
    solved = x$solved,
    stringsAsFactors = stringsAsFactors
  )
  as.data.frame(out, row.names = row.names, optional = optional)
}


#' The result itself, for a type with no structured summary yet
#'
#' A list inventory from `summary.default()` says nothing about a design,
#' so these types print as `print()` does until a summary is written.
#' @keywords internal
#' @noRd
.summary_as_print <- function(object, ...) {
  .check_unused_dots(...)
  object
}

#' @rdname print.svyplan
#' @export
summary.svyplan <- function(object, ...) .summary_as_print(object, ...)

#' @rdname print.svyplan
#' @export
summary.svyplan_power <- function(object, ...) .summary_as_print(object, ...)

#' @rdname print.svyplan
#' @export
summary.svyplan_strata <- function(object, ...) .summary_as_print(object, ...)

#' @rdname print.svyplan
#' @export
summary.svyplan_varcomp <- function(object, ...) .summary_as_print(object, ...)

#' @rdname print.svyplan
#' @export
summary.svyplan_overlap <- function(object, ...) .summary_as_print(object, ...)

#' @rdname print.svyplan
#' @export
summary.svyplan_rotation <- function(object, ...) .summary_as_print(object, ...)
