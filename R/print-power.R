## Console display of power analyses

#' The inputs a power analysis rests on, as `arg = value` pairs
#' @keywords internal
#' @noRd
.power_assumptions <- function(x) {
  p <- x$params
  pair <- function(nm, v) if (!is.null(v)) sprintf("%s = %s", nm, v)
  prob <- function(v) {
    if (is.null(v)) {
      return(NULL)
    }
    shown <- vapply(v, .fmt_prob, "", "%.4g")
    if (length(shown) == 1L) {
      shown
    } else {
      sprintf("(%s)", paste(shown, collapse = ", "))
    }
  }
  vec <- function(v) if (!is.null(v)) .fmt_input_vector(v)
  prop <- x$type %in% c("proportion", "did_prop")
  c(
    pair("treat", if (prop) prob(p$treat) else vec(p$treat)),
    pair("control", if (prop) prob(p$control) else vec(p$control)),
    pair("p1", prob(p$p1)),
    if (!identical(x$solved, "mde")) pair("p2", prob(p$p2)),
    pair("var", vec(if (length(unique(p$var)) == 1L) p$var[1L] else p$var)),
    pair("alpha", vec(p$alpha)),
    pair("deff", vec(p$deff)),
    if ((p$resp_rate %||% 1) < 1) pair("resp_rate", vec(p$resp_rate)),
    pair("eligibility_rate", vec(p[["eligibility_rate"]])),
    pair("eligible_per_unit", vec(p[["eligible_per_unit"]])),
    if (!isTRUE((p$ratio %||% 1) == 1)) pair("ratio", vec(p$ratio)),
    if ((p$overlap %||% 0) > 0) {
      c(
        pair("overlap", vec(p$overlap)),
        pair("overlap_cor", vec(p$overlap_cor)),
        if (nzchar(.fmt_overlap_draw(p))) "overlap_draw = independent"
      )
    },
    if (any(is.finite(p$N %||% Inf))) pair("N", vec(p$N)),
    if (identical(p$alternative, "one.sided")) "alternative = one.sided",
    if (!is.null(p$method) && p$method != "wald") pair("method", p$method)
  )
}

#' Display lines of a power analysis
#' @keywords internal
#' @noRd
.lines_power <- function(x) {
  p <- x$params
  did <- startsWith(x$type, "did")
  solved_n <- identical(x$solved, "n")
  n <- if (solved_n) x$n else p$n %||% x$n
  shown <- .fmt_evaluated(n)
  rate <- (p$resp_rate %||% 1) * .params_yield(p)
  yield_label <- if (!is.null(p[["eligible_per_unit"]])) {
    "eligible respondents"
  } else if (rate < 1) {
    "expected respondents"
  }
  per <- if (did) "per arm per wave" else "per group"
  sizes <- if (length(n) == 2L) {
    stats::setNames(
      list(shown[1L], shown[2L], .fmt_evaluated(sum(n))),
      c(if (did) c("n_treat", "n_control") else c("n1", "n2"), "total n")
    )
  } else {
    stats::setNames(list(shown), paste("n", per))
  }
  yield <- if (!is.null(yield_label)) {
    stats::setNames(
      list(
        if (length(n) == 2L) {
          paste(.fmt_expected(sum(n) * rate), "in total")
        } else {
          paste(.fmt_expected(n * rate), per)
        }
      ),
      yield_label
    )
  }
  power <- if (solved_n) {
    sprintf(
      "%s (target %s)",
      .fmt_versus(x$power, p$power),
      .fmt_input(p$power)
    )
  } else if (identical(x$solved, "power")) {
    .fmt_sig(x$power)
  } else {
    .fmt_input(x$power)
  }
  effect <- if (identical(x$solved, "mde")) {
    paste(
      c(
        sprintf("%s (minimum detectable)", .fmt_sig(x$effect)),
        if (!is.null(p$p2) && length(x$detectable) < 2L) {
          sprintf("p2 = %s", .fmt_prob(p$p2, "%.4g"))
        }
      ),
      collapse = ", "
    )
  } else {
    .fmt_input(x$effect)
  }
  label <- switch(
    x$type,
    proportion = "proportions",
    mean = "means",
    did_prop = "DiD proportions",
    did_mean = "DiD means",
    x$type
  )
  solved <- switch(x$solved, n = "sample size", power = "power", mde = "effect")
  c(
    sprintf("Power analysis for %s (solved for %s)", label, solved),
    .block_lines(c(
      sizes,
      yield,
      list(
        power = power,
        effect = effect,
        detectable = if (length(x$detectable) == 2L) {
          found <- x$detectable[!is.na(x$detectable)]
          paste(
            sprintf("%s to %s", names(found), .fmt_prob(found, "%.4g")),
            collapse = ", "
          )
        },
        assumptions = .power_assumptions(x)
      )
    ))
  )
}
