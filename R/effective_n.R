#' Effective sample size
#'
#' Computes the size of a simple random sample with the same precision as a
#' planned design, `n * resp_rate * eligibility_rate * eligible_per_unit /
#' deff`. It takes the arguments of [design_effect()].
#'
#' @param x A `svyplan_deff` from [design_effect()], an [n_cluster()] or
#'   [prec_cluster()] result, a [varcomp()] estimate, an [n_alloc()] or
#'   [prec_alloc()] result, or `NULL` (default) to build the design effect
#'   from the component arguments. A result with one indicator, such as that
#'   of [n_prop()] or [prec_mean()], is read with its input `deff`.
#' @param ... Arguments passed to methods. An unused argument is an error.
#'
#' @return A numeric scalar, the effective sample size
#'   `n * resp_rate * eligibility_rate * eligible_per_unit / deff`. It is
#'   not rounded, and it exceeds the net count
#'   `n * resp_rate * eligibility_rate * eligible_per_unit` when the design
#'   effect is below 1, as for a stratification gain.
#'
#' @details
#' The design effect is built as in [design_effect()], from the clustering,
#' weighting, stratification and calibration components given. `n` is the
#' gross size, in issued units. It is read from the length of `weights`,
#' the total of `strata$n` or the total of the plan given as `x`, and must
#' be given otherwise.
#'
#' Response and eligibility reduce `n` before the design effect applies. A
#' design that issues `n` units and analyzes
#' `n * resp_rate * eligibility_rate * eligible_per_unit` of them has the
#' precision of that count divided by `deff` in simple random sampling. The
#' allocation and precision functions plan on this identity. The `.n_eff`
#' column of an [n_alloc()] table applies it in each stratum, with the
#' design effect of that stratum. `effective_n()` of the allocation applies
#' it to the whole sample, with the variance ratio of the allocation from
#' [design_effect()], so it is not the sum of that column. A plan given as
#' `x` supplies its response and eligibility rates. With a bare `n` that is
#' not net of response, `resp_rate` must be given.
#'
#' A `take` given as a component is the take that responds, so `resp_rate`
#' reduces `n` and not `take`. A cluster plan reduces its own take. At
#' `resp_rate = 0.8`, a [prec_cluster()] plan of 20 units per PSU has the
#' clustering factor `1 + icc * 15`, from the 16 units expected to respond,
#' and `take = 20` as a component gives `1 + icc * 19`. `take = 16` gives
#' the factor of the plan.
#'
#' The design effect is a planning quantity without finite population
#' correction, and for an [n_alloc()] result the effective size is on the
#' same scale. It counts the simple random draws with the same precision
#' under the planning model, not the count implied by the variance of
#' [prec_alloc()] when the sampling fractions are large. For a joint design
#' from [n_alloc_joint()], [prec_alloc_joint()] gives the precision of each
#' measure.
#'
#' `effective_n()` is a planning tool. For collected data,
#' `survey::svymean(..., deff = TRUE)` computes the design effect from the
#' weights, strata and clusters.
#'
#' @family design input functions
#' @seealso [design_effect()] for the design effect and its components.
#'
#' @examples
#' # 1200 households in clusters of 25, homogeneity 0.05
#' effective_n(n = 1200, icc = 0.05, take = 25)
#'
#' # The same design with an expected calibration gain
#' effective_n(n = 1200, icc = 0.05, take = 25, aux_r2 = 0.25)
#'
#' # From a design effect already built
#' effective_n(design_effect(icc = 0.05, take = 25), n = 1200)
#'
#' # From planned weights, where n is the number of weights
#' effective_n(weights = rep(c(1, 4), c(300, 100)))
#'
#' # From a planned allocation
#' effective_n(strata = data.frame(N = c(50000, 120000), n = c(600, 400)))
#'
#' # From an optimized cluster plan
#' effective_n(n_cluster(stage_cost = c(500, 50), icc = 0.05, cv = 0.05,
#'                       unit_relvar = (1 - 0.3) / 0.3))
#'
#' @name effective_n
#' @export
effective_n <- function(x = NULL, ...) {
  # See design_effect(): dispatch must not fall through to the first ...
  # element when no object is supplied.
  if (missing(x) || is.null(x)) {
    return(effective_n.default(NULL, ...))
  }
  UseMethod("effective_n")
}

#' @describeIn effective_n Builds the design effect from planning
#'   components.
#'
#' @param n Gross planned sample size, in issued units. Required unless it
#'   is read from `weights`, `strata$n` or `x`.
#' @param deff Design effect applied directly, instead of one built from
#'   components. A published DEFT is squared first. [varcomp()] converts a
#'   published DEFT and removes the weighting loss of the published survey.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\].
#'   Default 1. It reduces `n` to the units expected to be analyzed before
#'   the design effect applies. With a plan as `x`, the rate of the plan
#'   applies unless `resp_rate` is given. A given rate recomputes the plan
#'   at that rate, including the take that responds and the clustering
#'   factor. On an allocation or a cluster plan, it is the rate of the
#'   ultimate units, one value or one per stratum, and the PSU and SSU rates
#'   of the plan are kept. See the nonresponse section of [svyplan-package]
#'   for what the rate counts.
#' @param eligibility_rate Proportion of issued units in scope, in
#'   (0, 1\]. Default 1. It reduces `n` with `resp_rate`. With a plan as
#'   `x`, the value of the plan applies unless `eligibility_rate` is given.
#'   A given value recomputes the plan, and on an allocation the population
#'   weights and the population variance with it.
#' @param eligible_per_unit Average number of eligible units per issued
#'   unit, a positive number, default 1, for the default, `svyplan_deff` and
#'   `svyplan_varcomp` methods. It can exceed 1, as adults per household. A
#'   plan given as `x` uses its own value.
#' @param solution For an [n_cluster()] or [n_alloc()] result, the solution
#'   read, `"integer"` (default) or `"continuous"`, its total and design
#'   effect. A given `n` reads the continuous allocation.
#' @param icc,take,var_ratio,weights,strata,aux_r2 Design components, with
#'   the same meaning as in [design_effect()]. `aux_r2` must not be given
#'   with `deff`, which already includes any calibration gain.
#'
#' @export
effective_n.default <- function(
  x = NULL,
  ...,
  n = NULL,
  deff = NULL,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  icc = NULL,
  take = NULL,
  var_ratio = 1,
  weights = NULL,
  strata = NULL,
  aux_r2 = NULL
) {
  .check_unused_dots(...)
  if (!is.null(x)) {
    stop(
      "'x' must be a svyplan result or NULL. Pass planning components by name (n, deff, icc, take, weights, strata)",
      call. = FALSE
    )
  }
  if (!is.null(deff)) {
    if (
      !is.null(icc) ||
        !is.null(take) ||
        !is.null(weights) ||
        !is.null(strata) ||
        !is.null(aux_r2)
    ) {
      stop(
        "supply either 'deff' or the design components it would be built from",
        call. = FALSE
      )
    }
    check_deff(as.double(deff))
    value <- as.double(deff)
  } else {
    value <- as.double(design_effect(
      icc = icc,
      take = take,
      var_ratio = var_ratio,
      weights = weights,
      strata = strata,
      aux_r2 = aux_r2
    ))
  }
  .effective_n(
    .effective_n_size(n, weights, strata),
    value,
    resp_rate,
    eligibility_rate = eligibility_rate,
    eligible_per_unit = eligible_per_unit
  )
}

#' @describeIn effective_n Applies a design effect built by
#'   [design_effect()].
#' @export
effective_n.svyplan_deff <- function(
  x,
  ...,
  n = NULL,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1
) {
  .check_unused_dots(...)
  .effective_n(
    .effective_n_size(n, NULL, NULL),
    as.double(x),
    resp_rate,
    eligibility_rate = eligibility_rate,
    eligible_per_unit = eligible_per_unit
  )
}

#' @describeIn effective_n Uses the total and the design of an
#'   [n_cluster()] or [prec_cluster()] result. The response rate of every
#'   stage and `eligible_per_unit` reduce the total, so the result counts
#'   eligible respondents, as `cv` does.
#' @export
effective_n.svyplan_cluster <- function(
  x,
  ...,
  n = NULL,
  resp_rate = NULL,
  eligibility_rate = NULL,
  weights = NULL,
  strata = NULL,
  aux_r2 = NULL,
  solution = "integer"
) {
  .check_unused_dots(...)
  .refuse_solution(!missing(solution) && !is.null(n))
  solution <- .match_solution(solution, several = FALSE)
  x <- .effective_n_rated(x, resp_rate, eligibility_rate)
  deff <- design_effect(
    x,
    weights = weights,
    strata = strata,
    aux_r2 = aux_r2,
    solution = solution
  )
  .effective_n(
    n %||%
      prod(as.numeric(.cluster_design_n(x, identical(solution, "continuous")))),
    as.double(deff),
    .effective_n_resp(x),
    check_rate = FALSE
  )
}

#' @describeIn effective_n Uses the total and the design of a
#'   [prec_cluster()] result, or the stratum counts of a [prec_alloc()]
#'   result as for an allocation. On an [n_alloc()] fit, `prec_alloc(x)`
#'   assesses the integer solution, its whole counts and whole takes. The
#'   other `svyplan_prec` types are read as the sizing results.
#' @export
effective_n.svyplan_prec <- function(
  x,
  ...,
  n = NULL,
  resp_rate = NULL,
  eligibility_rate = NULL,
  weights = NULL,
  strata = NULL,
  aux_r2 = NULL
) {
  .check_unused_dots(...)
  if (x$type %in% c("alloc", "alloc_joint")) {
    .deff_no_strata(strata)
    return(.effective_n_alloc(
      x,
      n,
      resp_rate,
      eligibility_rate,
      weights,
      aux_r2
    ))
  }
  if (!identical(x$type, "cluster")) {
    .refuse_components(weights, strata, aux_r2)
    return(.effective_n_input(x, n, resp_rate, eligibility_rate))
  }
  x <- .effective_n_rated(x, resp_rate, eligibility_rate)
  deff <- design_effect(x, weights = weights, strata = strata, aux_r2 = aux_r2)
  .effective_n(
    n %||% prod(x$params$n),
    as.double(deff),
    .effective_n_resp(x),
    check_rate = FALSE
  )
}

#' @describeIn effective_n Uses the design of a [varcomp()] estimate. `n`
#'   and the stage takes are design choices and are required.
#' @export
effective_n.svyplan_varcomp <- function(
  x,
  ...,
  n = NULL,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  take = NULL,
  weights = NULL,
  strata = NULL,
  aux_r2 = NULL
) {
  .check_unused_dots(...)
  deff <- design_effect(
    x,
    take = take,
    weights = weights,
    strata = strata,
    aux_r2 = aux_r2
  )
  .effective_n(
    .effective_n_size(n, weights, strata),
    as.double(deff),
    resp_rate,
    eligibility_rate = eligibility_rate,
    eligible_per_unit = eligible_per_unit
  )
}

#' @describeIn effective_n Uses the total and the design of an [n_alloc()]
#'   result, and divides by the variance ratio of the allocation. The frame
#'   requires `mean` with `N` and `sd`, because without the stratum means
#'   the population variance of that ratio is not identified. The response,
#'   eligibility and PSU response rates of each stratum, from the arguments
#'   or the frame, reduce the count of that stratum, so the result is the
#'   population variance over the variance of the plan without finite
#'   population correction. It reads the whole stratum counts and, on a cluster frame, the
#'   whole takes, as `print()` does, and the continuous allocation with
#'   `solution = "continuous"`. A scalar `n` rescales
#'   the continuous allocation and keeps its stratum shares.
#' @export
effective_n.svyplan_alloc <- function(
  x,
  ...,
  n = NULL,
  resp_rate = NULL,
  eligibility_rate = NULL,
  weights = NULL,
  aux_r2 = NULL,
  solution = "integer"
) {
  .check_unused_dots(...)
  .refuse_solution(!missing(solution) && !is.null(n))
  solution <- .match_solution(solution, several = FALSE)
  if (!is.null(n)) {
    solution <- "continuous"
  }
  x <- .alloc_design(x, solution)
  .effective_n_alloc(
    x,
    n,
    resp_rate,
    eligibility_rate,
    weights,
    aux_r2,
    solution = solution
  )
}

#' @describeIn effective_n Uses the size, the rates and the input `deff` of
#'   the result, per occasion for [n_change()] and [n_pooled()]. An
#'   [n_multi()] result is an error, since each indicator has its own.
#' @export
effective_n.svyplan_n <- function(
  x,
  ...,
  n = NULL,
  resp_rate = NULL,
  eligibility_rate = NULL,
  weights = NULL,
  aux_r2 = NULL
) {
  .check_unused_dots(...)
  .refuse_components(weights, NULL, aux_r2)
  .effective_n_input(x, n, resp_rate, eligibility_rate)
}

#' Effective size of a result whose design effect is an input
#' @keywords internal
#' @noRd
.effective_n_input <- function(x, n, resp_rate, eligibility_rate) {
  p <- x$params
  deff <- .input_deff(x)
  resp_rate <- resp_rate %||% p[["resp_rate"]] %||% 1
  eligibility_rate <- eligibility_rate %||% p[["eligibility_rate"]] %||% 1
  size <- n %||% x[["n"]] %||% p[["n"]]
  vapply(
    size,
    .effective_n,
    numeric(1),
    deff = deff,
    resp_rate = resp_rate,
    eligibility_rate = eligibility_rate,
    eligible_per_unit = p[["eligible_per_unit"]] %||% 1
  )
}

#' Effective size of a one-measure allocation, stratum rates kept apart
#'
#' Averaging the rates before the ratio does not give this unless every stratum
#' has the same rate.
#' @keywords internal
#' @noRd
.effective_n_alloc <- function(
  x,
  n,
  resp_rate,
  eligibility_rate,
  weights,
  aux_r2 = NULL,
  solution = "integer"
) {
  if (identical(x$type, "alloc_joint") || !is.null(x$params$measures)) {
    .deff_alloc(x, weights, aux_r2 = aux_r2)
  }
  x <- .effective_n_rated(x, resp_rate, eligibility_rate)
  deff <- .deff_alloc(x, weights, aux_r2 = aux_r2, solution = solution)
  rate_h <- .alloc_summary_response_rates(x)$combined
  n_h <- x$detail[["n"]] %||% x$detail$.n
  total <- x[["n"]] %||% sum(n_h)
  .effective_n(
    n %||% total,
    as.double(deff),
    sum(n_h * rate_h) / sum(n_h),
    check_rate = FALSE
  )
}

#' The plan with overridden rates in place of its own
#'
#' `resp_rate` is the ultimate-unit rate. PSU and SSU response stay the plan's.
#' @keywords internal
#' @noRd
.effective_n_rated <- function(x, resp_rate = NULL, eligibility_rate = NULL) {
  alloc <- isTRUE(x$type %in% c("alloc", "alloc_joint"))
  frame <- x$params[["frame"]]
  if (!is.null(resp_rate)) {
    if (!alloc) {
      stages <- x[["stages"]] %||% x$params[["stages"]] %||% 2L
      if (length(resp_rate) == 1L) {
        check_resp_rate(resp_rate, "resp_rate")
        cur <- x$params[["resp_rate"]] %||% rep(1, stages)
        if (length(cur) != stages) {
          cur <- rep(1, stages)
        }
        cur[stages] <- resp_rate
        x$params[["resp_rate"]] <- cur
      } else {
        x$params[["resp_rate"]] <- .expand_stage_resp_rate(
          resp_rate,
          stages,
          names(x[["n"]] %||% x$params[["n"]])
        )
      }
    } else {
      x$params[["resp_rate"]] <- resp_rate
      if (is.data.frame(frame)) frame[["resp_rate"]] <- NULL
    }
  }
  if (!is.null(eligibility_rate)) {
    if (!alloc) {
      check_resp_rate(eligibility_rate, "eligibility_rate")
    }
    x$params[["eligibility_rate"]] <- eligibility_rate
    if (is.data.frame(frame)) frame[["eligibility_rate"]] <- NULL
  }
  if (is.data.frame(frame)) {
    x$params[["frame"]] <- frame
  }
  if (
    alloc &&
      !is.null(eligibility_rate) &&
      is.data.frame(frame) &&
      !is.null(frame[["p"]]) &&
      is.null(frame[["sd"]]) &&
      is.null(frame[["var"]])
  ) {
    rates <- .alloc_summary_response_rates(x)
    x$detail$sd <- .alloc_sd_from_p(
      .alloc_check_p(frame$p),
      x$detail$N,
      rates$eligibility,
      frame,
      x$params[["fpc"]],
      .one_eligible_unit(x$detail$N, rates$per_unit, x$params[["fpc"]])
    )
  }
  x
}

#' Net a validated sample size down for response, then divide by a design
#' effect
#' @keywords internal
#' @noRd
.effective_n <- function(
  n,
  deff,
  resp_rate = 1,
  check_rate = TRUE,
  eligibility_rate = 1,
  eligible_per_unit = 1
) {
  check_scalar(n, "n")
  if (check_rate) {
    check_resp_rate(resp_rate)
  }
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  n * resp_rate * eligibility_rate * eligible_per_unit / deff
}

#' Share of a cluster plan's drawn sample that responds and is in scope
#' @keywords internal
#' @noRd
.effective_n_resp <- function(x) {
  # Losses at every stage shrink the same total, so the rates multiply.
  # The eligible rate can exceed 1.
  p <- x$params
  prod(p[["resp_rate"]] %||% 1) *
    (p[["eligible_per_unit"]] %||% 1) *
    (p[["eligibility_rate"]] %||% 1)
}

#' Recover the gross sample size from whichever component supplies it
#' @keywords internal
#' @noRd
.effective_n_size <- function(n, weights, strata) {
  if (!is.null(n)) {
    return(n)
  }
  if (!is.null(weights)) {
    return(length(weights))
  }
  if (is.data.frame(strata) && !is.null(strata[["n"]])) {
    return(sum(strata$n))
  }
  stop(
    "'n' is required. It can only be derived from 'weights', from 'strata$n', or from a plan passed as the first argument",
    call. = FALSE
  )
}
