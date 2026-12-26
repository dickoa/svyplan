#' Precision for a change between two occasions
#'
#' Computes the standard error, margin of error and coefficient of
#' variation of the change in a mean, a proportion or a ratio of totals
#' between two occasions of the same population, given the size of each
#' occasion and the overlap of the two samples. This is the inverse of
#' [n_change()].
#'
#' @param var For the default method, the population variance \eqn{S^2} on
#'   each occasion, one value for both or one per occasion. One of `var`,
#'   `sd`, `p` and `r` is given. For a `svyplan_n` object, a result of
#'   [n_change()].
#' @param ... Arguments passed to methods. An unused argument is an error.
#' @param solution For a fit, the solution assessed, `"integer"` (default),
#'   the design in whole units, or `"continuous"`, the sizes before the
#'   whole-unit requirement. Not with a size given in `...`.
#' @param n Sample size, gross units drawn, one size for both occasions or
#'   one per occasion. With two sizes, `overlap` is directional, since it
#'   counts the shared units against the first occasion.
#' @param sd Population standard deviation on each occasion, an alternative
#'   to `var`.
#' @param p The two occasion proportions, `c(p1, p2)`, an alternative to
#'   `var`. The occasion variances are then \eqn{Np(1-p)/(N-1)}, the finite
#'   population variance of [prec_prop()], and the change is
#'   \eqn{p_2 - p_1}, so `change` is an error.
#' @param r The two occasion ratios of totals, `c(r1, r2)`, each
#'   `mean(y) / mean(x)` as in [n_ratio()], an alternative to `var` and `p`.
#'   The change is \eqn{r_2 - r_1}, so `change` is an error. [overlap_model]
#'   gives the variance of a ratio.
#' @param cv_num Coefficient of variation of the numerator variable of the
#'   ratio, one value for both occasions or one per occasion. Used with `r`
#'   only.
#' @param cv_den Coefficient of variation of the denominator variable of
#'   the ratio, one value for both occasions or one per occasion. Used with
#'   `r` only.
#' @param component_cor Correlation between the numerator and the
#'   denominator of the ratio on one unit, in \eqn{[-1, 1]}, one value or
#'   one per occasion. Used with `r` only. It is not `overlap_cor`, the
#'   correlation between occasions.
#' @param change Expected change, \eqn{\mu_2 - \mu_1}, on the `var` scale,
#'   possibly negative. Required only for the relative measures `cv` and
#'   `rmoe`, which are defined against it and are `NA` without it.
#' @param alpha Significance level, default 0.05.
#' @param N Population size, `Inf` (default) for no finite population
#'   correction. One value applies to both occasions. Two different values
#'   are accepted only at `overlap = 0`, where the occasions are independent
#'   and can be different populations, because a positive overlap requires
#'   samples drawn from one population.
#' @param deff Design effect of the change, positive, applied to the
#'   variance of the change and not to either occasion.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\],
#'   1 by default. One rate applies to both occasions. It is the response
#'   of one round, not the attrition of a panel. See the nonresponse section
#'   of [svyplan-package].
#' @param eligibility_rate Share of issued units in scope, in (0, 1\], 1 by
#'   default. It applies to both occasions, and with a finite `N`, the
#'   population in scope is `N * eligibility_rate`.
#' @param eligible_per_unit Eligible units per sampled unit, a positive
#'   number, 1 by default, such as women aged 15 to 49 per household, which
#'   can exceed 1. It applies to both occasions. `n` and `N` stay in sampled
#'   units, and the precision is computed on the eligible respondents out of
#'   `N * eligibility_rate * eligible_per_unit` eligible units. Above 1,
#'   `deff` must include the correlation among the eligible units of one
#'   sampled unit, as the section on eligible units in [n_prop()] describes.
#' @param overlap Fraction of the **responding** sample of the first
#'   occasion that is also in the second, in \eqn{[0, 1]}, measured against
#'   the first occasion as `n12 / n1`, so it cannot exceed `n[2] / n[1]`. `0`
#'   (default) drops the covariance and gives the result of two independent
#'   samples. `1` measures every responding unit of the first occasion again,
#'   a full panel when the occasions have the same size and a subsample of
#'   the second when it is larger. The issued and responding overlaps are
#'   equal at full response only, as [overlap_model] states.
#' @param overlap_cor Correlation between the two occasions among the
#'   overlapping units, in \eqn{[0, 1]}. At the default 0 the covariance
#'   is zero. With independent draws, overlap can still affect the finite
#'   population correction. For proportions the two marginals bound the
#'   correlation. With positive overlap, a value above that bound is an
#'   error. For ratios use the correlation of the linearized variable.
#' @param overlap_draw How the shared units are drawn. `"fixed"` (default)
#'   draws them as a fixed count with the rest of the sample of each
#'   occasion, as in a rotating panel. `"independent"` draws a retained panel
#'   once and, on each occasion, a new sample from the whole frame
#'   independently of it. The two differ only in the finite population
#'   terms, which [overlap_model] gives.
#' @param df Degrees of freedom of the variance estimator of the planned
#'   design, typically the number of sampled PSUs minus the number of
#'   strata, as [design_df()] computes them. It replaces the normal quantile
#'   of the interval with a t quantile. `NULL` (default) applies no
#'   adjustment.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_prec` object with `type = "change"`:
#' \describe{
#'   \item{`se`}{Standard error of the estimated change, computed on the net
#'     sizes `n * resp_rate * eligibility_rate * eligible_per_unit`.}
#'   \item{`moe`}{Margin of error, `q * se`, with `q` the normal quantile
#'     `qnorm(1 - alpha / 2)`, or `qt(1 - alpha / 2, df)` with `df`. The
#'     interval is symmetric about the change, so its limits are
#'     `change - moe` and `change + moe`.}
#'   \item{`cv`}{Standard error relative to the change, `se / abs(change)`.
#'     `NA` when `change` is neither given nor determined by `p`, or is zero.
#'     A change near zero makes it large by definition, a property of the
#'     estimand and not of the design.}
#'   \item{`rmoe`}{Margin of error relative to the change,
#'     `moe / abs(change)`, `NA` exactly when `cv` is.}
#'   \item{`params`}{The validated inputs. The dispersion is always stored as
#'     `var`, a pair, also when `sd` or `p` was given. `p` is also kept on the
#'     proportion scale, and the [n_change()] round trip reads the scale from
#'     it. A ratio keeps `r`, its three moments and the `unit_relvar` of each
#'     occasion, `var` then being the variance of its linearized variable.
#'     `overlap_share` is the variance as a share of the variance of two
#'     independent samples of the same sizes, finite population terms
#'     included.}
#' }
#'
#' For a fit `res` from [n_change()], `prec_change(res)` evaluates the
#' integer solution and `prec_change(res, solution = "continuous")` the
#' continuous sizes.
#'
#' @details
#' The estimand is the net change between occasion estimates. A gross
#' flow, such as the share moving from employment to unemployment, is a
#' proportion among respondents observed on both occasions.
#'
#' Let \eqn{v_1, v_2} be the occasion variances, \eqn{n_1, n_2} the net
#' sizes and \eqn{N_1, N_2} the eligible populations,
#' `N * eligibility_rate * eligible_per_unit`. At zero overlap the
#' occasions are independent and can have different populations.
#'
#' \deqn{V = \frac{v_1}{n_1}\Big(1 - \frac{n_1}{N_1}\Big)
#'         + \frac{v_2}{n_2}\Big(1 - \frac{n_2}{N_2}\Big).}{V = v_1/n_1 (1 - n_1/N_1 ) + v_2/n_2 (1 - n_2/N_2 ).}
#'
#' Two cohorts of one rotation that share no unit are disjoint rather than
#' independent, and their change variance exceeds this one by
#' \eqn{2\rho\sqrt{v_1v_2}/N}{2 rho sqrt(v_1v_2)/N}, which matters only at a
#' large sampling fraction. With positive fixed overlap, the
#' two samples come from one population of size \eqn{N}, giving
#'
#' \deqn{V = \frac{v_1}{n_1} + \frac{v_2}{n_2}
#'       - \frac{2\rho\,\mathrm{overlap}\sqrt{v_1v_2}}{n_2}
#'       - \frac{v_1 + v_2 - 2\rho\sqrt{v_1v_2}}{N}.}{V = v_1/n_1 + v_2/n_2 - (2 rho overlap sqrt(v_1v_2))/n_2
#'       - (v_1 + v_2 - 2 rho sqrt(v_1v_2))/N.}
#'
#' For independent draws, [overlap_model] gives the population term
#' that replaces the last term. With full overlap, equal sizes and
#' unit correlation, the variance is zero if the occasion variances agree.
#'
#' `deff` multiplies the assembled variance. It is the design effect of the
#' change, in general different from the design effect of either occasion.
#' When the same clusters are measured twice, positive correlation
#' between cluster effects can reduce the variance of the change. The
#' design effect of one occasion may then overstate the design effect of
#' the change.
#'
#' `prec_change()` is the inverse of [n_change()]:
#' `res <- n_change(var = 100, moe = 2, overlap = 0.5, overlap_cor = 0.6)`
#' and then `prec_change(res)` gives `moe = 2`.
#'
#' @references
#' Kish, L. (1965). *Survey Sampling*. Wiley. Chapter 12.
#'
#' @family repeated survey functions
#' @seealso [n_change()] for the inverse, [prec_mean()] and [prec_prop()]
#'   for a single occasion, and [power_mean()] and [power_prop()] for the
#'   same overlap in a hypothesis test.
#'
#' @examples
#' # Two independent occasions of 500: the flat two-sample result
#' prec_change(var = 100, n = 500)
#'
#' # A half-overlapping panel, correlated 0.6, gives a smaller margin
#' prec_change(var = 100, n = 500, overlap = 0.5, overlap_cor = 0.6)
#'
#' # A change in a proportion: variances and the change come from p
#' prec_change(p = c(0.30, 0.36), n = 1200, overlap = 0.75, overlap_cor = 0.5)
#'
#' # A change in an unemployment rate, 80 percent of the sample shared
#' prec_change(r = c(0.0615, 0.0646), cv_num = 4.9, cv_den = 0.73,
#'             component_cor = 0.15, n = 16000, overlap = 0.8,
#'             overlap_cor = 0.54)
#'
#' # Relative measures require the change on the var scale
#' prec_change(var = 100, n = 500, change = 5)$cv
#'
#' # Unequal occasions: overlap counts against the first
#' prec_change(var = 100, n = c(800, 400), overlap = 0.5, overlap_cor = 0.6)
#'
#' # Round-trip from n_change
#' res <- n_change(var = 100, moe = 2, overlap = 0.5, overlap_cor = 0.6)
#' prec_change(res)
#' prec_change(res, solution = "continuous")
#'
#' # A small frame, with a retained panel completed by independent new draws
#' prec_change(var = c(100, 164), n = 40, N = 400, overlap = 0.5,
#'             overlap_cor = 0.78, overlap_draw = "independent")
#'
#' @export
prec_change <- function(var = NULL, ...) {
  if (!is.null(var)) {
    .res <- .dispatch_plan(var, "var", prec_change.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("prec_change")
}

#' @rdname prec_change
#' @export
prec_change.default <- function(
  var = NULL,
  n,
  ...,
  sd = NULL,
  p = NULL,
  r = NULL,
  cv_num = NULL,
  cv_den = NULL,
  component_cor = NULL,
  change = NULL,
  alpha = 0.05,
  N = Inf,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  overlap = 0,
  overlap_cor = 0,
  overlap_draw = c("fixed", "independent"),
  df = NULL,
  plan = NULL
) {
  .refuse_alloc_object(var, "prec_change", "change")
  .plan <- .merge_plan_args(
    plan,
    prec_change.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(prec_change.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  .require_args("n")
  check_resp_rate(eligibility_rate, "eligibility_rate")
  N_frame <- unname(.check_power_N(N))
  check_eligible_per_unit(eligible_per_unit)
  check_eligible_population(N_frame, eligible_per_unit, eligibility_rate)
  N_pair <- N_frame * (eligibility_rate * eligible_per_unit)
  inputs <- .change_inputs(
    var,
    sd,
    p,
    change,
    N_pair,
    r,
    cv_num,
    cv_den,
    component_cor
  )
  s <- inputs$scale
  n <- .check_change_n(n)
  check_alpha(alpha)
  check_deff(deff)
  check_resp_rate(resp_rate)
  rate <- resp_rate * eligibility_rate * eligible_per_unit
  check_overlap(overlap)
  check_overlap_cor(overlap_cor)
  overlap_draw <- match.arg(overlap_draw)
  .check_overlap_N(overlap, N_frame)
  .check_overlap_n(overlap, n = n)
  .check_bernoulli_cor(inputs$p, overlap_cor, overlap)
  .check_gross_n(
    if (length(n) == 1L) c(n, n) else n,
    N_frame,
    label = c("occasion 1", "occasion 2")
  )
  if (!is.null(df)) {
    check_df(df)
  }

  prec <- .prec_engine_change(
    n,
    inputs$var_pair,
    inputs$change,
    N_pair,
    deff,
    rate,
    overlap,
    overlap_cor,
    overlap_draw,
    alpha,
    df
  )

  params <- list(
    var = inputs$var_stored,
    n = n,
    alpha = alpha,
    N = N,
    deff = deff,
    resp_rate = resp_rate,
    overlap = overlap,
    overlap_cor = overlap_cor,
    overlap_draw = overlap_draw,
    df = df
  )
  if (eligibility_rate != 1) {
    params$eligibility_rate <- eligibility_rate
  }
  if (eligible_per_unit != 1) {
    params$eligible_per_unit <- eligible_per_unit
  }
  if (!is.null(inputs$p)) {
    params$p <- inputs$p
  }
  params <- .add_ratio_params(params, inputs$ratio)
  if (!is.null(inputs$change)) {
    params$change <- inputs$change_stored
  }
  params$overlap_share <- .change_overlap_share(
    prec,
    n,
    inputs,
    N_pair,
    deff,
    rate,
    overlap_draw,
    alpha,
    df
  )

  .new_svyplan_prec(
    se = prec$se * s,
    moe = prec$moe * s,
    cv = prec$cv,
    type = "change",
    params = params
  )
}

#' @rdname prec_change
#' @export
prec_change.svyplan_n <- function(var, ..., solution = "integer") {
  x <- var
  .refuse_solution(!missing(solution) && "n" %in% names(list(...)))
  solution <- .match_solution(solution, several = FALSE)
  if (!"n" %in% names(list(...))) {
    x <- .solution_view(x, solution)
  }
  if (x$type != "change") {
    stop("prec_change requires a svyplan_n of type 'change'", call. = FALSE)
  }
  par <- x$params
  args <- c(
    .repeated_scale_args(par, "change"),
    list(
      n = x$n,
      alpha = par$alpha,
      N = par$N,
      deff = par$deff,
      resp_rate = par$resp_rate %||% 1,
      eligibility_rate = par[["eligibility_rate"]] %||% 1,
      eligible_per_unit = par[["eligible_per_unit"]] %||% 1,
      overlap = par$overlap,
      overlap_cor = par$overlap_cor,
      overlap_draw = par$overlap_draw,
      df = par$df
    )
  )
  out <- do.call(
    prec_change.default,
    .roundtrip_args(args, list(...), prec_change.default)
  )
  .mark_solution(out, list(...), solution)
}
