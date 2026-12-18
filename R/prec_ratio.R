#' Precision of a ratio of two totals at a given sample size
#'
#' Computes the standard error, margin of error and coefficient of variation
#' of a ratio of two population totals at a given sample size.
#'
#' Unlike [prec_mean()], the function has no mode that solves for the level
#' of the estimand, because the relative standard error of a ratio does not
#' depend on `r`.
#'
#' @param r For the default method, the anticipated ratio,
#'   `mean(y) / mean(x)`, negative or positive but not zero. For a
#'   `svyplan_n` object, a sample size result of [n_ratio()].
#' @param n Sample size to evaluate, gross of nonresponse. The responding
#'   sample is `n * resp_rate * eligibility_rate * eligible_per_unit`.
#' @param ... Arguments passed to methods. An unused argument is an error.
#' @param solution For a fit, the solution assessed, `"integer"` (default),
#'   the design in whole units, or `"continuous"`, the sizes before the
#'   whole-unit requirement. Not with a size given in `...`.
#' @param cv_num Coefficient of variation of the numerator variable,
#'   strictly positive.
#' @param cv_den Coefficient of variation of the denominator variable,
#'   strictly positive.
#' @param component_cor Correlation between numerator and denominator across
#'   units, in \eqn{[-1, 1]}.
#' @param alpha Significance level, default 0.05.
#' @param N Population size. `Inf` (default) means no finite population
#'   correction.
#' @param deff Design effect of the ratio estimator (> 0), as defined in
#'   [n_ratio()]. A published DEFT is squared first, and [varcomp()]
#'   removes the weighting loss of the published survey.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\],
#'   1 by default. The nonresponse section of [svyplan-package] defines the
#'   rate.
#' @param eligibility_rate Share of issued units in scope, such as dwellings
#'   found occupied, in (0, 1\]. Default 1. With a finite `N`, the population
#'   in scope is `N * eligibility_rate`. See the nonresponse section of
#'   [svyplan-package].
#' @param eligible_per_unit Eligible units per sampled unit, a positive
#'   number, default 1, such as women aged 15 to 49 per household, and it can
#'   exceed 1. `n` and `N` stay in sampled units, while the precision is
#'   computed on the eligible respondents out of
#'   `N * eligibility_rate * eligible_per_unit` eligible units. Above 1, `deff`
#'   must include the correlation among the eligible units of one sampled
#'   unit, as the section on eligible units in [n_prop()] describes.
#' @param df Degrees of freedom of the variance estimator, switching the
#'   interval quantile from normal to t. `NULL` (default) applies none.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_prec` object with `type = "ratio"` and
#'   `method = "linearization"`:
#' \describe{
#'   \item{`se`}{Standard error of the estimated ratio, on the ratio scale.}
#'   \item{`moe`}{Half-width of the confidence interval, `q * se`.}
#'   \item{`cv`}{Relative standard error, `se / abs(r)`.}
#'   \item{`rmoe`}{Margin of error relative to `r`, `moe / abs(r)`.}
#'   \item{`params`}{The inputs, plus `unit_relvar` and `n`.}
#' }
#'
#' Nothing here is rounded, so passing a continuous `n` back from
#' [n_ratio()] reproduces its `se`, `moe`, `cv` and `rmoe` exactly.
#' The print shows `n` as evaluated, and for a fit it names the solution
#' assessed. For a fit `size`, `prec_ratio(size)` gives the precision of the
#' whole sample to field, and `prec_ratio(size, solution = "continuous")`
#' that of the continuous solution.
#'
#' @details
#'
#' At a gross sample `n`, with
#' `n_net = n * resp_rate * eligibility_rate * eligible_per_unit`,
#' `n_eff = n_net / deff`, and \eqn{N_{elig}}{N_elig} the eligible population,
#' `N * eligibility_rate * eligible_per_unit`,
#'
#' \deqn{SE(\hat{R}) = |R| \sqrt{L_R (1 - n_{net}/N_{elig}) / n_{eff}}}{SE(Rhat) = abs(R) * sqrt(L_R * (1 - n_net/N_elig) / n_eff)}
#'
#' where \eqn{L_R} is the unit relative variance defined in [n_ratio()]. The
#' interval is the symmetric first-order one and is not a Fieller interval.
#' The method omits the bias of the ratio estimator and assumes a
#' denominator far from zero.
#'
#' @family sample size and precision functions
#' @seealso [n_ratio()] for the inverse, [prec_mean()] for a mean,
#'   [prec_cluster()] for a multistage design.
#'
#' @examples
#' # Precision of an issued sample of 1200
#' prec_ratio(r = 420, n = 1200, cv_num = 1.20, cv_den = 0.45,
#'            component_cor = 0.65)
#'
#' # With a design effect and nonresponse
#' prec_ratio(r = 420, n = 1200, cv_num = 1.20, cv_den = 0.45,
#'            component_cor = 0.65, deff = 1.3, resp_rate = 0.85)
#'
#' # Round trip: the continuous size attains the target CV exactly, the whole
#' # sample to field is slightly more precise
#' size <- n_ratio(r = 2, cv_num = 1.1, cv_den = 0.6, component_cor = 0.7,
#'                 cv = 0.05)
#' prec_ratio(size, solution = "continuous")$cv
#' prec_ratio(size)$cv
#'
#' @export
prec_ratio <- function(r = NULL, ...) {
  if (!is.null(r)) {
    .res <- .dispatch_plan(r, "r", prec_ratio.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("prec_ratio")
}

#' @rdname prec_ratio
#' @export
prec_ratio.default <- function(
  r = NULL,
  n = NULL,
  ...,
  cv_num = NULL,
  cv_den = NULL,
  component_cor = NULL,
  alpha = 0.05,
  N = Inf,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  df = NULL,
  plan = NULL
) {
  .refuse_alloc_object(r, "prec_ratio", "ratio")
  .plan <- .merge_plan_args(
    plan,
    prec_ratio.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(prec_ratio.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  .check_ratio_moments(r, cv_num, cv_den, component_cor)
  check_scalar(n, "n")
  check_alpha(alpha)
  check_population_size(N)
  check_deff(deff)
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  check_eligible_population(N, eligible_per_unit, eligibility_rate)
  .check_gross_n(n, N)
  if (!is.null(df)) {
    check_df(df)
  }

  unit_relvar <- .ratio_unit_relvar(r, cv_num, cv_den, component_cor)
  .check_ratio_relvar(
    unit_relvar,
    cv_num,
    cv_den,
    component_cor,
    sizing = FALSE
  )

  yield <- eligibility_rate * eligible_per_unit
  prec <- .prec_engine_ratio(
    r,
    unit_relvar,
    n,
    alpha,
    N * yield,
    deff,
    resp_rate * yield,
    df
  )

  params <- list(
    r = r,
    cv_num = cv_num,
    cv_den = cv_den,
    component_cor = component_cor,
    unit_relvar = unit_relvar,
    n = n,
    alpha = alpha,
    N = N,
    deff = deff,
    resp_rate = resp_rate,
    df = df
  )
  if (eligibility_rate != 1) {
    params$eligibility_rate <- eligibility_rate
  }
  if (eligible_per_unit != 1) {
    params$eligible_per_unit <- eligible_per_unit
  }

  .new_svyplan_prec(
    se = prec$se,
    moe = prec$moe,
    cv = prec$cv,
    type = "ratio",
    method = "linearization",
    params = params
  )
}

#' @rdname prec_ratio
#' @export
prec_ratio.svyplan_n <- function(r, ..., solution = "integer") {
  x <- r
  .refuse_solution(!missing(solution) && "n" %in% names(list(...)))
  solution <- .match_solution(solution, several = FALSE)
  if (!"n" %in% names(list(...))) {
    x <- .solution_view(x, solution)
  }
  if (x$type != "ratio") {
    stop("prec_ratio requires a svyplan_n of type 'ratio'", call. = FALSE)
  }
  par <- x$params
  args <- list(
    r = par$r,
    n = x$n,
    cv_num = par$cv_num,
    cv_den = par$cv_den,
    component_cor = par$component_cor,
    alpha = par$alpha,
    N = par$N,
    deff = par$deff,
    resp_rate = par$resp_rate %||% 1,
    eligibility_rate = par[["eligibility_rate"]] %||% 1,
    eligible_per_unit = par[["eligible_per_unit"]] %||% 1,
    df = par$df
  )
  out <- do.call(
    prec_ratio.default,
    .roundtrip_args(args, list(...), prec_ratio.default)
  )
  .mark_solution(out, list(...), solution)
}
