#' Sample size for a mean
#'
#' Computes the sample size required to estimate a population mean to a
#' target margin of error, relative margin of error or coefficient of
#' variation. [prec_mean()] computes the precision of a given sample size.
#'
#' @param var For the default method, the population variance \eqn{S^2}.
#'   Give exactly one of `var` and `sd`. For a `svyplan_prec` object, a
#'   precision result from [prec_mean()], whose inputs are reused.
#' @param ... For a `svyplan_prec` object, arguments of the default method
#'   that replace the stored values. An unused argument is an error.
#' @param sd Population standard deviation, an alternative to `var`.
#' @param mean Population mean. Required with a `cv` or `rmoe` target, and
#'   then non-zero. With a `moe` target it can be zero, as for a centered
#'   outcome or a net flow, and `cv` and `rmoe` of the result are then `NA`.
#' @param moe Target margin of error, the half-width of the confidence
#'   interval, in the units of the variable. `moe = 50` on an income in
#'   dollars requests a half-width of 50 dollars. Give exactly one of `moe`,
#'   `cv` and `rmoe`.
#' @param cv Target coefficient of variation, `se / abs(mean)`. `cv = 0.05`
#'   requests a standard error of at most 5 percent of the mean, so the
#'   precision scales with the mean. Requires `mean`.
#' @param rmoe Target margin of error relative to the mean,
#'   `moe / abs(mean)`. `rmoe = 0.05` requests a half-width of 5 percent of
#'   the mean, positive also for a negative mean. Requires `mean`.
#' @param alpha Significance level, default 0.05.
#' @param N Population size, in sampled units. `Inf` (default) applies no
#'   finite population correction.
#' @param deff Design effect, a positive number. It multiplies the variance
#'   of simple random sampling of the same size. A value below 1 is valid,
#'   for example for a stratified design with Neyman allocation. A published
#'   DEFT is squared first. [varcomp()] converts a published DEFT and
#'   removes the weighting loss of the published survey, and
#'   [design_effect()] computes a design effect from design inputs.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\].
#'   Default 1. The sample size is divided by `resp_rate`. See the
#'   nonresponse section of [svyplan-package] for what the rate counts and
#'   what the adjustment assumes.
#' @param eligibility_rate Proportion of issued units in scope, such as
#'   dwellings found occupied, in (0, 1\]. Default 1. See the nonresponse
#'   section of [svyplan-package].
#' @param eligible_per_unit Average number of eligible units per sampled
#'   unit, such as women aged 15 to 49 per household, a positive number that
#'   can exceed 1. Default 1. `n` and `N` stay in sampled units. Above 1,
#'   `deff` must include the correlation among the eligible units of one
#'   sampled unit. See the section on eligible units in [n_prop()].
#' @param df Degrees of freedom of the variance estimator of the planned
#'   design, typically sampled PSUs minus strata, as [design_df()] returns
#'   them for a plan. A finite `df` replaces the normal quantile by the t
#'   quantile, which widens the interval. `NULL` (default) treats the
#'   variance as known.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_n` object with `type = "mean"`:
#' \describe{
#'   \item{`n`}{Required sample size, whole and gross. It includes
#'     `deff` and the division by
#'     `resp_rate * eligibility_rate * eligible_per_unit`, so it counts the
#'     units to issue, not the completed interviews. It is
#'     `$continuous$n` rounded up to the whole number of units to field,
#'     and [prec_mean()] at the continuous size reproduces the target. With
#'     a finite `N`, the whole number must not exceed `N`.}
#'   \item{`se`, `moe`, `cv`, `rmoe`}{Precision at that size, as
#'     [prec_mean()] reports it. The interval is symmetric about the mean.
#'     `cv` and `rmoe` are `NA` unless a non-zero `mean` was given.}
#'   \item{`continuous`}{The continuous solution, `n` before rounding and
#'     its `se`, `moe`, `cv` and `rmoe`.}
#'   \item{`params`}{The validated inputs, including the target among
#'     `moe`, `cv` and `rmoe`, `mean` when given, and `eligibility_rate` and
#'     `eligible_per_unit` when they differ from 1. The dispersion is stored
#'     as `var`, also when `sd` was given. [predict()], [confint()] and
#'     [prec_mean()] read the design from `params`.}
#' }
#'
#' @details
#' Let \eqn{N_\mathrm{elig}}{N_elig} be the eligible population
#' `N * eligibility_rate * eligible_per_unit`, and \eqn{q} the quantile
#' `qnorm(1 - alpha / 2)`, or `qt(1 - alpha / 2, df)` with `df`. The net
#' size, in eligible respondents, is
#'
#' - for a `moe` target,
#'   \eqn{n_\mathrm{net} = q^2\,deff\,S^2 / (moe^2 + q^2\,deff\,S^2/N_\mathrm{elig})}{n_net = q^2 deff S^2 / (moe^2 + q^2 deff S^2 / N_elig)},
#'   where an `rmoe` target enters as `moe = rmoe * abs(mean)`;
#' - for a `cv` target, with \eqn{\mu}{mu} the mean and
#'   \eqn{C = S/|\mu|}{C = S / abs(mu)},
#'   \eqn{n_\mathrm{net} = deff\,C^2 / (cv^2 + deff\,C^2/N_\mathrm{elig})}{n_net = deff C^2 / (cv^2 + deff C^2 / N_elig)}.
#'
#' The returned `n` is \eqn{n_\mathrm{net}}{n_net} divided by
#' `resp_rate * eligibility_rate * eligible_per_unit`. Unlike [n_prop()],
#' the variance takes no \eqn{N/(N-1)} adjustment, because \eqn{S^2} is
#' already defined with the divisor \eqn{N - 1}.
#'
#' `deff` enters the denominator as well as the numerator, so it inflates
#' the variance before the finite population correction applies.
#' Multiplying a corrected size by `deff` gives a different size when `N`
#' is finite. With `var = 100`, `moe = 2`, `N = 100` and `deff = 2`, the
#' correct size is 65.76, and the multiplied size is 97.98.
#'
#' ## Sample size for a total
#'
#' The total \eqn{\hat Y = N \bar y}{Yhat = N ybar} has the coefficient of
#' variation of the mean and \eqn{N} times its margin of error. A `cv`
#' target for a total is therefore given to `n_mean()` unchanged, and a
#' margin of error `moe_total` as `moe = moe_total / N`, with `N` also
#' given. See [prec_mean()] for the precision of a total.
#'
#' This holds when every unit of `N` is eligible, or when the number of
#' eligible units is known and replaces `N` in the total. Otherwise, with a
#' proportion \eqn{P} of eligible units, the total is planned with `var`
#' equal to \eqn{P S^2 + P(1 - P)\mu^2}{P S^2 + P (1 - P) mu^2}, `mean` equal
#' to \eqn{P\mu}{P mu} and without `eligibility_rate`. With several eligible
#' units per sampled unit, `var` and `mean` are those of the totals per
#' sampled unit.
#'
#' @references
#' Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley.
#'
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). *Practical Tools for
#' Designing and Weighting Survey Samples*, 2nd ed. Springer.
#'
#' @family sample size and precision functions
#' @seealso [prec_mean()] for the precision of a given size, [n_prop()] for
#'   a proportion, [n_cluster()] for a multistage design, [n_multi()] for
#'   several indicators or for one indicator in several domains.
#'
#' @examples
#' # Margin of error of 2 on a variable of variance 100
#' res <- n_mean(var = 100, moe = 2)
#' res
#' prec_mean(res)
#'
#' # The same target under a design effect of 1.5
#' n_mean(var = 100, moe = 2, deff = 1.5)
#'
#' # Coefficient of variation of 5 percent
#' n_mean(var = 100, mean = 50, cv = 0.05)
#'
#' # Margin of error of 5 percent of the mean
#' n_mean(var = 100, mean = 50, rmoe = 0.05)
#'
#' # Finite population, design effect and response
#' n_mean(var = 100, moe = 2, N = 5000, deff = 1.5, resp_rate = 0.8)
#'
#' # Total income of N = 10000 units to within 500000
#' n_mean(var = 2500, moe = 500000 / 10000, N = 10000)
#'
#' # A cv target is the same for the mean and the total
#' n_mean(var = 2500, mean = 300, cv = 0.05, N = 10000)
#'
#' # Mean age at first birth among women 15 to 49, about 2.6 per household,
#' # sized in households. The design effect is the person-level one.
#' n_mean(var = 16, moe = 0.3, deff = 1.8, resp_rate = 0.9,
#'        eligible_per_unit = 2.6)
#' @export
n_mean <- function(var = NULL, ...) {
  if (!is.null(var)) {
    .refuse_result_as_input(var, "var", "n_mean")
    .res <- .dispatch_plan(var, "var", n_mean.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("n_mean")
}

#' @rdname n_mean
#' @export
n_mean.default <- function(
  var = NULL,
  ...,
  sd = NULL,
  mean = NULL,
  moe = NULL,
  cv = NULL,
  rmoe = NULL,
  alpha = 0.05,
  N = Inf,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  df = NULL,
  plan = NULL
) {
  .check_target_range(moe, cv, rmoe)
  .plan <- .merge_plan_args(plan, n_mean.default, match.call(), environment())
  if (!is.null(.plan)) {
    return(do.call(n_mean.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  var <- .resolve_var(var, sd, mean, "n_prop")
  check_scalar(var, "var")
  check_precision(moe, cv, rmoe)
  check_alpha(alpha)
  check_population_size(N)
  check_deff(deff)
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)

  if (!is.null(cv) && is.null(mean)) {
    stop("'mean' is required when 'cv' is specified", call. = FALSE)
  }
  if (!is.null(mean)) {
    check_mu(mean, zero_ok = TRUE)
    if (!is.null(cv) && mean == 0) {
      stop("'cv' is undefined at 'mean' = 0", call. = FALSE)
    }
  }

  if (!is.null(df)) {
    check_df(df)
  }
  z <- .q_alpha(alpha, df)

  # Normalized once, here, so the formulas below see only 'moe'.
  moe_used <- if (is.null(rmoe)) moe else .moe_from_rmoe(rmoe, mean, "mean")

  # Eligible respondents against the eligible population, as in n_prop().
  N_elig <- check_eligible_population(N, eligible_per_unit, eligibility_rate)
  yield <- eligibility_rate * eligible_per_unit
  if (!is.null(moe_used)) {
    n <- z^2 * deff * var / (moe_used^2 + z^2 * deff * var / N_elig)
  } else {
    CVpop2 <- var / mean^2
    n <- deff * CVpop2 / (cv^2 + deff * CVpop2 / N_elig)
  }

  n <- .census_size(.apply_resp_rate(n, resp_rate * yield), N)
  .check_attainable(n, N, resp_rate, eligibility_rate, eligible_per_unit)
  .check_whole_size(n, function(whole) .check_gross_n(whole, N, whole = TRUE))

  params <- list(
    var = var,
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

  if (!is.null(mean)) {
    params$mean <- mean
  }
  if (!is.null(moe)) {
    params$moe <- moe
  } else if (!is.null(rmoe)) {
    params$rmoe <- rmoe
  } else {
    params$cv <- cv
  }

  .new_svyplan_n(
    n = n,
    type = "mean",
    params = params
  )
}

#' @rdname n_mean
#' @export
n_mean.svyplan_prec <- function(var, ..., moe = NULL, cv = NULL, rmoe = NULL) {
  .check_target_range(moe, cv, rmoe)
  x <- var
  if (x$type != "mean") {
    stop("n_mean requires a svyplan_prec of type 'mean'", call. = FALSE)
  }
  par <- x$params
  if (is.null(moe) && is.null(cv) && is.null(rmoe)) {
    moe <- x$moe
  }
  args <- list(
    var = par$var,
    mean = par$mean,
    rmoe = rmoe,
    moe = moe,
    cv = cv,
    alpha = par$alpha,
    N = par$N,
    deff = par$deff,
    resp_rate = par$resp_rate,
    eligibility_rate = par[["eligibility_rate"]] %||% 1,
    eligible_per_unit = par[["eligible_per_unit"]] %||% 1,
    df = par$df
  )
  do.call(n_mean.default, .roundtrip_args(args, list(...), n_mean.default))
}
