#' Sampling precision for a mean
#'
#' Computes the standard error, margin of error and coefficient of
#' variation of an estimated population mean for a given sample size.
#' [n_mean()] computes the sample size for a precision target.
#'
#' @param var For the default method, the population variance \eqn{S^2}.
#'   Give exactly one of `var` and `sd`. For a `svyplan_n` object, a sample
#'   size result from [n_mean()], whose inputs are reused.
#' @param ... For a `svyplan_n` object, arguments of the default method that
#'   replace the stored values. An unused argument is an error.
#' @param solution For a fit, the solution assessed, `"integer"` (default),
#'   the design in whole units, or `"continuous"`, the sizes before the
#'   whole-unit requirement. Not with a size given in `...`.
#' @param sd Population standard deviation, an alternative to `var`.
#' @param n Sample size in sampled units, gross of response and
#'   eligibility. With a finite `N`, `n` must not exceed `N`.
#' @param mean Population mean, used for `cv` and `rmoe`. It can be zero, and
#'   `cv` and `rmoe` are then `NA`.
#' @param cv Target coefficient of variation, given instead of `mean` to solve
#'   for the smallest mean estimated with that coefficient of variation.
#'   Give at most one of `mean`, `cv` and `rmoe`.
#' @param rmoe Target margin of error relative to the mean, `moe / abs(mean)`,
#'   given instead of `mean` to solve for the smallest mean estimated with
#'   that relative margin. Give at most one of `mean`, `cv` and `rmoe`.
#' @param alpha Significance level, default 0.05.
#' @param N Population size, in sampled units. `Inf` (default) applies no
#'   finite population correction.
#' @param deff Design effect, a positive number. A value below 1 is valid,
#'   for example for a stratified design with Neyman allocation. A
#'   published DEFT is squared first. [varcomp()] converts a published
#'   DEFT and removes the weighting loss of the published survey.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\].
#'   Default 1. See the nonresponse section of [svyplan-package] for what
#'   the rate counts.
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
#' @return A `svyplan_prec` object with `type = "mean"`:
#' \describe{
#'   \item{`se`}{Standard error of the estimated mean.}
#'   \item{`moe`}{Margin of error, `q * se`, with `q` defined in Details.
#'     The interval is symmetric, with limits `mean - moe` and `mean + moe`.}
#'   \item{`cv`}{Coefficient of variation, `se / abs(mean)`. `NA` when `mean`
#'     is not given or is zero.}
#'   \item{`rmoe`}{Margin of error relative to the mean, `moe / abs(mean)`,
#'     `NA` when `cv` is.}
#'   \item{`solved`}{`"mean"` when the mean was solved for, absent otherwise.
#'     The solved value is in `params$mean`, and an `rmoe` target in
#'     `params$rmoe`.}
#'   \item{`params`}{The validated inputs, including `mean` when given or
#'     solved for, and `eligibility_rate` and `eligible_per_unit` when they
#'     differ from 1. The dispersion is stored as `var`, also when `sd` was
#'     given. [predict()], [confint()] and [n_mean()] read the design from
#'     `params`.}
#' }
#'
#' No value is rounded, so the continuous `n` of an [n_mean()] result
#' reproduces its `se`, `moe`, `cv` and `rmoe`. For a result `res` of
#' [n_mean()], `prec_mean(res)` gives the precision of the whole sample to
#' field, `res$n`.
#'
#' @details
#' Let \eqn{n_\mathrm{net}}{n_net} be the net size
#' `n * resp_rate * eligibility_rate * eligible_per_unit` and
#' \eqn{N_\mathrm{elig}}{N_elig} the eligible population
#' `N * eligibility_rate * eligible_per_unit`. The standard error is
#'
#' \deqn{se = \sqrt{\frac{deff\,S^2}{n_\mathrm{net}}\Big(1 - \frac{n_\mathrm{net}}{N_\mathrm{elig}}\Big)},}{se = sqrt(deff S^2 / n_net * (1 - n_net / N_elig)),}
#'
#' and the margin of error is `q * se`, with `q` the quantile
#' `qnorm(1 - alpha / 2)`, or `qt(1 - alpha / 2, df)` with `df`. `df`
#' changes the margin of error, not the standard error or the coefficient
#' of variation.
#'
#' With `cv` or `rmoe` in place of `mean`, the function returns the smallest
#' absolute mean that the design estimates with that precision,
#' `se / cv` or `moe / rmoe`. The standard error of a mean does not depend
#' on the mean, so only its magnitude is determined, and the positive value
#' is returned. At a census, \eqn{n_\mathrm{net} = N_\mathrm{elig}}{n_net = N_elig},
#' the standard error is zero and `mean` is required. [prec_prop()] solves
#' the same question for a proportion.
#'
#' ## Precision of a total
#'
#' The total \eqn{\hat Y = N \bar y}{Yhat = N ybar} has
#' \eqn{SE(\hat Y) = N \times SE(\bar y)}{SE(Yhat) = N * SE(ybar)} and
#' \eqn{MOE(\hat Y) = N \times MOE(\bar y)}{MOE(Yhat) = N * MOE(ybar)}, and
#' the same coefficient of variation as the mean. Multiply `se` and `moe`
#' of the result by \eqn{N} for the total. This holds when every unit of
#' `N` is eligible, or when the number of eligible units is known and
#' replaces \eqn{N}. [n_mean()] gives the inputs for the other cases.
#'
#' @family sample size and precision functions
#' @seealso [n_mean()] for the sample size for a target, [prec_prop()] for
#'   a proportion, [prec_multi()] for several indicators or for one
#'   indicator in several domains, [prec_alloc()] for a stratified
#'   allocation as a whole and by domain.
#'
#' @examples
#' # Precision of a mean of 50 from 400 units
#' res <- prec_mean(var = 100, n = 400, mean = 50)
#' res
#' res$moe
#'
#' # Without mean, cv and rmoe are NA
#' prec_mean(var = 100, n = 400)
#'
#' # Smallest mean that 400 units estimate with a 5 percent cv
#' prec_mean(var = 100, n = 400, cv = 0.05)$params$mean
#'
#' # Smallest mean that 400 units estimate within 10 percent of itself
#' prec_mean(var = 100, n = 400, rmoe = 0.10)$params$mean
#'
#' # Round trip from n_mean(), at the whole sample to field and at the
#' # continuous solution
#' fit <- n_mean(var = 100, moe = 2)
#' prec_mean(fit)
#' prec_mean(fit, solution = "continuous")
#'
#' # Precision of a total over N = 10000 units
#' N <- 10000
#' p <- prec_mean(var = 2500, n = 400, mean = 300, N = N)
#' p$moe * N
#' p$se * N
#' p$cv
#'
#' # The same households measured on about 2.6 women each
#' prec_mean(var = 16, n = 400, deff = 1.8, resp_rate = 0.9,
#'           eligible_per_unit = 2.6)
#' @export
prec_mean <- function(var = NULL, ...) {
  if (!is.null(var)) {
    .res <- .dispatch_plan(var, "var", prec_mean.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("prec_mean")
}

#' @rdname prec_mean
#' @export
prec_mean.default <- function(
  var = NULL,
  n,
  ...,
  sd = NULL,
  mean = NULL,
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
  .refuse_alloc_object(var, "prec_mean", "mean")
  .plan <- .merge_plan_args(
    plan,
    prec_mean.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(prec_mean.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  .require_args("n")
  var <- .resolve_var(var, sd, mean, "prec_prop")
  check_scalar(var, "var")
  check_scalar(n, "n")
  check_alpha(alpha)
  check_population_size(N)
  check_deff(deff)
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  .check_gross_n(n, N)
  N_elig <- check_eligible_population(N, eligible_per_unit, eligibility_rate)
  rate <- resp_rate * eligibility_rate * eligible_per_unit
  if (sum(!vapply(list(mean, cv, rmoe), is.null, logical(1L))) > 1L) {
    stop("specify at most one of 'mean', 'cv' or 'rmoe'", call. = FALSE)
  }
  if (!is.null(mean)) {
    check_mu(mean, zero_ok = TRUE)
  }

  if (!is.null(df)) {
    check_df(df)
  }

  solved <- if (!is.null(cv) || !is.null(rmoe)) "mean" else NULL
  if (!is.null(cv)) {
    check_scalar(cv, "cv")
    mean <- .prec_solve_mean(cv, var, n, alpha, N_elig, deff, rate, df)
  } else if (!is.null(rmoe)) {
    check_scalar(rmoe, "rmoe")
    mean <- .prec_solve_mean(
      rmoe,
      var,
      n,
      alpha,
      N_elig,
      deff,
      rate,
      df,
      metric = "rmoe"
    )
  }

  prec <- .prec_engine_mean(var, mean, n, alpha, N_elig, deff, rate, df)
  se <- prec$se
  moe <- prec$moe
  cv_val <- prec$cv

  params <- list(
    var = var,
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

  if (!is.null(mean)) {
    params$mean <- mean
  }
  if (!is.null(rmoe)) {
    params$rmoe <- rmoe
  }

  .new_svyplan_prec(
    se = se,
    moe = moe,
    cv = cv_val,
    type = "mean",
    params = params,
    solved = solved
  )
}

#' @rdname prec_mean
#' @export
prec_mean.svyplan_n <- function(var, ..., solution = "integer") {
  x <- var
  .refuse_solution(!missing(solution) && "n" %in% names(list(...)))
  solution <- .match_solution(solution, several = FALSE)
  if (!"n" %in% names(list(...))) {
    x <- .solution_view(x, solution)
  }
  if (x$type != "mean") {
    stop("prec_mean requires a svyplan_n of type 'mean'", call. = FALSE)
  }
  par <- x$params
  args <- list(
    var = par$var,
    n = x$n,
    mean = par$mean,
    alpha = par$alpha,
    N = par$N,
    deff = par$deff,
    resp_rate = par$resp_rate %||% 1,
    eligibility_rate = par[["eligibility_rate"]] %||% 1,
    eligible_per_unit = par[["eligible_per_unit"]] %||% 1,
    df = par$df
  )
  out <- do.call(
    prec_mean.default,
    .roundtrip_args(args, list(...), prec_mean.default)
  )
  .mark_solution(out, list(...), solution)
}
