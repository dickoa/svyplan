#' Sampling precision for a proportion
#'
#' Computes the standard error, margin of error and coefficient of
#' variation of an estimated proportion for a given sample size, or the
#' smallest proportion that the sample size estimates to a target
#' precision. [n_prop()] computes the sample size for a target.
#'
#' @param p For the default method, the expected proportion, in (0, 1).
#'   With `p = NULL`, give `cv` or `rmoe` to solve for the proportion. For a
#'   `svyplan_n` object, a sample size result from [n_prop()], whose inputs
#'   are reused.
#' @param ... For a `svyplan_n` object, arguments of the default method
#'   that replace the stored values. An unused argument is an error.
#' @param solution For a fit, the solution assessed, `"integer"` (default),
#'   the design in whole units, or `"continuous"`, the sizes before the
#'   whole-unit requirement. Not with a size given in `...`.
#' @param n Sample size in sampled units, gross of response and
#'   eligibility. With a finite `N`, `n` must not exceed `N`.
#' @param cv Target coefficient of variation, given instead of `p` to solve
#'   for the smallest proportion estimated with that coefficient of
#'   variation. Give exactly one of `p`, `cv` and `rmoe`.
#' @param rmoe Target margin of error relative to the proportion, `moe / p`,
#'   given instead of `p` to solve for the smallest proportion estimated
#'   with that relative half-width. The solution depends on `method`. Give
#'   exactly one of `p`, `cv` and `rmoe`.
#' @param alpha Significance level, default 0.05. `alpha = 2 * pnorm(-2)`
#'   gives the multiplier of 2 that the DHS and MICS manuals use in place
#'   of 1.96.
#' @param N Population size, in sampled units. `Inf` (default) applies no
#'   finite population correction.
#' @param deff Design effect, a positive number. A value below 1 is valid,
#'   for example for a stratified design with Neyman allocation. A
#'   published DEFT is squared first. [varcomp()] converts a published
#'   DEFT and removes the weighting loss of the published survey.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\].
#'   Default 1. The net sample is
#'   `n * resp_rate * eligibility_rate * eligible_per_unit`. See the
#'   nonresponse section of [svyplan-package] for what the rate counts.
#' @param eligibility_rate Proportion of issued units in scope, such as
#'   dwellings found occupied, in (0, 1\]. Default 1. With a finite `N`, the
#'   population in scope is `N * eligibility_rate`. See the nonresponse
#'   section of [svyplan-package].
#' @param eligible_per_unit Average number of eligible units per sampled
#'   unit, a positive number, default 1. `n` and `N` stay in sampled units.
#'   With a finite `N`, `N * eligibility_rate * eligible_per_unit` must
#'   exceed 1. See [n_prop()].
#' @param method Confidence interval method, `"wald"` (default),
#'   `"wilson"`, `"logodds"` or `"beta"` (Korn-Graubard). See [n_prop()]
#'   for the methods and how to choose.
#' @param df Degrees of freedom of the variance estimator, typically
#'   sampled PSUs minus strata, as [design_df()] returns them. A finite `df`
#'   replaces the normal quantile by the t quantile under every method.
#'   `NULL` (default) treats the variance as known. See [n_prop()].
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_prec` object with `type = "proportion"`:
#' \describe{
#'   \item{`se`}{Standard error of the estimate, computed on the net sample
#'     `n * resp_rate * eligibility_rate * eligible_per_unit`. At a given
#'     `p`, it does not depend on `method`.}
#'   \item{`moe`}{Half the length of the interval of the chosen method. It
#'     equals `q * se` under `"wald"` only, with `q` defined in [n_prop()].
#'     Where [confint()] truncates a Wald interval at 0 or 1, `moe` exceeds
#'     half the reported width. The three other intervals can be asymmetric
#'     about `p`, so `p - moe` and `p + moe` are not their limits in general.
#'     [confint()] returns the limits.}
#'   \item{`cv`}{Coefficient of variation, `se / p`. At a given `p`, it does
#'     not depend on `method`.}
#'   \item{`rmoe`}{Margin of error relative to the proportion, `moe / p`.
#'     It depends on `method`.}
#'   \item{`method`}{The interval method used.}
#'   \item{`expected_cases`}{Expected number of positive respondents,
#'     `n * resp_rate * eligibility_rate * eligible_per_unit * p`, the
#'     count that the `min_cases` constraint of [n_prop()] uses.}
#'   \item{`solved`}{`"p"` when the proportion was solved for, absent
#'     otherwise. The solved value is `params$p`.}
#'   \item{`params`}{The validated inputs: `p`, `n`, `alpha`, `N`, `deff`,
#'     `resp_rate`, `df`, `eligibility_rate` and `eligible_per_unit` when
#'     not 1, and `rmoe` when the proportion was solved from it.
#'     [predict()], [confint()] and [n_prop()] read the design from them.}
#' }
#'
#' `prec_prop()` does not round `n`, so the continuous `n` of an
#' [n_prop()] result reproduces its `se`, `moe`, `cv` and `rmoe` exactly.
#' For a result `res`, the whole sample to field is `ceiling(res$n)`, and
#' `prec_prop(res, n = ceiling(res$n))` gives its precision.
#'
#' @details
#' The variance is
#' `se^2 = deff * p * (1 - p) * fpc / n_net`, where
#' `n_net = n * resp_rate * eligibility_rate * eligible_per_unit` is the
#' expected number of eligible respondents,
#' `N_elig = N * eligibility_rate * eligible_per_unit` the eligible
#' population, and `fpc = (N_elig - n_net) / (N_elig - 1)` the correction of
#' Cochran (1977, Ch. 3) for a proportion. Equivalently,
#' `se^2 = p * (1 - p) / n_eff` with the effective sample size
#' `n_eff = n_net / (deff * fpc)`. The four methods use this variance and
#' differ only in the interval built around it, so all four respond to
#' `deff` and `N`. The margin of error is zero under all four when
#' `n_net = N_elig`. Issuing the whole frame with incomplete response
#' gives a positive variance.
#'
#' For a fixed design, the choice of method can change the assessed
#' precision substantially when the expected counts are small or `p` is
#' near 0 or 1.
#'
#' On a `svyplan_n` object, `prec_prop()` reuses the stored inputs. An
#' argument of the default method passed through `...` replaces the stored
#' value. With a different `method`, the stored sample size is evaluated
#' under the new method, so the round trip is not exact.
#'
#' ## The four precision quantities
#'
#' svyplan reports precision in four quantities. Two describe the sampling
#' variance of the estimator and two the interval around it, each in the
#' units of the estimate or relative to it.
#'
#' |            | Absolute | Relative |
#' |------------|----------|----------|
#' | Sampling   | `se`     | `cv`     |
#' | Interval   | `moe`    | `rmoe`   |
#'
#' At a given `p` and `n`, `se` and `cv` depend on neither `alpha` nor
#' `method`. `moe` and `rmoe` depend on both, through the confidence level and the construction of
#' the interval. `rmoe = q * cv` holds under `"wald"` only, where `q` is
#' the interval quantile, normal by default and t with `df`. Under the
#' three other methods, a relative margin of error computed as `q * cv`
#' overstates the precision, by 4 to 10 percent at `p = 0.02`, `n = 900`
#' and `deff = 2`. [n_prop()] accepts `moe`, `rmoe` and `cv` as the target,
#' `cv` under `"wald"` only, and both functions report the four quantities.
#'
#' ## Smallest proportion for a target precision
#'
#' With `n` and `cv` instead of `p`, `prec_prop()` returns the smallest
#' proportion that the sample estimates with that coefficient of variation.
#' `se / p` decreases as `p` increases, so every larger proportion meets
#' the target, and the result is the planning form of a publication
#' threshold. The solution is `p = 1 / (1 + n_eff * cv^2)`. It does not
#' depend on `method`, because `cv` describes the variance and not the
#' interval. Every positive `cv` has a solution in (0, 1). A census is an
#' error, because it has no sampling variance. `expected_cases` is
#' reported at the solved proportion, for comparison with the `min_cases`
#' floor of [n_prop()].
#'
#' With `n` and `rmoe`, the solution depends on `method`, and so do the
#' `se` and `cv` reported at it. Under `"wald"` it is
#' `p = 1 / (1 + n_eff * (rmoe / q)^2)`. The three other methods solve it
#' numerically. Under `"wilson"` and `"beta"` the half-width does not vanish as `p`
#' approaches 1, so the relative margin of error has a positive minimum,
#' and a smaller target is an error that reports the minimum. Under
#' `"logodds"` the half-width, transformed back, increases again near
#' `p = 1` (near `p = 0.999` at `n = 1500`, and near `p = 0.97` at
#' `n = 30`), so the target is met on an interval of proportions, and
#' `prec_prop()` returns its lower end.
#'
#' @family sample size and precision functions
#' @seealso [n_prop()] for the inverse (compute n from a precision target),
#'   [prec_mean()] for continuous variables, [prec_multi()] for several
#'   indicators or for one indicator in several domains, [prec_alloc()] for
#'   a stratified allocation as a whole and by domain.
#'
#' @examples
#' # Precision with n = 400
#' prec_prop(p = 0.3, n = 400)
#'
#' # The same sample with a design effect, then also a response rate
#' prec_prop(p = 0.3, n = 400, deff = 1.5)
#' prec_prop(p = 0.3, n = 400, deff = 1.5, resp_rate = 0.8)
#'
#' # Korn-Graubard interval for a rare outcome in a clustered design
#' rare <- prec_prop(p = 0.02, n = 900, deff = 2, method = "beta", df = 25)
#' confint(rare)
#'
#' # Smallest proportion that 1500 units estimate with a 10 percent CV
#' floor <- prec_prop(n = 1500, cv = 0.10, N = 2e6)
#' floor$params$p
#'
#' # The same question for a 20 percent relative margin of error under the
#' # Korn-Graubard interval
#' prec_prop(n = 1500, rmoe = 0.20, method = "beta", N = 2e6)$params$p
#'
#' # How that smallest proportion changes with the sample size
#' predict(floor, expand.grid(n = c(500, 1500, 5000)))
#'
#' # A monthly estimate from a quarterly sample of 1600 fielded over three
#' # months uses a third of the sample, with the design effect of the
#' # coarser strata for which a month is published
#' prec_prop(p = 0.3, n = 1600 / 3, deff = 2.1)
#'
#' # 6000 households and 0.41 married women per household
#' prec_prop(p = 0.28, n = 6000, deff = 2.5, resp_rate = 0.9,
#'           eligible_per_unit = 0.41)
#'
#' # Round trip from n_prop, at the whole sample to field and at the
#' # continuous solution
#' res <- n_prop(p = 0.3, moe = 0.05)
#' prec_prop(res)
#' prec_prop(res, solution = "continuous")
#'
#' @export
prec_prop <- function(p, ...) {
  if (!missing(p)) {
    .res <- .dispatch_plan(p, "p", prec_prop.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("prec_prop")
}

#' @rdname prec_prop
#' @export
prec_prop.default <- function(
  p = NULL,
  n,
  ...,
  cv = NULL,
  rmoe = NULL,
  alpha = 0.05,
  N = Inf,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  method = c("wald", "wilson", "logodds", "beta"),
  df = NULL,
  plan = NULL
) {
  .refuse_alloc_object(p, "prec_prop", "proportion")
  .plan <- .merge_plan_args(
    plan,
    prec_prop.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(prec_prop.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  if (is.null(p) + is.null(cv) + is.null(rmoe) != 2L) {
    stop("specify exactly one of 'p', 'cv', or 'rmoe'", call. = FALSE)
  }
  check_scalar(n, "n")
  check_alpha(alpha)
  check_population_size(N)
  check_deff(deff)
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  .check_gross_n(n, N)
  method <- match.arg(method)
  if (!is.null(df)) {
    check_df(df)
  }

  N_elig <- check_eligible_population(N, eligible_per_unit, eligibility_rate)
  rate <- resp_rate * eligibility_rate * eligible_per_unit
  solved <- if (is.null(p)) "p" else NULL
  if (!is.null(solved)) {
    if (!is.null(cv)) {
      check_scalar(cv, "cv")
      p <- .prec_solve_prop(cv, n, N_elig, deff, rate)
    } else {
      check_scalar(rmoe, "rmoe")
      p <- .prec_solve_prop_rmoe(rmoe, n, alpha, N_elig, deff, rate, method, df)
    }
  }
  check_proportion(p, "p")

  prec <- .prec_engine_prop(p, n, alpha, N_elig, deff, rate, method, df)
  se <- prec$se
  moe <- prec$moe
  cv_val <- prec$cv

  params <- list(
    p = p,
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
  # 'cv' and 'rmoe' both report solved = "p" but re-solve differently.
  if (!is.null(rmoe)) {
    params$rmoe <- rmoe
  }

  .new_svyplan_prec(
    se = se,
    moe = moe,
    cv = cv_val,
    type = "proportion",
    method = method,
    params = params,
    solved = solved
  )
}

#' @rdname prec_prop
#' @export
prec_prop.svyplan_n <- function(p, ..., solution = "integer") {
  x <- p
  .refuse_solution(!missing(solution) && "n" %in% names(list(...)))
  solution <- .match_solution(solution, several = FALSE)
  if (!"n" %in% names(list(...))) {
    x <- .solution_view(x, solution)
  }
  if (x$type != "proportion") {
    stop("prec_prop requires a svyplan_n of type 'proportion'", call. = FALSE)
  }
  par <- x$params
  args <- list(
    p = par$p,
    n = x$n,
    alpha = par$alpha,
    N = par$N,
    deff = par$deff,
    resp_rate = par$resp_rate %||% 1,
    eligibility_rate = par[["eligibility_rate"]] %||% 1,
    eligible_per_unit = par$eligible_per_unit %||% 1,
    method = x$method %||% "wald",
    df = par$df
  )
  out <- do.call(
    prec_prop.default,
    .roundtrip_args(args, list(...), prec_prop.default)
  )
  .mark_solution(out, list(...), solution)
}
