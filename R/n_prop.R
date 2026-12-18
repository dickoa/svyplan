#' Sample size for a proportion
#'
#' Computes the sample size required to estimate a population proportion
#' to a target margin of error, relative margin of error or coefficient of
#' variation. [prec_prop()] computes the precision of a given sample size.
#'
#' @param p For the default method, the expected proportion, in (0, 1).
#'   For a `svyplan_prec` object, a precision result from [prec_prop()],
#'   whose inputs are reused.
#' @param ... For a `svyplan_prec` object, arguments of the default method
#'   that replace the stored values. An unused argument is an error.
#' @param moe Target margin of error, the half-width of the confidence
#'   interval on the proportion scale. `moe = 0.05` requests a half-width of
#'   5 percentage points. Give exactly one of `moe`, `cv` and `rmoe`.
#' @param cv Target coefficient of variation, `se / p`. `cv = 0.10` requests
#'   a standard error of at most 10 percent of `p`, so the precision scales
#'   with the proportion. Accepted by `method = "wald"` only. Give exactly
#'   one of `moe`, `cv` and `rmoe`.
#' @param rmoe Target margin of error relative to `p`, `moe / p`.
#'   `rmoe = 0.12` requests a half-width of 12 percent of `p`. See "The four
#'   precision quantities" in [prec_prop()]. Give exactly one of `moe`, `cv`
#'   and `rmoe`.
#' @param alpha Significance level, default 0.05. `alpha = 2 * pnorm(-2)`
#'   gives the multiplier of 2 that the DHS and MICS manuals use in place
#'   of 1.96.
#' @param N Population size, in sampled units. `Inf` (default) applies no
#'   finite population correction.
#' @param deff Design effect, a positive number. It multiplies the variance
#'   of simple random sampling of the same size. At a fixed size,
#'   `deff = 1.5` multiplies the variance by 1.5. With `N = Inf`,
#'   `method = "wald"` and no binding `min_cases`, it multiplies the size by
#'   1.5. A value below 1 is valid, for
#'   example for a stratified design with Neyman allocation. A published
#'   DEFT is squared first. [varcomp()] converts a published DEFT and
#'   removes the weighting loss of the published survey, and
#'   [design_effect()] computes a design effect from design inputs.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\].
#'   Default 1. The sample size is divided by `resp_rate`. See the
#'   nonresponse section of [svyplan-package] for what the rate counts and
#'   what the adjustment assumes.
#' @param eligibility_rate Proportion of issued units in scope, such as
#'   dwellings found occupied, in (0, 1\]. Default 1. With a finite `N`, the
#'   population in scope is `N * eligibility_rate`. See the nonresponse
#'   section of [svyplan-package].
#' @param eligible_per_unit Average number of eligible units per sampled
#'   unit, such as married women per household, a positive number that can
#'   exceed 1. Default 1. `n` and `N` stay in sampled units. With a finite
#'   `N`, `N * eligibility_rate * eligible_per_unit` must exceed 1. See
#'   "Eligible units per sampled unit".
#' @param method Confidence interval method.
#'   - `"wald"` (default), the normal approximation (Cochran, 1977, Ch. 3).
#'     The only method that accepts a `cv` target.
#'   - `"wilson"`, the score interval of Wilson (1927).
#'   - `"logodds"`, the normal interval on the logit scale, transformed
#'     back to the proportion scale.
#'   - `"beta"`, the Korn and Graubard (1998) interval, the Clopper-Pearson
#'     limits evaluated at the effective sample size.
#'     `survey::svyciprop(method = "beta")` computes the same interval for
#'     the same effective sample size.
#'
#'   See "Choosing a method".
#' @param df Degrees of freedom of the variance estimator of the planned
#'   design, typically sampled PSUs minus strata, as [design_df()] returns
#'   them for a plan. A finite `df` replaces the normal quantile by the t
#'   quantile, which widens the interval. `NULL` (default) treats the
#'   variance as known. See "Degrees of freedom" for its meaning under
#'   `method = "beta"`.
#' @param min_cases Minimum expected number of positive cases, a constraint
#'   applied together with the precision target. `NULL` (default) applies
#'   none. See "A minimum expected number of cases".
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_n` object with `type = "proportion"`:
#' \describe{
#'   \item{`n`}{Required sample size, continuous and gross. It includes
#'     `deff` and the division by
#'     `resp_rate * eligibility_rate * eligible_per_unit`, so it counts the
#'     units to issue, not the completed interviews. `$n` and `as.double()`
#'     return the unrounded value, and [prec_prop()] at that value reproduces
#'     `se`, `moe`, `cv` and `rmoe` exactly. `print()` and `as.integer()`
#'     round it up to the whole number of units to field. With a finite `N`,
#'     the size rounded up must not exceed `N`.}
#'   \item{`se`, `moe`, `cv`, `rmoe`}{Precision at that `n`, as [prec_prop()]
#'     reports it. `cv` is `se / p`. `moe` is half the length of the
#'     interval of the chosen method, and equals `q * se` under `"wald"`
#'     only, with `q` defined in "Degrees of freedom". Where [confint()]
#'     truncates a Wald interval at 0 or 1, `moe` exceeds half the reported
#'     width. The three other intervals can be asymmetric about `p`, and
#'     [confint()] returns their limits. `rmoe` is `moe / p`.}
#'   \item{`integer`}{The integer solution, `n` in whole units and its
#'     `se`, `moe`, `cv` and `rmoe`. `as.integer()` returns its `n`, the
#'     size that `print()` shows.}
#'   \item{`method`}{The interval method used.}
#'   \item{`expected_cases`}{Expected number of positive respondents,
#'     `n * resp_rate * eligibility_rate * eligible_per_unit * p`.}
#'   \item{`binding`}{The constraint that sets `n`, `"precision"` or
#'     `"min_cases"`. `NULL` without `min_cases`.}
#'   \item{`params`}{The validated inputs: `p`, `alpha`, `N`, `deff`,
#'     `resp_rate`, `df`, the target among `moe`, `cv` and `rmoe`,
#'     `eligibility_rate` and `eligible_per_unit` when not 1, and
#'     `min_cases` when given.
#'     [predict()], [confint()] and [prec_prop()] read the design from
#'     them.}
#' }
#'
#' @details
#' The four methods use one variance,
#' \eqn{\mathrm{deff}\,\frac{N_\mathrm{elig}}{N_\mathrm{elig}-1}\,p(1-p)(1/n_\mathrm{net}-1/N_\mathrm{elig})}{deff N_elig/(N_elig-1) p(1-p)(1/n_net-1/N_elig)},
#' where \eqn{n_\mathrm{net}}{n_net} is the expected number of eligible
#' respondents, `n * resp_rate * eligibility_rate * eligible_per_unit`, and
#' \eqn{N_\mathrm{elig}}{N_elig} the eligible population,
#' `N * eligibility_rate * eligible_per_unit`. They differ only in the interval built around it, so they
#' give close sizes when the margin of error is small and differ where the
#' normal approximation is poor, near 0 and 1.
#'
#' The design effect and the finite population correction enter every
#' method through the effective sample size
#' \eqn{n_\mathrm{eff}=n_\mathrm{net}/(\mathrm{deff}\cdot\mathrm{fpc})}{n_eff=n_net/(deff * fpc)},
#' the size of an infinite-population simple random sample with the same
#' variance. For `"wald"` this gives the usual closed form. For the three
#' other methods it is an approximation that applies `deff` and `N` to the
#' interval as they apply to the variance. The margin of error is zero
#' under all four when \eqn{n_\mathrm{net} = N_\mathrm{elig}}{n_net = N_elig}.
#' Issuing the whole frame with incomplete response gives a positive
#' variance.
#'
#' On a `svyplan_prec` object, `n_prop()` reuses the stored inputs. An
#' argument of the default method passed through `...` replaces the stored
#' value. With a different `method`, the stored target is solved under the
#' new method, so the round trip is not exact.
#'
#' ## Choosing a method
#'
#' `"wald"` is the default. It is the only method that solves a `cv`
#' target, and sample size tables conventionally use it. The four methods
#' converge slowly as the sample grows. With `alpha = 0.05`, `deff = 1`,
#' `N = Inf` and `p` from 0.1 to 0.9, the widest and narrowest margins of
#' error differ by 8.2 percent at `n = 100`, 3.8 percent at 500, 2.7 percent
#' at 1000 and 1.2 percent at 5000.
#'
#' The choice matters for a rare or near-universal outcome. As `p`
#' approaches 0 or 1, the Wald interval loses coverage and can extend past
#' the boundary. [confint()] then truncates it, and `moe` exceeds half the
#' reported width. The Wilson and log-odds intervals lie inside
#' \eqn{(0, 1)} and the beta interval inside \eqn{[0, 1]} by construction.
#' For a prevalence near 2 percent, the Wilson interval keeps its nominal
#' coverage far better than the Wald interval (Brown, Cai and DasGupta,
#' 2001).
#'
#' The log-odds interval is centered on the estimate on the logit scale.
#' Its limits, transformed back, are an interval for the proportion or for
#' its odds, not for an odds ratio, and it does not size a logistic
#' regression. Wilson is preferred unless the results are reported on the
#' logit or odds scale.
#'
#' The beta interval suits a small expected number of outcomes in the
#' category nearest a boundary, as for a rare outcome in a domain of a
#' clustered survey. Near `p = 1` the same reasoning applies to the
#' negative outcomes. It is the widest interval over most of the range,
#' but for a very rare outcome and a small sample the log-odds interval is
#' wider. All four methods apply `df` through the same t quantile, so `df`
#' alone is not a reason to choose `"beta"`.
#'
#' When the width of the reported interval is the requirement, the sample
#' is sized under the method that will be reported. [predict()] keeps the
#' method of an object fixed, so methods are compared with separate calls.
#'
#' ## A minimum expected number of cases
#'
#' An indicator for a rare outcome in a small domain may require a minimum
#' expected number of positive cases rather than a margin of error.
#' `min_cases` sets that floor. The size it requires is
#' \deqn{n_\mathrm{cases} = \mathrm{min\_cases} / (p \cdot
#'       \mathrm{resp\_rate} \cdot \mathrm{eligibility\_rate} \cdot
#'       \mathrm{eligible\_per\_unit}),}{n_cases = min_cases / (p * resp_rate * eligibility_rate * eligible_per_unit),}
#' and `n` is the larger of this size and the size for the precision
#' target. The floor applies to the expected count. The realized count is
#' random, and the function does not control the probability of observing
#' at least `min_cases`.
#'
#' `deff` does not enter \eqn{n_\mathrm{cases}}{n_cases}, because the
#' expected number of cases depends only on the sample size and the
#' prevalence. `resp_rate` enters, because cases are counted among
#' respondents. `expected_cases` is
#' reported with or without `min_cases` and does not include `deff`. Both
#' count positive cases only. Near `p = 1`, the expected number of negative
#' cases is the relevant count.
#'
#' ## Finite population correction
#'
#' A finite `N` reduces the sample size when the sampling fraction is not
#' negligible, usually above 5 percent. The correction has the form of
#' Cochran (1977, Ch. 3), with the factor `N/(N-1)` of the variance of a
#' proportion. [n_mean()] has no such factor, because its population
#' variance is defined with `N - 1` in the denominator.
#'
#' ## Eligible units per sampled unit
#'
#' A household survey samples households and measures persons, such as the
#' married women or the children under five of each household.
#' `eligible_per_unit` is their average number per household. `n` and `N`
#' stay in households. The precision is computed on
#' `n * resp_rate * eligibility_rate * eligible_per_unit` eligible
#' respondents out of `N * eligibility_rate * eligible_per_unit` eligible
#' persons, so the sampling fraction is the household fraction
#' `n * resp_rate / N`. `expected_cases` counts eligible respondents with
#' the trait.
#'
#' With `N = Inf`, passing `resp_rate * eligible_per_unit` as the response
#' rate, when it is at most 1, gives the same `n`. With a finite `N`, that
#' product understates the sampling fraction and gives slightly more
#' households.
#'
#' The nonresponse section of [svyplan-package] reads the four inputs from
#' the household table of a DHS or MICS report. Including the individual
#' response rate in `eligible_per_unit` instead of `resp_rate` gives the
#' same `n` at `N = Inf` and a slightly smaller one with a finite `N`.
#'
#' Above 1, the eligible persons of one household are correlated, and
#' `deff` must include that correlation, as a design effect published at
#' the person level does. For an outcome shared by the whole household,
#' such as poverty counted per person, the precision is closer to that of
#' the household count than this calculation gives.
#'
#' ## Degrees of freedom
#'
#' Write \eqn{q} for the interval quantile. By default
#' \eqn{q = \Phi^{-1}(1-\alpha/2)}{q = qnorm(1 - alpha/2)}, which treats the
#' variance as known. With `df`,
#' \eqn{q = t_{1-\alpha/2}(\mathrm{df})}{q = qt(1 - alpha/2, df)}. `df` is
#' not derived, because in [n_cluster()] it depends on the PSU count being
#' solved for. [design_df()] returns it for a plan.
#'
#' `"wald"`, `"wilson"` and `"logodds"` use \eqn{q} in the half-width, and
#' for them `NULL` and `Inf` both give the normal quantile. `"beta"` scales
#' the effective sample size by the squared ratio of two t quantiles
#' (Korn and Graubard, 1998, eq. 2.2). Its reference is
#' \eqn{n_\mathrm{net} - 1}{n_net - 1}, the degrees of freedom of a simple
#' random sample of the expected respondents. At a fixed sample size, a
#' `df` at or above that reference does not change the interval, as `NULL`
#' does.
#'
#' In sizing, a finite `df` under `"beta"` also requires at least `df + 1`
#' expected respondents, below the census, so a `df` larger than the
#' unadjusted solution increases `n`. With a finite `df`, `"beta"`
#' returns no fewer than about 5 expected respondents (7 at
#' `alpha = 0.01`), because below that size the adjusted interval can
#' narrow as the sample decreases. A margin met at that minimum returns the
#' minimum, and [prec_prop()] at that size reports the narrower margin.
#'
#' At a fixed `n`, `se` and `cv` do not depend on `method`, `alpha` or `df`.
#' These arguments change the solved `n`, and the precision reported at
#' it. Under `"wald"`, `moe = q * se`.
#'
#' @references
#' Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley.
#'
#' Wilson, E. B. (1927). Probable inference, the law of succession, and
#' statistical inference. *Journal of the American Statistical Association*,
#' 22(158), 209--212.
#'
#' Brown, L. D., Cai, T. T., and DasGupta, A. (2001). Interval estimation
#' for a binomial proportion. *Statistical Science*, 16(2), 101--133. The
#' coverage comparison that motivates preferring the score interval for a
#' rare or near-universal outcome.
#'
#' Korn, E. L. and Graubard, B. I. (1998). Confidence intervals for
#' proportions with small expected number of positive counts estimated from
#' survey data. *Survey Methodology*, 24(2), 193--201.
#'
#' Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#' fiducial limits illustrated in the case of the binomial. *Biometrika*,
#' 26(4), 404--413.
#'
#' @family sample size and precision functions
#' @seealso [n_mean()] for continuous variables, [n_cluster()] for
#'   multistage designs, [n_multi()] for several indicators or for one
#'   indicator in several domains, [prec_prop()] for the inverse.
#'
#' @examples
#' # Absolute margin of error
#' res <- n_prop(p = 0.3, moe = 0.05)
#' res
#' as.integer(res)
#'
#' # The same target with a design effect, then also a response rate
#' n_prop(p = 0.3, moe = 0.05, deff = 1.5)
#' n_prop(p = 0.3, moe = 0.05, deff = 1.5, resp_rate = 0.8)
#'
#' # Target CV with a finite population
#' n_prop(p = 0.5, cv = 0.10, N = 10000)
#'
#' # MICS-style relative margin of error, 12 percent of the proportion
#' n_prop(p = 0.2, rmoe = 0.12, deff = 1.5, resp_rate = 0.9)
#'
#' # Wilson score interval
#' n_prop(p = 0.1, moe = 0.03, method = "wilson")
#'
#' # Korn-Graubard interval for a rare outcome, and its asymmetric limits
#' rare <- n_prop(p = 0.02, moe = 0.01, method = "beta")
#' confint(rare)
#'
#' # The same, with a variance estimated from 30 PSUs in 5 strata
#' n_prop(p = 0.02, moe = 0.01, method = "beta", df = 25)
#'
#' # At least 30 expected cases of a rare outcome
#' rare <- n_prop(p = 0.02, moe = 0.02, min_cases = 30)
#' rare$binding
#' rare$expected_cases
#'
#' # Households to sample for married women, 0.41 per household
#' n_prop(p = 0.28, cv = 0.05, deff = 2.5, resp_rate = 0.9,
#'        eligible_per_unit = 0.41)
#'
#' # From a report's household table: 96 percent of selected dwellings
#' # occupied, 94 percent of occupied households and 93 percent of eligible
#' # women interviewed, and 1.13 women aged 15 to 49 per interviewed
#' # household
#' n_prop(p = 0.22, moe = 0.04, deff = 1.5, N = 6600,
#'        eligibility_rate = 0.96, resp_rate = 0.94 * 0.93,
#'        eligible_per_unit = 1.13)
#'
#' @export
n_prop <- function(p, ...) {
  if (!missing(p)) {
    .refuse_result_as_input(p, "p", "n_prop")
    .res <- .dispatch_plan(p, "p", n_prop.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("n_prop")
}

#' @rdname n_prop
#' @export
n_prop.default <- function(
  p,
  ...,
  moe = NULL,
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
  min_cases = NULL,
  plan = NULL
) {
  .plan <- .merge_plan_args(plan, n_prop.default, match.call(), environment())
  if (!is.null(.plan)) {
    return(do.call(n_prop.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  check_proportion(p, "p")
  check_precision(moe, cv, rmoe)
  check_alpha(alpha)
  check_population_size(N)
  check_deff(deff)
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  method <- match.arg(method)

  if (!is.null(df)) {
    check_df(df)
  }

  # Normalized once, here, so no solver or engine below ever sees 'rmoe'.
  moe_used <- if (is.null(rmoe)) moe else .moe_from_rmoe(rmoe, p, "p")

  # The solvers work in eligible respondents against the eligible
  # population, so the fpc fraction stays n * resp_rate / N.
  N_elig <- check_eligible_population(N, eligible_per_unit, eligibility_rate)
  yield <- eligibility_rate * eligible_per_unit
  n <- switch(
    method,
    wald = .n_prop_wald(p, moe_used, cv, alpha, N_elig, deff, df),
    wilson = .n_prop_wilson(p, moe_used, cv, alpha, N_elig, deff, df),
    logodds = .n_prop_logodds(p, moe_used, cv, alpha, N_elig, deff, df),
    beta = .n_prop_beta(p, moe_used, cv, alpha, N_elig, deff, df)
  )

  n <- .apply_resp_rate(n, resp_rate * yield)

  binding <- NULL
  if (!is.null(min_cases)) {
    n_cases <- .n_from_min_cases(min_cases, p, resp_rate * yield)
    binding <- if (n_cases > n) "min_cases" else "precision"
    n <- max(n, n_cases)
  }
  n <- .census_size(n, N)
  .check_attainable(n, N, resp_rate, eligibility_rate, eligible_per_unit)
  .check_whole_size(n, function(whole) .check_gross_n(whole, N, whole = TRUE))

  params <- list(
    p = p,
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

  # Exactly one of the three, as supplied: a round trip through predict()
  # rebuilds the call from these, and two targets at once would fail the gate.
  if (!is.null(moe)) {
    params$moe <- moe
  } else if (!is.null(rmoe)) {
    params$rmoe <- rmoe
  } else {
    params$cv <- cv
  }
  if (!is.null(min_cases)) {
    params$min_cases <- min_cases
  }

  .new_svyplan_n(
    n = n,
    type = "proportion",
    method = method,
    params = params,
    binding = binding
  )
}

#' Effective SRS size a method needs to reach a margin of error
#' @keywords internal
#' @noRd
.n_prop_effective <- function(p, moe, alpha, method = "wald", df = NULL) {
  switch(
    method,
    wald = .n_prop_wald(p, moe, NULL, alpha, Inf, 1, df),
    wilson = .n_prop_wilson(p, moe, NULL, alpha, Inf, 1, df),
    logodds = .n_prop_logodds(p, moe, NULL, alpha, Inf, 1, df),
    beta = .n_prop_beta(p, moe, NULL, alpha, Inf, 1, df)
  )
}

#' @keywords internal
#' @noRd
.n_prop_wald <- function(p, moe, cv, alpha, N, deff = 1, df = NULL) {
  z <- .q_alpha(alpha, df)
  q <- 1 - p
  a <- ifelse(is.infinite(N), 1, N / (N - 1))

  if (!is.null(moe)) {
    n0 <- a * z^2 * deff * p * q / (moe^2 + z^2 * deff * p * q / (N - 1))
  } else {
    n0 <- a * deff * q / p / (cv^2 + deff * q / p / (N - 1))
  }

  n0
}

#' Invert a margin of error into a sample size
#'
#' Toward the cap each step closes three quarters of the distance left, since
#' the beta quantiles return `NaN` at the cap.
#' @keywords internal
#' @noRd
.solve_n_from_moe <- function(
  half_width,
  moe,
  upper = NULL,
  what,
  N = Inf,
  floor = NULL
) {
  gap <- function(n) half_width(n) - moe
  if (!is.null(floor)) {
    if (floor >= N) {
      return(N)
    }
    if (gap(floor) <= 0) {
      return(floor)
    }
  }
  lower <- floor %||% 1e-8
  if (gap(lower) <= 0) {
    stop(
      sprintf(
        "the %s margin of error is unattainable: it never exceeds %.4g",
        what,
        moe
      ),
      call. = FALSE
    )
  }
  cap <- upper %||% Inf
  # A probe whose half-width is not finite carries the quantiles' own
  # warnings, which describe the probe rather than the answer.
  probe <- function(n) {
    caught <- list()
    value <- withCallingHandlers(gap(n), warning = function(w) {
      caught[[length(caught) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
    if (is.finite(value)) {
      for (w in caught) {
        warning(w)
      }
    }
    value
  }
  upper <- min(cap, max(1, 2 * lower))
  for (i in seq_len(200L)) {
    g <- probe(upper)
    if (!is.finite(g) && is.finite(cap) && i > 1L) {
      # Every earlier point missed the margin, so only the census meets it.
      return(N)
    }
    if (!is.finite(g)) {
      stop(
        sprintf(
          "the %s half-width is not finite at n = %.6g, so the sample size search cannot continue",
          what,
          upper
        ),
        call. = FALSE
      )
    }
    if (g < 0 || upper >= cap) {
      break
    }
    # The beta quantiles return NaN at a finite cap, so the step closes three
    # quarters of the distance left.
    upper <- if (is.finite(cap)) {
      min(upper * 4, upper + 0.75 * (cap - upper))
    } else {
      upper * 4
    }
  }
  if (g >= 0) {
    if (is.finite(cap)) {
      return(N)
    }
    stop(
      sprintf("the %s sample size search did not converge", what),
      call. = FALSE
    )
  }
  uniroot(gap, c(lower, upper), tol = .Machine$double.eps^0.75)$root
}

#' @keywords internal
#' @noRd
.n_prop_wilson <- function(p, moe, cv, alpha, N, deff = 1, df = NULL) {
  if (is.null(moe)) {
    stop(
      "method = \"wilson\" requires a 'moe' or 'rmoe' target. A 'cv' target requires method = \"wald\"",
      call. = FALSE
    )
  }
  z <- .q_alpha(alpha, df)
  # The Wilson half-width tends to 1/2 as n tends to 0, so a wider margin
  # is never achieved by any sample size.
  if (moe >= 0.5) {
    stop(
      "method = \"wilson\" requires a margin of error below 0.5",
      call. = FALSE
    )
  }
  # Solved on the effective scale, then converted through the shared variance
  # so that 'deff' and 'N' enter as they do for Wald and log-odds.
  n_eff <- .solve_n_from_moe(
    function(n) .wilson_moe(p, n, z),
    moe,
    what = "Wilson"
  )
  .n_from_effective(n_eff, N, deff)
}

#' Korn-Graubard sample size
#'
#' Below its turning point a smaller sample reports a narrower interval, so the
#' search starts at the turning point.
#' @keywords internal
#' @noRd
.n_prop_beta <- function(p, moe, cv, alpha, N, deff = 1, df = NULL) {
  if (is.null(moe)) {
    stop(
      "method = \"beta\" requires a 'moe' or 'rmoe' target. A 'cv' target requires method = \"wald\"",
      call. = FALSE
    )
  }
  if (moe >= 0.5) {
    stop(
      "method = \"beta\" requires a margin of error below 0.5",
      call. = FALSE
    )
  }
  .solve_n_from_moe(
    function(n_net) {
      .beta_moe(
        p,
        .kg_effective(.effective_from_n(n_net, N, deff), n_net, alpha, df),
        alpha
      )
    },
    moe,
    upper = if (is.infinite(N)) NULL else N * (1 - 1e-12),
    what = "Korn-Graubard",
    N = N,
    floor = .kg_floor(alpha, df)
  )
}

#' Smallest net size the Korn-Graubard search reads
#'
#' `NULL` without `df` or with `df = Inf`, where no adjustment applies.
#' Otherwise the larger of
#' `df + 1` and the turning point of `n * t_{n-1}(1 - alpha/2)^2`, which is
#' 4.17 at alpha 0.10, 4.96 at 0.05 and 6.82 at 0.01.
#' @keywords internal
#' @noRd
.kg_floor <- function(alpha, df) {
  if (is.null(df) || is.infinite(df)) {
    return(NULL)
  }
  turn <- stats::optimize(
    function(n) n * stats::qt(1 - alpha / 2, n - 1)^2,
    c(1 + 1e-6, 1e3)
  )$minimum
  if (is.finite(df)) max(df + 1, turn) else turn
}

#' @keywords internal
#' @noRd
.n_prop_logodds <- function(p, moe, cv, alpha, N, deff = 1, df = NULL) {
  if (is.null(moe)) {
    stop(
      "method = \"logodds\" requires a 'moe' or 'rmoe' target. A 'cv' target requires method = \"wald\"",
      call. = FALSE
    )
  }
  if (moe >= 0.5) {
    stop(
      "method = \"logodds\" requires a margin of error below 0.5",
      call. = FALSE
    )
  }
  .n_prop_logodds_raw(p, moe, alpha, N, deff, df)
}

#' Core log-odds n solver (no cv check).
#' Used by both .n_prop_logodds() and prec_prop()'s round trip.
#' @keywords internal
#' @noRd
.n_prop_logodds_raw <- function(p, e, alpha, N, deff = 1, df = NULL) {
  .solve_n_from_moe(
    function(n) .logodds_moe(p, n, alpha, N, deff, df),
    e,
    upper = if (is.infinite(N)) NULL else N * (1 - 1e-12),
    what = "log-odds",
    N = N
  )
}

#' @rdname n_prop
#' @export
n_prop.svyplan_prec <- function(p, ..., moe = NULL, cv = NULL, rmoe = NULL) {
  x <- p
  if (x$type != "proportion") {
    stop("n_prop requires a svyplan_prec of type 'proportion'", call. = FALSE)
  }
  par <- x$params
  # Restored only when no target is named, since this function takes one.
  if (is.null(moe) && is.null(cv) && is.null(rmoe)) {
    moe <- x$moe
  }
  args <- list(
    p = par$p,
    moe = moe,
    cv = cv,
    rmoe = rmoe,
    alpha = par$alpha,
    N = par$N,
    deff = par$deff,
    resp_rate = par$resp_rate,
    eligibility_rate = par[["eligibility_rate"]] %||% 1,
    eligible_per_unit = par$eligible_per_unit %||% 1,
    method = x$method %||% "wald",
    df = par$df,
    min_cases = par$min_cases
  )
  do.call(n_prop.default, .roundtrip_args(args, list(...), n_prop.default))
}
