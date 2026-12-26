#' Sample size for the average of several occasions
#'
#' Computes the sample size per occasion required to estimate the
#' equal-weight average of several occasions of a repeated survey, such as
#' an annual average of quarterly rounds, to a target margin of error,
#' relative margin of error or coefficient of variation. [prec_pooled()]
#' computes the precision of a given size per occasion.
#'
#' @param var For the default method, the population variance \eqn{S^2} on
#'   one occasion, the same on every occasion. Give exactly one of `var`,
#'   `sd`, `p` and `r`. For a `svyplan_prec` object, a precision result from
#'   [prec_pooled()], whose inputs are reused.
#' @param ... For a `svyplan_prec` object, arguments of the default method
#'   that replace the stored values. An unused argument is an error.
#' @param occasions Number of occasions in the average, at least 2.
#' @param sd Population standard deviation on one occasion, an alternative
#'   to `var`.
#' @param p The proportion being averaged, an alternative to `var`. The
#'   variance on one occasion is then
#'   \eqn{N_{elig} p(1-p)/(N_{elig}-1)}{N_elig p(1-p)/(N_elig-1)}, with
#'   \eqn{N_{elig}}{N_elig} the eligible population defined in Details, as in [n_prop()]. `mean` is then
#'   `p` and must not be supplied.
#' @param r The ratio of totals being averaged, `mean(y) / mean(x)` as in
#'   [n_ratio()], the same on every occasion, an alternative to `var` and
#'   `p`. `mean` is then `r` and must not be supplied. The estimand is the
#'   equal-weight average of the occasion ratios, which differs from the
#'   ratio of the pooled totals. See the section on a ratio of totals in
#'   [prec_pooled()].
#' @param cv_num Coefficient of variation of the numerator variable of the
#'   ratio. Used with `r` only.
#' @param cv_den Coefficient of variation of the denominator variable of the
#'   ratio. Used with `r` only.
#' @param component_cor Correlation between the numerator and the
#'   denominator of the ratio on one unit, in \eqn{[-1, 1]}. Used with `r`
#'   only. It is not `overlap_cor`, which correlates the occasions.
#' @param mean The level being averaged, on the scale of `var`. Required with
#'   a `cv` or `rmoe` target.
#' @param moe Target margin of error of the pooled estimate, the half-width
#'   of its confidence interval. Give exactly one of `moe`, `cv` and `rmoe`.
#' @param cv Target coefficient of variation, `se / abs(mean)`. Requires `mean`.
#' @param rmoe Target margin of error relative to the level,
#'   `moe / abs(mean)`. Requires `mean`.
#' @param alpha Significance level, default 0.05.
#' @param N Population size, in sampled units. `Inf` (default) applies no
#'   finite population correction.
#' @param deff Design effect of the pooled estimate, a positive number. It
#'   multiplies the variance of the average, not the variance of one
#'   occasion.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\],
#'   the same on every occasion. Default 1. It is the response of one
#'   occasion, not the attrition of a panel. See the nonresponse section of
#'   [svyplan-package].
#' @param eligibility_rate Proportion of issued units in scope, such as
#'   dwellings found occupied, in (0, 1\], the same on every occasion.
#'   Default 1. See the nonresponse section of [svyplan-package].
#' @param eligible_per_unit Average number of eligible units per sampled
#'   unit, such as women aged 15 to 49 per household, a positive number that
#'   can exceed 1, the same on every occasion. Default 1. `n` and `N` stay
#'   in sampled units. Above 1, `deff` must include the correlation among
#'   the eligible units of one sampled unit. See the section on eligible
#'   units in [n_prop()].
#' @param overlap Fraction of the responding sample of one occasion that
#'   responds again at a later occasion. Accepted forms:
#'   - a number in \eqn{[0, 1]}, the same overlap at every lag;
#'   - one number per lag, `occasions - 1` numbers;
#'   - a [design_overlap()] result. The result for a rotation is an issued
#'     overlap and requires `resp_rate = 1`. The result for a rotating
#'     [n_panel()] plan is an overlap between respondents and is accepted at
#'     any `resp_rate`.
#'
#'   `0` (default) makes the occasions independent. See [prec_pooled()] for
#'   the two readings of a lag that shares no unit.
#' @param overlap_cor Correlation between two occasions among the units they
#'   share, in \eqn{[0, 1]}, one number for every lag or one per lag.
#'   Default 0, with which `overlap` does not change the variance under
#'   `overlap_draw = "fixed"`. Give
#'   `overlap_cor` or `cor_decay`, not both. For a ratio, it is the
#'   correlation of the linearized variable.
#' @param cor_decay Correlation at lag \eqn{m} taken as \eqn{\rho^m}{rho^m},
#'   a correlation that decreases with the lag, an alternative to
#'   `overlap_cor`.
#' @param overlap_draw How the shared units are drawn.
#'   - `"fixed"` (default), a fixed count drawn with the rest of the sample
#'     of each occasion, as in a rotating panel.
#'   - `"independent"`, a retained panel completed on each occasion by a
#'     fresh sample drawn independently from the whole frame. With a
#'     positive overlap at some lag, it requires `occasions = 2`.
#'
#'   See [overlap_model] for the variance under each.
#' @param df Degrees of freedom of the variance estimator of the planned
#'   design, typically sampled PSUs minus strata, as [design_df()] returns
#'   them for a plan. A finite `df` replaces the normal quantile by the t
#'   quantile. `NULL` (default) treats the variance as known.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_n` object with `type = "pooled"`:
#' \describe{
#'   \item{`n`}{Required size per occasion, whole and gross. It
#'     includes `deff` and the division by
#'     `resp_rate * eligibility_rate * eligible_per_unit`, so it counts the
#'     units to issue on each occasion. It is `$continuous$n` rounded
#'     up, and [prec_pooled()] at the continuous size reproduces the
#'     target. `n` is not a count of distinct frame
#'     units. At full response with a positive overlap, the occasions use
#'     fewer than `occasions * n` distinct units. Below full response, that
#'     count depends on the overlap of the issued samples, which `overlap`
#'     does not give.}
#'   \item{`se`, `moe`, `cv`, `rmoe`}{Precision at that size, as
#'     [prec_pooled()] reports it. `cv` and `rmoe` are `NA` unless the level
#'     is known and non-zero.}
#'   \item{`continuous`}{The continuous solution, `n` before rounding and
#'     its `se`, `moe`, `cv` and `rmoe`.}
#'   \item{`params`}{The validated inputs, including the target among `moe`,
#'     `cv` and `rmoe`. `overlap` and `overlap_cor` have one entry per lag,
#'     with the `overlap_basis` they were resolved under. A
#'     [design_overlap()] input is kept as `overlap_rotation`. For a ratio,
#'     `params` keeps `r`, its three moments and its `unit_relvar`, and
#'     `var` is the variance of the linearized variable.}
#' }
#'
#' @details
#' Let \eqn{T} be the number of occasions, \eqn{N_{elig}}{N_elig} the
#' eligible population `N * eligibility_rate * eligible_per_unit`,
#' \eqn{\lambda}{lambda} the product
#' `resp_rate * eligibility_rate * eligible_per_unit`, and \eqn{o_m} and
#' \eqn{\rho_m} the overlap and the correlation at lag \eqn{m}. At a gross
#' size \eqn{n} per occasion, the variance of the pooled estimate is
#' \eqn{deff\{A/(n\lambda) + B\}}{deff (A/(n lambda) + B)}. Under
#' `overlap_draw = "fixed"`,
#'
#' \deqn{A = \frac{S^2}{T^2}\Big[T + 2\sum_{m=1}^{T-1}(T-m)\rho_m o_m\Big],}{A = (S^2/T^2) [T + 2 sum_m (T - m) rho_m o_m],}
#' \deqn{B = -\frac{S^2}{N_{elig}T^2}\Big[T + 2\sum_{m=1}^{T-1}(T-m)\rho_m c_m\Big],}{B = -(S^2/(N_elig T^2)) [T + 2 sum_m (T - m) rho_m c_m],}
#'
#' with \eqn{c_m = 1\{o_m > 0\}}{c_m = 1\{o_m > 0\}} for a numeric
#' `overlap` and \eqn{c_m = 1} at every lag of a [design_overlap()] result.
#' Under `overlap_draw = "independent"`, the population terms of \eqn{B}
#' take the factors given in the section on drawing the shared units in
#' [prec_pooled()]. The target standard error \eqn{se} gives the size in
#' closed form,
#'
#' \deqn{n = \frac{deff\,A}{\lambda\,(se^2 - deff\,B)}.}{n = deff A / (lambda (se^2 - deff B)).}
#'
#' Since \eqn{B \le 0}, the divisor is positive for every target, and
#' overlap makes no target unreachable. With positive covariances, overlap
#' increases the required size. With a negative covariance, which a finite
#' population correction gives when the overlap is below the sampling
#' fraction, it decreases the size. A target that requires more units than
#' `N` is an error.
#'
#' The size must also satisfy the frame and covariance conditions given in
#' [prec_pooled()]. The whole size that `print()` reports must satisfy
#' them too. A target met by the continuous size but not by the whole size
#' is an error, since no whole size reaches it.
#'
#' ## Sizing for a pooled estimate and for a change
#'
#' The mean number of visits per distinct unit, which [design_overlap()]
#' reports for a window, measures respondent burden. It is not the
#' variance multiplier of a pooled average, which follows from the overlap
#' at every lag. Under `"2-2-2"` over four quarters, with
#' `overlap_cor = 1` and no finite population correction, the multiplier
#' is 15/8 against 16/9 visits per unit, because a unit interviewed twice
#' counts twice in the average.
#'
#' Overlap moves the variance of a change and the variance of a pooled
#' average in opposite directions, as the section on overlap in
#' [prec_pooled()] explains. A design that serves a pooled target and a
#' change target takes the larger of the sizes from `n_pooled()` and
#' [n_change()].
#'
#' @references
#' Kish, L. (1965). *Survey Sampling*. Wiley. Chapter 12.
#'
#' @family repeated survey functions
#' @seealso [prec_pooled()] for the precision at a given size and for the
#'   covariance model, [n_change()] for a change between occasions,
#'   [design_overlap()] for the overlap of a rotation, [n_mean()] and
#'   [n_prop()] for one occasion.
#'
#' @examples
#' # Four independent quarterly rounds averaged into an annual figure
#' res <- n_pooled(var = 100, moe = 1, occasions = 4)
#' res
#' prec_pooled(res)
#'
#' # The same target with three quarters of each sample retained
#' n_pooled(var = 100, moe = 1, occasions = 4, cor_decay = 0.8)
#' n_pooled(var = 100, moe = 1, occasions = 4, cor_decay = 0.8,
#'          overlap = 0.75)
#'
#' # An annual average of a monthly proportion, to within one point
#' n_pooled(p = 0.3, moe = 0.01, occasions = 12, overlap = 0.75,
#'          cor_decay = 0.9)
#'
#' # An annual unemployment rate from four quarters, to a cv of 3 percent
#' n_pooled(r = 0.0615, cv_num = 4.9, cv_den = 0.73, component_cor = 0.15,
#'          cv = 0.03, occasions = 4, overlap = 0.75, cor_decay = 0.8)
#'
#' # Relative target, the average to within 5 percent of itself
#' n_pooled(var = 100, mean = 20, rmoe = 0.05, occasions = 4)
#'
#' # Finite population, design effect and response
#' n_pooled(var = 100, moe = 1, occasions = 4, N = 50000, deff = 1.5,
#'          resp_rate = 0.8)
#'
#' # Two occasions on a small frame, a retained panel and independent draws
#' n_pooled(var = 100, moe = 2.5, occasions = 2, N = 400, overlap = 0.5,
#'          overlap_cor = 0.8, overlap_draw = "independent")
#'
#' @export
n_pooled <- function(var = NULL, ...) {
  if (!is.null(var)) {
    .refuse_result_as_input(var, "var", "n_pooled")
    .res <- .dispatch_plan(var, "var", n_pooled.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("n_pooled")
}

#' @rdname n_pooled
#' @export
n_pooled.default <- function(
  var = NULL,
  occasions,
  ...,
  sd = NULL,
  p = NULL,
  r = NULL,
  cv_num = NULL,
  cv_den = NULL,
  component_cor = NULL,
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
  overlap = 0,
  overlap_cor = NULL,
  cor_decay = NULL,
  overlap_draw = c("fixed", "independent"),
  df = NULL,
  plan = NULL
) {
  .check_target_range(moe, cv, rmoe, prop = !is.null(p))
  .plan <- .merge_plan_args(plan, n_pooled.default, match.call(), environment())
  if (!is.null(.plan)) {
    return(do.call(n_pooled.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  .require_args("occasions")
  check_population_size(N)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  check_eligible_population(N, eligible_per_unit, eligibility_rate)
  yield <- eligibility_rate * eligible_per_unit
  N_elig <- N * yield
  .check_occasions(occasions)
  inputs <- .pooled_inputs(
    var,
    sd,
    p,
    mean,
    N_elig,
    r,
    cv_num,
    cv_den,
    component_cor
  )
  s <- inputs$scale
  check_precision(moe, cv, rmoe)
  check_alpha(alpha)
  check_deff(deff)
  check_resp_rate(resp_rate)
  rate <- resp_rate * yield
  if (!is.null(df)) {
    check_df(df)
  }
  ov <- .resolve_lag_overlap(overlap, occasions, resp_rate)
  rho <- .resolve_lag_cor(overlap_cor, cor_decay, occasions - 1L)
  overlap_draw <- match.arg(overlap_draw)
  .check_pooled_draw(overlap_draw, ov$overlap, occasions)
  .check_binary_panel_cor(inputs$p, ov$overlap, rho, occasions)
  .check_three_overlaps(ov$overlap, occasions)

  q <- .q_alpha(alpha, df)
  if (!is.null(cv)) {
    if (is.null(inputs$mu)) {
      stop("'mean' is required when 'cv' is specified", call. = FALSE)
    }
    if (inputs$mu == 0) {
      stop("'cv' is undefined at 'mean' = 0", call. = FALSE)
    }
    target_se <- cv * abs(inputs$mu)
  } else {
    # On the ratio scale the engine works in units of `s`, so an absolute
    # margin is divided by it. A relative one is already scale-free.
    moe_used <- if (is.null(rmoe)) {
      moe / s
    } else {
      .moe_from_rmoe(rmoe, inputs$mu, "mean")
    }
    target_se <- moe_used / q
  }

  n <- .n_pooled_from_se(
    target_se,
    inputs$var,
    N_elig,
    deff,
    rate,
    occasions,
    ov$overlap,
    rho,
    overlap_draw,
    rotation = ov$rotation
  )
  solved <- n
  n <- .census_size(n, N)
  .check_attainable(n, N, resp_rate, eligibility_rate, eligible_per_unit)
  prec <- .prec_engine_pooled(
    n,
    inputs$var,
    inputs$mu,
    N_elig,
    deff,
    rate,
    occasions,
    ov$overlap,
    rho,
    overlap_draw,
    alpha,
    df,
    rotation = ov$rotation,
    eligibility_rate = yield
  )
  .check_whole_size(
    n,
    function(whole) {
      .check_gross_n(whole, N, whole = TRUE)
      .pooled_var(
        whole,
        inputs$var,
        N_elig,
        deff,
        rate,
        occasions,
        ov$overlap,
        rho,
        overlap_draw,
        rotation = ov$rotation,
        eligibility_rate = yield
      )
    },
    " per occasion"
  )
  ## A size snapped to the census beats the target rather than meeting it.
  snapped <- any(n != solved)
  off <- if (snapped) prec$se - target_se else abs(prec$se - target_se)
  if (off > 1e-6 * max(1, target_se)) {
    stop(
      "internal error: solved size does not reproduce the target standard error",
      call. = FALSE
    )
  }

  params <- list(
    var = inputs$var_stored,
    occasions = occasions,
    alpha = alpha,
    N = N,
    deff = deff,
    resp_rate = resp_rate,
    overlap = ov$overlap,
    overlap_cor = rho,
    overlap_basis = ov$basis,
    overlap_draw = overlap_draw,
    df = df
  )
  # The object itself, not a flag: a new horizon re-derives its lags.
  params$overlap_rotation <- ov$rotation
  ## The lag inputs as given, so a round trip at another horizon or with
  ## the other correlation form rebuilds the profile.
  if (is.null(ov$rotation)) {
    params$overlap_input <- overlap
  }
  params$overlap_cor_input <- overlap_cor
  params$cor_decay <- cor_decay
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
  if (!is.null(inputs$mu)) {
    params$mean <- inputs$mu_stored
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
    type = "pooled",
    params = params,
    se = prec$se * s,
    moe = prec$moe * s,
    cv = prec$cv
  )
}

#' @rdname n_pooled
#' @export
n_pooled.svyplan_prec <- function(
  var,
  ...,
  moe = NULL,
  cv = NULL,
  rmoe = NULL
) {
  .check_target_range(moe, cv, rmoe, prop = !is.null(var$params$p))
  x <- var
  if (x$type != "pooled") {
    stop("n_pooled requires a svyplan_prec of type 'pooled'", call. = FALSE)
  }
  par <- x$params
  if (is.null(moe) && is.null(cv) && is.null(rmoe)) {
    moe <- x$moe
  }
  args <- c(
    .repeated_scale_args(par, "mean"),
    list(
      occasions = par$occasions,
      moe = moe,
      cv = cv,
      rmoe = rmoe,
      alpha = par$alpha,
      N = par$N,
      deff = par$deff,
      resp_rate = par$resp_rate,
      eligibility_rate = par[["eligibility_rate"]] %||% 1,
      eligible_per_unit = par[["eligible_per_unit"]] %||% 1,
      overlap_draw = par$overlap_draw,
      df = par$df
    ),
    .stored_overlap_args(par, "overlap" %in% names(list(...))),
    .stored_lag_cor_args(par, names(list(...)))
  )
  do.call(n_pooled.default, .roundtrip_args(args, list(...), n_pooled.default))
}
