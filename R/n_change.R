#' Sample size for a change between two occasions
#'
#' Computes the sample size per occasion required to estimate the change in
#' a mean, a proportion or a ratio of totals between two occasions of the
#' same population with a given margin of error or coefficient of
#' variation, given the overlap of the two samples.
#'
#' @param var For the default method, the population variance \eqn{S^2} on
#'   each occasion, one value for both or one per occasion. One of `var`,
#'   `sd`, `p` and `r` is given. For a `svyplan_prec` object, a precision
#'   result from [prec_change()].
#' @param ... Arguments passed to methods. An unused argument is an error.
#' @param sd Population standard deviation on each occasion, an alternative
#'   to `var`.
#' @param p The two occasion proportions, `c(p1, p2)`, an alternative to
#'   `var`. The occasion variances are then \eqn{Np(1-p)/(N-1)}, the finite
#'   population variance of [n_prop()], and the change is \eqn{p_2 - p_1},
#'   so `change` is an error.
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
#'   possibly negative. Required with a `cv` or `rmoe` target, which are
#'   defined relative to it.
#' @param moe Margin of error of the change, the half-width of its
#'   confidence interval, in the unit of the change. Exactly one of `moe`,
#'   `cv` and `rmoe` is given.
#' @param cv Target standard error relative to the change, so `cv = 0.10`
#'   is a standard error of one tenth of the change. Requires `change`.
#' @param rmoe Target margin of error relative to the change,
#'   `moe / abs(change)`, so `rmoe = 0.25` is a 95 percent interval whose
#'   half-width is a quarter of the change. Requires `change`.
#' @param alpha Significance level, default 0.05.
#' @param N Population size, `Inf` (default) for no finite population
#'   correction. One value applies to both occasions. Two different values
#'   are accepted only at `overlap = 0`, where the occasions are independent
#'   and can be different populations, because a positive overlap requires
#'   samples drawn from one population.
#' @param deff Design effect of the change, positive, applied to the
#'   variance of the change and not to either occasion, as [prec_change()]
#'   describes.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\],
#'   1 by default. The size of each occasion is increased by the factor
#'   `1 / resp_rate`. It is the response of one round, not the attrition of
#'   a panel. The nonresponse section of [svyplan-package] defines the rate
#'   and what the adjustment assumes.
#' @param eligibility_rate Share of issued units in scope, such as dwellings
#'   found occupied, in (0, 1\], 1 by default. It applies to both occasions,
#'   and with a finite `N`, the population in scope is
#'   `N * eligibility_rate`.
#' @param eligible_per_unit Eligible units per sampled unit, a positive
#'   number, 1 by default, such as women aged 15 to 49 per household, which
#'   can exceed 1. It applies to both occasions. `n` and `N` stay in sampled
#'   units, and the precision is computed on the eligible respondents out of
#'   `N * eligibility_rate * eligible_per_unit` eligible units. Above 1,
#'   `deff` must include the correlation among the eligible units of one
#'   sampled unit, as the section on eligible units in [n_prop()] describes.
#' @param ratio Size of the first occasion relative to the second, so
#'   `ratio = 2` sizes a large baseline against a smaller follow-up. The
#'   default 1 gives equal occasions and a single size. Since `overlap` is
#'   measured against the first occasion, it cannot exceed `1 / ratio` when
#'   the first occasion is the larger.
#' @param overlap Fraction of the **responding** sample of the first
#'   occasion that is also in the second, in \eqn{[0, 1]}. `0` (default)
#'   drops the covariance and gives the size of two independent samples. `1`
#'   measures every responding unit of the first occasion again, a full panel
#'   when the occasions have the same size. A rotation pattern determines
#'   the issued overlap, `(D - 1) / D` between consecutive occasions of an
#'   in-for-`D` schedule, which [design_overlap()] computes at every lag, an
#'   occasion being a period of the rotation. The issued and responding
#'   overlaps are equal at full response only, as [overlap_model] states.
#' @param overlap_cor Correlation between the two occasions among the
#'   overlapping units, in \eqn{[0, 1]}. At the default 0 the covariance
#'   is zero. With independent draws, overlap can still affect the finite
#'   population correction. For proportions the two marginals bound the
#'   correlation. With positive overlap, a value above that bound is an
#'   error. For ratios use the correlation of the linearized variable.
#' @param overlap_draw How the shared units are drawn, `"fixed"` (default)
#'   for a fixed count drawn with the rest of the sample of each occasion,
#'   or `"independent"` for a retained panel completed on each occasion by a
#'   new sample drawn independently of it from the whole frame.
#'   [overlap_model] gives the variance under each.
#' @param df Degrees of freedom of the variance estimator of the planned
#'   design, typically the number of sampled PSUs minus the number of
#'   strata, as [design_df()] computes them. It replaces the normal quantile
#'   of the interval with a t quantile. `NULL` (default) applies no
#'   adjustment.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_n` object with `type = "change"`:
#' \describe{
#'   \item{`n`}{Whole gross sample size per occasion, one value for
#'     `ratio = 1` or two otherwise. The net size is
#'     `n * resp_rate * eligibility_rate * eligible_per_unit`.
#'     A respondent interviewed twice counts once on each occasion.
#'     `prec_change(x, solution = "continuous")` uses the continuous size.}
#'   \item{`continuous`}{The continuous solution, `n` before rounding and
#'     its `se`, `moe`, `cv` and `rmoe`.}
#'   \item{`se`, `moe`, `cv`, `rmoe`}{Precision of the design at that size,
#'     the values [prec_change()] reports for the same inputs. `cv` and
#'     `rmoe` are `NA` unless the change is known.}
#'   \item{`params`}{The validated inputs, with the target among `moe`,
#'     `cv` and `rmoe`. The dispersion is always stored as `var`, a pair, and
#'     `p` is also kept on the proportion scale. A ratio keeps `r`, its three
#'     moments and the `unit_relvar` of each occasion, `var` then being the
#'     variance of its linearized variable. `overlap_share` is the variance
#'     at `n` as a share of the variance of two independent samples of that
#'     size, finite population terms included.}
#' }
#'
#' @details
#' The estimate of change is the difference of the two occasion estimates,
#' each from the sample of that occasion. Composite estimators, which
#' also use the estimate of an earlier occasion, are out of scope.
#' [overlap_model] places the change among the estimates of a repeated
#' survey and gives the treatment of a ratio of totals. [prec_change()]
#' gives the variance.
#'
#' For net size \eqn{n_2} on the second occasion the variance is
#' \eqn{deff\,(A/n_2 + B)}{deff (A/n_2 + B)}. With positive fixed overlap,
#'
#' \deqn{A = v_1/r + v_2 - 2\,\mathrm{overlap}\,\rho\sqrt{v_1v_2},}{A = v_1/r + v_2 - 2 overlap rho sqrt(v_1v_2),}
#' \deqn{B = -\frac{v_1 + v_2 - 2\rho\sqrt{v_1v_2}}{N},}{B = -(v_1 + v_2 - 2 rho sqrt(v_1v_2))/N,}
#'
#' with \eqn{r} the `ratio`, \eqn{\rho} the `overlap_cor` and \eqn{N} the
#' eligible population `N * eligibility_rate * eligible_per_unit`.
#' With independent draws, \eqn{B} is the population term in [overlap_model].
#' At zero overlap the samples are independent,
#' \eqn{A = v_1/r + v_2} and \eqn{B = -v_1/N_1 - v_2/N_2}.
#' In each case \eqn{B} is constant in \eqn{n_2}, so the function solves
#' for the size directly.
#'
#' ## Attainable precision
#'
#' With positive fixed overlap, the number of distinct respondents cannot
#' exceed the eligible population, even if each sample fits separately.
#' With independent draws the bound applies separately to each part.
#' See [overlap_model] for both bounds.
#'
#' The requested ratio applies to the continuous sizes. The function
#' rounds each size up and adjusts the pair if necessary to attain the
#' target within the frame. The resulting ratio can differ from `ratio`.
#' The target must be attainable with whole sizes.
#'
#' Full overlap with unit correlation, at equal sizes and variances, gives a
#' change without sampling variance, since the same units are measured
#' twice. No size is then defined, and the function stops with an error
#' instead of returning zero.
#'
#' With equal sizes and full response, two censuses give zero variance
#' at zero or full overlap. With partial fixed overlap, unequal sizes or
#' incomplete response, some targets can be unattainable.
#'
#' @references
#' Kish, L. (1965). *Survey Sampling*. Wiley. Chapter 12.
#'
#' @family repeated survey functions
#' @seealso [prec_change()] for the inverse, [n_mean()] and [n_prop()] for a
#'   single occasion, and [power_mean()] and [power_prop()] for the same
#'   overlap in a hypothesis test.
#'
#' @examples
#' # Two independent occasions
#' n_change(var = 100, moe = 2)
#'
#' # A half-overlapping panel correlated 0.6 requires fewer units per occasion
#' n_change(var = 100, moe = 2, overlap = 0.5, overlap_cor = 0.6)
#'
#' # A 6-point rise in a proportion, resolved to within 2 points
#' n_change(p = c(0.30, 0.36), moe = 0.02)
#'
#' # The same target with an overlap of 0.75 between consecutive months
#' n_change(p = c(0.30, 0.36), moe = 0.02, overlap = 0.75, overlap_cor = 0.5)
#'
#' # A change in an unemployment rate between two quarters, to within half
#' # a point, with 80 percent of the sample shared
#' n_change(r = c(0.0615, 0.0646), cv_num = 4.9, cv_den = 0.73,
#'          component_cor = 0.15, moe = 0.005, overlap = 0.8,
#'          overlap_cor = 0.54)
#'
#' # Relative target, a margin of a quarter of the change
#' n_change(var = 100, change = 5, rmoe = 0.25)
#'
#' # A large baseline against a smaller follow-up
#' n_change(var = 100, moe = 2, ratio = 2)
#'
#' # With FPC, design effect, and response
#' n_change(var = 100, moe = 2, N = 20000, deff = 1.5, resp_rate = 0.8)
#'
#' # A small frame with a retained panel and independent new draws
#' n_change(var = 100, moe = 4, N = 400, overlap = 0.5, overlap_cor = 0.8,
#'          overlap_draw = "independent")
#'
#' @export
n_change <- function(var = NULL, ...) {
  if (!is.null(var)) {
    .refuse_result_as_input(var, "var", "n_change")
    .res <- .dispatch_plan(var, "var", n_change.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("n_change")
}

#' @rdname n_change
#' @export
n_change.default <- function(
  var = NULL,
  ...,
  sd = NULL,
  p = NULL,
  r = NULL,
  cv_num = NULL,
  cv_den = NULL,
  component_cor = NULL,
  change = NULL,
  moe = NULL,
  cv = NULL,
  rmoe = NULL,
  alpha = 0.05,
  N = Inf,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  ratio = 1,
  overlap = 0,
  overlap_cor = 0,
  overlap_draw = c("fixed", "independent"),
  df = NULL,
  plan = NULL
) {
  .check_target_range(moe, cv, rmoe, prop = !is.null(p))
  .plan <- .merge_plan_args(plan, n_change.default, match.call(), environment())
  if (!is.null(.plan)) {
    return(do.call(n_change.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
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
  check_precision(moe, cv, rmoe)
  check_alpha(alpha)
  check_deff(deff)
  check_resp_rate(resp_rate)
  rate <- resp_rate * eligibility_rate * eligible_per_unit
  check_scalar(ratio, "ratio")
  check_overlap(overlap)
  check_overlap_cor(overlap_cor)
  overlap_draw <- match.arg(overlap_draw)
  .check_overlap_N(overlap, N_frame)
  .check_overlap_n(overlap, ratio = ratio)
  .check_bernoulli_cor(inputs$p, overlap_cor, overlap)
  if (!is.null(df)) {
    check_df(df)
  }

  q <- .q_alpha(alpha, df)
  if (!is.null(cv)) {
    if (is.null(inputs$change)) {
      stop("'change' is required when 'cv' is specified", call. = FALSE)
    }
    if (inputs$change == 0) {
      stop(
        if (is.null(r)) {
          "'cv' is undefined at 'change' = 0"
        } else {
          "'cv' is undefined when r[1] equals r[2], since the change is zero"
        },
        call. = FALSE
      )
    }
    target_se <- cv * abs(inputs$change)
  } else {
    # On the ratio scale the engine works in units of `s`, so an absolute
    # margin is divided by it. A relative one is already scale-free.
    moe_used <- if (is.null(rmoe)) {
      moe / s
    } else {
      .moe_from_rmoe(rmoe, inputs$change, "change")
    }
    target_se <- moe_used / q
  }

  n <- .n_change_from_se(
    target_se,
    inputs$var_pair,
    N_pair,
    deff,
    rate,
    ratio,
    overlap,
    overlap_cor,
    overlap_draw
  )
  solved <- n
  n <- .census_size(n, if (length(n) == 1L) min(N_frame) else N_frame)

  n_vec <- if (length(n) == 1L) c(n, n) else n
  .check_attainable(
    n_vec[1L],
    N_frame[1L],
    resp_rate,
    eligibility_rate,
    eligible_per_unit
  )
  .check_attainable(
    n_vec[2L],
    N_frame[2L],
    resp_rate,
    eligibility_rate,
    eligible_per_unit
  )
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
  meets <- function(pair) {
    pr <- tryCatch(
      .prec_engine_change(
        pair,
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
      ),
      error = function(e) NULL
    )
    !is.null(pr) && pr$se <= target_se * (1 + 1e-9)
  }
  fits <- function(whole) {
    .check_gross_n(
      whole,
      N_frame,
      label = c("occasion 1", "occasion 2"),
      whole = TRUE
    )
    .check_overlap_n(overlap, n = whole)
    net <- rep_len(whole, 2L) * rate
    .check_overlap_frame(
      net[1L],
      net[2L],
      N_pair[1L],
      .frame_overlap(overlap, overlap_draw)
    )
  }
  whole <- .whole_pair(n, overlap, meets, fits, " per occasion", N_frame)
  .check_whole_size(n, fits, " per occasion", whole = whole)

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
    alpha = alpha,
    N = N,
    deff = deff,
    resp_rate = resp_rate,
    ratio = ratio,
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
  if (!is.null(moe)) {
    params$moe <- moe
  } else if (!is.null(rmoe)) {
    params$rmoe <- rmoe
  } else {
    params$cv <- cv
  }

  out <- .new_svyplan_n(
    n = n,
    type = "change",
    params = params,
    se = prec$se * s,
    moe = prec$moe * s,
    cv = prec$cv,
    whole = whole
  )
  out
}

#' @rdname n_change
#' @export
n_change.svyplan_prec <- function(
  var,
  ...,
  moe = NULL,
  cv = NULL,
  rmoe = NULL
) {
  .check_target_range(moe, cv, rmoe, prop = !is.null(var$params$p))
  x <- var
  if (x$type != "change") {
    stop("n_change requires a svyplan_prec of type 'change'", call. = FALSE)
  }
  par <- x$params
  if (is.null(moe) && is.null(cv) && is.null(rmoe)) {
    moe <- x$moe
  }
  args <- c(
    .repeated_scale_args(par, "change"),
    list(
      moe = moe,
      cv = cv,
      rmoe = rmoe,
      alpha = par$alpha,
      N = par$N,
      deff = par$deff,
      resp_rate = par$resp_rate,
      eligibility_rate = par[["eligibility_rate"]] %||% 1,
      eligible_per_unit = par[["eligible_per_unit"]] %||% 1,
      ratio = if (length(par$n) == 2L) par$n[1L] / par$n[2L] else 1,
      overlap = par$overlap,
      overlap_cor = par$overlap_cor,
      overlap_draw = par$overlap_draw,
      df = par$df
    )
  )
  do.call(n_change.default, .roundtrip_args(args, list(...), n_change.default))
}
