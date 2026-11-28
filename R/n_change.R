#' Sample size for a change between two occasions
#'
#' Compute the sample size per occasion required to estimate the change in a
#' mean, a proportion or a ratio of totals between two occasions of the same
#' population with a
#' specified margin of error or coefficient of variation, given how far the
#' two samples overlap.
#'
#' @param var For the default method: the population variance \eqn{S^2} on
#'   each occasion, one value for both or one per occasion. Estimate from a
#'   pilot study, a previous round, or published data. Supply this, `p` or
#'   `r`. For `svyplan_prec` objects: a precision result from
#'   [prec_change()].
#' @param ... Additional arguments passed to methods. Unused arguments are rejected.
#' @param sd Population standard deviation on each occasion, an alternative
#'   spelling of `var`. Supply exactly one of `var` or `sd`.
#' @param p The two occasion proportions, `c(p1, p2)`, as an alternative to
#'   `var`. The occasion variances are then \eqn{Np(1-p)/(N-1)}, the same
#'   finite population variance [n_prop()] uses, and the change is
#'   \eqn{p_2 - p_1}, so `change` is determined and must not be supplied.
#'   Sizing for a change in a proportion is the ordinary case for a repeated
#'   household survey tracking an indicator.
#' @param r The two occasion ratios of totals, `c(r1, r2)`, each
#'   `mean(y) / mean(x)` as in [n_ratio()], as an alternative to `var` and
#'   `p`. The change is \eqn{r_2 - r_1}, so `change` is determined and must
#'   not be supplied. See the section on a ratio of totals.
#' @param cv_num Coefficient of variation of the ratio's numerator
#'   variable, one value for both occasions or one per occasion. Used with
#'   `r` only.
#' @param cv_den Coefficient of variation of the ratio's denominator
#'   variable, one value for both occasions or one per occasion. Used with
#'   `r` only.
#' @param component_cor Correlation between the ratio's numerator and
#'   denominator on one unit, in \eqn{[-1, 1]}, one value or one per
#'   occasion. Used with `r` only. It is not `overlap_cor`, which
#'   correlates the occasions.
#' @param change Expected change, \eqn{\mu_2 - \mu_1}, on the `var` scale. It
#'   may be negative. Required when `cv` or `rmoe` is specified, both being
#'   defined against it. Determined by `p` on the proportion scale.
#' @param moe Desired margin of error on the change, the half-width of its
#'   confidence interval, in the units the change is measured in. Specify
#'   exactly one of `moe`, `cv`, or `rmoe`.
#' @param cv Target standard error relative to the change, so `cv = 0.10`
#'   asks for a standard error one tenth of the change being measured.
#'   Requires `change`. Specify exactly one of `moe`, `cv`, or `rmoe`.
#' @param rmoe Target margin of error relative to the change, so
#'   `rmoe = 0.25` asks for a 95 percent interval whose half-width is a
#'   quarter of the change. It is `moe / abs(change)` and requires `change`.
#'   Specify exactly one of `moe`, `cv`, or `rmoe`.
#' @param alpha Significance level, default 0.05.
#' @param N Population size. `Inf` (default) means no finite population
#'   correction. One value covers both occasions, and two are accepted only at
#'   `overlap = 0`, where the occasions are independent and may legitimately
#'   be different populations. A positive `overlap` requires a single `N`,
#'   since units can only be shared by samples drawn from one population.
#' @param deff Design effect multiplier (> 0), applied to the variance of
#'   the change rather than to either occasion separately. See Details.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\].
#'   Default 1 (no adjustment). Each occasion's size is inflated by
#'   `1 / resp_rate`. It is a single round's response, not attrition across a
#'   panel. See the nonresponse section of [svyplan-package] for what the rate
#'   counts and what this adjustment does and does not claim.
#' @param eligibility_rate Share of issued units in scope, such as dwellings
#'   found occupied, in (0, 1\]. Default 1. It applies to both occasions, and
#'   with a finite `N` the population in scope is `N * eligibility_rate`. See
#'   the nonresponse section of [svyplan-package].
#' @param eligible_per_unit Eligible units per sampled unit, a positive
#'   number, default 1, such as women aged 15 to 49 per household, and it can
#'   exceed 1. It applies to both occasions. `n` and `N` stay in sampled
#'   units, while the precision is computed on the eligible respondents out
#'   of `N * eligibility_rate * eligible_per_unit` eligible units. Above 1,
#'   `deff` must carry the correlation among the eligible units of one
#'   sampled unit. See the section on eligible units in [n_prop()].
#' @param ratio Size of the first occasion relative to the second, so
#'   `ratio = 2` sizes a large baseline against a smaller follow-up. Default
#'   1, equal occasions, which returns a single size. Because `overlap` is
#'   measured against the first occasion it cannot exceed `1 / ratio` once
#'   the first occasion is the larger.
#' @param overlap Fraction of the first occasion's **responding** sample
#'   carried into the second, in \eqn{[0, 1]}. `0` (default) drops the
#'   covariance entirely and reproduces the two-independent-samples size. `1`
#'   means every responding unit of the first occasion is measured again,
#'   which is a full panel when the occasions are the same size. A rotation
#'   pattern determines the issued figure, `(D - 1) / D` between consecutive
#'   occasions of an in-for-`D` schedule, and [design_overlap()] computes it
#'   at every lag, an occasion there being a period of the rotation. The two are the same number at full response only. See
#'   [prec_change()] on what a response rate below 1 does to this reading.
#' @param overlap_cor Correlation between the two occasions among the
#'   overlapping units, in \eqn{[0, 1]}. Default 0, which makes overlap
#'   worthless, since it is the product `overlap * overlap_cor` that reduces
#'   the size, so a full panel of uncorrelated measurements saves nothing. On the
#'   proportion scale two Bernoulli marginals bound the correlation they can
#'   have, and a value above that bound is rejected. For a ratio it is the
#'   correlation of the ratio's linearized variable. See the section on a
#'   ratio of totals.
#' @param overlap_draw How the shared units are drawn, `"fixed"` (default)
#'   for a fixed count drawn with the rest of each occasion's sample, or
#'   `"independent"` for a retained panel topped up on each occasion by a
#'   fresh sample drawn independently of it from the whole frame. See
#'   [overlap_model] for the variance under each.
#' @param df Degrees of freedom of the variance estimator the planned design
#'   will have, typically sampled PSUs minus strata, and available from
#'   [design_df()]. It switches the interval quantile from normal to t.
#'   `NULL` (default) applies no adjustment.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_n` object with `type = "change"`:
#' \describe{
#'   \item{`n`}{Required size per occasion, continuous and gross. It already
#'     carries `deff` and the `1 / (resp_rate * eligibility_rate)` inflation, so
#'     it counts the units to release on each occasion, not the completed
#'     interviews. A single value when `ratio = 1`, otherwise one per occasion.
#'     `$n` and `as.double()` keep the unrounded value, which is what makes the
#'     round trip through [prec_change()] exact, whereas `print()` rounds up to
#'     the whole units you would field. A positive overlap means the occasions
#'     are not disjoint, so the number of distinct units sampled is less than
#'     the sum. The number of interviews is not, since a shared unit is
#'     interviewed on both occasions.}
#'   \item{`se`, `moe`, `cv`, `rmoe`}{Precision the design achieves at that
#'     size, the same values [prec_change()] reports for the same inputs.
#'     `cv` and `rmoe` are `NA` unless the change is known.}
#'   \item{`params`}{The validated inputs, including whichever of `moe`,
#'     `cv`, or `rmoe` was the target. Dispersion is always stored as `var`,
#'     a pair, and `p` is kept as well when the proportion scale was used.
#'     A ratio keeps `r`, its three moments and the `unit_relvar` of each
#'     occasion, `var` then being the variance of its linearized variable.
#'     `overlap_share` is the variance at `n` as a share of the variance of
#'     two independent samples of that size, finite-population terms
#'     included.}
#' }
#'
#' @details
#' ## Level or change
#'
#' A repeated survey publishes three things, and each is sized by its own
#' function. The level at one occasion is [n_mean()] or [n_prop()] and is a
#' function of that occasion's size alone. The change between two occasions
#' is this function, which overlap improves while the covariance it induces
#' is positive (see the finite population case below). The average of
#' several
#' occasions is [n_pooled()], which overlap works against, because the
#' covariance it induces is subtracted in a difference and added in a sum. A
#' design serving more than one of the three takes the largest of the three
#' requirements, since none dominates.
#'
#' The estimate of change is the difference of the two occasion estimates,
#' each from its own occasion's sample. Composite estimators, which also
#' carry forward an earlier occasion's estimate, are out of scope.
#'
#' The change variance is \eqn{A/n_2 + B} in the net second-occasion size,
#' where
#'
#' \deqn{A = v_1/r + v_2 - 2\,\mathrm{overlap}\,\rho\sqrt{v_1v_2}, \qquad
#'       B = -\frac{v_1 + v_2 - 2\rho\sqrt{v_1v_2}}{N},}{A = v_1/r + v_2 - 2 overlap rho sqrt(v_1v_2), B = -(v_1 + v_2 - 2 rho sqrt(v_1v_2))/N,}
#'
#' with \eqn{r} the `ratio`, \eqn{\rho} the `overlap_cor` and \eqn{N} the
#' population in scope, `N * eligibility_rate`. The finite
#' population terms collect into \eqn{B}, a constant no sample size can
#' move, so the target inverts in closed form rather than by search. Both
#' coefficients are written above for a positive `overlap`. At
#' `overlap = 0` the covariance is dropped entirely, so
#' \eqn{A = v_1/r + v_2} and \eqn{B = -v_1/N_1 - v_2/N_2}, which is what
#' lets the two occasions come from different populations. See
#' [prec_change()] for the variance itself and for the piecewise statement.
#'
#' Overlap and correlation only ever act together. At `overlap_cor = 0` the
#' size is what two independent samples would need whatever the overlap, and
#' the two arguments are worth setting from the same evidence. A rotation
#' pattern fixes `overlap`, and a previous round of the same survey is what
#' identifies `overlap_cor`.
#'
#' The design effect is that of the change, not of either occasion. A
#' clustered design revisiting the same clusters has a smaller one than a
#' design that reclusters between occasions, because the cluster effects
#' partly cancel in the difference. Passing an occasion's design effect
#' here therefore over-sizes a design that keeps its clusters.
#'
#' ## A ratio of totals
#'
#' A ratio \eqn{R = \bar Y / \bar X}{R = Ybar / Xbar}, such as an
#' unemployment rate, enters through its linearized variable
#' \eqn{z = (y - Rx)/\bar X}{z = (y - R x) / Xbar}, whose variance on each
#' occasion is \eqn{R^2 L}, with \eqn{L} the unit relative variance
#' [n_ratio()] reports. That variance takes the place of `var` in every
#' formula here and is what `params$var` records. `overlap_cor` is then the
#' correlation of \eqn{z} between the occasions, not of the numerator. The
#' two are close when the denominator is stable, as for an unemployment
#' rate over a steady labor force, and the first can be derived from the
#' cross-occasion correlations of the two components where those are known.
#' `deff` is the design effect of the change in \eqn{z}.
#'
#' ## When no size is enough, and when any size is
#'
#' At positive overlap, the two responding samples must fit their shared
#' finite population. A target whose required sizes violate
#' `n1_net + n2_net - overlap * n1_net <= N` is unattainable at the stated
#' overlap, even if each individual sample fits. The whole sizes are the
#' smallest whole pair that reaches the target and fits the frame, which
#' can sit below the rounded-up sizes, and a target no such pair reaches
#' is unattainable too. Increase overlap or relax the precision target.
#' See [prec_change()] for the variance and bound.
#'
#' Two boundaries are worth knowing before reading a result. Full overlap
#' with unit correlation at equal sizes and variances leaves the change with
#' no sampling variance at all, since the same units are measured twice, so no
#' size is identified and the function says so rather than returning zero.
#'
#' At a finite `N` with equal occasions and full response, at zero or full
#' overlap, the requirement rises toward `N` but never past it, because two
#' censuses of one population measure the change exactly. Every target is
#' attainable there, and a demanding one simply returns a near-census.
#' Between the two, the union of the samples, `(2 - overlap) * n`, must
#' still fit in `N`, so a demanding target can be unattainable. Unequal
#' occasions or a response rate below 1 remove the guarantee at any
#' overlap, since the size released is then larger than the sample carrying
#' the precision, and a target beyond reach is reported as unattainable.
#'
#' ## Sizing for a change, a level, or an average
#'
#' Overlap improves a change and does nothing for the level at a single
#' occasion, which is a function of that occasion's size alone. A fresh
#' sample each round is not the reverse of this. It does nothing for the
#' level either, and the two designs give the same single-occasion
#' precision at the same size. What overlap does work against is an
#' estimate pooled across occasions, an annual average of quarterly rounds
#' say, because the covariance it induces is subtracted in a difference and
#' added in a sum. That holds while the covariance is positive, which needs
#' the overlap to exceed the sampling fraction when `N` is finite. See
#' [prec_pooled()] for the boundary. A design serving more than one of the
#' three is sized by
#' taking the largest of `n_change()`, [n_pooled()] and the corresponding
#' [n_mean()] or [n_prop()] requirement, since none dominates.
#'
#' @references
#' Kish, L. (1965). *Survey Sampling*. Wiley. Chapter 12.
#'
#' @family repeated survey functions
#' @seealso [prec_change()] for the inverse (compute precision from a size),
#'   [n_mean()] and [n_prop()] for a single occasion, [power_mean()] and
#'   [power_prop()] to frame the same overlap as a hypothesis test.
#'
#' @examples
#' # Two independent occasions
#' n_change(var = 100, moe = 2)
#'
#' # A half-overlapping panel correlated 0.6 needs fewer units per occasion
#' n_change(var = 100, moe = 2, overlap = 0.5, overlap_cor = 0.6)
#'
#' # A 6-point rise in a proportion, resolved to within 2 points
#' n_change(p = c(0.30, 0.36), moe = 0.02)
#'
#' # The same target under a consecutive-month CPS-style overlap of 0.75
#' n_change(p = c(0.30, 0.36), moe = 0.02, overlap = 0.75, overlap_cor = 0.5)
#'
#' # A change in an unemployment rate between two quarters, to within half
#' # a point, with 80 percent of the sample shared
#' n_change(r = c(0.0615, 0.0646), cv_num = 4.9, cv_den = 0.73,
#'          component_cor = 0.15, moe = 0.005, overlap = 0.8,
#'          overlap_cor = 0.54)
#'
#' # Relative target: resolve the change to within a quarter of itself
#' n_change(var = 100, change = 5, rmoe = 0.25)
#'
#' # A large baseline against a smaller follow-up
#' n_change(var = 100, moe = 2, ratio = 2)
#'
#' # With FPC, design effect, and response
#' n_change(var = 100, moe = 2, N = 20000, deff = 1.5, resp_rate = 0.8)
#'
#' # A small frame with a retained panel and independent fresh draws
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
  .plan <- .merge_plan_args(plan, n_change.default, match.call(), environment())
  if (!is.null(.plan)) {
    return(do.call(n_change.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  N_frame <- .check_power_N(N)
  check_eligible_per_unit(eligible_per_unit)
  check_eligible_population(N_frame, eligible_per_unit, eligibility_rate)
  N_pair <- N_frame * eligibility_rate * eligible_per_unit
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
  .check_overlap_N(overlap, N_pair)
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
    cv = prec$cv
  )
  if (length(n) == 2L) {
    out$n_int <- whole
  }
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
