#' Power analysis for proportions
#'
#' Computes the sample size, the power or the minimum detectable effect
#' (MDE) of a two-sample test of proportions. The quantity solved for is
#' the one of `n`, `power` and `p2` that is not given, and `power` is 0.80
#' when `n` or `p2` is solved for.
#'
#' @param p1 Baseline proportion, in (0, 1).
#' @param p2 Alternative proportion, in (0, 1), or `NULL` to solve for the
#'   minimum detectable effect (MDE). A decrease and an increase of the
#'   same size do not have the same power, because the variance depends on
#'   the proportion, and `direction` selects the change to detect.
#' @param n Per-group sample size, measured as gross units drawn and bounded
#'   by the corresponding finite `N`, or `NULL` to solve for it. A scalar
#'   for equal groups, or a length-2 vector `c(n1, n2)` for unequal groups.
#' @param power Target power, in (0, 1), 0.80 by default. With both `n` and
#'   `p2` given, leave it out or `NULL` to solve for the power.
#'   When the sample size or the MDE is solved, it must exceed `alpha`, the
#'   power at zero effect.
#' @param alpha Significance level, default 0.05.
#' @param N Population size for the finite population correction. A scalar
#'   applies to both groups, and a length-2 vector `c(N1, N2)` gives the size
#'   of each group. `Inf` applies no correction to that group. A finite `N`
#'   compares the two finite populations. Omit it when the test concerns a
#'   wider population or a process, as in the evaluation of a program.
#' @param deff Design effect of the estimated difference, and not of one
#'   group, positive. A value below 1 is valid for an efficient design, such
#'   as stratified sampling with Neyman allocation.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\],
#'   1 by default. The required sample size is increased by the factor
#'   `1 / resp_rate`. The nonresponse section of [svyplan-package] defines
#'   the rate.
#' @param eligibility_rate Share of issued units in scope, such as dwellings
#'   found occupied, in (0, 1\], 1 by default. With a finite `N`, the
#'   population in scope is `N * eligibility_rate`, as the nonresponse
#'   section of [svyplan-package] describes.
#' @param eligible_per_unit Eligible units per sampled unit, a positive
#'   number, 1 by default, such as children under five per household, which
#'   can exceed 1. `n` and `N` stay in sampled units, and the precision of
#'   each group is computed on its eligible respondents out of
#'   `N * eligibility_rate * eligible_per_unit` eligible units. Above 1,
#'   `deff` must include the correlation among the eligible units of one
#'   sampled unit, as the section on eligible units in [n_prop()]
#'   describes.
#' @param alternative `"two.sided"` (default), when an increase and a
#'   decrease both matter, or `"one.sided"`, when only one direction does,
#'   such as a reduction of stunting. A one-sided test requires a smaller
#'   sample for the same power.
#' @param direction Change to detect when `p2` is solved for. `"both"`
#'   (default) returns the smallest change detected as a decrease and as an
#'   increase, and `"decrease"` or `"increase"` the smallest change in that
#'   direction, as for a one-sided test. Near 0 or 1, one direction can
#'   have no solution, and under `"both"` a warning states it. With `p2`
#'   given, it is an error.
#' @param ratio Allocation ratio `n1 / n2`, 1 by default, so `ratio = 2`
#'   gives group 1 twice the sample of group 2. It applies when `n` is
#'   solved, and with `n` given it is an error.
#' @param overlap Fraction of group 1 respondents also observed in group 2,
#'   in \eqn{[0, 1]}. Positive overlap requires `method = "wald"`.
#' @param overlap_cor Correlation between occasions in \eqn{[0, 1]}.
#' @param overlap_draw How the shared units are drawn, `"fixed"` (default)
#'   for a fixed count drawn with the rest of the sample of each occasion,
#'   or `"independent"` for a retained panel completed on each occasion by a
#'   new sample drawn independently of it from the whole frame. It changes
#'   only the finite population terms, as [overlap_model] describes.
#' @param method Variance method: `"wald"` (default), `"arcsine"`, or
#'   `"logodds"`. The arcsine square-root transform is variance-stabilizing.
#'   The log-odds transform is not, because its variance still depends on the
#'   proportion. Both are alternatives to the Wald calculation near a
#'   boundary (Valliant, 2018, sections 4.3.4 and 4.3.5).
#' @param plan Optional [svyplan()] object providing design defaults.
#' @param ... Arguments passed to methods. An unused argument is an error.
#'
#' @return A `svyplan_power` object with components:
#' \describe{
#'   \item{`n`}{Per-group sample size (scalar or length-2 for unequal groups), in
#'     whole units when solved for.}
#'   \item{`power`}{Achieved power.}
#'   \item{`continuous`}{When solving for `n`, the continuous solution, `n`
#'     before rounding and `power` at those sizes.}
#'   \item{`effect`}{Difference in proportions (`abs(p2 - p1)`).}
#'   \item{`detectable`}{When solving for the MDE, the detectable second
#'     proportions, named `decrease` and `increase`.}
#'   \item{`type`}{`"proportion"`.}
#'   \item{`solved`}{Which quantity was solved for
#'     (`"n"`, `"power"`, or `"mde"`).}
#'   \item{`params`}{List of input parameters.}
#' }
#'
#' @details
#' ## Choosing a method
#'
#' \describe{
#'   \item{`"wald"` (default)}{Wald test, for proportions from 0.2 to 0.8.
#'     The only method that accepts a panel `overlap`.}
#'   \item{`"arcsine"`}{Test on the arcsine scale, whose variance
#'     \eqn{1/(4n)} is approximately constant in \eqn{p}, so it is more
#'     accurate when either proportion is below 0.15 or above 0.85.}
#'   \item{`"logodds"`}{Log-odds (logit) test with separate null and
#'     alternative variances, also for rare or extreme proportions, from
#'     Valliant et al. (2018), equations 4.23 and 4.24.}
#' }
#'
#' For proportions from 0.2 to 0.8, all three methods give similar
#' results. Near a boundary, the arcsine and log-odds calculations do not
#' use the untransformed Wald scale, but their operating characteristics
#' still depend on the design and the planning values.
#'
#' ## Null variance convention
#'
#' `method = "wald"` uses the unpooled variance
#' \eqn{p_1 q_1 / n_1 + p_2 q_2 / n_2} for both the critical value and the
#' power shift. [stats::power.prop.test()] instead evaluates the critical
#' value under the null, using the pooled variance
#' \eqn{\bar{p} \bar{q} (1/n_1 + 1/n_2)}{pbar qbar (1/n_1 + 1/n_2)} with
#' \eqn{\bar{p} = (p_1 + p_2) / 2}{pbar = (p_1 + p_2) / 2}. In this example the sizes differ
#' by less than one percent.
#'
#' ```r
#' power_prop(p1 = 0.3, p2 = 0.4, power = 0.8)$continuous$n   # 353.2
#' power.prop.test(p1 = 0.3, p2 = 0.4, power = 0.8)$n   # 355.9
#' ```
#'
#' With unequal groups the sizes differ more. For `p1 = 0.05`, `p2 = 0.10`
#' and `ratio = 0.2`, `"wald"` gives 206 and 1,029, and a pooled test needs
#' 279 and 1,395. When the analysis uses a pooled test, plan with equal
#' groups or verify the power of that test.
#'
#' The unpooled form is used here because the package reports that variance
#' everywhere else. It is the same expression that `deff`, the
#' finite population correction, and `resp_rate` act on in [n_prop()] and
#' [prec_prop()], so a power calculation and a precision calculation for the
#' same design stay on one scale. The pooled form has no finite-population
#' analogue that keeps that correspondence.
#'
#' `method = "logodds"` has a pooled null, because the statistic it tests
#' has one. It compares the log-odds difference with a critical value
#' computed under the null and a power shift computed under the alternative,
#' rejecting when
#'
#' \deqn{|\mathrm{logit}(\hat p_1) - \mathrm{logit}(\hat p_2)|
#'   > z_{\alpha} \sqrt{V_0},}{|logit(phat_1) - logit(phat_2)| > z_alpha sqrt(V_0),}
#'
#' with the two variances
#'
#' \deqn{V_0 = d \left( \frac{f_1}{n_1 \bar{p} \bar{q}}
#'                    + \frac{f_2}{n_2 \bar{p} \bar{q}} \right),}{V_0 = d ( f_1/(n_1 pbar qbar) + f_2/(n_2 pbar qbar) ),}
#' \deqn{V_A = d \left( \frac{f_1}{n_1 p_1 q_1}
#'                    + \frac{f_2}{n_2 p_2 q_2} \right),}{V_A = d ( f_1/(n_1 p_1 q_1) + f_2/(n_2 p_2 q_2) ),}
#'
#' where \eqn{d} is `deff` and \eqn{f_i} the finite population correction of
#' group \eqn{i}. Under the null the two groups share one proportion, and the
#' estimator of it is the pooled one, so \eqn{\bar{p}}{pbar} is the
#' **sample-size-weighted** mean
#'
#' \deqn{\bar{p} = \frac{n_1 p_1 + n_2 p_2}{n_1 + n_2}
#'               = \frac{r p_1 + p_2}{r + 1},}{pbar = (n_1 p_1 + n_2 p_2)/(n_1 + n_2) = (r p_1 + p_2)/(r + 1),}
#'
#' with \eqn{r} the allocation `ratio`. At `ratio = 1` this is
#' \eqn{(p_1 + p_2) / 2}. At other ratios, the weighted and unweighted nulls
#' give materially different sizes, because the larger group moves the
#' pooled null toward its own proportion. The size and the power are both
#' computed with this \eqn{\bar{p}}{pbar}, so `power_prop()` is its own
#' inverse under any allocation.
#'
#' ## Normal approximation
#'
#' All three methods compute critical values and power from the standard
#' normal, with no degrees-of-freedom correction and the variance treated
#' as known. This is the convention for survey-scale samples, and it allows
#' `deff`, a finite `N` and `resp_rate` to enter the variance directly.
#' The choice of `method` concerns the accuracy in \eqn{p}, not in \eqn{n}.
#' `"arcsine"` and `"logodds"` improve the normal approximation for an
#' extreme proportion, but none of the three is exact at a small `n`. Under
#' `"logodds"`, the alternative variance grows without bound as `p2`
#' approaches 0 or 1, while the null variance stays bounded. The two-sided
#' power then approaches 1 at a small `n`, through rejections in the wrong
#' direction (0.95 at `n = 5`, `p1 = 0.5`, `p2 = 0.9999`). Such a result is
#' outside the range of the approximation, which requires
#' `n * p2 * (1 - p2)` not to be small. A warning is given when the computed
#' probability of a rejection in the wrong direction exceeds `alpha / 2`.
#'
#' A `df` argument, as in [n_prop()], [n_mean()] and [n_alloc()], is an
#' error. There the quantile is the half-width of a confidence interval, and
#' a t quantile replaces the normal one directly. Here it is a normal deviate
#' for an alternative, and a t-based power calculation is a different
#' procedure.
#'
#' ## Overlap on a finite frame
#'
#' With positive fixed overlap the union of the responding samples
#' cannot exceed the eligible population, even at zero correlation.
#' With independent draws the bounds apply separately, as in
#' [overlap_model]. The same bounds apply to supplied and solved sizes.
#' The function rounds each size up and adjusts the pair if necessary
#' to attain the target power within the frame. The resulting ratio
#' can differ from `ratio`.
#'
#' @references
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). *Practical Tools for
#' Designing and Weighting Survey Samples*, 2nd ed. Springer. Chapter 4.
#'
#' Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley.
#'
#' @family power analysis functions
#' @seealso [power_mean()] for continuous outcomes, [power_did()] for
#'   difference-in-differences, [n_prop()] for estimation precision.
#'   With `overlap` set, this is the two-occasion change of one population:
#'   [n_change()] and [prec_change()] size and evaluate the same quantity as
#'   an estimate with a margin of error rather than as a test, and
#'   [design_overlap()] derives the overlap from a rotation schedule.
#'   [overlap_model] states the overlap model the repeated-survey functions
#'   share.
#'
#' @examples
#' # Sample size to detect a change of 5 percentage points from 30 percent
#' power_prop(p1 = 0.30, p2 = 0.35)
#'
#' # Power given n = 500
#' power_prop(p1 = 0.30, p2 = 0.35, n = 500, power = NULL)
#'
#' # MDE with n = 1000
#' power_prop(p1 = 0.30, n = 1000)
#' power_prop(p1 = 0.30, n = 1000, direction = "decrease")
#'
#' # Arcsine transform for a low proportion
#' power_prop(p1 = 0.15, p2 = 0.18, alternative = "one.sided",
#'            method = "arcsine")
#'
#' # Log-odds transform
#' power_prop(p1 = 0.15, p2 = 0.18, alternative = "one.sided",
#'            method = "logodds")
#'
#' # Allocation ratio 2:1
#' power_prop(p1 = 0.30, p2 = 0.35, ratio = 2)
#' # Households per round to detect a change in a child indicator, with
#' # about 0.45 children under five per household
#' power_prop(p1 = 0.30, p2 = 0.25, deff = 1.5, resp_rate = 0.9,
#'            eligible_per_unit = 0.45)
#' @export
power_prop <- function(p1, ...) {
  if (!missing(p1)) {
    .res <- .dispatch_plan(p1, "p1", power_prop.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("power_prop")
}

#' @rdname power_prop
#' @export
power_prop.default <- function(
  p1,
  ...,
  p2 = NULL,
  n = NULL,
  power = 0.80,
  alpha = 0.05,
  N = Inf,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  alternative = c("two.sided", "one.sided"),
  direction = c("both", "increase", "decrease"),
  ratio = 1,
  overlap = 0,
  overlap_cor = 0,
  overlap_draw = c("fixed", "independent"),
  method = c("wald", "arcsine", "logodds"),
  plan = NULL
) {
  if (missing(power) && !is.null(n) && !is.null(p2)) {
    power <- NULL
  }
  .plan <- .merge_plan_args(
    plan,
    power_prop.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(power_prop.default, c(.plan, list(...))))
  }
  .stop_power_df(...)
  .check_unused_dots(...)
  check_proportion(p1, "p1")
  alternative <- match.arg(alternative)
  direction <- match.arg(direction)
  method <- match.arg(method)
  check_alpha(alpha)
  N_pair <- .check_power_N(N)
  check_deff(deff)
  check_overlap(overlap)
  check_overlap_cor(overlap_cor)
  overlap_draw <- match.arg(overlap_draw)
  .check_overlap_N(overlap, N_pair)
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  N_frame <- N_pair
  for (N_arm in N_frame) {
    check_eligible_population(N_arm, eligible_per_unit, eligibility_rate)
  }
  # Eligible respondents per issued unit against the eligible population.
  # Issued units stay bounded by the frame, N_frame.
  N_pair <- N_pair * (eligibility_rate * eligible_per_unit)
  rate <- resp_rate * eligibility_rate * eligible_per_unit
  ratio <- .resolve_ratio(n, ratio)

  if (method != "wald" && overlap > 0) {
    stop("overlap is only supported with method = 'wald'", call. = FALSE)
  }

  null_count <- is.null(p2) + is.null(n) + is.null(power)
  if (null_count != 1L) {
    stop("leave exactly one of 'n', 'power', or 'p2' as NULL", call. = FALSE)
  }

  if (!is.null(p2)) {
    check_proportion(p2, "p2")
    if (direction != "both") {
      stop(
        "'direction' applies when 'p2' is solved for, and 'p2' already gives the change",
        call. = FALSE
      )
    }
  }
  if (!is.null(n)) {
    n <- .check_power_n(n)
    .check_overlap_n(overlap, n = n)
    n_pair <- rep_len(n, 2L) * rate
    .check_overlap_frame(
      n_pair[1L],
      n_pair[2L],
      N_pair[1L],
      .frame_overlap(overlap, overlap_draw)
    )
  } else {
    .check_overlap_n(overlap, ratio = ratio)
  }
  if (!is.null(power)) {
    check_proportion(power, "power")
  }
  if (!is.null(power) && (is.null(n) || is.null(p2))) {
    .check_power_target(power, alpha)
  }
  if (method == "wald" && !is.null(p2)) {
    .check_bernoulli_cor(c(p1, p2), overlap_cor, overlap)
  }

  params <- list(
    p1 = p1,
    alpha = alpha,
    N = N,
    deff = deff,
    resp_rate = resp_rate,
    alternative = alternative,
    ratio = ratio,
    overlap = overlap,
    overlap_cor = overlap_cor,
    overlap_draw = overlap_draw,
    method = method
  )
  if (eligibility_rate != 1) {
    params$eligibility_rate <- eligibility_rate
  }
  if (eligible_per_unit != 1) {
    params$eligible_per_unit <- eligible_per_unit
  }

  if (is.null(n)) {
    if (p1 == p2) {
      stop("'p1' and 'p2' must differ", call. = FALSE)
    }
    params$p2 <- p2
    params$power <- power

    res <- switch(
      method,
      wald = .power_prop_n_wald(
        p1,
        p2,
        power,
        alpha,
        N_pair,
        deff,
        alternative,
        overlap,
        overlap_cor,
        overlap_draw,
        ratio,
        rate,
        N_frame
      ),
      arcsine = .power_prop_n_arcsine(
        p1,
        p2,
        power,
        alpha,
        N_pair,
        deff,
        alternative,
        ratio,
        rate,
        N_frame
      ),
      logodds = .power_prop_n_logodds(
        p1,
        p2,
        power,
        alpha,
        N_pair,
        deff,
        alternative,
        ratio,
        rate,
        N_frame
      )
    )

    power_at <- function(n_eff) {
      switch(
        method,
        wald = .power_prop_power_wald(
          p1,
          p2,
          n_eff,
          alpha,
          N_pair,
          deff,
          alternative,
          overlap,
          overlap_cor,
          overlap_draw
        ),
        arcsine = .power_prop_power_arcsine(
          p1,
          p2,
          n_eff,
          alpha,
          N_pair,
          deff,
          alternative
        ),
        logodds = .power_prop_power_logodds(
          p1,
          p2,
          n_eff,
          alpha,
          N_pair,
          deff,
          alternative
        )
      )
    }
    meets <- function(pair) {
      pw <- tryCatch(power_at(pair * rate), error = function(e) NULL)
      !is.null(pw) && pw >= power - 1e-9
    }
    fits <- function(whole) {
      .check_gross_n(
        whole,
        N_frame,
        label = c("group 1", "group 2"),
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
    whole <- .whole_pair(res, overlap, meets, fits, " per group", N_frame)
    .check_whole_size(res, fits, " per group", whole = whole)
    achieved_power <- power_at(res * rate)
    if (method == "logodds") {
      .warn_logodds_direction(
        p1,
        p2,
        whole * rate,
        alpha,
        N_pair,
        deff,
        alternative
      )
    }

    out <- .new_svyplan_power(
      n = res,
      power = achieved_power,
      effect = abs(p1 - p2),
      type = "proportion",
      solved = "n",
      params = params
    )
    .store_solutions(
      out,
      list(
        n = if (length(res) == 2L) whole else .whole_count(res),
        power = power_at(rep_len(whole, length(res)) * rate)
      )
    )
  } else if (is.null(power)) {
    if (p1 == p2) {
      stop("'p1' and 'p2' must differ", call. = FALSE)
    }
    params$p2 <- p2
    params$n <- n
    .check_gross_n(
      if (length(n) == 1L) c(n, n) else n,
      N_frame,
      label = c("group 1", "group 2")
    )
    n_eff <- n * rate

    res <- switch(
      method,
      wald = .power_prop_power_wald(
        p1,
        p2,
        n_eff,
        alpha,
        N_pair,
        deff,
        alternative,
        overlap,
        overlap_cor,
        overlap_draw
      ),
      arcsine = .power_prop_power_arcsine(
        p1,
        p2,
        n_eff,
        alpha,
        N_pair,
        deff,
        alternative
      ),
      logodds = .power_prop_power_logodds(
        p1,
        p2,
        n_eff,
        alpha,
        N_pair,
        deff,
        alternative
      )
    )
    if (method == "logodds") {
      .warn_logodds_direction(
        p1,
        p2,
        n_eff,
        alpha,
        N_pair,
        deff,
        alternative
      )
    }

    .new_svyplan_power(
      n = n,
      power = res,
      effect = abs(p1 - p2),
      type = "proportion",
      solved = "power",
      params = params
    )
  } else {
    params$n <- n
    params$power <- power
    .check_gross_n(
      if (length(n) == 1L) c(n, n) else n,
      N_frame,
      label = c("group 1", "group 2")
    )
    n_eff <- n * rate

    res <- switch(
      method,
      wald = .power_prop_mde_wald(
        p1,
        n_eff,
        power,
        alpha,
        N_pair,
        deff,
        alternative,
        overlap,
        overlap_cor,
        overlap_draw
      ),
      arcsine = .power_prop_mde_arcsine(
        p1,
        n_eff,
        power,
        alpha,
        N_pair,
        deff,
        alternative
      ),
      logodds = .power_prop_mde_logodds(
        p1,
        n_eff,
        power,
        alpha,
        N_pair,
        deff,
        alternative
      )
    )

    res <- .power_prop_detectable(p1, res, direction)
    params$direction <- direction
    if (method == "logodds") {
      .warn_logodds_direction(
        p1,
        res$detectable,
        n_eff,
        alpha,
        N_pair,
        deff,
        alternative
      )
    }

    .new_svyplan_power(
      n = n,
      power = power,
      effect = abs(p1 - res$p2),
      type = "proportion",
      solved = "mde",
      params = c(params, list(p2 = res$p2)),
      detectable = res$detectable
    )
  }
}

## Wald internals

.power_prop_n_wald <- function(
  p1,
  p2,
  power,
  alpha,
  N_pair,
  deff,
  alternative,
  overlap,
  overlap_cor,
  overlap_draw,
  ratio,
  resp_rate,
  N_frame = N_pair
) {
  z_a <- .z_alpha(alpha, alternative)
  z_b <- qnorm(power)
  icc <- abs(p1 - p2)
  q1 <- 1 - p1
  q2 <- 1 - p2
  ov_term <- 2 * overlap * overlap_cor * sqrt(p1 * q1 * p2 * q2)

  r <- ratio
  power_n2 <- function(n2) {
    n_eff <- if (r == 1) c(n2, n2) else c(r * n2, n2)
    n_eff <- n_eff * resp_rate
    .power_prop_power_wald(
      p1,
      p2,
      n_eff,
      alpha,
      N_pair,
      deff,
      alternative,
      overlap,
      overlap_cor,
      overlap_draw
    )
  }
  if (alternative == "one.sided" && all(is.infinite(N_pair))) {
    V_r <- p1 * q1 / r + p2 * q2 - ov_term
    n2 <- (z_a + z_b)^2 * V_r * deff / icc^2 / resp_rate
    n2 <- max(n2, 2, 2 / r)
  } else {
    n2 <- .solve_n2_from_power(
      power,
      power_n2,
      N_pair,
      r,
      resp_rate,
      overlap = .frame_overlap(overlap, overlap_draw),
      N_frame = N_frame
    )
  }
  if (r == 1) n2 else c(r * n2, n2)
}

.power_prop_power_wald <- function(
  p1,
  p2,
  n_eff,
  alpha,
  N_pair,
  deff,
  alternative,
  overlap,
  overlap_cor,
  overlap_draw
) {
  n_vec <- if (length(n_eff) == 1L) c(n_eff, n_eff) else n_eff

  z_a <- .z_alpha(alpha, alternative)
  icc <- abs(p1 - p2)

  V_d <- .diff_var_fpc(
    n_vec,
    .bernoulli_var(c(p1, p2), N_pair),
    N_pair,
    deff,
    overlap,
    overlap_cor,
    overlap_draw
  )
  V_d <- .safe_variance(V_d, "difference variance")
  if (V_d == 0) {
    return(1)
  }

  se <- sqrt(V_d)
  pw <- pnorm(icc / se - z_a)
  if (alternative == "two.sided") {
    pw <- pw + pnorm(-icc / se - z_a)
  }
  min(pw, 1)
}

.power_prop_mde_wald <- function(
  p1,
  n_eff,
  power,
  alpha,
  N_pair,
  deff,
  alternative,
  overlap,
  overlap_cor,
  overlap_draw
) {
  n_vec <- if (length(n_eff) == 1L) c(n_eff, n_eff) else n_eff
  if (
    all(vapply(
      seq_len(2L),
      function(i) {
        .fpc_factor_prop(n_vec[i], N_pair[i]) == 0
      },
      logical(1L)
    ))
  ) {
    .stop_census_mde()
  }

  target_fn <- function(p2) {
    .power_prop_power_wald(
      p1,
      p2,
      n_eff,
      alpha,
      N_pair,
      deff,
      alternative,
      overlap,
      overlap_cor,
      overlap_draw
    ) -
      power
  }

  eps <- 1e-8
  feasible <- .bernoulli_cor_interval(p1, overlap_cor, overlap)
  ## At p1 power is alpha, below any target, so the brackets start there and
  ## reach an alternative however close a large sample puts it.
  side_root <- function(far) {
    f_near <- target_fn(p1)
    f_far <- target_fn(far)
    if (!is.finite(f_near) || !is.finite(f_far) || f_far < 0) {
      return(NA_real_)
    }
    if (f_far == 0) {
      return(far)
    }
    uniroot(target_fn, sort(c(p1, far)), tol = 1e-15)$root
  }
  lo <- max(eps, feasible[1L])
  hi <- min(1 - eps, feasible[2L])
  c(
    decrease = if (lo < p1) side_root(lo) else NA_real_,
    increase = if (hi > p1) side_root(hi) else NA_real_
  )
}

## Arcsine internals

.power_prop_n_arcsine <- function(
  p1,
  p2,
  power,
  alpha,
  N_pair,
  deff,
  alternative,
  ratio,
  resp_rate,
  N_frame = N_pair
) {
  z_a <- .z_alpha(alpha, alternative)
  z_b <- qnorm(power)
  diff_phi <- asin(sqrt(p1)) - asin(sqrt(p2))

  r <- ratio
  power_n2 <- function(n2) {
    n_eff <- if (r == 1) c(n2, n2) else c(r * n2, n2)
    n_eff <- n_eff * resp_rate
    .power_prop_power_arcsine(p1, p2, n_eff, alpha, N_pair, deff, alternative)
  }
  if (alternative == "one.sided" && all(is.infinite(N_pair))) {
    n2 <- ((z_a + z_b) / abs(diff_phi))^2 * deff * (1 / r + 1) / 4
    n2 <- n2 / resp_rate
    n2 <- max(n2, 2, 2 / r)
  } else {
    n2 <- .solve_n2_from_power(
      power,
      power_n2,
      N_pair,
      r,
      resp_rate,
      N_frame = N_frame
    )
  }
  if (r == 1) n2 else c(r * n2, n2)
}

.power_prop_power_arcsine <- function(
  p1,
  p2,
  n_eff,
  alpha,
  N_pair,
  deff,
  alternative
) {
  n_vec <- if (length(n_eff) == 1L) c(n_eff, n_eff) else n_eff

  z_a <- .z_alpha(alpha, alternative)
  diff_phi <- asin(sqrt(p1)) - asin(sqrt(p2))

  fpc1 <- .fpc_factor_prop(n_vec[1], N_pair[1])
  fpc2 <- .fpc_factor_prop(n_vec[2], N_pair[2])
  se_phi <- sqrt(deff * (fpc1 / (4 * n_vec[1]) + fpc2 / (4 * n_vec[2])))

  if (se_phi == 0) {
    return(1)
  }

  z_test <- abs(diff_phi) / se_phi - z_a
  pw <- pnorm(z_test)
  if (alternative == "two.sided") {
    pw <- pw + pnorm(-abs(diff_phi) / se_phi - z_a)
  }
  min(pw, 1)
}

.power_prop_mde_arcsine <- function(
  p1,
  n_eff,
  power,
  alpha,
  N_pair,
  deff,
  alternative
) {
  n_vec <- if (length(n_eff) == 1L) c(n_eff, n_eff) else n_eff
  fpc1 <- .fpc_factor_prop(n_vec[1], N_pair[1])
  fpc2 <- .fpc_factor_prop(n_vec[2], N_pair[2])
  se_phi <- sqrt(deff * (fpc1 / (4 * n_vec[1]) + fpc2 / (4 * n_vec[2])))
  if (se_phi == 0) {
    .stop_census_mde()
  }
  mde_phi <- .solve_normal_mde(power, se_phi, alpha, alternative)

  phi1 <- asin(sqrt(p1))
  at <- function(phi) {
    p2 <- if (phi >= 0 && phi <= pi / 2) sin(phi)^2 else NA_real_
    if (is.na(p2) || p2 <= 0 || p2 >= 1 || p2 == p1) NA_real_ else p2
  }
  c(decrease = at(phi1 - mde_phi), increase = at(phi1 + mde_phi))
}

## Log-odds internals

.power_prop_n_logodds <- function(
  p1,
  p2,
  power,
  alpha,
  N_pair,
  deff,
  alternative,
  ratio,
  resp_rate,
  N_frame = N_pair
) {
  z_a <- .z_alpha(alpha, alternative)
  z_b <- qnorm(power)
  q1 <- 1 - p1
  q2 <- 1 - p2
  diff_phi <- log(p1 / q1) - log(p2 / q2)
  # Allocation-weighted pooled null. resp_rate is common and cancels.
  p_bar <- (ratio * p1 + p2) / (ratio + 1)
  q_bar <- 1 - p_bar

  r <- ratio
  power_n2 <- function(n2) {
    n_eff <- if (r == 1) c(n2, n2) else c(r * n2, n2)
    n_eff <- n_eff * resp_rate
    .power_prop_power_logodds(p1, p2, n_eff, alpha, N_pair, deff, alternative)
  }
  if (alternative == "one.sided" && all(is.infinite(N_pair))) {
    V0_coeff <- (1 / r + 1) / (p_bar * q_bar)
    VA_coeff <- 1 / (r * p1 * q1) + 1 / (p2 * q2)
    ## A nonpositive root means every size reaches the power.
    root <- max(0, z_a * sqrt(V0_coeff) + z_b * sqrt(VA_coeff))
    n2 <- (root / abs(diff_phi))^2 * deff / resp_rate
    n2 <- max(n2, 2, 2 / r)
  } else {
    n2 <- .solve_n2_from_power(
      power,
      power_n2,
      N_pair,
      r,
      resp_rate,
      N_frame = N_frame
    )
  }
  if (r == 1) n2 else c(r * n2, n2)
}

.power_prop_power_logodds <- function(
  p1,
  p2,
  n_eff,
  alpha,
  N_pair,
  deff,
  alternative
) {
  tails <- .power_prop_tails_logodds(
    p1,
    p2,
    n_eff,
    alpha,
    N_pair,
    deff,
    alternative
  )
  min(sum(tails), 1)
}

#' Probabilities of a log-odds rejection in the right and wrong directions
#' @keywords internal
#' @noRd
.power_prop_tails_logodds <- function(
  p1,
  p2,
  n_eff,
  alpha,
  N_pair,
  deff,
  alternative
) {
  n_vec <- if (length(n_eff) == 1L) c(n_eff, n_eff) else n_eff

  z_a <- .z_alpha(alpha, alternative)
  q1 <- 1 - p1
  q2 <- 1 - p2
  diff_phi <- log(p1 / q1) - log(p2 / q2)
  # Weighted by the realized sizes, which agrees with the size path's 'ratio'.
  p_bar <- (n_vec[1] * p1 + n_vec[2] * p2) / (n_vec[1] + n_vec[2])
  q_bar <- 1 - p_bar

  fpc1 <- .fpc_factor_prop(n_vec[1], N_pair[1])
  fpc2 <- .fpc_factor_prop(n_vec[2], N_pair[2])

  V0 <- deff *
    (fpc1 / (n_vec[1] * p_bar * q_bar) + fpc2 / (n_vec[2] * p_bar * q_bar))
  VA <- deff * (fpc1 / (n_vec[1] * p1 * q1) + fpc2 / (n_vec[2] * p2 * q2))

  if (VA == 0) {
    return(c(right = 1, wrong = 0))
  }

  z_test <- (abs(diff_phi) - z_a * sqrt(V0)) / sqrt(VA)
  pw <- pnorm(z_test)
  wrong <- 0
  if (alternative == "two.sided") {
    wrong <- pnorm((-abs(diff_phi) - z_a * sqrt(V0)) / sqrt(VA))
  }
  c(right = unname(pw), wrong = unname(wrong))
}

#' Warn when a log-odds power includes rejections in the wrong direction
#'
#' Under the null hypothesis a two-sided test rejects in each direction with
#' probability `alpha / 2`. A larger probability in the wrong direction under
#' the alternative comes from the variance of the normal approximation.
#' `p2` can have several alternatives, and the largest probability is stated.
#' @keywords internal
#' @noRd
.warn_logodds_direction <- function(
  p1,
  p2,
  n_eff,
  alpha,
  N_pair,
  deff,
  alternative
) {
  p2 <- p2[!is.na(p2)]
  wrong <- vapply(
    p2,
    function(p) {
      .power_prop_tails_logodds(
        p1,
        p,
        n_eff,
        alpha,
        N_pair,
        deff,
        alternative
      )[["wrong"]]
    },
    numeric(1L)
  )
  i <- which.max(wrong)
  if (wrong[i] <= alpha / 2) {
    return(invisible(NULL))
  }
  p <- c(p1, p2[i])
  .signal_logodds_direction(sprintf(
    "with probability %.2g, above 'alpha / 2'. The smallest expected cell count is %.2g",
    wrong[i],
    min(rep_len(n_eff, 2L) * pmin(p, 1 - p))
  ))
}

#' @keywords internal
#' @noRd
.signal_logodds_direction <- function(detail) {
  warning(warningCondition(
    paste0(
      "method = \"logodds\" computes a rejection in the wrong direction ",
      detail,
      ". The normal approximation can be unreliable at this size, so verify the power of the planned test by simulation"
    ),
    class = "svyplan_warning_logodds_direction"
  ))
}

.power_prop_mde_logodds <- function(
  p1,
  n_eff,
  power,
  alpha,
  N_pair,
  deff,
  alternative
) {
  n_vec <- if (length(n_eff) == 1L) c(n_eff, n_eff) else n_eff
  if (
    all(vapply(
      seq_len(2L),
      function(i) {
        .fpc_factor_prop(n_vec[i], N_pair[i]) == 0
      },
      logical(1L)
    ))
  ) {
    .stop_census_mde()
  }

  target_fn <- function(p2) {
    .power_prop_power_logodds(p1, p2, n_eff, alpha, N_pair, deff, alternative) -
      power
  }

  eps <- 1e-8

  # Power along p2 is not monotone. It peaks and falls back toward the edges,
  # so each side is bracketed between p1 and its peak.
  side_root <- function(near, far) {
    if (abs(far - near) <= eps) {
      return(NA_real_)
    }
    peak <- stats::optimize(
      target_fn,
      sort(c(near, far)),
      maximum = TRUE,
      tol = eps
    )
    top <- if (target_fn(far) > peak$objective) far else peak$maximum
    f_near <- target_fn(near)
    f_top <- target_fn(top)
    if (!is.finite(f_near) || !is.finite(f_top) || f_near >= 0 || f_top < 0) {
      return(NA_real_)
    }
    uniroot(target_fn, sort(c(near, top)), tol = 1e-15)$root
  }
  c(decrease = side_root(p1, eps), increase = side_root(p1, 1 - eps))
}

#' The detectable alternatives in the directions asked for
#'
#' `found` has the alternative below and above `p1`, `NA` where no
#' alternative reaches the power. The effect is the larger change, which is
#' detected in either direction.
#' @keywords internal
#' @noRd
.power_prop_detectable <- function(p1, found, direction) {
  asked <- if (direction == "both") c("decrease", "increase") else direction
  found <- found[asked]
  none <- is.na(found)
  if (all(none)) {
    stop(
      if (direction == "both") {
        "no detectable alternative exists for the given n and power"
      } else {
        sprintf("no detectable %s exists for the given n and power", direction)
      },
      call. = FALSE
    )
  }
  if (any(none)) {
    warning(
      sprintf(
        "no %s from 'p1' reaches the power at this 'n', so 'effect' applies to the %s only",
        asked[none],
        asked[!none]
      ),
      call. = FALSE
    )
  }
  change <- abs(found - p1)
  largest <- max(change, na.rm = TRUE)
  p2 <- found[!none & change >= largest - 1e-9]
  list(p2 = unname(p2[length(p2)]), detectable = found)
}
