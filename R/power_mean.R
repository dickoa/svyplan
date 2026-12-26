#' Power analysis for means
#'
#' Computes the sample size, the power or the minimum detectable effect
#' (MDE) of a two-sample test of means. The quantity solved for is the one
#' of `n`, `power` and `effect` that is not given, and `power` is 0.80 when
#' `n` or `effect` is solved for.
#'
#' @param var Within-group population variance, a scalar for equal
#'   variances or a length-2 vector `c(var1, var2)`.
#' @param sd Population standard deviation, an alternative to `var`.
#'   Exactly one of `var` and `sd` is given.
#' @param effect Absolute difference in means, positive, or `NULL` to solve
#'   for the MDE.
#' @param n Per-group sample size, a scalar for equal groups or a length-2
#'   vector `c(n1, n2)`, or `NULL` to solve for it.
#' @param power Target power, in (0, 1), 0.80 by default. With both `n` and
#'   `effect` given, leave it out or `NULL` to solve for the power.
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
#'   decrease both matter, or `"one.sided"`, when only one direction does. A
#'   one-sided test requires a smaller sample for the same power.
#' @param ratio Allocation ratio `n1 / n2`, 1 by default, so `ratio = 2`
#'   gives group 1 twice the sample of group 2. It applies when `n` is
#'   solved, and with `n` given it is an error.
#' @param overlap Fraction of group 1 respondents also observed in group 2,
#'   in \eqn{[0, 1]}. With positive overlap both samples must come from
#'   one population. At zero overlap (default) the samples are independent
#'   and can come from different populations. See [prec_change()] for the
#'   distinction between independent and disjoint samples.
#' @param overlap_cor Correlation between occasions in \eqn{[0, 1]}.
#' @param overlap_draw How the shared units are drawn, `"fixed"` (default)
#'   for a fixed count drawn with the rest of the sample of each occasion,
#'   or `"independent"` for a retained panel completed on each occasion by a
#'   new sample drawn independently of it from the whole frame. It changes
#'   only the finite population terms, as [overlap_model] describes.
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
#'   \item{`effect`}{Effect size (difference in means).}
#'   \item{`type`}{`"mean"`.}
#'   \item{`solved`}{Which quantity was solved for
#'     (`"n"`, `"power"`, or `"mde"`).}
#'   \item{`params`}{List of input parameters.}
#' }
#'
#' @details
#' An effect stated as Cohen's d, a standardized effect size, converts as
#' `effect = d * sqrt(mean(var))`.
#'
#' With an infinite population, the variance of the difference is
#' \eqn{deff\,V/n_2}{deff V/n_2}, where \eqn{n_2} is the net size of
#' group 2 and
#'
#' \deqn{V = \sigma^2_1 / r + \sigma^2_2 - 2 \cdot \text{overlap} \cdot
#'   \rho \cdot \sigma_1 \sigma_2}{V = sigma^2_1 / r + sigma^2_2 - 2 * overlap * rho * sigma_1 sigma_2}
#'
#' where `r` is the allocation ratio n1/n2 (default 1). When `var` is
#' scalar and `ratio = 1`, this simplifies to the familiar
#' `V = 2 * var * (1 - overlap * overlap_cor)`.
#'
#' With fixed positive overlap, the covariance has a single \eqn{1/N}, as
#' [overlap_model] derives, so the population terms cancel at
#' `overlap_cor = 1` with equal sizes and variances.
#'
#' With positive fixed overlap the union of the responding samples
#' cannot exceed the eligible population, even at zero correlation.
#' With independent draws the bounds apply separately, as in
#' [overlap_model]. The same bounds apply to supplied and solved sizes.
#' The function rounds each size up and adjusts the pair if necessary
#' to attain the target power within the frame. The resulting ratio
#' can differ from `ratio`.
#'
#' ## Normal approximation
#'
#' Critical values and power are computed from the standard normal, not
#' from a t distribution with an estimated denominator. No degrees of
#' freedom enter, and the variance is treated as known. This is the
#' convention for survey-scale samples, where the two agree closely, and it
#' allows `deff` and a finite `N` to enter the variance directly. At a small
#' `n`, the sizes are smaller than those of [stats::power.t.test()], which
#' uses a noncentral t and applies when the difference matters.
#'
#' A `df` argument, as in [n_prop()], [n_mean()] and [n_alloc()], is an
#' error. There the quantile is the half-width of a confidence interval, and
#' a t quantile replaces the normal one directly. Here it is a normal deviate
#' for an alternative, and a t-based power calculation is a different
#' procedure.
#'
#' @references
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). *Practical Tools for
#' Designing and Weighting Survey Samples*, 2nd ed. Springer. Chapter 4.
#'
#' Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley.
#'
#' @family power analysis functions
#' @seealso [power_prop()] for proportions, [power_did()] for
#'   difference-in-differences, [n_mean()] for estimation precision.
#'   With `overlap` set, this is the two-occasion change of one population:
#'   [n_change()] and [prec_change()] size and evaluate the same quantity as
#'   an estimate with a margin of error rather than as a test, and
#'   [design_overlap()] derives the overlap from a rotation schedule.
#'   [overlap_model] states the overlap model the repeated-survey functions
#'   share.
#'
#' @examples
#' # Sample size to detect a difference of 5 with variance 100
#' power_mean(100, effect = 5)
#'
#' # Power given n = 200
#' power_mean(100, effect = 5, n = 200, power = NULL)
#'
#' # MDE with n = 500
#' power_mean(100, n = 500)
#'
#' # With design effect
#' power_mean(100, effect = 5, deff = 1.5)
#'
#' # Unequal group variances
#' power_mean(c(80, 120), effect = 5)
#'
#' # Allocation ratio 2:1
#' power_mean(100, effect = 5, ratio = 2)
#' # Households per group when the outcome is measured on about 2.6 women
#' # in each
#' power_mean(effect = 0.5, var = 16, deff = 1.8, eligible_per_unit = 2.6)
#' @export
power_mean <- function(var = NULL, ...) {
  if (!is.null(var)) {
    .res <- .dispatch_plan(var, "var", power_mean.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("power_mean")
}

#' @rdname power_mean
#' @export
power_mean.default <- function(
  var = NULL,
  ...,
  sd = NULL,
  effect = NULL,
  n = NULL,
  power = 0.80,
  alpha = 0.05,
  N = Inf,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  alternative = c("two.sided", "one.sided"),
  ratio = 1,
  overlap = 0,
  overlap_cor = 0,
  overlap_draw = c("fixed", "independent"),
  plan = NULL
) {
  if (missing(power) && !is.null(n) && !is.null(effect)) {
    power <- NULL
  }
  .plan <- .merge_plan_args(
    plan,
    power_mean.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(power_mean.default, c(.plan, list(...))))
  }
  .stop_power_df(...)
  .check_unused_dots(...)
  alternative <- match.arg(alternative)
  var <- .resolve_var(var, sd)
  var_pair <- .as_pair(var, "var")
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

  null_count <- is.null(effect) + is.null(n) + is.null(power)
  if (null_count != 1L) {
    stop(
      "leave exactly one of 'n', 'power', or 'effect' as NULL",
      call. = FALSE
    )
  }

  if (!is.null(effect)) {
    check_scalar(effect, "effect")
  }
  if (!is.null(n)) {
    n <- .check_power_n(n)
    .check_overlap_n(overlap, n = n)
  } else {
    .check_overlap_n(overlap, ratio = ratio)
  }
  if (!is.null(power)) {
    check_proportion(power, "power")
  }
  if (!is.null(power) && (is.null(n) || is.null(effect))) {
    .check_power_target(power, alpha)
  }

  z_a <- .z_alpha(alpha, alternative)

  params <- list(
    var = var,
    alpha = alpha,
    N = N,
    deff = deff,
    resp_rate = resp_rate,
    alternative = alternative,
    ratio = ratio,
    overlap = overlap,
    overlap_cor = overlap_cor,
    overlap_draw = overlap_draw
  )
  if (eligibility_rate != 1) {
    params$eligibility_rate <- eligibility_rate
  }
  if (eligible_per_unit != 1) {
    params$eligible_per_unit <- eligible_per_unit
  }

  if (is.null(n)) {
    params$effect <- effect
    params$power <- power
    r <- ratio
    V_r <- .diff_var_fpc(
      c(r, 1),
      var_pair,
      c(Inf, Inf),
      1,
      overlap,
      overlap_cor,
      overlap_draw
    )
    .check_change_variance(V_r)
    power_n2 <- function(n2) {
      n_vec <- if (r == 1) c(n2, n2) else c(r * n2, n2)
      n_eff <- n_vec * rate
      V_d <- .diff_var_fpc(
        n_eff,
        var_pair,
        N_pair,
        deff,
        overlap,
        overlap_cor,
        overlap_draw
      )
      V_d <- .safe_variance(V_d, "difference variance")
      .normal_power(effect, sqrt(V_d), alpha, alternative)
    }

    if (alternative == "one.sided" && all(is.infinite(N_pair))) {
      z_b <- qnorm(power)
      n2 <- (z_a + z_b)^2 * V_r * deff / effect^2 / rate
      n2 <- max(n2, 2, 2 / r)
    } else {
      n2 <- .solve_n2_from_power(
        power,
        power_n2,
        N_pair,
        r,
        rate,
        overlap = .frame_overlap(overlap, overlap_draw),
        N_frame = N_frame
      )
    }
    n0 <- if (r == 1) n2 else c(r * n2, n2)
    power_of <- function(pair) {
      V_d <- tryCatch(
        .safe_variance(
          .diff_var_fpc(
            rep_len(pair, 2L) * rate,
            var_pair,
            N_pair,
            deff,
            overlap,
            overlap_cor,
            overlap_draw
          ),
          "difference variance"
        ),
        error = function(e) NULL
      )
      if (is.null(V_d)) {
        NA_real_
      } else {
        .normal_power(effect, sqrt(V_d), alpha, alternative)
      }
    }
    meets <- function(pair) isTRUE(power_of(pair) >= power - 1e-9)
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
    whole <- .whole_pair(n0, overlap, meets, fits, " per group", N_frame)
    .check_whole_size(n0, fits, " per group", whole = whole)
    achieved_power <- power_n2(n2)

    out <- .new_svyplan_power(
      n = n0,
      power = achieved_power,
      effect = effect,
      type = "mean",
      solved = "n",
      params = params
    )
    .store_solutions(
      out,
      list(
        n = if (length(n0) == 2L) whole else .whole_count(n0),
        power = power_of(whole)
      )
    )
  } else if (is.null(power)) {
    params$effect <- effect
    params$n <- n
    n_vec <- if (length(n) == 1L) c(n, n) else n
    .check_gross_n(n_vec, N_frame, label = c("group 1", "group 2"))
    n_eff <- n_vec * rate

    V_d <- .diff_var_fpc(
      n_eff,
      var_pair,
      N_pair,
      deff,
      overlap,
      overlap_cor,
      overlap_draw
    )
    V_d <- .safe_variance(V_d, "difference variance")
    if (V_d == 0) {
      pw <- 1
    } else {
      se <- sqrt(V_d)
      pw <- pnorm(abs(effect) / se - z_a)
      if (alternative == "two.sided") {
        pw <- pw + pnorm(-abs(effect) / se - z_a)
      }
      pw <- min(pw, 1)
    }

    .new_svyplan_power(
      n = n,
      power = pw,
      effect = effect,
      type = "mean",
      solved = "power",
      params = params
    )
  } else {
    params$n <- n
    params$power <- power
    n_vec <- if (length(n) == 1L) c(n, n) else n
    .check_gross_n(n_vec, N_frame, label = c("group 1", "group 2"))
    n_eff <- n_vec * rate

    V_d <- .diff_var_fpc(
      n_eff,
      var_pair,
      N_pair,
      deff,
      overlap,
      overlap_cor,
      overlap_draw
    )
    V_d <- .safe_variance(V_d, "difference variance")
    se <- sqrt(V_d)
    mde <- .solve_normal_mde(
      power,
      se,
      alpha,
      alternative,
      census = any(n_eff >= N_pair)
    )

    .new_svyplan_power(
      n = n,
      power = power,
      effect = mde,
      type = "mean",
      solved = "mde",
      params = params
    )
  }
}
