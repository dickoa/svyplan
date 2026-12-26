#' Precision of the average of several occasions
#'
#' Computes the standard error, margin of error and coefficient of
#' variation of the equal-weight average of several occasions of a repeated
#' survey, such as an annual average of quarterly rounds, given the size of
#' each occasion and the overlap between occasions. [n_pooled()] computes
#' the size per occasion for a target.
#'
#' @param var For the default method, the population variance \eqn{S^2} on
#'   one occasion, the same on every occasion. Give exactly one of `var`,
#'   `sd`, `p` and `r`. For a `svyplan_n` object, a size result from
#'   [n_pooled()], whose inputs are reused.
#' @param ... For a `svyplan_n` object, arguments of the default method that
#'   replace the stored values. An unused argument is an error.
#' @param solution For a fit, the solution assessed, `"integer"` (default),
#'   the design in whole units, or `"continuous"`, the sizes before the
#'   whole-unit requirement. Not with a size given in `...`.
#' @param n Size per occasion, the units issued on each occasion.
#' @param occasions Number of occasions in the average, at least 2.
#' @param sd Population standard deviation on one occasion, an alternative
#'   to `var`.
#' @param p The proportion being averaged, an alternative to `var`. The
#'   variance on one occasion is then
#'   \eqn{N_{elig} p(1-p)/(N_{elig}-1)}{N_elig p(1-p)/(N_elig-1)}, with
#'   \eqn{N_{elig}}{N_elig} the eligible population defined in Details, as in [prec_prop()]. `mean` is
#'   then `p` and must not be supplied.
#' @param r The ratio of totals being averaged, `mean(y) / mean(x)` as in
#'   [n_ratio()], the same on every occasion, an alternative to `var` and
#'   `p`. `mean` is then `r` and must not be supplied. See the section on a
#'   ratio of totals.
#' @param cv_num Coefficient of variation of the numerator variable of the
#'   ratio. Used with `r` only.
#' @param cv_den Coefficient of variation of the denominator variable of the
#'   ratio. Used with `r` only.
#' @param component_cor Correlation between the numerator and the
#'   denominator of the ratio on one unit, in \eqn{[-1, 1]}. Used with `r`
#'   only. It is not `overlap_cor`, which correlates the occasions.
#' @param mean The level being averaged, on the scale of `var`. Required only
#'   for `cv` and `rmoe`, which are `NA` without it.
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
#'   - one number per lag, `occasions - 1` numbers, so `overlap[1]` is the
#'     overlap of consecutive occasions;
#'   - a [design_overlap()] result. The result for a rotation is an issued
#'     overlap and requires `resp_rate = 1`. The result for a rotating
#'     [n_panel()] plan is an overlap between respondents and is accepted at
#'     any `resp_rate`. See the section on issued and responding overlap.
#'
#'   `0` (default) makes the occasions independent, and the pooled variance
#'   is then the variance of one occasion divided by `occasions`.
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
#'   See the section on drawing the shared units.
#' @param df Degrees of freedom of the variance estimator of the planned
#'   design, typically sampled PSUs minus strata, as [design_df()] returns
#'   them for a plan. A finite `df` replaces the normal quantile by the t
#'   quantile. `NULL` (default) treats the variance as known.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_prec` object with `type = "pooled"`:
#' \describe{
#'   \item{`se`}{Standard error of the pooled estimate.}
#'   \item{`moe`}{Margin of error, `q * se`, with `q` the normal quantile
#'     `qnorm(1 - alpha / 2)`, or the t quantile `qt(1 - alpha / 2, df)`
#'     with `df`.}
#'   \item{`cv`}{Standard error relative to the level, `se / abs(mean)`. `NA`
#'     when the level is unknown or zero.}
#'   \item{`rmoe`}{Margin of error relative to the level, `moe / abs(mean)`,
#'     `NA` when `cv` is.}
#'   \item{`params`}{The validated inputs. The dispersion is stored as
#'     `var`. `overlap` and `overlap_cor` have one entry per lag in any
#'     input form, with the `overlap_basis` they were resolved under. A
#'     [design_overlap()] input is kept as `overlap_rotation`. For a ratio,
#'     `params` keeps `r`, its three moments and its `unit_relvar`, and
#'     `var` is the variance of the linearized variable.}
#' }
#'
#' No value is rounded, so the continuous `n` of an [n_pooled()] result
#' reproduces its `se`, `moe`, `cv` and `rmoe`. For a result `res` of
#' [n_pooled()], `prec_pooled(res)` gives the precision of the whole size to
#' issue, `res$n`.
#'
#' @details
#' The estimand is the equal-weight mean of the occasion estimates,
#' \eqn{\bar y = T^{-1}\sum_t \bar y_t}{ybar = (1/T) sum_t ybar_t}. It is
#' neither a pooled variance nor the combination of the rotation groups of
#' one occasion, which [n_panel()] describes.
#'
#' Let \eqn{T} be the number of occasions, \eqn{n_{net}}{n_net} the net
#' size `n * resp_rate * eligibility_rate * eligible_per_unit`,
#' \eqn{N_{elig}}{N_elig} the eligible population
#' `N * eligibility_rate * eligible_per_unit`, and \eqn{o_m} and
#' \eqn{\rho_m} the overlap and the correlation at lag \eqn{m}. Under
#' `overlap_draw = "fixed"`, the occasion means have
#'
#' \deqn{Var(\bar y_t) = \frac{S^2}{n_{net}}\Big(1 - \frac{n_{net}}{N_{elig}}\Big),}{Var(ybar_t) = S^2/n_net (1 - n_net/N_elig),}
#' \deqn{Cov_m = \rho_m S^2\Big(\frac{o_m}{n_{net}} - \frac{c_m}{N_{elig}}\Big),}{Cov_m = rho_m S^2 (o_m/n_net - c_m/N_elig),}
#'
#' the covariance that [prec_change()] uses for a difference, with
#' \eqn{c_m} defined in the section on a rotation and a numeric overlap. Their
#' average has the variance
#'
#' \deqn{V = \frac{deff}{T^2}\Big[\,T\,Var(\bar y_t)
#'       + 2\sum_{m=1}^{T-1}(T-m)\,Cov_m\Big].}{V = (deff/T^2) [ T Var(ybar_t) + 2 sum_m (T - m) Cov_m ].}
#'
#' `deff` is therefore the design effect of the pooled estimate, which in
#' general differs from the design effect of one occasion. Two cases bound
#' \eqn{V}. Fresh samples on every occasion give
#' \eqn{Var(\bar y_t)/T}{Var(ybar_t)/T}. A full panel with correlation 1
#' gives \eqn{Var(\bar y_t)}{Var(ybar_t)}, since the same units are
#' measured on every occasion.
#'
#' ## A rotation and a numeric overlap
#'
#' A lag at which the occasions share no unit enters according to the type
#' of `overlap`, not its values.
#'
#' - With a numeric `overlap`, \eqn{c_m = 1} when \eqn{o_m > 0} and
#'   \eqn{c_m = 0} otherwise. A lag of zero overlap has zero covariance,
#'   population term included, as for independent samples. [prec_change()]
#'   applies the same rule at `overlap = 0`.
#' - With a [design_overlap()] result, the cohorts of the rotation are drawn
#'   without replacement from each other, and \eqn{c_m = 1} at every lag.
#'   Under `overlap_draw = "fixed"`, a lag that shares no unit keeps the
#'   population term
#'   \eqn{-\rho_m S^2/N}{-rho_m S^2/N} of two disjoint samples. This covers
#'   the gap of a rotation such as `"2-2-2"`, the lags past the life of a
#'   cohort, and a horizon too short for any lag to share a unit.
#'
#' The two readings differ on a small frame. With `var = 1`, `N = 8`,
#' `n = 4`, three occasions and `overlap_cor = 1`, `design_overlap("2-2-2")`
#' gives a pooled variance of 1/72, the value of an exact enumeration of the
#' rotation, and the numeric `c(0.5, 0)` it resolves to gives 1/24.
#' `as.numeric()` on the result keeps only the numeric reading. The result
#' is stored as `params$overlap_rotation`, and [n_pooled()], [prec_pooled()]
#' and [predict()] pass it back unless `overlap` is replaced. The type of
#' the replacement then decides.
#'
#' ## A ratio of totals
#'
#' A ratio enters through its linearized variable, as [overlap_model]
#' describes, and `overlap_cor` and `cor_decay` give the correlation of that
#' variable between occasions. A ratio whose level changes between occasions
#' is outside the model, as is a mean whose level changes.
#'
#' The estimand is the equal-weight average of the occasion ratios. The
#' ratio of the pooled totals,
#' \eqn{\sum_t \hat Y_t / \sum_t \hat X_t}{sum_t Yhat_t / sum_t Xhat_t}, is
#' a different estimator, even at a constant level. To first order its
#' error is \eqn{\sum_t w_t(\hat R_t - R)}{sum_t w_t (Rhat_t - R)}, with
#' \eqn{w_t} the share of occasion \eqn{t} in the denominator total. Its
#' variance therefore equals the variance computed here only when the
#' denominator totals are equal across occasions. Over independent
#' occasions with unequal totals its variance is larger, because equal
#' weights minimize it there. With two occasions whose denominator totals
#' are in the ratio 1 to 3, it is 25 percent larger. Sizing an annual rate
#' defined on pooled totals with these functions treats the denominator
#' totals as equal, which is close for a stable population.
#'
#' ## Overlap and the sign of the covariance
#'
#' A covariance is subtracted in a change and added in a sum, so overlap
#' moves the variance of a change and the variance of a pooled average in
#' opposite directions. With a positive covariance, overlap reduces the
#' variance of a change and increases the variance of a pooled average.
#'
#' With a positive correlation \eqn{\rho_m}, the covariance at lag
#' \eqn{m} is positive when \eqn{o_m > n_{net}/N_{elig}}{o_m > n_net/N_elig},
#' that is when the occasions share more units than independent samples
#' from the same finite population would. Without
#' a finite population correction, every positive overlap satisfies this
#' condition. With one, an overlap below the sampling fraction gives a
#' negative covariance, and both directions reverse. With `var = 100`,
#' `N = 1000`, `n = 500`, `overlap = 0.25` and `overlap_cor = 0.8`, two
#' occasions have a pooled variance of 0.030 against 0.050 for independent
#' samples, and the variance of the change rises from 0.200 to 0.280.
#'
#' Under `overlap_draw = "fixed"`, the variance of the level at one
#' occasion depends only on the size of that occasion, so overlap does not
#' change it. Under `"independent"`, the population term of an occasion
#' depends on the overlap, as the section on drawing the shared units
#' gives. The trade-off is between
#' the change and the pooled estimate, which [n_change()] and [n_pooled()]
#' size.
#'
#' ## Issued and responding overlap
#'
#' A numeric `overlap` is the overlap between the responding samples, as
#' defined in [overlap_model]. For a rotation, [design_overlap()] reports
#' the overlap between the issued samples. The two are equal only at full
#' response, so that result requires `resp_rate = 1`. For a rotating
#' [n_panel()] plan, [design_overlap()] reports the overlap between
#' respondents, which is accepted at any `resp_rate`. `eligibility_rate`
#' does not enter this condition. Eligibility is a fixed attribute of a
#' unit, so the retained share of the eligible sample equals the issued
#' share when eligibility does not depend on the rotation group.
#'
#' ## Conditions on the inputs
#'
#' Each lag with a positive overlap must satisfy
#' \eqn{(2 - o_m)\,n_{net} \le N_{elig}}{(2 - o_m) n_net <= N_elig}, so that the two responding
#' samples fit in the frame. The condition applies even at zero
#' correlation. It does not apply under `overlap_draw = "independent"`,
#' where each part of the sample fits the frame separately. A lag of a
#' [design_overlap()] result that shares no unit requires
#' \eqn{2\,n_{net} \le N_{elig}}{2 n_net <= N_elig}.
#'
#' The assembled covariance matrix of the occasions must also be positive
#' semidefinite. The check is on the matrix, because an invalid matrix can
#' still give a positive pooled variance. It fails for lag overlaps and
#' correlations that no schedule realizes, such as an overlap of 0.9 at lag
#' 1 and 0 at lag 2 with `overlap_cor = 1` and `N = Inf`. A finite
#' population can make the same profile valid. A
#' sampling fraction above the overlap makes the covariance at that lag
#' negative. A negative covariance is valid in itself, as in the example
#' with `overlap = 0.25` above, but negative covariances at several lags
#' can make the matrix invalid.
#'
#' With three occasions, full overlap and a proportion, the correlation at
#' lag 2 must be at least twice the correlation at lag 1 minus one. A unit
#' whose status differs between the first and the last occasion has changed
#' between two consecutive ones. The condition is not applied to longer
#' horizons, where correlations averaged by lag can be below it and still be
#' valid.
#'
#' With a [design_overlap()] result, the distinct respondents of all the
#' cohorts interviewed in the horizon must also fit in \eqn{N_{elig}}{N_elig}.
#' With three occasions and positive numeric overlaps, the overlap at lag 2
#' must be at least twice the overlap at lag 1 minus one.
#'
#' All these checks are necessary conditions. They
#' do not prove that a complete schedule realizes an arbitrary vector of lag
#' overlaps, or that a binary panel realizes the correlations.
#'
#' ## Drawing the shared units
#'
#' The covariance under each value of `overlap_draw` is the one of
#' [overlap_model]. Under `"independent"`, with \eqn{w} the overlap at lag
#' 1, the population term of an occasion becomes
#' \eqn{(w^2 + (1 - w)^2)/N_{elig}}{(w^2 + (1 - w)^2)/N_elig} and the
#' population term of the covariance \eqn{w^2/N_{elig}}{w^2/N_elig}, the
#' factors that [prec_change()] uses at equal sizes. The
#' pooled variance is then larger than under `"fixed"` by a term of order
#' \eqn{S^2/N_{elig}}{S^2/N_elig}. The term does not depend on the sample
#' size, so its share of the variance grows with the sampling fraction. Beyond two occasions,
#' these terms depend on how the sample of each occasion splits into
#' independently drawn panels, which the lag overlaps do not determine.
#' `"independent"` therefore requires two occasions unless no lag overlaps.
#'
#' @references
#' Kish, L. (1965). *Survey Sampling*. Wiley. Chapter 12.
#'
#' @family repeated survey functions
#' @seealso [n_pooled()] for the size per occasion that reaches a target,
#'   [prec_change()] for a change between occasions, [design_overlap()] for
#'   the overlap of a rotation, [prec_mean()] and [prec_prop()] for one
#'   occasion.
#'
#' @examples
#' # Four independent quarterly rounds averaged into an annual figure
#' res <- prec_pooled(var = 100, n = 500, occasions = 4)
#' res
#' res$moe
#'
#' # The same rounds with three quarters of each sample retained
#' prec_pooled(var = 100, n = 500, occasions = 4, cor_decay = 0.8)
#' prec_pooled(var = 100, n = 500, occasions = 4, cor_decay = 0.8,
#'             overlap = 0.75)
#'
#' # An annual average of a proportion measured monthly
#' prec_pooled(p = 0.3, n = 1200, occasions = 12, overlap = 0.75,
#'             cor_decay = 0.9)
#'
#' # An annual unemployment rate averaged over four quarters
#' prec_pooled(r = 0.0615, cv_num = 4.9, cv_den = 0.73, component_cor = 0.15,
#'             n = 16000, occasions = 4, overlap = 0.75, cor_decay = 0.8)
#'
#' # Overlap of a rotation, at full response
#' prec_pooled(var = 100, n = 500, occasions = 8,
#'             overlap = design_overlap("4", max_lag = 7), cor_decay = 0.8)
#'
#' # A year of four quarters under a 2-2-2 rotation, below full response.
#' # A design_overlap() result requires full response, so the responding
#' # overlap is given, under response independent between occasions.
#' prec_pooled(p = 0.3, n = 1600, occasions = 4, resp_rate = 0.8,
#'             overlap = 0.8 * as.double(design_overlap("2-2-2"))[1:3],
#'             cor_decay = 0.8)
#'
#' # Round trip from n_pooled(), at the whole size to issue and at the
#' # continuous solution
#' fit <- n_pooled(var = 100, moe = 1, occasions = 4, overlap = 0.5,
#'                 cor_decay = 0.7)
#' prec_pooled(fit)
#' prec_pooled(fit, solution = "continuous")
#'
#' # Two occasions on a small frame, a retained panel and independent draws
#' prec_pooled(var = 100, n = 40, occasions = 2, N = 400, overlap = 0.5,
#'             overlap_cor = 0.78, overlap_draw = "independent")
#'
#' @export
prec_pooled <- function(var = NULL, ...) {
  if (!is.null(var)) {
    .res <- .dispatch_plan(var, "var", prec_pooled.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("prec_pooled")
}

#' @rdname prec_pooled
#' @export
prec_pooled.default <- function(
  var = NULL,
  n,
  occasions,
  ...,
  sd = NULL,
  p = NULL,
  r = NULL,
  cv_num = NULL,
  cv_den = NULL,
  component_cor = NULL,
  mean = NULL,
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
  .refuse_alloc_object(var, "prec_pooled", "pooled")
  .plan <- .merge_plan_args(
    plan,
    prec_pooled.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(prec_pooled.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  .require_args("n", "occasions")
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
    component_cor,
    sizing = FALSE
  )
  s <- inputs$scale
  check_scalar(n, "n")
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
  .check_gross_n(n, N, label = "each occasion")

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

  params <- list(
    var = inputs$var_stored,
    n = n,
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

  .new_svyplan_prec(
    se = prec$se * s,
    moe = prec$moe * s,
    cv = prec$cv,
    type = "pooled",
    params = params
  )
}

#' @rdname prec_pooled
#' @export
prec_pooled.svyplan_n <- function(var, ..., solution = "integer") {
  x <- var
  .refuse_solution(!missing(solution) && "n" %in% names(list(...)))
  solution <- .match_solution(solution, several = FALSE)
  if (!"n" %in% names(list(...))) {
    x <- .solution_view(x, solution)
  }
  if (x$type != "pooled") {
    stop("prec_pooled requires a svyplan_n of type 'pooled'", call. = FALSE)
  }
  par <- x$params
  args <- c(
    .repeated_scale_args(par, "mean"),
    list(
      n = x$n,
      occasions = par$occasions,
      alpha = par$alpha,
      N = par$N,
      deff = par$deff,
      resp_rate = par$resp_rate %||% 1,
      eligibility_rate = par[["eligibility_rate"]] %||% 1,
      eligible_per_unit = par[["eligible_per_unit"]] %||% 1,
      overlap_draw = par$overlap_draw,
      df = par$df
    ),
    .stored_overlap_args(par, "overlap" %in% names(list(...))),
    .stored_lag_cor_args(par, names(list(...)))
  )
  out <- do.call(
    prec_pooled.default,
    .roundtrip_args(args, list(...), prec_pooled.default)
  )
  .mark_solution(out, list(...), solution)
}
