#' Precision of the average of several occasions of a repeated survey
#'
#' Compute the sampling error (SE, margin of error, CV) for the average of
#' several occasions of a repeated survey, the equal-weight mean of the
#' occasion estimates, given the size of each occasion and how far
#' consecutive occasions overlap. An annual average from quarterly rounds is
#' the ordinary case, and that average is what "pooled" names here. This is
#' the inverse of [n_pooled()].
#'
#' @param var For the default method: the population variance \eqn{S^2} on
#'   one occasion, taken to be the same on each. Supply this, `p` or `r`.
#'   For `svyplan_n` objects: a sample size result from [n_pooled()].
#' @param ... Additional arguments passed to methods. Unused arguments are rejected.
#' @param n Sample size per occasion, gross units drawn.
#' @param occasions Number of occasions entering the average, at least 2.
#' @param sd Population standard deviation on one occasion, an alternative
#'   spelling of `var`. Supply exactly one of `var` or `sd`.
#' @param p The proportion being averaged, as an alternative to `var`. The
#'   occasion variance is then \eqn{Np(1-p)/(N-1)}, the same finite
#'   population variance [prec_prop()] uses, and `mu` is determined and must
#'   not be supplied.
#' @param r The ratio of totals being averaged, `mean(y) / mean(x)` as in
#'   [n_ratio()], taken to be the same on each occasion, as an alternative
#'   to `var` and `p`. `mu` is then `r` and must not be supplied. See the
#'   section on a ratio of totals.
#' @param cv_num Coefficient of variation of the ratio's numerator
#'   variable. Used with `r` only.
#' @param cv_den Coefficient of variation of the ratio's denominator
#'   variable. Used with `r` only.
#' @param component_cor Correlation between the ratio's numerator and
#'   denominator on one unit, in \eqn{[-1, 1]}. Used with `r` only. It is
#'   not `overlap_cor`, which correlates the occasions.
#' @param mu The level being averaged, on the `var` scale. Required only for
#'   the relative measures: `cv` and `rmoe` are defined against it and are
#'   `NA` without it. Determined by `p` on the proportion scale.
#' @param alpha Significance level, default 0.05.
#' @param N Population size. `Inf` (default) means no finite population
#'   correction.
#' @param deff Design effect multiplier (> 0), applied to the variance of
#'   the pooled estimate rather than to any one occasion. See Details.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\].
#'   Default 1 (no adjustment). It applies to every occasion and with
#'   `eligibility_rate` nets each size down to
#'   `n * resp_rate * eligibility_rate` before the covariance is formed. It is a
#'   single round's response, not attrition across a panel. See the nonresponse
#'   section of [svyplan-package] for what the rate counts.
#' @param eligibility_rate Share of issued units in scope, in (0, 1\].
#'   Default 1. It applies to every occasion, and with a finite `N` the
#'   population in scope is `N * eligibility_rate`. See the nonresponse
#'   section of [svyplan-package].
#' @param eligible_per_unit Eligible units per sampled unit, a positive
#'   number, default 1, such as women aged 15 to 49 per household, and it can
#'   exceed 1. It applies to every occasion. `n` and `N` stay in sampled
#'   units, while the precision is computed on the eligible respondents out
#'   of `N * eligibility_rate * eligible_per_unit` eligible units. Above 1,
#'   `deff` must carry the correlation among the eligible units of one
#'   sampled unit. See the section on eligible units in [n_prop()].
#' @param overlap Fraction of one occasion's **responding** sample carried
#'   into a later one, in \eqn{[0, 1]}. One number, meaning the same overlap at
#'   every lag, or one per lag, so `overlap[1]` is the consecutive-occasion
#'   figure. A [design_overlap()] result is accepted directly at
#'   `resp_rate = 1`. See Details on why not below it. `0` (default) makes
#'   the occasions independent, and the pooled variance is then a single
#'   occasion's divided by `occasions`.
#' @param overlap_cor Correlation between two occasions among the units they
#'   share, in \eqn{[0, 1]}. One number for every lag, or one per lag. Default
#'   0, which makes overlap irrelevant, since it is the product
#'   `overlap * overlap_cor` that moves the variance. Supply this or
#'   `cor_decay`, not both. For a ratio it is the correlation of the ratio's
#'   linearized variable.
#' @param cor_decay Correlation at lag \eqn{m} taken as
#'   \eqn{\rho^m}{rho^m}, an alternative to stating `overlap_cor` lag by
#'   lag. It is the shape most panels have, a correlation falling away with
#'   distance, and a single number is rarely the right one over a long
#'   horizon.
#' @param overlap_draw How the shared units are drawn, `"fixed"` (default)
#'   for a fixed count drawn with the rest of each occasion's sample, or
#'   `"independent"` for a retained panel topped up on each occasion by a
#'   fresh sample drawn independently of it from the whole frame. The
#'   second is defined for two occasions, or for more when no lag overlaps.
#'   See Details.
#' @param df Degrees of freedom of the variance estimator the planned design
#'   will have, typically sampled PSUs minus strata, and available from
#'   [design_df()]. It switches the interval quantile from normal to t.
#'   `NULL` (default) applies no adjustment.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_prec` object with `type = "pooled"`:
#' \describe{
#'   \item{`se`}{Standard error of the pooled estimate, computed on the net
#'     sizes `n * resp_rate * eligibility_rate`.}
#'   \item{`moe`}{Margin of error, `q * se`, with `q` defined in Details.}
#'   \item{`cv`}{Standard error relative to the level, `se / abs(mu)`. `NA`
#'     when `mu` is neither supplied nor determined by `p`, or is zero.}
#'   \item{`rmoe`}{Margin of error relative to the level, `moe / abs(mu)`,
#'     `NA` exactly when `cv` is.}
#'   \item{`params`}{The validated inputs. Dispersion is always stored as
#'     `var`, and `overlap` and `overlap_cor` as resolved vectors of one
#'     entry per lag, whatever form they were supplied in, alongside the
#'     `overlap_basis` they were resolved under and, when `overlap` was a
#'     [design_overlap()] object, that object as `overlap_rotation`. A
#'     ratio keeps `r`, its
#'     three moments and its `unit_relvar`, `var` then being the variance of
#'     its linearized variable.}
#' }
#'
#' Nothing here is rounded, so passing a continuous `n` back from
#' [n_pooled()] reproduces its `se`, `moe`, `cv` and `rmoe` exactly.
#' The print shows `n` per occasion as evaluated, and for a fit it says
#' that `n` is the continuous optimum. For a fit `res`, the whole sample
#' to field on each occasion is `ceiling(res$n)`, and `prec_pooled(res, n = ceiling(res$n))`
#' gives its precision.
#'
#' @details
#' Here `q` is `qnorm(1 - alpha / 2)` by default and
#' `qt(1 - alpha / 2, df)` when `df` is supplied.
#'
#' The estimand is the equal-weight mean of the occasion estimates,
#' \eqn{\bar y = T^{-1}\sum_t \bar y_t}{ybar = (1/T) sum_t ybar_t}. Three
#' things share that name and this is none of the other two. It is not a
#' pooled variance, and it is not the pooling of the rotating cohorts that
#' make up one occasion, which [n_panel()] describes.
#'
#' Writing \eqn{T} for `occasions`, \eqn{n} for the size net of response and
#' eligibility, \eqn{N} for the population in scope, `N * eligibility_rate`,
#' \eqn{o_m} for the overlap at lag \eqn{m} and \eqn{\rho_m} for the
#' correlation there, the occasions carry
#'
#' \deqn{Var(\bar y_t) = \frac{S^2}{n}\Big(1 - \frac{n}{N}\Big), \qquad
#'       Cov(\bar y_t, \bar y_s) = \rho_m S^2
#'       \Big(\frac{o_m}{n} - \frac{1}{N}\Big),}{Var(ybar_t) = S^2/n (1 - n/N),   Cov(ybar_t, ybar_s) = rho_m S^2 (o_m/n - 1/N),}
#'
#' the same kernel [prec_change()] takes a difference on, and the average of
#' them has
#'
#' \deqn{V = \frac{1}{T^2}\Big[\,T\,Var(\bar y_t)
#'       + 2\sum_{m=1}^{T-1}(T-m)\,Cov_m\Big].}{V = (1/T^2) [ T Var(ybar_t) + 2 sum_m (T - m) Cov_m ].}
#'
#' Two boundaries fix the whole. A fresh sample each occasion pools to
#' \eqn{Var(\bar y_t)/T}{Var(ybar_t)/T}, independent averaging, and a full
#' panel measured with correlation 1 pools to
#' \eqn{Var(\bar y_t)}{Var(ybar_t)}, the same units every time and averaging
#' buys nothing.
#'
#' `deff` multiplies the assembled variance. It is the design effect of the
#' pooled estimate, which is not in general any one occasion's.
#'
#' ## A rotation against a bare overlap
#'
#' A lag that shares no unit enters according to the type of `overlap`,
#' never its values. A bare number describes overlap only, and a zero lag
#' contributes exactly zero, population term included, as for independent
#' draws. This is the rule [prec_change()] applies at `overlap = 0`, and
#' under it a fresh sample each occasion pools to
#' \eqn{Var(\bar y_t)/T}{Var(ybar_t)/T}. A [design_overlap()] object
#' describes a rotation, whose cohorts are drawn without replacement from
#' each other. Under `overlap_draw = "fixed"` its lags that share no unit
#' keep the population term \eqn{-\rho_m S^2/N}{-rho_m S^2/N} of two
#' disjoint samples, whatever the horizon, which covers the gap of a
#' rotation such as `"2-2-2"`, lags past a cohort's life, and a horizon so
#' short that no lag shares a unit. No unit is then taken twice within the
#' horizon.
#'
#' The two readings differ on a small frame. With `N = 8`, `n = 4`, three
#' occasions and `overlap_cor = 1`, the object `design_overlap("2-2-2")`
#' gives a pooled variance of 1/12, the value an enumeration of the rotation
#' gives under this sampling and covariance model, while the bare
#' `c(0.5, 0)` it resolves to gives 0.25. `as.numeric()` on the object
#' discards the rotation, and the result is then the bare reading. The
#' object is stored as `params$overlap_rotation` and passed back by
#' [n_pooled()], [prec_pooled()] and [predict()] unless `overlap` is
#' replaced, in which case the replacement's type decides.
#'
#' ## A ratio of totals
#'
#' A ratio \eqn{R = \bar Y / \bar X}{R = Ybar / Xbar} enters through its
#' linearized variable \eqn{z = (y - Rx)/\bar X}{z = (y - R x) / Xbar},
#' whose variance is \eqn{R^2 L}, with \eqn{L} the unit relative variance
#' [n_ratio()] reports. That variance takes the place of `var` here and is
#' what `params$var` records, and `overlap_cor` and `cor_decay` describe the
#' correlation of \eqn{z} between occasions. A ratio whose level moves
#' between occasions is outside the model, as a moving mean is.
#'
#' What is sized is the equal-weight average of the occasion ratios. A ratio
#' of the pooled totals, \eqn{\sum_t \hat Y_t / \sum_t \hat X_t}{sum_t Yhat_t / sum_t Xhat_t},
#' is a different estimator even at one level. To first order its error is
#' \eqn{\sum_t w_t(\hat R_t - R)}{sum_t w_t (Rhat_t - R)}, with
#' \eqn{w_t} the occasion's share of the denominator total, so it has the
#' variance computed here only when the denominator totals are equal across
#' occasions. Otherwise its variance differs, and over independent
#' occasions it is larger, equal weights being the ones that minimize it
#' there. Over two independent occasions whose denominator totals stand 1
#' to 3, it is 25 percent larger than the equal-weight average's. Sizing an annual rate defined on pooled
#' totals with this function treats the denominator totals as equal, which
#' is close for a stable population and is an approximation to state where
#' it is not.
#'
#' ## Overlap works against a pooled estimate, when it works at all
#'
#' A covariance is subtracted in a difference and added in a sum, so
#' whichever sign it carries, it moves a change and a pooled average in
#' opposite directions. **When the covariance is positive**, which is the
#' ordinary case, overlap improves a change and inflates a pooled average,
#' and planners routinely get that backwards.
#'
#' The covariance is positive exactly when
#' \eqn{o_m > n/N}{o_m > n/N}: shared units above what independent draws
#' from the same finite population would already give the two occasions.
#' Without a finite population correction any positive overlap qualifies,
#' so the ordinary case is the only case there. With one, an overlap
#' *below* the sampling fraction means the occasions are negatively
#' coordinated, sharing fewer units than chance, and **the directions
#' reverse**: at `N = 1000`, `n = 500`, `overlap = 0.25` and
#' `overlap_cor = 0.8`, two occasions have a pooled variance of 0.030
#' against 0.050 for independent ones, while the change variance rises from
#' 0.200 to 0.280. The kernel is a valid covariance throughout.
#'
#' The level at a single occasion is unaffected either way, being a function
#' of that occasion's size alone, so it is a reference line rather than a
#' third position. What trades off is the change against the pooled
#' estimate. [prec_change()] and this page size the two arms.
#'
#' ## Issued overlap and respondent overlap
#'
#' A bare number is the overlap between the **responding** samples, as
#' [overlap_model] defines it. [design_overlap()] reports the overlap
#' between the **issued** ones, and the two coincide only at full response,
#' so its result is accepted here at `resp_rate = 1` and refused below it.
#'
#' `eligibility_rate` does not enter this check. Eligibility is a fixed
#' attribute of a unit, so a unit out of scope at one occasion is out of
#' scope at the others, and the share of the eligible sample carried over
#' is the issued share whenever eligibility does not depend on the rotation
#' group. A [design_overlap()] result is therefore accepted at
#' `resp_rate = 1` whatever the eligibility rate.
#'
#' ## When the inputs do not describe a covariance
#'
#' Each positive-overlap lag must also satisfy
#' `(2 - overlap[lag]) * n * resp_rate <= N`: the two responding samples
#' cannot require more distinct units than the frame contains. This bound
#' applies even at zero outcome correlation, and not at all under
#' `overlap_draw = "independent"`, where each part fits the frame on its
#' own. A lag of a rotation object that shares no unit is checked too, its
#' two disjoint samples needing `2 * n * resp_rate <= N`. These
#' pairwise bounds and the covariance check below are necessary conditions,
#' not a proof that an arbitrary overlap vector can be realized by a
#' complete multi-occasion schedule.
#'
#' A lag's covariance changes sign once its overlap falls below the sampling
#' fraction `n / N`, and a covariance whose sign varies across lags need not
#' be a valid covariance at all. This is checked on the assembled matrix,
#' because a kernel that fails it can still return a positive pooled
#' variance, and a design refused here is one whose stated overlap,
#' correlation and sampling fraction cannot hold together. High sampling
#' fractions are where it bites, from about `n / N = 0.6` upwards over a
#' long horizon, and much of that region is also a rotation that would
#' exhaust its own population, and the message says so when it does.
#'
#' ## How the shared units are drawn
#'
#' The covariance and the two `overlap_draw` forms are those of
#' [overlap_model]. With \eqn{w} the lag-1 overlap, an occasion's
#' population term becomes \eqn{(w^2 + (1 - w)^2)/N} and the covariance's
#' \eqn{w^2/N}, the factors [prec_change()] gives at equal sizes. Beyond two
#' occasions those terms depend on how each occasion's sample splits into
#' independently drawn panels, which the lag overlaps do not determine, so
#' `"independent"` is refused there unless no lag overlaps.
#'
#' The average moves more than the change. At equal variances, half the
#' units retained and `overlap_cor = 0.8`, the variance of the two-occasion
#' average under `"independent"` is 4.2% higher than under `"fixed"` at a
#' sampling fraction of 5% and 9.0% higher at 10%.
#'
#' @references
#' Kish, L. (1965). *Survey Sampling*. Wiley. Chapter 12.
#'
#' @family repeated survey functions
#' @seealso [n_pooled()] for the inverse (compute n from a precision
#'   target), [prec_change()] for the other arm of the trade-off,
#'   [design_overlap()] for the overlap a rotation schedule gives,
#'   [prec_mean()] and [prec_prop()] for a single occasion.
#'
#' @examples
#' # Four independent quarterly rounds averaged into an annual figure
#' prec_pooled(var = 100, n = 500, occasions = 4)
#'
#' # The same rounds from a rotating panel: overlap inflates the average
#' prec_pooled(var = 100, n = 500, occasions = 4, overlap = 0.75,
#'             cor_decay = 0.8)
#'
#' # An annual average of a proportion measured monthly
#' prec_pooled(p = 0.3, n = 1200, occasions = 12, overlap = 0.75,
#'             cor_decay = 0.9)
#'
#' # An annual unemployment rate averaged over four quarters
#' prec_pooled(r = 0.0615, cv_num = 4.9, cv_den = 0.73, component_cor = 0.15,
#'             n = 16000, occasions = 4, overlap = 0.75, cor_decay = 0.8)
#'
#' # Overlap read off a rotation schedule, at full response
#' prec_pooled(var = 100, n = 500, occasions = 8,
#'             overlap = design_overlap("4", max_lag = 7), cor_decay = 0.8)
#'
#' # A year of four quarters under a 2-2-2 rotation, below full response.
#' # The issued overlap is refused here, so the respondent overlap is
#' # stated, under response independent between occasions
#' prec_pooled(p = 0.3, n = 1600, occasions = 4, resp_rate = 0.8,
#'             overlap = 0.8 * as.double(design_overlap("2-2-2"))[1:3],
#'             cor_decay = 0.8)
#'
#' # Round-trip from n_pooled
#' res <- n_pooled(var = 100, moe = 1, occasions = 4, overlap = 0.5,
#'                 cor_decay = 0.7)
#' prec_pooled(res)
#' prec_pooled(res, n = ceiling(res$n))
#'
#' # Two occasions on a small frame, a retained panel plus independent draws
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
  mu = NULL,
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
    mu,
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
    params$mu <- inputs$mu_stored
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
prec_pooled.svyplan_n <- function(var, ...) {
  x <- var
  if (x$type != "pooled") {
    stop("prec_pooled requires a svyplan_n of type 'pooled'", call. = FALSE)
  }
  par <- x$params
  args <- c(
    .repeated_scale_args(par, "mu"),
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
  .mark_continuous_optimum(out, list(...))
}
