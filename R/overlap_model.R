#' The overlap model of repeated surveys
#'
#' [n_change()], [prec_change()], [n_pooled()], [prec_pooled()],
#' [power_prop()], [power_mean()] and [power_did()] share one model for the
#' units observed on both occasions. A rotation determines the issued
#' overlap. A previous survey can provide an estimate of the correlation.
#'
#' @section Level, change and average:
#' With fixed overlap, the precision of a level depends on the sample
#' size at that occasion alone. Use [n_mean()], [n_prop()], [prec_mean()]
#' or [prec_prop()] for a level. At given marginal variances, positive
#' covariance reduces the variance of a change and increases the variance
#' of an average. For a common design use the largest required size.
#'
#' With equal sizes and positive correlation, the covariance under fixed
#' positive overlap is positive when the overlap exceeds the sampling
#' fraction. At zero correlation the covariance is zero. With independent
#' draws, overlap can still change the marginal variances on a finite
#' frame. See [prec_pooled()] for the comparison.
#'
#' @section Responding overlap, not issued overlap:
#' The sizes enter the covariance after `resp_rate` has reduced them, so
#' `overlap` is the overlap between the two **responding** samples, not
#' between the issued ones. The two coincide at `resp_rate = 1`. Below it,
#' converting an issued-sample overlap into this one requires an assumption
#' on how response at one occasion depends on response at another, which
#' the package does not make. Under independent response, the responding
#' overlap is the lower of the two, about `resp_rate` times the issued one.
#' The value given is the overlap expected among respondents.
#' [design_overlap()] computes the issued overlap of a rotation and states
#' the conversion.
#'
#' @section A model form, not a design-based covariance:
#' The covariance is a correlation `overlap_cor` between occasions among the
#' units the occasions share, with simple random sampling otherwise. It is
#' not the design-based covariance of two waves of a complex design, which
#' depends on the pairwise inclusion probabilities of the master sample the
#' waves were coordinated from. Under a clustered or unequal-probability
#' master, the two can differ materially, and the functions plan from the
#' schedule rather than measure a realization. `overlap` and `overlap_cor`
#' are inputs, not derived values, and they are not checked against a
#' rotation pattern.
#'
#' @section A ratio of totals:
#' A ratio \eqn{R = \bar Y / \bar X}{R = Ybar / Xbar}, such as an
#' unemployment rate, enters through its linearized variable
#' \eqn{z = (y - Rx)/\bar X}{z = (y - R x) / Xbar}, whose variance on each
#' occasion is \eqn{R^2 L}, with \eqn{L} the unit relative variance that
#' [n_ratio()] reports. That variance replaces `var` in every formula and is
#' stored as `params$var`. `overlap_cor` is then the correlation of \eqn{z}
#' between occasions, not of the numerator. The two are close when the
#' denominator is stable, as for an unemployment rate over a stable labor
#' force, and the first can be derived from the correlations of the two
#' components between occasions where those are known. `deff` is the design
#' effect of the estimate in \eqn{z}.
#'
#' @section The finite frame:
#' With `overlap_draw = "fixed"` and positive overlap,
#' \eqn{n_1 + n_2 - \mathrm{overlap}\,n_1 \le N}{n1 + n2 - overlap * n1 <= N},
#' where the sizes count respondents and \eqn{N} is the eligible population
#' `N * eligibility_rate * eligible_per_unit`. The bound applies even at
#' zero correlation. Two censuses then require full overlap. A numeric
#' `overlap = 0` denotes independent samples.
#'
#' The finite population correction applies to the marginal terms but not
#' to the overlap covariance, which has a single \eqn{1/N}. For two
#' SRSWOR samples sharing \eqn{k = overlap \cdot n_1}{k = overlap * n_1}
#' units,
#'
#' \deqn{Cov(\bar y_1, \bar y_2) = \rho S_1S_2\{k/(n_1n_2) - 1/N\}.}{Cov(ybar_1, ybar_2) = rho S_1S_2\{k/(n_1n_2) - 1/N\}.}
#'
#' At `overlap_cor = 1` with equal sizes and variances, the population terms
#' cancel exactly and the difference variance is
#' \eqn{2S^2(1 - overlap)/n}, free of `N`.
#'
#' @section How the shared units are drawn:
#' Under `overlap_draw = "fixed"`, the shared units are a fixed count,
#' `overlap * n1`, drawn with the rest of the sample, as in a rotating
#' panel. Under `"independent"`, a retained panel of that size is drawn
#' once, and each occasion adds a new sample drawn from the whole frame
#' independently of it. A unit can then enter twice on one occasion, and
#' the frame bound above does not apply, since each part fits the frame
#' separately. The mean of an occasion gives equal weight to all its units,
#' and a unit drawn twice counts twice. Writing
#' \eqn{w_1 = \mathrm{overlap}}{w_1 = overlap} and \eqn{w_2 = k/n_2} for the
#' retained shares, the per-unit part of the variance of a change is
#' unchanged and the population part becomes
#'
#' \deqn{-\frac{m_1v_1 + m_2v_2 - 2w_1w_2\rho\sqrt{v_1v_2}}{N}, \qquad
#'       m_t = w_t^2 + (1 - w_t)^2.}{-(m_1 v_1 + m_2 v_2 - 2 w_1 w_2 rho sqrt(v_1v_2))/N,   m_t = w_t^2 + (1 - w_t)^2.}
#'
#' At `overlap = 0`, this is the independent-samples result, so under
#' `"independent"` the zero-overlap rule is a limit and not a special case.
#' At `overlap = 1` with equal sizes, both draws are the same full panel. In
#' between, the difference from `"fixed"` is of order \eqn{1/N} and grows
#' with the sampling fraction.
#'
#' @references
#' Kish, L. (1965). *Survey Sampling*. Wiley. Chapter 12.
#'
#' @family repeated survey functions
#' @name overlap_model
NULL
