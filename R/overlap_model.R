#' The overlap model of repeated surveys
#'
#' [n_change()], [prec_change()], [n_pooled()], [prec_pooled()],
#' [power_prop()], [power_mean()] and [power_did()] share one model for the
#' units that two occasions have in common. This page states it once. Each
#' function's own page keeps what is specific to its estimand: the bound it
#' checks, the variance it forms and the gaps it reports.
#'
#' @section Responding overlap, not issued overlap:
#' The sizes enter the covariance after `resp_rate` has netted them down, so
#' `overlap` is the overlap between the two **responding** samples, not
#' between the issued ones. The two coincide at `resp_rate = 1`. Below it,
#' converting an issued-sample overlap into this one needs an assumption
#' about how response at one occasion depends on response at another, which
#' the package does not make. Under independent response the responding
#' overlap is the lower quantity, about `resp_rate` times the issued one.
#' Supply the figure you expect among respondents. [design_overlap()]
#' computes the issued figure a rotation schedule gives and states the
#' conversion.
#'
#' @section A model form, not a design-based covariance:
#' The covariance is a correlation `overlap_cor` between occasions among the
#' units the occasions share, with simple random sampling otherwise. It is
#' not the design-based covariance of two waves of a complex design, which
#' carries the pairwise inclusion probabilities of the master sample the
#' waves were coordinated from. Under a clustered or unequal-probability
#' master the two can differ materially, and the functions plan from the
#' schedule rather than measure a realization. `overlap` and `overlap_cor`
#' are asserted rather than derived, and nothing checks them against a
#' rotation pattern.
#'
#' @section The finite frame:
#' Positive overlap on a finite frame must also fit the population:
#' \eqn{n_1 + n_2 - \mathrm{overlap}\,n_1 \le N}{n1 + n2 - overlap * n1 <= N},
#' where the sizes count respondents after `resp_rate`. An inconsistent
#' design is rejected even when `overlap_cor = 0`. In particular, two
#' censuses require full overlap. The special `overlap = 0` convention
#' continues to denote independent samples.
#'
#' The finite population correction applies to the marginal terms but not
#' to the overlap covariance, which carries a single \eqn{1/N}. For two
#' SRSWOR samples sharing \eqn{k = overlap \cdot n_1}{k = overlap * n_1}
#' units,
#'
#' \deqn{Cov(\bar y_1, \bar y_2) = \rho S_1S_2\{k/(n_1n_2) - 1/N\}.}{Cov(ybar_1, ybar_2) = rho S_1S_2\{k/(n_1n_2) - 1/N\}.}
#'
#' At `overlap_cor = 1` with equal sizes and variances the population terms
#' cancel exactly and the difference variance is
#' \eqn{2S^2(1 - overlap)/n}, free of `N`.
#'
#' @section How the shared units are drawn:
#' Under `overlap_draw = "fixed"` the shared units are a fixed count,
#' `overlap * n1`, drawn with the rest of the sample, as in a rotating
#' panel. Under `"independent"` a retained panel of that size is drawn once,
#' and each occasion adds a fresh sample drawn from the whole frame
#' independently of it. A unit can then enter twice on one occasion, and
#' the frame bound above does not apply, since each part fits the frame on
#' its own. Each occasion's mean pools all its units with equal weight, a
#' unit drawn twice counting twice. Writing
#' \eqn{w_1 = \mathrm{overlap}}{w_1 = overlap} and \eqn{w_2 = k/n_2} for the
#' retained shares, the per-unit part of the variance of a change is
#' unchanged and the population part becomes
#'
#' \deqn{-\frac{m_1v_1 + m_2v_2 - 2w_1w_2\rho\sqrt{v_1v_2}}{N}, \qquad
#'       m_t = w_t^2 + (1 - w_t)^2.}{-(m_1 v_1 + m_2 v_2 - 2 w_1 w_2 rho sqrt(v_1v_2))/N,   m_t = w_t^2 + (1 - w_t)^2.}
#'
#' At `overlap = 0` this is the independent-samples result, so under
#' `"independent"` the zero-overlap rule is a limit and not a special case.
#' At `overlap = 1` with equal sizes both draws are the same full panel. In
#' between, the gap is of order \eqn{1/N} and grows with the sampling
#' fraction.
#'
#' @references
#' Kish, L. (1965). *Survey Sampling*. Wiley. Chapter 12.
#'
#' @family repeated survey functions
#' @name overlap_model
NULL
