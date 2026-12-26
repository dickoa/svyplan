#' @keywords internal
#'
#' @section Where svyplan stops:
#' svyplan computes the plan, the number of units, their allocation and
#' their precision. It reports stratum-level design quantities such as
#' sizes, sampling fractions and base weights. It does not draw a sample
#' and does not attach selection probabilities or weights to units.
#'
#' Use the sample sizes with \pkg{sondage} to draw a sample. Analyze the
#' sample with \pkg{survey} or \pkg{srvyr}.
#'
#' @section Nonresponse adjustment:
#' `eligibility_rate` and `resp_rate` together turn the units issued into
#' the units that respond. `eligibility_rate` is the share of issued units in
#' scope, such as dwellings found occupied. `resp_rate` is the response rate
#' among eligible units, the rate defined by the Standard Definitions of the
#' American Association for Public Opinion Research (AAPOR) and published in
#' survey reports, whose denominator excludes units out of scope. A unit
#' whose eligibility was never established enters both, in the share the
#' survey estimates to be in scope, the e of AAPOR.
#'
#' A plan combines four quantities. `eligibility_rate` is the share of
#' issued units in scope. `resp_rate` is the response rate among them, such
#' as a household response rate. `eligible_per_unit` is the number of
#' eligible persons per responding unit, such as women aged 15 to 49 per
#' household, and can exceed 1. The response rate among eligible persons,
#' such as a women's response rate, is a second stage of response, and it
#' multiplies `resp_rate` when the indicator is about persons.
#'
#' `N` counts the issued frame units, vacant dwellings included. The
#' population of the estimate is `N * eligibility_rate * eligible_per_unit`,
#' used in the finite
#' population correction and, in [n_alloc()], in the stratum weights. The
#' caps on the sample stay in frame units.
#'
#' A survey that publishes households selected, occupied and interviewed,
#' as DHS and MICS do, gives `eligibility_rate` as the households occupied
#' over the households selected, and `resp_rate` as its household response
#' rate. Passing the households interviewed over the households selected as
#' `resp_rate`, with `eligibility_rate` left at 1, gives the same size when
#' `N` is infinite. With a finite `N`, it gives slightly more units, since
#' it counts the units out of scope as part of the population.
#'
#' Dividing by `resp_rate` is an expected-information calculation. It sets the
#' expected respondent count and evaluates variance at that net size. It
#' assumes response is ignorable under the adjustment planned for analysis.
#' No sample-size inflation removes nonresponse bias, and this calculation
#' does not include variance from response weights. Informative nonresponse
#' requires modeling, weighting, follow-up design, or sensitivity analysis
#' over `resp_rate`. [n_twophase()] provides the nonresponse follow-up
#' design of the package, and [predict()] supports sensitivity grids.
#'
#' @section Which function:
#' The paired `prec_` functions compute precision under the same assumptions.
#'
#' \tabular{ll}{
#'   **Planning task** \tab **Functions** \cr
#'   Proportion \tab `n_prop()`, `prec_prop()` \cr
#'   Mean \tab `n_mean()`, `prec_mean()` \cr
#'   Ratio of totals \tab `n_ratio()`, `prec_ratio()` \cr
#'   Several indicators \tab `n_multi()`, `prec_multi()` \cr
#'   Multistage cluster sampling \tab `n_cluster()`, `prec_cluster()` \cr
#'   Clusters with a fixed take \tab `n_cluster()`, `prec_cluster()` \cr
#'   Stratum boundaries \tab `strata_bound()` \cr
#'   Allocation by stratum \tab `n_alloc()`, `prec_alloc()` \cr
#'   Joint allocation \tab `n_alloc_joint()`, `prec_alloc_joint()` \cr
#'   Precision trade-offs \tab `tradeoff_alloc()` \cr
#'   Merging small PSUs \tab `merge_psus()` \cr
#'   Two-phase sampling \tab `n_twophase()`, `prec_twophase()` \cr
#'   Change between occasions \tab `n_change()`, `prec_change()` \cr
#'   Average over occasions \tab `n_pooled()`, `prec_pooled()` \cr
#'   Panel recruitment \tab `n_panel()`, `prec_panel()` \cr
#'   Rotation and overlap \tab `design_rotation()`, `design_overlap()` \cr
#'   Fieldwork schedule \tab `design_schedule()` \cr
#'   Power for two groups \tab `power_prop()`, `power_mean()` \cr
#'   Difference-in-differences \tab `power_did()` \cr
#'   Design effect and effective size \tab `design_effect()`, `effective_n()` \cr
#'   Degrees of freedom \tab `design_df()` \cr
#'   Variance components \tab `varcomp()`
#' }
#'
#' @section Notation:
#' Argument names state what a quantity is rather than reproducing the
#' symbol of one textbook. The list gives the symbols of the standard
#' references.
#'
#' \describe{
#'   \item{`icc` (\eqn{\delta})}{Measure of homogeneity in the multistage
#'     sampling variance decomposition. For two stages, \eqn{V_b/(V_b+V_w)}, in
#'     \eqn{[0, 1]} for nonnegative components with a positive sum. Written
#'     \eqn{\delta} by Valliant, Dever, and Kreuter (2018). Related to
#'     conventional ICCs and Kish's \emph{roh}, but not generally numerically
#'     identical. See [varcomp()] for the definitions.}
#'   \item{`var_ratio` (\eqn{k})}{Ratio of the unit variance of the stage
#'     components to that of the analysis variable. Defaults to 1.}
#'   \item{`unit_relvar` (\eqn{V})}{Unit relvariance,
#'     \eqn{S^2/\bar{y}^2}{S^2/ybar^2}, that is the squared population
#'     coefficient of variation.}
#'   \item{`deff` (\eqn{DEFF})}{Design effect.}
#'   \item{`n_1` (\eqn{n_1})}{Number of PSUs selected at stage 1.}
#'   \item{`take_2`, ..., `take_S` (\eqn{n_2, \ldots, n_S})}{Units selected
#'     \emph{per} parent unit at stages 2 through \eqn{S}.}
#'   \item{`moe` (\eqn{e})}{Margin of error, the half-width of the confidence
#'     interval.}
#'   \item{`cv` (\eqn{CV})}{Coefficient of variation, the relative standard
#'     error.}
#'   \item{`overlap`, `overlap_cor` (\eqn{\gamma}, \eqn{\rho})}{Panel overlap
#'     fraction and the correlation between occasions.}
#'   \item{`alloc_measure` (\eqn{X_h})}{Positive stratum measure for Bankier
#'     allocation, supplied as a frame column. Defaults to \eqn{N_h|\mu_h|}.}
#'   \item{`alloc_q` (\eqn{q})}{Bankier allocation exponent, used only when
#'     `alloc = "power"`. It is unrelated to statistical power.}
#' }
#'
#' Dispersion may be given as either `var` or `sd` wherever a mean is being
#' planned, and exactly one is required.
#'
#' @references
#' Cochran, W. G. (1977). \emph{Sampling Techniques}, 3rd ed. Wiley.
#'
#' Kish, L. (1965). \emph{Survey Sampling}. Wiley.
#'
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). \emph{Practical Tools
#' for Designing and Weighting Survey Samples}, 2nd ed. Springer.
"_PACKAGE"

#' @importFrom graphics abline axis barplot hist legend mtext par plot.new
#'   plot.window points rect strwidth text title
#' @importFrom grDevices adjustcolor hcl.colors nclass.FD
#' @importFrom stats lm.fit optim optimize plogis pnorm predict qlogis quantile qnorm sd terms uniroot var weighted.mean setNames
#' @importFrom utils modifyList
#' @useDynLib svyplan, .registration = TRUE
NULL
