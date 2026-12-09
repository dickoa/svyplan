#' @keywords internal
#'
#' @section Where svyplan stops:
#' svyplan stops at the plan. It decides how many units, allocated where, to
#' what precision. It reports stratum-level design quantities such as sizes,
#' sampling fractions and base weights. It never draws a sample and never
#' attaches selection probabilities or weights to units.
#'
#' When the plan is settled, \pkg{sondage} draws it. Analysis of the realized
#' sample belongs to \pkg{survey} or \pkg{srvyr}.
#'
#' @section Nonresponse adjustment:
#' `eligibility_rate` and `resp_rate` together turn the units issued into
#' the units that respond. `eligibility_rate` is the share of issued units in
#' scope, such as dwellings found occupied. `resp_rate` is the response rate
#' among eligible units, the rate defined by the Standard Definitions of the
#' American Association for Public Opinion Research (AAPOR) and published in
#' survey reports, which leaves units out of scope out of its denominator. A
#' unit whose eligibility was never established counts against both, in the
#' share the survey estimates to be in scope, AAPOR's e.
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
#' population the estimate describes is `N * eligibility_rate`, which is what
#' the finite population correction reads, and in [n_alloc()] the stratum
#' weights too. The caps on the sample stay in frame units.
#'
#' A survey that publishes households selected, occupied and interviewed,
#' as DHS and MICS do, gives `eligibility_rate` as the households occupied
#' over the households selected, and `resp_rate` as its household response
#' rate. Passing the households interviewed over the households selected as
#' `resp_rate`, with `eligibility_rate` left at 1, gives the same size when
#' `N` is infinite. With a finite `N` it asks for slightly more units, since
#' it counts the units out of scope as part of the population.
#'
#' Dividing by `resp_rate` is an expected-information calculation. It sets the
#' expected respondent count and evaluates variance at that net size. It
#' assumes response is ignorable under the adjustment planned for analysis.
#' No sample-size inflation removes nonresponse bias, and this calculation
#' does not include variance from response weights. Informative nonresponse
#' calls for modeling, weighting, follow-up design, or sensitivity analysis
#' over `resp_rate`. [n_twophase()] provides the package's explicit
#' nonresponse follow-up design, and [predict()] supports sensitivity grids.
#'
#' @section Which function:
#' Each row identifies a planning problem and the functions that address it.
#' The paired `prec_` functions evaluate precision under the corresponding
#' sizing model.
#'
#' \tabular{ll}{
#'   **I want to size, or evaluate** \tab **Functions** \cr
#'   a proportion, a mean or a ratio of two totals \tab `n_prop()`/`prec_prop()`, `n_mean()`/`prec_mean()`, `n_ratio()`/`prec_ratio()` \cr
#'   several indicators at once, taking the most demanding \tab `n_multi()`/`prec_multi()` \cr
#'   a multistage cluster design (two or more stages), for one indicator or a table of them \tab `n_cluster()`/`prec_cluster()` \cr
#'   a classic stratum allocation across strata or domains, under a budget, total `n`, or target \tab `n_alloc()`/`prec_alloc()`, `strata_bound()` \cr
#'   a joint allocation for multiple indicators, overlapping domains, or a PSU register \tab `n_alloc_joint()`/`prec_alloc_joint()`, `tradeoff_alloc()`, `merge_psus()` \cr
#'   a two-phase design that screens or follows up \tab `n_twophase()`/`prec_twophase()` \cr
#'   a change between two occasions of a repeated survey \tab `n_change()`/`prec_change()` \cr
#'   the average of several occasions of a repeated survey \tab `n_pooled()`/`prec_pooled()` \cr
#'   a panel that must still deliver a sample after attrition \tab `n_panel()`/`prec_panel()` \cr
#'   the overlap and field schedule a rotation pattern produces \tab `design_rotation()`, `design_overlap()`, `design_schedule()` \cr
#'   the power of a two-group comparison or a difference-in-differences \tab `power_prop()`, `power_mean()`, `power_did()` \cr
#'   the design effect, effective size or degrees of freedom of a plan \tab `design_effect()`, `effective_n()`, `design_df()`, `varcomp()`
#' }
#'
#' @section Notation:
#' Argument names spell out what a quantity is rather than reproducing the
#' symbol used in any one textbook. Readers coming from the standard
#' references can map them as follows.
#'
#' \tabular{lll}{
#'   **Argument** \tab **Symbol** \tab **Meaning** \cr
#'   `icc` \tab \eqn{\delta} \tab Measure of homogeneity in the multistage
#'     sampling variance decomposition. For two stages, \eqn{V_b/(V_b+V_w)},
#'     in \eqn{[0, 1]} for nonnegative components with a positive sum.
#'     Written \eqn{\delta} by Valliant, Dever, and Kreuter (2018).
#'     Related to conventional ICCs and Kish's \emph{roh}, but not generally
#'     numerically identical. See [varcomp()] for the definitions. \cr
#'   `var_ratio` \tab \eqn{k} \tab Ratio of the stage components' unit
#'     variance to the analysis variable's. Defaults to 1. \cr
#'   `unit_relvar` \tab \eqn{V} \tab Unit relvariance, \eqn{S^2/\bar{y}^2}{S^2/ybar^2},
#'     that is the squared population coefficient of variation. \cr
#'   `deff` \tab \eqn{DEFF} \tab Design effect. \cr
#'   `n_1` \tab \eqn{n_1} \tab Number of PSUs selected at stage 1. \cr
#'   `take_2`, ..., `take_S` \tab \eqn{n_2, \ldots, n_S} \tab Units selected
#'     \emph{per} parent unit at stages 2 through \eqn{S}. \cr
#'   `moe` \tab \eqn{e} \tab Margin of error, the half-width of the
#'     confidence interval. \cr
#'   `cv` \tab \eqn{CV} \tab Coefficient of variation, the relative standard
#'     error. \cr
#'   `overlap`, `overlap_cor` \tab \eqn{\gamma}, \eqn{\rho} \tab Panel
#'     overlap fraction and the correlation between occasions. \cr
#'   `alloc_measure` \tab \eqn{X_h} \tab Positive stratum measure for Bankier
#'     allocation, supplied as a frame column. Defaults to \eqn{N_h|\mu_h|}. \cr
#'   `alloc_q` \tab \eqn{q} \tab Bankier allocation exponent, used only
#'     when `alloc = "power"`. It is unrelated to statistical power. \cr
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
