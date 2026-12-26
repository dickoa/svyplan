#' Planning design effect
#'
#' Computes the design effect expected from a planned design, before data
#' collection, as the product of components for clustering, unequal
#' weighting, stratification and auxiliary calibration. The result is
#' passed as `deff` to [n_prop()], [n_mean()], [n_alloc()] or another
#' sizing or precision function, and [effective_n()] converts it to an
#' effective sample size.
#'
#' @param x A `svyplan` result whose design features are read: an
#'   [n_cluster()] or [prec_cluster()] result, a [varcomp()] estimate, or an
#'   [n_alloc()] or [prec_alloc()] result. `NULL` (default) builds the
#'   design effect from the component arguments.
#' @param ... Arguments passed to methods. An unused argument is an error.
#'
#' @return A `svyplan_deff` object, a numeric scalar with its components as
#'   attributes. It is accepted wherever a `deff` argument is.
#'   [as.double()] returns the plain number, and [as.data.frame()] the
#'   components.
#'
#' @details
#' The design effect is the ratio of the variance under the planned design
#' to the variance of a simple random sample of the same size. Without a
#' finite population correction, a design effect of 2 requires twice the
#' sample size of simple random sampling for the same precision, and a
#' design effect below 1 a smaller size.
#'
#' `design_effect()` anticipates a design effect from planning inputs. It
#' does not estimate one from collected data.
#' `survey::svymean(..., deff = TRUE)` and `survey::deff()` compute it from
#' the weights, strata and clusters of a realized sample.
#'
#' ## Components
#'
#' The components given by the arguments multiply,
#'
#' \deqn{DEFF = DEFF_{cluster} \times DEFF_{weight} \times DEFF_{strata} \times DEFF_{calibration}.}{DEFF = DEFF_cluster * DEFF_weight * DEFF_strata * DEFF_calibration.}
#'
#' A component not given is absent, which is the same as a factor of 1.
#' The clustering component accounts for the clustering, so a `deff` built
#' with it is not inflated for clustering again elsewhere.
#'
#' The clustering component (`icc`, `take`, `var_ratio`) uses the variance
#' model of [n_cluster()] and [prec_cluster()], so the three functions
#' agree. For an \eqn{S}-stage design with stage homogeneities
#' \eqn{\delta_1, \dots, \delta_{S-1}}{delta_1, ..., delta_{S-1}}, variance
#' ratios \eqn{k_1, \dots, k_{S-1}}{k_1, ..., k_{S-1}}, and takes per parent
#' unit \eqn{t_2, \dots, t_S}{t_2, ..., t_S}, given in `take`,
#' \deqn{DEFF_{cluster} = \sum_{s=1}^{S-1} k_s \delta_s \prod_{j=s+1}^{S} t_j + k_{S-1}(1 - \delta_{S-1}).}{DEFF_cluster = sum_s k_s delta_s prod_{j>s} t_j + k_{S-1}(1 - delta_{S-1}),}
#' For two stages, with \eqn{t_2 = m}, this is \eqn{k_1(1 + \delta_1(m - 1))}.
#' For three stages, with \eqn{t_2 = m} and \eqn{t_3 = q}, it is
#' \eqn{k_1 \delta_1 m q + k_2(1 + \delta_2(q - 1))}. [varcomp()] estimates
#' `icc` and `var_ratio` from a previous round or a pilot.
#'
#' \eqn{k_s} rescales the components of stage \eqn{s} to the unit variance
#' of the variable. For sub-units of equal size, or drawn with probability
#' proportional to size, each ratio follows from the stage above,
#' \deqn{k_s = k_{s-1}(1 - \delta_{s-1}), \quad s = 2, \dots, S - 1,}{k_s = k_{s-1}(1 - delta_{s-1}), s = 2, ..., S - 1,}
#' and the design effect is \eqn{k_1} when every take is 1. A scalar
#' `var_ratio` gives \eqn{k_1}, and the deeper ratios follow this rule. For
#' sub-units of unequal size drawn by simple random sampling, `var_ratio`
#' is the full vector of length \eqn{S - 1}, for example from [varcomp()].
#'
#' With components referenced to the total unit variance,
#' \eqn{\delta_1=\sigma_1^2/S^2} and \eqn{\delta_2^{tot}=\sigma_2^2/S^2}{delta_2^tot=sigma_2^2/S^2},
#' the three-stage design effect takes the usual form
#' \eqn{1+\delta_1(mq-1)+\delta_2^{tot}(q-1)}{1+delta_1(mq-1)+delta_2^tot(q-1)}.
#' `icc_2` in svyplan is referenced to the within-PSU variance instead, so
#' \eqn{\delta_2=\delta_2^{tot}/(1-\delta_1)}{delta_2=delta_2^tot/(1-delta_1)}.
#'
#' The weighting component (`weights`, or `N` and `n` in `strata`) is the
#' Kish weighting loss. From a vector of planned weights,
#' \deqn{DEFF_{weight} = n\sum_i w_i^2 / (\sum_i w_i)^2,}{DEFF_weight = n sum_i w_i^2 / (sum_i w_i)^2,}
#' and from a planned stratified allocation with stratum sizes \eqn{N_h}
#' and sample sizes \eqn{n_h},
#' \deqn{DEFF_{weight} = n\sum_h N_h^2/n_h / (\sum_h N_h)^2, \quad
#'       n = \sum_h n_h.}{DEFF_weight = n sum_h N_h^2/n_h / (sum_h N_h)^2, n = sum_h n_h.}
#' It is 1 for equal weights and never below 1. It measures the cost of a
#' disproportionate allocation, of weighting classes or of a nonresponse
#' adjustment. Computed from the final weights of a past survey, the same
#' factor removes the weighting loss of that survey from its published
#' design effect. See [varcomp()].
#'
#' The stratification component (`N`, `sd` and `mean` in `strata`) is the
#' gain from stratification and can be below one, as can the clustering
#' component with a `var_ratio` below 1, and the calibration component.
#' With \eqn{W_h = N_h/N},
#' \deqn{DEFF_{strata} = \sum_h W_hS_h^2 /
#'       \left(\sum_h W_hS_h^2 + \sum_h W_h(\bar y_h - \bar y)^2\right).}{DEFF_strata = sum_h W_hS_h^2 / (sum_h W_hS_h^2 + sum_h W_h(ybar_h - ybar)^2 ).}
#' It measures the gain under *proportional* allocation. The departure from
#' proportional allocation is in the weighting component, so the two
#' components do not count the same effect twice.
#'
#' The calibration component (`aux_r2`) approximates the variance reduction
#' of GREG or linear calibration on auxiliary variables with an expected
#' squared correlation \eqn{R^2 \in [0, 1)}{R^2 in [0, 1)}, and multiplies
#' the design effect by \eqn{1 - R^2}. When the `sd`, `var` or `icc` inputs
#' were computed from regression residuals rather than from the variable,
#' `aux_r2` would count the same gain twice and is left unset.
#'
#' ## Accuracy of the product
#'
#' The product of components given by hand is the Kish approximation. For an
#' `icc` within strata that is common to the strata, it is exact when the
#' allocation is proportional or the stratum standard deviations are equal,
#' and not otherwise. The error can have
#' either sign, so the product is not a bound. The weighting component
#' counts a disproportionate allocation as a loss without regard to the
#' strata that receive more units. A Neyman allocation over strata whose
#' `sd` differ much therefore gets a design effect well above its variance
#' ratio, and a constraint that forces units into a low-variance stratum
#' gets one well below it. The print marks a product of several components
#' as approximate.
#'
#' ## The variance ratio of an allocation
#'
#' For an [n_alloc()] result, no approximation is needed.
#' `design_effect(alloc)` returns the variance ratio of the allocation
#' itself,
#' \deqn{D = \frac{1}{S^2}\Big(\sum_h n_hc_h\Big)\sum_h \frac{W_h^2S_h^2d_hF_h}{n_hc_h},}{D = (1/S^2) (sum_h n_h c_h) sum_h W_h^2 S_h^2 d_h F_h / (n_h c_h),}
#' \deqn{S^2 = \sum_h W_hS_h^2 + \sum_h W_h(\bar y_h - \bar y)^2,}{S^2 = sum_h W_h S_h^2 + sum_h W_h (ybar_h - ybar)^2,}
#' with \eqn{W_h} the share of stratum \eqn{h} in the eligible population
#' \eqn{N_he_h}{N_h e_h}, where \eqn{e_h} is its `eligibility_rate` times
#' its `eligible_per_unit`, \eqn{d_h} the `deff` of stratum \eqn{h} and
#' \eqn{F_h} its clustering component, computed as \eqn{DEFF_{cluster}}{DEFF_cluster}
#' from the homogeneities, variance ratios and takes of the stratum. For two
#' stages, \eqn{F_h = k_h(1 + \delta_h(m_hr_h - 1))}{F_h = k_h (1 + delta_h (m_h r_h - 1))},
#' with \eqn{m_hr_h}{m_h r_h} the take that responds. The `deff` of the
#' allocation is counted once. \eqn{n_hc_h}{n_h c_h} counts
#' the units of stratum \eqn{h} that respond and are in scope, with
#' \eqn{c_h} the product of its response rates at every stage and
#' \eqn{e_h}, because the variance of the plan is formed on those units. Equal
#' rates cancel. When the rates differ, a stratum with a low response rate
#' has a larger share of the variance than its share of the issued sample,
#' and the ratio includes that loss. A `deff` per stratum weights the
#' contribution of its stratum, and a scalar `deff` multiplies the ratio.
#' Joint designs from [n_alloc_joint()] and their assessments can have a
#' different variance ratio for each measure, and [prec_alloc_joint()] gives
#' the precision of each measure.
#'
#' The clustering component uses the takes that respond, because
#' [n_alloc()] sizes the design on those takes. A lower response rate of
#' the ultimate units therefore lowers the clustering component of its
#' stratum. The ratio decreases when that rate decreases in every stratum,
#' and can rise when it decreases in some strata only, because unequal
#' rates change the weights across strata. The ratio describes the
#' variance model of the allocation, not the model of its gross take. PSU response does not enter the factor, because it removes
#' whole clusters rather than reducing the take of the clusters that
#' respond.
#'
#' The ratio is computed without finite population correction, on the
#' planning scale of the component arguments. [prec_alloc()] applies the
#' correction of each stratum, so a ratio formed from its variance can
#' differ from `design_effect(alloc)` when the sampling fractions are
#' large. [prec_alloc()] gives the variance of the design.
#'
#' @references
#' Kish, L. (1965). *Survey Sampling*. Wiley.
#'
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). *Practical Tools for
#' Designing and Weighting Survey Samples*, 2nd ed. Springer. Chapter 9.
#'
#' @family design input functions
#' @seealso [effective_n()] for the effective sample size, [varcomp()] for
#'   estimating `icc` and `var_ratio`, [n_cluster()] for optimizing a
#'   multistage design.
#'
#' @examples
#' # Clustering: 25 households per cluster, homogeneity 0.05
#' d <- design_effect(icc = 0.05, take = 25)
#' d
#' as.data.frame(d)
#'
#' # The same design with an expected calibration gain
#' design_effect(icc = 0.05, take = 25, aux_r2 = 0.25)
#'
#' # One design effect per stratum, from a common icc and the takes. Each
#' # call returns a scalar, so sapply() returns a numeric vector.
#' sapply(c(20, 25, 30), function(m) design_effect(icc = 0.03, take = m))
#'
#' # Three stages: 10 SSUs per PSU, 4 units per SSU
#' design_effect(icc = c(0.01, 0.05), take = c(10, 4))
#'
#' # Four stages: 5 EAs per district, 4 segments per EA, 8 households per segment
#' design_effect(icc = c(0.01, 0.03, 0.06), take = c(5, 4, 8))
#'
#' # Weighting loss of a planned set of weights
#' design_effect(weights = rep(c(1, 4), c(300, 100)))
#'
#' # A planned stratified allocation: weighting loss and stratification gain
#' frame <- data.frame(
#'   N    = c(50000, 120000),
#'   n    = c(600, 400),
#'   sd   = c(12, 20),
#'   mean = c(55, 48)
#' )
#' design_effect(strata = frame)
#'
#' # Clustering and weighting together, passed to a sizing function
#' deff <- design_effect(icc = 0.05, take = 25, strata = frame)
#' deff
#' n_prop(p = 0.3, moe = 0.05, deff = deff)
#'
#' # The design features of an existing plan
#' plan <- n_cluster(stage_cost = c(500, 50), icc = 0.05, cv = 0.05,
#'                   unit_relvar = (1 - 0.3) / 0.3)
#' design_effect(plan)
#'
#' @name design_effect
#' @export
design_effect <- function(x = NULL, ...) {
  # With no object to dispatch on, UseMethod() would dispatch on the first
  # element of ..., which here is a planning component, not an object.
  if (missing(x) || is.null(x)) {
    return(design_effect.default(NULL, ...))
  }
  UseMethod("design_effect")
}

#' @describeIn design_effect Builds the design effect from planning
#'   components. A component not used is left `NULL`.
#'
#' @param icc Homogeneity of units within a cluster, in \eqn{[0, 1]}, a
#'   vector of length `stages - 1`: a scalar for two stages, two values for
#'   three stages. It is the survey planning measure that [varcomp()]
#'   returns, not the intraclass correlation of a mixed model. With
#'   `strata`, it is the homogeneity within strata, not over the whole
#'   population.
#' @param take Take per parent unit at stages 2 to \eqn{S}, of length
#'   `stages - 1` like `icc`: units per PSU for two stages, SSUs per PSU and
#'   units per SSU for three. Required with `icc`.
#' @param var_ratio Ratio of the unit variance of the components to the
#'   unit variance of the variable, default 1. A scalar gives stage 1, and
#'   deeper ratios follow `k_s = k_{s-1} * (1 - icc_{s-1})`. A vector of the
#'   length of `icc` is for sub-units of unequal size drawn by simple random
#'   sampling. See Details.
#' @param weights Numeric vector of planned sampling weights, one per
#'   sampled unit. Only their relative variation matters. For an
#'   [n_alloc()] result, `weights` is an *additional* expected weighting
#'   adjustment on top of the allocation, such as a nonresponse correction
#'   or a calibration step. The weights of the allocation itself are not
#'   given there, because the stratum takes already include them and the
#'   disproportion would count twice. The `allocation` component is exact
#'   for the plan, and the weighting component is the Kish approximation, so
#'   with `weights` the result is approximate and printed as such.
#' @param strata Data frame of a planned stratified allocation, one row per
#'   stratum, with the column names of [n_alloc()]. `N` with `n` gives the
#'   weighting component, and `N` with `sd` and `mean` the stratification
#'   component. All four give both.
#' @param aux_r2 Optional anticipated squared correlation \eqn{R^2} in
#'   \eqn{[0, 1)} between the survey variable and auxiliary calibration
#'   variables. It multiplies the design effect by \eqn{1 - R^2}. When the
#'   variance or `icc` inputs are computed on residuals, it is left unset.
#' @param solution For an [n_cluster()] or [n_alloc()] result, the solution
#'   read: `"integer"` (default), the design that `print()` and
#'   [design_df()] describe, or `"continuous"`.
#'
#' @export
design_effect.default <- function(
  x = NULL,
  ...,
  icc = NULL,
  take = NULL,
  var_ratio = 1,
  weights = NULL,
  strata = NULL,
  aux_r2 = NULL
) {
  .check_unused_dots(...)
  if (!is.null(x)) {
    stop(
      "'x' must be a svyplan result or NULL. Pass planning components by name (icc, take, weights, strata, aux_r2)",
      call. = FALSE
    )
  }
  .deff_compose(
    icc = icc,
    take = take,
    var_ratio = var_ratio,
    weights = weights,
    strata = strata,
    aux_r2 = aux_r2
  )
}

#' @describeIn design_effect A bare number is an error, because it does
#'   not identify the design component it describes.
#' @export
design_effect.numeric <- function(x, ...) {
  stop(
    "design_effect() takes its planning components by name. Use design_effect(weights = w) for the weighting loss of a planned weight vector, or survey::svymean(deff = TRUE) to estimate a design effect from collected data",
    call. = FALSE
  )
}

#' @describeIn design_effect Reads `icc`, `var_ratio` and the stage takes
#'   of an [n_cluster()] or [prec_cluster()] result, the integer solution of an
#'   [n_cluster()] result unless `solution = "continuous"`. The takes are those
#'   that respond, with `eligibility_rate` and `eligible_per_unit` at the
#'   final stage, so the design effect and `cv` describe one design. A plan
#'   sized from an indicator table has no single design effect and is an
#'   error.
#' @export
design_effect.svyplan_cluster <- function(
  x,
  ...,
  weights = NULL,
  strata = NULL,
  aux_r2 = NULL,
  solution = "integer"
) {
  .check_unused_dots(...)
  solution <- .match_solution(solution, several = FALSE)
  if ("deff" %in% names(x$indicators)) {
    stop(
      "this plan was sized from the 'deff' column of an 'indicators' table, and each row's design effect is in $indicators$deff",
      call. = FALSE
    )
  }
  if (!is.null(x$indicators)) {
    stop(
      paste(
        "this plan sizes an 'indicators' table, where each row has",
        "its own icc and each domain its own takes, so it has no",
        "single design effect; build one row's with design_effect(icc =",
        "..., take = ...) from its icc and the whole takes"
      ),
      call. = FALSE
    )
  }
  take <- .deff_cluster_takes(
    .cluster_design_n(x, identical(solution, "continuous")),
    x$stages,
    x$params
  )
  out <- .deff_compose(
    icc = x$params$icc,
    take = take,
    var_ratio = x$params$var_ratio %||% 1,
    weights = weights,
    strata = strata,
    aux_r2 = aux_r2
  )
  .deff_with_input(out, x$params[["deff"]])
}

#' @describeIn design_effect Reads the design of a [prec_cluster()] result
#'   as for [n_cluster()], or the stratum counts of a [prec_alloc()] result
#'   as for [n_alloc()]. The other `svyplan_prec` types return their input
#'   `deff`.
#' @export
design_effect.svyplan_prec <- function(
  x,
  ...,
  weights = NULL,
  strata = NULL,
  aux_r2 = NULL
) {
  .check_unused_dots(...)
  if (x$type %in% c("alloc", "alloc_joint")) {
    .deff_no_strata(strata)
    return(.deff_alloc(x, weights, aux_r2 = aux_r2))
  }
  if (!identical(x$type, "cluster")) {
    .refuse_components(weights, strata, aux_r2)
    return(.deff_from_input(x))
  }
  if ("deff" %in% names(x$params$indicators)) {
    stop(
      "this precision result was computed from the 'deff' column of an 'indicators' table, and each row's design effect is in $params$indicators$deff",
      call. = FALSE
    )
  }
  if (!is.null(x$params$indicators)) {
    stop(
      "design_effect() requires a single-indicator cluster result; this result has multiple indicators with different ICCs",
      call. = FALSE
    )
  }
  take <- .deff_cluster_takes(x$params$n, x$params$stages, x$params)
  out <- .deff_compose(
    icc = x$params$icc,
    take = take,
    var_ratio = x$params$var_ratio %||% 1,
    weights = weights,
    strata = strata,
    aux_r2 = aux_r2
  )
  .deff_with_input(out, x$params[["deff"]])
}

#' @describeIn design_effect Reads `icc` and `var_ratio` of a [varcomp()]
#'   estimate. The stage takes are a design choice, so `take`, of length
#'   `stages - 1`, is required.
#' @export
design_effect.svyplan_varcomp <- function(
  x,
  ...,
  take = NULL,
  weights = NULL,
  strata = NULL,
  aux_r2 = NULL
) {
  .check_unused_dots(...)
  if (!is.null(x$strata)) {
    stop(
      "stratified varcomp: pass one stratum's icc and var_ratio (see the $strata table)",
      call. = FALSE
    )
  }
  if (identical(x$source, "deff") && is.null(take)) {
    # Never default to the source take. It returns the previous design's number.
    stop(
      sprintf(
        "'take' is required. This 'icc' was backed out of a design effect at take = %.4g; give the planned take",
        x$params[["take"]]
      ),
      call. = FALSE
    )
  }
  out <- .deff_compose(
    icc = x$icc,
    take = take,
    var_ratio = x$var_ratio,
    weights = weights,
    strata = strata,
    aux_r2 = aux_r2
  )
  if (
    identical(x$source, "data") && "strata" %in% names(attr(out, "components"))
  ) {
    warning(
      "the 'icc' of an unstratified varcomp() includes the variance between strata, which 'strata' also counts. Estimate it with varcomp(strata = ) and pass the within-strata icc",
      call. = FALSE
    )
  }
  out
}

#' @describeIn design_effect Reads the planned allocation of an
#'   [n_alloc()] result, at its whole counts and whole takes unless
#'   `solution = "continuous"`, as `print()` and [design_df()] do. It returns the
#'   variance ratio of the allocation, computed from the stratum sizes,
#'   takes, standard deviations, means and cluster factors, not a product of
#'   weighting and stratification approximations. An allocation from
#'   stratum sizes alone has no variance to compare, and returns the Kish
#'   weighting loss of its takes that respond,
#'   \eqn{\sum_h n_hc_h \sum_h W_h^2 / (n_hc_h)}{sum(n_h c_h) sum(W_h^2 / (n_h c_h))},
#'   the ratio when every stratum has the same variance. `weights` is for an
#'   *additional* expected adjustment only. See the `weights` argument.
#' @export
design_effect.svyplan_alloc <- function(
  x,
  ...,
  weights = NULL,
  aux_r2 = NULL,
  solution = "integer"
) {
  .check_unused_dots(...)
  solution <- .match_solution(solution, several = FALSE)
  .deff_alloc(
    .alloc_design(x, solution),
    weights,
    aux_r2 = aux_r2,
    solution = solution
  )
}

#' An allocation fit assessed at its integer solution, unless asked otherwise
#' @keywords internal
#' @noRd
.alloc_design <- function(x, solution = "integer") {
  if (is.null(x[["continuous"]])) {
    return(x)
  }
  if (
    identical(solution, "integer") &&
      identical(x$type, "alloc") &&
      !all(is.na(x$detail[["sd"]]))
  ) {
    return(prec_alloc(x))
  }
  .solution_view(x, solution)
}

#' An allocation table with its sizes and design takes under plain names
#'
#' A fit stores them dotted, an assessment of given sizes plain.
#' @keywords internal
#' @noRd
.alloc_plain_detail <- function(d) {
  if (!".n" %in% names(d)) {
    return(d)
  }
  takes <- grep("^\\.take_[0-9]+$", names(d), value = TRUE)
  d <- d[setdiff(names(d), substring(takes, 2L))]
  moved <- names(d) %in% c(".n", takes)
  names(d)[moved] <- substring(names(d)[moved], 2L)
  d
}

#' @describeIn design_effect Returns the input `deff` of a result with one
#'   indicator. An [n_multi()] result is an error.
#' @export
design_effect.svyplan_n <- function(x, ..., weights = NULL) {
  .check_unused_dots(...)
  .refuse_components(weights)
  .deff_from_input(x)
}

#' The input `deff` of a result with one indicator
#' @keywords internal
#' @noRd
.input_deff <- function(x) {
  if (identical(x$type, "multi")) {
    stop(
      "each indicator of a multi-indicator result has its own design effect, in the 'deff' column of its table",
      call. = FALSE
    )
  }
  as.double(x$params[["deff"]] %||% 1)
}

#' @keywords internal
#' @noRd
.deff_from_input <- function(x) {
  deff <- .input_deff(x)
  .new_svyplan_deff(
    deff,
    components = c(input = deff),
    notes = c(input = sprintf("input deff = %.4g", deff))
  )
}

#' Design components apply to a design that a result stores
#' @keywords internal
#' @noRd
.refuse_components <- function(weights = NULL, strata = NULL, aux_r2 = NULL) {
  given <- c(
    weights = !is.null(weights),
    strata = !is.null(strata),
    aux_r2 = !is.null(aux_r2)
  )
  if (any(given)) {
    stop(
      .quote_names(names(given)[given]),
      " cannot be combined with the input 'deff' of this result. Give the components without 'x'",
      call. = FALSE
    )
  }
}

#' Design effect of a one-measure allocation at its own stratum rates
#' @keywords internal
#' @noRd
.deff_alloc <- function(
  x,
  weights = NULL,
  aux_r2 = NULL,
  solution = "integer"
) {
  if (!x$type %in% c("alloc", "alloc_joint")) {
    stop(
      sprintf(
        "design_effect() accepts a stratified allocation; this is a '%s' result, whose design effect is its input 'deff'",
        x$type
      ),
      call. = FALSE
    )
  }
  if (identical(x$type, "alloc_joint") || !is.null(x$params$measures)) {
    stop(
      paste(
        "a joint allocation optimizes several measures at once, and",
        "they do not share one variance ratio; take the measure-specific",
        "precision from prec_alloc_joint() instead"
      ),
      call. = FALSE
    )
  }
  if (all(is.na(x$detail[["sd"]]))) {
    # A size-only allocation identifies no variance ratio. Its weights are
    # all it has, and under equal stratum variances their loss is the ratio.
    rates <- .alloc_summary_response_rates(x)
    n_h <- x$detail[["n"]] %||% x$detail$.n
    loss <- .deff_from_allocation(
      x$detail$N * rates$eligibility,
      n_h * rates$combined
    )
    components <- c(weighting = loss$value)
    notes <- c(
      weighting = paste0(
        loss$note,
        if (identical(solution, "continuous")) {
          ", continuous takes"
        } else {
          ", whole takes"
        },
        ", equal stratum variances assumed (Kish)"
      )
    )
  } else {
    ratio <- .deff_alloc_ratio(x)
    components <- c(allocation = ratio$value)
    notes <- c(allocation = ratio$note)
  }
  if (!is.null(weights)) {
    extra <- .deff_from_weights(weights)
    components <- c(components, weight = extra$value)
    notes <- c(notes, weight = paste0(extra$note, " (Kish)"))
  }
  if (!is.null(aux_r2)) {
    cal <- .deff_from_calibration(aux_r2)
    components <- c(components, calibration = cal$value)
    notes <- c(notes, calibration = cal$note)
  }
  .new_svyplan_deff(prod(components), components = components, notes = notes)
}

#' Refuse a strata table on an allocation, which carries its own strata
#' @keywords internal
#' @noRd
.deff_no_strata <- function(strata) {
  if (!is.null(strata)) {
    stop(
      "an allocation has its strata; drop 'strata'",
      call. = FALSE
    )
  }
}

#' Variance ratio of a one-measure stratified allocation
#'
#' Computed without FPCs. A Kish factor times a stratification factor is not a
#' substitute, as it is exact only when the stratum SDs agree.
#' @keywords internal
#' @noRd
.deff_alloc_ratio <- function(x) {
  detail <- .alloc_plain_detail(x$detail)
  missing_cols <- setdiff(c("N", "n", "sd", "mean"), names(detail))
  if (length(missing_cols) > 0L) {
    stop(
      sprintf(
        paste(
          "this allocation has no %s column, so the population variance",
          "the design effect divides by is not identified; add %s to the",
          "n_alloc() frame, or use prec_alloc() for the variance itself"
        ),
        paste(sQuote(missing_cols), collapse = " or "),
        paste(sQuote(missing_cols), collapse = " and ")
      ),
      call. = FALSE
    )
  }
  rates <- .alloc_summary_response_rates(x)
  W <- detail$N * rates$eligibility / sum(detail$N * rates$eligibility)
  n <- detail$n
  factor_h <- .deff_alloc_factor(x$params$frame, detail, rates$stage_mat)
  parts <- .deff_variance_parts(W, detail$sd, detail$mean)
  if (parts$within <= 0) {
    stop(
      paste(
        "the allocation has no within-stratum variability to summarize:",
        "every 'sd' is zero, so the ratio is 0 or undefined"
      ),
      call. = FALSE
    )
  }
  # The allocation's deff enters the ratio exactly once.
  deff_h <- x$params$deff %||% 1
  if (length(deff_h) > 1L && length(deff_h) != nrow(detail)) {
    stop("'deff' length does not match the allocation's strata", call. = FALSE)
  }
  deff_h <- .alloc_resolve_h(
    deff_h,
    x$params$frame,
    "deff",
    nrow(detail),
    .check_deff_h
  )
  m <- n * rates$combined
  value <- sum(m) * sum(W^2 * detail$sd^2 * deff_h * factor_h / m) / parts$total
  clustered <- is.data.frame(x$params$frame) &&
    .alloc_is_cluster(x$params$frame) &&
    !is.null(detail[["take_2"]])
  qualifications <- c(
    if (clustered) "per-stratum clustering",
    if (!isTRUE(all.equal(unname(deff_h), rep(1, length(deff_h))))) {
      sprintf("input deff = %s", paste(signif(deff_h, 4), collapse = ", "))
    }
  )
  list(
    value = value,
    note = sprintf(
      "%s, n = %.4g%s (direct variance ratio)",
      .fmt_count_noun(nrow(detail), "stratum", "strata"),
      sum(n),
      if (length(qualifications) > 0L) {
        paste0(", ", paste(qualifications, collapse = ", "))
      } else {
        ""
      }
    )
  )
}

#' Per-stratum clustering factor of an allocation, or one where there is none
#'
#' The bracket reads the responding take, `take_2 * unit_resp_rate`, as the
#' allocation does. PSU response is absent by design, as it removes clusters.
#' @keywords internal
#' @noRd
.deff_alloc_factor <- function(frame, detail, stage_resp_mat = NULL) {
  H <- nrow(detail)
  if (
    !is.data.frame(frame) ||
      !.alloc_is_cluster(frame) ||
      is.null(detail[["take_2"]]) ||
      nrow(frame) != H
  ) {
    return(rep(1, H))
  }
  S <- .alloc_detect_stages(frame)
  if (is.null(stage_resp_mat)) {
    stage_resp_mat <- matrix(1, nrow = H, ncol = S)
  }
  out <- numeric(H)
  for (h in seq_len(H)) {
    icc_h <- vapply(
      seq_len(S - 1L),
      function(s) {
        as.numeric(frame[[paste0("icc_", s)]][h])
      },
      numeric(1L)
    )
    vr_h <- numeric(S - 1L)
    for (s in seq_len(S - 1L)) {
      col <- paste0("var_ratio_", s)
      if (col %in% names(frame)) {
        vr_h[s] <- as.numeric(frame[[col]][h])
      } else if (s == 1L) {
        vr_h[1L] <- 1
      } else {
        vr_h[s] <- vr_h[s - 1L] * (1 - icc_h[s - 1L])
      }
    }
    take_h <- vapply(
      2L:S,
      function(s) {
        as.numeric(detail[[paste0("take_", s)]][h]) * stage_resp_mat[h, s]
      },
      numeric(1L)
    )
    out[h] <- .stage_deff_cluster(icc_h, take_h, vr_h)
  }
  out
}

#' Combine the requested planning components into a svyplan_deff
#' @keywords internal
#' @noRd
.deff_compose <- function(
  icc,
  take,
  var_ratio,
  weights,
  strata,
  aux_r2 = NULL
) {
  parts <- numeric(0)
  notes <- character(0)

  if (!is.null(icc) || !is.null(take)) {
    cl <- .deff_from_cluster(icc, take, var_ratio)
    parts[["cluster"]] <- cl$value
    notes[["cluster"]] <- cl$note
  }

  strata <- .deff_check_strata(strata)
  if (!is.null(weights) && !is.null(strata) && !is.null(strata$n)) {
    stop(
      "supply the weighting component once: either 'weights' or 'n' in 'strata'",
      call. = FALSE
    )
  }

  if (!is.null(weights)) {
    wt <- .deff_from_weights(weights)
    parts[["weight"]] <- wt$value
    notes[["weight"]] <- wt$note
  } else if (!is.null(strata) && !is.null(strata$n)) {
    wt <- .deff_from_allocation(strata$N, strata$n)
    parts[["weight"]] <- wt$value
    notes[["weight"]] <- wt$note
  }

  if (!is.null(strata) && !is.null(strata$sd)) {
    st <- .deff_from_strata(strata$N, strata$sd, strata$mean)
    parts[["strata"]] <- st$value
    notes[["strata"]] <- st$note
  }

  if (!is.null(aux_r2)) {
    cal <- .deff_from_calibration(aux_r2)
    parts[["calibration"]] <- cal$value
    notes[["calibration"]] <- cal$note
  }

  if (length(parts) == 0L) {
    stop(
      "no design components supplied. Give at least one of 'icc' with 'take', 'weights', 'strata', or 'aux_r2'",
      call. = FALSE
    )
  }

  .new_svyplan_deff(prod(parts), components = parts, notes = notes)
}

#' Multiply a composed design effect by the 'deff' a cluster design was given
#' @keywords internal
#' @noRd
.deff_with_input <- function(out, deff) {
  if (is.null(deff)) {
    return(out)
  }
  .new_svyplan_deff(
    as.double(out) * deff,
    components = c(attr(out, "components"), input = deff),
    notes = c(attr(out, "notes"), input = sprintf("input deff = %.4g", deff))
  )
}

#' Calibration variance reduction factor from auxiliary R^2
#' @keywords internal
#' @noRd
.deff_from_calibration <- function(aux_r2) {
  if (
    !is.numeric(aux_r2) ||
      length(aux_r2) != 1L ||
      is.na(aux_r2) ||
      !is.finite(aux_r2) ||
      aux_r2 < 0 ||
      aux_r2 >= 1
  ) {
    stop("'aux_r2' must be a single finite number in [0, 1)", call. = FALSE)
  }
  val <- 1 - as.numeric(aux_r2)
  list(
    value = val,
    note = sprintf(
      "aux_r2 = %.4g (factor 1 - R^2 = %.4g)",
      as.numeric(aux_r2),
      val
    )
  )
}

#' Clustering component for arbitrary S >= 2, matching prec_cluster()
#' @keywords internal
#' @noRd
.deff_from_cluster <- function(icc, take, var_ratio) {
  if (is.null(icc) || is.null(take)) {
    stop(
      "the clustering component requires both 'icc' and 'take'",
      call. = FALSE
    )
  }
  icc <- .reorder_stage_vec(icc, "icc")
  var_ratio <- .reorder_stage_vec(var_ratio, "var_ratio")
  check_icc(icc)
  k_len <- length(icc)
  if (
    !is.numeric(take) ||
      length(take) != k_len ||
      anyNA(take) ||
      any(!is.finite(take)) ||
      any(take < 1)
  ) {
    if (
      !is.numeric(take) || anyNA(take) || any(!is.finite(take)) || any(take < 1)
    ) {
      stop("'take' must contain finite numbers >= 1", call. = FALSE)
    }
    stop(
      sprintf("'take' must have length %d (matching 'icc')", k_len),
      call. = FALSE
    )
  }
  if (
    !is.numeric(var_ratio) ||
      !length(var_ratio) %in% c(1L, k_len) ||
      anyNA(var_ratio) ||
      any(!is.finite(var_ratio)) ||
      any(var_ratio <= 0)
  ) {
    stop(
      sprintf(
        "'var_ratio' must contain 1 or %d positive finite value(s)",
        k_len
      ),
      call. = FALSE
    )
  }
  var_ratio <- .expand_var_ratio(var_ratio, icc)
  value <- .stage_deff_cluster(icc, take, var_ratio)
  note <- if (k_len == 1L) {
    sprintf("icc = %.4g, take = %.4g, var_ratio = %.4g", icc, take, var_ratio)
  } else {
    sprintf(
      "%d-stage, icc = (%s), take = (%s), var_ratio = (%s)",
      k_len + 1L,
      paste(sprintf("%.4g", icc), collapse = ", "),
      paste(sprintf("%.4g", take), collapse = ", "),
      paste(sprintf("%.4g", var_ratio), collapse = ", ")
    )
  }
  list(value = as.numeric(value), note = note)
}

#' Weighting component from a vector of planned weights
#' @keywords internal
#' @noRd
.deff_from_weights <- function(w) {
  check_weights(w, "weights")
  n <- length(w)
  ## Scale-free, and dividing by the largest keeps w^2 inside the doubles.
  w <- w / max(w)
  value <- n * sum(w^2) / sum(w)^2
  list(
    value = value,
    note = sprintf(
      "%d planned weights, cv(w) = %.4g",
      n,
      sqrt(max(value - 1, 0))
    )
  )
}

#' Weighting component implied by a stratified allocation
#'
#' Equivalent to .deff_from_weights() on the weights N_h / n_h replicated
#' n_h times, without materializing them.
#' @keywords internal
#' @noRd
.deff_from_allocation <- function(N, n) {
  total_n <- sum(n)
  value <- total_n * sum(N^2 / n) / sum(N)^2
  list(
    value = value,
    note = sprintf(
      "%s, n = %.4g",
      .fmt_count_noun(length(N), "stratum", "strata"),
      total_n
    )
  )
}

#' Split a stratified population variance into its two parts
#'
#' Equal means cancel to rounding noise, so the between term is compared with
#' that noise, never with an absolute threshold.
#' @keywords internal
#' @noRd
.deff_variance_parts <- function(share, sd, mean) {
  within <- sum(share * sd^2)
  deviation <- mean - sum(share * mean)
  between <- sum(share * deviation^2)
  noise <- (.Machine$double.eps * max(abs(mean)))^2
  if (between <= noise) {
    between <- 0
  }
  list(within = within, between = between, total = within + between)
}

#' Stratification component under proportional allocation
#' @keywords internal
#' @noRd
.deff_from_strata <- function(N, sd, mean) {
  if (is.null(mean)) {
    stop(
      "the stratification component requires 'mean' with 'N' and 'sd' in 'strata'",
      call. = FALSE
    )
  }
  share <- N / sum(N)
  parts <- .deff_variance_parts(share, sd, mean)
  if (parts$within <= 0) {
    stop(
      paste(
        "'strata' has no within-stratum variability: every 'sd' is zero,",
        "so the stratification component is 0 or undefined"
      ),
      call. = FALSE
    )
  }
  list(
    value = parts$within / parts$total,
    note = sprintf(
      "%s, between-stratum share %.4g",
      .fmt_count_noun(length(N), "stratum", "strata"),
      parts$between / parts$total
    )
  )
}

#' Validate a stage take
#' @keywords internal
#' @noRd
.deff_check_take <- function(size, name) {
  check_scalar(size, name)
  if (size < 1) {
    stop(sprintf("'%s' must be at least 1", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Validate the stratum table and return only the usable columns
#' @keywords internal
#' @noRd
.deff_check_strata <- function(strata) {
  if (is.null(strata)) {
    return(NULL)
  }
  strata <- .check_table_columns(strata, "'strata'")
  if (!is.data.frame(strata) || nrow(strata) == 0L) {
    stop("'strata' must be a non-empty data frame", call. = FALSE)
  }
  if (is.null(strata[["N"]])) {
    stop(
      "'strata' must have an 'N' column of stratum population sizes",
      call. = FALSE
    )
  }
  out <- list(N = .deff_check_column(strata$N, "N", positive = TRUE))
  if (!is.null(strata[["n"]])) {
    out$n <- .deff_check_column(strata$n, "n", positive = TRUE)
    if (any(out$n > out$N)) {
      stop("'strata$n' cannot exceed 'strata$N'", call. = FALSE)
    }
  }
  if (!is.null(strata[["sd"]]) && !is.null(strata[["var"]])) {
    stop(
      "'strata' gives both 'sd' and 'var'. Supply one of them",
      call. = FALSE
    )
  }
  if (!is.null(strata[["mean"]]) && !is.null(strata[["p"]])) {
    stop(
      "'strata' gives both 'mean' and 'p'. Supply one of them",
      call. = FALSE
    )
  }
  if (!is.null(strata[["p"]])) {
    p <- .deff_check_column(strata$p, "p", positive = FALSE)
    if (any(p < 0 | p > 1)) {
      stop("'strata$p' must be in [0, 1]", call. = FALSE)
    }
  }
  if (!is.null(strata[["sd"]])) {
    out$sd <- .deff_check_column(strata$sd, "sd", positive = FALSE)
    if (any(out$sd < 0)) {
      stop("'strata$sd' must be non-negative", call. = FALSE)
    }
  } else if (!is.null(strata[["var"]])) {
    v <- .deff_check_column(strata$var, "var", positive = FALSE)
    if (any(v < 0)) {
      stop("'strata$var' must be non-negative", call. = FALSE)
    }
    out$sd <- sqrt(v)
  } else if (!is.null(strata[["p"]])) {
    ## The within and between parts then add to pbar * (1 - pbar) exactly,
    ## the split the two-phase frame uses.
    out$sd <- sqrt(strata$p * (1 - strata$p))
  }
  if (!is.null(strata[["mean"]])) {
    out$mean <- .deff_check_column(strata$mean, "mean", positive = FALSE)
  } else if (!is.null(strata[["p"]])) {
    out$mean <- .deff_check_column(strata$p, "p", positive = FALSE)
  }
  if (is.null(out$n) && is.null(out$sd)) {
    stop(
      "'strata' requires 'n' for the weighting component, or 'sd' and 'mean' for the stratification component",
      call. = FALSE
    )
  }
  out
}

#' Validate one stratum column
#' @keywords internal
#' @noRd
.deff_check_column <- function(value, name, positive) {
  if (!is.numeric(value) || anyNA(value) || any(!is.finite(value))) {
    stop(
      sprintf("'strata$%s' must contain finite non-missing numbers", name),
      call. = FALSE
    )
  }
  if (positive && any(value <= 0)) {
    stop(sprintf("'strata$%s' must be positive", name), call. = FALSE)
  }
  as.numeric(value)
}

#' Stage sizes of a cluster fit, its integer solution unless asked otherwise
#' @keywords internal
#' @noRd
.cluster_design_n <- function(x, continuous = FALSE) {
  if (continuous) .continuous(x)$n else x$n
}

#' The responding takes a cluster result's precision reads
#'
#' Each stage keeps the share of its units that respond, and the last stage
#' the ultimate-unit rate times `eligible_per_unit`, as in the precision kernel.
#' PSU response removes whole clusters, so it does not enter a take.
#' @keywords internal
#' @noRd
.deff_cluster_takes <- function(n, stages, params) {
  rr <- params[["resp_rate"]] %||% 1
  rates <- if (length(rr) == stages) {
    as.numeric(rr)
  } else {
    r <- rep(1, stages)
    r[stages] <- as.numeric(rr[1L])
    r
  }
  rates[stages] <- rates[stages] *
    (params[["eligibility_rate"]] %||% 1) *
    (params[["eligible_per_unit"]] %||% 1)
  take <- unname(as.numeric(n[2L:stages])) * rates[2L:stages]
  ## The fit clamps a take to one expected response, and n * r can land a
  ## bit below it, as .check_expected_take() allows.
  take[take < 1 & take >= 1 - 1e-9] <- 1
  take
}
