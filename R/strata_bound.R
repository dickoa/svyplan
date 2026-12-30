#' Filter a plan for boundary determination
#'
#' A vector `unit_cost` is dropped because `strata_bound()` orders strata by
#' `x`, not by frame row. A scalar passes through.
#' @keywords internal
#' @noRd
.strata_plan_defaults <- function(plan) {
  if (is.null(plan)) {
    return(NULL)
  }
  if (!inherits(plan, "svyplan_profile")) {
    stop("'plan' must be a svyplan object", call. = FALSE)
  }
  cost <- plan$defaults$unit_cost
  if (!is.null(cost) && length(cost) > 1L) {
    stop(
      "'plan' has a vector 'unit_cost'; strata_bound() orders costs from the lowest to the highest stratum, not by allocation-frame row, so pass 'unit_cost' explicitly here",
      call. = FALSE
    )
  }
  plan
}

#' Strata boundaries for survey design
#'
#' Computes the cutpoints of a continuous stratification variable that
#' minimize the variance of a stratified estimate of its mean or total, by
#' the cumulative root frequency rule of Dalenius and Hodges, a geometric
#' progression, a coordinate search after Lavall\enc{é}{e}e and Hidiroglou,
#' or the random search of Kozak.
#'
#' @param x Numeric vector of finite values of the stratification variable,
#'   without missing values.
#' @param n_strata Number of strata to search for, a whole number of at
#'   least 2, including the take-all stratum when `take_all_above` is given.
#'   Every sampled stratum must contain at least two population units, so a
#'   request that only sparse or tied data could meet is an error, not a
#'   partition with a stratum without variance. A take-all stratum is
#'   enumerated, so one unit is enough there. Optional with `boundaries`.
#' @param ... Arguments passed to the default method. An unused argument is
#'   an error, and every argument after `n_strata` must be named.
#' @param boundaries Boundaries fixed in advance, an increasing numeric vector
#'   without the two ends of the range, such as size classes or [quantile()]
#'   values. A unit equal to a boundary belongs to the lower stratum, so 19
#'   separates the integer classes 10 to 19 and 20 to 49. `method`, `n_class`,
#'   `max_iter` and `n_restart` are then errors. `numeric(0)` gives one
#'   stratum, and a stratum may have one unit.
#' @param n Target total sample size, a whole number. At most one of `n` and
#'   `cv` is given, and methods `"lh"` and `"kozak"` require one. With
#'   neither, methods `"cumrootf"` and `"geo"` and given `boundaries` report
#'   the allocation at half the population size.
#' @param cv Target coefficient of variation of the estimated mean or total
#'   of `x`. `cv = 0.05` requires a standard error of at most 5 percent of
#'   the estimate.
#' @param method Stratification method: `"cumrootf"` (Dalenius and
#'   Hodges), `"geo"` (geometric progression), `"lh"` (coordinate search,
#'   default) or `"kozak"` (random search). See Details.
#' @param alloc Allocation rule, `"optimal"` (default), `"neyman"`,
#'   `"proportional"` or `"power"` (Bankier). See Details.
#' @param alloc_q Exponent of the Bankier allocation, in \eqn{[0, 1]}, used
#'   by `alloc = "power"` only. Default 0.5. `alloc_q = 1` gives the Neyman
#'   allocation, and `alloc_q = 0` an allocation proportional to the
#'   population coefficients of variation. The rule does not in general
#'   equalize the stratum coefficients of variation.
#' @param unit_cost Unit costs of the strata, from the lowest to the highest
#'   stratum, a scalar or `n_strata` values. `NULL` (default) gives equal
#'   costs, under which `"optimal"` and `"neyman"` are the same. Under
#'   `"optimal"` with unequal costs and a `cv` target, the boundaries
#'   minimize the cost of the design rather than its size.
#' @param take_all_above Take-all threshold. Units with
#'   `x >= take_all_above` form a census stratum. With a response rate below
#'   1, its respondents are a subsample, so its variance counts against a
#'   `cv` target.
#' @param deff Design effect, a positive number, default 1. It multiplies
#'   the variance of the stratified mean as in [n_alloc()], so that `cv` and
#'   `n` have the same meaning in both functions. A scalar does not move the
#'   boundaries. See Details.
#' @param resp_rate Expected response rate among eligible units, in
#'   (0, 1\], default 1. `n` is the sample fielded, as in [n_alloc()]. See
#'   the nonresponse section of [svyplan-package] for what the rate counts.
#' @param eligibility_rate Proportion of issued units in scope, in (0, 1\],
#'   default 1. `n * resp_rate * eligibility_rate` is the number of
#'   respondents, and the finite population correction uses the population
#'   in scope, `N * eligibility_rate`, as in [n_alloc()].
#' @param n_class Number of histogram classes, a positive whole number, for
#'   `method = "cumrootf"` only. Default `NULL`, the Freedman-Diaconis rule.
#'   It is an error with another method.
#' @param max_iter Iteration limit, a positive whole number. For
#'   `method = "lh"` it counts the sweeps over the boundaries (default 200).
#'   For `"kozak"` it limits the moves of each run (default 10,000), which
#'   usually stop earlier by the convergence rule. It is an error with
#'   another method.
#' @param n_restart Number of Kozak runs from each set of starting
#'   boundaries, a positive whole number, for `method = "kozak"` only.
#'   Default `NULL`, that is 5. It is an error with another method.
#' @param plan Optional [svyplan()] profile with design defaults: `alloc`,
#'   `alloc_q`, `deff`, `resp_rate`, `eligibility_rate` and a scalar
#'   `unit_cost`. A profile with a *vector* `unit_cost` is an error, because
#'   `strata_bound()` orders costs from the lowest to the highest stratum
#'   and [n_alloc()] by frame row.
#'
#' @return A `svyplan_strata` object with components:
#' \describe{
#'   \item{boundaries}{Numeric vector of `n_strata - 1` cutpoints.}
#'   \item{n_strata}{Number of strata.}
#'   \item{n}{Total sample size.}
#'   \item{cv}{Coefficient of variation of the whole allocation in
#'     `$strata$n`. `params$cv_continuous` is the coefficient of variation
#'     of the continuous solution, and `params$cv_target` the target.}
#'   \item{strata}{Data frame with one row per stratum: `stratum`, `lower`,
#'     `upper`, `N`, `share`, `sd`, `mean`, `n` and `take_all`. Its `N`,
#'     `sd` and `mean` are the columns of [n_alloc()], which accepts the
#'     table as `frame`.}
#'   \item{method}{Method used, or `"given"` with `boundaries`.}
#'   \item{alloc}{Allocation rule.}
#'   \item{params}{List of the other inputs.}
#'   \item{converged}{Logical, for the iterative methods. For `"kozak"`,
#'     `TRUE` when the best run stopped by its convergence rule rather than
#'     at `max_iter`, or when the boundary sets were enumerated. `TRUE` when
#'     a take-all stratum gives a single sampled stratum, which has no
#'     boundary to search.}
#'   \item{search}{In `cv` mode with `alloc = "neyman"` or `"optimal"`, the
#'     search for the whole allocation in `$strata$n`, with the fields of
#'     `$optimization$search` in [n_alloc()]: `family` (`"whole units"`),
#'     `status` (`"optimal"` when the search proved the allocation best,
#'     `"gap"` when it stopped within `1e-6` of the bound at its node limit,
#'     `"limit"` when it reached its node limit with a larger gap), a lower
#'     `bound` on the sample (`"neyman"`) or the cost (`"optimal"`) and the
#'     relative `gap` to it, `nodes` and `max_nodes`, and the numbers of
#'     stratum sizes listed (`states`) and kept (`kept`). `NULL` in the
#'     other modes, which round.}
#' }
#'
#' @details
#' ## Methods
#'
#' - `"cumrootf"`, the cumulative root frequency rule of Dalenius and
#'   Hodges (1959). It does not iterate and does not require `n` or `cv`.
#' - `"geo"`, the geometric progression of Gunning and Horgan (2004). It
#'   does not iterate and requires `x > 0`. Its spacing is regular on the
#'   log scale, which suits right-skewed positive variables such as income.
#' - `"lh"`, a coordinate search after Lavall\enc{é}{e}e and Hidiroglou
#'   (1988). It starts from quantile boundaries and repeats bounded
#'   one-dimensional minimizations. It requires `n` or `cv`. It is a local
#'   search, neither the published recurrence nor a global optimum.
#' - `"kozak"`, the random search of Kozak (2004), as described by
#'   Baillargeon and Rivest (2011, section 3.3). Each iteration moves one
#'   boundary, chosen at random, by a random number of positions among the
#'   distinct values of `x`, and keeps the move only when it lowers the
#'   objective on a feasible partition. A run stops when the boundaries have
#'   not changed for a set number of iterations, and is then reported as
#'   converged. That rule does not certify a local optimum, and the method
#'   returns the best partition of its runs, without a guarantee of global
#'   optimality. It requires `n` or `cv`.
#'
#'   The settings follow the current \pkg{stratification} package, not the
#'   2011 paper, which uses a largest step of 3, a stopping count of 100,
#'   three runs and enumeration below 1,000 boundary sets. Here the largest
#'   step is a tenth of the distinct values, rounded up and at most 100, and
#'   the stopping count is ten times the step, between 50 and 500.
#'   `n_restart` runs start from each of the cumulative root frequency, the
#'   geometric (when `x > 0`) and the quantile boundaries. With at most
#'   10,000 possible boundary sets, all are evaluated, which gives the exact
#'   optimum.
#'
#' ## Allocation rules
#'
#' - `"proportional"`, \eqn{n_h \propto N_h}{n_h ~ N_h}.
#' - `"neyman"`, \eqn{n_h \propto N_h S_h}{n_h ~ N_h * S_h}, which minimizes
#'   the variance at equal unit costs.
#' - `"optimal"`, \eqn{n_h \propto N_h S_h / \sqrt{c_h}}{n_h ~ N_h * S_h / sqrt(c_h)},
#'   with the unit costs \eqn{c_h}.
#' - `"power"`, the allocation of Bankier (1988),
#'   \eqn{n_h \propto (S_h/|\mu_h|)(N_h|\mu_h|)^q}{n_h ~ (S_h / abs(mean_h)) * (N_h * abs(mean_h))^alloc_q}.
#'   The population coefficient of variation and the default measure
#'   `N * abs(mean)` are computed again for each candidate partition. The
#'   stratum means must not be zero, and `x` must not take both signs. A
#'   different size measure is given as an `alloc_measure` column to
#'   [n_alloc()], on strata built first.
#'
#' With `n`, the whole allocation of `"neyman"`, and of `"optimal"` with
#' equal costs, has the smallest variance among the whole sizes that add up
#' to `n` (Wright, 2014; Friedrich et al., 2015). For `"power"`, the whole
#' sizes minimize the criterion of the rule, not the variance.
#' `"proportional"`, and `"optimal"` with unequal costs, round the
#' continuous allocation by ORIC (Cont and Heidari, 2014), which keeps
#' `sum(n) = n`. With `cv`, `$strata$n` is the smallest whole allocation
#' that meets the target at the boundaries under `"neyman"`, and the
#' cheapest under `"optimal"`. Each sampled stratum has at least two units,
#' or one in a stratum of one unit, and a take-all stratum its census,
#' bounds that recursive Neyman allocation applies (Weso\enc{ł}{l}owski et
#' al., 2022). `$search` reports the search. `"proportional"` and `"power"`
#' are rules, not optima, so with `cv` each of their strata is rounded up.
#'
#' ## The variable of the boundaries
#'
#' The search reads `x` only. \eqn{S_h} is the standard deviation of `x` in
#' a candidate stratum, and the variance minimized is the variance of the
#' estimated mean or total of `x`, so the boundaries are optimal for `x`.
#' For a study variable `y` other than `x`, the boundaries are a proxy, as
#' good as the relation between `y` and `x`, because no model of
#' \eqn{E(y \mid x)}{E(y | x)} or \eqn{Var(y \mid x)}{Var(y | x)} enters.
#' The reported `$cv` is the coefficient of variation for `x`, not for the
#' indicators of the survey. With several study variables, no single `x` is
#' optimal for all of them.
#'
#' ## Design effect, response and the boundaries
#'
#' With \eqn{r} the response rate, \eqn{e} the eligibility rate and
#' \eqn{W_h = N_h / N}, the variance is
#'
#' \deqn{deff \sum_h W_h^2S_h^2\Big(\frac{1}{n_h r e} - \frac{1}{N_h e}\Big),}{deff sum_h W_h^2 S_h^2 (1/(n_h r e) - 1/(N_h e)),}
#'
#' the variance of [n_alloc()], so `cv = 0.05` has the same meaning in both
#' functions and `$n` is a fielded sample in both.
#'
#' A *scalar* `deff` multiplies the variance of every candidate boundary
#' set by the same factor, so it does not move the boundaries. It changes
#' the `n` that a `cv` target requires and the `cv` that a given `n` gives.
#' The cutpoints move only within the tolerance of the local search. A
#' design effect that differs between strata would move them, and a scalar
#' argument cannot express it.
#'
#' The reported `$cv` is the coefficient of variation of the whole
#' allocation in `$strata$n`. The continuous size
#' `$continuous$n` of [n_alloc()] differs from the total here by the rounding to
#' whole units, not by the model. Without a take-all stratum and with
#' `min_n_stratum = 2`, the integer allocation `$detail$.n` of
#' [n_alloc()] equals the allocation here for `"neyman"`, `"optimal"` and
#' `"power"` with a fixed `n`.
#'
#' @family stratified design functions
#' @seealso [predict.svyplan_strata] to assign new data to strata,
#'   [n_alloc()] to allocate a sample to the strata in `$strata`, and
#'   [svyplan()] for design defaults.
#'
#' @references
#' Dalenius, T. and Hodges, J. L., Jr. (1959). Minimum variance
#' stratification. \emph{Journal of the American Statistical Association},
#' 54(285), 88--101.
#'
#' Lavall\enc{é}{e}e, P. and Hidiroglou, M. A. (1988). On the stratification
#' of skewed populations. \emph{Survey Methodology}, 14(1), 33--43.
#'
#' Kozak, M. (2004). Optimal stratification using random search method in
#' agricultural surveys. \emph{Statistics in Transition}, 6(5), 797--806.
#'
#' Baillargeon, S. and Rivest, L.-P. (2011). The construction of stratified
#' designs in R with the package stratification. \emph{Survey Methodology},
#' 37(1), 53--65.
#'
#' Gunning, P. and Horgan, J. M. (2004). A new algorithm for the
#' construction of stratum boundaries in skewed populations. \emph{Survey
#' Methodology}, 30(2), 159--166.
#'
#' Weso\enc{ł}{l}owski, J., Wieczorkowski, R., and W\enc{ó}{o}jciak, W.
#' (2022). Optimality of the recursive Neyman allocation. \emph{Journal of
#' Survey Statistics and Methodology}, 10(5), 1263--1275.
#'
#' Bankier, M. D. (1988). Power allocations: determining sample sizes for
#' subnational areas. \emph{The American Statistician}, 42(3), 174--177.
#'
#' Cont, R. and Heidari, M. (2014). Optimal rounding under integer
#' constraints. \emph{arXiv preprint} arXiv:1501.00014.
#'
#' Friedrich, U., M\enc{ü}{u}nnich, R., de Vries, S., and Wagner, M. (2015).
#' Fast integer-valued algorithms for optimal allocations under constraints in
#' stratified sampling. \emph{Computational Statistics & Data Analysis}, 92,
#' 1--12.
#'
#' Wright, T. (2014). A simple method of exact optimal sample allocation under
#' stratification with any mixed constraint patterns. \emph{Research Report
#' Series} (Statistics #2014-07), U.S. Census Bureau.
#'
#' @examples
#' set.seed(867)
#' x <- rlnorm(500, meanlog = 6, sdlog = 1.5)
#'
#' # Dalenius-Hodges (non-iterative)
#' strata_bound(x, n_strata = 4, method = "cumrootf", n = 100)
#'
#' # Boundaries fixed in advance
#' strata_bound(x, boundaries = c(200, 500, 1500), n = 100)
#'
#' # LH (default, iterative)
#' strata_bound(x, n_strata = 4, n = 100)
#'
#' # Bankier allocation
#' strata_bound(x, n_strata = 4, n = 100, alloc = "power", alloc_q = 0.5)
#'
#' # With take-all stratum
#' strata_bound(x, n_strata = 3, n = 80, take_all_above = quantile(x, 0.95))
#'
#' # Under a clustered design and imperfect response, on the same scale
#' # n_alloc() uses
#' sb <- strata_bound(x, n_strata = 4, cv = 0.08, deff = 1.8,
#'                    resp_rate = 0.85)
#' sb
#'
#' # The strata table is a frame for n_alloc()
#' n_alloc(sb$strata, cv = 0.08, deff = 1.8, resp_rate = 0.85)
#'
#' # The same design assumptions in a profile
#' plan <- svyplan(deff = 1.8, resp_rate = 0.85)
#' strata_bound(x, n_strata = 4, cv = 0.08, plan = plan)
#'
#' @encoding UTF-8
#' @export
strata_bound <- function(x, ...) {
  if (!missing(x)) {
    .res <- .dispatch_plan(x, "x", strata_bound.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("strata_bound")
}

#' @rdname strata_bound
#' @export
strata_bound.default <- function(
  x,
  n_strata,
  ...,
  boundaries = NULL,
  n = NULL,
  cv = NULL,
  method = c("lh", "cumrootf", "geo", "kozak"),
  alloc = c("optimal", "neyman", "proportional", "power"),
  alloc_q = 0.5,
  unit_cost = NULL,
  take_all_above = NULL,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  n_class = NULL,
  max_iter = NULL,
  n_restart = NULL,
  plan = NULL
) {
  .check_target_range(cv = cv)
  .plan <- .merge_plan_args(
    .strata_plan_defaults(plan),
    strata_bound.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(strata_bound.default, c(.plan, list(...))))
  }
  .check_unused_dots(...)
  if (!is.numeric(x) || length(x) < 2L) {
    stop("'x' must be a numeric vector with at least 2 elements", call. = FALSE)
  }
  if (anyNA(x)) {
    stop("'x' must not contain NA values", call. = FALSE)
  }
  if (any(!is.finite(x))) {
    stop("'x' must contain only finite values", call. = FALSE)
  }

  given <- !is.null(boundaries)
  if (given) {
    if (!identical(method, eval(formals(strata_bound.default)$method))) {
      stop(
        "'method' searches for boundaries and 'boundaries' gives them. Supply one of the two",
        call. = FALSE
      )
    }
    boundaries <- .check_given_boundaries(boundaries, take_all_above)
    n_given <- length(boundaries) + 1L + !is.null(take_all_above)
    if (!missing(n_strata)) {
      n_strata <- check_count(n_strata, "n_strata")
      if (n_strata != n_given) {
        stop(
          sprintf(
            "'n_strata' is %d and 'boundaries' gives %s. Leave out 'n_strata'",
            n_strata,
            .fmt_count_noun(n_given, "stratum", "strata")
          ),
          call. = FALSE
        )
      }
    }
    n_strata <- n_given
    method <- "given"
  } else {
    if (missing(n_strata)) {
      stop("'n_strata' is required, or 'boundaries'", call. = FALSE)
    }
    n_strata <- check_count(n_strata, "n_strata", minimum = 2L)
    method <- match.arg(method)
  }

  has_n <- !is.null(n)
  has_cv <- !is.null(cv)
  if (has_n && has_cv) {
    stop("specify at most one of 'n' or 'cv'", call. = FALSE)
  }
  if (method %in% c("lh", "kozak") && !has_n && !has_cv) {
    stop("method '", method, "' requires 'n' or 'cv'", call. = FALSE)
  }
  if (has_n) {
    n <- check_count(n, "n")
  }
  if (has_cv) {
    check_scalar(cv, "cv")
  }

  if (!is.character(alloc)) {
    stop(
      "'alloc' must be one of \"proportional\", \"neyman\", \"optimal\", \"power\"",
      call. = FALSE
    )
  }
  alloc <- match.arg(alloc)
  check_deff(deff)
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  rate <- resp_rate * eligibility_rate
  # At a gross n the variance is the one at resp_rate alone times
  # 1 / eligibility_rate.
  deff_v <- deff / eligibility_rate
  if (alloc == "power") {
    if (
      !is.numeric(alloc_q) ||
        length(alloc_q) != 1L ||
        is.na(alloc_q) ||
        alloc_q < 0 ||
        alloc_q > 1
    ) {
      stop("'alloc_q' must be a numeric scalar in [0, 1]", call. = FALSE)
    }
    if (min(x) < 0 && max(x) > 0) {
      stop(
        "alloc = \"power\" divides by each stratum's mean, which is unstable for a variable taking both signs. Use a positive size measure, or another 'alloc'",
        call. = FALSE
      )
    }
  }

  x_work <- x
  L_work <- n_strata

  if (!is.null(take_all_above)) {
    if (
      !is.numeric(take_all_above) ||
        length(take_all_above) != 1L ||
        is.na(take_all_above) ||
        !is.finite(take_all_above)
    ) {
      stop("'take_all_above' must be a finite numeric scalar", call. = FALSE)
    }
    n_take_all <- sum(x >= take_all_above)
    if (n_take_all == 0L) {
      stop("no units meet the 'take_all_above' threshold", call. = FALSE)
    }
    if (n_take_all == length(x)) {
      stop("all units meet the 'take_all_above' threshold", call. = FALSE)
    }
    L_work <- n_strata - 1L
    if (L_work < 1L) {
      stop(
        "'n_strata' must be > 1 when 'take_all_above' is specified",
        call. = FALSE
      )
    }
    x_work <- x[x < take_all_above]
  }

  if (given) {
    .check_given_strata(x_work, boundaries, take_all_above)
  }
  n_uniq <- length(unique(x_work))
  if (n_uniq < L_work) {
    stop("fewer unique values than requested strata", call. = FALSE)
  }

  if (method == "geo" && any(x_work <= 0)) {
    stop(
      "method 'geo' requires all values in 'x' to be positive",
      call. = FALSE
    )
  }

  if (is.null(unit_cost)) {
    cost_h <- rep(1, n_strata)
  } else {
    if (
      !is.numeric(unit_cost) ||
        anyNA(unit_cost) ||
        any(!is.finite(unit_cost)) ||
        any(unit_cost <= 0)
    ) {
      stop("'unit_cost' must be positive and finite", call. = FALSE)
    }
    if (!length(unit_cost) %in% c(1L, n_strata)) {
      stop(
        sprintf(
          "'unit_cost' must have length 1 or %d (one per stratum)",
          n_strata
        ),
        call. = FALSE
      )
    }
    cost_h <- rep_len(unit_cost, n_strata)
  }

  if (given) {
    .check_no_search_controls(n_class, max_iter, n_restart)
  } else {
    .check_method_controls(method, n_class, max_iter, n_restart)
  }
  if (!is.null(n_class)) {
    n_class <- check_count(n_class, "n_class")
  }
  if (is.null(max_iter)) {
    max_iter <- if (method == "kozak") 10000L else 200L
  }
  if (is.null(n_restart)) {
    n_restart <- 5L
  }
  max_iter <- check_count(max_iter, "max_iter")
  n_restart <- check_count(n_restart, "n_restart")

  x_sort <- sort(x_work)

  n_total <- if (has_n) {
    n
  } else if (has_cv) {
    NULL
  } else {
    length(x) / 2
  }
  search_target_V <- NULL
  if (has_cv && mean(x) == 0) {
    stop(
      "a 'cv' target is undefined when 'x' has mean zero; supply 'n' instead",
      call. = FALSE
    )
  }
  if (has_cv && !is.null(take_all_above)) {
    N_full <- length(x)
    N_work <- length(x_work)
    x_ta <- x[x >= take_all_above]
    V_ta <- if (length(x_ta) > 1L) {
      (length(x_ta) / N_full)^2 *
        stats::var(x_ta) *
        (1 - resp_rate) /
        (length(x_ta) * resp_rate / deff_v)
    } else {
      0
    }
    room <- (cv * abs(mean(x)))^2 - V_ta
    # Given strata without variance can leave the whole target to the take-all.
    unattainable <- if (given) room < -1e-12 * V_ta else !(room > 0)
    if (unattainable) {
      stop(
        sprintf(
          "the take-all stratum alone gives cv %.4g at a response rate of %.4g, above the target %.4g, so no boundary meets it. Raise 'cv', 'resp_rate' or 'take_all_above'",
          sqrt(V_ta) / abs(mean(x)),
          rate,
          cv
        ),
        call. = FALSE
      )
    }
    search_target_V <- room * (N_full / N_work)^2
  }

  # Every sampled stratum needs two units, and a take-all stratum is enumerated
  # in full, so the total is bounded below before any boundary is chosen.
  sampled_floor <- if (given) {
    sum(pmin(2L, .given_counts(x_work, boundaries)))
  } else {
    2L * L_work
  }
  min_required <- sampled_floor +
    if (is.null(take_all_above)) 0L else n_take_all
  if (has_n && n < min_required) {
    stop(
      "'n' is infeasible: minimum feasible is ",
      min_required,
      call. = FALSE
    )
  }
  if (has_n && n > length(x)) {
    stop(
      "'n' is infeasible: maximum feasible is ",
      length(x),
      ", the population size",
      call. = FALSE
    )
  }
  if (!has_n && !has_cv && n_total < min_required) {
    stop(
      "with neither 'n' nor 'cv', the allocation is reported at half the ",
      "population, ",
      format(n_total),
      " units, below the minimum feasible ",
      min_required,
      "; supply 'n' or 'cv'",
      call. = FALSE
    )
  }

  search_feasible <- TRUE

  if (given) {
    bk <- boundaries
  } else if (L_work == 1L) {
    bk <- numeric(0)
    converged <- TRUE
  } else if (method == "cumrootf") {
    bk <- .strata_cumrootf(x_sort, L_work, n_class)
  } else if (method == "geo") {
    bk <- .strata_geo(x_sort, L_work)
  } else if (method == "lh") {
    target_cv <- if (has_cv) cv else NULL
    n_opt <- if (has_n) {
      if (is.null(take_all_above)) n else n - n_take_all
    } else {
      NULL
    }
    res <- .strata_lh(
      x_sort,
      L_work,
      n_opt,
      target_cv,
      alloc,
      alloc_q,
      cost_h[seq_len(L_work)],
      max_iter,
      deff = deff_v,
      resp_rate = resp_rate,
      target_V = search_target_V
    )
    bk <- res$bk
    converged <- res$converged
    search_feasible <- isTRUE(res$feasible)
  } else {
    target_cv <- if (has_cv) cv else NULL
    n_opt <- if (has_n) {
      if (is.null(take_all_above)) n else n - n_take_all
    } else {
      NULL
    }
    res <- .strata_kozak(
      x_sort,
      L_work,
      n_opt,
      target_cv,
      alloc,
      alloc_q,
      cost_h[seq_len(L_work)],
      max_iter,
      n_restart,
      deff = deff_v,
      resp_rate = resp_rate,
      target_V = search_target_V
    )
    bk <- res$bk
    converged <- res$converged
    search_feasible <- isTRUE(res$feasible)
  }

  if (!is.null(take_all_above)) {
    bk <- c(bk, take_all_above)
    bk <- sort(unique(bk))
  }

  if (length(bk) != n_strata - 1L) {
    stop(
      sprintf(
        "internal error: method '%s' returned %d boundaries; expected %d",
        method,
        length(bk),
        n_strata - 1L
      ),
      call. = FALSE
    )
  }

  take_all_strata <- if (!is.null(take_all_above)) n_strata else NULL

  bins <- findInterval(x, bk, left.open = TRUE) + 1L
  if (!is.null(take_all_strata)) {
    bins[x >= bk[take_all_strata - 1L]] <- take_all_strata
  }
  N_h <- tabulate(bins, nbins = n_strata)

  min_units <- if (given) 1L else 2L
  if (.strata_degenerate(N_h, take_all_strata, min_units)) {
    stop(
      "computed strata must contain at least two population units, ",
      "except for an explicitly take-all stratum; ",
      "reduce 'n_strata' or set 'take_all_above' to enumerate the ",
      "sparse upper values",
      call. = FALSE
    )
  }

  if (!search_feasible) {
    stop(
      sprintf(
        "no stratification into %d strata satisfies the request; method '%s' found no feasible boundary set",
        n_strata,
        method
      ),
      call. = FALSE
    )
  }

  if (has_n) {
    m_h <- pmin(rep(2, n_strata), N_h)
    if (!is.null(take_all_strata)) {
      m_h[take_all_strata] <- N_h[take_all_strata]
    }
    min_feasible <- sum(m_h)
    max_feasible <- sum(N_h)
    tol <- max(1e-8, 1e-8 * max(1, n))
    if (n < min_feasible - tol) {
      stop(
        "'n' is infeasible for the computed strata: minimum feasible is ",
        min_feasible,
        call. = FALSE
      )
    }
    if (n > max_feasible + tol) {
      stop(
        "'n' is infeasible for the computed strata: maximum feasible is ",
        max_feasible,
        call. = FALSE
      )
    }
  }

  if (has_cv && !has_n) {
    n_total <- .strata_n_for_cv(
      x,
      bk,
      cv,
      alloc,
      alloc_q,
      cost_h,
      take_all_idx = take_all_strata,
      deff = deff_v,
      resp_rate = resp_rate,
      # A target equal to the variance of a feasible size allows for roundoff.
      target_V = if (given) (cv * mean(x))^2 * (1 + 1e-12),
      min_units = min_units
    )
    if (!is.finite(n_total)) {
      stop("target 'cv' is unattainable for these strata", call. = FALSE)
    }
  } else if (!has_n) {
    n_total <- length(x) / 2
  }

  alloc_res <- .strata_alloc(
    x,
    bk,
    n_total,
    alloc,
    alloc_q,
    cost_h,
    take_all_strata,
    deff = deff_v,
    resp_rate = resp_rate
  )

  lo_i <- as.integer(pmin(2, alloc_res$N_h))
  hi_i <- as.integer(alloc_res$N_h)
  if (!is.null(take_all_strata)) {
    lo_i[take_all_strata] <- hi_i[take_all_strata]
  }
  search <- NULL
  n_int <- if (has_cv && alloc %in% c("neyman", "optimal")) {
    whole <- .alloc_whole_element(
      list(
        N_h = alloc_res$N_h,
        S_h = alloc_res$S_h,
        mean_h = alloc_res$mean_h,
        cost_h = cost_h
      ),
      alloc,
      "cv",
      cv,
      NULL,
      deff_v,
      resp_rate,
      lo_i,
      hi_i,
      .search_control(NULL)$max_nodes
    )
    search <- whole$search
    whole$n_int
  } else if (has_cv) {
    as.integer(pmin(ceiling(alloc_res$n_h - 1e-9), alloc_res$N_h))
  } else if (
    .inverse_eligible_fixed_n(alloc, cost_h, alloc_res$S_h, alloc_res$a_h)
  ) {
    .whole_inverse(
      .inverse_weights_sq(alloc_res$a_h),
      lo_i,
      hi_i,
      total = round(sum(alloc_res$n_h))
    )
  } else {
    .round_oric_bounded(alloc_res$n_h, lo_i, hi_i)
  }

  strata_df <- data.frame(
    stratum = seq_len(n_strata),
    lower = alloc_res$lower,
    upper = alloc_res$upper,
    N = alloc_res$N_h,
    share = alloc_res$W_h,
    sd = alloc_res$S_h,
    mean = alloc_res$mean_h,
    n = n_int,
    take_all = if (!is.null(take_all_above)) {
      seq_len(n_strata) %in% take_all_strata
    } else {
      rep(FALSE, n_strata)
    }
  )

  conv <- if (method %in% c("lh", "kozak")) converged else NA

  V_int <- .strata_variance(
    alloc_res$W_h,
    alloc_res$S_h,
    n_int,
    alloc_res$N_h,
    deff_v,
    resp_rate
  )
  ybar <- .aggregate_mean(alloc_res$W_h, alloc_res$mean_h)
  cv_int <- if (ybar == 0) Inf else sqrt(V_int) / abs(ybar)

  .new_svyplan_strata(
    boundaries = bk,
    n_strata = n_strata,
    n = sum(strata_df$n),
    cv = cv_int,
    strata = strata_df,
    method = method,
    alloc = alloc,
    params = list(
      N = length(x),
      deff = deff,
      resp_rate = resp_rate,
      eligibility_rate = if (eligibility_rate != 1) eligibility_rate,
      unit_cost = unit_cost,
      alloc_q = if (alloc == "power") alloc_q else NULL,
      max_iter = if (method %in% c("lh", "kozak")) max_iter else NULL,
      n_restart = if (method == "kozak") n_restart else NULL,
      cv_continuous = alloc_res$cv,
      cv_target = if (has_cv) cv else NULL,
      take_all_above = take_all_above
    ),
    converged = conv,
    search = search
  )
}

#' Reject search controls with given boundaries
#' @keywords internal
#' @noRd
.check_no_search_controls <- function(n_class, max_iter, n_restart) {
  supplied <- c(
    n_class = !is.null(n_class),
    max_iter = !is.null(max_iter),
    n_restart = !is.null(n_restart)
  )
  if (any(supplied)) {
    stop(
      sprintf(
        "'%s' controls a search for boundaries and does not apply with 'boundaries'",
        names(supplied)[supplied][1L]
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Boundaries given by the user
#' @keywords internal
#' @noRd
.check_given_boundaries <- function(boundaries, take_all_above = NULL) {
  if (!is.numeric(boundaries) || anyNA(boundaries)) {
    stop("'boundaries' must be a numeric vector without NA", call. = FALSE)
  }
  boundaries <- as.numeric(boundaries)
  if (any(!is.finite(boundaries))) {
    stop(
      "'boundaries' must contain finite values, the limits between the strata without the two ends",
      call. = FALSE
    )
  }
  if (anyDuplicated(boundaries)) {
    stop(
      sprintf(
        "'boundaries' must be distinct. Repeated: %s. unique() removes the repeated values, with fewer strata",
        paste(
          format(unique(boundaries[duplicated(boundaries)]), trim = TRUE),
          collapse = ", "
        )
      ),
      call. = FALSE
    )
  }
  if (is.unsorted(boundaries)) {
    stop("'boundaries' must be in increasing order", call. = FALSE)
  }
  if (
    is.numeric(take_all_above) &&
      length(take_all_above) == 1L &&
      isTRUE(any(boundaries >= take_all_above))
  ) {
    stop("'boundaries' must be below 'take_all_above'", call. = FALSE)
  }
  boundaries
}

#' Number of units in each stratum of given boundaries
#' @keywords internal
#' @noRd
.given_counts <- function(x, boundaries) {
  tabulate(
    findInterval(x, boundaries, left.open = TRUE) + 1L,
    nbins = length(boundaries) + 1L
  )
}

#' Require a unit in each stratum of given boundaries
#' @keywords internal
#' @noRd
.check_given_strata <- function(x, boundaries, take_all_above = NULL) {
  empty <- .given_counts(x, boundaries) == 0L
  if (any(empty)) {
    stop(
      sprintf(
        "each stratum of 'boundaries' must contain a unit of 'x'. Empty: %s",
        paste(
          .strata_interval_labels(
            c(-Inf, boundaries, take_all_above, Inf),
            !is.null(take_all_above)
          )[which(empty)],
          collapse = ", "
        )
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Reject stratification controls the chosen method cannot use
#'
#' Each control is consumed by a subset of the methods. Supplying one the
#' chosen method ignores is an error rather than a silent discard, so a
#' user cannot sit tuning a knob that does nothing.
#'
#' @keywords internal
#' @noRd
.check_method_controls <- function(method, n_class, max_iter, n_restart) {
  users <- list(
    n_class = "cumrootf",
    max_iter = c("lh", "kozak"),
    n_restart = "kozak"
  )
  supplied <- list(
    n_class = n_class,
    max_iter = max_iter,
    n_restart = n_restart
  )
  for (nm in names(users)) {
    if (!is.null(supplied[[nm]]) && !method %in% users[[nm]]) {
      stop(
        sprintf(
          "'%s' applies only to method = %s, not \"%s\"",
          nm,
          paste(sprintf('"%s"', users[[nm]]), collapse = " or "),
          method
        ),
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}
