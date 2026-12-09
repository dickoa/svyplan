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
  if (!inherits(plan, "svyplan")) {
    stop("'plan' must be a svyplan object", call. = FALSE)
  }
  cost <- plan$defaults$unit_cost
  if (!is.null(cost) && length(cost) > 1L) {
    stop(
      "'plan' carries a vector 'unit_cost'; strata_bound() orders costs from the lowest to the highest stratum, not by allocation-frame row, so pass 'unit_cost' explicitly here",
      call. = FALSE
    )
  }
  plan
}

#' Strata boundaries for survey design
#'
#' Determine where to cut a continuous stratification variable to form
#' useful strata. Supports four methods: cumulative root frequency
#' (Dalenius-Hodges), geometric progression, coordinate optimization inspired
#' by Lavall\enc{é}{e}e-Hidiroglou, and Kozak's random search.
#'
#' @param x Numeric vector: finite stratification variable values. Must not
#'   contain missing values.
#' @param n_strata Required integer: number of strata (including take-all if
#'   `take_all_above` is specified). Must be >= 2. Every sampled stratum must
#'   hold at least two population units, so a request that only sparse or tied
#'   data could satisfy is refused rather than met with a stratum that carries
#'   no within-stratum variance. A take-all stratum is enumerated instead of
#'   sampled, so one unit is enough there.
#' @param ... Arguments passed to the default method. Unused arguments are
#'   rejected, and every argument after `n_strata` must be named.
#'   Unused arguments are rejected.
#' @param n Target total sample size, supplied as a whole number. Specify at
#'   most one of `n` or `cv`. Required for methods `"lh"` and `"kozak"`.
#'   With neither, methods `"cumrootf"` and `"geo"` report the allocation at
#'   half the population size.
#' @param cv Target coefficient of variation (relative standard error).
#'   For example, `cv = 0.05` means the standard error of the estimated
#'   population total or mean should be at most 5 percent of the estimate.
#'   Specify at most one of `n` or `cv`. Required for methods `"lh"` and
#'   `"kozak"`.
#' @param method Stratification method: `"cumrootf"` (Dalenius-Hodges),
#'   `"geo"` (geometric), `"lh"` (LH-inspired coordinate optimization), or
#'   `"kozak"` (Kozak's random search). `"lh"` is a coordinate search in
#'   the spirit of the published method, not its recurrence. Default `"lh"`.
#' @param alloc Allocation rule: `"proportional"`, `"neyman"`,
#'   `"optimal"`, or `"power"` (Bankier allocation). Default `"neyman"`.
#'   See Details.
#' @param alloc_q Bankier allocation exponent, used only when `alloc = "power"`.
#'   Numeric scalar in \eqn{[0, 1]}. At `alloc_q = 1` the allocation equals
#'   Neyman. At `alloc_q = 0` weights are proportional to population CVs.
#'   This does not generally equalize stratum CVs.
#'   Default 0.5.
#' @param unit_cost Per-stratum unit costs, ordered from lowest to highest
#'   stratum. Scalar (equal costs) or vector of length `n_strata`.
#'   Default `NULL` (equal unit costs, \eqn{c_h = 1} for all strata),
#'   in which case `"optimal"` and `"neyman"` coincide. Under `"optimal"`
#'   with unequal costs and a `cv` target, the boundaries minimize the cost
#'   of the design rather than its size.
#' @param take_all_above Take-all threshold. Units with `x >= take_all_above` form a
#'   census stratum. With a response rate below 1 its respondents are a
#'   subsample, so its variance counts against a `cv` target.
#' @param deff Design effect multiplier (> 0), default 1. Inflates the
#'   variance of the stratified mean exactly as it does in [n_alloc()], so
#'   that `cv` and `n` mean the same thing in both. A scalar value leaves the
#'   boundaries unchanged. See Details.
#' @param resp_rate Expected response rate among eligible units, in (0, 1\],
#'   default 1. With a response rate below 1, `n` is the sample fielded and
#'   `n * resp_rate` the number expected to respond, matching [n_alloc()].
#'   See the nonresponse section of [svyplan-package] for what the rate
#'   counts.
#' @param eligibility_rate Share of issued units in scope, in (0, 1\],
#'   default 1. It joins `resp_rate`, so `n * resp_rate * eligibility_rate`
#'   is the number expected to respond, and the correction reads the
#'   population in scope, `N * eligibility_rate`, as in [n_alloc()].
#' @param n_class Positive whole number of histogram bins. Applies to
#'   `method = "cumrootf"` only. Supplying it with another method is an
#'   error rather than a silent no-op.
#'   Default `NULL` (Freedman-Diaconis rule).
#' @param max_iter Positive whole number, the iteration cap. For
#'   `method = "lh"` it counts sweeps over the boundaries (default 200). For
#'   `"kozak"` it caps the moves in each run (default 10,000), which
#'   normally stops earlier on its own convergence rule. Supplying it with
#'   another method is an error rather than a silent no-op.
#' @param n_restart Positive whole number of Kozak runs from each starting
#'   boundary set. Applies to `method = "kozak"` only. Supplying it with
#'   another method is an error rather than a silent no-op. Default `NULL`
#'   (= 5).
#' @param plan Optional [svyplan()] object providing design defaults. It can
#'   supply `alloc`, `alloc_q`, `deff`, `resp_rate`, `eligibility_rate`, and
#'   a scalar `unit_cost`. A profile carrying a *vector* `unit_cost` is rejected,
#'   because this function orders costs from the lowest to the highest
#'   stratum while [n_alloc()] orders them by frame row, so a vector written
#'   for one would be silently misapplied by the other.
#'
#' @return A `svyplan_strata` object with components:
#' \describe{
#'   \item{boundaries}{Numeric vector of cutpoints (length `n_strata - 1`).}
#'   \item{n_strata}{Number of strata.}
#'   \item{n}{Total sample size.}
#'   \item{cv}{Coefficient of variation achieved by the integer
#'     allocation in `$strata$n` (the continuous optimum's cv is kept in
#'     `params$cv_continuous`, and the requested target, if any, in
#'     `params$cv_target`).}
#'   \item{strata}{Data frame with per-stratum summaries: `stratum`,
#'     `lower`, `upper`, `N`, `share`, `sd`, `mean`, `n`, and `take_all`.
#'     The `N`, `sd`, and `mean` columns are exactly what [n_alloc()]
#'     expects, so the table can be passed straight to it.}
#'   \item{method}{Algorithm used.}
#'   \item{alloc}{Allocation method name (character).}
#'   \item{params}{List of additional parameters.}
#'   \item{converged}{Logical (for iterative methods). For `"kozak"`, whether
#'     the best run stopped on its no-change rule rather than at `max_iter`,
#'     or the boundary sets were enumerated. `TRUE` when a take-all stratum
#'     leaves one sampled stratum, which has no boundary to search.}
#'   \item{search}{In `cv` mode with `alloc = "neyman"` or `"optimal"`, how
#'     the whole allocation in `$strata$n` was chosen, with the fields of
#'     `$optimization$search` in [n_alloc()]: `family` (`"whole units"`),
#'     `status` (`"optimal"` when the search proved the allocation the best,
#'     `"gap"` when it stopped within 1e-6 of the bound at its node limit,
#'     `"limit"` when its node limit came first with a larger gap), a lower
#'     `bound` on the
#'     sample (`"neyman"`) or cost (`"optimal"`) and the relative `gap` to
#'     it, `nodes` and `max_nodes`, and the stratum sizes listed (`states`)
#'     and kept (`kept`). `NULL` in the other modes, which round.}
#' }
#'
#' @details
#' ## Choosing a method
#'
#' The four methods differ in approach and use case:
#'
#' - **cumrootf**: Dalenius-Hodges (1959) cumulative root frequency rule.
#'   Non-iterative, does not require `n` or `cv`. Best for a quick
#'   first look at reasonable boundary positions.
#' - **geo**: Gunning-Horgan (2004) geometric progression. Non-iterative,
#'   requires `x > 0`. Works well for right-skewed positive variables
#'   (e.g. income, revenue) where a log-scale spacing is natural.
#' - **lh** (default): coordinate-wise optimization inspired by
#'   Lavall\enc{é}{e}e-Hidiroglou (1988). It starts from quantile boundaries
#'   and repeatedly performs bounded one-dimensional minimizations. Requires
#'   `n` or `cv`. This is a local heuristic, not the published LH recurrence
#'   and not a globally optimal algorithm.
#' - **kozak**: Kozak's (2004) random search, as described by Baillargeon
#'   and Rivest (2011, section 3.3). Each iteration moves one randomly chosen
#'   boundary by a random number of positions among the distinct values of
#'   `x`, and keeps the move only when it lowers the objective on a feasible
#'   partition. A run stops once the boundaries have not changed for a set
#'   number of consecutive iterations, and is then reported converged. That
#'   rule does not certify a local optimum, and the method returns the best
#'   partition found across its runs, with no global-optimality guarantee.
#'   Requires `n` or `cv`.
#'
#'   The tuning defaults follow the current \pkg{stratification} package, not
#'   the 2011 paper, which uses a maximum step of 3, a stopping count of 100,
#'   three runs, and enumeration below 1,000 boundary sets. Here the maximum
#'   step is a tenth of the distinct values, rounded up and capped at 100,
#'   and the stopping count is ten times the step, between 50 and 500.
#'   `n_restart` runs start from each of the cumulative root frequency,
#'   geometric (when `x > 0`) and quantile boundaries. When there are at most
#'   10,000 possible boundary sets they are all evaluated instead, which gives
#'   the exact optimum.
#'
#' In summary, `"lh"` is the faster iterative heuristic. `"kozak"` spends more
#' computation on random moves from several starting points, and is exact on
#' small problems. Use `"cumrootf"` or `"geo"` when you do not yet have `n`
#' or `cv`.
#'
#' ## Allocation rules
#'
#' Allocation is controlled by the `alloc` parameter. Four methods are
#' available:
#'
#' - **proportional**: \eqn{n_h \propto N_h}{n_h ~ N_h}.
#' - **neyman**: \eqn{n_h \propto N_h S_h}{n_h ~ N_h * S_h}.
#'   Minimizes the national CV when unit costs are equal.
#' - **optimal**: \eqn{n_h \propto N_h S_h / \sqrt{c_h}}{n_h ~ N_h * S_h / sqrt(c_h)}.
#'   Accounts for differential unit costs.
#' - **power**: Bankier (1988) allocation,
#'   \eqn{n_h \propto (S_h/|\mu_h|)(N_h|\mu_h|)^q}{n_h ~ (S_h / abs(mean_h)) * (N_h * abs(mean_h))^alloc_q}.
#'   The population CV and default allocation measure `N * abs(mean)` are
#'   recomputed for each candidate partition. Stratum means must be
#'   nonzero, and `x` may not take both signs. At `alloc_q = 1` this gives
#'   Neyman allocation. At `alloc_q = 0` it
#'   allocates in proportion to population CVs. The rule does not generally
#'   equalize stratum CVs. For a custom measure, first construct the strata,
#'   then supply an `alloc_measure` column to [n_alloc()].
#'
#' With `n`, the whole allocation of `"neyman"` and equal-cost `"optimal"`
#' has the least variance among whole counts that sum to `n` (Wright, 2014;
#' Friedrich et al., 2015). For `"power"`, the whole counts minimize the
#' criterion of the rule and not the variance. `"proportional"` and `"optimal"`
#' with unequal costs round the continuous allocation by ORIC (Cont and
#' Heidari, 2014), which keeps `sum(n) = n`. With `cv` and `alloc = "neyman"`,
#' `$strata$n` is the smallest whole allocation that meets the target at the
#' chosen boundaries, and with `"optimal"` the cheapest one. Each sampled
#' stratum keeps at least two units (one in a stratum of one unit), and a
#' take-all stratum its census, bounds that recursive Neyman allocation
#' enforces (Weso\enc{ł}{l}owski et al., 2022). The search that finds it
#' is reported in `$search`. `"proportional"` and `"power"` are rules
#' rather than optima, so with `cv` each of their strata is rounded up.
#'
#' ## What the boundaries are optimal for
#'
#' Every quantity the search reads comes from `x`. The stratum standard
#' deviations \eqn{S_h} are the standard deviations of `x` inside each
#' candidate stratum, and the variance being minimized is that of the
#' estimated total or mean **of `x`**. The boundaries returned are therefore
#' optimal for estimating `x` itself.
#'
#' Surveys rarely measure `x`. It is an auxiliary variable already on the
#' frame, and the study variable `y` is what will be collected. Nothing here
#' models \eqn{E(y \mid x)}{E(y | x)} or \eqn{\mathrm{Var}(y \mid x)}{Var(y | x)}, so for any `y`
#' other than `x` these boundaries are a proxy, good in proportion to how
#' closely `y` tracks `x`. A frame with household expenditure stratified for
#' a poverty rate is the usual case, and it is a reasonable one. A frame
#' stratified on establishment size for a variable unrelated to size is not.
#'
#' Two consequences worth planning around. The reported `$cv` is the CV for
#' `x`, not for the survey's own indicators, so it bounds what the design
#' achieves only to the extent that `y` and `x` share a stratum structure.
#' And with several study variables no single `x` is optimal for all of
#' them. Choose the `x` closest to the indicator that matters most, or
#' compare the boundary sets a few candidate `x` produce before committing.
#'
#' ## Design effect, response rate, and the boundaries
#'
#' The variance evaluated here is the one the rest of the package uses,
#' \eqn{\mathrm{deff}\sum_h W_h^2S_h^2(1/(n_h r)-1/N_h)}{deff sum_h W_h^2S_h^2(1/(n_h r)-1/N_h)} with response rate
#' \eqn{r}, so `cv = 0.05` means the same thing to `strata_bound()` and
#' [n_alloc()], and `$n` is a fielded sample in both. Handing `$strata` to
#' [n_alloc()] with the same `cv`, `deff`, and `resp_rate` reproduces this
#' function's continuous total.
#'
#' A *scalar* `deff` scales the variance of every candidate boundary set
#' equally, so it does not move the boundaries. It changes the `n` a `cv`
#' target needs and the `cv` a given `n` achieves. Expect the cutpoints to
#' shift only by the local search's own tolerance. Boundaries would respond
#' to a design effect that varied across strata, which a scalar argument
#' cannot express.
#'
#' The reported `$cv` is that of the integer allocation in `$strata$n`.
#' The top-level `n` of [n_alloc()] is a continuous optimum, so it differs
#' from the total here by the passage to whole units, not by the model.
#' Without a take-all stratum, and with `min_n_stratum = 2`, its whole
#' allocation in `$detail$n_int` matches the one found here for `"neyman"`,
#' `"optimal"`, and fixed-`n` `"power"`.
#'
#' @family stratified design functions
#' @seealso [predict.svyplan_strata] to assign new data to strata,
#'   [n_alloc()] to distribute a sample across an existing set of strata,
#'   which accepts `$strata` directly, and [svyplan()] for reusable design
#'   defaults.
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
#' # LH (default, iterative)
#' strata_bound(x, n_strata = 4, n = 100)
#'
#' # Bankier allocation balances population CVs and stratum totals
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
#' # The strata table hands straight to n_alloc()
#' n_alloc(sb$strata, cv = 0.08, deff = 1.8, resp_rate = 0.85)
#'
#' # Or carry the design assumptions in a profile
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
  n = NULL,
  cv = NULL,
  method = c("lh", "cumrootf", "geo", "kozak"),
  alloc = c("neyman", "optimal", "proportional", "power"),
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
  .plan <- .merge_plan_args(
    .strata_plan_defaults(plan),
    strata_bound.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(strata_bound.default, .plan))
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

  if (missing(n_strata)) {
    stop("'n_strata' is required", call. = FALSE)
  }
  n_strata <- check_count(n_strata, "n_strata", minimum = 2L)

  method <- match.arg(method)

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

  .check_method_controls(method, n_class, max_iter, n_restart)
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
    if (!(room > 0)) {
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
  min_required <- 2L * L_work + if (is.null(take_all_above)) 0L else n_take_all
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

  if (L_work == 1L) {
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

  if (.strata_degenerate(N_h, take_all_strata)) {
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
      resp_rate = resp_rate
    )
    if (!is.finite(n_total)) {
      stop("target 'cv' is unattainable for the computed strata", call. = FALSE)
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
