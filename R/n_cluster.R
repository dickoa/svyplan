#' Optimal multistage cluster allocation
#'
#' Computes the sample size at each stage of a cluster design with
#' \eqn{S \ge 2} stages, at the least cost for a target coefficient of
#' variation, or at the smallest coefficient of variation for a budget.
#' [prec_cluster()] computes the precision of given stage sizes.
#'
#' @param x The first argument, which selects the method:
#'   - a numeric vector of stage costs, the same as `stage_cost`.
#'   - a data frame of indicators, one row per indicator with its stage
#'     homogeneities and its precision target.
#'   - a `svyplan_prec` result from [prec_cluster()].
#'   - a [svyplan()] profile.
#'
#'   `NULL` when `stage_cost` is given by name.
#' @param stage_cost Numeric vector of costs per unit at each stage, of
#'   length \eqn{S \ge 2}, from the outermost stage 1 to the innermost
#'   stage \eqn{S}. Unique names, such as
#'   `c(district = 500, ea = 100, hh = 50)`, become the stage names of the
#'   result, and unnamed stages are named `stage_1`, ..., `stage_S`.
#'   Required, directly or through `plan`, unless `stage_n` fixes every
#'   stage after the first under a precision target. The design then has
#'   the fewest PSUs, which does not depend on the costs, and the result
#'   reports no cost.
#' @param ... Arguments passed to methods. An unused argument is an
#'   error.
#' @param icc Numeric vector of length `stages - 1` of stage homogeneity
#'   measures, the conditional measures that [varcomp()] estimates, or a
#'   `svyplan_varcomp` result. A typed value is a measure of frame
#'   components. With `N`, an `icc` from a published design effect is given
#'   as `varcomp(deff = )`.
#' @param unit_relvar Unit relvariance, the unit variance of the variable
#'   over its squared mean: `(1 - p) / p` for a proportion `p`,
#'   `sd^2 / mean^2` for a mean. A `cv` target requires it, given here or
#'   provided by a [varcomp()] result estimated from data, and with such a
#'   result it must not be given here. A budget does not require it,
#'   because the most precise design does not depend on it, and `cv` is
#'   then `NA`.
#' @param p Anticipated proportion, in (0, 1), given in place of
#'   `unit_relvar`, which is then `(1 - p) / p`. An indicator table has a
#'   `p` column.
#' @param var_ratio Ratio of the unit variance of the stage component to
#'   the unit variance of the variable, default 1.
#'   - A scalar gives stage 1, and deeper ratios follow
#'     `k_s = k_{s-1} * (1 - icc_{s-1})`, exact for sub-units of equal size
#'     or drawn with probability proportional to size.
#'   - A vector of length `stages - 1` gives every stage, for sub-units of
#'     unequal size drawn by simple random sampling. An `NA` after the first
#'     entry is derived as for a scalar.
#'
#'   It must not be given with a [varcomp()] result, which sets it.
#' @param deff Design effect not due to clustering, such as the loss of
#'   precision from unequal weights, default 1. It multiplies
#'   `unit_relvar`. The clustering comes from `icc`, so a [design_effect()]
#'   result with a clustering component is an error. With an indicator
#'   table it applies to every row, and it must not be given with a `deff`
#'   column.
#' @param cv Target coefficient of variation. Give exactly one of `cv` and
#'   `budget` in the single-indicator method.
#' @param budget Total budget. Give exactly one of `cv` and `budget` in the
#'   single-indicator method. With an indicator table, the design minimizes
#'   the worst ratio of achieved to target precision within the budget.
#' @param stage_n Optional numeric vector of length `stages` that fixes
#'   some stage sizes: `NA` for a stage to optimize, a number of at least 1
#'   for a fixed stage. At least one stage must be `NA`, and
#'   [prec_cluster()] computes the precision when every stage is fixed.
#'   Names place each value: the stage names, `stage_<k>`, or `n_1`,
#'   `take_2`, and so on.
#' @param resp_rate Expected response rate in (0, 1\], default 1.
#'   - A scalar applies to the final stage, and earlier stages take 1.
#'   - A vector of length `stages` gives the rate of each stage. Names
#'     place each rate: the stage names, `stage_<k>`, or `resp_rate_1`,
#'     ..., `resp_rate_{S-1}` and `resp_rate` for the last.
#'
#'   Each stage after the first takes at least one expected response, so its
#'   take is at least `1 / resp_rate`. At the last stage, `resp_rate` is
#'   multiplied by `eligibility_rate` and `eligible_per_unit`.
#' @param eligibility_rate Proportion of issued final-stage units in scope,
#'   such as occupied dwellings, in (0, 1\]. Default 1.
#' @param eligible_per_unit Average number of eligible units per
#'   final-stage unit, such as married women per household, a positive
#'   number that can exceed 1. Default 1. It multiplies the final-stage
#'   response rate, and the sizes stay in final-stage units. In an
#'   indicator table, an `eligible_per_unit` column gives each row its own
#'   value, and this argument fills the rows where the column is absent or
#'   `NA`. The eligible units of one final-stage unit are treated as
#'   independent given the PSU. When they are correlated, give them as a
#'   last stage with a fixed take.
#' @param fixed_cost Fixed cost \eqn{C_0}, default 0. The total cost is
#'   `C0 + sum_{s=1}^S c_s * prod_{j=1}^s n_j`. With `domains`, the
#'   separate allocation sizes each domain as its own design and counts
#'   \eqn{C_0} once per domain. `allocation = "joint"` counts it once for
#'   the whole budget.
#' @param N Optional numeric vector of length `stages` of population counts
#'   from stage 1 to stage \eqn{S}, so that `N[1] <= N[2] <= ... <= N[S]`.
#'   40 districts, 400 EAs and 12000 households give
#'   `N = c(40, 400, 12000)`. Names place each count: the stage names,
#'   `stage_<k>`, or `N_1`, ..., `N_{S-1}` and `N` for the last.
#' @param fpc Finite population correction of the variance.
#'   - `"auto"` (default), `"stage"` when population counts are given and
#'     `"none"` otherwise.
#'   - `"stage"`, a correction at each stage. The planned cv supposes an
#'     analysis with the same correction. An analysis that treats the PSUs
#'     as drawn with replacement reports a larger cv, close to the one of
#'     `"none"`.
#'   - `"unit"`, the correction `1 - n / N` of the ultimate units applied to
#'     the whole variance. It gives a larger sample than `"stage"`, and both
#'     require `N` or population columns.
#'   - `"none"`, no correction. Population counts must not be given.
#' @param domains Optional character vector of the domain columns of an
#'   indicator table. Each domain is sized as its own design, unless
#'   `allocation = "joint"` with a budget.
#' @param allocation How a budget is divided among domains, with an
#'   indicator table, `domains` and `budget`.
#'   - `"separate"` (default), each domain sized on its own.
#'   - `"joint"`, one budget divided among the domains to minimize the
#'     worst precision ratio. Every domain keeps at least one PSU, so the
#'     smallest share is the cost of its one-PSU design.
#'
#'   Under `"joint"`, `$continuous` gives the continuous division. The
#'   integer solution is searched over the whole budget by
#'   bisection on the worst ratio, and it has the smallest worst ratio among
#'   the whole designs that fit the budget. The floors of each design (one
#'   PSU, or `min_n_domain`, in every domain) are checked against the
#'   budget separately, and the error message names the integer solution when
#'   only its floors exceed the budget.
#' @param domain_sampling How the requirements of the domains combine. A
#'   multistage cluster design accepts `"separate"` (default) only.
#' @param min_n_domain Optional minimum total sample size of each domain,
#'   with `domains`. Under `allocation = "joint"` with a budget, and with a
#'   `deff` column, the design must meet it. Otherwise it is compared with
#'   the continuous total of each domain, and a warning gives the number of
#'   domains below it.
#' @param control `NULL` (default) or a list with `max_nodes`, the node
#'   limit of the search for whole sizes, default `2e7`. Under
#'   `allocation = "joint"`, the limit applies to the joint search as a
#'   whole, and separately to the fit of each domain at its continuous
#'   share. `gap` is not accepted, because a single search keeps no lower
#'   bound. The joint search stops when its bracket closes, and its gap is
#'   in `$search$gap`.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_cluster` object with components:
#' \describe{
#'   \item{`n`}{Named integer vector of the sizes of the stages.}
#'   \item{`n_1`}{Number of PSUs, the total over the domains if any.}
#'   \item{`stages`}{Number of stages \eqn{S}.}
#'   \item{`total_n`}{Total sample size, `prod(n)`.}
#'   \item{`se`, `moe`}{`NA`. The precision of the design is stated by
#'     `cv`.}
#'   \item{`cv`}{Coefficient of variation at the whole sizes, `NA`
#'     with a budget and without `unit_relvar`.}
#'   \item{`cost`}{Cost of the whole sizes, `NA` without `stage_cost`.}
#'   \item{`continuous`}{The continuous solution, with its own `n`,
#'     `total_n`, `cost` and `cv`. With several indicators, the best design
#'     the continuous search found.}
#'   \item{`status`, `search`}{`status` is `"optimal"` when the
#'     search proved the design cheapest for a precision target, or most
#'     precise for a budget, and `"limit"` when it stopped at its node limit
#'     with the best design found. `search` also gives `nodes` and
#'     `max_nodes`. With domains, `search$by_domain` gives the status of
#'     each domain and `search$nodes_by_domain` its node count. Under
#'     `allocation = "joint"`, a domain design is proven only jointly, so
#'     every domain has the joint status, and `nodes_by_domain` divides the
#'     joint `nodes` among the domains. `search` then also gives the worst
#'     ratio `ratio` of the returned design, its proven lower bound
#'     `bound`, their relative `gap`, the number of bisection `trials`, and
#'     the whole cost of each domain in `shares`.}
#'   \item{`params`}{The validated inputs. `resp_rate` has one rate per
#'     stage, named `resp_rate_1`, ..., `resp_rate_{S-1}` and `resp_rate`,
#'     the names of the allocation frames. With an indicator table, these
#'     are the defaults, and the rates of each row are in `$indicators`.}
#' }
#'   With an indicator table, the result also has `$indicators`,
#'   `$detail` (the target and achieved coefficient of variation of each
#'   indicator) and `$binding` (the indicator that sets the size). With
#'   `domains`, the stage sizes of each domain are in `$domains`, `n` is
#'   `NA`, and `total_n` is the sum of the domain totals. `$detail` gives the
#'   achieved coefficient of variation `.cv` of each indicator at the whole
#'   sizes.
#'
#' @details
#' With the notation of [prec_cluster()], the squared coefficient of
#' variation regroups by \eqn{1 / \prod_{j=1}^s n_j}{1 / prod_(j=1)^s n_j}
#' as
#'
#' \deqn{CV^2 = \sum_{s=1}^{S} \frac{\alpha_s}{\prod_{j=1}^{s} n_j} - \kappa,}{CV^2 = sum_{s=1}^S alpha_s / prod_{j=1}^s n_j - kappa,}
#'
#' with \eqn{\kappa = R_1 / M_1},
#' \eqn{\alpha_s = (R_s - R_{s+1}/M_{s+1}) / \prod_{j=1}^s r_j}{alpha_s =
#' (R_s - R_(s+1) / M_(s+1)) / prod_(j=1)^s r_j} for \eqn{s < S}, and
#' \eqn{\alpha_S = R_S / \prod_{j=1}^S r_j}{alpha_S = R_S / prod_(j=1)^S r_j}.
#'
#' When every \eqn{\alpha_s} is positive and the sizes are unconstrained,
#' the Cauchy-Schwarz inequality gives the cost-optimal sizes
#'
#' \deqn{n_s^* = \sqrt{\frac{c_{s-1} \alpha_s}{c_s \alpha_{s-1}}}, \quad
#'   s = 2, \dots, S.}{n_s* = sqrt((c_{s-1} alpha_s) / (c_s alpha_{s-1})), s = 2, ..., S.}
#'
#' Bounds on the sizes, fixed stages (`stage_n`) and an \eqn{\alpha_s} that
#' is not positive (a small parent cluster, where full enumeration is
#' optimal) are solved exactly, by elimination of the active bounds and an
#' optimization in the logarithms of the sizes. The integer solution
#' comes from a branch-and-bound search. The search proves
#' the design cheapest for a precision target, or most precise for a
#' budget, or reports `status = "limit"` at its node limit. A search that
#' stops before it finds any design is an error of class
#' `svyplan_error_search_limit`, since whether a design exists is then
#' unknown.
#'
#' ## Several indicators
#'
#' An indicator table as the first argument sizes one design for several
#' precision targets. The table requires the stage homogeneity columns
#' `icc_1`, ..., `icc_{S-1}`. It accepts the columns `var_ratio_1`, ...,
#' `var_ratio_{S-1}`, the stage response rates `resp_rate_1`, ...,
#' `resp_rate_{S-1}` and `resp_rate`, and the population counts `N_1`,
#' ..., `N_{S-1}` and `N`.
#'
#' When `stage_n` fixes every take after the first and the target is a
#' precision target, a `deff` column can replace the icc and var_ratio
#' columns. Each row's design effect then applies at the fixed stage
#' sizes, and the issued units of each domain are the size that
#' [n_multi()] gives for the same table. The PSU count is the smallest whole
#' count that covers them. Population counts and response rates of the
#' stages before the last are not supported with a `deff` column.
#' To compare other takes, [varcomp()] with `deff` and `take` returns the
#' icc that the design effect implies, with `take` counted in the units of
#' the estimate, such as the measured children per EA. That icc is a
#' planning assumption, because a design effect can include sources of
#' variation other than clustering.
#'
#' The exact solution above holds for one indicator. With several, the
#' continuous solution comes from a local search in the logarithms of the
#' sizes, started from several points, and it is not proven optimal. The
#' search for the integer solution does not depend on that
#' starting point, and its proof holds.
#'
#' @references
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). *Practical Tools for
#' Designing and Weighting Survey Samples*, 2nd ed. Springer. Chapter 9.
#'
#' @family cluster design functions
#' @seealso [prec_cluster()] for the precision of given stage sizes and the
#'   variance model, [varcomp()] for the variance components,
#'   [design_effect()] for a planning design effect, [n_multi()] for
#'   several indicators in one stage, [n_alloc()] for a stratified
#'   multistage allocation.
#'
#' @examples
#' # Two stages, cv target, for a proportion near 0.3
#' res <- n_cluster(c(ea = 500, hh = 50), icc = 0.05, cv = 0.05,
#'                  unit_relvar = (1 - 0.3) / 0.3)
#' res
#' res$n
#'
#' # The same design with 20 households per EA
#' n_cluster(c(ea = 500, hh = 50), icc = 0.05, cv = 0.05,
#'           unit_relvar = (1 - 0.3) / 0.3, stage_n = c(NA, 20))
#'
#' # With the take fixed, the number of EAs does not depend on the costs
#' n_cluster(stage_n = c(ea = NA, hh = 20), icc = 0.05, cv = 0.05,
#'           unit_relvar = (1 - 0.3) / 0.3)
#'
#' # Two stages, budget
#' n_cluster(stage_cost = c(500, 50), icc = 0.05, budget = 100000,
#'           unit_relvar = (1 - 0.3) / 0.3)
#'
#' # Three stages with the finite population correction of each stage
#' n_cluster(c(300, 50, 10), icc = c(0.04, 0.10), unit_relvar = 0.7 / 0.3,
#'           cv = 0.06, N = c(40, 400, 12000))
#'
#' # Four stages with named stages
#' n_cluster(
#'   c(district = 1000, ea = 200, segment = 60, hh = 15),
#'   icc = c(0.01, 0.03, 0.06),
#'   unit_relvar = (1 - 0.3) / 0.3,
#'   cv = 0.05
#' )
#'
#' # Several indicators, two stages, cv targets
#' indicators <- data.frame(
#'   name  = c("stunting", "anemia"),
#'   p     = c(0.30, 0.10),
#'   cv    = c(0.10, 0.15),
#'   icc_1 = c(0.02, 0.05)
#' )
#' n_cluster(indicators, stage_cost = c(500, 50))
#'
#' # One design for each of two regions
#' by_region <- data.frame(region = c("North", "South"), name = "coverage",
#'                         p = c(0.5, 0.4), cv = 0.08, icc_1 = 0.05)
#' n_cluster(by_region, stage_cost = c(50, 10), domains = "region")$domains
#'
#' # EAs per region from a design effect measured at 26 households per EA
#' surveyed <- data.frame(region = c("North", "South"), name = "stunting",
#'                        p = c(0.30, 0.25), rmoe = 0.15, deff = c(1.8, 2.1))
#' fit <- n_cluster(surveyed, domains = "region",
#'                  stage_n = c(ea = NA, hh = 26), min_n_domain = 1000)
#' fit
#'
#' # The EA counts as floors of an allocation of 100 EAs, in proportion to
#' # the EAs of each region (N) and with each count a multiple of 4
#' ea <- fit$domains
#' regions <- data.frame(stratum = ea$region, N = c(1500, 1100), n_step = 4)
#' n_alloc(regions, n = 100, alloc = "proportional", min_n_stratum = ea$ea)
#'
#' @export
n_cluster <- function(x = NULL, ...) {
  if ("indicators" %in% ...names()) {
    stop(
      "pass the indicator table as the first argument: n_cluster(indicators, stage_cost = ...)",
      call. = FALSE
    )
  }
  if (!missing(x)) {
    .refuse_result_as_input(x, "x", "n_cluster")
    .res <- .dispatch_plan(x, "x", n_cluster, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("n_cluster")
}

#' @rdname n_cluster
#' @export
n_cluster.default <- function(
  x = NULL,
  ...,
  stage_cost = NULL,
  icc = NULL,
  unit_relvar = NULL,
  p = NULL,
  var_ratio = NULL,
  deff = 1,
  cv = NULL,
  budget = NULL,
  stage_n = NULL,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  fixed_cost = 0,
  N = NULL,
  fpc = c("auto", "unit", "stage", "none"),
  control = NULL,
  plan = NULL
) {
  .check_target_range(cv = cv)
  dots <- list(...)
  if ("indicators" %in% names(dots)) {
    stop(
      "pass the indicator table as the first argument: n_cluster(indicators, stage_cost = ...)",
      call. = FALSE
    )
  }
  df_only <- intersect(
    names(dots),
    c("domains", "allocation", "domain_sampling", "min_n_domain")
  )
  if (length(df_only) > 0L) {
    stop(
      sprintf(
        "%s %s only when the first argument to n_cluster() is an indicator data frame",
        .quote_names(df_only),
        if (length(df_only) == 1L) "applies" else "apply"
      ),
      call. = FALSE
    )
  }
  if (!is.null(x)) {
    if (!is.null(stage_cost)) {
      stop(
        "supply stage costs either as the first argument or via 'stage_cost', not both",
        call. = FALSE
      )
    }
    stage_cost <- x
    x <- NULL
    if (inherits(plan, "svyplan_profile") && !is.null(plan$defaults)) {
      plan$defaults$stage_cost <- NULL
    }
  }
  .stop_cluster_margin(dots, "n_cluster")
  relvar_arg <- if (is.null(p)) "unit_relvar" else "p"
  if (!is.null(p)) {
    unit_relvar <- .relvar_from_p(p, unit_relvar)
    p <- NULL
    plan <- .drop_plan_relvar(plan)
  }
  fpc <- match.arg(fpc)
  sc_len <- if (is.numeric(stage_cost)) length(stage_cost) else NULL
  plan <- .refuse_profile_deff(plan, "n_cluster", missing(deff))
  plan <- .plan_for_cluster_mode(plan, FALSE, fpc, stages = sc_len)
  plan <- .check_varcomp_components(
    icc,
    unit_relvar,
    var_ratio,
    plan,
    "n_cluster()",
    relvar_arg
  )
  .plan <- .merge_plan_args(
    plan,
    n_cluster.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(n_cluster.default, c(.plan, dots)))
  }
  .check_unused_dots(...)
  max_nodes <- .stage_max_nodes(control)

  for (nm in c(
    "cv",
    "budget",
    "fixed_cost",
    "unit_relvar",
    "eligibility_rate",
    "eligible_per_unit"
  )) {
    v <- get(nm)
    if (is.numeric(v)) assign(nm, unname(v))
  }

  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  relvar_given <- .relvar_given(unit_relvar, icc)
  unit_relvar <- unit_relvar %||% 1
  var_ratio <- var_ratio %||% 1
  costs <- .cluster_cost_or_standin(stage_cost, stage_n, budget, fixed_cost)
  stage_cost <- costs$stage_cost
  if (is.null(icc)) {
    stop("'icc' is required (directly or via plan)", call. = FALSE)
  }
  check_stage_cost(stage_cost)
  stage_cost <- .reorder_stage_cost(stage_cost)
  stages <- length(stage_cost)
  stage_nms <- .stage_names(stages, names(stage_cost))
  cost_vec <- unname(as.numeric(stage_cost))
  names(stage_cost) <- stage_nms

  fpc_resolved <- .resolve_stage_fpc(fpc, N)
  yield <- eligibility_rate * eligible_per_unit
  pop <- if (!identical(fpc_resolved, "none")) {
    .stage_population(
      N,
      stages,
      yield = yield,
      stage_nms = stage_nms,
      fpc = fpc_resolved
    )
  } else {
    NULL
  }

  resp_vec <- .expand_stage_resp_rate(resp_rate, stages, stage_nms)
  frame_psu <- NULL

  icc_source <- .icc_source(icc)
  if (inherits(icc, "svyplan_varcomp")) {
    vc <- icc
    if (!is.null(vc$strata)) {
      stop(
        "stratified varcomp: merge its $strata columns into an n_alloc() frame, or pass one stratum's values",
        call. = FALSE
      )
    }
    if (identical(fpc_resolved, "stage")) {
      .check_stage_fpc_varcomp(vc)
    }
    icc <- vc$icc
    var_ratio <- vc$var_ratio
    if (!is.na(vc$unit_relvar)) {
      unit_relvar <- vc$unit_relvar
    }
    if (is.null(N)) frame_psu <- vc[["n_psu"]]
  }

  if (!relvar_given && !is.null(cv)) {
    .stop_cv_needs_relvar("n_cluster()")
  }
  check_scalar(unit_relvar, "unit_relvar")
  deff <- .check_deff_beside_icc(deff)
  .check_var_ratio(var_ratio)

  icc <- .reorder_stage_vec(.with_icc_source(icc, NULL), "icc")
  var_ratio <- .reorder_stage_vec(var_ratio, "var_ratio")
  check_icc(icc, expected_length = stages - 1L)
  sn <- .validate_stage_n(stage_n, stages, stage_nms)
  if (is.null(sn) || anyNA(sn[-1L])) {
    .check_cluster_icc_open(icc)
  }
  var_ratio_input <- .var_ratio_given(var_ratio, length(icc))
  var_ratio <- .expand_var_ratio(var_ratio, icc)

  has_cv <- !is.null(cv)
  has_budget <- !is.null(budget)
  if (has_cv == has_budget) {
    stop("specify exactly one of 'cv' or 'budget'", call. = FALSE)
  }
  if (has_cv) {
    check_scalar(cv, "cv")
  }
  if (has_budget) {
    check_scalar(budget, "budget")
  }
  check_fixed_cost(fixed_cost, budget)

  rates <- resp_vec
  rates[stages] <- rates[stages] * yield
  rate_label <- paste(
    c(
      "resp_rate",
      if (eligibility_rate != 1) "eligibility_rate",
      if (eligible_per_unit != 1) "eligible_per_unit"
    ),
    collapse = " * "
  )

  # Check fixed stage sizes against population caps and expected takes
  if (!is.null(sn)) {
    for (s in seq_len(stages)) {
      if (is.na(sn[s])) {
        next
      }
      if (!is.null(pop) && sn[s] > pop$M_take[s] + 1e-9) {
        stop(
          sprintf(
            "fixed %s (%g) exceeds population capacity %g at stage %d",
            stage_nms[s],
            sn[s],
            pop$M_take[s],
            s
          ),
          call. = FALSE
        )
      }
      if (s >= 2L) {
        .check_expected_take(
          sn[s],
          rates[s],
          stage_nms[s],
          if (s == stages) rate_label else sprintf("resp_rate[%d]", s)
        )
      }
    }
  }

  # Continuous bounds [lower, upper]
  lower <- c(1, vapply(rates[2L:stages], .take_bound, numeric(1L)))
  upper <- if (!is.null(pop)) pop$M_take else rep(Inf, stages)
  if (!is.null(sn)) {
    fixed <- !is.na(sn)
    lower[fixed] <- sn[fixed]
    upper[fixed] <- sn[fixed]
  }
  if (any(lower > upper + 1e-12)) {
    bad <- which(lower > upper + 1e-12)[1L]
    stop(
      sprintf(
        "stage %d (%s) population capacity %g cannot deliver one expected response at this response rate",
        bad,
        stage_nms[bad],
        upper[bad]
      ),
      call. = FALSE
    )
  }

  R_mat <- .stage_R_matrix(icc, unit_relvar * deff, var_ratio)
  rates_mat <- matrix(rates, nrow = 1L)
  M_mat <- matrix(pop$M %||% rep(Inf, stages), nrow = 1L)
  R_mat <- .finite_between(R_mat, M_mat, icc_source)

  sol <- .stage_solve_continuous_one(
    R_mat,
    rates_mat,
    M_mat,
    cost_vec,
    lower,
    upper,
    cv = cv,
    budget = budget,
    fixed_cost = fixed_cost
  )
  if (!sol$ok) {
    if (identical(sol$reason, "budget")) {
      cheapest <- .stage_cost(lower, cost_vec, 0)
      stop(
        sprintf(
          "'budget' is too small for any realizable design: the cheapest design costs %.4g plus fixed_cost = %.4g",
          cheapest,
          fixed_cost
        ),
        call. = FALSE
      )
    }
    floor_cv <- sqrt(.stage_cv2(upper, R_mat, rates_mat, M_mat)[1L])
    stop(
      sprintf(
        "n_cluster(): target CV %.4g is below the achievable floor %.4g under the given stage constraints",
        cv,
        floor_cv
      ),
      call. = FALSE
    )
  }

  # Warn when unconstrained cost-optimal take fell below one expected response
  if (!is.null(sol$open_takes) && length(sol$open_takes) == stages - 1L) {
    for (idx in seq_len(stages - 1L)) {
      s <- idx + 1L
      ot <- sol$open_takes[idx]
      if (
        !is.na(ot) &&
          is.finite(ot) &&
          (is.null(sn) || is.na(sn[s])) &&
          ot * rates[s] < 1 - 1e-9
      ) {
        warning(
          sprintf(
            "cost-optimal %s is below 1 expected response (high 'icc' relative to stage costs); clamped to %.4g",
            stage_nms[s],
            lower[s]
          ),
          call. = FALSE
        )
      }
    }
  }

  # Integer solution via C branch-and-bound
  lower_int <- c(1, vapply(rates[2L:stages], .take_floor, integer(1L)))
  upper_int <- if (!is.null(pop)) floor(pop$M_take + 1e-9) else rep(Inf, stages)
  if (!is.null(sn)) {
    for (s in seq_len(stages)) {
      if (is.na(sn[s])) {
        next
      }
      w <- if (s == 1L) {
        min(upper_int[1L], .whole_psu(sn[1L]))
      } else {
        .whole_take(sn[s], lower_int[s], upper_int[s])
      }
      lower_int[s] <- w
      upper_int[s] <- w
    }
  }
  if (any(lower_int > upper_int)) {
    bad <- which(lower_int > upper_int)[1L]
    stop(
      sprintf(
        "stage %d (%s) population capacity %g cannot deliver one expected response in whole units",
        bad,
        stage_nms[bad],
        upper_int[bad]
      ),
      call. = FALSE
    )
  }

  vb <- if (!is.null(budget)) budget - fixed_cost else NA_real_
  cv2_tgt <- if (!is.null(cv)) cv^2 else 1.0
  disc <- .stage_solve_discrete(
    R_mat,
    rates_mat,
    M_mat,
    cv2_tgt,
    cost_vec,
    lower_int,
    upper_int,
    budget_var = vb,
    min_total = 0,
    n_init = sol$n,
    max_nodes = max_nodes
  )
  if (!isTRUE(disc$found)) {
    stop(
      if (!is.null(budget)) {
        "no whole-unit design fits the budget"
      } else {
        "target CV is not achievable with whole units under the given stage constraints"
      },
      call. = FALSE
    )
  }

  op_n <- as.integer(disc$n)
  names(op_n) <- stage_nms
  .warn_frame_psu(op_n[[1L]], frame_psu)
  operational <- list(
    n = op_n,
    total_n = prod(as.numeric(op_n)),
    cost = .stage_cost(op_n, cost_vec, fixed_cost),
    cv = sqrt(.stage_cv2(op_n, R_mat, rates_mat, M_mat)[1L]),
    search = .stage_search_record(disc, max_nodes)
  )

  n_vec <- as.numeric(sol$n)
  names(n_vec) <- stage_nms
  names(icc) <- paste0("icc_", seq_len(stages - 1L))
  names(var_ratio) <- paste0("var_ratio_", seq_len(stages - 1L))

  params <- list(
    stage_cost = stage_cost,
    icc = icc,
    unit_relvar = if (relvar_given) unit_relvar,
    var_ratio = var_ratio,
    resp_rate = .name_stage_resp_rate(resp_vec)
  )
  if (!relvar_given) {
    # The budget optimum does not depend on the relvariance scale.
    operational$cv <- NA_real_
    sol$cv <- NA_real_
  }
  if (!costs$given) {
    params$stage_cost <- NULL
    operational$cost <- NA_real_
    sol$cost <- NA_real_
  }
  if (!is.null(cv)) {
    params$cv <- cv
  }
  if (!is.null(budget)) {
    params$budget <- budget
  }
  if (!is.null(sn)) {
    names(sn) <- stage_nms
    params$stage_n <- sn
  }
  if (fixed_cost > 0) {
    params$fixed_cost <- fixed_cost
  }
  if (deff != 1) {
    params$deff <- deff
  }
  if (eligibility_rate != 1) {
    params$eligibility_rate <- eligibility_rate
  }
  if (eligible_per_unit != 1) {
    params$eligible_per_unit <- eligible_per_unit
  }
  if (!is.null(pop)) {
    params$fpc <- fpc_resolved
    params$N <- pop$N
  }
  if (anyNA(var_ratio_input)) {
    params$var_ratio_input <- var_ratio_input
  }
  params$icc_source <- icc_source
  if (!is.null(control)) {
    params$control <- control
  }

  .cluster_store_solutions(.new_svyplan_cluster(
    n = n_vec,
    stages = stages,
    total_n = prod(n_vec),
    cv = sol$cv,
    cost = sol$cost,
    params = params,
    operational = operational
  ))
}

#' @rdname n_cluster
#' @export
n_cluster.svyplan_prec <- function(x, ..., cv = NULL, budget = NULL) {
  .check_target_range(cv = cv)
  if (
    identical(x[["type"]], "cluster") &&
      !is.null(x[["params"]][["indicators"]])
  ) {
    return(.n_cluster_from_indicator_prec(x, list(...), cv, budget))
  }
  if (x$type != "cluster") {
    stop(
      "n_cluster requires a svyplan_prec of type 'cluster', from prec_cluster()",
      call. = FALSE
    )
  }
  p <- x$params
  if (is.null(cv) && is.null(budget)) {
    if (isTRUE(x$cv > 0)) {
      cv <- x$cv
    } else if (!is.null(p$budget)) {
      budget <- p$budget
    } else {
      .stop_census_target()
    }
  }
  args <- list(
    stage_cost = p$stage_cost,
    icc = .with_icc_source(p$icc, p[["icc_source"]]),
    unit_relvar = p$unit_relvar,
    var_ratio = p[["var_ratio_input"]] %||% p$var_ratio,
    deff = p[["deff"]] %||% 1,
    cv = cv,
    budget = budget,
    stage_n = p[["stage_n"]],
    resp_rate = p[["resp_rate"]] %||% 1,
    eligibility_rate = p[["eligibility_rate"]] %||% 1,
    eligible_per_unit = p[["eligible_per_unit"]] %||% 1,
    fixed_cost = p[["fixed_cost"]] %||% 0,
    N = p[["N"]],
    fpc = p[["fpc"]] %||% "auto",
    control = p[["control"]]
  )
  do.call(
    n_cluster.default,
    .roundtrip_args(args, list(...), n_cluster.default)
  )
}

#' Rebuild a several-indicators cluster allocation from its precision
#' @keywords internal
#' @noRd
.n_cluster_from_indicator_prec <- function(x, dots, cv, budget) {
  if (!is.null(cv)) {
    stop(
      "'cv' is supplied in the 'indicators' column 'cv', one value per row",
      call. = FALSE
    )
  }
  p <- x[["params"]]
  tgt <- p[["indicators"]]
  stages <- p[["stages"]]
  if ("resp_rate" %in% names(dots)) {
    for (s in seq_len(stages - 1L)) {
      col <- paste0("resp_rate_", s)
      if (col %in% names(tgt)) tgt[[col]] <- NA_real_
    }
    if ("resp_rate" %in% names(tgt)) tgt$resp_rate <- NA_real_
  }
  if (
    "eligible_per_unit" %in% names(dots) && "eligible_per_unit" %in% names(tgt)
  ) {
    tgt$eligible_per_unit <- NA_real_
  }
  tgt$n_1 <- NULL
  for (s in 2L:stages) {
    tgt[[paste0("take_", s)]] <- NULL
  }

  stored_mode <- p[["mode"]]
  census <- !is.null(x$detail) && any(x$detail$.cv <= 0)
  if (census) {
    budget <- budget %||% p[["budget"]]
    if (is.null(budget) || is.null(p[["cv_target"]])) {
      .stop_census_target()
    }
    tgt$cv <- p[["cv_target"]]
    tgt$moe <- NULL
  } else if (identical(stored_mode, "moe")) {
    tgt$moe <- x$detail$.moe
    tgt$cv <- NULL
  } else if (!is.null(x$detail) && ".cv" %in% names(x$detail)) {
    tgt$cv <- x$detail$.cv
    tgt$moe <- NULL
  }

  args <- list(
    x = tgt,
    stage_cost = p[["stage_cost"]],
    domains = p[["domain_cols"]],
    budget = budget %||% p[["budget"]],
    stage_n = p[["stage_n"]],
    allocation = p[["allocation"]] %||%
      if (isTRUE(p[["joint"]])) "joint" else "separate",
    min_n_domain = p[["min_n_domain"]],
    domain_sampling = p[["domain_sampling"]] %||% "separate",
    fixed_cost = p[["fixed_cost"]] %||% 0,
    deff = p[["deff"]] %||% 1,
    resp_rate = p[["resp_rate"]] %||% 1,
    eligibility_rate = p[["eligibility_rate"]] %||% 1,
    eligible_per_unit = p[["eligible_per_unit"]] %||% 1,
    N = p[["N"]],
    fpc = p[["fpc"]] %||% "auto",
    control = p[["control"]]
  )
  do.call(
    n_cluster.data.frame,
    .roundtrip_args(args, dots, n_cluster.data.frame)
  )
}

#' Stage costs, or a stand-in when no cost changes the design
#'
#' Under a precision target with every stage after the first fixed in
#' `stage_n`, the cheapest design is the one with the fewest PSUs, whatever
#' the costs. Without `stage_cost`, unit costs then order the designs, the
#' stage count and names come from `stage_n`, and `given` is `FALSE` so that
#' the result reports no cost.
#' @keywords internal
#' @noRd
.cluster_cost_or_standin <- function(stage_cost, stage_n, budget, fixed_cost) {
  if (!is.null(stage_cost)) {
    return(list(stage_cost = stage_cost, given = TRUE))
  }
  required <- "'stage_cost' is required (directly or via plan), unless 'stage_n' fixes every stage after the first under a precision target"
  if (!is.null(budget) || !is.numeric(stage_n) || length(stage_n) < 2L) {
    stop(required, call. = FALSE)
  }
  check_fixed_cost(fixed_cost)
  if (fixed_cost > 0) {
    stop("'fixed_cost' requires 'stage_cost'", call. = FALSE)
  }
  stages <- length(stage_n)
  keys <- c(
    paste0("stage_", seq_len(stages)),
    "n_1",
    paste0("take_", 2L:stages)
  )
  nms <- names(stage_n)
  stage_nms <- .stage_names(stages, if (!any(nms %in% keys)) nms)
  sn <- .validate_stage_n(stage_n, stages, stage_nms)
  if (is.null(sn) || !is.na(sn[1L]) || anyNA(sn[-1L])) {
    stop(required, call. = FALSE)
  }
  list(stage_cost = stats::setNames(rep(1, stages), stage_nms), given = FALSE)
}

#' Remove the cost of a design sized with stand-in costs
#' @keywords internal
#' @noRd
.cluster_drop_costs <- function(res) {
  res$params$stage_cost <- NULL
  res$cost <- NA_real_
  res$operational$cost <- NA_real_
  if (!is.null(res$domains)) {
    res$domains$.cost <- NULL
  }
  if (!is.null(res$operational$domains)) {
    res$operational$domains$.cost <- NULL
  }
  res
}

#' Validate stage_n vector for n_cluster()
#' @keywords internal
#' @noRd
.validate_stage_n <- function(stage_n, stages, stage_nms) {
  if (is.null(stage_n)) {
    return(NULL)
  }
  if (!is.numeric(stage_n) || length(stage_n) != stages) {
    stop(
      sprintf(
        "'stage_n' must be a numeric vector of length %d (NA for free stages)",
        stages
      ),
      call. = FALSE
    )
  }
  sn <- as.numeric(.match_stage_vec(
    stage_n,
    "stage_n",
    stages,
    stage_nms,
    list(c("n_1", paste0("take_", 2L:stages)))
  ))
  if (all(is.na(sn))) {
    return(NULL)
  }
  if (all(!is.na(sn))) {
    stop("cannot fix all stages; use prec_cluster() instead", call. = FALSE)
  }
  fixed <- !is.na(sn)
  if (any(!is.finite(sn[fixed]) | sn[fixed] < 1)) {
    stop(
      "fixed entries of 'stage_n' must be finite numbers >= 1",
      call. = FALSE
    )
  }
  sn
}

#' Check that every stage size stays within its population capacity
#' @keywords internal
#' @noRd
.check_stage_sizes <- function(n, pop, stage_names = NULL) {
  stages <- length(n)
  nms <- stage_names %||% names(n) %||% paste0("stage_", seq_len(stages))
  for (s in seq_len(stages)) {
    if (n[s] > pop$M_take[s] + 1e-9) {
      stop(
        sprintf(
          "'%s' (%g) exceeds population capacity %g at stage %d",
          nms[s],
          n[s],
          pop$M_take[s],
          s
        ),
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

#' Refuse PPS varcomp components under stage-by-stage FPC
#' @keywords internal
#' @noRd
.check_stage_fpc_varcomp <- function(vc) {
  sel <- vc$selection
  if (!is.null(sel) && any(sel == "pps", na.rm = TRUE)) {
    bad <- names(sel)[which(sel == "pps")[1L]]
    stop(
      sprintf(
        "fpc = \"stage\" assumes equal-probability selection at every stage, and these components describe a size-proportional %s. Estimate them without 'prob', or plan with fpc = \"unit\"",
        bad
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Warn when a plan has more PSUs than the frame of its components
#' @keywords internal
#' @noRd
.warn_frame_psu <- function(n_psu, frame_psu) {
  if (!is.null(frame_psu) && n_psu > frame_psu) {
    warning(
      sprintf(
        "the plan has %s PSUs and the frame of 'icc' has %s. Give the stage sizes in 'N'",
        format(ceiling(n_psu), big.mark = ","),
        format(frame_psu, big.mark = ",")
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' A census reports a cv of zero, which no target can be rebuilt from
#' @keywords internal
#' @noRd
.stop_census_target <- function() {
  stop(
    "the design takes every unit at every stage, so its cv is 0 and states no target to size against. Pass 'cv' or 'budget'",
    call. = FALSE
  )
}

#' Resolve per-row S-stage population structures for an indicator table
#'
#' Reads aggregate population columns `N_1, ..., N_{S-1}, N` from `indicators`
#' (constant within each domain) or the vector `N` argument (when no domains).
#' Returns a list of length `nrow(indicators)` of `.stage_population()` objects,
#' or `NULL` when no stage FPC applies.
#' @keywords internal
#' @noRd
.stage_row_pops <- function(
  indicators,
  domain_cols,
  fpc,
  N_arg,
  stages,
  yield_vec = 1
) {
  pop_cols <- c(paste0("N_", seq_len(stages - 1L)), "N")
  present_cols <- intersect(pop_cols, names(indicators))
  # Also detect any out-of-range N_k column
  extra_n <- grep("^N_[0-9]+$", names(indicators), value = TRUE)
  bad_n <- setdiff(extra_n, pop_cols)
  if (length(bad_n) > 0L) {
    stop(
      sprintf(
        "unexpected population column(s) %s for a %d-stage design (expected %s)",
        .quote_names(bad_n),
        stages,
        .quote_names(pop_cols)
      ),
      call. = FALSE
    )
  }

  fpc_resolved <- .resolve_stage_fpc(
    fpc,
    N_arg,
    has_pop_cols = length(present_cols) > 0L
  )
  if (identical(fpc_resolved, "none")) {
    return(NULL)
  }

  nr <- nrow(indicators)
  if (length(yield_vec) == 1L) {
    yield_vec <- rep(yield_vec, nr)
  }

  if (length(present_cols) == 0L) {
    if (length(domain_cols) > 0L) {
      stop(
        sprintf(
          "with 'domains', fpc = \"%s\" reads each domain's population from 'indicators' columns %s, constant within a domain",
          fpc_resolved,
          .quote_names(pop_cols)
        ),
        call. = FALSE
      )
    }
    one <- .stage_population(N_arg, stages, fpc = fpc_resolved)
    return(lapply(yield_vec, function(y) {
      p <- one
      p$M <- .stage_net_counts(p, y)
      p
    }))
  }

  if (!is.null(N_arg)) {
    stop(
      "the population is given twice, as argument 'N' and as 'indicators' columns. Keep the columns or the argument",
      call. = FALSE
    )
  }
  missing_cols <- setdiff(pop_cols, present_cols)
  if (length(missing_cols) > 0L) {
    stop(
      sprintf(
        "fpc = \"%s\" for %d stages requires all population columns %s; missing %s",
        fpc_resolved,
        stages,
        .quote_names(pop_cols),
        .quote_names(missing_cols)
      ),
      call. = FALSE
    )
  }

  key <- if (length(domain_cols) > 0L) {
    .domain_key(indicators, domain_cols)
  } else {
    rep("all", nr)
  }
  out <- vector("list", nr)
  for (k in unique(key)) {
    rows <- which(key == k)
    N_dom <- numeric(stages)
    for (s in seq_len(stages)) {
      vals <- unique(indicators[[pop_cols[s]]][rows])
      if (length(vals) != 1L) {
        stop(
          sprintf(
            "'%s' must be constant within %s",
            pop_cols[s],
            if (length(domain_cols) > 0L) {
              sprintf(
                "each domain, and varies in domain '%s'",
                .summary_domain_label(
                  indicators[rows[1L], , drop = FALSE],
                  domain_cols
                )
              )
            } else {
              "the table, which has no domains"
            }
          ),
          call. = FALSE
        )
      }
      N_dom[s] <- vals
    }
    one <- .stage_population(N_dom, stages, fpc = fpc_resolved)
    for (r in rows) {
      p <- one
      p$M <- .stage_net_counts(p, yield_vec[r])
      out[[r]] <- p
    }
  }
  out
}

#' Collapse per-row populations of one domain into shared M_take and J x S M matrix
#' @keywords internal
#' @noRd
.collapse_row_pops <- function(pops) {
  base <- pops[[1L]]
  J <- length(pops)
  M_mat <- matrix(0, nrow = J, ncol = length(base$M))
  for (j in seq_len(J)) {
    M_mat[j, ] <- pops[[j]]$M
  }
  list(N = base$N, M_take = base$M_take, M_mat = M_mat, fpc = base$fpc)
}

#' Store the two solutions of a cluster result
#'
#' The solver keeps the integer solution in `$operational`. The stored
#' result has it in the plain fields, with the status of its search, and
#' each indicator table gives `.cv` at the sizes of its own solution.
#' @keywords internal
#' @noRd
.cluster_store_solutions <- function(res) {
  int <- res[["operational"]]
  res["operational"] <- NULL
  if (!is.null(res[["detail"]])) {
    res$detail <- .cluster_cv_column(res$detail)
  }
  int$status <- int$search$status %||% NA_character_
  if (!is.null(int[["detail"]])) {
    int$detail <- .cluster_cv_column(int$detail)
  }
  int$cv_by_target <- NULL
  int$cv_target <- NULL
  .store_n_psu(.store_solutions(res, int))
}

#' The achieved cv of an indicator table under its stored name
#' @keywords internal
#' @noRd
.cluster_cv_column <- function(detail) {
  names(detail)[names(detail) == ".cv_achieved"] <- ".cv"
  detail
}
