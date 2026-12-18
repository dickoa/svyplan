#' Summarize stratified allocation results
#'
#' `summary()` separates a classic [n_alloc()] or [prec_alloc()] result into
#' the overall result, the per-stratum allocation, achieved precision,
#' allocation bounds, domains, and assumptions. The design summary evaluates
#' the integer solution. The precision summary evaluates the
#' given allocation exactly. Joint results from [n_alloc_joint()] or
#' [prec_alloc_joint()] have a diagnostic summary with constraint,
#' objective, optimization, and bound tables.
#'
#' @param object A classic result from [n_alloc()] or [prec_alloc()], or a
#'   joint result from [n_alloc_joint()] or [prec_alloc_joint()].
#' @param x A `summary.svyplan_alloc` or `summary.svyplan_alloc_joint` object.
#' @param ... An unused argument is an error.
#'
#' @return For a classic allocation, `summary()` returns a
#'   `summary.svyplan_alloc` object with fields `kind`, `question`, `basis`,
#'   `solution`, `method`, `mode`, `overall`, `continuous`, `allocation`, `precision`, `bounds`,
#'   `domains`, and `assumptions`. For a joint allocation or assessment it
#'   returns a `summary.svyplan_alloc_joint` object as described in Details.
#'   Numeric quantities remain unformatted. Formatting is applied by the summary print
#'   methods. `print()` returns the summary invisibly. The summaries of
#'   other `svyplan_n` results are described in [summary.svyplan_n]. Any
#'   other `svyplan_prec` result has no structured summary yet, and
#'   `summary()` returns the result itself, which prints as `print()` does.
#'
#' @details
#' For `n_alloc()`, `overall`, `allocation`, `precision`, and `domains`
#' describe the integer solution `$integer`, with its whole cluster takes
#' when present. The continuous solution remains in `continuous`. For
#' `prec_alloc()`, the same fields describe `$detail$n`, the allocation
#' given to the precision calculation. `continuous` is `NULL`, and `bounds`
#' is `NULL` unless bounds were given, then one row per stratum with
#' `.within_bounds`. `basis` is `"integer solution"` for a fit and, for an
#' assessment of a fit, the solution it reads (`"integer solution"` or
#' `"continuous solution"`, named in `solution`), or `"integer allocation
#' from the original fit"` or `"continuous allocation from the original
#' fit"` when other inputs were changed. For sizes given in `...` it is
#' `"supplied allocation"` and `solution` is `NULL`.
#'
#' Stratum standard errors, margins of error, and CVs do not add to their
#' overall counterparts. `variance_share` is the stratum's contribution to
#' the overall variance and sums to one when that variance is positive.
#' Domain rows are separate subpopulation assessments, not contributions to
#' add to the overall row.
#'
#' A joint allocation summary has fields `kind`, `question`, `basis`,
#' `solution`, `mode`, `stages`, `status`, `overall`, `continuous`,
#' `allocation`, `constraints`, `objective`, `domain_floors`, `bounds`,
#' `optimization`, and `assumptions`, plus `sensitivity_note` in a budget
#' fit and in a fit whose slopes are withheld. For a fitted design the
#' headline, allocation, constraints and objective describe the integer
#' solution, and `continuous` holds the continuous solution with its own
#' `constraints`, `objective` and `domain_floors`. For a precision
#' assessment they describe the assessed allocation exactly. In `overall`,
#' `all_pass` is `TRUE` when every precision target and every
#' `min_n_domain` floor is met. `feasible` also requires every stratum bound
#' and the budget, and it is the verdict `predict()` reports as `.feasible`.
#'
#' Constraint rows are simultaneous requirements, not an additive
#' decomposition. `.ratio` is achieved divided by target, `.residual` is that
#' ratio minus one, and `.sensitivity` is the local change in minimum cost per
#' unit relaxation of the stated target, so `-.sensitivity * 0.1 * .target`
#' is the first-order saving from relaxing it by 10 percent. In a budget
#' fit the objective is held fixed for `.sensitivity`, and
#' `.objective_sensitivity` is the local change in the objective per unit
#' relaxation with the budget held fixed. `sensitivity_note` states both,
#' and the reason when slopes are missing. A row with no slope shares its
#' shadow price with another active row. Under the sum rule the objective
#' `.contribution` and `.share` columns add up across components. Under the
#' worst rule there is no `.share`, and `.binding` marks the component that
#' sets the objective.
#'
#' @examples
#' frame <- data.frame(
#'   stratum = c("Urban", "Rural", "Remote"),
#'   N = c(12000, 30000, 8000),
#'   sd = c(5, 8, 12),
#'   mean = c(20, 18, 15),
#'   unit_cost = c(1, 1.4, 3)
#' )
#' allocation <- n_alloc(frame, n = 1200)
#' summary(allocation)
#' summary(prec_alloc(allocation, n = allocation$integer$detail$.n))
#'
#' @seealso [n_alloc()] and [prec_alloc()] for classic allocation,
#'   [n_alloc_joint()] and [prec_alloc_joint()] for joint allocation,
#'   [strata_bound()] for constructing the strata to allocate over, and
#'   [design_df()] for the degrees of freedom of the allocation.
#'
#' @name summary.svyplan_alloc
NULL

#' @rdname summary.svyplan_alloc
#' @export
summary.svyplan_prec <- function(object, ...) {
  if (
    identical(object$type, "alloc_joint") ||
      (identical(object$type, "alloc") && identical(object$method, "bethel"))
  ) {
    .check_unused_dots(...)
    return(.summary_bethel_alloc(object, kind = "assessment"))
  }
  if (identical(object$type, "alloc")) {
    .check_unused_dots(...)
    return(.summary_classic_alloc(object, kind = "assessment"))
  }
  .summary_as_print(object, ...)
}

#' Stages of the planned design, not of the solve
#'
#' A register fit's continuous relaxation is solved as one stage, its
#' clustering handed over as a design effect, but the plan it describes has
#' two.
#' @keywords internal
#' @noRd
.bethel_plan_stages <- function(object, problem) {
  if (is.null(object$params$psu)) problem$stages else 2L
}

#' Build a structured diagnostic summary for a generalized allocation
#' @keywords internal
#' @noRd
.summary_bethel_alloc <- function(object, kind) {
  p <- object$params
  problem <- .joint_problem(object)
  budget <- p[["budget"]]
  budget_residual <- p[["budget_residual"]]
  if (is.null(problem) || is.null(problem$stratum_ids)) {
    stop(
      "generalized allocation result is missing its planning problem",
      call. = FALSE
    )
  }
  design <- identical(kind, "design")
  int <- object$integer
  constraints <- if (design) int$constraints else object$detail
  mode <- if (design) {
    p$mode
  } else if (!is.null(object$objective) && !is.null(budget)) {
    "budget_objective"
  } else if (!is.null(object$objective)) {
    "objective"
  } else {
    "targets"
  }
  allocation <- .bethel_summary_allocation(object, design)
  bounds <- .bethel_summary_bounds(object, allocation, design)
  objective <- if (design) int$objective else object$objective
  floors <- if (design) int$domain_floors else object$domain_floors
  overall <- .bethel_summary_overall(
    n = if (design) int$n else p$achieved$n,
    cost = if (design) int$cost else p$achieved$cost,
    constraints = constraints,
    floors = floors,
    bounds = bounds,
    objective = objective,
    objective_value = if (design) {
      int$objective_value
    } else {
      object$objective_value
    },
    budget = budget,
    budget_residual = if (design) int$budget_residual else budget_residual,
    bounds_pass = if (!design) object$bounds$.pass
  )
  continuous <- if (design) {
    c(
      .bethel_summary_overall(
        n = object$n,
        cost = object$cost,
        constraints = object$constraints,
        floors = object$domain_floors,
        bounds = bounds,
        objective = object$objective,
        objective_value = object$objective_value,
        budget = budget,
        budget_residual = object$optimization$budget_residual
      ),
      list(
        status = object$status,
        constraints = object$constraints,
        objective = object$objective,
        domain_floors = object$domain_floors
      )
    )
  }

  # `certainty` is attached only when there is one, so a plan with no register
  # keeps the schema it has always had.
  out <- list(
    kind = kind,
    question = .bethel_summary_question(
      mode,
      kind,
      budget,
      p$objective_rule %||% "sum",
      .assessed_basis(p)
    ),
    basis = if (design) "integer solution" else .assessed_basis(p),
    solution = if (design) "integer" else p$solution,
    mode = mode,
    stages = .bethel_plan_stages(object, problem),
    status = if (design) int$status else "assessed",
    overall = overall,
    continuous = continuous,
    allocation = allocation,
    constraints = constraints,
    objective = objective,
    bounds = bounds,
    optimization = if (design) {
      .bethel_summary_optimization(object)
    } else {
      NULL
    },
    assumptions = .bethel_summary_assumptions(object)
  )
  if (design) {
    note <- .bethel_sensitivity_note(
      object$optimization$slopes,
      if (identical(mode, "budget_objective")) budget,
      p$objective_rule %||% "sum"
    )
    if (length(note) > 0L) out$sensitivity_note <- note
  }
  if (!is.null(floors)) {
    out$domain_floors <- floors
  }
  cert <- .bethel_summary_certainty(object)
  if (!is.null(cert)) {
    out$certainty <- cert
    sources <- c(
      "prespecified",
      "threshold",
      "rounding",
      "zone",
      "optimization"
    )
    out$certainty_sources <- vapply(
      sources,
      function(src) sum(object$psu$.certainty_source %in% src),
      integer(1)
    )
  }
  structure(out, class = c("summary.svyplan_alloc_joint", "list"))
}

#' The certainty split by stratum, which the printed line points at
#'
#' Counts are PSUs available in each part. The threshold and the design effect
#' are read from the plan as returned, so the table describes the answer.
#' @keywords internal
#' @noRd
.bethel_summary_certainty <- function(object) {
  if (is.null(object$params$psu) || is.null(object$psu)) {
    return(NULL)
  }
  detail <- object$integer$detail
  out <- data.frame(
    stratum = detail$stratum,
    certainty = detail$.n_psu_certain,
    remainder = detail$.n_psu_rest,
    draw = detail$.n_psu_draw,
    threshold = detail$.threshold,
    stringsAsFactors = FALSE
  )
  # The threshold is the cutoff's, so a relaxed rule is shown beside it.
  cutoff <- .psu_cutoff(object$params$certainty_cutoff, object$params$frame)
  if (any(cutoff < 1)) {
    out$cutoff <- cutoff
  }
  if (!all(is.na(detail$.n_zone))) {
    out$zones <- detail$.n_zone
  }
  # The design effects are shown in the resolved planning inputs, not here.
  out
}

#' Whether a joint design meets every condition a field plan must meet
#'
#' Every precision target, every domain floor, every stratum bound and the
#' budget. `predict()` reports this verdict as `.feasible`.
#' @keywords internal
#' @noRd
.bethel_feasible <- function(
  constraints_pass,
  bounds_pass,
  floors_pass,
  cost,
  budget
) {
  all(constraints_pass, na.rm = TRUE) &&
    all(bounds_pass, na.rm = TRUE) &&
    all(floors_pass, na.rm = TRUE) &&
    (is.null(budget) || cost <= .budget_room(budget))
}

#' Headline values for one numerical version of a generalized allocation
#'
#' `bounds_pass` is the assessment's own bound check when it has one, so
#' `feasible` matches `predict()`. A design is checked from `bounds`.
#' @keywords internal
#' @noRd
.bethel_summary_overall <- function(
  n,
  cost,
  constraints,
  bounds,
  floors = NULL,
  objective,
  objective_value,
  budget = NULL,
  budget_residual = NULL,
  bounds_pass = NULL
) {
  n_constraints <- if (is.null(constraints)) 0L else nrow(constraints)
  n_pass <- if (n_constraints == 0L) 0L else sum(constraints$.pass)
  n_bounds_bad <- if (is.null(bounds)) {
    0L
  } else {
    status <- if ("integer_status" %in% names(bounds)) {
      bounds$integer_status
    } else {
      bounds$status
    }
    sum(grepl("violation", status), na.rm = TRUE)
  }
  list(
    n = n,
    cost = cost,
    n_constraints = n_constraints,
    n_pass = n_pass,
    n_violated = n_constraints - n_pass,
    all_pass = (n_constraints == 0L || n_pass == n_constraints) &&
      (is.null(floors) || all(floors$.pass)),
    feasible = .bethel_feasible(
      constraints$.pass,
      bounds_pass %||% (n_bounds_bad == 0L),
      floors$.pass,
      cost,
      budget
    ),
    n_floors = if (is.null(floors)) 0L else nrow(floors),
    n_floors_pass = if (is.null(floors)) 0L else sum(floors$.pass),
    n_bound_violations = n_bounds_bad,
    objective_value = objective_value,
    objective_components = if (is.null(objective)) 0L else nrow(objective),
    objective_worst = !is.null(objective) && ".binding" %in% names(objective),
    budget = budget,
    budget_residual = budget_residual
  )
}

#' Say what each constraint sensitivity holds fixed in a budget fit
#' @keywords internal
#' @noRd
.bethel_sensitivity_note <- function(status, budget, rule = "sum") {
  if (is.null(status)) {
    return(NULL)
  }
  budget_mode <- !is.null(budget)
  held <- if (budget_mode) {
    sprintf(
      paste(
        "Each change is per unit relaxation of the target. The cost change",
        "holds the objective fixed, and the objective change, in the %s",
        "relative variance, holds the budget at %.6g."
      ),
      if (identical(rule, "worst")) "worst weighted" else "weighted",
      budget
    )
  }
  refit <- "Refit with the changed target to measure its effect."
  slopes <- if (budget_mode) "The changes are" else "The cost change is"
  reason <- switch(
    status,
    available = NULL,
    budget_not_binding = paste(
      "The budget does not bind, so relaxing a target leaves the objective",
      "unchanged."
    ),
    budget_at_minimum = paste(
      "The changes are not defined for active targets because the budget",
      "equals the cheapest cost that meets them.",
      refit
    ),
    objective_multiplier_not_positive = paste(
      "The objective change is not defined for active targets because the objective",
      "has no positive price at this budget.",
      refit
    ),
    not_identifiable = paste(
      "The objective change is not defined for active targets because the objective",
      "shares its price with them.",
      refit
    ),
    register = paste(
      slopes,
      "not reported for a PSU register, whose prices hold for one",
      "certainty configuration only.",
      refit
    ),
    not_optimal = paste(
      slopes,
      "not reported because the continuous solution is feasible but",
      "not certified optimal.",
      refit
    ),
    multipliers_not_verified = paste(
      slopes,
      "not reported because no multipliers price the full",
      "free-take problem at this design.",
      refit
    ),
    NULL
  )
  c(held, reason)
}

#' State which generalized allocation question was answered
#' @keywords internal
#' @noRd
.bethel_summary_question <- function(
  mode,
  kind,
  budget,
  rule = "sum",
  basis = "supplied allocation"
) {
  if (identical(kind, "assessment")) {
    what <- .assessed_subject(basis, "joint")
    if (identical(rule, "worst")) {
      return(sprintf(
        "assess the precision and worst weighted objective of %s",
        what
      ))
    }
    if (identical(mode, "budget_objective")) {
      return(sprintf(
        "assess %s against its targets, objective, and budget",
        what
      ))
    }
    if (identical(mode, "objective")) {
      return(sprintf("assess the precision and weighted objective of %s", what))
    }
    return(sprintf("assess %s against every precision target", what))
  }
  if (identical(mode, "budget_objective") && identical(rule, "worst")) {
    return(sprintf(
      "minimize the worst weighted relative variance within budget = %.6g",
      budget
    ))
  }
  if (identical(mode, "budget_objective")) {
    return(sprintf(
      "find the best joint allocation affordable within budget = %.6g",
      budget
    ))
  }
  "find the cheapest joint allocation meeting every precision target"
}

#' Per-stratum decisions on their public ultimate-unit scale
#' @keywords internal
#' @noRd
.bethel_summary_allocation <- function(object, design) {
  p <- object$params
  problem <- .joint_problem(object)
  take <- problem$stage$take
  if (design) {
    d <- object$detail
    di <- object$integer$detail
    n_continuous <- d$.n
    n_primary <- di$.n
  } else {
    n_continuous <- NULL
    n_primary <- as.numeric(p$n)
  }
  decision <- n_primary / take
  out <- data.frame(
    stratum = problem$stratum_ids,
    population = problem$population_N,
    stringsAsFactors = FALSE
  )
  if (design) {
    out$n_continuous <- n_continuous
  }
  out[[if (design) "n_integer" else "n_supplied"]] <- n_primary
  out$weight <- problem$population_N / n_primary
  out$cost <- problem$cost * decision
  # A register's solver prices interviews at the marginal cost, so its
  # certainty visits are added here.
  if (!is.null(p$psu) && all(c("cost_1", "cost_2") %in% names(p$frame))) {
    cost_1 <- rep_len(as.numeric(p$frame$cost_1), nrow(out))
    cost_2 <- rep_len(as.numeric(p$frame$cost_2), nrow(out))
    held <- if (design) {
      di$.n_psu_certain
    } else {
      p$certainty$n_psu_certain
    }
    draw <- if (design) di$.n_psu_draw else p$certainty$n_psu_draw
    # A supplied allocation has no draw, so only its certainty visits are
    # added to the solver's price.
    out$cost <- if (is.null(draw)) {
      held * cost_1 + out$cost
    } else {
      (held + draw) * cost_1 + n_primary * cost_2
    }
  }
  if (problem$stages > 1L) {
    S <- problem$stages
    for (s in seq_len(S - 1L)) {
      out[[paste0("N_", s)]] <- problem$stage$N_stages[, s]
    }
    if (design) {
      out$n_1_continuous <- if (!all(is.na(d$.n_1))) {
        d$.n_1
      } else {
        n_continuous / take
      }
    }
    out[[if (design) "n_1_integer" else "n_1_supplied"]] <-
      if (design && !is.null(di$.n_1)) di$.n_1 else decision
    free <- design && isTRUE(p$free_take) && ".take_2" %in% names(d)
    for (s in 2L:S) {
      tc <- paste0("take_", s)
      if (free) {
        out[[paste0(tc, "_continuous")]] <- d[[paste0(".", tc)]]
        out[[paste0(tc, "_integer")]] <- problem$stage$takes[, s - 1L]
      } else {
        out[[tc]] <- problem$stage$takes[, s - 1L]
      }
    }
  }
  out
}

#' Bound positions and violations on the ultimate-unit scale
#' @keywords internal
#' @noRd
.bethel_summary_bounds <- function(object, allocation, design) {
  p <- object$params
  problem <- .joint_problem(object)
  lower <- problem$lower * problem$stage$take
  upper <- problem$upper * problem$stage$take
  if (design) {
    continuous <- object$detail$.n
    integer <- object$integer$detail$.n
    data.frame(
      stratum = problem$stratum_ids,
      lower = lower,
      continuous = continuous,
      integer = integer,
      upper = upper,
      continuous_status = .bethel_bound_status(continuous, lower, upper),
      integer_status = .bethel_bound_status(integer, lower, upper),
      stringsAsFactors = FALSE
    )
  } else {
    supplied <- allocation$n_supplied
    data.frame(
      stratum = problem$stratum_ids,
      lower = lower,
      supplied = supplied,
      upper = upper,
      lower_violation = supplied < lower - p$feasibility_tolerance,
      upper_violation = supplied > upper + p$feasibility_tolerance,
      status = .bethel_bound_status(supplied, lower, upper),
      pass = !(supplied < lower - p$feasibility_tolerance |
        supplied > upper + p$feasibility_tolerance),
      stringsAsFactors = FALSE
    )
  }
}

#' Label one allocation's relation to each pair of bounds
#' @keywords internal
#' @noRd
.bethel_bound_status <- function(value, lower, upper, tolerance = 1e-6) {
  tol <- tolerance * pmax(1, abs(value), abs(lower), abs(upper))
  out <- rep("interior", length(value))
  out[value < lower - tol] <- "lower violation"
  out[value > upper + tol] <- "upper violation"
  fixed <- abs(upper - lower) <= tol
  out[fixed & abs(value - lower) <= tol] <- "fixed"
  out[!fixed & abs(value - lower) <= tol] <- "lower"
  out[!fixed & abs(value - upper) <= tol] <- "upper"
  out
}

#' Make solver diagnostics readable without discarding their raw values
#' @keywords internal
#' @noRd
.bethel_summary_optimization <- function(object) {
  opt <- object$optimization
  ids <- .joint_problem(object)$constraint_ids
  solver_ids <- .bethel_solver_ids(
    object,
    length(opt$constraint_scale %||% numeric(0))
  )
  active <- opt$active_precision %||% integer(0)
  active_precision <- .bethel_solver_ids(object, max(c(0, active)))[active]
  diagnostic_names <- c(
    "primal_residual",
    "projected_dual_residual",
    "stationarity_residual",
    "complementarity_residual",
    "relative_duality_gap"
  )
  present <- diagnostic_names[diagnostic_names %in% names(opt)]
  diagnostics <- data.frame(
    diagnostic = present,
    value = unname(unlist(opt[present])),
    tolerance = rep(opt$kkt_tolerance %||% NA_real_, length(present)),
    stringsAsFactors = FALSE
  )
  diagnostics$pass <- diagnostics$value <= diagnostics$tolerance
  multiplier_ids <- .bethel_solver_ids(
    object,
    length(opt$multiplier_identifiable %||% logical(0))
  )
  identifiable <- opt$multiplier_identifiable %||% logical(0)
  if (length(identifiable) > 0L) {
    names(identifiable) <- multiplier_ids
  }
  constraint_scale <- opt$constraint_scale %||% numeric(0)
  constraint_residual <- opt$constraint_residual %||% numeric(0)
  if (length(constraint_scale) > 0L) {
    names(constraint_scale) <- solver_ids
  }
  if (length(constraint_residual) > 0L) {
    names(constraint_residual) <- solver_ids
  }
  list(
    classification = opt$classification,
    converged = opt$converged,
    search = opt$search,
    message = opt$message,
    iterations = opt$iterations,
    convergence_code = opt$convergence_code,
    feasibility_tolerance = opt$feasibility_tolerance,
    kkt_tolerance = opt$kkt_tolerance,
    diagnostics = diagnostics,
    active_precision = unname(active_precision),
    active_lower = .joint_problem(object)$stratum_ids[
      opt$active_lower %||% integer(0)
    ],
    active_upper = .joint_problem(object)$stratum_ids[
      opt$active_upper %||% integer(0)
    ],
    multiplier_identifiable = identifiable,
    continuous_cost = opt$cost,
    cost_scale = opt$cost_scale,
    constraint_scale = constraint_scale,
    constraint_residual = constraint_residual,
    dual_value = opt$dual_value,
    budget = opt$budget,
    budget_binding = opt$budget_binding,
    budget_residual = opt$budget_residual,
    budget_sensitivity = opt$budget_sensitivity,
    objective_bound = opt$objective_bound,
    objective_multiplier = opt$objective_multiplier,
    root_iterations = opt$root_iterations,
    objective_weights = opt$objective_weights,
    second_stage = opt$second_stage,
    slopes = opt$slopes
  )
}

#' Names of the solver rows: the targets, then the objective or its caps
#'
#' A sum-rule budget solve appends one objective row. A worst-rule solve
#' appends one cap per component with a variance term.
#' @keywords internal
#' @noRd
.bethel_solver_ids <- function(object, n) {
  ids <- .joint_problem(object)$constraint_ids
  if (n <= length(ids)) {
    return(ids[seq_len(n)])
  }
  obj <- .joint_problem(object)$objective
  extra <- if (identical(obj$rule, "worst")) {
    paste0("worst: ", obj$component[colSums(obj$A) > 0])
  } else {
    "objective"
  }
  c(ids, extra)[seq_len(n)]
}

#' Resolved numerical assumptions behind each target-stratum contribution
#' @keywords internal
#' @noRd
.bethel_summary_assumptions <- function(object) {
  p <- object$params
  problem <- .joint_problem(object)
  K <- length(problem$constraint_ids)
  H <- length(problem$stratum_ids)
  model <- NULL
  if (K > 0L) {
    grid <- expand.grid(
      stratum_index = seq_len(H),
      constraint_index = seq_len(K),
      KEEP.OUT.ATTRS = FALSE
    )
    keep <- problem$membership[cbind(grid$stratum_index, grid$constraint_index)]
    grid <- grid[keep, , drop = FALSE]
    at <- cbind(grid$stratum_index, grid$constraint_index)
    model <- data.frame(
      stratum = problem$stratum_ids[grid$stratum_index],
      constraint = problem$constraint_ids[grid$constraint_index],
      mean = problem$mean_hk[at],
      variance = problem$var_hk[at],
      deff = problem$deff_hk[at],
      response_rate = problem$resp_hk[at],
      stringsAsFactors = FALSE
    )
    scope <- problem$scope_hk
    if (!is.null(scope) && any(scope[at] != 1)) {
      model$eligibility_rate <- scope[at]
    }
    elig <- problem$elig_hk
    if (!is.null(elig) && any(elig[at] != 1)) {
      model$eligible_per_unit <- elig[at]
    }
  }
  list(
    alpha = p$alpha,
    df = problem$df,
    stages = .bethel_plan_stages(object, problem),
    # A register hands the solver its clustering as a design effect, so the
    # recorded model describes the solve and not the plan.
    variance_model = if (is.null(p$psu)) {
      problem$variance_model
    } else {
      "two_part_certainty_wald"
    },
    feasibility_tolerance = p$feasibility_tolerance,
    fpc = p$fpc %||% "unit",
    min_n_stratum = p$min_n_stratum,
    max_n_stratum = p[["max_n_stratum"]],
    free_take = isTRUE(p$free_take),
    fixed_takes = if (problem$stages > 1L) {
      ft <- data.frame(
        stratum = problem$stratum_ids,
        stringsAsFactors = FALSE
      )
      for (s in 2L:problem$stages) {
        ft[[paste0("take_", s)]] <- problem$stage$takes[, s - 1L]
      }
      ft
    } else {
      NULL
    },
    model = model
  )
}

#' Build one structured summary for design and assessment directions
#' @keywords internal
#' @noRd
.summary_classic_alloc <- function(object, kind) {
  detail <- object$detail
  design <- identical(kind, "design")
  if (
    is.null(detail) ||
      !all(c("stratum", "N", if (design) ".n" else "n") %in% names(detail))
  ) {
    stop(
      "classic allocation result is missing its per-stratum detail",
      call. = FALSE
    )
  }
  n_used <- if (design) object$integer$detail$.n else detail$n
  state <- .alloc_summary_state(object, n_used, operational = design)
  overall <- .alloc_summary_overall(state, n_used)
  if (design) {
    df <- tryCatch(
      suppressWarnings(as.double(design_df(object))),
      error = function(e) NA_real_
    )
    overall$design_df <- df
  }

  continuous <- NULL
  if (design) {
    continuous <- list(
      n = object$n,
      expected_respondents = sum(detail$.n * state$response_rate),
      cost = if (all(is.na(state$cost_h))) {
        NA_real_
      } else {
        object$params$achieved$cost
      },
      se = object$se,
      moe = object$moe,
      rmoe = object$rmoe,
      cv = object$cv
    )
  }

  domains <- .alloc_summary_domains(object, state, n_used)
  if (!is.null(domains)) {
    overall$worst_domain_cv <- max(domains$cv)
    if (design && !is.null(object$domains)) {
      continuous$worst_domain_cv <- max(object$domains$.cv)
    }
  }

  mode <- if (design) object$params$mode else "assessment"
  method <- if (design) object$method else NULL
  keyed <- function(tab) if (!is.null(tab)) .add_domain_keys(tab, object)
  out <- structure(
    list(
      kind = kind,
      question = .alloc_summary_question(object, kind),
      basis = if (design) {
        "integer solution"
      } else {
        .assessed_basis(object$params)
      },
      solution = if (design) "integer" else object$params$solution,
      method = method,
      mode = mode,
      overall = overall,
      continuous = continuous,
      allocation = keyed(.alloc_summary_allocation(
        object,
        state,
        n_used,
        kind = kind
      )),
      precision = if (!.alloc_size_only(object)) {
        keyed(.alloc_summary_precision(state, n_used))
      },
      bounds = keyed(
        if (design) {
          .alloc_summary_bounds(object$integer$detail, n_used)
        } else if (!is.null(detail$.within_bounds)) {
          .alloc_assessed_bounds(detail, n_used)
        }
      ),
      domains = domains,
      assumptions = list(
        alpha = object$params$alpha,
        deff = state$deff,
        response_rate = state$response_rate / state$eligibility_rate,
        eligibility_rate = if (any(state$scope != 1)) state$scope,
        eligible_per_unit = if (any(state$per_unit != 1)) state$per_unit,
        unit_response_rate = state$unit_response_rate,
        psu_response_rate = state$psu_response_rate,
        df = object$params$df,
        fpc = object$params$fpc %||% "unit",
        min_n_stratum = object$params$min_n_stratum,
        max_n_stratum = object$params[["max_n_stratum"]],
        alloc_q = object$params$alloc_q
      )
    ),
    class = c("summary.svyplan_alloc", "list")
  )
  if (design && !is.null(object$optimization)) {
    out$search <- object$optimization
  }
  out
}

#' Resolve the variance, response, and cost model at the displayed allocation
#' @keywords internal
#' @noRd
.alloc_summary_state <- function(object, n_h, operational) {
  p <- object$params
  d <- object$detail
  frame <- p$frame
  H <- nrow(d)
  deff <- .alloc_resolve_h(p$deff, frame, "deff", H, .check_deff_h)
  rates <- .alloc_summary_response_rates(object)
  unit_response <- rates$unit
  cluster <- .alloc_is_cluster(frame)
  psu_response <- rates$psu
  response <- rates$combined
  S_h <- d$sd
  cost_h <- d$unit_cost
  N_scope <- d$N * rates$eligibility
  N_fpc <- if (identical(p$fpc, "none")) rep(Inf, H) else N_scope

  if (cluster) {
    S <- .alloc_detect_stages(frame)
    takes_mat <- matrix(0, nrow = H, ncol = S - 1L)
    for (s in 2L:S) {
      col <- paste0("take_", s)
      takes_mat[, s - 1L] <- if (operational) {
        object$integer$detail[[paste0(".", col)]]
      } else {
        d[[col]]
      }
    }
    icc_mat <- matrix(0, nrow = H, ncol = S - 1L)
    vr_mat <- matrix(0, nrow = H, ncol = S - 1L)
    for (s in seq_len(S - 1L)) {
      icc_mat[, s] <- frame[[paste0("icc_", s)]]
      vr_col <- paste0("var_ratio_", s)
      if (vr_col %in% names(frame)) {
        vr_mat[, s] <- frame[[vr_col]]
      } else if (s == 1L) {
        vr_mat[, 1L] <- 1
      } else {
        vr_mat[, s] <- vr_mat[, s - 1L] * (1 - icc_mat[, s - 1L])
      }
    }
    fpc_mode <- p$fpc %||% "unit"
    rr_mat <- rates$stage_mat
    inflation <- numeric(H)
    for (h in seq_len(H)) {
      eff_t <- takes_mat[h, ] * rr_mat[h, 2L:S]
      Q <- numeric(S)
      Q[S] <- 1
      for (s in (S - 1L):1L) {
        Q[s] <- Q[s + 1L] * eff_t[s]
      }
      R_h <- numeric(S)
      for (s in seq_len(S - 1L)) {
        R_h[s] <- vr_mat[h, s] * icc_mat[h, s]
      }
      R_h[S] <- vr_mat[h, S - 1L] * (1 - icc_mat[h, S - 1L])
      f_stage <- numeric(S)
      if (identical(fpc_mode, "stage")) {
        for (s in 2L:S) {
          M_s <- if (s < S) {
            frame[[paste0("N_", s)]][h] / frame[[paste0("N_", s - 1L)]][h]
          } else {
            N_scope[h] / frame[[paste0("N_", S - 1L)]][h]
          }
          f_stage[s] <- min(1, eff_t[s - 1L] / M_s)
        }
      }
      inflation[h] <- R_h[1L] *
        Q[1L] +
        sum((1 - f_stage[2L:S]) * R_h[2L:S] * Q[2L:S])
    }
    R1_vec <- vr_mat[, 1L] * icc_mat[, 1L]
    S_h <- d$sd * sqrt(inflation)
    N_fpc <- switch(
      fpc_mode,
      unit = N_scope,
      none = rep(Inf, H),
      stage = ifelse(R1_vec > 0, frame$N_1 * inflation / R1_vec, Inf)
    )
    cost_cols <- paste0("cost_", seq_len(S))
    if (all(cost_cols %in% names(frame))) {
      cost_h <- numeric(H)
      for (h in seq_len(H)) {
        cum_t <- c(1, cumprod(takes_mat[h, ]))
        c_vec <- vapply(cost_cols, function(col) frame[[col]][h], numeric(1L))
        cost_h[h] <- sum(c_vec * cum_t) / prod(takes_mat[h, ])
      }
    } else {
      cost_h <- rep(NA_real_, H)
    }
  }

  mean_h <- if ("mean" %in% names(d)) d$mean else rep(NA_real_, H)
  metrics <- .alloc_metrics(
    N_h = d$N,
    N_pop = N_scope,
    S_h = S_h,
    mean_h = mean_h,
    n_h = n_h,
    alpha = p$alpha,
    deff = deff,
    resp_rate = response,
    cost_h = cost_h,
    df = p$df,
    N_fpc = N_fpc
  )
  list(
    metrics = metrics,
    stratum = d$stratum,
    population = d$N,
    population_in_scope = N_scope,
    N_fpc = N_fpc,
    sd = S_h,
    mean = mean_h,
    deff = deff,
    unit_response_rate = unit_response,
    psu_response_rate = psu_response,
    response_rate = response,
    eligibility_rate = rates$eligibility,
    scope = rates$scope,
    per_unit = rates$per_unit,
    cost_h = cost_h,
    cluster = cluster
  )
}

#' Resolve the stage rates whose product leaves responding ultimate units
#' @keywords internal
#' @noRd
.alloc_summary_response_rates <- function(object) {
  p <- object$params
  frame <- p$frame
  H <- nrow(object$detail)
  unit_raw <- .alloc_resolve_h(
    p$resp_rate,
    frame,
    "resp_rate",
    H,
    .check_resp_rate_h
  )
  S <- .alloc_detect_stages(frame)
  stage_mat <- matrix(1, nrow = H, ncol = S)
  if (S >= 2L) {
    for (s in seq_len(S - 1L)) {
      stage_mat[, s] <- .alloc_resolve_h(
        1,
        frame,
        paste0("resp_rate_", s),
        H,
        .check_resp_rate_h
      )
    }
  }
  psu <- if (S >= 2L) stage_mat[, 1L] else rep(1, H)
  eligibility <- .alloc_resolve_h(
    p[["eligibility_rate"]] %||% 1,
    frame,
    "eligibility_rate",
    H,
    .check_resp_rate_h
  )
  eligible_per_unit <- .alloc_resolve_h(
    p[["eligible_per_unit"]] %||% 1,
    frame,
    "eligible_per_unit",
    H,
    .check_deff_h
  )
  yield <- eligibility * eligible_per_unit
  stage_mat[, S] <- unit_raw * yield
  combined <- apply(stage_mat, 1L, prod)
  response <- combined / yield
  list(
    unit = unit_raw * yield,
    psu = psu,
    stage_mat = stage_mat,
    combined = combined,
    eligibility = yield,
    response = response,
    scope = eligibility,
    per_unit = eligible_per_unit
  )
}

#' Overall fields on the same numerical basis as the stratum tables
#' @keywords internal
#' @noRd
.alloc_summary_overall <- function(state, n_h) {
  m <- state$metrics
  list(
    n = sum(n_h),
    expected_respondents = sum(n_h * state$response_rate),
    cost = m$cost,
    se = m$se,
    moe = m$moe,
    rmoe = m$rmoe,
    cv = m$cv
  )
}

#' The allocation an assessment summary names in its question
#' @keywords internal
#' @noRd
.assessed_subject <- function(basis, kind) {
  switch(
    basis,
    `continuous solution` = sprintf(
      "the continuous solution of a %s fit",
      kind
    ),
    `continuous allocation from the original fit` = sprintf(
      "the continuous allocation of a %s fit under changed inputs",
      kind
    ),
    `integer solution` = sprintf("the integer solution of a %s fit", kind),
    `integer allocation from the original fit` = sprintf(
      "the integer allocation of a %s fit under changed inputs",
      kind
    ),
    sprintf("a supplied %s allocation", kind)
  )
}

#' State the allocation question rather than only its algorithm
#' @keywords internal
#' @noRd
.alloc_summary_question <- function(object, kind) {
  if (identical(kind, "assessment")) {
    what <- .assessed_subject(.assessed_basis(object$params), "stratified")
    return(paste("assess", what))
  }
  p <- object$params
  method <- if (identical(object$method, "neyman")) "Neyman" else object$method
  switch(
    p$mode,
    n = if (length(p$n) > 1L) {
      sprintf(
        "distribute fixed domain samples (%g in total) using %s allocation",
        sum(p$n),
        method
      )
    } else {
      sprintf(
        "distribute a fixed sample of %g using %s allocation",
        p$n,
        method
      )
    },
    cv = sprintf(
      "find the smallest %s allocation attaining cv = %.4g",
      method,
      p$cv
    ),
    moe = sprintf(
      "find the smallest %s allocation attaining moe = %.4g",
      method,
      p$moe
    ),
    rmoe = sprintf(
      "find the smallest %s allocation attaining rmoe = %.4g",
      method,
      p$rmoe
    ),
    budget = sprintf(
      "find the best %s allocation within budget = %.6g",
      method,
      p$budget
    ),
    sprintf("construct a %s allocation", method)
  )
}

#' Field or supplied allocation table
#' @keywords internal
#' @noRd
.alloc_summary_allocation <- function(object, state, n_h, kind) {
  d <- object$detail
  out <- data.frame(
    stratum = d$stratum,
    population = d$N,
    response_rate = state$response_rate / state$eligibility_rate,
    unit_cost = state$cost_h,
    stringsAsFactors = FALSE
  )
  extra <- list(
    eligibility_rate = if (any(state$scope != 1)) state$scope,
    eligible_per_unit = if (any(state$per_unit != 1)) state$per_unit
  )
  extra <- Filter(Negate(is.null), extra)
  if (length(extra) > 0L) {
    out <- cbind(out[1:3], as.data.frame(extra), out[-(1:3)])
  }
  if (identical(kind, "design")) {
    out$n_continuous <- d$.n
    out$n_integer <- n_h
  } else {
    out$n_supplied <- n_h
  }
  if (state$cluster) {
    if (identical(kind, "design")) {
      di <- object$integer$detail
      out$n_1_continuous <- d$.n_1
      out$n_1_integer <- di$.n_1
      for (tc in grep("^\\.take_[0-9]+$", names(d), value = TRUE)) {
        tc_plain <- substring(tc, 2L)
        out[[paste0(tc_plain, "_continuous")]] <- d[[tc]]
        out[[paste0(tc_plain, "_integer")]] <- di[[tc]]
      }
    } else {
      take_cols <- grep("^take_[0-9]+$", names(d), value = TRUE)
      out$n_1 <- d$.n_1
      for (tc in take_cols) {
        out[[tc]] <- d[[tc]]
      }
    }
  }
  out$expected_respondents <- n_h * state$response_rate
  out$weight <- d$N / n_h
  out$cost <- n_h * state$cost_h
  if (all(is.na(out$unit_cost))) {
    out$unit_cost <- NULL
  }
  if (all(is.na(out$cost))) {
    out$cost <- NULL
  }
  out
}

#' Per-stratum precision at the integer or supplied allocation
#' @keywords internal
#' @noRd
.alloc_summary_precision <- function(state, n_h) {
  m <- state$metrics
  data.frame(
    stratum = state$stratum,
    effective_n = n_h * state$response_rate / state$deff,
    se = m$se_h,
    moe = m$moe_h,
    rmoe = m$rmoe_h,
    cv = m$cv_h,
    variance_share = m$share_h,
    stringsAsFactors = FALSE
  )
}

#' Bound table for a fitted classic allocation
#' @keywords internal
#' @noRd
.alloc_summary_bounds <- function(detail, n_h) {
  data.frame(
    stratum = detail$stratum,
    lower = detail$.lower,
    integer = n_h,
    upper = detail$.upper,
    binding = detail$.binding,
    source = detail$.bound_source,
    stringsAsFactors = FALSE
  )
}

#' Bound table of an assessment, with whether each stratum meets its bounds
#' @keywords internal
#' @noRd
.alloc_assessed_bounds <- function(detail, n_h) {
  data.frame(
    stratum = detail$stratum,
    lower = detail$.lower,
    n = n_h,
    upper = detail$.upper,
    .within_bounds = detail$.within_bounds,
    .bound_source = detail$.bound_source,
    stringsAsFactors = FALSE
  )
}

#' Recompute domains on the same basis as the headline
#' @keywords internal
#' @noRd
.alloc_summary_domains <- function(object, state, n_h) {
  p <- object$params
  idx_list <- p$domain_idx
  if (is.null(idx_list) || length(idx_list) == 0L) {
    return(NULL)
  }
  frame <- p$frame
  ids <- p$domain_cols %||% character(0)
  rows <- lapply(seq_along(idx_list), function(i) {
    idx <- idx_list[[i]]
    m <- .alloc_metrics(
      N_h = state$population[idx],
      N_pop = state$population_in_scope[idx],
      S_h = state$sd[idx],
      mean_h = state$mean[idx],
      n_h = n_h[idx],
      alpha = p$alpha,
      deff = state$deff[idx],
      resp_rate = state$response_rate[idx],
      cost_h = state$cost_h[idx],
      df = p$df,
      N_fpc = state$N_fpc[idx]
    )
    id <- if (length(ids) > 0L) {
      frame[idx[1L], ids, drop = FALSE]
    } else {
      data.frame()
    }
    id$population <- sum(state$population[idx])
    id$n <- sum(n_h[idx])
    id$expected_respondents <- sum(n_h[idx] * state$response_rate[idx])
    id$se <- m$se
    id$moe <- m$moe
    id$rmoe <- m$rmoe
    id$cv <- m$cv
    id$cost <- m$cost
    id
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  if (all(is.na(out$cost))) {
    out$cost <- NULL
  }
  out
}

#' @rdname summary.svyplan_alloc
#' @export
print.summary.svyplan_alloc_joint <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_summary_bethel(x), sep = "\n")
  invisible(x)
}

#' @rdname summary.svyplan_alloc
#' @export
print.summary.svyplan_alloc <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_summary_alloc(x), sep = "\n")
  invisible(x)
}
