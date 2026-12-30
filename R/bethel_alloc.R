#' Refuse a plan proven infeasible, with a class a caller can catch
#'
#' `integer = TRUE` marks a failure of the whole-unit stage only, after a
#' continuous solution was found.
#' @keywords internal
#' @noRd
.stop_infeasible <- function(message, integer = FALSE) {
  stop(errorCondition(
    message,
    class = c(
      if (integer) "svyplan_error_integer_infeasible",
      "svyplan_error_alloc_infeasible"
    )
  ))
}

#' Internal controls for joint constrained allocation
#' @keywords internal
#' @noRd
.bethel_control <- function(
  tolerance = 1e-6,
  kkt_tolerance = 1e-6,
  optimizer_tolerance = 1e-8,
  max_iterations = 1000L
) {
  check_scalar(tolerance, "tolerance")
  check_scalar(kkt_tolerance, "kkt_tolerance")
  check_scalar(optimizer_tolerance, "optimizer_tolerance")
  if (tolerance <= 0 || kkt_tolerance <= 0 || optimizer_tolerance <= 0) {
    stop("Bethel tolerances must be positive", call. = FALSE)
  }
  if (kkt_tolerance > tolerance) {
    stop(
      "'kkt_tolerance' must not exceed public feasibility 'tolerance'",
      call. = FALSE
    )
  }
  max_iterations <- check_count(max_iterations, "max_iterations")
  list(
    tolerance = tolerance,
    kkt_tolerance = kkt_tolerance,
    optimizer_tolerance = optimizer_tolerance,
    max_iterations = max_iterations
  )
}

#' Columns whose variance terms leave the range doubles carry
#'
#' `terms` holds each stratum's unit variance or variance coefficient. Out of
#' range is a largest term below about 5e-314, where doubles keep fewer than
#' ten digits, above 1e-10 of the largest double, or not finite. A zero
#' column is left to the zero-variance checks.
#' @keywords internal
#' @noRd
.variance_out_of_range <- function(terms) {
  terms <- as.matrix(terms)
  top <- vapply(seq_len(ncol(terms)), function(j) max(abs(terms[, j]), 0), 0)
  !is.finite(top) |
    (top > 0 & (top < 2^-1074 * 1e10 | top > .Machine$double.xmax * 1e-10))
}

#' Refuse an objective that no free stratum moves
#'
#' Its value is the same at every allocation, so the budget has nothing to
#' minimize. A take-all stratum keeps its coefficients with equal bounds, and
#' a stratum fixed by its bounds is folded into the constant part.
#' @keywords internal
#' @noRd
.refuse_unmoved_objective <- function(problem) {
  obj <- problem$objective
  free <- problem$lower < problem$upper
  if (any(obj$A[free, , drop = FALSE] > 0)) {
    return(invisible(NULL))
  }
  fixed <- problem$stratum_ids[!free & rowSums(obj$A) > 0]
  stop(
    sprintf(
      "the objective does not change with the allocation: every stratum where %s varies has a fixed count (take_all, or min_n_stratum equal to max_n_stratum)%s. Name an objective the budget can move, or leave out 'objective' to size to the targets alone",
      paste0("'", obj$component, "'", collapse = ", "),
      if (length(fixed)) {
        paste0(", here ", paste0("'", fixed, "'", collapse = ", "))
      } else {
        ""
      }
    ),
    call. = FALSE
  )
}

#' Objective components whose relative variances leave 1e-150 to 1e150
#'
#' A relative variance that far out means a mean negligible against its sd,
#' or the reverse, whatever the unit. The solvers form products of two such
#' values, which stay in the double range inside these limits. The check
#' reads the raw coefficients `terms` and the totals before any division or
#' priority weight, as `sqrt(max |term|) / |total|` against `1e-75` to
#' `1e75`, so an underflowed relative variance cannot pass as zero.
#' @keywords internal
#' @noRd
.refuse_relative_range <- function(terms, total, labels) {
  terms <- as.matrix(terms)
  top <- vapply(seq_len(ncol(terms)), function(j) max(abs(terms[, j]), 0), 0)
  root <- sqrt(top) / abs(total)
  out <- top > 0 & !(root >= 1e-75 & root <= 1e75)
  if (any(out)) {
    stop(
      sprintf(
        paste(
          "objective components have relative variances outside",
          "1e-150 to 1e150, from a mean negligible against its",
          "sd or the reverse: %s"
        ),
        paste(labels[out], collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

#' Refuse constraints or objective components out of the double range
#' @keywords internal
#' @noRd
.refuse_variance_range <- function(out, labels, what) {
  if (any(out)) {
    stop(
      sprintf(
        paste(
          "%s have variances outside the range of double",
          "precision, so express their measures in another",
          "unit: %s"
        ),
        what,
        paste(labels[out], collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

#' Each column of a variance divided by its total twice
#'
#' Equal to `v / total^2` but never forms the square, which leaves the double
#' range for totals near 1e-155 or 1e155.
#' @keywords internal
#' @noRd
.relative_to <- function(v, total) {
  if (is.matrix(v)) {
    return(sweep(sweep(v, 2L, total, "/"), 2L, total, "/"))
  }
  v / total / total
}

#' Validate a canonical Bethel problem
#' @keywords internal
#' @noRd
.new_bethel_problem <- function(
  A,
  B,
  bound,
  cost,
  lower,
  upper,
  stratum_ids,
  constraint_ids,
  constraint_meta = NULL,
  total = NULL,
  domain_N = NULL,
  frame = NULL,
  measures = NULL,
  targets = NULL,
  alpha = NULL,
  df = NULL,
  q_target = NULL,
  variance_model = "one_stage_wald"
) {
  # Zero columns are allowed: a budget-objective problem may carry no hard
  # precision targets at all.
  if (
    !is.matrix(A) ||
      !is.numeric(A) ||
      nrow(A) == 0L ||
      anyNA(A) ||
      any(!is.finite(A)) ||
      any(A < 0)
  ) {
    stop(
      "'A' must be a finite non-negative numeric matrix with one row per stratum",
      call. = FALSE
    )
  }
  H <- nrow(A)
  K <- ncol(A)
  numeric_K <- function(x) {
    is.numeric(x) && length(x) == K && !anyNA(x) && all(is.finite(x))
  }
  numeric_H <- function(x) {
    is.numeric(x) && length(x) == H && !anyNA(x) && all(is.finite(x))
  }
  if (!numeric_K(B)) {
    stop("'B' must be a finite numeric vector", call. = FALSE)
  }
  if (!numeric_K(bound) || any(bound <= 0)) {
    stop("'bound' must contain positive finite values", call. = FALSE)
  }
  if (!numeric_H(cost) || any(cost <= 0)) {
    stop("'cost' must contain positive finite values", call. = FALSE)
  }
  if (
    !numeric_H(lower) ||
      !numeric_H(upper) ||
      any(lower <= 0) ||
      any(upper < lower)
  ) {
    stop(
      "allocation bounds must be finite, positive, and ordered",
      call. = FALSE
    )
  }
  if (
    !is.character(stratum_ids) ||
      length(stratum_ids) != H ||
      anyNA(stratum_ids) ||
      any(!nzchar(stratum_ids)) ||
      anyDuplicated(stratum_ids)
  ) {
    stop("'stratum_ids' must contain unique non-empty values", call. = FALSE)
  }
  if (
    !is.character(constraint_ids) ||
      length(constraint_ids) != K ||
      anyNA(constraint_ids) ||
      any(!nzchar(constraint_ids)) ||
      anyDuplicated(constraint_ids)
  ) {
    stop("'constraint_ids' must contain unique non-empty values", call. = FALSE)
  }
  if (any(colSums(A) <= 0)) {
    stop(
      "every precision constraint must have a positive coefficient",
      call. = FALSE
    )
  }
  lower_int <- ceiling(lower - 1e-9)
  upper_int <- floor(upper + 1e-9)
  if (any(lower_int > upper_int)) {
    bad <- stratum_ids[lower_int > upper_int]
    .stop_infeasible(
      sprintf(
        "no integer allocation satisfies the bounds for stratum: %s",
        paste(bad, collapse = ", ")
      )
    )
  }
  structure(
    list(
      A = A,
      B = as.numeric(B),
      bound = as.numeric(bound),
      cost = as.numeric(cost),
      lower = as.numeric(lower),
      upper = as.numeric(upper),
      lower_int = lower_int,
      upper_int = upper_int,
      stratum_ids = stratum_ids,
      constraint_ids = constraint_ids,
      constraint_meta = constraint_meta,
      total = total,
      domain_N = domain_N,
      frame = frame,
      measures = measures,
      targets = targets,
      alpha = alpha,
      df = df,
      q_target = q_target,
      variance_model = variance_model
    ),
    class = c("svyplan_bethel_problem", "list")
  )
}

#' Evaluate canonical reciprocal constraints
#' @keywords internal
#' @noRd
.bethel_constraint_value <- function(A, allocation) {
  drop(crossprod(A, 1 / allocation))
}

#' Initialize non-negative dual multipliers from single constraints
#' @keywords internal
#' @noRd
.bethel_initial_lambda <- function(A, cost, lower, upper, tolerance = 1e-8) {
  K <- ncol(A)
  out <- numeric(K)
  for (k in seq_len(K)) {
    ak <- A[, k]
    residual <- function(lambda) {
      w <- ak * lambda
      n <- pmin(pmax(sqrt(w / cost), lower), upper)
      sum(ak / n) - 1
    }
    if (residual(0) <= tolerance) {
      next
    }
    hi <- 1
    for (i in seq_len(100L)) {
      if (residual(hi) <= 0) {
        break
      }
      hi <- hi * 10
    }
    if (!is.finite(hi) || residual(hi) > 0) {
      out[k] <- hi
    } else {
      out[k] <- uniroot(residual, c(0, hi), tol = tolerance)$root
    }
  }
  out / max(1L, K)
}

#' Compute normalized KKT diagnostics for a Bethel solution
#'
#' With `floors`, each floor's multiplier `mu` lowers the linear cost of
#' its level, and its shortfall, scaled by the floor, joins the primal
#' residual.
#' @keywords internal
#' @noRd
.bethel_kkt <- function(
  A,
  cost,
  lower,
  upper,
  allocation,
  lambda,
  floors = NULL,
  mu = numeric(0)
) {
  constraint_residual <- .bethel_constraint_value(A, allocation) - 1
  w <- drop(A %*% lambda)
  shift <- if (is.null(floors)) 0 else drop(floors$membership %*% mu)
  floor_residual <- if (is.null(floors)) {
    numeric(0)
  } else {
    (floors$spec$min_n - drop(crossprod(floors$membership, allocation))) /
      pmax(1, floors$spec$min_n)
  }
  derivative <- cost - shift - w / allocation^2
  scale <- max(1, max(abs(cost)))
  tol_bound <- 1e-7 * pmax(1, abs(allocation))
  fixed <- abs(upper - lower) <= tol_bound
  on_lower <- !fixed & abs(allocation - lower) <= tol_bound
  on_upper <- !fixed & abs(allocation - upper) <= tol_bound
  interior <- !(fixed | on_lower | on_upper)
  stationarity <- numeric(length(allocation))
  stationarity[on_lower] <- pmin(derivative[on_lower], 0)
  stationarity[on_upper] <- pmax(derivative[on_upper], 0)
  stationarity[interior] <- derivative[interior]
  projected <- lambda - pmax(0, lambda + constraint_residual)
  floor_gap <- if (is.null(floors)) {
    0
  } else {
    sum(
      mu *
        (drop(crossprod(floors$membership, allocation)) -
          floors$spec$min_n)
    )
  }
  dual_value <- sum(cost * allocation + w / allocation) -
    sum(lambda) -
    floor_gap
  primal_value <- sum(cost * allocation)
  list(
    primal_residual = max(c(0, constraint_residual, floor_residual)),
    projected_dual_residual = max(abs(projected)),
    stationarity_residual = max(abs(stationarity)) / scale,
    complementarity_residual = max(
      abs(lambda * constraint_residual) / pmax(1, abs(lambda)),
      abs(mu * floor_residual) / pmax(1, abs(mu))
    ),
    relative_duality_gap = abs(primal_value - dual_value) /
      max(1, abs(primal_value)),
    constraint_residual = constraint_residual,
    active_precision = which(abs(constraint_residual) <= 1e-6),
    active_lower = which(abs(allocation - lower) <= tol_bound),
    active_upper = which(abs(allocation - upper) <= tol_bound),
    dual_value = dual_value
  )
}

#' Solve a bounded fixed-coefficient Bethel allocation problem
#'
#' `accept` is each constraint's slack on the canonical scale, by default
#' the feasibility tolerance. Callers holding the public metric pass
#' `.bethel_canonical_tolerance()`, so the gate admits exactly what final
#' validation accepts.
#' @keywords internal
#' @noRd
.bethel_solve <- function(
  A,
  bound,
  cost,
  lower,
  upper,
  control = .bethel_control(),
  constraint_ids = colnames(A) %||% as.character(seq_len(ncol(A))),
  accept = control$tolerance,
  floors = NULL
) {
  if (
    !is.matrix(A) ||
      !is.numeric(A) ||
      nrow(A) == 0L ||
      ncol(A) == 0L ||
      anyNA(A) ||
      any(!is.finite(A)) ||
      any(A < 0)
  ) {
    stop(
      "'A' must be a non-empty finite non-negative numeric matrix",
      call. = FALSE
    )
  }
  H <- nrow(A)
  K <- ncol(A)
  if (
    !is.numeric(bound) ||
      length(bound) != K ||
      anyNA(bound) ||
      any(!is.finite(bound)) ||
      any(bound <= 0)
  ) {
    stop(
      "'bound' must contain one positive finite value per constraint",
      call. = FALSE
    )
  }
  for (z in list(cost = cost, lower = lower, upper = upper)) {
    if (!is.numeric(z) || length(z) != H || anyNA(z) || any(!is.finite(z))) {
      stop(
        "cost and bounds must be finite vectors with nrow(A) values",
        call. = FALSE
      )
    }
  }
  if (any(cost <= 0) || any(lower <= 0) || any(upper < lower)) {
    stop("cost and bounds must be positive and ordered", call. = FALSE)
  }
  if (length(constraint_ids) != K) {
    stop("'constraint_ids' must have length ncol(A)", call. = FALSE)
  }
  tolerance <- control$tolerance
  at_upper <- .bethel_constraint_value(A, upper) / bound
  infeasible <- which(at_upper > 1 + rep_len(accept, length(at_upper)))
  if (length(infeasible) > 0L) {
    return(list(
      allocation = NULL,
      classification = "infeasible",
      converged = FALSE,
      infeasible = constraint_ids[infeasible],
      message = "precision targets are unattainable at the upper allocation",
      feasibility_tolerance = control$tolerance,
      kkt_tolerance = control$kkt_tolerance
    ))
  }
  # A target the gate admits within tolerance of its value at the upper
  # allocation is met there, so the bound becomes that value.
  bound <- pmax(bound, .bethel_constraint_value(A, upper))

  cost_scale <- stats::median(cost)
  As <- sweep(A, 2L, bound, "/")
  cs <- cost / cost_scale
  ## A target met only at the upper allocation holds its strata there. It is
  ## then a constant with no finite multiplier, so it leaves the dual.
  tight <- at_upper >= 1 - 1e-13
  if (any(tight)) {
    held <- rowSums(A[, tight, drop = FALSE] > 0) > 0
    lower[held] <- upper[held]
    As[, tight] <- 0
  }
  ## L-BFGS-B can step a rounding error below its zero bound, hence the clamp.
  ## Floors are met inside the stratum minimum, so the dual reads lambda alone.
  inner <- function(lambda) {
    w <- drop(As %*% pmin(pmax(lambda, 0), .Machine$double.xmax))
    if (is.null(floors)) {
      return(list(x = pmin(pmax(sqrt(w / cs), lower), upper), mu = numeric(0)))
    }
    .bethel_floor_min(cs, w, lower, upper, floors, tie = rowSums(As))
  }
  allocation_for <- function(lambda) inner(lambda)$x
  cheapest <- inner(numeric(K))
  lower_value <- .bethel_constraint_value(As, cheapest$x)
  if (all(lower_value <= 1 + rep_len(accept, length(lower_value)))) {
    lambda <- numeric(K)
    kkt <- .bethel_kkt(
      As,
      cs,
      lower,
      upper,
      cheapest$x,
      lambda,
      floors,
      cheapest$mu
    )
    lambda[tight] <- NA_real_
    return(c(
      list(
        allocation = cheapest$x,
        cost = sum(cost * cheapest$x),
        lambda = lambda,
        lambda_cost = lambda,
        lambda_scale = bound,
        floor_multiplier = cost_scale * cheapest$mu,
        iterations = 0L,
        convergence_code = 0L,
        converged = TRUE,
        classification = "optimal",
        message = if (is.null(floors)) {
          "lower allocation satisfies every precision target"
        } else {
          "the cheapest allocation meeting the floors satisfies every precision target"
        },
        cost_scale = cost_scale,
        constraint_scale = bound,
        feasibility_tolerance = control$tolerance,
        kkt_tolerance = control$kkt_tolerance
      ),
      kkt
    ))
  }

  ## A floor can leave the dual linear over a long range, and a line search
  ## that steps past every finite value reads as the worst one.
  objective <- function(lambda) {
    lambda <- pmin(pmax(lambda, 0), .Machine$double.xmax)
    n <- allocation_for(lambda)
    w <- drop(As %*% lambda)
    v <- -(sum(cs * n + w / n) - sum(lambda))
    if (is.finite(v)) v else .Machine$double.xmax
  }
  gradient <- function(lambda) {
    n <- allocation_for(lambda)
    -(drop(crossprod(As, 1 / n)) - 1)
  }
  lambda0 <- .bethel_initial_lambda(
    As,
    cs,
    lower,
    upper,
    tolerance = control$optimizer_tolerance
  )
  opt <- stats::optim(
    lambda0,
    objective,
    gradient,
    method = "L-BFGS-B",
    lower = rep(0, K),
    control = list(
      maxit = control$max_iterations,
      factr = 1e2,
      pgtol = min(control$optimizer_tolerance, control$kkt_tolerance / 10)
    )
  )
  certify <- function(opt) {
    at <- inner(opt$par)
    allocation <- at$x
    kkt <- .bethel_kkt(As, cs, lower, upper, allocation, opt$par, floors, at$mu)
    checks <- unlist(kkt[c(
      "primal_residual",
      "projected_dual_residual",
      "stationarity_residual",
      "complementarity_residual",
      "relative_duality_gap"
    )])
    # KKT certification decides convergence. L-BFGS-B can report an abnormal
    # stop on the flat dual face at a pair that meets every condition.
    list(
      allocation = allocation,
      kkt = kkt,
      mu = at$mu,
      converged = all(checks <= control$kkt_tolerance)
    )
  }
  state <- certify(opt)
  ## A large multiplier can keep the duality gap above tolerance. Rerun with a
  ## smaller gradient tolerance, cold, because a warm start stops at once.
  if (!state$converged && max(opt$par) > 1) {
    again <- stats::optim(
      lambda0,
      objective,
      gradient,
      method = "L-BFGS-B",
      lower = rep(0, K),
      control = list(
        maxit = control$max_iterations,
        factr = 1e2,
        pgtol = min(control$optimizer_tolerance, control$kkt_tolerance / 10) /
          max(opt$par)
      )
    )
    retry <- certify(again)
    if (retry$converged) {
      again$counts <- opt$counts + again$counts
      opt <- again
      state <- retry
    }
  }
  allocation <- state$allocation
  kkt <- state$kkt
  converged <- state$converged
  lambda_original <- cost_scale * opt$par / bound
  normalized_columns <- as.data.frame(t(As), optional = TRUE)
  duplicate_multiplier <- tight |
    duplicated(normalized_columns) |
    duplicated(normalized_columns, fromLast = TRUE)
  # Exact duplicate normalized constraints identify only their combined
  # multiplier. Do not expose an arbitrary per-row split as sensitivity.
  lambda_original[duplicate_multiplier] <- NA_real_
  lambda_cost <- cost_scale * opt$par
  lambda_cost[duplicate_multiplier] <- NA_real_
  c(
    list(
      allocation = allocation,
      cost = sum(cost * allocation),
      lambda = lambda_original,
      lambda_cost = lambda_cost,
      lambda_scale = bound,
      floor_multiplier = cost_scale * state$mu,
      multiplier_identifiable = !duplicate_multiplier,
      lambda_scaled = opt$par,
      iterations = unname(opt$counts[["function"]]),
      convergence_code = opt$convergence,
      converged = converged,
      classification = if (converged) "optimal" else "failed",
      message = opt$message %||%
        if (converged) {
          "converged"
        } else {
          "KKT certification failed"
        },
      cost_scale = cost_scale,
      constraint_scale = bound,
      feasibility_tolerance = control$tolerance,
      kkt_tolerance = control$kkt_tolerance
    ),
    kkt
  )
}

#' Collision-free key for generalized allocation joins
#' @keywords internal
#' @noRd
.bethel_key <- function(...) .collision_free_key(...)

#' Validate the fixed-take stage contract and create decision-unit inputs
#' @keywords internal
#' @noRd
.bethel_stage_spec <- function(
  frame,
  measures,
  unit_cost,
  N,
  max_weight,
  take_all,
  min_n_stratum,
  max_n_stratum = NULL,
  min_weight = NULL
) {
  frame_names <- names(frame)
  measure_names <- if (is.data.frame(measures)) {
    names(measures)[vapply(
      measures,
      function(x) any(!is.na(x)),
      logical(1L)
    )]
  } else {
    character(0)
  }
  all_names <- union(frame_names, measure_names)

  if ("n_1" %in% all_names) {
    stop(
      "'n_1' is the free decision in generalized fixed-take allocation and must not be supplied",
      call. = FALSE
    )
  }

  frame_only_pat <- "^(take|cost|N)_[0-9]+$"
  misplaced <- grep(frame_only_pat, measure_names, value = TRUE)
  if (length(misplaced) > 0L) {
    stop(
      sprintf(
        "stage frame column(s) must be supplied in 'frame', not 'measures': %s",
        paste(sQuote(misplaced), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # Detect maximum implied stage count from all numbered stage columns
  stage_hits <- integer(0)
  take_cols <- grep("^take_[0-9]+$", all_names, value = TRUE)
  if (length(take_cols) > 0L) {
    idx <- as.integer(sub("^take_", "", take_cols))
    if (any(idx < 2L)) {
      stop("stage take columns start at 'take_2'", call. = FALSE)
    }
    stage_hits <- c(stage_hits, idx)
  }
  cost_cols_all <- grep("^cost_[0-9]+$", all_names, value = TRUE)
  if (length(cost_cols_all) > 0L) {
    idx <- as.integer(sub("^cost_", "", cost_cols_all))
    if (any(idx < 1L)) {
      stop("stage cost columns start at 'cost_1'", call. = FALSE)
    }
    stage_hits <- c(stage_hits, idx)
  }
  sub_cols <- grep("^(N|icc|var_ratio)_[0-9]+$", all_names, value = TRUE)
  if (length(sub_cols) > 0L) {
    idx <- as.integer(sub("^(N|icc|var_ratio)_", "", sub_cols))
    if (any(idx < 1L)) {
      stop("stage parameter columns start at index 1", call. = FALSE)
    }
    stage_hits <- c(stage_hits, idx + 1L)
  }

  if (length(stage_hits) == 0L) {
    bounds <- .alloc_bounds(
      N,
      max_weight,
      take_all,
      min_n_stratum,
      max_n_stratum = max_n_stratum,
      stratum = frame$stratum,
      min_weight = min_weight
    )
    return(list(
      stages = 1L,
      take = rep(1, length(N)),
      cost = NULL,
      lower = bounds$m_h,
      upper = bounds$M_h,
      variance_model = "one_stage_wald"
    ))
  }
  if (!is.null(max_n_stratum) && any(!is.na(max_n_stratum))) {
    stop("'max_n_stratum' applies to element frames only", call. = FALSE)
  }
  .refuse_min_weight(frame)

  stages <- max(2L, max(stage_hits))
  N_cols <- paste0("N_", seq_len(stages - 1L))
  take_req <- paste0("take_", 2L:stages)
  cost_req <- paste0("cost_", seq_len(stages))
  required <- c(N_cols, take_req, cost_req)
  missing <- setdiff(required, frame_names)
  if (length(missing) > 0L) {
    stop(
      sprintf(
        "fixed-take %d-stage allocation frame must contain: %s",
        stages,
        paste(sQuote(missing), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if ("unit_cost" %in% frame_names || !is.null(unit_cost)) {
    stop(
      "fixed-take multistage allocation uses stage costs; do not supply 'unit_cost'",
      call. = FALSE
    )
  }
  if (any(take_all)) {
    stop(
      "'take_all' is not supported for fixed-take multistage allocation because taking every PSU does not imply an ultimate-unit census",
      call. = FALSE
    )
  }

  whole_positive <- function(x, name) {
    if (
      !is.numeric(x) ||
        anyNA(x) ||
        any(!is.finite(x)) ||
        any(x < 1) ||
        any(abs(x - round(x)) > 1e-8)
    ) {
      stop(
        sprintf("'%s' must contain positive whole numbers", name),
        call. = FALSE
      )
    }
    as.numeric(round(x))
  }
  positive <- function(x, name) {
    if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) || any(x <= 0)) {
      stop(
        sprintf("'%s' must contain positive finite values", name),
        call. = FALSE
      )
    }
    as.numeric(x)
  }

  H <- length(N)
  N_stages <- matrix(0, nrow = H, ncol = stages - 1L)
  for (s in seq_len(stages - 1L)) {
    N_stages[, s] <- whole_positive(frame[[N_cols[s]]], N_cols[s])
    if (s == 1L && any(N_stages[, 1L] > N + 1e-8)) {
      stop(
        "'N_1' must not exceed the ultimate-unit population 'N'",
        call. = FALSE
      )
    }
    if (
      s > 1L &&
        (any(N_stages[, s] < N_stages[, s - 1L]) ||
          any(N_stages[, s] > N + 1e-8))
    ) {
      stop(
        sprintf("'N_%d' must lie between 'N_%d' and 'N'", s, s - 1L),
        call. = FALSE
      )
    }
  }
  colnames(N_stages) <- N_cols

  takes <- matrix(0, nrow = H, ncol = stages - 1L)
  for (s in 2L:stages) {
    takes[, s - 1L] <- whole_positive(
      frame[[take_req[s - 1L]]],
      take_req[s - 1L]
    )
  }
  colnames(takes) <- take_req

  costs <- matrix(0, nrow = H, ncol = stages)
  for (s in seq_len(stages)) {
    costs[, s] <- positive(frame[[cost_req[s]]], cost_req[s])
  }
  colnames(costs) <- cost_req

  take <- apply(takes, 1L, prod)
  upper <- N_stages[, 1L]
  cum_take <- rep(1, H)
  for (s in 2L:stages) {
    cum_take <- cum_take * takes[, s - 1L]
    cap_s <- if (s < stages) N_stages[, s] / cum_take else N / cum_take
    upper <- pmin(upper, cap_s)
  }
  cost <- costs[, 1L]
  cum_take <- rep(1, H)
  for (s in 2L:stages) {
    cum_take <- cum_take * takes[, s - 1L]
    cost <- cost + costs[, s] * cum_take
  }

  vmodel <- switch(
    as.character(stages),
    "2" = "two_stage_fixed_take_wald",
    "3" = "three_stage_fixed_take_wald",
    sprintf("%d_stage_fixed_take_wald", stages)
  )
  out <- list(
    stages = stages,
    take = take,
    N_stages = N_stages,
    takes = takes,
    costs = costs,
    cost = cost,
    upper = upper,
    variance_model = vmodel
  )
  if (any(floor(upper + 1e-9) < 1)) {
    .stop_infeasible("fixed takes exceed the available stage populations")
  }
  ultimate_bounds <- .alloc_bounds(
    N,
    max_weight,
    rep(FALSE, length(N)),
    min_n_stratum,
    room = floor(upper + 1e-9) * take
  )
  out$lower <- pmax(1, ultimate_bounds$m_h / take)
  if (any(out$lower > out$upper + 1e-8)) {
    .stop_infeasible(
      "constraints are infeasible after converting ultimate-unit bounds to whole-PSU bounds"
    )
  }
  out
}

#' The rates a joint fit used, one row per stratum and indicator it reads
#'
#' Built from the vectors the problem builder resolved. The builder has
#' already kept only the measure rows its targets and objective require.
#' @keywords internal
#' @noRd
.joint_rates_table <- function(
  measures,
  m_stratum,
  resp,
  scope,
  stage_rates = NULL
) {
  out <- data.frame(
    stratum = m_stratum,
    name = as.character(measures$name),
    stringsAsFactors = FALSE
  )
  for (s in seq_len(if (is.null(stage_rates)) 0L else ncol(stage_rates))) {
    out[[paste0("resp_rate_", s)]] <- as.numeric(stage_rates[, s])
  }
  out$resp_rate <- as.numeric(resp)
  out$eligibility_rate <- as.numeric(scope)
  out
}

#' The rates a classic allocation used, one row per stratum
#' @keywords internal
#' @noRd
.alloc_rates_table <- function(prep) {
  out <- data.frame(stratum = prep$stratum, stringsAsFactors = FALSE)
  S <- prep$stages %||% 1L
  for (s in seq_len(S - 1L)) {
    out[[paste0("resp_rate_", s)]] <- as.numeric(prep$stage_resp_mat[, s])
  }
  out$resp_rate <- as.numeric(prep$resp_given_h)
  out$eligibility_rate <- as.numeric(prep$eligibility_h)
  out
}

#' A measure row's design effect or response rate
#'
#' Resolved as the stage parameters are, the measure row first, then the
#' stratum's `frame` column, then the scalar argument.
#' @keywords internal
#' @noRd
.joint_row_value <- function(name, measures, frame, scalar) {
  rule <- if (name %in% c("deff", "eligible_per_unit")) {
    list(ok = function(v) is.finite(v) & v > 0, text = "positive finite values")
  } else {
    list(
      ok = function(v) is.finite(v) & v > 0 & v <= 1,
      text = "values in (0, 1]"
    )
  }
  value <- if (name %in% names(measures)) {
    measures[[name]]
  } else {
    rep(NA_real_, nrow(measures))
  }
  if (!is.numeric(value) || any(!is.na(value) & !rule$ok(value))) {
    stop(
      sprintf("'measures$%s' must contain %s or NA", name, rule$text),
      call. = FALSE
    )
  }
  if (name %in% names(frame)) {
    stratum <- as.character(frame[["stratum"]] %||% seq_len(nrow(frame)))
    fallback <- frame[[name]]
    if (!is.numeric(fallback)) {
      stop(sprintf("'frame$%s' must be numeric", name), call. = FALSE)
    }
    fallback <- fallback[match(as.character(measures$stratum), stratum)]
    used <- is.na(value) & !is.na(fallback)
    if (any(!rule$ok(fallback[used]))) {
      stop(
        sprintf("'frame$%s' must contain %s or NA", name, rule$text),
        call. = FALSE
      )
    }
    value[used] <- fallback[used]
  }
  value[is.na(value)] <- scalar
  value
}

#' Normalize an indicator-specific stage parameter
#' @keywords internal
#' @noRd
.bethel_stage_measure <- function(
  name,
  measures,
  frame,
  measure_stratum,
  frame_stratum,
  required = FALSE,
  default = NA_real_,
  interval = NULL,
  positive = FALSE
) {
  nr <- nrow(measures)
  value <- if (name %in% names(measures)) {
    measures[[name]]
  } else {
    rep(NA_real_, nr)
  }
  if (!is.numeric(value)) {
    stop(sprintf("'measures$%s' must be numeric", name), call. = FALSE)
  }
  if (name %in% names(frame)) {
    fallback <- frame[[name]]
    if (!is.numeric(fallback)) {
      stop(sprintf("'frame$%s' must be numeric", name), call. = FALSE)
    }
    fallback <- fallback[match(measure_stratum, frame_stratum)]
    value[is.na(value)] <- fallback[is.na(value)]
  }
  value[is.na(value)] <- default
  if (required && anyNA(value)) {
    stop(
      sprintf(
        "'%s' is required in 'measures' or as a stratum default in 'frame'",
        name
      ),
      call. = FALSE
    )
  }
  bad <- !is.na(value) & !is.finite(value)
  if (!is.null(interval)) {
    bad <- bad |
      (!is.na(value) &
        (value < interval[1L] | value > interval[2L]))
  }
  if (positive) {
    bad <- bad | (!is.na(value) & value <= 0)
  }
  if (any(bad)) {
    rule <- if (!is.null(interval)) {
      sprintf(
        "values in %s%s, %s]",
        if (positive) "(" else "[",
        interval[1L],
        interval[2L]
      )
    } else if (positive) {
      "positive finite values"
    } else {
      "finite values"
    }
    stop(sprintf("'%s' must contain %s", name, rule), call. = FALSE)
  }
  value
}

#' Refuse a stage response rate the design has no stage for
#'
#' Each rate names the stage it acts on, so one naming a stage the design
#' does not have is a statement about a different design rather than a
#' harmless extra. Silently ignoring it would plan the wrong loss.
#' @keywords internal
#' @noRd
.bethel_reject_stage_rate <- function(rates, measures, frame, stages) {
  if (length(rates) == 0L) {
    return(invisible(NULL))
  }
  supplied <- vapply(
    rates,
    function(nm) {
      any(vapply(
        list(measures, frame),
        function(d) {
          is.data.frame(d) && nm %in% names(d) && any(!is.na(d[[nm]]))
        },
        logical(1L)
      ))
    },
    logical(1L)
  )
  if (any(supplied)) {
    stop(
      sprintf(
        "%s names a stage this %d-stage design does not have. Drop it, or add the stage columns that create the stage",
        paste(sQuote(rates[supplied]), collapse = " and "),
        stages
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Resolve frame rows for each indicator-domain requirement
#'
#' Shared by hard precision targets and objective components so that both
#' select frame strata by exactly the same rule.
#' @keywords internal
#' @noRd
.bethel_domain_indices <- function(frame, domain, level, what = "target") {
  H <- nrow(frame)
  K <- length(domain)
  G <- matrix(FALSE, H, K)
  indices <- vector("list", K)
  for (k in seq_len(K)) {
    if (domain[k] == ".overall") {
      idx <- seq_len(H)
    } else {
      if (!domain[k] %in% names(frame)) {
        stop(
          sprintf("domain column '%s' not found in frame", domain[k]),
          call. = FALSE
        )
      }
      frame_level <- frame[[domain[k]]]
      if (anyNA(frame_level)) {
        stop(
          sprintf(
            "domain column '%s' must not contain missing values",
            domain[k]
          ),
          call. = FALSE
        )
      }
      idx <- which(as.character(frame_level) == level[k])
      if (length(idx) == 0L) {
        stop(
          sprintf("%s domain '%s=%s' is empty", what, domain[k], level[k]),
          call. = FALSE
        )
      }
    }
    indices[[k]] <- idx
    G[idx, k] <- TRUE
  }
  list(membership = G, indices = indices)
}

#' Refuse a level on an overall row and a missing level on a domain row
#' @keywords internal
#' @noRd
.bethel_check_levels <- function(domain, level, what) {
  overall <- domain == ".overall"
  if (any(overall & !is.na(level))) {
    stop(
      sprintf("'%s' rows for '.overall' require level = NA", what),
      call. = FALSE
    )
  }
  missing <- !overall & is.na(level)
  if (any(missing)) {
    stop(
      sprintf(
        "'%s$level' is missing for domain %s. Leave out the 'level' column to cover every level of a domain. One table cannot mix that form with named levels, so name every level in such a table",
        what,
        paste(sQuote(unique(domain[missing])), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Stop on an empty `domain`, with the value for the whole population
#' @keywords internal
#' @noRd
.stop_empty_domain <- function(what, tbl) {
  stop(
    sprintf(
      "'%s$domain' must contain non-empty values. For the whole population, use \".overall\"%s",
      what,
      if ("level" %in% names(tbl)) " with level = NA" else ""
    ),
    call. = FALSE
  )
}

#' Expand rows naming a domain but no level to every level of that domain
#' @keywords internal
#' @noRd
.bethel_every_level <- function(frame, tbl, what, id_col) {
  if (!"domain" %in% names(tbl) || "level" %in% names(tbl)) {
    return(tbl)
  }
  domain <- as.character(tbl[["domain"]])
  if (anyNA(domain) || any(!nzchar(domain))) {
    .stop_empty_domain(what, tbl)
  }
  levels_of <- lapply(domain, function(d) {
    if (d == ".overall") {
      return(NA_character_)
    }
    if (!d %in% names(frame)) {
      stop(sprintf("domain column '%s' not found in frame", d), call. = FALSE)
    }
    frame_level <- frame[[d]]
    if (anyNA(frame_level)) {
      stop(
        sprintf("domain column '%s' must not contain missing values", d),
        call. = FALSE
      )
    }
    unique(as.character(frame_level))
  })
  times <- lengths(levels_of)
  if (id_col %in% names(tbl) && any(times > 1L)) {
    stop(
      sprintf(
        "'%s$%s' labels one row, and a row without a level stands for every level of its domain. Drop '%s', or write the levels out in full",
        what,
        id_col,
        id_col
      ),
      call. = FALSE
    )
  }
  out <- tbl[rep(seq_len(nrow(tbl)), times), , drop = FALSE]
  out$level <- unlist(levels_of, use.names = FALSE)
  rownames(out) <- NULL
  keep <- setdiff(names(out), "level")
  out[, append(keep, "level", after = match("domain", keep)), drop = FALSE]
}

#' Normalize objective components and their frame-domain membership
#'
#' Accepts a character vector of indicator names (overall domain, equal
#' priority) or a long data frame using the same name/domain/level identifiers
#' as `targets` plus a non-negative `priority`.
#' @keywords internal
#' @noRd
.bethel_objective_spec <- function(frame, objective) {
  if (is.character(objective) || is.factor(objective)) {
    objective <- data.frame(
      name = as.character(objective),
      domain = ".overall",
      level = NA_character_,
      priority = 1,
      stringsAsFactors = FALSE
    )
  }
  if (
    !is.data.frame(objective) ||
      nrow(objective) == 0L ||
      !"name" %in% names(objective)
  ) {
    stop(
      "'objective' must be a character vector of indicator names or a non-empty data frame with a 'name' column",
      call. = FALSE
    )
  }
  objective <- .bethel_every_level(frame, objective, "objective", "component")
  o_name <- as.character(objective$name)
  if (anyNA(o_name) || any(!nzchar(o_name))) {
    stop("'objective$name' must contain non-empty values", call. = FALSE)
  }
  if ("weight" %in% names(objective) && !"priority" %in% names(objective)) {
    stop(
      "objective components are prioritized with 'priority'; 'weight' denotes the sampling weight N / n",
      call. = FALSE
    )
  }
  if (any(c("cv", "moe", "rmoe") %in% names(objective))) {
    stop(
      "objective components are always minimized in relative-variance units; put 'cv', 'moe', or 'rmoe' requirements in 'targets'",
      call. = FALSE
    )
  }
  has_domain <- "domain" %in% names(objective)
  has_level <- "level" %in% names(objective)
  if (has_level && !has_domain) {
    stop("'objective$level' requires a 'domain' column", call. = FALSE)
  }
  if (!has_domain) {
    domain <- rep(".overall", nrow(objective))
    level <- rep(NA_character_, nrow(objective))
  } else {
    domain <- as.character(objective$domain)
    level <- as.character(objective$level)
    if (anyNA(domain) || any(!nzchar(domain))) {
      .stop_empty_domain("objective", objective)
    }
    .bethel_check_levels(domain, level, "objective")
  }
  priority <- if ("priority" %in% names(objective)) {
    objective$priority
  } else {
    rep(1, nrow(objective))
  }
  if (
    !is.numeric(priority) ||
      anyNA(priority) ||
      any(!is.finite(priority)) ||
      any(priority < 0)
  ) {
    stop(
      "'objective$priority' must contain non-negative finite values",
      call. = FALSE
    )
  }
  if (sum(priority) <= 0) {
    stop("at least one objective 'priority' must be positive", call. = FALSE)
  }
  component_key <- .bethel_key(
    o_name,
    domain,
    ifelse(is.na(level), "<overall>", level)
  )
  if (anyDuplicated(component_key)) {
    stop(
      "duplicate indicator-domain objective components are not allowed",
      call. = FALSE
    )
  }
  if ("component" %in% names(objective)) {
    component <- as.character(objective$component)
    if (
      anyNA(component) || any(!nzchar(component)) || anyDuplicated(component)
    ) {
      stop(
        "'objective$component' must contain unique non-empty values",
        call. = FALSE
      )
    }
  } else {
    component <- paste0(
      o_name,
      "@",
      ifelse(domain == ".overall", ".overall", paste0(domain, "=", level))
    )
    if (anyDuplicated(component)) {
      stop(
        "generated objective component identifiers collide; supply 'component'",
        call. = FALSE
      )
    }
  }
  geometry <- .bethel_domain_indices(
    frame,
    domain,
    level,
    what = "objective component"
  )
  objective$component <- component
  objective$domain <- domain
  objective$level <- level
  objective$priority <- as.numeric(priority)
  list(
    name = o_name,
    domain = domain,
    level = level,
    priority = as.numeric(priority),
    component = component,
    membership = geometry$membership,
    indices = geometry$indices,
    objective = objective
  )
}

#' Normalize target rows and their frame-domain membership
#' @keywords internal
#' @noRd
.bethel_target_spec <- function(
  frame,
  targets,
  alpha,
  df = NULL,
  allow_empty = FALSE
) {
  if (
    allow_empty &&
      (is.null(targets) || (is.data.frame(targets) && nrow(targets) == 0L))
  ) {
    return(list(
      name = character(0),
      metric = character(0),
      target = numeric(0),
      domain = character(0),
      level = character(0),
      alpha = numeric(0),
      df = numeric(0),
      constraint = character(0),
      membership = matrix(FALSE, nrow(frame), 0L),
      indices = list(),
      targets = data.frame(
        name = character(0),
        domain = character(0),
        level = character(0),
        cv = numeric(0),
        moe = numeric(0),
        rmoe = numeric(0),
        alpha = numeric(0),
        df = numeric(0),
        constraint = character(0),
        stringsAsFactors = FALSE
      )
    ))
  }
  if (
    !is.data.frame(targets) ||
      nrow(targets) == 0L ||
      !"name" %in% names(targets)
  ) {
    stop(
      "'targets' must be a non-empty data frame with a 'name' column",
      call. = FALSE
    )
  }
  targets <- .bethel_every_level(frame, targets, "targets", "constraint")
  t_name <- as.character(targets$name)
  if (anyNA(t_name) || any(!nzchar(t_name))) {
    stop("'targets$name' must contain non-empty values", call. = FALSE)
  }
  t_cv <- if ("cv" %in% names(targets)) {
    targets$cv
  } else {
    rep(NA_real_, nrow(targets))
  }
  t_moe <- if ("moe" %in% names(targets)) {
    targets$moe
  } else {
    rep(NA_real_, nrow(targets))
  }
  t_rmoe <- if ("rmoe" %in% names(targets)) {
    targets$rmoe
  } else {
    rep(NA_real_, nrow(targets))
  }
  if (!is.numeric(t_cv) || !is.numeric(t_moe) || !is.numeric(t_rmoe)) {
    stop(
      "target 'cv', 'moe', and 'rmoe' columns must be numeric",
      call. = FALSE
    )
  }
  has_cv <- !is.na(t_cv)
  has_moe <- !is.na(t_moe)
  has_rmoe <- !is.na(t_rmoe)
  if (
    any(has_cv + has_moe + has_rmoe != 1L) ||
      any(has_cv & (!is.finite(t_cv) | t_cv <= 0)) ||
      any(has_moe & (!is.finite(t_moe) | t_moe <= 0)) ||
      any(has_rmoe & (!is.finite(t_rmoe) | t_rmoe <= 0))
  ) {
    stop(
      "each target row must specify exactly one positive finite 'cv', 'moe', or 'rmoe'",
      call. = FALSE
    )
  }
  metric <- ifelse(has_cv, "cv", ifelse(has_moe, "moe", "rmoe"))
  target_value <- ifelse(has_cv, t_cv, ifelse(has_moe, t_moe, t_rmoe))
  has_domain <- "domain" %in% names(targets)
  has_level <- "level" %in% names(targets)
  if (has_level && !has_domain) {
    stop("'targets$level' requires a 'domain' column", call. = FALSE)
  }
  if (!has_domain) {
    domain <- rep(".overall", nrow(targets))
    level <- rep(NA_character_, nrow(targets))
  } else {
    domain <- as.character(targets$domain)
    level <- as.character(targets$level)
    if (anyNA(domain) || any(!nzchar(domain))) {
      .stop_empty_domain("targets", targets)
    }
    .bethel_check_levels(domain, level, "targets")
  }
  t_alpha <- if ("alpha" %in% names(targets)) {
    targets$alpha
  } else {
    rep(NA_real_, nrow(targets))
  }
  if (!is.numeric(t_alpha)) {
    stop("'targets$alpha' must be numeric", call. = FALSE)
  }
  # Keep only the caller's per-row values, so a later assessment with another
  # scalar 'alpha' or 'df' reaches the rows that inherited it.
  alpha_row <- as.double(t_alpha)
  t_alpha[is.na(t_alpha)] <- alpha
  if (any(!is.finite(t_alpha) | t_alpha < .alpha_min | t_alpha >= 1)) {
    stop("'targets$alpha' must contain values in [1e-10, 1)", call. = FALSE)
  }
  # A per-target df wins over the scalar argument. Unlike alpha, df has no
  # default, so NA is a real state meaning the normal quantile.
  t_df <- if ("df" %in% names(targets)) {
    targets$df
  } else {
    rep(NA_real_, nrow(targets))
  }
  if (!is.numeric(t_df)) {
    stop("'targets$df' must be numeric", call. = FALSE)
  }
  df_row <- as.double(t_df)
  if (!is.null(df)) {
    t_df[is.na(t_df)] <- as.double(df)
  }
  check_df(t_df[!is.na(t_df)], "targets$df", scalar = FALSE)
  requirement_key <- .bethel_key(
    t_name,
    domain,
    ifelse(is.na(level), "<overall>", level),
    metric
  )
  if (anyDuplicated(requirement_key)) {
    stop(
      "duplicate indicator-domain precision requirements are not allowed",
      call. = FALSE
    )
  }
  if ("constraint" %in% names(targets)) {
    constraint <- as.character(targets$constraint)
    if (
      anyNA(constraint) || any(!nzchar(constraint)) || anyDuplicated(constraint)
    ) {
      stop(
        "'targets$constraint' must contain unique non-empty values",
        call. = FALSE
      )
    }
  } else {
    constraint <- paste0(
      t_name,
      "@",
      ifelse(domain == ".overall", ".overall", paste0(domain, "=", level)),
      ":",
      metric
    )
    if (anyDuplicated(constraint)) {
      stop(
        "generated constraint identifiers collide; supply 'constraint'",
        call. = FALSE
      )
    }
  }

  geometry <- .bethel_domain_indices(frame, domain, level, what = "target")
  targets$constraint <- constraint
  targets$domain <- domain
  targets$level <- level
  targets$alpha <- alpha_row
  targets$df <- df_row
  list(
    name = t_name,
    metric = metric,
    target = target_value,
    domain = domain,
    level = level,
    alpha = t_alpha,
    df = t_df,
    constraint = constraint,
    membership = geometry$membership,
    indices = geometry$indices,
    targets = targets
  )
}

#' Measure rows that the targets and the objective use
#'
#' Shared by the problem builders and by the refusal of an ignored scalar,
#' so that both read the same rows.
#' @keywords internal
#' @noRd
.bethel_required_measures <- function(
  frame,
  measures,
  targets,
  objective,
  alpha,
  df
) {
  stratum <- as.character(frame$stratum)
  .check_measures_keys(measures)
  m_stratum_all <- as.character(measures$stratum)
  m_name_all <- as.character(measures$name)
  if (
    anyNA(m_stratum_all) ||
      any(!nzchar(m_stratum_all)) ||
      anyNA(m_name_all) ||
      any(!nzchar(m_name_all))
  ) {
    stop(
      "measure keys must contain non-missing, non-empty values",
      call. = FALSE
    )
  }
  unknown_strata <- setdiff(unique(m_stratum_all), stratum)
  if (length(unknown_strata) > 0L) {
    stop(
      sprintf(
        "measure strata not found in frame: %s",
        paste(unknown_strata, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  measure_key_all <- .bethel_key(m_stratum_all, m_name_all)
  if (anyDuplicated(measure_key_all)) {
    stop("'measures' must have unique stratum x name rows", call. = FALSE)
  }
  target_spec <- .bethel_target_spec(
    frame,
    targets,
    alpha,
    df,
    allow_empty = !is.null(objective)
  )
  objective_spec <- if (is.null(objective)) {
    NULL
  } else {
    .bethel_objective_spec(frame, objective)
  }
  req_indices <- c(target_spec$indices, objective_spec$indices)
  req_name <- c(target_spec$name, objective_spec$name)
  required_keys <- unique(unlist(
    Map(
      function(idx, name) .bethel_key(stratum[idx], rep(name, length(idx))),
      req_indices,
      req_name
    ),
    use.names = FALSE
  ))
  missing_keys <- setdiff(required_keys, measure_key_all)
  if (length(missing_keys) > 0L) {
    for (k in seq_along(req_indices)) {
      idx <- req_indices[[k]]
      wanted <- .bethel_key(stratum[idx], rep(req_name[k], length(idx)))
      missing <- stratum[idx][!wanted %in% measure_key_all]
      if (length(missing) > 0L) {
        stop(
          sprintf(
            "missing measures for indicator '%s' in strata: %s",
            req_name[k],
            paste(missing, collapse = ", ")
          ),
          call. = FALSE
        )
      }
    }
  }
  list(
    measures = measures[measure_key_all %in% required_keys, , drop = FALSE],
    target_spec = target_spec,
    objective_spec = objective_spec,
    req_indices = req_indices,
    req_name = req_name
  )
}

#' Indicator values of the measure rows of a joint allocation
#'
#' Returns `p`, `mean` and `var` with one value per row, and `has_p`. `N` and
#' `eligible_per_unit` have one value per row too.
#' @keywords internal
#' @noRd
.joint_measure_values <- function(measures, N, eligible_per_unit, fpc) {
  mcol <- function(name) {
    x <- measures[[name]] %||% NA
    if (is.logical(x) && all(is.na(x))) {
      return(rep(NA_real_, nrow(measures)))
    }
    if (!is.numeric(x)) {
      stop("measure statistics must be numeric", call. = FALSE)
    }
    bad <- is.nan(x)
    if (any(bad)) {
      row <- which(bad)[1L]
      stop(
        sprintf(
          "'%s' in 'measures' must be a number or NA, not NaN. Check '%s' in stratum %s",
          name,
          measures$name[row],
          .first_strata(measures$stratum[
            bad & measures$name == measures$name[row]
          ])
        ),
        call. = FALSE
      )
    }
    x
  }
  p <- mcol("p")
  mean_value <- mcol("mean")
  var_value <- mcol("var")
  sd_value <- mcol("sd")
  has_p <- !is.na(p)
  has_mean <- !is.na(mean_value)
  if (any(c("var", "sd") %in% names(measures))) {
    absent <- has_mean & !has_p & is.na(var_value) & is.na(sd_value)
    one_unit <- .one_eligible_unit(N, eligible_per_unit, fpc)
    sd_value[absent & one_unit] <- 0
    absent <- absent & is.na(sd_value)
    if (any(absent)) {
      row <- which(absent)[1L]
      stop(
        sprintf(
          "'measures' must give 'var' or 'sd' with 'mean'. Check '%s' in stratum %s. %s",
          measures$name[row],
          .first_strata(
            measures$stratum[absent & measures$name == measures$name[row]]
          ),
          .missing_spread_hint
        ),
        call. = FALSE
      )
    }
  }
  has_var <- !is.na(var_value)
  has_sd <- !is.na(sd_value)
  valid_prop <- has_p & !has_mean & !has_var & !has_sd
  valid_mean <- !has_p & has_mean & xor(has_var, has_sd)
  if (any(!(valid_prop | valid_mean))) {
    stop(
      "each measure row must specify either 'p', or 'mean' and exactly one of 'var'/'sd'",
      call. = FALSE
    )
  }
  if (any(has_p & (!is.finite(p) | p < 0 | p > 1))) {
    stop("'p' must contain values in [0, 1]", call. = FALSE)
  }
  if (any(has_mean & !is.finite(mean_value))) {
    stop("'mean' must contain finite values", call. = FALSE)
  }
  if (
    any(has_var & (!is.finite(var_value) | var_value < 0)) ||
      any(has_sd & (!is.finite(sd_value) | sd_value < 0))
  ) {
    stop(
      "'var' and 'sd' must contain non-negative finite values",
      call. = FALSE
    )
  }
  list(
    mean = ifelse(has_p, p, mean_value),
    var = ifelse(has_p, p * (1 - p), ifelse(has_var, var_value, sd_value^2)),
    p = p,
    has_p = has_p
  )
}

#' Build a generalized allocation problem
#' @keywords internal
#' @noRd
.build_bethel_problem <- function(
  frame,
  measures,
  targets,
  unit_cost = NULL,
  deff = 1,
  resp_rate = 1,
  eligible_per_unit = 1,
  alpha = 0.05,
  df = NULL,
  min_n_stratum = NULL,
  max_n_stratum = NULL,
  objective = NULL,
  fpc = "unit",
  .finite_prop_var = TRUE,
  eligibility_rate = 1,
  min_n_domain = NULL,
  check_variance = TRUE
) {
  check_deff(deff)
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  check_alpha(alpha)
  if (!is.null(df)) {
    check_df(df)
  }
  min_n_stratum <- .resolve_min_n_stratum(min_n_stratum, frame)
  max_n_stratum <- .resolve_max_n_stratum(max_n_stratum, frame)
  if (!is.data.frame(frame) || nrow(frame) == 0L) {
    stop("'frame' must be a non-empty data frame", call. = FALSE)
  }
  required_frame <- c("stratum", "N")
  missing_frame <- setdiff(required_frame, names(frame))
  if (length(missing_frame) > 0L) {
    stop(
      sprintf(
        "generalized allocation frame must contain: %s",
        paste(sQuote(missing_frame), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  stratum <- as.character(frame$stratum)
  if (anyNA(stratum) || any(!nzchar(stratum)) || anyDuplicated(stratum)) {
    stop("'frame$stratum' must contain unique non-empty values", call. = FALSE)
  }
  N <- frame$N
  if (!is.numeric(N) || anyNA(N) || any(!is.finite(N)) || any(N <= 0)) {
    stop("'N' must contain positive finite values", call. = FALSE)
  }
  if ("cost" %in% names(frame)) {
    stop(
      "the per-stratum cost column is 'unit_cost'; 'cost' is the total field cost",
      call. = FALSE
    )
  }
  weight_bounds <- .check_weight_bounds(frame)
  max_weight <- weight_bounds$max_weight
  take_all <- .check_take_all(frame[["take_all"]], nrow(frame))
  # A frame row has no indicator, so an indicator's value there has nothing
  # to attach to and would be dropped without a word.
  indicator_cols <- intersect(c("p", "mean", "sd", "var"), names(frame))
  if (length(indicator_cols) > 0L) {
    stop(
      sprintf(
        "joint allocation reads indicator values from 'measures', one row per stratum and indicator. Move %s from 'frame' to 'measures'",
        paste(sQuote(indicator_cols), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # Unused indicator-stratum rows may carry incomplete planning information
  # and must not change the mathematical problem.
  required <- .bethel_required_measures(
    frame,
    measures,
    targets,
    objective,
    alpha,
    df
  )
  measures <- required$measures
  target_spec <- required$target_spec
  objective_spec <- required$objective_spec
  req_indices <- required$req_indices
  req_name <- required$req_name
  m_stratum <- as.character(measures$stratum)
  m_name <- as.character(measures$name)
  measure_key <- .bethel_key(m_stratum, m_name)

  stage <- .bethel_stage_spec(
    frame,
    measures,
    unit_cost,
    N,
    max_weight,
    take_all,
    min_n_stratum,
    max_n_stratum = max_n_stratum,
    min_weight = weight_bounds$min_weight
  )
  if (identical(fpc, "stage") && stage$stages > 1L) {
    .check_stage_take_caps(
      stage$takes,
      stage$takes > 0,
      N,
      stage$N_stages,
      stratum,
      hint = .stage_cap_hint
    )
  }

  if (stage$stages > 1L) {
    cost <- stage$cost
  } else if (!is.null(unit_cost)) {
    if (
      !is.numeric(unit_cost) ||
        anyNA(unit_cost) ||
        any(!is.finite(unit_cost)) ||
        any(unit_cost <= 0) ||
        !length(unit_cost) %in% c(1L, nrow(frame))
    ) {
      stop(
        "'unit_cost' must contain one or nrow(frame) positive finite values",
        call. = FALSE
      )
    }
    unit_cost <- .align_stratum_vector(
      unit_cost,
      .frame_stratum_ids(frame),
      "unit_cost"
    )
    cost <- rep_len(unit_cost, nrow(frame))
  } else if ("unit_cost" %in% names(frame)) {
    cost <- frame$unit_cost
    if (
      !is.numeric(cost) ||
        anyNA(cost) ||
        any(!is.finite(cost)) ||
        any(cost <= 0)
    ) {
      stop("'unit_cost' must contain positive finite values", call. = FALSE)
    }
  } else {
    cost <- rep(1, nrow(frame))
  }
  # Each measure row counts its own eligible units, so every variance term
  # below reads N * eligible_per_unit while bounds and weights keep N.
  elig_norm <- .joint_row_value(
    "eligible_per_unit",
    measures,
    frame,
    eligible_per_unit
  )
  row_N <- N[match(m_stratum, stratum)]
  values <- .joint_measure_values(measures, row_N, elig_norm, fpc)
  mean_norm <- values$mean
  var_norm <- values$var
  has_p <- values$has_p
  scope_norm <- .joint_row_value(
    "eligibility_rate",
    measures,
    frame,
    eligibility_rate
  )
  yield_norm <- scope_norm * elig_norm
  if (
    stage$stages == 1L &&
      .finite_prop_var &&
      identical(fpc, "unit") &&
      any(has_p)
  ) {
    one_unit <- .one_eligible_unit(row_N, elig_norm, fpc)[has_p]
    prop_N <- row_N[has_p] * yield_norm[has_p]
    if (any(prop_N <= 1 & !one_unit)) {
      stop(
        sprintf(
          "'%s', the eligible population, must be greater than 1 for element-level proportion measures",
          if (all(scope_norm == 1)) {
            "N * eligible_per_unit"
          } else {
            "N * eligibility_rate * eligible_per_unit"
          }
        ),
        call. = FALSE
      )
    }
    # The element-level FPC consumes population variance with denominator
    # N - 1, as in prec_prop(). Multistage working variances retain p(1-p).
    var_norm[has_p] <- ifelse(
      one_unit,
      0,
      .bernoulli_var(values$p[has_p], prop_N)
    )
  }
  deff_norm <- .joint_row_value("deff", measures, frame, deff)
  resp_norm <- .joint_row_value("resp_rate", measures, frame, resp_rate)
  rr_present <- unique(c(
    grep("^resp_rate_[0-9]+$", names(frame), value = TRUE),
    grep("^resp_rate_[0-9]+$", names(measures), value = TRUE)
  ))
  if (length(rr_present) > 0L) {
    rr_idx <- as.integer(sub("^resp_rate_", "", rr_present))
    bad_rr <- rr_present[rr_idx < 1L | rr_idx >= stage$stages]
    .bethel_reject_stage_rate(bad_rr, measures, frame, stage$stages)
  }
  if (identical(fpc, "stage") && stage$stages < 2L) {
    stop(
      "'fpc = \"stage\"' applies to cluster allocation, where the correction has stages to choose between. An element allocation takes 'fpc = \"unit\"' for the correction 1 - n/N or 'fpc = \"none\"' for no correction. Add the stage columns, or choose one of those",
      call. = FALSE
    )
  }
  S <- stage$stages
  nr_m <- nrow(measures)
  icc_mat <- NULL
  vr_mat <- NULL
  rr_mat <- NULL
  if (S >= 2L) {
    icc_mat <- matrix(0, nrow = nr_m, ncol = S - 1L)
    vr_mat <- matrix(0, nrow = nr_m, ncol = S - 1L)
    rr_mat <- matrix(1, nrow = nr_m, ncol = S - 1L)
    for (s in seq_len(S - 1L)) {
      icc_mat[, s] <- .bethel_stage_measure(
        paste0("icc_", s),
        measures,
        frame,
        m_stratum,
        stratum,
        required = TRUE,
        interval = c(0, 1)
      )
      vr_s <- .bethel_stage_measure(
        paste0("var_ratio_", s),
        measures,
        frame,
        m_stratum,
        stratum,
        default = if (s == 1L) 1 else NA_real_,
        positive = TRUE
      )
      if (s > 1L) {
        implied <- vr_mat[, s - 1L] * (1 - icc_mat[, s - 1L])
        miss <- is.na(vr_s)
        vr_s[miss] <- implied[miss]
      }
      vr_mat[, s] <- vr_s
      rr_mat[, s] <- .bethel_stage_measure(
        paste0("resp_rate_", s),
        measures,
        frame,
        m_stratum,
        stratum,
        default = 1,
        interval = c(0, 1),
        positive = TRUE
      )
    }
  }

  t_name <- target_spec$name
  metric <- target_spec$metric
  target_value <- target_spec$target
  domain <- target_spec$domain
  level <- target_spec$level
  t_alpha <- target_spec$alpha
  t_df <- target_spec$df
  constraint <- target_spec$constraint
  H <- nrow(frame)
  K <- length(t_name)
  J <- length(objective_spec$name)
  R <- K + J
  membership <- cbind(target_spec$membership, objective_spec$membership)
  A_all <- matrix(0, H, R)
  B_all <- numeric(R)
  B_h_all <- matrix(0, H, R)
  variance_upper <- if (S == 1L) N else stage$upper
  V_upper_all <- matrix(0, H, R)
  total_all <- numeric(R)
  domain_N_all <- numeric(R)
  mean_all <- matrix(NA_real_, H, R)
  var_all <- matrix(NA_real_, H, R)
  deff_all <- matrix(NA_real_, H, R)
  resp_all <- matrix(NA_real_, H, R)
  elig_all <- matrix(NA_real_, H, R)
  scope_all <- matrix(NA_real_, H, R)
  for (k in seq_len(R)) {
    idx <- req_indices[[k]]
    wanted <- .bethel_key(stratum[idx], rep(req_name[k], length(idx)))
    mi <- match(wanted, measure_key)
    if (anyNA(mi)) {
      stop("internal error matching required measure rows", call. = FALSE)
    }
    mean_all[idx, k] <- mean_norm[mi]
    var_all[idx, k] <- var_norm[mi]
    deff_all[idx, k] <- deff_norm[mi]
    resp_all[idx, k] <- resp_norm[mi]
    elig_all[idx, k] <- elig_norm[mi]
    scope_all[idx, k] <- scope_norm[mi]
    N_k <- N[idx] * yield_norm[mi]
    resp_k <- resp_norm[mi] * yield_norm[mi]
    variance_factor <- rep(1, length(idx))
    decision_take <- rep(1, length(idx))
    stage_resp <- resp_k
    fpc_factor <- variance_factor
    staged <- identical(fpc, "stage")
    if (S >= 2L) {
      n_idx <- length(idx)
      eff_t <- matrix(0, nrow = n_idx, ncol = S - 1L)
      for (s in 2L:S) {
        r_s <- if (s < S) rr_mat[mi, s] else resp_k
        eff_t[, s - 1L] <- stage$takes[idx, s - 1L] * r_s
        low <- which(eff_t[, s - 1L] < 1 - 1e-9)
        if (length(low)) {
          i <- low[1L]
          .check_expected_take(
            stage$takes[idx[i], s - 1L],
            r_s[i],
            sprintf("take_%d", s),
            if (s < S) {
              sprintf("resp_rate_%d", s)
            } else {
              .rate_product_name(
                resp_norm[mi[i]],
                scope_norm[mi[i]],
                elig_norm[mi[i]]
              )
            },
            sprintf(" in stratum '%s' for '%s'", stratum[idx[i]], req_name[k])
          )
        }
      }
      # Suffix products Q[, s] = prod_{j=s+1}^S eff_t[, j-1], Q[, S] = 1
      Q <- matrix(1, nrow = n_idx, ncol = S)
      for (s in (S - 1L):1L) {
        Q[, s] <- Q[, s + 1L] * eff_t[, s]
      }
      R1 <- vr_mat[mi, 1L] * icc_mat[mi, 1L]
      variance_factor <- R1 * Q[, 1L]
      later <- 0
      for (s in 2L:S) {
        R_s <- if (s < S) {
          vr_mat[mi, s] * icc_mat[mi, s]
        } else {
          vr_mat[mi, S - 1L] * (1 - icc_mat[mi, S - 1L])
        }
        f_s <- if (staged) {
          M_s <- if (s < S) {
            stage$N_stages[idx, s] / stage$N_stages[idx, s - 1L]
          } else {
            N_k / stage$N_stages[idx, S - 1L]
          }
          eff_t[, s - 1L] / M_s
        } else {
          rep(0, n_idx)
        }
        variance_factor <- variance_factor + (1 - f_s) * R_s * Q[, s]
        later <- later + (1 - f_s) * R_s * Q[, s]
      }
      decision_take <- stage$take[idx]
      stage_resp <- apply(rr_mat[mi, , drop = FALSE], 1L, prod) * resp_k
      fpc_factor <- if (staged) {
        R1 * N_k / stage$N_stages[idx, 1L]
      } else {
        variance_factor
      }
    }
    if (identical(fpc, "none")) {
      fpc_factor <- rep(0, length(idx))
    }
    variance_inflated <- var_norm[mi] * variance_factor
    A_all[idx, k] <- N_k^2 *
      variance_inflated *
      deff_norm[mi] /
      (stage_resp * decision_take)
    B_h_all[idx, k] <- -(N_k * var_norm[mi] * fpc_factor * deff_norm[mi])
    B_all[k] <- sum(B_h_all[, k])
    ## Formed from the share the correction leaves, not A / U + B, so a census
    ## reads exactly zero and later stages of a PSU census keep their variance.
    U <- variance_upper[idx]
    remaining <- if (identical(fpc, "none")) {
      variance_factor
    } else if (staged && S >= 2L) {
      R1 *
        Q[, 1L] *
        .fpc_remaining(U, stage$N_stages[idx, 1L], rr_mat[mi, 1L]) +
        later
    } else {
      response <- resp_norm[mi]
      if (S >= 2L) {
        response <- response * apply(rr_mat[mi, , drop = FALSE], 1L, prod)
      }
      variance_factor * .fpc_remaining(U, N[idx] / decision_take, response)
    }
    V_upper_all[idx, k] <- N_k^2 *
      var_norm[mi] *
      remaining *
      deff_norm[mi] /
      (stage_resp * decision_take * U)
    total_all[k] <- sum(N_k * mean_norm[mi])
    domain_N_all[k] <- sum(N_k)
  }
  no_variance <- colSums(A_all) <= 0 & check_variance
  if (any(no_variance[seq_len(K)])) {
    stop(
      sprintf(
        "precision constraints have no positive variance: %s",
        paste(constraint[no_variance[seq_len(K)]], collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if (J > 0L && any(no_variance[K + seq_len(J)])) {
    stop(
      sprintf(
        "objective components have no positive variance: %s",
        paste(
          objective_spec$component[no_variance[K + seq_len(J)]],
          collapse = ", "
        )
      ),
      call. = FALSE
    )
  }
  out_of_range <- .variance_out_of_range(A_all) |
    .variance_out_of_range(replace(var_all, is.na(var_all), 0))
  .refuse_variance_range(
    out_of_range[seq_len(K)],
    constraint,
    "precision constraints"
  )
  if (J > 0L) {
    .refuse_variance_range(
      out_of_range[K + seq_len(J)],
      objective_spec$component,
      "objective components"
    )
  }
  # Measured against the terms that formed the total, never an absolute floor.
  negligible_total <- function(k) {
    in_k <- membership[, k]
    scale_total <- sum(abs(
      N[in_k] * scope_all[in_k, k] * elig_all[in_k, k] * mean_all[in_k, k]
    ))
    abs(total_all[k]) <= sqrt(.Machine$double.eps) * scale_total
  }
  A <- A_all[, seq_len(K), drop = FALSE]
  B <- B_all[seq_len(K)]
  total <- total_all[seq_len(K)]
  domain_N <- domain_N_all[seq_len(K)]
  mean_hk <- mean_all[, seq_len(K), drop = FALSE]
  var_hk <- var_all[, seq_len(K), drop = FALSE]
  deff_hk <- deff_all[, seq_len(K), drop = FALSE]
  resp_hk <- resp_all[, seq_len(K), drop = FALSE]
  elig_hk <- elig_all[, seq_len(K), drop = FALSE]
  scope_hk <- scope_all[, seq_len(K), drop = FALSE]
  G <- membership[, seq_len(K), drop = FALSE]
  Vmax <- numeric(K)
  # The ceiling and its reported sensitivity must read this same q.
  q_target <- .q_alpha(t_alpha, t_df)
  for (k in seq_len(K)) {
    if (metric[k] == "moe") {
      Vmax[k] <- (domain_N[k] * target_value[k] / q_target[k])^2
      next
    }
    # rmoe reaches the solver as a cv of r / q, so both relative metrics
    # take one branch and only the reporting distinguishes them.
    if (negligible_total(k)) {
      stop(
        sprintf(
          "%s is undefined for constraint '%s' with zero or negligible total",
          if (metric[k] == "cv") "CV" else "relative margin of error",
          constraint[k]
        ),
        call. = FALSE
      )
    }
    scaled <- if (metric[k] == "cv") {
      target_value[k]
    } else {
      target_value[k] / q_target[k]
    }
    Vmax[k] <- (scaled * abs(total[k]))^2
  }
  .refuse_variance_range(
    .variance_out_of_range(matrix(Vmax, 1L)),
    constraint,
    "precision constraints"
  )
  ## Fixed strata fold into a constant for the solvers only. Variances are read
  ## from A_eval_all, since an assessed design may sit below a stratum floor.
  A_eval_all <- A_all
  fixed <- stage$lower == stage$upper
  if (any(fixed)) {
    V_fixed <- .bethel_stratum_terms(
      A_all[fixed, , drop = FALSE],
      V_upper_all[fixed, , drop = FALSE],
      variance_upper[fixed],
      stage$upper[fixed]
    )
    folded_B <- colSums(B_h_all[!fixed, , drop = FALSE]) +
      colSums(V_fixed)
    fold <- colSums(A_all[!fixed, , drop = FALSE]) > 0
    fold[seq_len(K)] <- fold[seq_len(K)] & Vmax - folded_B[seq_len(K)] > 0
    A_all[fixed, fold] <- 0
    B_h_all[fixed, fold] <- V_fixed[, fold, drop = FALSE]
    B_all[fold] <- folded_B[fold]
    A <- A_all[, seq_len(K), drop = FALSE]
    B <- B_all[seq_len(K)]
  }
  bound <- Vmax - B
  objective_part <- NULL
  if (J > 0L) {
    for (j in seq_len(J)) {
      if (negligible_total(K + j)) {
        stop(
          sprintf(
            "the objective is undefined for component '%s' with zero or negligible total",
            objective_spec$component[j]
          ),
          call. = FALSE
        )
      }
    }
    A_obj <- A_all[, K + seq_len(J), drop = FALSE]
    B_obj <- B_all[K + seq_len(J)]
    total_obj <- total_all[K + seq_len(J)]
    priority <- objective_spec$priority
    .refuse_relative_range(
      rbind(A_obj, B_obj),
      total_obj,
      objective_spec$component
    )
    objective_part <- list(
      component = objective_spec$component,
      name = objective_spec$name,
      domain = objective_spec$domain,
      level = objective_spec$level,
      priority = priority,
      A = A_obj,
      B = B_obj,
      B_h = B_h_all[, K + seq_len(J), drop = FALSE],
      V_upper = V_upper_all[, K + seq_len(J), drop = FALSE],
      A_eval = A_eval_all[, K + seq_len(J), drop = FALSE],
      upper = stage$upper,
      variance_upper = variance_upper,
      total = total_obj,
      domain_N = domain_N_all[K + seq_len(J)],
      q_h = as.numeric(.relative_to(A_obj, total_obj) %*% priority),
      Q0 = sum(priority * .relative_to(B_obj, total_obj)),
      spec = objective_spec$objective,
      membership = membership[, K + seq_len(J), drop = FALSE],
      var_hk = var_all[, K + seq_len(J), drop = FALSE],
      deff_hk = deff_all[, K + seq_len(J), drop = FALSE],
      resp_hk = resp_all[, K + seq_len(J), drop = FALSE],
      scope_hk = scope_all[, K + seq_len(J), drop = FALSE]
    )
    if (sum(objective_part$q_h) <= 0) {
      stop(
        "the objective has no positive-priority component with positive variance",
        call. = FALSE
      )
    }
  }
  meta <- data.frame(
    constraint = constraint,
    name = t_name,
    domain = domain,
    level = level,
    .metric = metric,
    .target = target_value,
    stringsAsFactors = FALSE
  )
  problem <- .new_bethel_problem(
    A = A,
    B = B,
    bound = bound,
    cost = cost,
    lower = stage$lower,
    upper = stage$upper,
    stratum_ids = stratum,
    constraint_ids = constraint,
    constraint_meta = meta,
    total = total,
    domain_N = domain_N,
    frame = frame,
    measures = measures,
    targets = target_spec$targets,
    alpha = t_alpha,
    df = t_df,
    q_target = q_target,
    variance_model = stage$variance_model
  )
  problem$objective <- objective_part
  problem$V_upper <- V_upper_all[, seq_len(K), drop = FALSE]
  problem$variance_upper <- variance_upper
  problem$A_eval <- A_eval_all[, seq_len(K), drop = FALSE]
  problem$Vmax <- Vmax
  problem$membership <- G
  problem$mean_hk <- mean_hk
  problem$var_hk <- var_hk
  problem$deff_hk <- deff_hk
  problem$resp_hk <- resp_hk
  problem$elig_hk <- elig_hk
  problem$scope_hk <- scope_hk
  problem$rates <- .joint_rates_table(
    measures,
    m_stratum,
    resp_norm,
    scope_norm,
    rr_mat
  )
  problem$take_all <- take_all
  problem$population_N <- N
  problem$stage <- stage
  problem$stages <- stage$stages
  problem$floors <- .bethel_domain_floors(frame, min_n_domain)
  if (!is.null(problem$floors)) {
    if (problem$stages > 1L) {
      stop(
        "joint 'min_n_domain' is available for element frames",
        call. = FALSE
      )
    }
    .bethel_floor_capacity(problem$floors, problem$upper, problem$upper_int)
  }
  problem
}

#' Normalize and validate an allocation vector for a Bethel problem
#' @keywords internal
#' @noRd
.bethel_match_allocation <- function(
  problem,
  allocation,
  tolerance = .bethel_control()$tolerance,
  upper = problem$upper
) {
  if (
    !is.numeric(allocation) ||
      length(allocation) != length(problem$cost) ||
      anyNA(allocation) ||
      any(!is.finite(allocation))
  ) {
    stop(
      "'n' must be a finite numeric vector with one value per stratum",
      call. = FALSE
    )
  }
  allocation <- .align_stratum_vector(allocation, problem$stratum_ids, "n")
  if (any(allocation <= 0)) {
    stop("all 'n' elements must be positive", call. = FALSE)
  }
  if (any(allocation > upper + tolerance)) {
    bad <- problem$stratum_ids[allocation > upper + tolerance]
    stop(
      sprintf(
        "'n' exceeds the population bound for stratum: %s",
        paste(bad, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  as.numeric(allocation)
}

#' Convert a public ultimate-unit allocation to the canonical decision unit
#' @keywords internal
#' @noRd
.bethel_to_decision <- function(
  problem,
  allocation,
  require_whole_stages = FALSE,
  tolerance = 1e-8
) {
  public_upper <- (problem$variance_upper %||% problem$upper) *
    problem$stage$take
  allocation <- .bethel_match_allocation(
    problem,
    allocation,
    tolerance = tolerance,
    upper = public_upper
  )
  decision <- allocation / problem$stage$take
  nonwhole <- abs(decision - round(decision)) > tolerance
  if (problem$stages > 1L && require_whole_stages && any(nonwhole)) {
    stop(
      sprintf(
        "operational 'n' must correspond to a whole number of PSUs for stratum: %s",
        paste(problem$stratum_ids[nonwhole], collapse = ", ")
      ),
      call. = FALSE
    )
  }
  decision
}

#' Convert a canonical decision allocation to ultimate-unit sample sizes
#' @keywords internal
#' @noRd
.bethel_to_ultimate <- function(problem, allocation) {
  as.numeric(allocation) * problem$stage$take
}

#' Evaluate achieved precision for an allocation
#' @keywords internal
#' @noRd
.precision_from_allocation <- function(
  problem,
  allocation,
  lambda = NULL,
  tolerance = .bethel_control()$tolerance,
  lambda_scale = NULL,
  upper = problem$upper
) {
  allocation <- .bethel_match_allocation(
    problem,
    allocation,
    tolerance = tolerance,
    upper = upper
  )
  variance <- if (is.null(problem$V_upper)) {
    reciprocal <- .bethel_constraint_value(problem$A, allocation)
    v <- problem$B + reciprocal
    cancellation_scale <- pmax(abs(problem$B), abs(reciprocal))
    v[v < 0 & abs(v) <= 100 * .Machine$double.eps * cancellation_scale] <- 0
    v
  } else {
    colSums(.bethel_stratum_terms(
      problem$A_eval %||% problem$A,
      problem$V_upper,
      problem$variance_upper %||% problem$upper,
      allocation
    ))
  }
  if (any(variance < 0)) {
    stop(
      "internal error: allocation produced a materially negative variance",
      call. = FALSE
    )
  }
  se_total <- sqrt(variance)
  se <- se_total / problem$domain_N
  # The quantile the problem was built with, not a freshly formed one: the
  # ceiling at .bethel_problem() and this report must not drift apart.
  q <- problem$q_target %||% .q_alpha(problem$alpha, problem$df)
  moe <- q * se
  cv <- se_total / abs(problem$total)
  metric <- problem$constraint_meta$.metric
  # rmoe is relative to the domain mean, so report it as q cv, never moe or cv.
  rmoe <- .rmoe_from_moe(moe, problem$total / problem$domain_N)
  achieved <- as.numeric(ifelse(
    metric == "cv",
    cv,
    ifelse(metric == "moe", moe, rmoe)
  ))
  target <- problem$constraint_meta$.target
  ratio <- achieved / target
  out <- problem$constraint_meta
  out$.achieved <- achieved
  out$.ratio <- ratio
  out$.residual <- ratio - 1
  out$.tolerance <- rep(tolerance, nrow(out))
  out$.se <- se
  out$.cv <- cv
  out$.moe <- moe
  out$.rmoe <- rmoe
  out$.pass <- ratio <= 1 + tolerance
  out$.binding <- abs(ratio - 1) <= max(1e-6, 10 * tolerance)
  if (is.null(lambda)) {
    out$.multiplier <- rep(NA_real_, nrow(out))
    out$.sensitivity <- rep(NA_real_, nrow(out))
  } else {
    if (length(lambda) != nrow(out)) {
      stop(
        "internal error: multiplier length does not match constraints",
        call. = FALSE
      )
    }
    ## `lambda` is per unit of `lambda_scale`, so squares stay near 1.
    root <- sqrt(lambda_scale %||% rep(1, nrow(out)))
    out$.multiplier <- lambda / root^2
    # d(Vmax)/d(target), one branch per ceiling above.
    sensitivity <- numeric(nrow(out))
    cv_idx <- metric == "cv"
    sensitivity[cv_idx] <- -2 *
      lambda[cv_idx] *
      target[cv_idx] *
      (problem$total[cv_idx] / root[cv_idx])^2
    moe_idx <- metric == "moe"
    sensitivity[moe_idx] <- -2 *
      lambda[moe_idx] *
      (problem$domain_N[moe_idx] / root[moe_idx])^2 *
      target[moe_idx] /
      q[moe_idx]^2
    # Vmax = (r / q)^2 total^2, so this is the CV sensitivity over q^2.
    rmoe_idx <- metric == "rmoe"
    sensitivity[rmoe_idx] <- -2 *
      lambda[rmoe_idx] *
      target[rmoe_idx] *
      (problem$total[rmoe_idx] / root[rmoe_idx])^2 /
      q[rmoe_idx]^2
    out$.sensitivity <- sensitivity
  }
  lower_violation <- allocation < problem$lower - tolerance
  upper_violation <- allocation > problem$upper + tolerance
  list(
    allocation = allocation,
    constraints = out,
    variance = variance,
    se = se,
    moe = moe,
    cv = cv,
    cost = sum(problem$cost * allocation),
    all_pass = all(out$.pass),
    lower_violation = lower_violation,
    upper_violation = upper_violation,
    bounds_pass = !any(lower_violation | upper_violation),
    feasibility_tolerance = tolerance
  )
}

#' The slopes of a fitted joint design and the status that governs them
#'
#' A budget that does not bind leaves the objective at its floor, so its target
#' slopes are 0.
#' @keywords internal
#' @noRd
.bethel_slopes <- function(
  problem,
  allocation,
  constraints,
  optimization,
  budget_mode,
  at_minimum = FALSE,
  objective_cols = problem$objective$q_h
) {
  n <- nrow(constraints)
  active <- constraints$.binding
  sensitivity <- constraints$.sensitivity
  binding <- budget_mode && isTRUE(optimization$budget_binding)
  free <- setdiff(
    seq_along(allocation),
    c(optimization$active_lower, optimization$active_upper)
  )
  cols <- problem$A[, active, drop = FALSE]
  if (binding) {
    cols <- cbind(cols, objective_cols)
  }
  G <- cols[free, , drop = FALSE] / allocation[free]^2
  ## A binding floor is one more active row. Its gradient is the level's
  ## membership, and its slope is its own multiplier.
  floors <- problem$floors
  floor_slope <- NULL
  n_floor <- 0L
  if (!is.null(floors)) {
    tight <- .bethel_tight_floors(floors, allocation)
    floor_slope <- ifelse(tight, optimization$floor_multiplier %||% NA_real_, 0)
    n_floor <- sum(tight)
    G <- cbind(G, floors$membership[free, tight, drop = FALSE])
  }
  shared <- .ambiguous_columns(G)
  target_shared <- shared[seq_len(sum(active))]
  sensitivity[which(active)[target_shared]] <- NA_real_
  if (n_floor > 0L) {
    floor_shared <- utils::tail(shared, n_floor)
    floor_slope[which(tight)[floor_shared]] <- NA_real_
  }
  if (!budget_mode) {
    return(list(
      sensitivity = sensitivity,
      status = "available",
      floor = floor_slope
    ))
  }
  mu <- optimization$objective_multiplier %||% NA_real_
  status <- if (!binding) {
    "budget_not_binding"
  } else if (isTRUE(at_minimum)) {
    "budget_at_minimum"
  } else if (!(is.finite(mu) && mu > 0)) {
    "objective_multiplier_not_positive"
  } else if (
    .price_undetermined(
      G,
      c(
        rep(0, sum(active)),
        rep(1, ncol(as.matrix(objective_cols))),
        rep(0, n_floor)
      )
    )
  ) {
    "not_identifiable"
  } else {
    "available"
  }
  if (identical(status, "budget_at_minimum")) {
    sensitivity[active] <- NA_real_
    if (!is.null(floor_slope)) floor_slope[floor_slope != 0] <- NA_real_
  }
  per_objective <- function(v) {
    switch(
      status,
      available = v / mu,
      budget_not_binding = 0 * v,
      rep(NA_real_, length(v))
    )
  }
  objective <- numeric(n)
  objective[active] <- per_objective(sensitivity[active])
  list(
    sensitivity = sensitivity,
    objective = objective,
    status = status,
    budget = if (identical(status, "available")) -1 / mu else NA_real_,
    floor = floor_slope,
    floor_objective = if (!is.null(floor_slope)) per_objective(floor_slope)
  )
}

#' Null vectors of active gradients, with the column scales kept separately
#'
#' The vectors span the null space of the gradients divided by the returned
#' scales, one column's largest entry each. A null vector of `G` itself is
#' `vectors / scale` row-wise, which can leave the double range when the
#' columns' units differ by hundreds of orders, so the two stay apart. With
#' a pivoted QR on the unit columns, each dependent column written in the
#' basis gives one vector. A zero column has scale 1 and a vector of its own.
#' @keywords internal
#' @noRd
.gradient_null_space <- function(G, tol = 1e-8) {
  r <- ncol(G)
  top <- apply(abs(G), 2L, max, 0)
  zero <- which(top == 0)
  keep <- which(top > 0)
  top[zero] <- 1
  out <- list(vectors = matrix(0, r, length(zero)), scale = top)
  out$vectors[cbind(zero, seq_along(zero))] <- 1
  if (length(keep) == 0L) {
    return(out)
  }
  scaled <- sweep(G[, keep, drop = FALSE], 2L, top[keep], "/")
  norms <- sqrt(colSums(scaled^2))
  Gn <- sweep(scaled, 2L, norms, "/")
  q <- qr(Gn, tol = tol)
  if (q$rank == length(keep)) {
    return(out)
  }
  basis <- q$pivot[seq_len(q$rank)]
  dependent <- q$pivot[-seq_len(q$rank)]
  coef <- matrix(
    qr.coef(
      qr(Gn[, basis, drop = FALSE], tol = tol),
      Gn[, dependent, drop = FALSE]
    ),
    nrow = length(basis)
  )
  coef[abs(coef) <= tol] <- 0
  extra <- matrix(0, r, length(dependent))
  extra[keep[basis], ] <- sweep(coef, 1L, norms[basis], "/")
  extra[cbind(keep[dependent], seq_along(dependent))] <- -1 / norms[dependent]
  out$vectors <- cbind(out$vectors, extra)
  out
}

#' Which columns have no multiplier of their own
#'
#' A column's multiplier is unique exactly when every null vector of the
#' columns vanishes on it.
#' @keywords internal
#' @noRd
.ambiguous_columns <- function(G, tol = 1e-8) {
  rowSums(.gradient_null_space(G, tol)$vectors != 0) > 0
}

#' Whether a weighted sum of multipliers is left undetermined
#'
#' The budget slope is `-1 / sum_j rate_j m_j` over the objective's
#' columns. That sum is determined when every null vector `z` gives
#' `sum_j rate_j z_j = 0`, which parallel caps satisfy and a cap with no
#' free direction does not.
#' @keywords internal
#' @noRd
.price_undetermined <- function(G, rates, tol = 1e-8) {
  null <- .gradient_null_space(G, tol)
  priced <- rates != 0
  Z <- null$vectors[priced, , drop = FALSE]
  log_weight <- log(abs(rates[priced])) - log(null$scale[priced])
  direction <- sign(rates[priced])
  any(vapply(
    seq_len(ncol(Z)),
    function(i) {
      used <- Z[, i] != 0
      if (!any(used)) {
        return(FALSE)
      }
      ## Terms rate_j z_j / scale_j in logs, divided by the largest before the
      ## sum, since only their relative cancellation matters.
      log_size <- log(abs(Z[used, i])) + log_weight[used]
      terms <- sign(Z[used, i]) *
        direction[used] *
        exp(log_size - max(log_size))
      abs(sum(terms)) > tol * sum(abs(terms))
    },
    logical(1)
  ))
}

#' Canonical acceptance tolerance implied by the public feasibility tolerance
#'
#' Since `bound_k = Vmax_k - B_k` with `B_k <= 0`, a slack of `tolerance` on the
#' canonical scale can exceed the public allowance.
#' @keywords internal
#' @noRd
.bethel_canonical_tolerance <- function(problem, tolerance) {
  Vmax <- problem$bound + problem$B
  pmax(0, Vmax * ((1 + tolerance)^2 - 1) / problem$bound)
}

#' The cheapest whole allocation meeting every target
#' @keywords internal
#' @noRd
.bethel_whole_targets <- function(
  problem,
  control = .bethel_control(),
  max_nodes = 5000,
  gap = 0,
  continuous = NULL
) {
  accept <- 1 + .bethel_canonical_tolerance(problem, control$tolerance)
  H <- length(problem$cost)
  ## The search accepts a load up to 1 + 1e-9 and the ceiling already
  ## carries the assessment's slack, so the scale stops them stacking.
  load <- sweep(problem$A, 2L, problem$bound * accept, "/") *
    .whole_target_scale()
  q <- .bethel_whole_problem(
    problem,
    problem$cost,
    0,
    matrix(0, H, ncol(load)),
    load
  )
  if (is.null(problem$floors)) {
    r <- .whole_search(
      q,
      grain = .menu_grain(problem$cost),
      max_nodes = max_nodes,
      gap = gap
    )
  } else {
    ## The continuous cost design rounded up meets every target and floor,
    ## so it starts the search, with its multipliers scaled to the loads.
    cont <- continuous %||%
      if (ncol(problem$A) > 0L) {
        .bethel_solve(
          problem$A,
          problem$bound,
          problem$cost,
          problem$lower,
          problem$upper,
          control = control,
          constraint_ids = problem$constraint_ids,
          accept = accept - 1,
          floors = problem$floors
        )
      } else {
        fm <- .bethel_floor_min(
          problem$cost,
          numeric(H),
          problem$lower,
          problem$upper,
          problem$floors
        )
        list(allocation = fm$x, lambda = numeric(0), floor_multiplier = fm$mu)
      }
    start <- if (!is.null(cont$allocation)) {
      pmin(
        pmax(ceiling(cont$allocation - 1e-9), problem$lower_int),
        problem$upper_int
      )
    }
    plan <- if (!is.null(start) && .whole_feasible(q, .whole_plan(q, start))) {
      .whole_plan(q, start)
    }
    r <- .whole_search(
      q,
      start = plan,
      grain = .menu_grain(problem$cost),
      max_nodes = max_nodes,
      gap = gap,
      lambda = .bethel_whole_lambda(problem, q, cont, accept)
    )
  }
  if (identical(r$status, "infeasible")) {
    bad <- problem$constraint_ids[
      .whole_load(q, .whole_plan(q, q$hi)) > 1 + 1e-9
    ]
    .stop_infeasible(
      sprintf(
        "no feasible integer allocation meets constraints: %s",
        paste(bad, collapse = ", ")
      )
    )
  }
  if (is.null(r$x)) {
    stop(structure(
      list(
        message = sprintf(
          "no whole allocation meeting every target was found in %d search node%s, so whether one exists is unknown. Raise 'control$max_nodes'",
          as.integer(max_nodes),
          if (max_nodes == 1) "" else "s"
        ),
        call = NULL
      ),
      class = c("svyplan_error_search_limit", "error", "condition")
    ))
  }
  evaluation <- .precision_from_allocation(
    problem,
    r$x,
    tolerance = control$tolerance
  )
  if (
    !evaluation$all_pass ||
      !evaluation$bounds_pass ||
      !.bethel_floors_met(problem, r$x)
  ) {
    stop(
      "internal error: integer allocation failed final validation",
      call. = FALSE
    )
  }
  list(
    allocation = .whole_storage(r$x),
    cost = evaluation$cost,
    constraints = evaluation$constraints,
    all_pass = evaluation$all_pass,
    status = r$status,
    search = .whole_record(r, "whole units", max_nodes)
  )
}

#' Evaluate the priority-weighted objective for an allocation
#'
#' Returns the objective and its per-component table. Under the sum rule the
#' value is `sum(.contribution)`, which equals `Q0 + sum(q_h / n)`, and the
#' table ends with `.share`. Under the worst rule it is `max(.contribution)`,
#' and `.binding` marks the components at that level.
#' @keywords internal
#' @noRd
.bethel_objective_value <- function(problem, allocation) {
  obj <- problem$objective
  if (is.null(obj)) {
    return(NULL)
  }
  variance <- .bethel_objective_variance(obj, allocation)
  if (any(variance < 0)) {
    stop(
      "internal error: allocation produced a materially negative objective variance",
      call. = FALSE
    )
  }
  .joint_objective_table(obj, .relative_to(variance, obj$total))
}

#' Objective variances, each stratum's term measured from its upper count
#' @keywords internal
#' @noRd
.bethel_objective_variance <- function(obj, allocation) {
  colSums(.bethel_stratum_terms(
    obj$A_eval %||% obj$A,
    obj$V_upper,
    obj$variance_upper %||% obj$upper,
    allocation
  ))
}

#' Each stratum's variance in each column, measured from its upper count
#'
#' `V_h(x) = V_h(U) + (A_h / x) (U - x) / U` equals `A_h / x + B_h` and is
#' formed with no cancellation: a census term is `V_h(U)`, computed from the
#' share the correction leaves, and the reciprocal part is scaled by the
#' exact count still unsampled.
#' @keywords internal
#' @noRd
.bethel_stratum_terms <- function(A, V_upper, upper, allocation) {
  V_upper + A / allocation * (pmax(upper - allocation, 0) / upper)
}

#' The share of a finite population correction left at a count
#'
#' `1 - r n / P`, written as `(P - n) / P r + (1 - r)` so that a census at
#' full response is exactly zero.
#' @keywords internal
#' @noRd
.fpc_remaining <- function(n, population, response) {
  pmax((population - n) / population * response + (1 - response), 0)
}

#' The objective value and component table for relative variances
#'
#' Shared by every joint route. `obj$rule` is `"sum"` (or missing) or
#' `"worst"`.
#' @keywords internal
#' @noRd
.joint_objective_table <- function(obj, relvar) {
  contribution <- obj$priority * relvar
  worst <- identical(obj$rule, "worst")
  value <- if (worst) max(contribution) else sum(contribution)
  components <- data.frame(
    component = obj$component,
    name = obj$name,
    domain = obj$domain,
    level = obj$level,
    priority = obj$priority,
    .relvar = relvar,
    .cv = sqrt(relvar),
    .contribution = contribution,
    stringsAsFactors = FALSE
  )
  if (worst) {
    components$.binding <- sqrt(contribution) >=
      sqrt(value) * (1 - max(1e-6, 10 * .bethel_control()$tolerance))
  } else {
    components$.share <- if (value > 0) {
      contribution / value
    } else {
      rep(NA_real_, length(relvar))
    }
  }
  list(value = value, components = components)
}

#' Each column's multiple of `q`, where the column is parallel to it
#'
#' `NA` for a column that is not a positive multiple of `q` to a relative
#' 1e-10.
#' @keywords internal
#' @noRd
.bethel_parallel_scale <- function(A, q) {
  vapply(
    seq_len(ncol(A)),
    function(k) {
      a <- A[, k]
      if (!any(q > 0) || !any(a > 0)) {
        return(NA_real_)
      }
      ## Unit columns, so a measure unit far from the objective's cannot overflow.
      an <- a / max(a)
      qn <- q / max(q)
      m <- sum(an) / sum(qn)
      scale <- m * (max(a) / max(q))
      if (max(abs(an - m * qn)) <= 1e-10 && is.finite(scale)) {
        scale
      } else {
        NA_real_
      }
    },
    1
  )
}

#' Solve the fixed-budget objective problem by epsilon-constraint
#'
#' Appends the objective as one more reciprocal constraint column and root
#' searches the objective bound whose minimum cost equals the budget. Because
#' the model is convex with fixed coefficients this recovers the global
#' continuous optimum and keeps the existing KKT certification.
#' @keywords internal
#' @noRd
.bethel_budget_solve <- function(problem, budget, control = .bethel_control()) {
  A <- problem$A
  bound <- problem$bound
  cost <- problem$cost
  lower <- problem$lower
  upper <- problem$upper
  q_h <- problem$objective$q_h
  Q0 <- problem$objective$Q0
  K <- ncol(A)
  ids <- c(problem$constraint_ids, ".objective")
  Q_at <- function(n) Q0 + sum(q_h / n)
  accept <- .bethel_canonical_tolerance(problem, control$tolerance)
  # A target row parallel to the objective's is held slack where the objective
  # bound implies it. Coinciding constraints break the solver near the floor.
  scale <- .bethel_parallel_scale(A, q_h)
  solve_at <- function(qb) {
    ob <- qb - Q0
    held <- !is.na(scale) & scale * ob <= bound
    b <- bound
    b[held] <- pmax(bound[held], 2 * scale[held] * ob)
    s <- .bethel_solve(
      cbind(A, q_h),
      c(b, ob),
      cost,
      lower,
      upper,
      control = control,
      constraint_ids = ids,
      accept = c(accept, control$tolerance),
      floors = problem$floors
    )
    if (any(held) && !is.null(s$allocation)) {
      s$constraint_scale <- c(bound, ob)
      s$constraint_residual <- .bethel_constraint_value(
        sweep(cbind(A, q_h), 2L, c(bound, ob), "/"),
        s$allocation
      ) -
        1
      s$active_precision <- which(abs(s$constraint_residual) <= 1e-6)
    }
    s
  }

  if (K > 0L) {
    base <- .bethel_solve(
      A,
      bound,
      cost,
      lower,
      upper,
      control = control,
      constraint_ids = problem$constraint_ids,
      accept = accept,
      floors = problem$floors
    )
    if (identical(base$classification, "infeasible")) {
      return(list(status = "infeasible_targets", infeasible = base$infeasible))
    }
    if (!identical(base$classification, "optimal")) {
      return(list(status = "failed", message = base$message))
    }
    base_allocation <- base$allocation
  } else {
    base_allocation <- .bethel_floor_cheapest(problem)
  }
  cost_min <- sum(cost * base_allocation)
  cost_max <- sum(cost * upper)
  budget_tol <- control$tolerance * abs(budget)

  if (budget < cost_min - budget_tol) {
    return(list(
      status = "unaffordable",
      cost_min = cost_min,
      shortfall = cost_min - budget
    ))
  }
  if (cost_max <= .budget_room(budget)) {
    return(list(
      status = "optimal",
      allocation = upper,
      base_allocation = base_allocation,
      solved = NULL,
      lambda = rep(NA_real_, K),
      objective_multiplier = NA_real_,
      budget_sensitivity = NA_real_,
      objective_bound = Q_at(upper),
      budget_binding = FALSE,
      cost = cost_max,
      root_iterations = 0L
    ))
  }

  q_hi <- Q_at(base_allocation)
  q_lo <- Q_at(upper)
  span <- q_hi - q_lo
  if (!(span > 0)) {
    return(list(
      status = "failed",
      message = "objective bracket collapsed to a single point"
    ))
  }
  bracket_lo <- q_lo + 1e-10 * span
  residual <- function(qb) {
    s <- solve_at(qb)
    if (!identical(s$classification, "optimal")) {
      return(NA_real_)
    }
    sum(cost * s$allocation) - budget
  }
  f_lo <- residual(bracket_lo)
  f_hi <- residual(q_hi)
  if (is.na(f_lo) || is.na(f_hi)) {
    return(list(
      status = "failed",
      message = "the objective bracket endpoints failed certification"
    ))
  }
  binding <- TRUE
  at_minimum <- budget <= cost_min + budget_tol
  ## The objective's floor is bought below the budget, so the budget does
  ## not bind. The upper bounds cost more than the budget here.
  if (f_lo <= 0) {
    objective_bound <- bracket_lo
    root_iterations <- 0L
    binding <- FALSE
  } else if (f_hi >= 0) {
    objective_bound <- q_hi
    root_iterations <- 0L
  } else {
    root <- stats::uniroot(
      residual,
      interval = c(bracket_lo, q_hi),
      f.lower = f_lo,
      f.upper = f_hi,
      tol = span * 1e-12,
      maxiter = 1000L
    )
    objective_bound <- root$root
    root_iterations <- root$iter
  }
  solved <- solve_at(objective_bound)
  if (!identical(solved$classification, "optimal")) {
    return(list(status = "failed", message = solved$message))
  }
  objective_multiplier <- solved$lambda[K + 1L]
  list(
    status = "optimal",
    allocation = solved$allocation,
    base_allocation = base_allocation,
    solved = solved,
    lambda = solved$lambda[seq_len(K)],
    objective_multiplier = objective_multiplier,
    # Local change in the optimal objective per unit of extra budget.
    budget_sensitivity = if (
      is.na(objective_multiplier) ||
        objective_multiplier <= 0
    ) {
      NA_real_
    } else {
      -1 / objective_multiplier
    },
    objective_bound = objective_bound,
    budget_binding = binding,
    at_minimum = at_minimum,
    cost = sum(cost * solved$allocation),
    root_iterations = root_iterations
  )
}

#' The cheapest whole allocation a budget search starts from
#'
#' The stratum lower bounds, or with targets the cheapest whole plan meeting
#' them. Refuses a budget below either, and an unresolved search for the
#' cheapest plan.
#' @keywords internal
#' @noRd
.bethel_whole_start <- function(problem, budget, control, max_nodes, gap) {
  cost <- problem$cost
  budget_tol <- control$tolerance * abs(budget)
  lowest <- sum(cost * problem$lower_int)
  if (lowest > budget + budget_tol) {
    .stop_infeasible(
      sprintf(
        "no integer allocation fits the budget: the smallest allocation satisfying the stratum bounds costs %.6g against a budget of %.6g",
        lowest,
        budget
      ),
      integer = TRUE
    )
  }
  K <- ncol(problem$A)
  start <- problem$lower_int
  searched <- K > 0L || !is.null(problem$floors)
  if (searched) {
    cheapest <- .bethel_whole_targets(problem, control, max_nodes, gap)
    if (cheapest$cost > budget + budget_tol) {
      if (cheapest$search$bound > budget + budget_tol) {
        # Rounded up, so the number named is itself affordable.
        what <- if (K == 0L) {
          "the regional sample floors"
        } else if (!is.null(problem$floors)) {
          "the precision targets and regional sample floors"
        } else {
          "the precision targets"
        }
        .stop_infeasible(
          sprintf(
            paste0(
              "no integer allocation meets %s within the ",
              "budget: the cheapest integer allocation meeting them costs ",
              "%.6g against a budget of %.6g.\n",
              "  Raise 'budget' to at least %.2f, or relax the requirements.\n",
              "  A budget taken from a minimum-cost fit is below this cost by ",
              "construction, because that fit costs the continuous optimum ",
              "and whole units cost more."
            ),
            what,
            cheapest$cost,
            budget,
            ceiling(cheapest$cost * 100) / 100
          ),
          integer = TRUE
        )
      }
      stop(structure(
        list(
          message = sprintf(
            "no whole allocation meeting the precision targets within 'budget' was found in %d search node%s, so whether one exists is unknown. The cheapest found costs %.6g and none costs less than %.6g. Raise 'control$max_nodes'",
            as.integer(max_nodes),
            if (max_nodes == 1) "" else "s",
            cheapest$cost,
            cheapest$search$bound
          ),
          call = NULL
        ),
        class = c("svyplan_error_search_limit", "error", "condition")
      ))
    }
    start <- cheapest$allocation
  }
  list(
    start = start,
    cost = sum(cost * start),
    nodes = if (searched) cheapest$search$nodes else 0
  )
}

#' The whole allocation the budget buys best, every target held
#' @keywords internal
#' @noRd
.bethel_whole_budget <- function(
  problem,
  budget,
  control = .bethel_control(),
  max_nodes = 5000,
  gap = 0,
  continuous = NULL
) {
  tolerance <- control$tolerance
  cost <- problem$cost
  H <- length(cost)
  opening <- .bethel_whole_start(problem, budget, control, max_nodes, gap)
  start <- opening$start
  room <- .budget_room(budget, opening$cost)
  K <- ncol(problem$A)
  accept <- 1 + .bethel_canonical_tolerance(problem, tolerance)
  ## The search accepts a load up to 1 + 1e-9 and the ceiling already
  ## carries the assessment's slack, so the scale stops them stacking.
  load <- sweep(problem$A, 2L, problem$bound * accept, "/") *
    .whole_target_scale()
  q <- .bethel_whole_problem(
    problem,
    0,
    problem$objective$q_h,
    cbind(.whole_budget_load(cost, room), matrix(0, H, K)),
    cbind(0, load)
  )
  if (is.null(problem$floors)) {
    r <- .whole_search(q, start = start, max_nodes = max_nodes, gap = gap)
  } else {
    ## The continuous multipliers, per unit of objective, scaled to the
    ## loads start the search.
    mu <- continuous$objective_multiplier %||% NA_real_
    lambda <- if (isTRUE(mu > 0)) {
      .bethel_whole_lambda(
        problem,
        q,
        continuous$solved,
        accept,
        lead = room / (mu * (1 + 1e-9)),
        per = mu
      )
    }
    r <- .whole_search(
      q,
      start = start,
      max_nodes = max_nodes,
      gap = gap,
      lambda = lambda
    )
  }
  if (is.null(r$x)) {
    stop(
      "internal error: the budget search lost the plan it started from",
      call. = FALSE
    )
  }
  evaluation <- .precision_from_allocation(problem, r$x, tolerance = tolerance)
  if (
    !evaluation$all_pass ||
      !evaluation$bounds_pass ||
      !.bethel_floors_met(problem, r$x)
  ) {
    stop(
      "internal error: integer allocation failed final validation",
      call. = FALSE
    )
  }
  if (evaluation$cost > room) {
    stop(
      "internal error: integer allocation exceeded the budget",
      call. = FALSE
    )
  }
  objective <- .bethel_objective_value(problem, r$x)
  list(
    allocation = .whole_storage(r$x),
    cost = evaluation$cost,
    constraints = evaluation$constraints,
    all_pass = evaluation$all_pass,
    objective = objective$components,
    objective_value = objective$value,
    budget_residual = budget - evaluation$cost,
    status = r$status,
    search = .whole_record(
      r,
      "whole units",
      max_nodes,
      offset = problem$objective$Q0
    )
  )
}

#' Public-wrapper engine for joint constrained allocation
#' @keywords internal
#' @noRd
.n_alloc_bethel <- function(
  frame,
  measures,
  targets,
  unit_cost,
  alpha,
  deff,
  resp_rate,
  min_n_stratum,
  max_n_stratum = NULL,
  objective = NULL,
  budget = NULL,
  df = NULL,
  fpc = "unit",
  .finite_prop_var,
  eligible_per_unit = 1,
  eligibility_rate = 1,
  max_nodes = 5000,
  gap = 0,
  .whole = TRUE,
  objective_rule = "sum",
  min_n_domain = NULL
) {
  control <- .bethel_control()
  problem <- .build_bethel_problem(
    frame = frame,
    measures = measures,
    targets = targets,
    unit_cost = unit_cost,
    deff = deff,
    resp_rate = resp_rate,
    eligible_per_unit = eligible_per_unit,
    eligibility_rate = eligibility_rate,
    alpha = alpha,
    df = df,
    min_n_stratum = min_n_stratum,
    max_n_stratum = max_n_stratum,
    objective = objective,
    fpc = fpc,
    .finite_prop_var = .finite_prop_var,
    min_n_domain = min_n_domain
  )
  if (!is.null(problem$objective)) {
    problem$objective$rule <- objective_rule
  }
  worst <- identical(objective_rule, "worst")
  mode <- if (is.null(objective)) "targets" else "budget_objective"
  if (mode == "budget_objective") {
    .refuse_unmoved_objective(problem)
  }
  if (mode == "targets") {
    solved <- .bethel_solve(
      problem$A,
      problem$bound,
      problem$cost,
      problem$lower,
      problem$upper,
      control = control,
      constraint_ids = problem$constraint_ids,
      accept = .bethel_canonical_tolerance(problem, control$tolerance),
      floors = problem$floors
    )
    if (solved$classification == "infeasible") {
      .stop_infeasible(
        sprintf(
          "precision targets are infeasible: %s",
          paste(solved$infeasible, collapse = ", ")
        )
      )
    }
    if (solved$classification != "optimal") {
      stop(
        sprintf(
          "joint allocation solver failed certification: %s",
          solved$message
        ),
        call. = FALSE
      )
    }
    allocation <- solved$allocation
    lambda <- solved$lambda
    optimization <- solved
    optimization$allocation <- NULL
    optimization$lambda_scaled <- NULL
  } else {
    fit <- if (worst) {
      .bethel_worst_solve(problem, budget, control)
    } else {
      .bethel_budget_solve(problem, budget, control)
    }
    if (identical(fit$status, "infeasible_targets")) {
      .stop_infeasible(
        sprintf(
          "precision targets are infeasible: %s",
          paste(fit$infeasible, collapse = ", ")
        )
      )
    }
    if (identical(fit$status, "unaffordable")) {
      what <- if (is.null(problem$floors)) {
        "the precision targets: the cheapest target-feasible design"
      } else if (ncol(problem$A) == 0L) {
        "the regional sample floors: the cheapest design meeting them"
      } else {
        "the precision targets and regional sample floors: the cheapest design meeting them"
      }
      .stop_infeasible(
        sprintf(
          "'budget' cannot fund %s costs %.6g, short by %.6g",
          what,
          fit$cost_min,
          fit$shortfall
        )
      )
    }
    if (!identical(fit$status, "optimal")) {
      stop(
        sprintf(
          "joint allocation solver failed certification: %s",
          fit$message %||% "unknown"
        ),
        call. = FALSE
      )
    }
    allocation <- fit$allocation
    lambda <- fit$lambda
    solved <- fit$solved
    optimization <- if (is.null(solved)) {
      list(
        classification = "optimal",
        converged = TRUE,
        message = "the budget exceeds the cost of the upper allocation bounds",
        feasibility_tolerance = control$tolerance,
        kkt_tolerance = control$kkt_tolerance,
        active_lower = integer(0),
        active_upper = seq_along(allocation)
      )
    } else {
      optimization <- solved
      optimization$allocation <- NULL
      optimization$lambda_scaled <- NULL
      optimization
    }
    optimization$budget <- budget
    optimization$budget_binding <- fit$budget_binding
    optimization$budget_residual <- budget - sum(problem$cost * allocation)
    optimization$budget_sensitivity <- fit$budget_sensitivity
    optimization$objective_bound <- fit$objective_bound
    optimization$objective_multiplier <- fit$objective_multiplier
    optimization$root_iterations <- fit$root_iterations
    if (worst) {
      names(fit$objective_weights) <- problem$objective$component
      optimization$objective_weights <- fit$objective_weights
      optimization$second_stage <- fit$second_stage
    }
  }
  lambda_scale <- NULL
  if (!is.null(solved$lambda_cost)) {
    lambda <- solved$lambda_cost[seq_along(lambda)]
    lambda_scale <- solved$lambda_scale[seq_along(lambda)]
  }
  continuous <- .precision_from_allocation(
    problem,
    allocation,
    lambda = lambda,
    tolerance = control$tolerance,
    lambda_scale = lambda_scale
  )
  budget_mode <- mode == "budget_objective"
  slopes <- .bethel_slopes(
    problem,
    allocation,
    continuous$constraints,
    optimization,
    budget_mode = budget_mode,
    at_minimum = budget_mode && isTRUE(fit$at_minimum),
    objective_cols = if (budget_mode) {
      fit$objective_cols %||% problem$objective$q_h
    }
  )
  continuous$constraints$.sensitivity <- slopes$sensitivity
  if (budget_mode) {
    continuous$constraints$.objective_sensitivity <- slopes$objective
    optimization$budget_sensitivity <- slopes$budget
  }
  optimization$slopes <- slopes$status
  continuous_objective <- .bethel_objective_value(problem, allocation)
  # The register planner sizes its own whole design and needs only the
  # continuous relaxation, so it skips the search.
  integer <- if (!.whole) {
    rounded <- pmin(
      pmax(ceiling(allocation - control$tolerance), problem$lower_int),
      problem$upper_int
    )
    list(
      allocation = rounded,
      cost = sum(problem$cost * rounded),
      constraints = continuous$constraints,
      all_pass = NA,
      status = NA,
      objective = continuous_objective$components,
      objective_value = continuous_objective$value,
      budget_residual = if (!is.null(budget)) {
        budget - sum(problem$cost * rounded)
      }
    )
  } else if (mode == "targets") {
    .bethel_whole_targets(problem, control, max_nodes, gap, continuous = solved)
  } else if (worst) {
    .bethel_whole_worst(
      problem,
      budget,
      control,
      max_nodes,
      continuous = allocation,
      solved = solved
    )
  } else {
    .bethel_whole_budget(
      problem,
      budget,
      control,
      max_nodes,
      gap,
      continuous = list(
        allocation = allocation,
        solved = solved,
        objective_multiplier = fit$objective_multiplier
      )
    )
  }
  optimization$search <- integer$search
  decision <- allocation
  decision_int <- integer$allocation
  n <- .bethel_to_ultimate(problem, decision)
  n_int <- .bethel_to_ultimate(problem, decision_int)
  detail <- data.frame(
    stratum = problem$stratum_ids,
    N = problem$population_N,
    stringsAsFactors = FALSE
  )
  if (problem$stages == 1L) {
    detail$unit_cost <- problem$cost
  } else {
    S <- problem$stages
    for (s in seq_len(S - 1L)) {
      detail[[paste0("N_", s)]] <- problem$stage$N_stages[, s]
    }
    for (s in seq_len(S)) {
      detail[[paste0("cost_", s)]] <- problem$stage$costs[, s]
    }
    for (s in 2L:S) {
      detail[[paste0("take_", s)]] <- problem$stage$takes[, s - 1L]
    }
    detail$n_1 <- decision
    # Count columns use R's standard double representation consistently.
    # The "_int" suffix records whole-number semantics, not storage type.
    detail$n_1_int <- as.numeric(decision_int)
    for (s in 2L:S) {
      detail[[paste0("take_", s, "_int")]] <-
        as.numeric(problem$stage$takes[, s - 1L])
    }
  }
  detail$n <- n
  detail$n_int <- n_int
  detail$weight <- problem$population_N / n
  detail$.lower <- problem$lower * problem$stage$take
  detail$.upper <- problem$upper * problem$stage$take
  if (problem$stages > 1L) {
    detail$.lower_n_1 <- problem$lower
    detail$.upper_n_1 <- problem$upper
  }
  detail$.binding <- abs(decision - problem$lower) <= 1e-6 |
    abs(decision - problem$upper) <= 1e-6
  if (any(problem$take_all)) {
    detail$take_all <- problem$take_all
  }
  operational <- list(
    n = sum(n_int),
    cost = integer$cost,
    constraints = integer$constraints,
    all_pass = integer$all_pass,
    status = integer$status
  )
  if (mode == "budget_objective") {
    operational$objective <- integer$objective
    operational$objective_value <- integer$objective_value
    operational$budget_residual <- integer$budget_residual
  }
  params <- list(
    frame = frame,
    fpc = fpc,
    measures = problem$measures,
    targets = problem$targets,
    alpha = alpha,
    df = df,
    deff = deff,
    resp_rate = resp_rate,
    unit_cost = unit_cost,
    cost_h = problem$cost,
    min_n_stratum = min_n_stratum,
    max_n_stratum = max_n_stratum,
    mode = mode,
    alloc = "bethel",
    n_h = n,
    n_1_h = if (problem$stages > 1L) decision else NULL,
    stages = problem$stages,
    problem = problem,
    achieved = list(n = sum(n), cost = continuous$cost)
  )
  if (eligible_per_unit != 1) {
    params$eligible_per_unit <- eligible_per_unit
  }
  if (!identical(eligibility_rate, 1)) {
    params$eligibility_rate <- eligibility_rate
  }
  if (mode == "budget_objective") {
    params$objective <- problem$objective$spec
    params$budget <- budget
    params$achieved$objective_value <- continuous_objective$value
    params$objective_rule <- objective_rule
  }
  params$feasibility_tolerance <- control$tolerance
  carried <- .alloc_carry_labels(detail, frame)
  detail <- carried$detail
  params$strata_keys <- carried$keys
  if (!is.null(problem$floors)) {
    params$min_n_domain <- problem$floors$spec
    operational$domain_floors <- .bethel_floor_table(
      problem$floors,
      decision_int,
      TRUE
    )
  }
  result <- .new_svyplan_alloc_joint(
    n = sum(n),
    stages = problem$stages,
    params = params,
    targets = problem$targets,
    detail = detail,
    rates = problem$rates,
    binding = problem$constraint_ids[continuous$constraints$.binding],
    operational = operational,
    constraints = continuous$constraints,
    optimization = optimization,
    objective = continuous_objective$components,
    objective_value = continuous_objective$value
  )
  if (!is.null(problem$floors)) {
    floors <- .bethel_floor_table(problem$floors, decision)
    floors$.sensitivity <- slopes$floor
    if (budget_mode) {
      floors$.objective_sensitivity <- slopes$floor_objective
    }
    result$domain_floors <- floors
  }
  result
}

#' Precision-wrapper engine for joint constrained allocation
#' @keywords internal
#' @noRd
.prec_alloc_bethel <- function(
  frame,
  n,
  measures,
  targets,
  unit_cost,
  alpha,
  deff,
  resp_rate,
  min_n_stratum = NULL,
  max_n_stratum = NULL,
  objective = NULL,
  budget = NULL,
  df = NULL,
  fpc = "unit",
  .allow_fractional_stages = FALSE,
  .finite_prop_var,
  eligible_per_unit = 1,
  eligibility_rate = 1,
  objective_rule = "sum",
  min_n_domain = NULL
) {
  if (is.null(n)) {
    stop("'n' is required", call. = FALSE)
  }
  problem <- .build_bethel_problem(
    frame = frame,
    measures = measures,
    targets = targets,
    unit_cost = unit_cost,
    deff = deff,
    resp_rate = resp_rate,
    eligible_per_unit = eligible_per_unit,
    eligibility_rate = eligibility_rate,
    alpha = alpha,
    df = df,
    min_n_stratum = min_n_stratum,
    max_n_stratum = max_n_stratum,
    objective = objective,
    fpc = fpc,
    .finite_prop_var = .finite_prop_var,
    check_variance = FALSE,
    min_n_domain = min_n_domain
  )
  if (!is.null(problem$objective)) {
    problem$objective$rule <- objective_rule
  }
  decision <- .bethel_to_decision(
    problem,
    n,
    require_whole_stages = !.allow_fractional_stages
  )
  evaluated <- .precision_from_allocation(
    problem,
    decision,
    upper = problem$variance_upper
  )
  ultimate <- .bethel_to_ultimate(problem, evaluated$allocation)
  bounds <- data.frame(
    stratum = problem$stratum_ids,
    n = ultimate,
    .lower = problem$lower * problem$stage$take,
    .upper = problem$upper * problem$stage$take,
    .lower_violation = evaluated$lower_violation,
    .upper_violation = evaluated$upper_violation,
    .pass = !(evaluated$lower_violation | evaluated$upper_violation),
    stringsAsFactors = FALSE
  )
  assessed <- .bethel_objective_value(problem, evaluated$allocation)
  params <- list(
    frame = frame,
    fpc = fpc,
    measures = problem$measures,
    targets = problem$targets,
    n = ultimate,
    alpha = alpha,
    df = df,
    deff = deff,
    resp_rate = resp_rate,
    unit_cost = unit_cost,
    cost_h = problem$cost,
    min_n_stratum = min_n_stratum,
    max_n_stratum = max_n_stratum,
    stages = problem$stages,
    problem = problem,
    achieved = list(n = sum(ultimate), cost = evaluated$cost),
    feasibility_tolerance = .bethel_control()$tolerance
  )
  if (eligible_per_unit != 1) {
    params$eligible_per_unit <- eligible_per_unit
  }
  if (!identical(eligibility_rate, 1)) {
    params$eligibility_rate <- eligibility_rate
  }
  if (!is.null(assessed)) {
    params$objective <- problem$objective$spec
    params$budget <- budget
    params$achieved$objective_value <- assessed$value
    params$budget_residual <- if (is.null(budget)) {
      NA_real_
    } else {
      budget - evaluated$cost
    }
    params$objective_rule <- objective_rule
  }
  if (!is.null(problem$floors)) {
    params$min_n_domain <- problem$floors$spec
  }
  result <- .new_svyplan_prec(
    se = evaluated$se,
    moe = evaluated$moe,
    cv = evaluated$cv,
    type = "alloc_joint",
    method = "bethel",
    params = params,
    detail = evaluated$constraints,
    bounds = bounds,
    objective = assessed$components,
    objective_value = assessed$value
  )
  if (!is.null(problem$floors)) {
    x <- evaluated$allocation
    result$domain_floors <- .bethel_floor_table(
      problem$floors,
      x,
      whole = all(abs(x - round(x)) <= 1e-9)
    )
  }
  result
}

#' Refuse a `measures` table without its key columns
#' @keywords internal
#' @noRd
.check_measures_keys <- function(measures) {
  if (!is.data.frame(measures) || nrow(measures) == 0L) {
    stop("'measures' must be a non-empty data frame", call. = FALSE)
  }
  if (!all(c("stratum", "name") %in% names(measures))) {
    stop("'measures' must contain 'stratum' and 'name' columns", call. = FALSE)
  }
  invisible(NULL)
}
