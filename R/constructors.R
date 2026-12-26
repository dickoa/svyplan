#' Construct a svyplan_n object
#' @keywords internal
#' @noRd
.new_svyplan_n <- function(
  n,
  type,
  method = NULL,
  params = list(),
  se = NULL,
  moe = NULL,
  cv = NULL,
  rmoe = NULL,
  indicators = NULL,
  targets = NULL,
  detail = NULL,
  binding = NULL,
  domains = NULL,
  constraints = NULL,
  optimization = NULL,
  objective = NULL,
  objective_value = NULL,
  whole = NULL
) {
  .check_size_range(n)
  stopifnot(
    is.numeric(n),
    is.character(type),
    length(type) == 1L,
    !is.na(type),
    is.list(params),
    is.null(detail) || is.data.frame(detail),
    is.null(domains) || is.data.frame(domains),
    is.null(constraints) || is.data.frame(constraints),
    is.null(optimization) || is.list(optimization),
    is.null(objective) || is.data.frame(objective),
    is.null(objective_value) ||
      (is.numeric(objective_value) && length(objective_value) == 1L)
  )

  if (is.null(se) || is.null(moe) || is.null(cv)) {
    prec <- .compute_prec_for_n(n, type, params, method = method)
    se <- se %||% prec$se
    moe <- moe %||% prec$moe
    cv <- cv %||% prec$cv
  }
  stopifnot(is.numeric(se), is.numeric(moe), is.numeric(cv))

  out <- list(
    n = n,
    type = type,
    method = method,
    params = params,
    se = se,
    moe = moe,
    cv = cv,
    rmoe = rmoe %||% .rmoe_for_result(moe, type, params),
    indicators = indicators,
    targets = targets,
    detail = detail,
    binding = binding,
    domains = domains
  )
  cases <- .expected_cases(n, params, type)
  if (!is.null(cases)) {
    out$expected_cases <- cases
  }
  # Preserve the exact classic schema unless the optional generalized
  # allocation diagnostics are actually present.
  if (!is.null(constraints)) {
    out$constraints <- constraints
  }
  if (!is.null(optimization)) {
    out$optimization <- optimization
  }
  if (!is.null(objective)) {
    out$objective <- objective
  }
  if (!is.null(objective_value)) {
    out$objective_value <- objective_value
  }

  out <- structure(out, class = c("svyplan_n", "list"))
  if (type != "multi") {
    out <- .store_solutions(out, .integer_size(out, whole %||% .whole_count(n)))
  }
  out
}

#' The integer solution of a single-indicator size, its precision recomputed
#' @keywords internal
#' @noRd
.integer_size <- function(x, whole) {
  if (all(whole == x$n)) {
    return(x[intersect(
      c("n", "se", "moe", "cv", "rmoe", "expected_cases"),
      names(x)
    )])
  }
  ## The fit has already warned about its inputs.
  fp <- suppressWarnings(switch(
    x$type,
    proportion = prec_prop(x, n = whole),
    mean = prec_mean(x, n = whole),
    ratio = prec_ratio(x, n = whole),
    change = prec_change(x, n = whole),
    pooled = prec_pooled(x, n = whole)
  ))
  out <- list(
    n = whole,
    se = fp$se,
    moe = fp$moe,
    cv = fp$cv,
    rmoe = fp$rmoe %||% NA_real_
  )
  out$expected_cases <- fp$expected_cases
  out
}

#' Construct a svyplan_multi object
#' @keywords internal
#' @noRd
.new_svyplan_multi <- function(
  n,
  method = NULL,
  params = list(),
  indicators = NULL,
  detail = NULL,
  binding = NULL,
  domains = NULL
) {
  out <- .new_svyplan_n(
    n = n,
    type = "multi",
    method = method,
    params = params,
    se = NA_real_,
    moe = NA_real_,
    cv = NA_real_,
    indicators = indicators,
    detail = detail,
    binding = binding,
    domains = domains
  )
  class(out) <- c("svyplan_multi", "svyplan_n", "list")
  out
}

#' Construct a svyplan_alloc object (classic stratified allocation)
#' @keywords internal
#' @noRd
.new_svyplan_alloc <- function(
  n,
  method = NULL,
  stages = 1L,
  params = list(),
  se = NA_real_,
  moe = NA_real_,
  cv = NA_real_,
  rmoe = NULL,
  detail = NULL,
  rates = NULL,
  binding = NULL,
  domains = NULL,
  operational = NULL,
  optimization = NULL
) {
  .check_size_range(n)
  stopifnot(
    is.numeric(n),
    is.numeric(stages),
    length(stages) == 1L,
    is.list(params),
    is.null(detail) || is.data.frame(detail),
    is.null(domains) || is.data.frame(domains),
    is.null(rates) || is.data.frame(rates),
    is.null(operational) || is.list(operational),
    is.null(optimization) || is.list(optimization),
    is.numeric(se),
    is.numeric(moe),
    is.numeric(cv)
  )
  out <- list(
    n = n,
    stages = as.integer(stages),
    type = "alloc",
    method = method,
    params = params,
    se = se,
    moe = moe,
    cv = cv,
    rmoe = rmoe %||% .rmoe_for_result(moe, "alloc", params),
    detail = detail,
    binding = binding,
    domains = domains,
    operational = operational
  )
  if (!is.null(rates)) {
    out$rates <- rates
  }
  if (!is.null(optimization)) {
    out$optimization <- optimization
  }
  structure(out, class = c("svyplan_alloc", "list"))
}

#' Construct a svyplan_alloc_joint object (joint constrained allocation)
#' @keywords internal
#' @noRd
.new_svyplan_alloc_joint <- function(
  n,
  stages = 1L,
  params = list(),
  targets = NULL,
  detail = NULL,
  rates = NULL,
  binding = NULL,
  operational = NULL,
  constraints = NULL,
  optimization = NULL,
  objective = NULL,
  objective_value = NULL
) {
  .check_size_range(c(n, operational$n, operational$total_n))
  stopifnot(
    is.numeric(n),
    is.numeric(stages),
    length(stages) == 1L,
    is.list(params),
    is.null(detail) || is.data.frame(detail),
    is.null(rates) || is.data.frame(rates),
    is.null(operational) || is.list(operational),
    is.null(constraints) || is.data.frame(constraints),
    is.null(optimization) || is.list(optimization),
    is.null(objective) || is.data.frame(objective),
    is.null(objective_value) ||
      (is.numeric(objective_value) && length(objective_value) == 1L)
  )
  out <- list(
    n = n,
    stages = as.integer(stages),
    type = "alloc_joint",
    method = "bethel",
    params = params,
    se = NA_real_,
    moe = NA_real_,
    cv = NA_real_,
    rmoe = NA_real_,
    targets = targets,
    detail = detail,
    binding = binding,
    domains = NULL,
    operational = operational
  )
  if (!is.null(rates)) {
    out$rates <- rates
  }
  if (!is.null(constraints)) {
    out$constraints <- constraints
  }
  if (!is.null(optimization)) {
    out$optimization <- optimization
  }
  if (!is.null(objective)) {
    out$objective <- objective
  }
  if (!is.null(objective_value)) {
    out$objective_value <- objective_value
  }
  .with_joint_problem(
    structure(out, class = c("svyplan_alloc_joint", "svyplan_alloc", "list"))
  )
}

#' Move the solver state out of `$params` into an attribute
#'
#' The state holds the solver's matrices and is not part of the result's
#' documented fields. Read it with `.joint_problem()`.
#' @keywords internal
#' @noRd
.with_joint_problem <- function(x) {
  problem <- x$params[["problem"]]
  if (!is.null(problem)) {
    x$params$problem <- NULL
    attr(x, "problem") <- problem
  }
  x
}

#' The solver state of a joint allocation or its assessment, NULL for others
#' @keywords internal
#' @noRd
.joint_problem <- function(x) {
  out <- attr(x, "problem", exact = TRUE)
  if (is.null(out) && is.list(x) && !is.null(x[["params"]][["problem"]])) {
    stop(
      "'$params$problem' is the layout of an earlier version of svyplan. Rebuild the result with n_alloc_joint() or prec_alloc_joint()",
      call. = FALSE
    )
  }
  out
}

#' The achieved margin of error on the estimand's own scale
#' @keywords internal
#' @noRd
.rmoe_for_result <- function(moe, type, params) {
  estimand <- switch(
    type,
    proportion = params$p,
    mean = params[["mean"]],
    ratio = params$r,
    change = params$change,
    pooled = params[["mean"]],
    twophase = params[["mean"]],
    multi = .indicator_estimand(params$indicators, length(moe)),
    cluster = if (!is.null(params$indicators)) {
      .indicator_estimand(params$indicators, length(moe))
    },
    alloc = .alloc_estimand(params$frame),
    NULL
  )
  # Allocations supply their own rmoe, Inf at a zero stratum mean as
  # their cv is. Every result that reaches here reports NA at a zero level.
  .rmoe_from_moe(moe, estimand, at_zero = NA_real_)
}

#' The population mean an allocation's overall margin of error refers to
#'
#' The size-weighted mean of the stratum means, which is the estimand the
#' top-level `se` and `moe` describe. `NULL` when the frame carries neither
#' `mean` nor `p`, the same state that leaves `$cv` `NA`.
#' @keywords internal
#' @noRd
.alloc_estimand <- function(frame) {
  if (!is.data.frame(frame) || !"N" %in% names(frame)) {
    return(NULL)
  }
  mean_h <- if ("mean" %in% names(frame)) {
    frame$mean
  } else if ("p" %in% names(frame)) {
    frame$p
  } else {
    return(NULL)
  }
  if (!is.numeric(mean_h) || anyNA(mean_h)) {
    return(NULL)
  }
  .aggregate_mean(frame$N / sum(frame$N), mean_h)
}

#' The per-row estimand of an indicator table, or NULL when it has none
#'
#' A table may hold proportion rows, mean rows, or both, so the scale is
#' taken column by column rather than from the table's type.
#' @keywords internal
#' @noRd
.indicator_estimand <- function(indicators, n_rows) {
  if (!is.data.frame(indicators) || nrow(indicators) != n_rows) {
    return(NULL)
  }
  .indicator_scale(indicators)
}

#' Compute precision measures from n and params
#' @keywords internal
#' @noRd
.compute_prec_for_n <- function(n, type, params, method = NULL) {
  if (type == "multi") {
    return(list(se = NA_real_, moe = NA_real_, cv = NA_real_))
  }

  deff <- if (!is.null(params$deff)) params$deff else 1
  yield <- .params_yield(params)
  resp_rate <- (if (!is.null(params$resp_rate)) params$resp_rate else 1) *
    yield
  N <- (if (!is.null(params$N)) params$N else Inf) * yield

  if (type == "proportion") {
    .prec_engine_prop(
      params$p,
      n,
      params$alpha,
      N,
      deff,
      resp_rate,
      method %||% "wald",
      params$df
    )
  } else if (type == "mean") {
    .prec_engine_mean(
      params$var,
      params[["mean"]],
      n,
      params$alpha,
      N,
      deff,
      resp_rate,
      params$df
    )
  } else if (type == "ratio") {
    .prec_engine_ratio(
      params$r,
      params$unit_relvar,
      n,
      params$alpha,
      N,
      deff,
      resp_rate,
      params$df
    )
  } else {
    list(se = NA_real_, moe = NA_real_, cv = NA_real_)
  }
}

#' Construct a svyplan_cluster object
#' @keywords internal
#' @noRd
.new_svyplan_cluster <- function(
  n,
  stages,
  total_n,
  cv,
  cost,
  params = list(),
  indicators = NULL,
  detail = NULL,
  binding = NULL,
  domains = NULL,
  operational = NULL,
  psu_population = params[["N"]][1L]
) {
  .check_size_range(c(total_n, operational$total_n))
  stopifnot(
    is.numeric(n),
    is.numeric(stages),
    length(stages) == 1L,
    is.numeric(total_n),
    length(total_n) == 1L,
    is.numeric(cv),
    length(cv) == 1L,
    is.numeric(cost),
    length(cost) == 1L,
    is.list(params),
    is.null(detail) || is.data.frame(detail),
    is.null(domains) || is.data.frame(domains),
    is.null(operational) || is.list(operational)
  )

  .warn_single_psu((operational$n %||% n)[[1L]], psu_population)

  structure(
    list(
      n = n,
      stages = stages,
      total_n = total_n,
      se = NA_real_,
      moe = NA_real_,
      cv = cv,
      cost = cost,
      operational = operational,
      params = params,
      indicators = indicators,
      detail = detail,
      binding = binding,
      domains = domains
    ),
    class = c("svyplan_cluster", "list")
  )
}

#' Construct a svyplan_prec object
#' @keywords internal
#' @noRd
.new_svyplan_prec <- function(
  se,
  moe,
  cv,
  type,
  method = NULL,
  params = list(),
  detail = NULL,
  bounds = NULL,
  domains = NULL,
  solved = NULL,
  rmoe = NULL,
  objective = NULL,
  objective_value = NULL
) {
  stopifnot(
    is.numeric(se),
    is.numeric(moe),
    is.numeric(cv),
    length(se) == length(moe),
    length(se) == length(cv),
    is.character(type),
    length(type) == 1L,
    !is.na(type),
    is.list(params),
    is.null(detail) || is.data.frame(detail),
    is.null(bounds) || is.data.frame(bounds),
    is.null(domains) || is.data.frame(domains),
    is.null(objective) || is.data.frame(objective),
    is.null(objective_value) ||
      (is.numeric(objective_value) && length(objective_value) == 1L)
  )

  out <- list(
    se = se,
    moe = moe,
    cv = cv,
    rmoe = rmoe %||% .rmoe_for_result(moe, type, params),
    type = type,
    method = method,
    params = params,
    detail = detail
  )
  cases <- .expected_cases(params$n, params, type)
  if (!is.null(cases)) {
    out$expected_cases <- cases
  }
  if (!is.null(bounds)) {
    out$bounds <- bounds
  }
  if (!is.null(domains)) {
    out$domains <- domains
  }
  # Recorded only when the level was solved for, so a result computed in
  # the usual direction keeps the schema it has always had.
  if (!is.null(solved)) {
    out$solved <- solved
  }
  if (!is.null(objective)) {
    out$objective <- objective
  }
  if (!is.null(objective_value)) {
    out$objective_value <- objective_value
  }

  .with_joint_problem(structure(out, class = c("svyplan_prec", "list")))
}

#' Construct a svyplan_varcomp object
#' @keywords internal
#' @noRd
.new_svyplan_varcomp <- function(
  between_relvar,
  within_relvar,
  icc,
  var_ratio,
  unit_relvar,
  stages,
  strata = NULL,
  source = "data",
  params = list(),
  selection = NA_character_,
  input = "frame",
  estimator = "ratio"
) {
  stopifnot(
    is.numeric(stages),
    length(stages) == 1L,
    is.null(strata) || is.data.frame(strata),
    is.character(source),
    length(source) == 1L,
    source %in% c("data", "deff"),
    is.list(params),
    is.character(selection),
    all(is.na(selection) | selection %in% c("srs", "pps")),
    is.character(input),
    length(input) == 1L,
    input %in% c("frame", "weighted", "deff", "se"),
    is.character(estimator),
    length(estimator) == 1L,
    is.na(estimator) || estimator %in% c("expansion", "ratio")
  )
  if (is.null(strata)) {
    stopifnot(
      is.numeric(between_relvar),
      is.numeric(within_relvar),
      is.numeric(icc),
      is.numeric(var_ratio),
      is.numeric(unit_relvar)
    )
  } else {
    stopifnot(
      is.null(between_relvar),
      is.null(within_relvar),
      is.null(icc),
      is.null(var_ratio),
      is.null(unit_relvar)
    )
  }

  structure(
    list(
      between_relvar = between_relvar,
      within_relvar = within_relvar,
      icc = icc,
      var_ratio = var_ratio,
      unit_relvar = unit_relvar,
      stages = stages,
      strata = strata,
      source = source,
      params = params,
      selection = selection,
      input = input,
      estimator = estimator
    ),
    class = c("svyplan_varcomp", "list")
  )
}

#' Construct a svyplan_power object
#' @keywords internal
#' @noRd
.new_svyplan_power <- function(
  n,
  power,
  effect,
  type,
  solved,
  params = list(),
  detectable = NULL
) {
  stopifnot(
    is.numeric(n),
    length(n) %in% 1:2,
    is.numeric(power),
    length(power) == 1L,
    is.numeric(effect),
    length(effect) == 1L,
    is.character(type),
    length(type) == 1L,
    is.character(solved),
    length(solved) == 1L,
    is.list(params)
  )
  if (identical(solved, "n")) {
    .check_size_range(n)
  }

  out <- structure(
    list(
      n = n,
      power = power,
      effect = effect,
      type = type,
      solved = solved,
      params = params
    ),
    class = c("svyplan_power", "list")
  )
  if (!is.null(detectable)) {
    out$detectable <- detectable
  }
  out
}

#' Construct a svyplan_strata object
#' @keywords internal
#' @noRd
.new_svyplan_strata <- function(
  boundaries,
  n_strata,
  n,
  cv,
  strata,
  method,
  alloc,
  params,
  converged = NA,
  search = NULL
) {
  stopifnot(
    is.numeric(boundaries),
    is.numeric(n_strata),
    length(n_strata) == 1L,
    is.numeric(n),
    length(n) == 1L,
    is.numeric(cv),
    length(cv) == 1L,
    is.data.frame(strata),
    is.character(method),
    length(method) == 1L,
    is.character(alloc),
    length(alloc) == 1L,
    is.list(params)
  )

  structure(
    list(
      boundaries = boundaries,
      n_strata = n_strata,
      n = n,
      cv = cv,
      strata = strata,
      method = method,
      alloc = alloc,
      params = params,
      converged = converged,
      search = search
    ),
    class = c("svyplan_strata", "list")
  )
}

#' Construct a svyplan_deff object
#'
#' `components` is a named numeric vector of the multiplicative parts and
#' `notes` a parallel character vector describing each part's inputs.
#' @keywords internal
#' @noRd
.new_svyplan_deff <- function(deff, components, notes) {
  stopifnot(
    is.numeric(deff),
    length(deff) == 1L,
    !is.na(deff),
    is.finite(deff),
    deff > 0,
    is.numeric(components),
    length(components) > 0L,
    !is.null(names(components)),
    all(is.finite(components)),
    is.character(notes),
    identical(names(notes), names(components))
  )

  structure(
    as.double(deff),
    components = components,
    notes = notes,
    class = c("svyplan_deff", "numeric")
  )
}

#' Construct a svyplan_df object
#'
#' A classed numeric scalar, following `svyplan_deff`, so a planned design's
#' degrees of freedom stay usable as a plain number wherever one is
#' expected while still carrying the per-stratum and per-domain detail they
#' were counted from.
#' @keywords internal
#' @noRd
.new_svyplan_df <- function(
  df,
  n_units,
  n_strata,
  stage,
  strata = NULL,
  domains = NULL,
  method = "nominal",
  nominal = NULL
) {
  stopifnot(
    is.numeric(df),
    length(df) == 1L,
    !is.na(df),
    is.finite(df),
    is.numeric(n_units),
    length(n_units) == 1L,
    is.numeric(n_strata),
    length(n_strata) == 1L,
    is.character(stage),
    length(stage) == 1L,
    stage %in% c("psu", "element"),
    is.null(strata) || is.data.frame(strata),
    is.null(domains) || is.data.frame(domains),
    method %in% c("nominal", "satterthwaite"),
    is.null(nominal) || is.numeric(nominal)
  )

  structure(
    as.double(df),
    n_units = as.double(n_units),
    n_strata = as.integer(n_strata),
    stage = stage,
    strata = strata,
    domains = domains,
    method = method,
    nominal = nominal,
    class = c("svyplan_df", "numeric")
  )
}

#' Construct a svyplan_panel object
#'
#' It is a sibling of `svyplan_n`, not a subtype, because its headline number is
#' a recruitment count.
#' @keywords internal
#' @noRd
.new_svyplan_panel <- function(
  design,
  n_recruit,
  n_target,
  n_resp,
  n_assured,
  assured_feasible,
  target_wave,
  waves,
  prec,
  target,
  solved,
  params,
  start = NULL,
  periods = NULL,
  period_visits = NULL,
  rotation = NULL
) {
  stopifnot(
    is.character(design),
    length(design) == 1L,
    design %in% c("fixed", "rotating"),
    is.numeric(n_recruit),
    length(n_recruit) == 1L,
    is.numeric(n_target),
    length(n_target) == 1L,
    is.numeric(n_resp),
    length(n_resp) == 1L,
    is.null(n_assured) || (is.numeric(n_assured) && length(n_assured) == 1L),
    is.null(assured_feasible) ||
      (is.logical(assured_feasible) && length(assured_feasible) == 1L),
    is.data.frame(waves),
    is.list(prec),
    is.list(params),
    is.null(start) ||
      (is.character(start) &&
        length(start) == 1L &&
        start %in% c("gradual", "immediate")),
    is.null(periods) || is.data.frame(periods),
    is.null(period_visits) || is.data.frame(period_visits),
    # a start-up is a property of a rotating design, and the three fields
    # are one fact, so they arrive together or not at all
    is.null(start) == is.null(periods),
    is.null(start) == is.null(period_visits),
    is.null(start) || !identical(design, "fixed"),
    identical(design, "fixed") == is.null(rotation),
    is.null(rotation) || inherits(rotation, "svyplan_rotation")
  )
  k <- nrow(waves)

  out <- list(design = design)
  if (!is.null(start)) {
    out$start <- start
  }
  if (identical(design, "fixed")) {
    out$n_issued <- n_recruit
    out$target_wave <- target_wave
  } else {
    out$n_entrants <- n_recruit
    out$n_in_sample <- k * n_recruit
    out$n_held <- length(rotation) * n_recruit
    out$n_cohorts <- k
    out$rotation <- rotation
  }
  out$n_target <- n_target
  out$n_resp <- n_resp
  if (!is.null(n_assured)) {
    out$n_assured <- n_assured
    out$assured_feasible <- isTRUE(assured_feasible)
  }
  out$se <- prec$se
  out$moe <- prec$moe
  out$cv <- prec$cv
  out$rmoe <- prec$rmoe
  out$type <- target$type
  out$method <- target$method
  out$waves <- waves
  if (!is.null(periods)) {
    out$periods <- periods
    out$period_visits <- period_visits
  }
  out$target <- target
  # Recorded only in the forward direction, matching svyplan_prec, so a
  # result read from a recruitment carries no claim to have solved for it.
  if (!is.null(solved)) {
    out$solved <- solved
  }
  out$params <- params
  if (!is.null(solved)) {
    .check_size_range(unlist(out[grep("^n_", names(out))]))
  }

  structure(out, class = c("svyplan_panel", "list"))
}

#' Construct a svyplan_twophase object
#' @keywords internal
#' @noRd
.new_svyplan_twophase <- function(
  n,
  responding,
  cv,
  cost,
  detail,
  single_phase,
  params = list()
) {
  stopifnot(
    is.numeric(n),
    length(n) == 2L,
    is.numeric(responding),
    length(responding) == 2L,
    is.numeric(cost),
    length(cost) == 1L,
    is.data.frame(detail),
    is.list(single_phase)
  )
  .check_size_range(n)
  structure(
    list(
      n = n,
      responding = responding,
      cv = cv,
      cost = cost,
      detail = detail,
      single_phase = single_phase,
      params = params
    ),
    class = c("svyplan_twophase", "list")
  )
}
