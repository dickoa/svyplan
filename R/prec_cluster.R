#' Sampling precision for a multistage cluster allocation
#'
#' Computes the coefficient of variation of a cluster design with
#' \eqn{S \ge 2} stages from the sample size at each stage. [n_cluster()]
#' computes the stage sizes for a target or a budget.
#'
#' @param x The first argument, which selects the method:
#'   - a numeric vector of stage sizes, the same as `n`.
#'   - a data frame of indicators, one row per indicator with the stage
#'     sizes `n_1`, `take_2`, ..., `take_S` and the homogeneities `icc_1`,
#'     ..., `icc_{S-1}`, or a `deff` column that applies at those sizes.
#'   - a `svyplan_cluster` result from [n_cluster()].
#'   - a [svyplan()] profile.
#'
#'   `NULL` when `n` is given by name.
#' @param n Numeric vector of stage sizes, of length \eqn{S \ge 2}, from
#'   the outermost stage 1 to the innermost stage \eqn{S}. Unique names are
#'   kept.
#' @param ... Arguments passed to methods. An unused argument is an error.
#' @param icc Numeric vector of length `stages - 1` of stage homogeneity
#'   measures, or a `svyplan_varcomp` result.
#' @param unit_relvar Unit relvariance, as in [n_cluster()]. Without it, or
#'   a [varcomp()] result estimated from data that sets it, `cv` is `NA`.
#'   It must not be given with such a result.
#' @param p Anticipated proportion, in (0, 1), given in place of
#'   `unit_relvar`, as in [n_cluster()].
#' @param var_ratio Ratio of the unit variance of the stage component to
#'   the unit variance of the variable, default 1. A scalar gives stage 1,
#'   and deeper ratios follow `k_s = k_{s-1} * (1 - icc_{s-1})`. In a
#'   vector, an `NA` after the first entry is derived the same way. It must
#'   not be given with a [varcomp()] result.
#' @param deff Design effect not due to clustering, default 1, as in
#'   [n_cluster()].
#' @param resp_rate Expected response rate in (0, 1\], default 1. A scalar
#'   applies to the final stage, and earlier stages take 1. A vector of
#'   length `stages` gives the rate of each stage, with names as in
#'   [n_cluster()].
#' @param eligibility_rate Proportion of issued final-stage units in scope,
#'   in (0, 1\]. Default 1.
#' @param eligible_per_unit Average number of eligible units per
#'   final-stage unit, a positive number, default 1. In an indicator table,
#'   an `eligible_per_unit` column gives each row its own value, and `NA`
#'   takes this argument.
#' @param N Optional numeric vector of length `stages` of population counts
#'   from stage 1 to stage \eqn{S}, with names as in [n_cluster()].
#' @param fpc Finite population correction of the variance, as in
#'   [n_cluster()].
#' @param domains Optional character vector of the domain columns of an
#'   indicator table.
#' @param stage_cost Optional stage costs, of length `stages`, stored on the
#'   result so that [n_cluster()] can size the design again from it. Costs
#'   do not enter the precision.
#' @param plan Optional [svyplan()] object providing design defaults.
#' @param solution For a fit, the solution assessed, `"integer"` (default),
#'   the design in whole units, or `"continuous"`, the sizes before the
#'   whole-unit requirement. Not with a size given in `...`.
#'
#' @return A `svyplan_prec` object with `type = "cluster"` and the
#'   components `$se`, `$moe` and `$cv`. In the single-indicator method,
#'   `$se` and `$moe` are `NA`, and `$cv` requires `unit_relvar`. With an
#'   indicator table, `$detail` gives the precision of each indicator
#'   (`.se`, `.moe`, `.rmoe`, `.cv`). `$params$resp_rate` has one rate per
#'   stage, named `resp_rate_1`, ..., `resp_rate_{S-1}` and `resp_rate`,
#'   the names of the allocation frames. With an indicator table, these are
#'   the defaults, and the rates of each row are in `$detail`.
#'
#' @details
#' Let \eqn{n_1, \dots, n_S} be the gross stage sizes, \eqn{r_1, \dots,
#' r_S} the stage response rates, with \eqn{r_S} multiplied by
#' `eligibility_rate * eligible_per_unit`, \eqn{V} the unit relvariance
#' multiplied by `deff`,
#' and \eqn{\delta_s} and \eqn{k_s} the homogeneity and the variance ratio
#' of stage \eqn{s}. The stage variance components are
#' \eqn{R_s = V k_s \delta_s} for \eqn{s < S} and
#' \eqn{R_S = V k_{S-1}(1 - \delta_{S-1})}{R_S = V k_(S-1) (1 - delta_(S-1))}.
#' The population size per parent unit is \eqn{M_1 = N_1},
#' \eqn{M_s = N_s / N_{s-1}}{M_s = N_s / N_(s-1)} for \eqn{1 < s < S}, and
#' \eqn{M_S = N e / N_{S-1}}{M_S = N e / N_(S-1)}, with \eqn{e} equal to
#' `eligibility_rate * eligible_per_unit`. Every \eqn{M_s} is infinite
#' under `fpc = "none"`. The coefficient of variation is
#'
#' \deqn{CV = \sqrt{\sum_{s=1}^{S} \frac{R_s}{\prod_{j=1}^{s} n_j r_j}
#'   \left(1 - \frac{n_s r_s}{M_s}\right)}.}{CV = sqrt(sum_{s=1}^S (R_s / prod_{j=1}^s (n_j r_j)) (1 - n_s r_s / M_s)).}
#'
#' Under `fpc = "unit"`, every \eqn{M_s} is infinite and the sum is
#' multiplied by \eqn{1 - \prod_j n_j r_j / (N e)}{1 - prod_j (n_j r_j) / (N e)}.
#'
#' @references
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). *Practical Tools for
#' Designing and Weighting Survey Samples*, 2nd ed. Springer. Chapter 9.
#'
#' @family cluster design functions
#' @seealso [n_cluster()] for the stage sizes for a target or a budget,
#'   [varcomp()] for the variance components, [prec_multi()] for several
#'   indicators in one stage.
#'
#' @examples
#' rv <- (1 - 0.3) / 0.3
#'
#' # 50 EAs of 12 households, for a proportion near 0.3
#' res <- prec_cluster(c(50, 12), icc = 0.05, unit_relvar = rv)
#' res
#' res$cv
#'
#' # The same design with 20 households per EA
#' prec_cluster(c(50, 20), icc = 0.05, unit_relvar = rv)
#'
#' # Three and four stages
#' prec_cluster(c(50, 12, 8), icc = c(0.01, 0.05), unit_relvar = rv)
#' prec_cluster(c(15, 5, 4, 8), icc = c(0.01, 0.03, 0.06), unit_relvar = rv)
#'
#' # Round trip from n_cluster()
#' fit <- n_cluster(c(500, 50), icc = 0.05, cv = 0.05, unit_relvar = rv)
#' prec_cluster(fit)
#' prec_cluster(fit$n, icc = 0.05, unit_relvar = rv)
#'
#' # Finite population correction of each stage, applied when N is given
#' prec_cluster(c(12, 20), icc = 0.05, N = c(16, 2400), unit_relvar = rv)
#'
#' # Several indicators under one two-stage allocation
#' indicators <- data.frame(
#'   name   = c("stunting", "anemia"),
#'   p      = c(0.30, 0.10),
#'   n_1    = c(60, 60),
#'   take_2 = c(12, 12),
#'   icc_1  = c(0.02, 0.05)
#' )
#' prec_cluster(indicators)
#'
#' @export
prec_cluster <- function(x = NULL, ...) {
  if ("indicators" %in% ...names()) {
    stop(
      "pass the indicator table as the first argument: prec_cluster(indicators, ...)",
      call. = FALSE
    )
  }
  if (!missing(x)) {
    .res <- .dispatch_plan(x, "x", prec_cluster, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("prec_cluster")
}

#' @rdname prec_cluster
#' @export
prec_cluster.default <- function(
  x = NULL,
  ...,
  n = NULL,
  icc = NULL,
  unit_relvar = NULL,
  p = NULL,
  var_ratio = NULL,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  N = NULL,
  fpc = c("auto", "unit", "stage", "none"),
  stage_cost = NULL,
  plan = NULL
) {
  dots <- list(...)
  if ("indicators" %in% names(dots)) {
    stop(
      "pass the indicator table as the first argument: prec_cluster(indicators, ...)",
      call. = FALSE
    )
  }
  if ("domains" %in% names(dots)) {
    stop(
      "'domains' applies only when the first argument to prec_cluster() is an indicator data frame",
      call. = FALSE
    )
  }
  if (inherits(x, "svyplan_varcomp")) {
    stop(
      "a varcomp() result goes to 'icc', with the stage sizes as 'n', as in prec_cluster(n = c(50, 12), icc = vc)",
      call. = FALSE
    )
  }
  unnamed <- !nzchar(names(dots) %||% rep("", length(dots)))
  if (any(unnamed)) {
    stop(
      "prec_cluster() takes the stage sizes first or as 'n', and every other input by name, as in prec_cluster(c(50, 12), icc = 0.05)",
      call. = FALSE
    )
  }
  if (!is.null(x)) {
    if (!is.null(n)) {
      stop(
        "supply per-stage sample sizes either as the first argument or via 'n', not both",
        call. = FALSE
      )
    }
    n <- x
    x <- NULL
  }
  relvar_arg <- if (is.null(p)) "unit_relvar" else "p"
  if (!is.null(p)) {
    unit_relvar <- .relvar_from_p(p, unit_relvar)
    p <- NULL
    plan <- .drop_plan_relvar(plan)
  }
  fpc <- match.arg(fpc)
  n_len <- if (is.numeric(n)) length(n) else NULL
  plan <- .refuse_profile_deff(plan, "prec_cluster", missing(deff))
  plan <- .plan_for_cluster_mode(plan, FALSE, fpc, stages = n_len)
  plan <- .check_varcomp_components(
    icc,
    unit_relvar,
    var_ratio,
    plan,
    "prec_cluster()",
    relvar_arg
  )
  .plan <- .merge_plan_args(
    plan,
    prec_cluster.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(prec_cluster.default, c(.plan, dots)))
  }
  .check_unused_dots(...)
  relvar_given <- .relvar_given(unit_relvar, icc)

  if (!is.numeric(n) || length(n) < 2L) {
    stop("'n' must be a numeric vector of length >= 2", call. = FALSE)
  }
  if (anyNA(n)) {
    stop("'n' must not contain NA values", call. = FALSE)
  }
  if (any(!is.finite(n))) {
    stop("'n' must contain only finite values", call. = FALSE)
  }
  if (any(n <= 0)) {
    stop("all elements of 'n' must be positive", call. = FALSE)
  }
  n <- .reorder_n_vec(n)
  stages <- length(n)
  stage_nms <- .stage_names(stages, names(n))
  names(n) <- stage_nms

  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)
  resp_vec <- .expand_stage_resp_rate(resp_rate, stages, stage_nms)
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

  unit_relvar <- unit_relvar %||% 1
  var_ratio <- var_ratio %||% 1
  if (is.null(icc)) {
    stop("'icc' is required (directly or via plan)", call. = FALSE)
  }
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
    if (is.null(N)) .warn_frame_psu(n[[1L]], vc[["n_psu"]])
  }

  icc <- .reorder_stage_vec(.with_icc_source(icc, NULL), "icc")
  var_ratio <- .reorder_stage_vec(var_ratio, "var_ratio")
  check_icc(icc, expected_length = stages - 1L)
  check_scalar(unit_relvar, "unit_relvar")
  deff <- .check_deff_beside_icc(deff)
  .check_var_ratio(var_ratio)
  var_ratio_input <- .var_ratio_given(var_ratio, length(icc))
  var_ratio <- .expand_var_ratio(var_ratio, icc)

  if (!is.null(stage_cost)) {
    check_stage_cost(stage_cost)
    stage_cost <- .reorder_stage_cost(stage_cost)
    if (length(stage_cost) != stages) {
      stop(sprintf("'stage_cost' must have length %d", stages), call. = FALSE)
    }
    names(stage_cost) <- stage_nms
  }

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
  for (s in 2L:stages) {
    .check_expected_take(
      n[[s]],
      rates[s],
      stage_nms[s],
      if (s == stages) rate_label else sprintf("resp_rate[%d]", s)
    )
  }

  if (!is.null(pop)) {
    .check_stage_sizes(n, pop, stage_nms)
  }

  R_mat <- .stage_R_matrix(icc, unit_relvar * deff, var_ratio)
  rates_mat <- matrix(rates, nrow = 1L)
  M_mat <- matrix(pop$M %||% rep(Inf, stages), nrow = 1L)
  R_mat <- .finite_between(R_mat, M_mat, icc_source)
  cv_val <- sqrt(.stage_cv2(unname(n), R_mat, rates_mat, M_mat)[1L])

  names(icc) <- paste0("icc_", seq_len(stages - 1L))
  names(var_ratio) <- paste0("var_ratio_", seq_len(stages - 1L))
  if (!relvar_given) {
    cv_val <- NA_real_
  }
  params <- list(
    n = n,
    icc = icc,
    unit_relvar = if (relvar_given) unit_relvar,
    var_ratio = var_ratio,
    resp_rate = .name_stage_resp_rate(resp_vec),
    stages = stages
  )
  if (deff != 1) {
    params$deff <- deff
  }
  if (eligibility_rate != 1) {
    params$eligibility_rate <- eligibility_rate
  }
  if (eligible_per_unit != 1) {
    params$eligible_per_unit <- eligible_per_unit
  }
  if (!is.null(stage_cost)) {
    params$stage_cost <- stage_cost
  }
  if (!is.null(pop)) {
    params$fpc <- fpc_resolved
    params$N <- pop$N
  }
  if (anyNA(var_ratio_input)) {
    params$var_ratio_input <- var_ratio_input
  }
  params$icc_source <- icc_source

  .warn_single_psu(n[[1L]], params[["N"]][1L])
  .new_svyplan_prec(
    se = NA_real_,
    moe = NA_real_,
    cv = cv_val,
    type = "cluster",
    params = params
  )
}

#' @rdname prec_cluster
#' @export
prec_cluster.svyplan_cluster <- function(x, ..., solution = "integer") {
  .refuse_solution(!missing(solution) && "n" %in% names(list(...)))
  solution <- .match_solution(solution, several = FALSE)
  if (!is.null(x[["indicators"]])) {
    return(.prec_cluster_from_indicator_fit(x, list(...), solution))
  }
  .prec_cluster_from_fit(x, list(...), solution)
}

#' Read a single-indicator cluster allocation back as precision
#' @keywords internal
#' @noRd
.prec_cluster_from_fit <- function(x, dots, solution = "integer") {
  p <- x$params
  if (!"n" %in% names(dots)) {
    x <- .solution_view(x, solution)
  }
  args <- list(
    n = x$n,
    icc = .with_icc_source(p$icc, p[["icc_source"]]),
    unit_relvar = p$unit_relvar,
    var_ratio = p[["var_ratio_input"]] %||% p$var_ratio,
    deff = p[["deff"]] %||% 1,
    resp_rate = p[["resp_rate"]] %||% 1,
    eligibility_rate = p[["eligibility_rate"]] %||% 1,
    eligible_per_unit = p[["eligible_per_unit"]] %||% 1,
    stage_cost = p$stage_cost,
    N = p[["N"]],
    fpc = p[["fpc"]] %||% "auto"
  )
  out <- do.call(
    prec_cluster.default,
    .roundtrip_args(args, dots, prec_cluster.default)
  )
  if (!is.null(p$budget)) {
    out$params$budget <- p$budget
  }
  if (!is.null(p$stage_n)) {
    out$params$stage_n <- p$stage_n
  }
  if (!is.null(p$fixed_cost)) {
    out$params$fixed_cost <- p$fixed_cost
  }
  if (!is.null(p[["control"]])) {
    out$params$control <- p[["control"]]
  }
  .mark_solution(out, dots, solution)
}

#' Refuse scalar inputs that the indicator frame carries per row
#' @keywords internal
#' @noRd
.check_prec_cluster_indicator_args <- function(n, icc, unit_relvar, var_ratio) {
  cols <- c(
    n = "n_1",
    icc = "icc_1",
    unit_relvar = "unit_relvar",
    var_ratio = "var_ratio_1"
  )
  supplied <- !vapply(
    list(n = n, icc = icc, unit_relvar = unit_relvar, var_ratio = var_ratio),
    is.null,
    logical(1L)
  )
  if (any(supplied)) {
    .stop_carried_by_column(names(cols)[supplied], cols)
  }
  invisible(TRUE)
}

#' Read a several-indicators cluster allocation back as precision
#' @keywords internal
#' @noRd
.prec_cluster_from_indicator_fit <- function(x, dots, solution = "integer") {
  x <- .solution_view(x, solution)
  tgt <- x$indicators
  stages <- x$stages
  stage_nms <- names(x$n) %||% paste0("stage_", seq_len(stages))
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
  tgt$cv <- NULL
  tgt$moe <- NULL
  stage_n <- x$n
  tgt$n_1 <- unname(stage_n[1L])
  for (s in 2L:stages) {
    tgt[[paste0("take_", s)]] <- unname(stage_n[s])
  }

  dom_cols <- x$params$domain_cols %||% character(0)
  if (!is.null(x$domains) && length(dom_cols) > 0L) {
    dom <- x$domains
    tgt_key <- .domain_key(tgt, dom_cols)
    dom_key <- .domain_key(dom, dom_cols)
    dom_idx <- match(tgt_key, dom_key)
    tgt$n_1 <- dom[[stage_nms[1L]]][dom_idx]
    for (s in 2L:stages) {
      tgt[[paste0("take_", s)]] <- dom[[stage_nms[s]]][dom_idx]
    }
  }

  args <- list(
    indicators = tgt,
    stages = stages,
    stage_cost = x$params$stage_cost,
    domain_cols = dom_cols,
    fpc = x$params[["fpc"]] %||% "auto",
    N_arg = x$params[["N"]],
    deff = x$params[["deff"]] %||% 1,
    resp_rate = x$params[["resp_rate"]] %||% 1,
    eligibility_rate = x$params[["eligibility_rate"]] %||% 1,
    eligible_per_unit = x$params[["eligible_per_unit"]] %||% 1
  )
  allowed <- c(
    "stage_cost",
    "domains",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit"
  )
  dot_names <- names(dots) %||% rep("", length(dots))
  unknown <- setdiff(dot_names, allowed)
  if (length(unknown) > 0L || any(!nzchar(dot_names))) {
    do.call(.check_unused_dots, dots)
  }
  if ("stage_cost" %in% names(dots)) {
    check_stage_cost(dots$stage_cost)
    override_cost <- .reorder_stage_cost(dots$stage_cost)
    if (length(override_cost) != stages) {
      stop(sprintf("'stage_cost' must have length %d", stages), call. = FALSE)
    }
    args$stage_cost <- override_cost
  }
  if ("domains" %in% names(dots)) {
    if (
      !is.null(dots$domains) &&
        (!is.character(dots$domains) ||
          anyNA(dots$domains) ||
          any(!dots$domains %in% names(tgt)))
    ) {
      stop("'domains' must name columns in indicators", call. = FALSE)
    }
    args$domain_cols <- dots$domains %||% character(0)
  }
  if ("deff" %in% names(dots)) {
    args$deff <- dots$deff
  }
  if ("resp_rate" %in% names(dots)) {
    args$resp_rate <- .expand_stage_resp_rate(
      dots$resp_rate,
      stages,
      stage_nms
    )
  }
  if ("eligibility_rate" %in% names(dots)) {
    check_resp_rate(dots$eligibility_rate, "eligibility_rate")
    args$eligibility_rate <- dots$eligibility_rate
  }
  if ("eligible_per_unit" %in% names(dots)) {
    check_eligible_per_unit(dots$eligible_per_unit)
    args$eligible_per_unit <- dots$eligible_per_unit
  }
  res <- do.call(.prec_multi_cluster, args)
  for (p in c(
    "budget",
    "stage_n",
    "joint",
    "allocation",
    "fixed_cost",
    "min_n_domain",
    "mode",
    "control"
  )) {
    if (!is.null(x$params[[p]])) res$params[[p]] <- x$params[[p]]
  }
  res$params$cv_target <- x$indicators$cv
  .mark_solution(res, dots, solution)
}
