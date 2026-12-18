#' Precision of a stratified allocation
#'
#' Computes the expected precision of given stratum sample sizes, for the
#' whole population and for each domain. [n_alloc()] computes the
#' allocation for a target.
#'
#' @param frame For the default method, a data frame with one row per
#'   stratum, as in [n_alloc()]. For the `svyplan_alloc` method, a result
#'   from [n_alloc()]. A joint allocation from [n_alloc_joint()] is assessed
#'   by [prec_alloc_joint()].
#' @param n Numeric vector of stratum sample sizes in issued units, in the
#'   row order of `frame` or named by `frame$stratum` with every stratum
#'   once. Under every `fpc`, an entry must not exceed the `N` of its
#'   stratum or, when the frame gives `N_1`, `N_1` times the product of the
#'   takes of the stratum.
#' @param ... Arguments passed to methods. An unused argument is an error.
#' @param solution For a fit, the solution assessed, `"integer"` (default),
#'   the design in whole units, or `"continuous"`, the sizes before the
#'   whole-unit requirement. Not with sizes given in `...`.
#' @param domains Character vector of columns of `frame` that define
#'   domains, or `NULL` (default).
#' @param alpha Significance level, default 0.05.
#' @param deff Design effect, a positive number, one value or one per row
#'   of `frame`.
#' @param resp_rate Expected response rate among eligible units, in
#'   (0, 1\].
#' @param eligibility_rate Proportion of issued units in scope, in (0, 1\].
#' @param eligible_per_unit Average number of eligible units per sampled
#'   unit, a positive number. These four arguments combine with the columns
#'   of `frame` of the same name as in [n_alloc()].
#' @param df Degrees of freedom of the interval quantile, or `NULL`
#'   (default) for the normal quantile.
#' @param unit_cost Cost per sampled unit, a scalar or one value per row of
#'   `frame`.
#' @param min_n_stratum,max_n_stratum Bounds on the issued units of each
#'   stratum, in the forms of [n_alloc()]. Ceilings apply to element frames
#'   only.
#' @param fpc Finite population correction, `"unit"` (default), `"stage"`
#'   or `"none"`, as in [n_alloc()].
#' @param plan Optional [svyplan()] profile with design defaults.
#'
#' @return A `svyplan_prec` object with `type = "alloc"`, the precision of
#'   the whole population `se`, `moe`, `cv` and `rmoe`, the stratum table
#'   `$detail` with the columns of [n_alloc()], and `$domains` when
#'   `domains` is set.
#'
#' @details
#' Let \eqn{N_h} be the size of stratum \eqn{h}, \eqn{S_h} its standard
#' deviation, \eqn{\mu_h} its mean, \eqn{d_h} its design effect, \eqn{r_h}
#' its response rate, \eqn{e_h} its product
#' `eligibility_rate * eligible_per_unit`,
#' \eqn{\lambda_h = r_h e_h}{lambda_h = r_h e_h} and
#' \eqn{W_h = N_h e_h / \sum_g N_g e_g}{W_h = N_h e_h / sum_g N_g e_g} its
#' share of the eligible population. On an element frame under
#' `fpc = "unit"`, the variance of the estimated mean is
#'
#' \deqn{V = \sum_h W_h^2 \frac{S_h^2 d_h}{n_h\lambda_h}\Big(1 - \frac{n_h\lambda_h}{N_h e_h}\Big),}{V = sum_h W_h^2 S_h^2 d_h / (n_h lambda_h) (1 - n_h lambda_h / (N_h e_h)),}
#'
#' without the last factor under `fpc = "none"`. `se` is
#' \eqn{\sqrt V}{sqrt(V)}, and `cv` divides it by the absolute value of
#' the population mean \eqn{\sum_h W_h \mu_h}{sum_h W_h mu_h}. On a cluster frame under
#' `fpc = "unit"`, \eqn{S_h^2} is multiplied by the clustering component of
#' the stratum, computed as in [design_effect()]. Under `fpc = "stage"`, the
#' variance of each stratum has the stage form of [prec_cluster()], with a
#' correction at every stage. The precision of a stratum in `$detail` is
#' the precision of the mean of that stratum, without the weight
#' \eqn{W_h}.
#'
#' For a fitted allocation, `prec_alloc()` assesses its integer solution by
#' default, the whole sizes at the whole takes of a cluster frame, and its
#' continuous sizes and takes with `solution = "continuous"`.
#'
#' When a bound of the strata is set, by an argument or by a column
#' `min_n_stratum`, `max_n_stratum`, `max_weight`, `min_weight` or
#' `take_all`, `detail$.within_bounds` reports whether each size is within
#' it, and `.bound_source` names the bound that a size does not meet. The
#' precision uses the given sizes and the population sizes in both cases. A
#' bound that no size can satisfy, such as a floor above the stratum
#' population, is an error, as in [n_alloc()].
#'
#' @family stratified design functions
#' @seealso [n_alloc()] for the allocation for a target, and
#'   [prec_alloc_joint()] for a joint allocation.
#'
#' @examples
#' frame <- data.frame(
#'   stratum = c("A", "B", "C"),
#'   N = c(4000, 3000, 3000),
#'   sd = c(10, 15, 8),
#'   mean = c(50, 60, 55)
#' )
#' fit <- n_alloc(frame, n = 600)
#' prec_alloc(fit)
#' prec_alloc(frame, n = c(200, 200, 200))
#'
#' cluster <- transform(frame, N_1 = N / 20, take_2 = 10, icc_1 = 0.05,
#'                      cost_1 = 50, cost_2 = 1)
#' fit <- n_alloc(cluster, n = 600)
#' prec_alloc(fit, solution = "continuous")
#'
#' @export
prec_alloc <- function(frame, ...) {
  if (!missing(frame)) {
    .res <- .dispatch_plan(frame, "frame", prec_alloc.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("prec_alloc")
}

#' @rdname prec_alloc
#' @export
prec_alloc.default <- function(
  frame,
  n = NULL,
  ...,
  domains = NULL,
  alpha = 0.05,
  deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  df = NULL,
  unit_cost = NULL,
  min_n_stratum = NULL,
  max_n_stratum = NULL,
  fpc = c("unit", "stage", "none"),
  plan = NULL
) {
  .plan <- .merge_plan_args(
    plan,
    prec_alloc.default,
    match.call(),
    environment()
  )
  if (!is.null(.plan)) {
    return(do.call(prec_alloc.default, c(.plan, list(...))))
  }
  frame <- .check_table_columns(frame, "'frame'")
  .check_alloc_joint_args(list(...), "prec_alloc_joint()")
  .check_unused_dots(...)
  .refuse_unnumbered_stage_columns(frame, "frame")
  .refuse_argument_beside_column(
    frame,
    resp_rate = resp_rate,
    deff = deff,
    eligibility_rate = eligibility_rate,
    eligible_per_unit = eligible_per_unit
  )
  fpc <- match.arg(fpc)
  check_alpha(alpha)

  prep <- .alloc_prepare_frame(
    frame,
    domains = domains,
    unit_cost = unit_cost,
    deff = deff,
    resp_rate = resp_rate,
    fpc = fpc,
    eligibility_rate = eligibility_rate,
    eligible_per_unit = eligible_per_unit
  )
  deff_arg <- deff
  resp_rate_arg <- resp_rate
  deff <- prep$deff_h
  resp_rate <- prep$resp_rate_h
  H <- length(prep$N_h)
  min_n_stratum <- .resolve_min_n_stratum(min_n_stratum, frame)
  max_n_stratum <- .resolve_max_n_stratum(max_n_stratum, frame)
  has_ceiling <- any(!is.na(max_n_stratum))
  if (has_ceiling && isTRUE(prep$cluster)) {
    stop("'max_n_stratum' applies to element frames only", call. = FALSE)
  }
  if (isTRUE(prep$cluster)) {
    .refuse_min_weight(frame)
  }
  has_bounds <- has_ceiling ||
    any(!is.na(min_n_stratum)) ||
    any(!is.na(prep$max_weight)) ||
    any(!is.na(prep$min_weight)) ||
    any(prep$take_all)
  n <- .align_stratum_vector(n, prep$stratum, "n")
  if (!is.numeric(n) || anyNA(n) || any(!is.finite(n)) || length(n) != H) {
    stop(
      "'n' must be a finite numeric vector with length nrow(frame)",
      call. = FALSE
    )
  }
  if (any(n <= 0)) {
    stop("all 'n' elements must be positive", call. = FALSE)
  }
  over <- n - prep$N_h > pmin(1e-9 * prep$N_h, 1e-6)
  if (any(over)) {
    stop(
      sprintf(
        "'n' exceeds the population bound for stratum: %s",
        paste(prep$label[over], collapse = ", ")
      ),
      call. = FALSE
    )
  }
  prep <- .cluster_take_rise(prep, n)
  if (isTRUE(prep$cluster) && !is.null(prep$N_psu_h)) {
    cap <- prep$N_psu_h * prep$take_prod_h
    over <- !is.na(cap) & n - cap > pmin(1e-9 * cap, 1e-6)
    if (any(over)) {
      stop(
        sprintf(
          "'n' requires more PSUs than 'N_1' at its takes for stratum: %s",
          paste(prep$label[over], collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }
  psu_cap <- if (isTRUE(prep$cluster) && !is.null(prep$N_psu_h)) {
    pmin(prep$N_psu_h, .alloc_psu_room(prep)) * prep$take_prod_h
  }
  lower <- rep(NA_real_, H)
  upper <- pmin(prep$N_h, psu_cap %||% Inf)
  if (has_bounds) {
    bounds <- .alloc_bounds(
      prep$N_h,
      prep$max_weight,
      prep$take_all,
      min_n_stratum = min_n_stratum,
      max_n_stratum = max_n_stratum,
      psu_cap = psu_cap,
      step = prep$step_h,
      stratum = prep$label,
      min_weight = prep$min_weight
    )
    lower <- bounds$m_h
    upper <- bounds$M_h
    prep$m_src <- bounds$m_src
    prep$M_src <- bounds$M_src
  }

  metrics <- .alloc_metrics(
    N_h = prep$N_h,
    N_pop = .alloc_scope_N(prep),
    S_h = prep$S_h,
    mean_h = prep$mean_h,
    n_h = n,
    alpha = alpha,
    deff = deff,
    resp_rate = resp_rate,
    cost_h = prep$cost_h,
    df = df,
    N_fpc = prep$N_fpc_h
  )

  detail <- .alloc_detail(
    prep = prep,
    n_h = n,
    m_h = lower,
    M_h = upper,
    resp_rate = resp_rate,
    deff = deff,
    lo_i = rep(0, H),
    hi_i = floor(prep$N_h + 1e-9),
    metrics = metrics,
    strict_steps = FALSE
  )
  if (has_bounds) {
    detail$.within_bounds <- n >= lower - 1e-8 & n <= upper + 1e-8
    out_of <- !detail$.within_bounds
    detail$.bound_source[out_of] <- ifelse(
      n[out_of] < lower[out_of],
      prep$m_src[out_of],
      prep$M_src[out_of]
    )
  }
  .alloc_warn_psu_room(prep, detail)
  domain_summary <- .alloc_domain_summary(
    prep = prep,
    n_h = n,
    alpha = alpha,
    deff = deff,
    resp_rate = resp_rate,
    df = df
  )

  carried <- .alloc_carry_labels(detail, frame)
  detail <- carried$detail
  detail <- detail[setdiff(names(detail), c("n_int", "n_1_int"))]
  computed <- names(detail) %in% c("weight", "n_eff", "n_1")
  names(detail)[computed] <- paste0(".", names(detail)[computed])

  .new_svyplan_prec(
    se = metrics$se,
    moe = metrics$moe,
    cv = metrics$cv,
    rmoe = metrics$rmoe,
    type = "alloc",
    params = list(
      frame = frame,
      n = n,
      alpha = alpha,
      fpc = fpc,
      deff = deff_arg,
      resp_rate = resp_rate_arg,
      eligibility_rate = if (!identical(eligibility_rate, 1)) eligibility_rate,
      eligible_per_unit = if (!identical(eligible_per_unit, 1)) {
        eligible_per_unit
      },
      df = df,
      cost_h = prep$cost_h,
      min_n_stratum = min_n_stratum,
      max_n_stratum = max_n_stratum,
      domain_cols = prep$domain_cols,
      domain_idx = prep$domain_idx,
      strata_keys = carried$keys,
      achieved = list(n = sum(n), cv = metrics$cv, cost = metrics$cost)
    ),
    detail = detail,
    domains = domain_summary
  )
}

#' @rdname prec_alloc
#' @export
prec_alloc.svyplan_alloc <- function(frame, ..., solution = "integer") {
  obj <- frame
  dots_in <- list(...)
  .refuse_solution(!missing(solution) && "n" %in% names(dots_in))
  solution <- .match_solution(solution, several = FALSE)
  whole <- identical(solution, "integer") && !"n" %in% names(dots_in)
  p <- obj$params
  n_h <- if (whole) obj$integer$detail$.n else p$n_h %||% obj$detail$.n
  if (is.null(n_h)) {
    stop(
      "allocation detail does not contain stratum sample sizes",
      call. = FALSE
    )
  }

  ## Assess at the searched takes, and keep the sizing frame for inversion.
  take <- .alloc_take_override(p$frame, list(...), .alloc_is_cluster(p$frame))
  sizing <- take$frame
  searched <- p$searched_takes
  if (whole && .alloc_is_cluster(p$frame)) {
    di <- obj$integer$detail
    cols <- grep("^\\.take_[0-9]+$", names(di), value = TRUE)
    searched <- as.matrix(di[cols])
    colnames(searched) <- substring(cols, 2L)
  }
  if (!is.null(searched)) {
    searched <- searched[,
      setdiff(
        colnames(searched),
        grep("^take_[0-9]+$", names(list(...)), value = TRUE)
      ),
      drop = FALSE
    ]
  }
  args <- list(
    frame = .alloc_frame_at_takes(sizing, searched),
    n = n_h,
    domains = p$domain_cols,
    alpha = p$alpha,
    deff = p$deff,
    resp_rate = p$resp_rate,
    eligibility_rate = p[["eligibility_rate"]] %||% 1,
    eligible_per_unit = p[["eligible_per_unit"]] %||% 1,
    df = p$df,
    min_n_stratum = p[["min_n_stratum"]],
    max_n_stratum = p[["max_n_stratum"]]
  )
  if (!.alloc_is_cluster(p$frame)) {
    args$unit_cost <- p$cost_h
  }
  args$fpc <- p$fpc %||% "unit"
  out <- do.call(
    prec_alloc.default,
    .roundtrip_args(args, take$dots, prec_alloc.default)
  )
  out$params$alloc <- p$alloc
  out$params$alloc_q <- p$alloc_q
  out$params$min_n_domain <- p[["min_n_domain"]]
  if (length(p[["n"]]) > 1L) {
    out$params$domain_totals <- TRUE
  }
  out$params$control <- p[["control"]]
  if (!is.null(searched) && ncol(searched) > 0L) {
    out$params$frame <- sizing
    if (!whole) {
      out$params$searched_takes <- searched
    }
  }
  take_nms <- grep("^take_[0-9]+$", names(dots_in), value = TRUE)
  .mark_solution(out, dots_in, solution, c("n", take_nms))
}

#' @rdname prec_alloc
#' @export
prec_alloc.svyplan_alloc_joint <- function(frame, ...) {
  stop(
    "use prec_alloc_joint() for a svyplan_alloc_joint object from n_alloc_joint()",
    call. = FALSE
  )
}
