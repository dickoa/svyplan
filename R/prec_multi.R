#' Precision for several indicators
#'
#' Computes the standard error, margin of error and coefficient of
#' variation of several indicators at given sample sizes, overall or by
#' domain. This is the inverse of [n_multi()].
#'
#' @param indicators For the default method, a data frame with one row per
#'   indicator, in the format of [n_multi()], with a required `n` column
#'   that gives the sample size of each row. Each row gives one estimand,
#'   `p`, `var` or `sd`, or `r` with `cv_num`, `cv_den` and
#'   `component_cor`. Details lists every column.
#'
#'   For a `svyplan_n` object, a result of [n_multi()]. Each row is assessed
#'   at the size the result sets: the common `n`, the size of its domain, or
#'   under natural domain sampling the expected yield `n * share`. Rows with
#'   only a respondent floor are left out, because they have no precision.
#' @param ... Arguments passed to methods. An unused argument is an error.
#' @param solution For a fit, the solution assessed, `"integer"` (default),
#'   the design in whole units, or `"continuous"`, the sizes before the
#'   whole-unit requirement.
#' @param domains Character vector of the columns of `indicators` that
#'   define the domains, or `NULL` (default) for none. The domain columns
#'   are kept in the result, for the conversion back to [n_multi()], so none
#'   can be called `name` or start with a dot.
#' @param prop_method Interval method for proportion rows, one of `"wald"`
#'   (default), `"wilson"`, `"logodds"` or `"beta"`, as in [prec_prop()]. A
#'   `prop_method` column overrides it row by row.
#' @param resp_rate Default response rate among eligible ultimate units, in
#'   (0, 1\], for rows whose `resp_rate` column is absent or `NA`. The
#'   nonresponse section of [svyplan-package] defines the rate.
#' @param eligibility_rate Default share of issued units that are in scope,
#'   in (0, 1\], for rows whose `eligibility_rate` column is absent or `NA`.
#' @param eligible_per_unit Default number of eligible units per sampled
#'   unit, positive and possibly above 1, for rows whose `eligible_per_unit`
#'   column is absent or `NA`. [n_multi()] describes the column.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_prec` object whose `$detail` data frame gives the
#'   precision of each row, `.se`, `.moe`, `.rmoe` and `.cv`. `.rmoe` is
#'   `.moe` relative to the estimand of the row, `p` for a proportion,
#'   `abs(mean)` for a mean and `abs(r)` for a ratio, and `NA` for a mean row
#'   without `mean`. The domain columns come first, so each row can be
#'   joined to its domain.
#'
#' @details
#' `prec_multi()` computes the precision of proportion rows as
#' [prec_prop()] does, of mean rows as [prec_mean()] does and of ratio rows
#' as [prec_ratio()] does. The table has the format of [n_multi()], which
#' describes how to build it, with an `n` column in place of the target:
#'
#' ```r
#' indicators <- data.frame(
#'   name = c("stunting", "vaccination", "anemia"),
#'   p    = c(0.30, 0.70, 0.10),
#'   n    = c(400, 400, 400)
#' )
#' ```
#'
#' ## Column reference
#'
#' \describe{
#'   \item{`name`}{Indicator label, optional.}
#'   \item{`p`}{Anticipated proportion, in (0, 1). One of `p`, `var` and
#'     `r` per row.}
#'   \item{`var`, `sd`}{Population variance or standard deviation, for a
#'     mean. One of `p`, `var` and `r` per row.}
#'   \item{`mean`}{Population mean. Without it, the `.cv` and `.rmoe` of a
#'     mean row are `NA`, because the coefficient of variation is
#'     `SE / abs(mean)`.}
#'   \item{`r`}{Anticipated ratio of two means, assessed as in
#'     [prec_ratio()]. It requires `cv_num`, `cv_den` and `component_cor`.
#'     Its `unit_relvar` is derived from those moments, and a value given in
#'     that column must agree with them.}
#'   \item{`cv_num`, `cv_den`}{Coefficients of variation of the numerator
#'     and the denominator of a ratio row, strictly positive.}
#'   \item{`component_cor`}{Correlation between the numerator and the
#'     denominator of a ratio row across units, in \eqn{[-1, 1]}.}
#'   \item{`n`}{Sample size to assess, required, one value per row.}
#'   \item{`alpha`}{Significance level, 0.05 by default. `2 * pnorm(-2)`
#'     gives the multiplier of 2 that the DHS and MICS manuals use in place
#'     of 1.96.}
#'   \item{`deff`}{Design effect, 1 by default.}
#'   \item{`N`}{Population size, `Inf` by default.}
#'   \item{`prop_method`}{Interval method of a proportion row, `"wald"`,
#'     `"wilson"`, `"logodds"` or `"beta"`.}
#'   \item{`df`}{Degrees of freedom of the variance estimator, typically
#'     the number of sampled PSUs minus the number of strata, as
#'     [design_df()] computes them. A value replaces the normal quantile of
#'     the row with a t quantile, for proportion and mean rows alike. `NA`
#'     (default) keeps the normal quantile.}
#'   \item{`resp_rate`}{Response rate at the ultimate unit, 1 by default.
#'     The response of a stage, `resp_rate_1` to `resp_rate_{S-1}`, is a
#'     column of [prec_cluster()].}
#'   \item{`eligibility_rate`}{Share of the issued units of the row that are
#'     in scope, in (0, 1\]. `NA` takes the `eligibility_rate` argument.}
#'   \item{`eligible_per_unit`}{Number of eligible units per sampled unit
#'     for the estimate of the row, as in [prec_prop()] and [prec_mean()].
#'     The several-indicators mode of [prec_cluster()] reads the same
#'     column.}
#' }
#'
#' `min_cases` and `min_respondents` are sizing floors, so they are an
#' error here and belong to [n_multi()].
#'
#' ## A domain that takes most of its PSUs
#'
#' A `deff` column represents the clustering of a design whose first stage
#' is treated as drawn with replacement, and `N` corrects for the units
#' only. The number of PSUs in a domain is not an input, so a sample that
#' takes most of the PSUs of a small domain is assessed as a few PSUs among
#' many. [prec_alloc()] reads `N_1` in the frame and, with `fpc = "stage"`,
#' applies the correction at each stage, as the Details of [n_alloc()]
#' describe.
#'
#' @family multi-indicator functions
#' @seealso [n_multi()] for the inverse, [prec_cluster()] for a multistage
#'   cluster design over the same table, [prec_alloc()] for a stratified
#'   allocation over the population and its domains, and [prec_prop()] and
#'   [prec_mean()] for one indicator.
#'
#' @examples
#' # Precision of three indicators at n = 400
#' indicators <- data.frame(
#'   name = c("stunting", "vaccination", "anemia"),
#'   p    = c(0.30, 0.70, 0.10),
#'   n    = c(400, 400, 400)
#' )
#' prec_multi(indicators)
#'
#' # Wilson precision for a rare proportion
#' prec_multi(data.frame(p = 0.05, n = 400), prop_method = "wilson")
#'
#' @export
prec_multi <- function(indicators, ...) {
  if (!missing(indicators)) {
    .res <- .dispatch_plan(indicators, "indicators", prec_multi.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("prec_multi")
}

#' @rdname prec_multi
#' @export
prec_multi.default <- function(
  indicators,
  ...,
  domains = NULL,
  prop_method = c("wald", "wilson", "logodds", "beta"),
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  plan = NULL
) {
  .refuse_alloc_object(indicators, "prec_multi", "multi")
  indicators <- .plan_fill_columns(
    indicators,
    plan,
    c("alpha", "N", "deff", "df"),
    "prec_multi"
  )
  merged <- .merge_plan_args(
    plan,
    prec_multi.default,
    match.call(),
    environment()
  )
  if (!is.null(merged)) {
    return(do.call(prec_multi.default, c(merged, list(...))))
  }
  indicators <- .check_table_columns(
    indicators,
    "'indicators'",
    "indicators",
    domains
  )
  .check_multi_split_args(list(...), "prec_cluster(<table>, ...)")
  .check_unused_dots(...)
  .refuse_unnumbered_stage_columns(indicators, "indicators")
  # An unresolved default arrives either as a missing argument or, through
  # the plan-merge path, as the full choice vector itself.
  if (identical(prop_method, c("wald", "wilson", "logodds", "beta"))) {
    prop_method <- "wald"
  }
  if (
    !is.character(prop_method) ||
      length(prop_method) != 1L ||
      is.na(prop_method) ||
      !prop_method %in% c("wald", "wilson", "logodds", "beta")
  ) {
    stop(
      "'prop_method' must be one of 'wald', 'wilson', 'logodds', or 'beta'",
      call. = FALSE
    )
  }
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_eligible_per_unit(eligible_per_unit)

  if (!is.data.frame(indicators) || nrow(indicators) == 0L) {
    stop("'indicators' must be a non-empty data frame", call. = FALSE)
  }

  indicators <- .indicators_var_from_sd(indicators, domains)
  .check_indicator_columns(
    indicators,
    domains,
    eligible = TRUE,
    context = "prec_multi()"
  )
  .check_resp_rate_column(indicators, FALSE)
  .stop_min_cases_column(
    indicators,
    "prec_multi() computes the precision of given sizes. A floor is a sizing constraint of n_multi()"
  )

  if (!"n" %in% names(indicators)) {
    stop(
      "'indicators' must contain an 'n' column for prec_multi",
      call. = FALSE
    )
  }
  if (!is.null(domains)) {
    if (!is.character(domains) || anyNA(domains)) {
      stop("'domains' must be a character vector without NAs", call. = FALSE)
    }
    missing_cols <- setdiff(domains, names(indicators))
    if (length(missing_cols) > 0L) {
      stop(
        sprintf(
          "domain column(s) not found in indicators: %s",
          paste(sQuote(missing_cols), collapse = ", ")
        ),
        call. = FALSE
      )
    }
  }
  domain_cols <- domains %||% character(0)
  .prec_multi_simple(
    indicators,
    prop_method = prop_method,
    resp_rate = resp_rate,
    eligibility_rate = eligibility_rate,
    eligible_per_unit = eligible_per_unit,
    domain_cols = domain_cols
  )
}

#' Row labels of an assessed indicator table
#'
#' The `name` column, or row numbers when the table has none.
#' @keywords internal
#' @noRd
.prec_multi_labels <- function(indicators) {
  if ("name" %in% names(indicators)) {
    indicators$name
  } else {
    seq_len(nrow(indicators))
  }
}

#' Put the domain columns of an indicator table before its precision rows
#'
#' Without them a row of `$detail` can be matched back to its domain only by
#' position, which a reordered table breaks.
#' @keywords internal
#' @noRd
.with_domain_keys <- function(detail, indicators, domain_cols) {
  if (length(domain_cols) == 0L) {
    return(detail)
  }
  keys <- as.data.frame(indicators)[, domain_cols, drop = FALSE]
  rownames(keys) <- NULL
  cbind(keys, detail)
}

#' @keywords internal
#' @noRd
.prec_multi_simple <- function(
  indicators,
  prop_method = "wald",
  resp_rate = 1,
  eligibility_rate = 1,
  eligible_per_unit = 1,
  domain_cols = character(0)
) {
  if (!"alpha" %in% names(indicators)) {
    indicators$alpha <- 0.05
  }
  if (!"deff" %in% names(indicators)) {
    indicators$deff <- 1
  }
  if (!"N" %in% names(indicators)) {
    indicators$N <- Inf
  }
  if (!"resp_rate" %in% names(indicators)) {
    indicators$resp_rate <- resp_rate
  } else {
    indicators$resp_rate[is.na(indicators$resp_rate)] <- resp_rate
  }
  if (!"prop_method" %in% names(indicators)) {
    indicators$prop_method <- prop_method
  } else {
    indicators$prop_method[is.na(indicators$prop_method)] <- prop_method
  }
  if (!"df" %in% names(indicators)) {
    indicators$df <- NA_real_
  }
  indicators <- .fill_eligible_per_unit(indicators, eligible_per_unit)
  indicators <- .fill_eligibility_rate(indicators, eligibility_rate)

  .validate_common_columns(indicators)

  has_p <- "p" %in% names(indicators)
  has_var <- "var" %in% names(indicators)
  is_ratio <- .is_ratio_row(indicators)
  .check_ratio_rows(indicators, sizing = FALSE)
  if (!has_p && !has_var && !any(is_ratio)) {
    stop("'indicators' must contain a 'p', 'var', or 'r' column", call. = FALSE)
  }
  # Exactly one estimand per row, the same rule n_multi() applies, so a table
  # the sizing path refuses cannot be evaluated by the precision path.
  .check_estimand_markers(indicators)

  if (has_p) {
    p_vals <- indicators$p[!is.na(indicators$p)]
    if (any(p_vals <= 0 | p_vals >= 1)) {
      stop("all 'p' values must be in (0, 1)", call. = FALSE)
    }
  }
  if (has_var) {
    var_vals <- indicators$var[!is.na(indicators$var)]
    if (any(var_vals <= 0) || any(!is.finite(var_vals))) {
      stop("all 'var' values must be positive and finite", call. = FALSE)
    }
  }
  if ("mean" %in% names(indicators)) {
    mean_vals <- indicators$mean[!is.na(indicators$mean)]
    if (any(!is.finite(mean_vals))) {
      stop("'mean' values must be finite", call. = FALSE)
    }
  }
  method_vals <- indicators$prop_method[!is.na(indicators$prop_method)]
  bad_methods <- !method_vals %in% c("wald", "wilson", "logodds", "beta")
  if (any(bad_methods)) {
    stop(
      "'prop_method' values must be one of 'wald', 'wilson', 'logodds', or 'beta'",
      call. = FALSE
    )
  }

  nr <- nrow(indicators)
  has_mean <- "mean" %in% names(indicators)

  row_labels <- if ("name" %in% names(indicators)) {
    indicators$name
  } else {
    paste("indicator", seq_len(nr))
  }
  .check_gross_n(indicators$n, indicators$N, label = row_labels)
  elig <- .indicator_rate(indicators, "eligible_per_unit", nr)
  scope <- .indicator_rate(indicators, "eligibility_rate", nr)

  se_vec <- numeric(nr)
  moe_vec <- numeric(nr)
  cv_vec <- numeric(nr)

  for (i in seq_len(nr)) {
    is_prop <- has_p && !is.na(indicators$p[i])

    if (is_ratio[i]) {
      res_i <- prec_ratio.default(
        r = indicators$r[i],
        n = indicators$n[i],
        cv_num = indicators$cv_num[i],
        cv_den = indicators$cv_den[i],
        component_cor = indicators$component_cor[i],
        alpha = indicators$alpha[i],
        N = indicators$N[i],
        deff = indicators$deff[i],
        resp_rate = indicators$resp_rate[i],
        eligibility_rate = scope[i],
        eligible_per_unit = elig[i],
        df = .row_df(indicators, i)
      )
    } else if (is_prop) {
      res_i <- prec_prop.default(
        p = indicators$p[i],
        n = indicators$n[i],
        alpha = indicators$alpha[i],
        N = indicators$N[i],
        deff = indicators$deff[i],
        resp_rate = indicators$resp_rate[i],
        eligibility_rate = scope[i],
        eligible_per_unit = elig[i],
        method = indicators$prop_method[i],
        df = .row_df(indicators, i)
      )
    } else {
      res_i <- prec_mean.default(
        var = indicators$var[i],
        n = indicators$n[i],
        mean = if (has_mean && !is.na(indicators$mean[i])) {
          indicators$mean[i]
        } else {
          NULL
        },
        alpha = indicators$alpha[i],
        N = indicators$N[i],
        deff = indicators$deff[i],
        resp_rate = indicators$resp_rate[i],
        eligibility_rate = scope[i],
        eligible_per_unit = elig[i],
        df = .row_df(indicators, i)
      )
    }
    se_vec[i] <- res_i$se
    moe_vec[i] <- res_i$moe
    cv_vec[i] <- res_i$cv
  }

  labels <- .prec_multi_labels(indicators)

  detail <- .with_domain_keys(
    data.frame(
      name = labels,
      .se = se_vec,
      .moe = moe_vec,
      .rmoe = .rmoe_from_moe(
        moe_vec,
        .indicator_estimand(indicators, nr),
        at_zero = NA_real_
      ),
      .cv = cv_vec
    ),
    indicators,
    domain_cols
  )

  .new_svyplan_prec(
    se = se_vec,
    moe = moe_vec,
    cv = cv_vec,
    type = "multi",
    params = list(
      indicators = indicators,
      domain_cols = domain_cols,
      design = "simple"
    ),
    detail = detail
  )
}

#' @rdname prec_multi
#' @export
prec_multi.svyplan_multi <- function(indicators, ..., solution = "integer") {
  solution <- .match_solution(solution, several = FALSE)
  .prec_multi_from_fit(indicators, list(...), solution)
}

#' @rdname prec_multi
#' @export
prec_multi.svyplan_n <- function(indicators, ..., solution = "integer") {
  solution <- .match_solution(solution, several = FALSE)
  .prec_multi_from_fit(indicators, list(...), solution)
}

#' Read a multi-indicator size back as precision, at one of its solutions
#'
#' Under natural incidence each domain receives the total times its share.
#' @keywords internal
#' @noRd
.prec_multi_from_fit <- function(x, dots, solution = "integer") {
  if (x$type != "multi") {
    stop("prec_multi requires a svyplan_n of type 'multi'", call. = FALSE)
  }
  x <- .solution_view(x, solution)
  tgt <- x$indicators
  if ("prop_method" %in% names(dots)) {
    tgt$prop_method <- NA_character_
  }
  if ("resp_rate" %in% names(dots)) {
    tgt$resp_rate <- NA_real_
  }
  if (
    "eligible_per_unit" %in% names(dots) && "eligible_per_unit" %in% names(tgt)
  ) {
    tgt$eligible_per_unit <- NA_real_
  }
  if (
    "eligibility_rate" %in% names(dots) && "eligibility_rate" %in% names(tgt)
  ) {
    tgt$eligibility_rate <- NA_real_
  }
  # Assessed at the fitted size, not at each row's own requirement.
  tgt <- tgt[!.floor_only_rows(tgt), , drop = FALSE]
  tgt$min_cases <- NULL
  tgt$min_respondents <- NULL
  total <- x$n
  tgt$n <- total
  tgt$moe <- NULL
  tgt$cv <- NULL
  dom_cols <- x$params$domain_cols %||% character(0)
  if (!is.null(x$domains) && length(dom_cols) > 0L) {
    dom <- x$domains
    tgt_key <- .domain_key(tgt, dom_cols)
    dom_key <- .domain_key(dom, dom_cols)
    dom_idx <- match(tgt_key, dom_key)
    tgt$n <- if (".share" %in% names(dom)) {
      total * dom$.share[dom_idx]
    } else {
      dom$.n[dom_idx]
    }
  }
  res <- do.call(
    prec_multi.default,
    c(
      list(indicators = tgt, domains = dom_cols),
      dots
    )
  )
  # Without domain_sampling, n_multi() reverts to "separate" and does not fail.
  for (p in setdiff(
    c("mode", "prop_method", "min_n_domain", "domain_sampling"),
    names(dots)
  )) {
    if (!is.null(x$params[[p]])) res$params[[p]] <- x$params[[p]]
  }
  .mark_solution(res, dots, solution)
}

#' @rdname prec_multi
#' @export
prec_multi.svyplan_cluster <- function(indicators, ...) {
  stop(
    "cluster allocations must be passed to prec_cluster()",
    call. = FALSE
  )
}
