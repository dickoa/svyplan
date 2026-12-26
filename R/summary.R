## Summaries of single-indicator, multi-indicator and cluster sizes

#' Summarize sample size and cluster results
#'
#' `print()` gives the result of [n_prop()], [n_mean()], [n_ratio()],
#' [n_multi()], [n_cluster()], [n_change()] and [n_pooled()]. `summary()`
#' gives the quantities derived from it at the integer solution, the whole
#' sample size or the whole stage sizes, with the
#' continuous solution they round.
#'
#' @param object A result of [n_prop()], [n_mean()], [n_ratio()],
#'   [n_multi()], [n_cluster()], [n_change()], or [n_pooled()].
#' @param x A `summary.svyplan_n` or `summary.svyplan_cluster` object.
#' @param ... An unused argument is an error.
#'
#' @return `summary()` returns a list of class `summary.svyplan_n` or
#'   `summary.svyplan_cluster` whose numbers are unformatted. Formatting is
#'   applied only by the print methods, which return the summary invisibly.
#'   A size for a proportion, mean or ratio has `kind = "scalar"` and the
#'   fields `type`, `method`, `target` (its `scale` and `value`),
#'   `estimand`, `binding`, `min_cases`, `sizes`, `precision`,
#'   `expected_cases`, `interval`, `level` and `assumptions`. A
#'   multi-indicator size has `kind = "multi"` and the fields `sizes`,
#'   `binding`, `binding_cause`, `n_domain_max`, `domains`, `domain_values`,
#'   `indicators` and `assumptions`. A single-indicator cluster size has `kind = "single"` and
#'   the fields `stages`, `question`, `design`, `integer`, `eligible`, `cost`
#'   and `assumptions`. A multi-indicator cluster size has `kind = "multi"`
#'   and the fields `stages`, `question`, `design`, `domains`,
#'   `domain_values`, `total`, `worst`, `binding`, `binding_cause`,
#'   `indicators`, `cost` and `assumptions`. A change summary has
#'   `kind = "change"` and sizes in `n`. A pooled summary has
#'   `kind = "pooled"` and sizes in `sizes`. Both report the
#'   target, precision at the whole size, and assumptions, and add an
#'   `eligible` size when `eligible_per_unit` is set.
#'
#' @details
#' Results of [n_alloc()] have their own summary, described in
#' [summary.svyplan_alloc].
#'
#' ## Integer solution
#'
#' A one-stage size is fielded as `$n`. Separate domain quotas are
#' fielded one by one, so their total is the sum of the whole quotas. Under
#' natural incidence the whole total is fielded and each domain is expected
#' at that total times its share, which need not be whole. A cluster design
#' is fielded as `$n`, and a cluster design with domains as each
#' row of `$domains`.
#'
#' ## Precision at the integer solution
#'
#' The precision is that of the matching `prec_*()` function evaluated at
#' the integer solution, so it can be slightly better than the target the
#' continuous size meets exactly. The target and achieved precision of each
#' indicator are reported on the scale of the target (`moe`, `rmoe` or
#' `cv`). A row with only a respondent floor has no precision and is
#' `NA`. An interval method other than Wald adds its limits, at the
#' confidence level the size was planned for (`1 - alpha`).
#'
#' ## Derived sizes
#'
#' Expected respondents are the whole size times the response and
#' eligibility rates, and eligible respondents multiply that by
#' `eligible_per_unit`. The effective size divides the units analyzed by the
#' design effect. For a cluster design the design effect and the effective
#' size are the planning quantities of [design_effect()] and
#' [effective_n()], without finite population corrections. A
#' multi-indicator cluster design has no single design effect, and the
#' summary reports none.
#'
#' ## Binding indicator
#'
#' The binding indicator of `n_multi()` is the row whose requirement sets
#' the size, and `binding_cause` gives the requirement that set it: `"precision"`,
#' `"min_cases"`, `"min_respondents"` or `"min_n_domain"`. For a
#' multi-indicator cluster design it is the row with the largest ratio of
#' achieved to target cv at the integer solution, which need not be the row with
#' the worst cv. With domains it is that row in the domain with the worst cv
#' at the integer solution.
#'
#' ## Domains
#'
#' A domain is labeled by its value when one column defines domains, and by
#' `column=value` pairs joined by commas when several do. A value
#' containing a comma, an equals sign, a quote or a backslash is quoted, so
#' two domains never share a label. `domain_values` has the domain columns,
#' one row per row of `domains`.
#'
#' ## Assumptions of a multi-indicator cluster design
#'
#' The `indicators` table has the design quantities of each row:
#' `unit_relvar`, `icc_1` through `icc_{S-1}`, `var_ratio_1` through
#' `var_ratio_{S-1}`, and the response rates, with `alpha` when a row
#' states a `moe` or `rmoe`. A quantity equal on every row is also
#' listed in `assumptions`, and the print shows the ones that vary in a
#' separate table.
#'
#' @examples
#' summary(n_prop(p = 0.3, moe = 0.05, deff = 1.5, resp_rate = 0.8,
#'                N = 10000))
#'
#' # A Wilson interval at the 90 percent level the size was planned for
#' summary(n_prop(p = 0.1, moe = 0.03, method = "wilson", alpha = 0.10))
#'
#' indicators <- data.frame(
#'   name = c("stunting", "vaccination", "anemia"),
#'   p    = c(0.30, 0.70, 0.10),
#'   moe  = c(0.05, 0.05, 0.03),
#'   deff = c(2.0, 1.5, 2.5)
#' )
#' summary(n_multi(indicators, resp_rate = 0.9))
#'
#' summary(n_cluster(stage_cost = c(500, 50), icc = 0.05, cv = 0.05,
#'                   unit_relvar = (1 - 0.3) / 0.3,
#'                   eligibility_rate = 0.95, resp_rate = 0.9))
#'
#' # Several indicators under one budget, one of them short of its target
#' cluster_rows <- data.frame(
#'   name    = c("a", "b"),
#'   p       = c(0.35, 0.40),
#'   cv      = c(0.15, 0.03),
#'   icc_1 = 0.05
#' )
#' summary(n_cluster(cluster_rows, stage_cost = c(500, 50), budget = 1e5))
#'
#' @seealso [print.svyplan] for the compact display, and
#'   [summary.svyplan_alloc] for stratified allocations.
#' @export
summary.svyplan_n <- function(object, ...) {
  .check_unused_dots(...)
  if (object$type %in% c("proportion", "mean", "ratio")) {
    return(.summary_scalar_n(object))
  }
  if (identical(object$type, "multi")) {
    return(.summary_multi_n(object))
  }
  if (identical(object$type, "change")) {
    return(.summary_change_n(object))
  }
  if (identical(object$type, "pooled")) {
    return(.summary_pooled_n(object))
  }
  object
}

#' @rdname summary.svyplan_alloc
#' @export
summary.svyplan_alloc <- function(object, ...) {
  .check_unused_dots(...)
  .summary_classic_alloc(object, kind = "design")
}

#' @rdname summary.svyplan_alloc
#' @export
summary.svyplan_alloc_joint <- function(object, ...) {
  .check_unused_dots(...)
  .summary_bethel_alloc(object, kind = "design")
}

#' @rdname summary.svyplan_n
#' @export
summary.svyplan_cluster <- function(object, ...) {
  .check_unused_dots(...)
  if (!is.null(object$indicators)) {
    return(.summary_multi_cluster(object))
  }
  .summary_single_cluster(object)
}

#' Target a result was sized to, on the scale it was stated
#' @keywords internal
#' @noRd
.summary_target <- function(p) {
  for (scale in c("moe", "rmoe", "cv")) {
    if (!is.null(p[[scale]])) {
      return(list(scale = scale, value = p[[scale]]))
    }
  }
  NULL
}

#' @keywords internal
#' @noRd
.summary_estimand <- function(x) {
  p <- x$params
  switch(
    x$type,
    proportion = sprintf("p = %s", .fmt_prob(p[["p"]], "%.4g")),
    mean = if (!is.null(p[["mean"]])) {
      sprintf("mean = %.4g", p[["mean"]])
    } else {
      sprintf("var = %.4g", p[["var"]])
    },
    ratio = sprintf("r = %.4g", p[["r"]])
  )
}

#' Structured summary of a proportion, mean or ratio size
#' @keywords internal
#' @noRd
.summary_scalar_n <- function(object) {
  p <- object$params
  field <- object$n
  fp <- object
  resp <- (p[["resp_rate"]] %||% 1) * (p[["eligibility_rate"]] %||% 1)
  epu <- p[["eligible_per_unit"]]

  sizes <- c(continuous = object$continuous$n, integer = field)
  if (resp < 1) {
    sizes[["respondents"]] <- field * resp
  }
  if (!is.null(epu)) {
    sizes[["eligible"]] <- field * resp * epu
  }
  sizes[["effective"]] <- field * resp * (epu %||% 1) / p[["deff"]]

  method <- object$method %||% "wald"
  interval <- NULL
  level <- 1 - p[["alpha"]]
  if (identical(object$type, "proportion") && method != "wald") {
    interval <- as.numeric(stats::confint(prec_prop(object), level = level))
  }

  assumptions <- list(
    alpha = p[["alpha"]],
    deff = p[["deff"]],
    resp_rate = p[["resp_rate"]] %||% 1
  )
  if (identical(object$type, "mean") && !is.null(p[["mean"]])) {
    assumptions$var <- p[["var"]]
  }
  if (identical(object$type, "ratio")) {
    for (nm in c("cv_num", "cv_den", "component_cor", "unit_relvar")) {
      assumptions[[nm]] <- p[[nm]]
    }
  }
  assumptions$eligibility_rate <- p[["eligibility_rate"]]
  assumptions$eligible_per_unit <- epu
  if (is.finite(p[["N"]] %||% Inf)) {
    assumptions$N <- p[["N"]]
  }
  assumptions$df <- p[["df"]]

  structure(
    list(
      kind = "scalar",
      type = object$type,
      method = object$method,
      target = .summary_target(p),
      estimand = .summary_estimand(object),
      binding = object$binding,
      min_cases = p[["min_cases"]],
      sizes = sizes,
      precision = c(
        se = fp$se,
        moe = fp$moe,
        rmoe = fp$rmoe %||% NA_real_,
        cv = fp$cv
      ),
      expected_cases = fp$expected_cases,
      interval = interval,
      level = level,
      assumptions = assumptions
    ),
    class = c("summary.svyplan_n", "list")
  )
}

#' The estimand inputs of a change or pooled size, by argument name
#' @keywords internal
#' @noRd
.repeated_estimand_values <- function(p) {
  nms <- if (!is.null(p[["r"]])) {
    c(
      "r",
      if (is.null(p[["cv_num"]])) {
        "unit_relvar"
      } else {
        c("cv_num", "cv_den", "component_cor")
      }
    )
  } else if (!is.null(p[["p"]])) {
    "p"
  } else {
    c("var", "mean", "change")
  }
  stats::setNames(lapply(nms, function(nm) p[[nm]]), nms)
}

#' Structured summary of a change sample size
#' @keywords internal
#' @noRd
.summary_change_n <- function(object) {
  p <- object$params
  field <- object$n
  fp <- object
  resp <- (p[["resp_rate"]] %||% 1) * (p[["eligibility_rate"]] %||% 1)
  epu <- p[["eligible_per_unit"]]
  deff <- p[["deff"]] %||% 1

  assumptions <- c(
    .repeated_estimand_values(p),
    list(
      alpha = p[["alpha"]],
      deff = deff,
      resp_rate = p[["resp_rate"]] %||% 1,
      eligibility_rate = p[["eligibility_rate"]],
      eligible_per_unit = p[["eligible_per_unit"]],
      ratio = if (!isTRUE((p[["ratio"]] %||% 1) == 1)) p[["ratio"]],
      overlap = p[["overlap"]],
      overlap_cor = p[["overlap_cor"]],
      overlap_draw = p[["overlap_draw"]],
      N = if (any(is.finite(p[["N"]] %||% Inf))) p[["N"]],
      df = p[["df"]]
    )
  )

  structure(
    list(
      kind = "change",
      type = "change",
      method = object$method,
      target = .summary_target(p),
      n = list(
        continuous = object$continuous$n,
        integer = field,
        respondents = if (any(resp < 1)) field * resp else NULL,
        eligible = if (!is.null(epu)) field * resp * epu else NULL,
        effective = field * resp * (epu %||% 1) / deff
      ),
      precision = c(
        se = fp$se,
        moe = fp$moe,
        rmoe = fp$rmoe %||% NA_real_,
        cv = fp$cv
      ),
      assumptions = assumptions
    ),
    class = c("summary.svyplan_n", "list")
  )
}

#' Structured summary of a pooled-occasions sample size
#' @keywords internal
#' @noRd
.summary_pooled_n <- function(object) {
  p <- object$params
  field <- object$n
  fp <- object
  resp <- (p[["resp_rate"]] %||% 1) * (p[["eligibility_rate"]] %||% 1)
  epu <- p[["eligible_per_unit"]]
  deff <- p[["deff"]] %||% 1
  occ <- as.integer(p[["occasions"]])

  sizes <- c(
    continuous = object$continuous$n,
    integer = field,
    total_integer = field * occ
  )
  if (resp < 1) {
    sizes[["respondents"]] <- field * resp
  }
  if (!is.null(epu)) {
    sizes[["eligible"]] <- field * resp * epu
  }
  sizes[["effective"]] <- field * resp * (epu %||% 1) / deff

  assumptions <- c(
    .repeated_estimand_values(p),
    list(
      occasions = occ,
      alpha = p[["alpha"]],
      deff = deff,
      resp_rate = p[["resp_rate"]] %||% 1,
      eligibility_rate = p[["eligibility_rate"]],
      eligible_per_unit = p[["eligible_per_unit"]],
      overlap = p[["overlap"]],
      overlap_cor = p[["overlap_cor"]],
      overlap_draw = p[["overlap_draw"]],
      cor_decay = p[["cor_decay"]],
      N = if (any(is.finite(p[["N"]] %||% Inf))) p[["N"]],
      df = p[["df"]]
    )
  )

  structure(
    list(
      kind = "pooled",
      type = "pooled",
      method = object$method,
      occasions = occ,
      target = .summary_target(p),
      sizes = sizes,
      overlap_line = paste(.repeated_covariance("pooled", p), collapse = ", "),
      precision = c(
        se = fp$se,
        moe = fp$moe,
        rmoe = fp$rmoe %||% NA_real_,
        cv = fp$cv
      ),
      assumptions = assumptions
    ),
    class = c("summary.svyplan_n", "list")
  )
}

#' Domain label of each row, from its domain columns
#'
#' One domain column gives its bare value. Several give `col=value` pairs
#' joined by `", "`, a value holding `,`, `=`, `"` or a backslash being
#' quoted with its quotes and backslashes escaped, so two domains never share
#' a label.
#' @keywords internal
#' @noRd
.summary_domain_label <- function(df, domain_cols) {
  if (length(domain_cols) == 0L) {
    return(rep(NA_character_, nrow(df)))
  }
  if (length(domain_cols) == 1L) {
    return(as.character(df[[domain_cols]]))
  }
  parts <- lapply(domain_cols, function(col) {
    v <- as.character(df[[col]])
    quote <- grepl("[,=\"\\\\]", v)
    v[quote] <- paste0("\"", gsub("([\"\\\\])", "\\\\\\1", v[quote]), "\"")
    paste0(col, "=", v)
  })
  do.call(paste, c(parts, sep = ", "))
}

#' Domain columns of a summary table, one row per domain
#' @keywords internal
#' @noRd
.summary_domain_values <- function(df, domain_cols) {
  out <- df[domain_cols]
  rownames(out) <- NULL
  out
}

#' Join a precision table at the integer solution onto the per-row detail
#'
#' Rows are matched by name within domain, which the input checks make
#' present and unique. A row with only a respondent floor has no precision
#' row and joins to `NA`. Any other key that matches no row, or a repeated
#' precision key, is refused rather than joined to the wrong row.
#' @keywords internal
#' @noRd
.summary_join_prec <- function(detail, prec_detail, domain_cols) {
  key <- .summary_row_key(detail, domain_cols)
  prec_key <- .summary_row_key(prec_detail, domain_cols)
  idx <- match(key, prec_key)
  if (
    any(is.na(idx) & !is.na(detail$.target_scale)) ||
      anyDuplicated(prec_key) > 0L
  ) {
    stop(
      "internal error: the precision rows of the integer solution do not match the fit's rows one to one",
      call. = FALSE
    )
  }
  prec_detail[idx, , drop = FALSE]
}

#' Key of a row's domain alone, or of its domain and name
#'
#' Built on `.domain_key()`, so domain values holding the separator of the
#' printed label cannot collide.
#' @keywords internal
#' @noRd
.summary_domain_key <- function(df, domain_cols) {
  if (length(domain_cols) == 0L) {
    return(rep("", nrow(df)))
  }
  .domain_key(df, domain_cols)
}

#' Key of a row's domain and name
#' @keywords internal
#' @noRd
.summary_row_key <- function(df, domain_cols) {
  paste(.summary_domain_key(df, domain_cols), as.character(df$name), sep = "\r")
}

#' Achieved precision on the scale each row's target was stated
#' @keywords internal
#' @noRd
.summary_achieved <- function(scale, prec) {
  out <- rep(NA_real_, length(scale))
  for (s in c("moe", "rmoe", "cv")) {
    hit <- !is.na(scale) & scale == s
    out[hit] <- prec[[paste0(".", s)]][hit]
  }
  out
}

#' Input rows labeled as the fit labels them
#'
#' A fit of unnamed indicator rows names its detail rows by their input
#' positions. The input table gets the same labels, so the summary can
#' match each detail row to its input row, also under interleaved domains.
#' @keywords internal
#' @noRd
.summary_label_rows <- function(object) {
  if (!"name" %in% names(object$indicators)) {
    object$indicators$name <- as.character(seq_len(nrow(object$indicators)))
    if ("name" %in% names(object$detail)) {
      object$detail$name <- as.character(object$detail$name)
    } else {
      object$detail$name <- as.character(seq_len(nrow(object$detail)))
    }
  }
  object
}

#' Structured summary of a multi-indicator size
#' @keywords internal
#' @noRd
.summary_multi_n <- function(object) {
  object <- .summary_label_rows(object)
  ind <- object$indicators
  detail <- object$detail
  dom_cols <- object$params$domain_cols %||% character(0)
  fp <- .muffle_refit_warnings(.prec_multi_from_fit(object, list()))
  prec <- .summary_join_prec(detail, fp$detail, dom_cols)
  field_total <- object$n

  dom <- object$domains
  row_field <- rep(field_total, nrow(detail))
  domains <- NULL
  domain_values <- NULL
  if (!is.null(dom)) {
    dom_field <- if (".share" %in% names(dom)) {
      field_total * dom$.share
    } else {
      .whole_count(dom$.n)
    }
    dom_label <- .summary_domain_label(dom, dom_cols)
    row_field <- dom_field[match(
      .summary_domain_key(detail, dom_cols),
      .summary_domain_key(dom, dom_cols)
    )]
    domains <- data.frame(
      domain = dom_label,
      integer = dom_field,
      binding = dom$.binding
    )
    domain_values <- .summary_domain_values(dom, dom_cols)
  }

  ind_row <- match(
    .summary_row_key(detail, dom_cols),
    .summary_row_key(ind, dom_cols)
  )
  rate <- function(col) {
    v <- if (col %in% names(ind)) ind[[col]][ind_row] else NULL
    if (is.null(v)) rep(1, nrow(detail)) else ifelse(is.na(v), 1, v)
  }
  respondents <- row_field *
    rate("resp_rate") *
    rate("eligibility_rate") *
    rate("eligible_per_unit")
  deff <- rate("deff")

  indicators <- data.frame(
    domain = .summary_domain_label(detail, dom_cols),
    name = as.character(detail$name),
    target_scale = detail$.target_scale,
    target = detail$.target,
    achieved = .summary_achieved(detail$.target_scale, prec),
    cv = prec$.cv,
    deff = deff,
    integer = row_field,
    respondents = respondents,
    needs = detail$.n,
    binding = detail$.binding,
    constraint = detail$.constraint %||% rep("precision", nrow(detail))
  )

  sizes <- c(continuous = object$continuous$n, integer = field_total)
  # Survey-wide respondents are the integer size at the common rate. A row
  # reads its own domain's size, so a row's respondents are not the total.
  net <- respondents / row_field
  if (
    length(unique(signif(net, 10))) == 1L &&
      !isTRUE(all.equal(net[1L], 1))
  ) {
    sizes[["respondents"]] <- field_total * net[1L]
  }

  alpha <- unique(ind$alpha)
  assumptions <- list(
    alpha = if (length(alpha) == 1L) alpha else NULL,
    deff = if (length(unique(deff)) == 1L) deff[1L] else NULL,
    resp_rate = if (length(unique(rate("resp_rate"))) == 1L) {
      rate("resp_rate")[1L]
    },
    eligibility_rate = .summary_constant_rate(rate("eligibility_rate")),
    eligible_per_unit = .summary_constant_rate(rate("eligible_per_unit")),
    prop_method = if ("p" %in% names(ind) && any(!is.na(ind$p))) {
      object$params$prop_method
    },
    domain_sampling = if (!is.null(dom)) {
      object$params$domain_sampling %||% "separate"
    },
    min_n_domain = object$params$min_n_domain,
    N = .summary_shared_value(ind, "N", finite = TRUE),
    df = .summary_shared_value(ind, "df", finite = TRUE)
  )

  structure(
    list(
      kind = "multi",
      sizes = sizes,
      binding = object$binding,
      binding_cause = object$binding_cause,
      n_domain_max = object$n_domain_max,
      domains = domains,
      domain_values = domain_values,
      indicators = indicators,
      assumptions = assumptions
    ),
    class = c("summary.svyplan_n", "list")
  )
}

#' Cost of each stage of a whole cluster design
#' @keywords internal
#' @noRd
.summary_stage_cost <- function(n, stage_cost, fixed_cost = 0) {
  if (is.null(stage_cost)) {
    return(NULL)
  }
  units <- cumprod(n)
  out <- c(units * stage_cost)
  names(out) <- names(n) %||% paste0("stage_", seq_along(n))
  if (!is.null(fixed_cost) && fixed_cost > 0) {
    out[["Fixed"]] <- fixed_cost
  }
  out
}

#' Question a cluster size answers
#' @keywords internal
#' @noRd
.summary_cluster_question <- function(p, several = FALSE) {
  target <- .summary_target(p)
  costed <- !is.null(p$stage_cost)
  base <- if (!is.null(p$budget)) {
    sprintf(
      "the most precise design for a budget of %s",
      format(p$budget, big.mark = "", scientific = FALSE)
    )
  } else if (several) {
    if (costed) {
      "the cheapest design that meets every indicator's target"
    } else {
      "the fewest PSUs that meet every indicator's target"
    }
  } else {
    sprintf(
      "%s %s = %s",
      if (costed) {
        "the cheapest design that gives"
      } else {
        "the fewest PSUs that give"
      },
      target$scale,
      format(target$value)
    )
  }
  sn <- p[["stage_n"]]
  if (!is.null(sn)) {
    fixed <- sn[!is.na(sn)]
    if (length(fixed) > 0L) {
      fnms <- names(fixed) %||% paste0("stage_", which(!is.na(sn)))
      base <- paste0(
        base,
        ", with ",
        paste(sprintf("%s fixed at %s", fnms, fixed), collapse = " and ")
      )
    }
  }
  base
}

#' Integer and continuous solutions side by side
#' @keywords internal
#' @noRd
.summary_cluster_design <- function(object) {
  values <- function(v) c(unname(v$n), v$total_n, v$cv, v$cost)
  out <- data.frame(
    row = c(names(object$n), "total_n", "cv", "cost"),
    integer = values(object),
    continuous = values(object$continuous)
  )
  if (is.null(object$params$stage_cost)) out[out$row != "cost", ] else out
}

#' Structured summary of a single-indicator cluster size
#' @keywords internal
#' @noRd
.summary_single_cluster <- function(object) {
  p <- object$params
  fp <- .muffle_refit_warnings(.prec_cluster_from_fit(object, list()))
  rr <- unname(p[["resp_rate"]] %||% rep(1, object$stages))
  resp_1 <- if (length(rr) == object$stages) rr[1L] else 1
  resp_all <- prod(rr) * (p[["eligibility_rate"]] %||% 1)
  epu <- p[["eligible_per_unit"]]
  respondents <- object$total_n * resp_all * (epu %||% 1)
  df <- tryCatch(
    as.double(suppressWarnings(design_df(object))),
    error = function(e) NULL
  )

  field <- c(
    respondents = respondents,
    net_take = respondents / (object$n[[1L]] * resp_1),
    deff = as.double(design_effect(fp)),
    effective = as.double(effective_n(fp))
  )
  if (!is.null(df)) {
    field[["df"]] <- df
  }

  assumptions <- c(
    as.list(p$icc),
    list(unit_relvar = p$unit_relvar),
    as.list(p$var_ratio)
  )
  if (.icc_converted(p)) {
    assumptions$icc_source <- p[["icc_source"]]
  }
  assumptions$deff <- p[["deff"]]
  assumptions$resp_rate <- if (
    length(rr) == object$stages &&
      all(rr[-object$stages] == 1)
  ) {
    rr[object$stages]
  } else {
    rr
  }
  assumptions$eligibility_rate <- p[["eligibility_rate"]]
  assumptions$eligible_per_unit <- epu
  if (identical(p[["fpc"]], "unit")) {
    assumptions$fpc <- "unit"
  }
  if (!is.null(p[["fpc"]])) {
    N <- p[["N"]]
    if (length(N) == object$stages) {
      names(N) <- .stage_names(object$stages, names(p$stage_cost))
    }
    assumptions$N <- N
  }

  structure(
    list(
      kind = "single",
      stages = object$stages,
      question = .summary_cluster_question(p),
      design = .summary_cluster_design(object),
      integer = field,
      eligible = !is.null(epu),
      cost = .summary_stage_cost(object$n, p$stage_cost, p$fixed_cost),
      assumptions = assumptions,
      search = object$search,
      mode = .cluster_mode(p)
    ),
    class = c("summary.svyplan_cluster", "list")
  )
}

#' Structured summary of a multi-indicator cluster size
#' @keywords internal
#' @noRd
.summary_multi_cluster <- function(object) {
  object <- .summary_label_rows(object)
  p <- object$params
  dom_cols <- p$domain_cols %||% character(0)
  detail <- object$detail
  fp <- .prec_cluster_from_indicator_fit(object, list())
  prec <- .summary_join_prec(detail, fp$detail, dom_cols)

  indicators <- data.frame(
    domain = .summary_domain_label(detail, dom_cols),
    name = as.character(detail$name),
    target_scale = detail$.target_scale,
    target = detail$.target,
    achieved = .summary_achieved(detail$.target_scale, prec),
    cv = prec$.cv,
    cv_target = detail$.cv_target,
    needs = detail$.n,
    binding = if (length(dom_cols) > 0L) {
      field <- object$domains$.binding[match(
        .summary_domain_label(detail, dom_cols),
        .summary_domain_label(object$domains, dom_cols)
      )]
      as.character(detail$name) == as.character(field)
    } else {
      as.character(detail$name) == as.character(object$binding)
    }
  )

  indicators <- cbind(
    indicators,
    .summary_cluster_row_assumptions(object, detail, dom_cols)
  )

  domains <- NULL
  domain_values <- NULL
  design <- NULL
  cost <- NULL
  if (length(dom_cols) > 0L) {
    od <- object$domains
    stage_cols <- names(object$n)
    domain_values <- .summary_domain_values(od, dom_cols)
    domains <- data.frame(
      domain = .summary_domain_label(od, dom_cols),
      od[stage_cols],
      total_n = od$.total_n,
      cv = od$.cv,
      cost = od$.cost %||% NA_real_,
      binding = od$.binding,
      check.names = FALSE
    )
    if (is.null(p$stage_cost)) {
      domains$cost <- NULL
    }
  } else {
    design <- .summary_cluster_design(object)
    cost <- .summary_stage_cost(object$n, p$stage_cost, p$fixed_cost)
  }
  worst <- which.max(indicators$cv)
  binding <- object$binding
  binding_cause <- object$binding_cause
  if (length(dom_cols) > 0L) {
    field_worst <- which.max(object$domains$.cv)
    binding <- object$domains$.binding[field_worst]
    floored <- .cluster_domain_floored(
      object$continuous$domains$.total_n,
      p[["min_n_domain"]],
      p[["joint"]]
    )
    binding_cause <- if (floored[field_worst]) "min_n_domain" else "precision"
  }

  structure(
    list(
      kind = "multi",
      stages = object$stages,
      question = .summary_cluster_question(p, several = is.null(p$budget)),
      design = design,
      domains = domains,
      domain_values = domain_values,
      total = c(total_n = object$total_n, cost = object$cost),
      worst = list(
        name = indicators$name[worst],
        domain = indicators$domain[worst],
        cv = indicators$cv[worst]
      ),
      binding = binding,
      binding_cause = binding_cause,
      indicators = indicators,
      cost = cost,
      assumptions = c(
        .summary_constant_assumptions(indicators),
        list(
          deff = p[["deff"]],
          eligibility_rate = p[["eligibility_rate"]],
          eligible_per_unit = if (!"eligible_per_unit" %in% names(indicators)) {
            p[["eligible_per_unit"]]
          },
          prop_method = if (
            "p" %in%
              names(object$indicators) &&
              any(!is.na(object$indicators$p))
          ) {
            p[["prop_method"]]
          },
          stage_cost = p$stage_cost,
          fixed_cost = p$fixed_cost,
          allocation = if (isTRUE(p[["joint"]])) "joint",
          min_n_domain = p[["min_n_domain"]],
          fpc = p[["fpc"]]
        )
      ),
      search = object$search,
      mode = .cluster_mode(p)
    ),
    class = c("summary.svyplan_cluster", "list")
  )
}

#' Identify domains held at their min_n_domain floor
#' @keywords internal
#' @noRd
.cluster_domain_floored <- function(total_n, min_n_domain, joint = FALSE) {
  if (is.null(min_n_domain)) {
    return(rep(FALSE, length(total_n)))
  }
  floors <- rep_len(as.numeric(min_n_domain), length(total_n))
  !is.na(floors) & abs(total_n - floors) <= 1e-6 * pmax(1, floors)
}

#' Per-row design quantities of a multi-indicator cluster fit
#'
#' The columns that apply to the design, in the order the single-indicator
#' summary lists them. `alpha` applies when a row states a `moe` or `rmoe`,
#' and `df` when a row carries one.
#' @keywords internal
#' @noRd
.summary_cluster_row_assumptions <- function(object, detail, dom_cols) {
  ind <- object$indicators
  n_b <- as.integer(object$stages) - 1L
  icc_cols <- paste0("icc_", seq_len(n_b))
  vr_cols <- paste0("var_ratio_", seq_len(n_b))
  rr_cols <- c(paste0("resp_rate_", seq_len(n_b)), "resp_rate")
  cols <- c(icc_cols, "unit_relvar", vr_cols, rr_cols)
  if ("deff" %in% names(ind)) {
    cols <- c("deff", "unit_relvar", "resp_rate")
  }
  if ("eligible_per_unit" %in% names(ind)) {
    cols <- c(cols, "eligible_per_unit")
  }
  if (any(detail$.target_scale %in% c("moe", "rmoe"))) {
    cols <- c(cols, "alpha")
  }
  if ("df" %in% names(ind) && any(!is.na(ind$df))) {
    cols <- c(cols, "df")
  }
  row <- match(
    .summary_row_key(detail, dom_cols),
    .summary_row_key(ind, dom_cols)
  )
  out <- lapply(cols, function(col) {
    if (col %in% c(rr_cols, vr_cols) && !col %in% names(ind)) {
      return(rep(1, nrow(detail)))
    }
    ind[[col]][row]
  })
  names(out) <- cols
  as.data.frame(out)
}

#' Names of the per-row design quantities a summary table carries
#' @keywords internal
#' @noRd
.summary_row_assumption_cols <- function(ind) {
  c(
    grep("^icc_[0-9]+$", names(ind), value = TRUE),
    intersect(c("deff", "unit_relvar"), names(ind)),
    grep("^var_ratio_[0-9]+$", names(ind), value = TRUE),
    grep("^resp_rate_[0-9]+$", names(ind), value = TRUE),
    intersect(c("resp_rate", "eligible_per_unit", "alpha", "df"), names(ind))
  )
}

#' Per-row design quantities equal on every row
#' @keywords internal
#' @noRd
.summary_constant_assumptions <- function(ind) {
  out <- list()
  for (col in .summary_row_assumption_cols(ind)) {
    v <- ind[[col]]
    if (!.summary_is_constant(v)) {
      next
    }
    if (grepl("^resp_rate_[0-9]+$", col) && isTRUE(v[1L] == 1)) {
      next
    }
    out[[col]] <- v[1L]
  }
  out
}

#' @keywords internal
#' @noRd
.summary_is_constant <- function(v) {
  length(unique(signif(v, 12))) == 1L
}

## Printing

#' Table with labels on the left and numbers on the right
#' @keywords internal
#' @noRd
.print_summary_table <- function(df, left = character(0)) {
  cols <- lapply(seq_along(df), function(j) {
    nm <- names(df)[j]
    v <- c(nm, as.character(df[[j]]))
    v[is.na(v)] <- ""
    pad <- max(nchar(v, type = "width")) - nchar(v, type = "width")
    if (nm %in% left) {
      paste0(v, strrep(" ", pad))
    } else {
      paste0(strrep(" ", pad), v)
    }
  })
  lines <- do.call(paste, c(cols, sep = "  "))
  cat(paste0(" ", sub(" +$", "", lines)), sep = "\n")
  invisible(NULL)
}

#' @keywords internal
#' @noRd
.fmt_summary_size <- function(v) {
  if (isTRUE(all.equal(v, round(v)))) {
    format(round(v), scientific = FALSE)
  } else {
    sprintf("%.2f", v)
  }
}

#' @keywords internal
#' @noRd
.fmt_summary_target <- function(scale, value) {
  ifelse(is.na(scale), "", sprintf("%s %.4g", scale, value))
}

#' A user label as it is displayed
#'
#' The label is kept whole. Line breaks, tabs and other control characters
#' are escaped so they cannot start a new line or field. Printable Unicode
#' is kept in a UTF-8 locale and escaped by byte elsewhere, as base R does.
#' @keywords internal
#' @noRd
.summary_label <- function(x) {
  x <- as.character(x)
  utf8 <- isTRUE(l10n_info()[["UTF-8"]])
  bad <- if (utf8) "[[:cntrl:]]" else "[[:cntrl:]]|[^ -~]"
  hit <- !is.na(x) & grepl(bad, x, useBytes = !utf8)
  x[hit] <- vapply(
    strsplit(x[hit], "", useBytes = !utf8),
    function(ch) {
      esc <- grepl(bad, ch, useBytes = !utf8)
      ch[esc] <- encodeString(ch[esc])
      paste(ch, collapse = "")
    },
    character(1L)
  )
  x
}

#' @rdname summary.svyplan_n
#' @export
print.summary.svyplan_n <- function(x, ...) {
  .check_unused_dots(...)
  if (identical(x$kind, "multi")) {
    cat(.lines_summary_multi_n(x), sep = "\n")
  } else if (x$kind %in% c("change", "pooled")) {
    cat(.lines_summary_repeated_n(x), sep = "\n")
  } else {
    .print_summary_scalar_n(x)
  }
  invisible(x)
}

#' @keywords internal
#' @noRd
.print_summary_scalar_n <- function(x) {
  cat(.lines_summary_scalar_n(x), sep = "\n")
}

#' Display lines of the summary of a proportion, mean or ratio size
#' @keywords internal
#' @noRd
.lines_summary_scalar_n <- function(x) {
  s <- x$sizes
  a <- x$assumptions
  level <- sprintf("at %s%%", format(100 * x$level))
  respondents <- !is.na(s["respondents"])
  eligible <- !is.na(s["eligible"])
  basis <- if (eligible) {
    "eligible respondents"
  } else if (respondents) {
    "respondents"
  } else {
    "n"
  }
  sizes <- list(
    continuous = .fmt_summary_size(s[["continuous"]]),
    n = .fmt_count_n(s[["integer"]]),
    `expected respondents` = if (respondents) {
      .fmt_expected(s[["respondents"]])
    },
    `eligible respondents` = if (eligible) .fmt_expected(s[["eligible"]]),
    `effective n` = sprintf(
      "%s (%s / deff)",
      .fmt_expected(s[["effective"]]),
      basis
    ),
    `expected cases` = if (!is.null(x$expected_cases)) {
      .fmt_expected(x$expected_cases)
    },
    binding = if (identical(x$binding, "min_cases")) {
      sprintf("min_cases = %s", .fmt_input(x$min_cases))
    }
  )

  pr <- x$precision
  leveled <- function(v, m) if (m %in% c("moe", "rmoe")) paste(v, level) else v
  scale <- x$target$scale
  target <- x$target$value
  precision <- list()
  precision[[scale]] <- sprintf(
    "%s (target %s)",
    leveled(.fmt_versus(pr[[scale]], target), scale),
    .fmt_input(target)
  )
  if (!is.null(x$interval)) {
    precision$interval <- sprintf(
      "%s to %s %s",
      .fmt_sig(x$interval[1L]),
      .fmt_sig(x$interval[2L]),
      level
    )
  }
  for (m in setdiff(c("se", "moe", "cv", "rmoe"), scale)) {
    if (!is.na(pr[[m]])) {
      precision[[m]] <- leveled(.fmt_sig(pr[[m]]), m)
    }
  }

  estimand <- regmatches(
    x$estimand,
    regexec("^([A-Za-z_]+) = (.*)$", x$estimand)
  )[[1L]]
  assumptions <- if (length(estimand) == 3L) {
    stats::setNames(list(estimand[3L]), estimand[2L])
  } else {
    list(estimand = x$estimand)
  }
  assumptions$deff <- .fmt_input(a$deff)
  if (a$resp_rate < 1) {
    assumptions$resp_rate <- .fmt_input(a$resp_rate)
  }
  for (nm in c(
    "var",
    "cv_num",
    "cv_den",
    "component_cor",
    "unit_relvar",
    "eligibility_rate",
    "eligible_per_unit"
  )) {
    if (!is.null(a[[nm]])) {
      assumptions[[nm]] <- .fmt_input(a[[nm]])
    }
  }
  if (!is.null(a$N)) {
    assumptions$N <- .fmt_count_n(a$N)
  }
  if (!is.null(a$df)) {
    assumptions$df <- .fmt_input(a$df)
  }

  c(
    .single_n_title(x$type, x$method),
    "",
    "Sizes",
    .block_lines(sizes),
    "",
    sprintf("Precision at n = %s", .fmt_count_n(s[["integer"]])),
    .block_lines(precision),
    "",
    "Assumptions",
    .block_lines(assumptions)
  )
}

#' @rdname summary.svyplan_n
#' @export
print.summary.svyplan_cluster <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_summary_cluster(x), sep = "\n")
  invisible(x)
}

#' Domain columns of a printed domain table, each cut at 20 characters
#' @keywords internal
#' @noRd
.summary_domain_table <- function(values) {
  out <- as.data.frame(lapply(values, .summary_label), check.names = FALSE)
  names(out) <- names(values)
  out
}

#' A value shared by every indicator row, NULL when absent or varying
#' @keywords internal
#' @noRd
.summary_shared_value <- function(ind, col, finite = FALSE) {
  v <- ind[[col]]
  v <- unique(v[!is.na(v) & (!finite | is.finite(v))])
  if (length(v) == 1L) v
}

#' A rate shared by every row, shown only when it differs from 1
#' @keywords internal
#' @noRd
.summary_constant_rate <- function(v) {
  u <- unique(v)
  if (length(u) == 1L && !isTRUE(all.equal(u, 1))) u else NULL
}
