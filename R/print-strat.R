## Console display of stratified allocations and their assessments

#' The allocation rule as a title shows it, Neyman capitalized
#' @keywords internal
#' @noRd
.alloc_rule_label <- function(rule) {
  if (identical(rule, "neyman")) "Neyman" else rule
}

#' The title of a stratified allocation or its assessment
#' @keywords internal
#' @noRd
.alloc_title <- function(rule, stages, strata, assessed) {
  parts <- c(
    if (!is.null(rule)) .alloc_rule_label(rule),
    if (stages > 1L) sprintf("%d stages", stages),
    .fmt_count_noun(strata, "stratum", "strata")
  )
  sprintf(
    "Stratified allocation%s (%s)",
    if (assessed) " precision" else "",
    paste(parts, collapse = ", ")
  )
}

#' Stages of an allocation, read from its take columns
#' @keywords internal
#' @noRd
.alloc_stages <- function(allocation) {
  takes <- grep("^take_[0-9]+", names(allocation), value = TRUE)
  if (length(takes) == 0L) {
    return(if (any(grepl("^n_1($|_)", names(allocation)))) 2L else 1L)
  }
  max(as.integer(sub("^take_([0-9]+).*$", "\\1", takes)))
}

#' One entry for the active stratum bounds, by source
#' @keywords internal
#' @noRd
.alloc_bounds_entry <- function(bounds, none = NULL) {
  if (is.null(bounds)) {
    return(none)
  }
  hit <- !is.na(bounds$binding) & bounds$binding
  if (!any(hit)) {
    return(none)
  }
  source <- bounds$source[hit]
  source[is.na(source)] <- "bound"
  counts <- table(factor(source, levels = unique(source)))
  sprintf(
    "%d active (%s)",
    sum(hit),
    paste(counts, names(counts), collapse = ", ")
  )
}

#' The bounds entry of an assessment, NULL when every stratum meets them
#' @keywords internal
#' @noRd
.assessed_bounds_entry <- function(detail) {
  ok <- detail$.within_bounds
  if (is.null(ok) || all(ok)) {
    return(NULL)
  }
  src <- detail$.bound_source[!ok] %||% rep(NA_character_, sum(!ok))
  src[is.na(src)] <- "bound"
  sprintf("%d violated (%s)", sum(!ok), paste(unique(src), collapse = ", "))
}

#' The precision entry of a print: the target metric, else the cv
#' @keywords internal
#' @noRd
.alloc_precision_entry <- function(
  values,
  mode,
  target,
  alpha,
  where = NULL
) {
  metric <- if (mode %in% c("cv", "moe", "se", "rmoe")) mode else "cv"
  value <- values[[metric]]
  if (is.null(value) || is.na(value)) {
    return(list())
  }
  shown <- if (!is.null(target)) {
    .fmt_versus(value, target)
  } else {
    .fmt_sig(value)
  }
  if (metric %in% c("moe", "rmoe")) {
    shown <- paste(shown, .fmt_level(alpha))
  }
  if (!is.null(target)) {
    shown <- sprintf(
      "%s (target %s%s)",
      shown,
      .fmt_input(target),
      if (is.null(where)) "" else paste(" in", where)
    )
  }
  stats::setNames(list(shown), metric)
}

#' The note on a large share of the available PSUs drawn
#' @keywords internal
#' @noRd
.alloc_psu_fraction_entry <- function(
  detail,
  fpc = "unit",
  labels = detail$stratum,
  threshold = 0.1
) {
  if (
    identical(fpc, "stage") || is.null(detail) || !".frac_1" %in% names(detail)
  ) {
    return(NULL)
  }
  hit <- which(is.finite(detail$.frac_1) & detail$.frac_1 >= threshold)
  if (length(hit) == 0L) {
    return(NULL)
  }
  bound <- !is.na(detail$.bound_source) & detail$.bound_source == "N_1"
  c(
    paste0(
      format(round(100 * detail$.frac_1[hit]), trim = TRUE),
      "% in ",
      labels[hit]
    ),
    if (any(bound)) {
      sprintf(
        "bound active in %s",
        paste(labels[bound], collapse = " and ")
      )
    },
    "precision uses a with-replacement first stage and may be conservative"
  )
}

#' The stratum inputs an allocation rests on, as `arg = value` pairs
#' @keywords internal
#' @noRd
.alloc_assumptions <- function(x) {
  p <- x$params
  rates <- .alloc_summary_response_rates(x)
  per_stratum <- function(v) .fmt_by_stratum(v, .fmt_input)
  bound <- function(v) {
    if (length(v) == 1L && isTRUE(v > 0)) {
      .fmt_input(v)
    } else if (length(v) > 1L && !all(is.na(v))) {
      "per stratum"
    }
  }
  pair <- function(nm, v) if (!is.null(v)) sprintf("%s = %s", nm, v)
  resp <- p$resp_rate
  c(
    pair("min_n_stratum", bound(p$min_n_stratum)),
    pair("max_n_stratum", bound(p[["max_n_stratum"]])),
    pair(
      "eligibility_rate",
      if (!is.null(p[["eligibility_rate"]])) {
        per_stratum(p[["eligibility_rate"]])
      }
    ),
    pair(
      "eligible_per_unit",
      if (any(rates$per_unit != 1)) per_stratum(rates$per_unit)
    ),
    pair("resp_rate", if (!is.null(resp) && any(resp < 1)) per_stratum(resp)),
    pair("deff", per_stratum(p$deff %||% 1)),
    pair("alloc_q", if (!is.null(p$alloc_q)) .fmt_input(p$alloc_q)),
    pair("df", if (!is.null(p$df)) .fmt_input(p$df)),
    pair("fpc", .alloc_fpc_shown(p))
  )
}

#' Rows of a domain table with field values
#' @keywords internal
#' @noRd
.alloc_domain_rows <- function(dom, cols) {
  key <- setdiff(names(dom), .domain_value_names)
  out <- dom[key]
  undefined <- vapply(cols, function(nm) all(is.na(dom[[nm]])), NA)
  cols <- cols[!(cols %in% c("se", "moe", "rmoe", "cv") & undefined)]
  if (length(cols) == 0L) {
    return(NULL)
  }
  for (nm in cols) {
    v <- dom[[nm]]
    out[[if (nm == "population") "N" else nm]] <- switch(
      nm,
      population = vapply(v, .fmt_count_n, ""),
      n = vapply(v, .fmt_input, ""),
      expected_respondents = .fmt_expected(v),
      cost = .fmt_amount(v),
      .target = ifelse(is.na(v), "", vapply(v, .fmt_input, "")),
      .fmt_sig(v)
    )
  }
  names(out)[names(out) == "expected_respondents"] <- "respondents"
  names(out)[names(out) == ".target"] <- if ("target" %in% key) {
    paste(intersect(cols, c("moe", "rmoe", "cv")), "target")
  } else {
    "target"
  }
  out
}

#' Whether an allocation has a cost to print
#'
#' Without stage costs the cost is missing. Without unit costs, or with unit
#' costs of 1, it repeats the size and is printed under a budget only.
#' @keywords internal
#' @noRd
.alloc_cost_shown <- function(cost_h, cluster, mode = NULL) {
  if (is.null(cost_h) || all(is.na(cost_h))) {
    return(FALSE)
  }
  cluster || identical(mode, "budget") || any(cost_h != 1)
}

#' Display lines of a stratified allocation
#' @keywords internal
#' @noRd
.lines_alloc_n <- function(x) {
  if (identical(x$method, "bethel")) {
    return(.lines_bethel_n(x))
  }
  p <- x$params
  detail <- x$detail
  continuous <- x$continuous$detail
  s <- summary(x)
  o <- s$overall
  rates <- .alloc_summary_response_rates(x)$combined
  cluster <- ".n_1" %in% names(detail)
  mode <- p$mode %||% "n"
  target <- if (mode %in% c("cv", "moe", "se", "rmoe")) p[[mode]]
  ## A target with domains applies in each domain, not to the overall row.
  per_domain <- !is.null(target) && !is.null(s$domains)
  dom_metric <- if (per_domain) mode else "cv"
  by_domain <- per_domain && length(target) > 1L
  if (by_domain) {
    s$domains$.target <- unname(target)
  }
  unspent <- if (
    identical(mode, "budget") &&
      !is.null(p$budget) &&
      any(
        continuous[[".bound_source"]] %in% c("max_n_stratum", "min_weight")
      ) &&
      !is.na(x$cost) &&
      sum(continuous$.n * p$cost_h) < p$budget * (1 - 1e-8)
  ) {
    p$budget - x$cost
  }
  steps <- if (!is.null(detail$n_step)) {
    sort(unique(detail$n_step[detail$n_step > 1L]))
  }
  rows <- c(
    list(
      n = .fmt_count_n(o$n),
      n_1 = if (cluster) .fmt_count_n(x$n_1),
      `expected respondents` = if (any(rates != 1)) {
        .fmt_expected(o$expected_respondents)
      },
      cost = if (.alloc_cost_shown(p$cost_h, cluster, mode)) {
        .fmt_amount(o$cost)
      },
      budget = if (identical(mode, "budget")) {
        paste0(
          .fmt_amount(p$budget),
          if (!is.null(unspent)) {
            sprintf(
              " (not binding at the upper bounds, %s unspent)",
              .fmt_amount(unspent)
            )
          } else {
            ""
          }
        )
      }
    ),
    if (!.alloc_size_only(x)) {
      .alloc_precision_entry(o, mode, if (!per_domain) target, p$alpha)
    },
    list(
      precision = if (.alloc_size_only(x)) {
        "not assessed (no sd, var or p in the frame)"
      }
    ),
    if (!is.null(s$domains)) {
      value <- s$domains[[dom_metric]]
      at <- if (by_domain) which.max(value / target)
      worst <- .alloc_precision_entry(
        stats::setNames(
          list(if (by_domain) value[at] else max(value)),
          dom_metric
        ),
        dom_metric,
        if (per_domain) unname(target[if (by_domain) at else 1L]),
        p$alpha,
        where = if (by_domain) names(target)[at]
      )
      if (length(worst) > 0L) {
        stats::setNames(worst, paste("worst domain", names(worst)))
      }
    },
    list(
      bounds = .alloc_bounds_entry(s$bounds),
      `design df` = if (isTRUE(is.finite(o$design_df))) .fmt_input(o$design_df),
      `size steps` = if (length(steps) > 0L) .fmt_input(steps),
      `PSU fractions` = .alloc_psu_fraction_entry(
        detail,
        p$fpc %||% "unit",
        .stratum_labels(s$allocation)
      ),
      search = .joint_search_entry(x$optimization$search)
    ),
    stats::setNames(
      as.list(.search_skipped_text(x$optimization)),
      rep("search", length(.search_skipped_text(x$optimization)))
    ),
    list(assumptions = .alloc_assumptions(x))
  )
  c(
    .alloc_title(x$method, x$stages %||% 1L, nrow(detail), assessed = FALSE),
    .block_lines(rows),
    if (!is.null(s$domains)) {
      .joint_table(
        "Domains",
        .alloc_domain_rows(
          s$domains,
          c("n", dom_metric, if (by_domain) ".target")
        ),
        6L,
        "summary()$domains"
      )
    } else {
      .strata_table(detail)
    }
  )
}

#' Display lines of a stratified allocation assessment
#' @keywords internal
#' @noRd
.lines_alloc_prec <- function(x) {
  p <- x$params
  s <- summary(x)
  o <- s$overall
  detail <- x$detail
  cluster <- "n_1" %in% names(s$allocation)
  rates <- s$assumptions$response_rate * (s$assumptions$eligibility_rate %||% 1)
  note <- .solution_note(p)
  level <- .fmt_level(p$alpha)
  rows <- list(
    n = paste0(
      .fmt_assessed_n(o$n),
      if (!is.null(note)) sprintf(" (%s)", note) else ""
    ),
    bounds = .assessed_bounds_entry(detail),
    n_1 = if (cluster) .fmt_input(sum(s$allocation$n_1)),
    `expected respondents` = if (any(rates != 1)) {
      .fmt_expected(o$expected_respondents)
    },
    cost = if (.alloc_cost_shown(p$cost_h, cluster) && !is.na(o$cost)) {
      .fmt_amount(o$cost)
    },
    se = if (!is.na(o$se)) .fmt_sig(o$se),
    moe = if (!is.na(o$moe)) paste(.fmt_sig(o$moe), level),
    cv = if (!is.na(o$cv)) .fmt_sig(o$cv),
    rmoe = if (!is.na(o$rmoe)) paste(.fmt_sig(o$rmoe), level),
    precision = if (is.null(s$precision)) {
      "not assessed (no sd, var or p in the frame)"
    },
    `worst domain cv` = if (isTRUE(!is.na(o$worst_domain_cv))) {
      .fmt_sig(o$worst_domain_cv)
    }
  )
  c(
    .alloc_title(
      NULL,
      .alloc_stages(s$allocation),
      nrow(s$allocation),
      assessed = TRUE
    ),
    .block_lines(rows),
    if (!is.null(s$domains)) {
      .joint_table(
        "Domains",
        .alloc_domain_rows(s$domains, c("n", "cv")),
        6L,
        "summary()$domains"
      )
    }
  )
}

#' The overall values of an allocation summary block
#' @keywords internal
#' @noRd
.alloc_summary_block <- function(
  values,
  other,
  level,
  show_response,
  n_digits
) {
  pick <- function(nm) {
    v <- values[[nm]]
    if (is.null(v) || length(v) != 1L || is.na(v)) {
      return(NULL)
    }
    w <- other[[nm]]
    if (is.null(w) || is.na(w)) .fmt_sig(v) else .fmt_pair(v, w)[1L]
  }
  leveled <- function(v) if (!is.null(v)) paste(v, level)
  list(
    n = n_digits(values$n),
    `expected respondents` = if (show_response) {
      .fmt_expected(values$expected_respondents)
    },
    cost = if (!is.na(values$cost %||% NA)) .fmt_amount(values$cost),
    se = pick("se"),
    moe = leveled(pick("moe")),
    cv = pick("cv"),
    rmoe = leveled(pick("rmoe")),
    `worst domain cv` = pick("worst_domain_cv"),
    `design df` = if (isTRUE(is.finite(values$design_df))) {
      .fmt_input(values$design_df)
    }
  )
}

#' Display lines of the summary of a stratified allocation or assessment
#' @keywords internal
#' @noRd
.lines_summary_alloc <- function(x) {
  design <- identical(x$kind, "design")
  a <- x$assumptions
  al <- x$allocation
  level <- .fmt_level(a$alpha)
  show_response <- any(a$response_rate < 1) || !is.null(a$eligibility_rate)
  where <- "the summary object"
  cluster <- any(c("n_1", "n_1_integer") %in% names(al))
  if (!.alloc_cost_shown(al$unit_cost, cluster, x$mode)) {
    x$overall$cost <- x$continuous$cost <- al$cost <- x$domains$cost <- NULL
  }

  field <- .alloc_summary_block(
    x$overall,
    x$continuous,
    level,
    show_response,
    if (design) .fmt_count_n else .fmt_assessed_n
  )
  field$bounds <- if (design) {
    .alloc_bounds_entry(x$bounds, none = "none active")
  } else if (!is.null(x$bounds)) {
    .assessed_bounds_entry(x$bounds)
  }
  first_stage <- function(block, column, digits) {
    if (!column %in% names(al)) {
      return(block)
    }
    c(block[1L], list(n_1 = digits(sum(al[[column]]))), block[-1L])
  }
  field <- first_stage(
    field,
    if (design) "n_1_integer" else "n_1",
    if (design) .fmt_count_n else .fmt_input
  )
  continuous <- if (design) {
    first_stage(
      .alloc_summary_block(
        x$continuous,
        x$overall,
        level,
        show_response,
        function(v) .fmt_sig(v, 7L)
      ),
      "n_1_continuous",
      function(v) .fmt_sig(v, 7L)
    )
  }

  allocation <- .stratum_keys(al)
  keys <- names(allocation)
  allocation$N <- vapply(al$population, .fmt_count_n, "")
  if (design) {
    allocation$continuous <- .fmt_sig(al$n_continuous)
    allocation$n <- vapply(al$n_integer, .fmt_count_n, "")
  } else {
    allocation$n <- .fmt_input(al$n_supplied)
  }
  if (show_response) {
    allocation$respondents <- .fmt_expected(al$expected_respondents)
  }
  allocation$weight <- .fmt_sig(al$weight)
  if (!all(is.na(al$cost))) {
    allocation$cost <- .fmt_amount(al$cost)
  }

  pr <- x$precision
  precision <- if (!is.null(pr)) {
    out <- .stratum_keys(pr)
    n_shown <- if (design) al$n_integer else al$n_supplied
    if (any(abs(pr$effective_n - n_shown) > 1e-8 * pmax(1, n_shown))) {
      out$`eff. n` <- .fmt_sig(pr$effective_n)
    }
    out$se <- .fmt_sig(pr$se)
    out$moe <- .fmt_sig(pr$moe)
    if (!all(is.na(pr$cv))) {
      out$rmoe <- .fmt_sig(pr$rmoe)
      out$cv <- .fmt_sig(pr$cv)
    }
    out$share <- sprintf("%.1f%%", 100 * pr$variance_share)
    out
  }

  b <- x$bounds
  active <- if (!is.null(b)) !is.na(b$binding) & b$binding else logical(0)
  bounds <- if (any(active)) {
    data.frame(
      .stratum_keys(b)[active, , drop = FALSE],
      lower = .fmt_input(b$lower[active]),
      n = .fmt_input(b$integer[active]),
      upper = .fmt_input(b$upper[active]),
      source = ifelse(is.na(b$source[active]), "", b$source[active]),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }

  dom <- x$domains
  domain_cols <- if (!is.null(dom)) {
    c(
      "population",
      "n",
      if (show_response) "expected_respondents",
      if ("cost" %in% names(dom) && !all(is.na(dom$cost))) "cost"
    )
  }

  input_cols <- c(
    resp_rate = "response_rate",
    eligibility_rate = "eligibility_rate",
    eligible_per_unit = "eligible_per_unit",
    unit_cost = "unit_cost"
  )
  input_cols <- input_cols[input_cols %in% names(al)]
  varying <- vapply(
    input_cols,
    function(nm) length(unique(al[[nm]][!is.na(al[[nm]])])) > 1L,
    logical(1L)
  )
  inputs <- if (any(varying)) {
    out <- .stratum_keys(al)
    for (nm in names(input_cols)[varying]) {
      out[[nm]] <- .fmt_input(al[[input_cols[[nm]]]])
    }
    out
  }

  per_stratum <- function(v) .fmt_by_stratum(v, .fmt_input)
  assumptions <- list(
    alpha = .fmt_input(a$alpha),
    deff = per_stratum(a$deff),
    resp_rate = if (any(a$response_rate < 1)) per_stratum(a$response_rate),
    eligibility_rate = if (!is.null(a$eligibility_rate)) {
      per_stratum(a$eligibility_rate)
    },
    eligible_per_unit = if (!is.null(a$eligible_per_unit)) {
      per_stratum(a$eligible_per_unit)
    },
    unit_cost = if (
      "unit_cost" %in%
        names(al) &&
        !varying[["unit_cost"]] &&
        !anyNA(al$unit_cost) &&
        al$unit_cost[1L] != 1
    ) {
      .fmt_input(al$unit_cost[1L])
    },
    alloc_q = if (!is.null(a$alloc_q)) .fmt_input(a$alloc_q),
    df = if (!is.null(a$df)) .fmt_input(a$df),
    fpc = .alloc_fpc_shown(a)
  )
  skipped <- .search_skipped_text(x$search)

  c(
    .alloc_title(x$method, .alloc_stages(al), nrow(al), assessed = !design),
    .block_lines(c(
      list(question = if (design) x$question),
      stats::setNames(as.list(skipped), rep("search", length(skipped)))
    )),
    "",
    .basis_heading(x$basis),
    .block_lines(field),
    if (design) c("", "Continuous solution", .block_lines(continuous)),
    .split_table("Allocation", allocation, keys, 20L, where),
    .stage_lines(al, 20L, where),
    if (is.null(pr)) {
      c("", "Precision not assessed (no sd, var or p in the frame)")
    } else {
      .split_table("Precision by stratum", precision, keys, 20L, where)
    },
    .joint_table(
      sprintf(
        "Bounds (%d of %s at a bound)",
        sum(active),
        .fmt_count_noun(length(active), "stratum", "strata")
      ),
      bounds,
      20L,
      where
    ),
    if (!is.null(dom)) {
      c(
        .joint_table(
          "Domain allocation (not additive to the overall row)",
          .alloc_domain_rows(dom, domain_cols),
          20L,
          where
        ),
        .joint_table(
          "Domain precision",
          .alloc_domain_rows(dom, c("se", "moe", "rmoe", "cv")),
          20L,
          where
        )
      )
    },
    "",
    "Assumptions",
    .block_lines(assumptions),
    .joint_table("Planning inputs", inputs, 20L, where)
  )
}
