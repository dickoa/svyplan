## Console display of two-phase designs and their assessments

#' Each stratum's fielded subsampling fraction, whole take over whole pool
#' @keywords internal
#' @noRd
.twophase_field_nu <- function(x) {
  d <- x$detail
  shown <- .twophase_shown(x)
  r1 <- (x$params$resp_rate %||% 1) * (x$params[["eligibility_rate"]] %||% 1)
  pool <- if (is.null(d[["n_classified"]])) {
    .twophase_pool(shown$n[["n_phase1"]], r1 * d$share)
  } else {
    r1 <- sum(d[["n_classified"]]) / shown$n[["n_phase1"]]
    d[["n_classified"]]
  }
  ifelse(pool > 0, r1 * shown$n_int / pool, 0)
}

#' Which strata sit at a bound in the fielded design
#' @keywords internal
#' @noRd
.twophase_at_bound <- function(x) {
  d <- x$detail
  n <- .twophase_shown(x)$n_int
  lower <- !is.na(d[[".lower"]] %||% NA) & n == (d[[".lower"]] %||% NA)
  upper <- !is.na(d[[".upper"]] %||% NA) & n == (d[[".upper"]] %||% NA)
  ifelse(lower, "lower", ifelse(upper, "upper", ""))
}

#' The bounds entry of a two-phase design, only when a bound holds
#' @keywords internal
#' @noRd
.twophase_bounds_entry <- function(x) {
  at <- .twophase_at_bound(x)
  if (!any(nzchar(at))) {
    return(NULL)
  }
  kinds <- c(lower = sum(at == "lower"), upper = sum(at == "upper"))
  kinds <- kinds[kinds > 0]
  sprintf(
    "%d active (%s)",
    sum(kinds),
    paste(kinds, names(kinds), collapse = ", ")
  )
}

#' Expected respondents of each phase at the fielded sizes
#' @keywords internal
#' @noRd
.twophase_yield_entry <- function(x) {
  if (isTRUE(all.equal(unname(x$responding), unname(x$n)))) {
    return(NULL)
  }
  shown <- .twophase_shown(x)
  sprintf(
    "%s in phase 1, %s in phase 2",
    .fmt_expected(
      shown$n[["n_phase1"]] * x$responding[["n_phase1"]] / x$n[["n_phase1"]]
    ),
    .fmt_expected(sum(shown$n_int * x$detail$resp_rate))
  )
}

#' A cv with the digits that keep it apart from a cv target
#' @keywords internal
#' @noRd
.twophase_cv_value <- function(cv, p) {
  if (is.na(cv)) {
    return("NA")
  }
  if (identical(p$mode, "cv") && !is.null(p$cv_target)) {
    .fmt_versus(cv, p$cv_target)
  } else {
    .fmt_sig(cv)
  }
}

#' `arg = value` pairs as the rows of a block
#' @keywords internal
#' @noRd
.pairs_as_rows <- function(pairs) {
  key <- sub(" = .*$", "", pairs)
  stats::setNames(as.list(sub("^[^=]+ = ", "", pairs)), key)
}

#' The cv entry of a two-phase design, beside its target in cv mode
#' @keywords internal
#' @noRd
.twophase_cv_entry <- function(cv, p) {
  if (is.na(cv)) {
    return("needs mu or a mean column")
  }
  paste0(
    .twophase_cv_value(cv, p),
    if (identical(p$mode, "cv") && !is.null(p$cv_target)) {
      sprintf(" (target %s)", .fmt_input(p$cv_target))
    }
  )
}

#' The assurance entry, with what the assured issue exceeds
#' @keywords internal
#' @noRd
.twophase_assured_entry <- function(x) {
  o <- x$operational
  if (is.null(o) || is.null(o$assured)) {
    return(NULL)
  }
  c(
    sprintf(
      "%s: issue n_phase1 = %s, n_phase2 = %s",
      .fmt_input(x$params$assurance),
      format(o$assured_phase1),
      format(sum(o$assured))
    ),
    sprintf("cost %s", format(round(o$assured_cost))),
    if (o$assured_phase1 > x$params$N) {
      sprintf("beyond the population of %s", .fmt_count_n(x$params$N))
    } else if (isFALSE(o$assured_feasible)) {
      "beyond the available capacity"
    } else if (isFALSE(o$assured_in_budget)) {
      "over the budget"
    }
  )
}

#' The screening entry, only when it was requested
#' @keywords internal
#' @noRd
.twophase_screening_entry <- function(x) {
  s <- x$operational$screening
  if (is.null(s)) {
    return(NULL)
  }
  c(
    sprintf("minimum n_phase1 = %s (%s)", format(s$n_phase1_min), s$model),
    sprintf("familywise lower bound %s", .fmt_prob(s$familywise_lower))
  )
}

#' The search entry, only when the whole-unit search did not finish
#' @keywords internal
#' @noRd
.twophase_search_entry <- function(x) {
  search <- x$operational$search
  if (identical(x$operational$status, "infeasible")) {
    return("no feasible whole design")
  }
  if (!identical(search$status, "limit")) {
    return(NULL)
  }
  which <- paste(search$limit, collapse = " and ")
  c(
    sprintf("stopped at the %s limit", which),
    if (is.finite(search$gap)) {
      sprintf("gap %.3g%% to a bound", 100 * search$gap)
    } else {
      "the best design found"
    }
  )
}

#' The single-phase comparator as a verdict
#' @keywords internal
#' @noRd
.twophase_single_entry <- function(x) {
  s <- x$single_phase
  if (is.null(s) || !is.finite(s$n)) {
    return(NULL)
  }
  cv <- s$cv_int %||% s$cv
  c(
    sprintf(
      "n = %s at cv %s",
      format(s$n_int %||% round(s$n)),
      .twophase_cv_value(cv, x$params)
    ),
    if (isTRUE(s$better)) "better here, skip phase 1" else "two-phase wins"
  )
}

#' The inputs a two-phase design rests on, as `arg = value` pairs
#' @keywords internal
#' @noRd
.twophase_assumptions <- function(p) {
  pair <- function(nm, v) if (!is.null(v)) sprintf("%s = %s", nm, v)
  not1 <- function(v) if (!is.null(v) && !isTRUE(all.equal(v, 1))) .fmt_input(v)
  c(
    pair("phase1_cost", .fmt_input(p$phase1_cost)),
    if (identical(p$mode, "budget")) pair("budget", .fmt_input(p$budget)),
    pair(
      "n_phase1",
      if (!is.null(p$n_phase1_fixed)) .fmt_input(p$n_phase1_fixed)
    ),
    pair("phase1_deff", not1(p$phase1_deff)),
    pair("single_deff", not1(p$single_deff)),
    pair("resp_rate", not1(p$resp_rate)),
    pair("eligibility_rate", not1(p[["eligibility_rate"]])),
    pair("single_resp_rate", not1(p$single_resp_rate)),
    pair("single_cost", if (!is.null(p$single_cost)) .fmt_input(p$single_cost)),
    pair("fixed_cost", if (isTRUE(p$fixed_cost > 0)) .fmt_input(p$fixed_cost)),
    if (is.finite(p$N %||% Inf)) pair("N", .fmt_count_n(p$N))
  )
}

#' The stratum table of the print, the fielded design only
#' @keywords internal
#' @noRd
.twophase_strata_rows <- function(x) {
  d <- x$detail
  shown <- .twophase_shown(x)
  out <- data.frame(
    stratum = .summary_label(as.character(d$stratum)),
    nu = .fmt_sig(.twophase_field_nu(x)),
    n = format(shown$n_int),
    stringsAsFactors = FALSE
  )
  if (!is.null(d[["n_classified"]])) {
    out$classified <- format(d[["n_classified"]])
  }
  if (!isTRUE(all.equal(d$resp_rate, rep(1, nrow(d))))) {
    out$`expected resp.` <- .fmt_expected(shown$n_int * d$resp_rate)
  }
  at <- .twophase_at_bound(x)
  if (any(nzchar(at))) {
    out$bound <- at
  }
  if (any(d$take_all)) {
    out$`take all` <- ifelse(d$take_all, "yes", "")
  }
  out
}

#' Display lines of a two-phase design
#' @keywords internal
#' @noRd
.lines_twophase <- function(x) {
  shown <- .twophase_shown(x)
  p <- x$params
  rows <- list(
    continuous = if (identical(x$continuous_status, "infeasible")) {
      "exceeds the budget at expected pool sizes"
    },
    n_phase1 = format(shown$n[["n_phase1"]]),
    n_phase2 = format(shown$n[["n_phase2"]]),
    `expected respondents` = .twophase_yield_entry(x),
    cv = .twophase_cv_entry(shown$cv, p),
    cost = format(round(shown$cost)),
    bounds = .twophase_bounds_entry(x),
    `single phase` = .twophase_single_entry(x),
    assurance = .twophase_assured_entry(x),
    screening = .twophase_screening_entry(x),
    search = .twophase_search_entry(x),
    assumptions = .twophase_assumptions(p)
  )
  c(
    sprintf(
      "Two-phase allocation (%d phase-2 strata, %s)",
      nrow(x$detail),
      p$mode
    ),
    .block_lines(rows),
    .joint_table(
      "Strata",
      .twophase_strata_rows(x),
      12L,
      "summary()"
    )
  )
}

#' Display lines of the summary of a two-phase design
#' @keywords internal
#' @noRd
.lines_summary_twophase <- function(x) {
  plan <- x$plan
  p <- plan$params
  d <- plan$detail
  shown <- .twophase_shown(plan)
  infeasible <- identical(plan$continuous_status, "infeasible")
  designs <- data.frame(
    design = c("n_phase1", "n_phase2", "cv", "cost"),
    field = c(
      format(shown$n[["n_phase1"]]),
      format(shown$n[["n_phase2"]]),
      .twophase_cv_value(shown$cv, p),
      format(round(shown$cost))
    ),
    stringsAsFactors = FALSE
  )
  if (!infeasible) {
    designs$continuous <- c(
      .fmt_sig(x$n[["n_phase1"]], 7L),
      .fmt_sig(x$n[["n_phase2"]], 7L),
      .twophase_cv_value(plan$cv, p),
      .fmt_sig(plan$cost, 7L)
    )
  }
  field <- list(
    continuous = if (infeasible) "exceeds the budget at expected pool sizes",
    `expected respondents` = .twophase_yield_entry(plan),
    `cv target` = if (identical(p$mode, "cv")) .fmt_input(p$cv_target),
    bounds = .twophase_bounds_entry(plan),
    assurance = .twophase_assured_entry(plan),
    screening = .twophase_screening_entry(plan),
    search = .twophase_search_entry(plan)
  )
  strata <- data.frame(
    stratum = .summary_label(as.character(d$stratum)),
    share = .fmt_input(d$share),
    sd = .fmt_input(d$sd),
    unit_cost = .fmt_input(d$unit_cost),
    stringsAsFactors = FALSE
  )
  if (!isTRUE(all.equal(d$deff, rep(1, nrow(d))))) {
    strata$deff <- .fmt_input(d$deff)
  }
  if (!isTRUE(all.equal(d$resp_rate, rep(1, nrow(d))))) {
    strata$resp_rate <- .fmt_input(d$resp_rate)
  }
  strata$nu <- .fmt_sig(d$nu)
  strata$continuous <- .fmt_sig(d$n_issued, 6L)
  strata$n <- format(shown$n_int)
  if (!is.null(d[["n_classified"]])) {
    strata$classified <- format(d[["n_classified"]])
  }
  if (!is.null(strata$resp_rate)) {
    strata$`expected resp.` <- .fmt_expected(shown$n_int * d$resp_rate)
  }
  if (any(d$take_all)) {
    strata$`take all` <- ifelse(d$take_all, "yes", "")
  }
  fmt <- function(v) ifelse(is.na(v), "", format(v))
  for (bound in c(".lower", ".upper")) {
    if (any(!is.na(d[[bound]] %||% NA))) {
      strata[[sub(".", "", bound, fixed = TRUE)]] <- fmt(d[[bound]])
    }
  }
  at <- .twophase_at_bound(plan)
  if (any(nzchar(at))) {
    strata$bound <- at
  }
  s <- x$single_phase
  single <- if (!is.null(s) && is.finite(s$n)) {
    list(
      n = sprintf(
        "%s (continuous %s)",
        format(s$n_int %||% round(s$n)),
        .fmt_sig(s$n, 7L)
      ),
      cv = .twophase_cv_value(s$cv_int %||% s$cv, p),
      cost = format(round(s$cost_int %||% s$cost)),
      verdict = paste0(
        if (isTRUE(s$better)) {
          "single-phase is better"
        } else {
          "two-phase is better"
        },
        if (identical(p$mode, "cv")) {
          if (isTRUE(s$reaches_target)) {
            ", and the comparator reaches the target"
          } else {
            ", and the comparator does not reach the target"
          }
        }
      )
    )
  }
  c(
    sprintf(
      "Two-phase allocation summary (%d phase-2 strata, %s)",
      nrow(d),
      p$mode
    ),
    .joint_table("Field and continuous designs", designs, 4L, ""),
    .titled_block("Field design", field),
    .split_table("Strata", strata, "stratum", 20L, "summary()$detail"),
    if (!is.null(single)) {
      c("", "Single-phase comparator", .block_lines(single))
    },
    "",
    "Assumptions",
    .block_lines(.pairs_as_rows(.twophase_assumptions(p)))
  )
}

#' Display lines of a two-phase assessment
#' @keywords internal
#' @noRd
.lines_twophase_prec <- function(x) {
  p <- x$params
  d <- x$detail
  n <- c(p[["n_phase1"]], sum(d$n_issued))
  observed <- !is.null(p[["n_classified"]])
  classified <- if (observed) {
    sum(p[["n_classified"]])
  } else {
    n[1L] * (p[["resp_rate"]] %||% 1) * (p[["eligibility_rate"]] %||% 1)
  }
  net <- c(classified, sum(d$n_resp))
  yield <- if (any(net < n)) {
    if (observed) {
      list(
        respondents = sprintf(
          "%s classified in phase 1, %s expected in phase 2",
          .fmt_count_n(net[1L]),
          .fmt_expected(net[2L])
        )
      )
    } else {
      list(
        `expected respondents` = sprintf(
          "%s in phase 1, %s in phase 2",
          .fmt_expected(net[1L]),
          .fmt_expected(net[2L])
        )
      )
    }
  }
  rows <- c(
    list(
      n_phase1 = paste0(
        .fmt_evaluated(n[1L]),
        if (!is.null(note <- .continuous_optimum_note(p))) {
          sprintf(" (%s)", note)
        } else {
          ""
        }
      ),
      n_phase2 = .fmt_evaluated(n[2L]),
      bounds = .assessed_bounds_entry(d)
    ),
    yield,
    .precision_rows(x, p$alpha),
    list(assumptions = .twophase_assumptions(p))
  )
  c(
    sprintf("Two-phase precision (%d phase-2 strata)", nrow(d)),
    .block_lines(rows)
  )
}
