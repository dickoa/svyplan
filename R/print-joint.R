## Console display of joint allocations and their assessments

#' An amount of money or units, to the cent, without trailing zeros
#' @keywords internal
#' @noRd
.fmt_amount <- function(v) {
  sub("\\.?0+$", "", sprintf("%.2f", v))
}

#' Two values that differ, with the fewest of 4 to 7 digits keeping them apart
#' @keywords internal
#' @noRd
.fmt_pair <- function(a, b) {
  digits <- 4L
  while (digits < 7L && a != b && signif(a, digits) == signif(b, digits)) {
    digits <- digits + 1L
  }
  keep <- function(v) {
    trimws(formatC(
      signif(v, digits),
      digits = digits,
      format = "fg",
      flag = "#"
    ))
  }
  c(keep(a), keep(b))
}

#' Domain cells of a constraint table, the level alone under one variable
#' @keywords internal
#' @noRd
.joint_domain_cell <- function(domain, level) {
  inner <- domain != ".overall"
  out <- rep("overall", length(domain))
  if (length(unique(domain[inner])) > 1L) {
    out[inner] <- paste(domain[inner], level[inner])
  } else {
    out[inner] <- as.character(level[inner])
  }
  out
}

#' A constraint named in running text, its domain level after "in"
#' @keywords internal
#' @noRd
.joint_constraint_label <- function(name, domain, level) {
  ifelse(domain == ".overall", name, paste(name, "in", level))
}

#' Rows of a constraint table: name, domain, target and achieved values
#' @keywords internal
#' @noRd
.joint_constraint_rows <- function(tab, achieved = "integer") {
  out <- data.frame(
    name = tab$name,
    domain = .joint_domain_cell(tab$domain, tab$level),
    target = paste(tab$.metric, .fmt_input(tab$.target)),
    stringsAsFactors = FALSE
  )
  out[[achieved]] <- mapply(.fmt_versus, tab$.achieved, tab$.target)
  out
}

#' A table with a row cap and a line saying where the hidden rows are
#' @keywords internal
#' @noRd
.joint_table <- function(title, df, max_rows, where) {
  if (is.null(df) || nrow(df) == 0L) {
    return(character(0))
  }
  shown <- utils::head(.fit_labels(df), max_rows)
  c(
    "",
    title,
    .table_lines(shown),
    if (nrow(df) > nrow(shown)) {
      sprintf("%d of %d rows shown, all in %s", nrow(shown), nrow(df), where)
    }
  )
}

#' The title line of a joint allocation or its assessment
#' @keywords internal
#' @noRd
.joint_title <- function(x, assessed) {
  strata <- length(.joint_problem(x)$stratum_ids)
  stages <- .bethel_plan_stages(x, .joint_problem(x))
  parts <- c(
    "Bethel",
    if (!is.null(x$params$psu)) {
      "PSU register"
    } else if (stages > 1L) {
      sprintf("%d stages", stages)
    },
    .fmt_count_noun(strata, "stratum", "strata")
  )
  sprintf(
    "Joint allocation%s (%s)",
    if (assessed) " precision" else "",
    paste(parts, collapse = ", ")
  )
}

#' The integer bound status of every stratum, "interior" when free
#' @keywords internal
#' @noRd
.joint_bound_status <- function(bounds) {
  if ("integer_status" %in% names(bounds)) {
    bounds$integer_status
  } else {
    bounds$status
  }
}

#' One entry for the stratum bounds, NULL when none is active or violated
#' @keywords internal
#' @noRd
.joint_bounds_entry <- function(status, none = NULL) {
  bad <- sum(grepl("violation", status))
  if (bad > 0L) {
    return(sprintf("%d violated", bad))
  }
  lower <- sum(status == "lower")
  upper <- sum(status == "upper")
  if (lower + upper == 0L) {
    return(none)
  }
  sides <- c(
    if (lower > 0L) sprintf("%d lower", lower),
    if (upper > 0L) sprintf("%d upper", upper)
  )
  sprintf("%d active (%s)", lower + upper, paste(sides, collapse = ", "))
}

#' The search entry, NULL for a proven optimum unless `always`
#'
#' A search that did not run is reported by `.search_skipped_text()`.
#' @keywords internal
#' @noRd
.joint_search_entry <- function(search, always = FALSE) {
  if (is.null(search) || identical(search$status, "heuristic")) {
    return(NULL)
  }
  nodes <- function() {
    sprintf(
      "%s of %s nodes",
      format(search$nodes, big.mark = ","),
      format(search$max_nodes, big.mark = ",")
    )
  }
  bound <- function() format(signif(search$bound, 6), big.mark = ",")
  switch(
    search$status,
    optimal = if (always) sprintf("proven optimal after %s", nodes()),
    limit = sprintf(
      "stopped at the node limit%s, gap %.3g%% to %s",
      if (always) sprintf(" (%s)", nodes()) else "",
      100 * search$gap,
      bound()
    ),
    gap = sprintf("within %.3g%% of a bound of %s", 100 * search$gap, bound()),
    search$status
  )
}

#' The continuous solve entry, NULL when it is optimal
#' @keywords internal
#' @noRd
.joint_solve_entry <- function(status, gap) {
  if (identical(status, "optimal")) {
    return(NULL)
  }
  if (
    identical(status, "feasible") &&
      is.numeric(gap) &&
      length(gap) == 1L &&
      is.finite(gap)
  ) {
    return(sprintf("feasible, within %.3g%% of the dual bound", 100 * gap))
  }
  status %||% "unknown"
}

#' The two certainty entries of a PSU register
#' @keywords internal
#' @noRd
.joint_psu_entries <- function(psu, n_draw) {
  if (is.null(psu)) {
    return(list())
  }
  n_certain <- sum(psu$.certainty)
  n_prespecified <- sum(psu$.certainty_source %in% "prespecified")
  list(
    `certainty PSUs` = paste0(
      n_certain,
      if (n_prespecified > 0L) {
        sprintf(" (%d prespecified)", n_prespecified)
      } else {
        ""
      }
    ),
    `PSUs to draw` = if (!is.null(n_draw)) {
      sprintf("%d of %d", n_draw, nrow(psu) - n_certain)
    }
  )
}

#' The budget entry of a joint design
#' @keywords internal
#' @noRd
.joint_budget_entry <- function(budget, binding, reason = NULL) {
  if (is.null(budget)) {
    return(NULL)
  }
  if (isFALSE(binding)) {
    sprintf(
      "%s (not binding%s)",
      .fmt_amount(budget),
      if (is.null(reason)) "" else paste0(", ", reason)
    )
  } else {
    .fmt_amount(budget)
  }
}

#' Why the budget of a joint design is not spent
#' @keywords internal
#' @noRd
.joint_slack_reason <- function(opt, n_strata) {
  if (length(opt$active_upper %||% integer(0)) == n_strata) {
    "the allocation sits at its upper bounds"
  } else {
    "the objective reaches its floor below it"
  }
}

#' The objective entry of a budget fit
#' @keywords internal
#' @noRd
.joint_objective_entry <- function(worst, value) {
  sprintf(
    "%sweighted relative variance %s",
    if (worst) "worst " else "",
    value
  )
}

#' Rows of an objective table, a domain named after "in"
#' @keywords internal
#' @noRd
.joint_objective_rows <- function(field, continuous = NULL) {
  out <- data.frame(
    name = .joint_constraint_label(field$name, field$domain, field$level),
    priority = .fmt_input(field$priority),
    stringsAsFactors = FALSE
  )
  if (is.null(continuous)) {
    out$cv <- .fmt_sig(field$.cv)
  } else {
    pairs <- mapply(.fmt_pair, field$.cv, continuous$.cv)
    out$integer <- pairs[1L, ]
    out$continuous <- pairs[2L, ]
  }
  if (".binding" %in% names(field)) {
    out$binding <- ifelse(field$.binding, "yes", "")
  } else {
    out$share <- sprintf("%.1f%%", 100 * field$.share)
  }
  out
}

#' Rows of the missed domain floors
#' @keywords internal
#' @noRd
.joint_missed_floors <- function(floors, achieved = "integer") {
  if (is.null(floors) || all(floors$.pass)) {
    return(NULL)
  }
  missed <- floors[!floors$.pass, , drop = FALSE]
  out <- data.frame(
    domain = missed$domain,
    level = missed$level,
    required = vapply(missed$.required, .fmt_count_n, ""),
    stringsAsFactors = FALSE
  )
  out[[achieved]] <- vapply(missed$.achieved, .fmt_input, "")
  out
}

#' Display lines of a joint allocation
#' @keywords internal
#' @noRd
.lines_bethel_n <- function(x) {
  opt <- x$optimization
  budget_mode <- identical(x$params$mode, "budget_objective")
  worst <- identical(x$params$objective_rule, "worst")
  register <- !is.null(x$params$psu)
  status <- .joint_bound_status(
    .bethel_summary_bounds(x, .bethel_summary_allocation(x, TRUE), TRUE)
  )
  oc <- x$constraints
  floors <- x$domain_floors
  field_objective <- x$objective
  worst_cv <- if (
    budget_mode &&
      worst &&
      !is.null(field_objective) &&
      all(field_objective$priority == 1)
  ) {
    hit <- field_objective[field_objective$.binding, , drop = FALSE]
    sprintf(
      "%s (%s)",
      .fmt_sig(sqrt(x$objective_value)),
      paste(
        .joint_constraint_label(hit$name, hit$domain, hit$level),
        collapse = ", "
      )
    )
  }
  rows <- c(
    list(
      n = .fmt_count_n(x$n),
      n_1 = if (!register && !is.null(x$n_1)) .fmt_count_n(x$n_1),
      cost = .fmt_amount(x$cost),
      budget = if (budget_mode) {
        .joint_budget_entry(
          x$params$budget,
          if (!register) opt$budget_binding,
          .joint_slack_reason(opt, nrow(x$detail))
        )
      }
    ),
    if (register) .joint_psu_entries(x$psu, x$n_psu_draw),
    list(
      targets = if (nrow(oc) > 0L) {
        sprintf("%d of %d pass", sum(oc$.pass), nrow(oc))
      },
      `domain floors` = if (!is.null(floors) && nrow(floors) > 0L) {
        sprintf("%d of %d met", sum(floors$.pass), nrow(floors))
      },
      bounds = .joint_bounds_entry(status),
      objective = if (budget_mode) {
        .joint_objective_entry(worst, .fmt_sig(x$objective_value))
      },
      `worst cv` = worst_cv,
      search = .joint_search_entry(opt$search),
      `continuous solve` = .joint_solve_entry(
        opt$classification %||% "unknown",
        opt$relative_duality_gap
      )
    )
  )
  violated <- oc[!oc$.pass, , drop = FALSE]
  solved <- x$continuous$constraints
  binding <- oc[
    oc$constraint %in% solved$constraint[solved$.binding],
    ,
    drop = FALSE
  ]
  where <- "$constraints"
  c(
    .joint_title(x, assessed = FALSE),
    .block_lines(rows),
    .strata_table(x$detail),
    if (nrow(violated) > 0L) {
      .joint_table("Violated", .joint_constraint_rows(violated), 6L, where)
    } else {
      .joint_table(
        "Binding in the continuous solve",
        .joint_constraint_rows(binding),
        6L,
        where
      )
    },
    .joint_table(
      "Missed domain floors",
      .joint_missed_floors(floors),
      6L,
      "$domain_floors"
    ),
    if (budget_mode && !is.null(field_objective)) {
      .joint_table(
        "Objective",
        .joint_objective_rows(field_objective),
        6L,
        "$objective"
      )
    }
  )
}

#' Display lines of a joint allocation assessment
#' @keywords internal
#' @noRd
.lines_bethel_prec <- function(x) {
  d <- x$detail
  p <- x$params
  budget <- p[["budget"]]
  over <- !is.null(budget) &&
    isTRUE(p[["budget_residual"]] < -.budget_slack(budget))
  floors <- x$domain_floors
  n <- p$achieved$n
  basis <- .assessed_basis(p)
  rows <- c(
    list(
      n = paste0(
        .fmt_assessed_n(n),
        if (!is.null(note <- .solution_note(p))) {
          sprintf(" (%s)", note)
        } else {
          ""
        }
      ),
      cost = .fmt_amount(p$achieved$cost)
    ),
    if (!is.null(p$psu)) .joint_psu_entries(x$psu, NULL),
    list(
      budget = if (!is.null(budget)) {
        paste0(
          .fmt_amount(budget),
          if (over) {
            sprintf(" (exceeded by %s)", .fmt_amount(-p[["budget_residual"]]))
          } else {
            ""
          }
        )
      },
      targets = if (nrow(d) > 0L) {
        sprintf("%d of %d pass", sum(d$.pass), nrow(d))
      },
      `domain floors` = if (!is.null(floors) && nrow(floors) > 0L) {
        sprintf("%d of %d met", sum(floors$.pass), nrow(floors))
      },
      bounds = if (!is.null(x$bounds) && any(!x$bounds$.pass)) {
        sprintf("%d violated", sum(!x$bounds$.pass))
      },
      objective = if (!is.null(x$objective_value)) {
        .joint_objective_entry(
          identical(p$objective_rule, "worst"),
          .fmt_sig(x$objective_value)
        )
      }
    )
  )
  violated <- d[!d$.pass, , drop = FALSE]
  c(
    .joint_title(x, assessed = TRUE),
    .block_lines(rows),
    if (nrow(violated) > 0L) {
      .joint_table(
        "Violated",
        .joint_constraint_rows(violated, "achieved"),
        6L,
        "$detail"
      )
    } else {
      .joint_table(
        "Binding",
        .joint_constraint_rows(d[d$.binding, , drop = FALSE], "achieved"),
        6L,
        "$detail"
      )
    },
    .joint_table(
      "Missed domain floors",
      .joint_missed_floors(floors, "achieved"),
      6L,
      "$domain_floors"
    )
  )
}

#' The short objective of a joint summary
#' @keywords internal
#' @noRd
.joint_summary_objective <- function(mode, worst) {
  if (identical(mode, "budget_objective")) {
    paste0(
      "minimum ",
      if (worst) "worst " else "",
      "weighted relative variance"
    )
  } else if (identical(mode, "targets")) {
    "minimum cost for every target"
  }
}

#' Rows of the allocation table of a joint summary
#' @keywords internal
#' @noRd
.joint_allocation_rows <- function(a, design) {
  out <- data.frame(
    stratum = a$stratum,
    N = vapply(a$population, .fmt_count_n, ""),
    stringsAsFactors = FALSE
  )
  if (design) {
    out$continuous <- .fmt_sig(a$n_continuous)
    out$n <- vapply(a$n_integer, .fmt_count_n, "")
  } else {
    out$n <- .fmt_input(a$n_supplied)
  }
  out$weight <- .fmt_sig(a$weight)
  out$cost <- .fmt_amount(a$cost)
  out
}

#' Display lines of the summary of a joint allocation or assessment
#' @keywords internal
#' @noRd
.lines_summary_bethel <- function(x) {
  design <- identical(x$kind, "design")
  o <- x$overall
  cont <- x$continuous
  opt <- x$optimization
  budget_mode <- identical(x$mode, "budget_objective")
  worst <- isTRUE(o$objective_worst)
  status <- .joint_bound_status(x$bounds)
  diag <- opt$diagnostics
  kkt_ok <- is.null(diag) || nrow(diag) == 0L || all(diag$pass)
  gap <- diag$value[diag$diagnostic %in% "relative_duality_gap"]
  register <- !is.null(x$certainty)
  objectives <- !is.null(x$objective) && nrow(x$objective) > 0L

  head <- list(
    objective = if (design) .joint_summary_objective(x$mode, worst),
    search = if (design) .joint_search_entry(opt$search, always = TRUE),
    `continuous solve` = if (design) .joint_solve_entry(cont$status, gap)
  )
  field_objective <- if (objectives && design) {
    .fmt_pair(o$objective_value, cont$objective_value)
  }
  budget_entry <- if (design && budget_mode) {
    .joint_budget_entry(
      o$budget,
      if (!register) opt$budget_binding,
      .joint_slack_reason(opt, nrow(x$allocation))
    )
  } else if (!is.null(o$budget)) {
    over <- isTRUE(o$budget_residual < -.budget_slack(o$budget))
    paste0(
      .fmt_amount(o$budget),
      if (over) {
        sprintf(" (exceeded by %s)", .fmt_amount(-o$budget_residual))
      } else {
        ""
      }
    )
  }
  sources <- x$certainty_sources[x$certainty_sources > 0L]
  field <- list(
    n = if (design) .fmt_count_n(o$n) else .fmt_assessed_n(o$n),
    cost = .fmt_amount(o$cost),
    budget = budget_entry,
    `certainty PSUs` = if (register) {
      paste0(
        sum(x$certainty_sources),
        if (length(sources) > 0L) {
          sprintf(" (%s)", paste(sources, names(sources), collapse = ", "))
        } else {
          ""
        }
      )
    },
    `PSUs to draw` = if (register && !is.null(x$certainty$draw)) {
      sprintf("%d of %d", sum(x$certainty$draw), sum(x$certainty$remainder))
    },
    targets = if (o$n_constraints > 0L) {
      sprintf("%d of %d pass", o$n_pass, o$n_constraints)
    },
    `domain floors` = if (o$n_floors > 0L) {
      sprintf("%d of %d met", o$n_floors_pass, o$n_floors)
    },
    bounds = .joint_bounds_entry(status, none = "none active"),
    objective = if (objectives) {
      .joint_objective_entry(
        worst,
        if (design) field_objective[1L] else .fmt_sig(o$objective_value)
      )
    }
  )
  cc <- if (design) cont$constraints else x$constraints
  binding <- cc[cc$.binding, , drop = FALSE]
  continuous <- if (design) {
    list(
      n = .fmt_sig(cont$n, 7L),
      cost = .fmt_amount(cont$cost),
      binding = if (nrow(binding) > 0L) {
        .joint_constraint_label(binding$name, binding$domain, binding$level)
      },
      objective = if (objectives) {
        .joint_objective_entry(worst, field_objective[2L])
      },
      `budget sensitivity` = if (
        budget_mode && is.finite(opt$budget_sensitivity %||% NA_real_)
      ) {
        sprintf("%s per unit of budget", .fmt_sig(opt$budget_sensitivity))
      } else if (budget_mode && isTRUE(opt$budget_binding)) {
        "not reported"
      }
    )
  }

  precision <- if (o$n_constraints > 0L) {
    if (design) {
      oc <- x$constraints
      tab <- .joint_constraint_rows(oc, "integer")
      tab$continuous <- mapply(
        .fmt_versus,
        cont$constraints$.achieved,
        cont$constraints$.target
      )
    } else {
      oc <- x$constraints
      tab <- .joint_constraint_rows(oc, "achieved")
    }
    if (!all(oc$.pass)) {
      tab$pass <- ifelse(oc$.pass, "yes", "no")
    }
    tab
  }
  floors <- x$domain_floors
  objective <- if (objectives) {
    if (design) {
      .joint_objective_rows(x$objective, cont$objective)
    } else {
      .joint_objective_rows(x$objective)
    }
  }
  active <- status != "interior"
  bounds <- if (any(active)) {
    b <- x$bounds[active, , drop = FALSE]
    data.frame(
      stratum = b$stratum,
      lower = .fmt_input(b$lower),
      n = .fmt_input(if (design) b$integer else b$supplied),
      upper = .fmt_input(b$upper),
      status = status[active],
      stringsAsFactors = FALSE
    )
  }
  certainty <- if (register && nrow(x$certainty) > 0L) {
    tab <- x$certainty
    tab$threshold <- vapply(round(tab$threshold), .fmt_count_n, "")
    tab
  }
  a <- x$assumptions
  df <- unique(a$df[is.finite(a$df)])
  assumptions <- list(
    alpha = .fmt_input(a$alpha),
    `variance model` = a$variance_model,
    `feasibility tolerance` = if (
      !isTRUE(all.equal(a$feasibility_tolerance, 1e-6))
    ) {
      .fmt_input(a$feasibility_tolerance)
    },
    fpc = if (!is.null(a$fpc) && !identical(a$fpc, "unit")) {
      if (identical(a$fpc, "none")) "none" else "by stage"
    },
    df = if (length(df) > 0L) .fmt_input(df)
  )
  model <- a$model
  inputs <- if (
    !is.null(model) &&
      nrow(model) > 0L &&
      any(vapply(
        intersect(
          c("deff", "response_rate", "eligibility_rate", "eligible_per_unit"),
          names(model)
        ),
        function(nm) any(model[[nm]] != 1),
        logical(1L)
      ))
  ) {
    cc <- x$constraints
    i <- match(model$constraint, cc$constraint)
    label <- .joint_constraint_label(cc$name[i], cc$domain[i], cc$level[i])
    label[is.na(i)] <- model$constraint[is.na(i)]
    out <- data.frame(
      stratum = model$stratum,
      name = label,
      mean = .fmt_sig(model$mean),
      variance = .fmt_sig(model$variance),
      deff = .fmt_input(model$deff),
      resp_rate = .fmt_input(model$response_rate),
      stringsAsFactors = FALSE
    )
    for (nm in intersect(
      c("eligibility_rate", "eligible_per_unit"),
      names(model)
    )) {
      out[[nm]] <- .fmt_input(model[[nm]])
    }
    out
  }
  failed <- design && (!identical(cont$status, "optimal") || !kkt_ok)
  where <- "the summary object"

  c(
    .joint_title_summary(x, design),
    .block_lines(head),
    "",
    .basis_heading(x$basis),
    .block_lines(field),
    if (design) {
      c(
        "",
        if (register) "Continuous relaxation" else "Continuous solution",
        .block_lines(continuous)
      )
    },
    .joint_table(
      "Allocation",
      .joint_allocation_rows(x$allocation, design),
      20L,
      where
    ),
    .stage_lines(x$allocation, 20L, where),
    .joint_table("Precision", precision, 20L, where),
    .joint_table(
      "Missed domain floors",
      .joint_missed_floors(floors, if (design) "integer" else "achieved"),
      20L,
      where
    ),
    .joint_table("Objective", objective, 20L, where),
    if (design) .joint_sensitivity_lines(x, budget_mode),
    .joint_table(
      sprintf(
        "Bounds (%d of %s at %s bound)",
        sum(active),
        .fmt_count_noun(length(active), "stratum", "strata"),
        if (any(grepl("violation", status))) "or outside a" else "a"
      ),
      bounds,
      20L,
      where
    ),
    .joint_table("Certainty split", certainty, 20L, where),
    if (failed) {
      c(
        "",
        "Optimization",
        .block_lines(list(
          classification = opt$classification,
          converged = if (isTRUE(opt$converged)) "yes" else "no",
          iterations = if (!is.null(opt$iterations)) {
            as.character(opt$iterations)
          }
        ))
      )
    },
    if (design && !kkt_ok) {
      .joint_table(
        "KKT certification",
        data.frame(
          diagnostic = diag$diagnostic,
          value = .fmt_sig(diag$value),
          tolerance = .fmt_input(diag$tolerance),
          pass = ifelse(diag$pass, "yes", "no"),
          stringsAsFactors = FALSE
        ),
        20L,
        where
      )
    },
    "",
    "Assumptions",
    .block_lines(assumptions),
    .joint_table("Planning inputs", inputs, 20L, where)
  )
}

#' The title of a joint summary, read from the summary itself
#' @keywords internal
#' @noRd
.joint_title_summary <- function(x, design) {
  strata <- nrow(x$allocation)
  parts <- c(
    "Bethel",
    if (!is.null(x$certainty)) {
      "PSU register"
    } else if (x$stages > 1L) {
      sprintf("%d stages", x$stages)
    },
    .fmt_count_noun(strata, "stratum", "strata")
  )
  sprintf(
    "Joint allocation%s (%s)",
    if (design) "" else " precision",
    paste(parts, collapse = ", ")
  )
}

#' The sensitivity of the binding targets, its note and equal priorities
#' @keywords internal
#' @noRd
.joint_sensitivity_lines <- function(x, budget_mode) {
  cc <- x$continuous$constraints
  b <- cc[cc$.binding, , drop = FALSE]
  change <- function(v) ifelse(is.na(v), "not reported", .fmt_sig(v))
  tab <- if (nrow(b) > 0L) {
    out <- data.frame(
      name = .joint_constraint_label(b$name, b$domain, b$level),
      target = paste(b$.metric, .fmt_input(b$.target)),
      `cost change` = change(b$.sensitivity),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    if (budget_mode && ".objective_sensitivity" %in% names(b)) {
      out$`objective change` <- change(b$.objective_sensitivity)
    }
    out
  }
  w <- x$optimization$objective_weights
  priorities <- if (!is.null(w) && !anyNA(w)) {
    ob <- x$objective
    i <- match(names(w), ob$component)
    label <- .joint_constraint_label(ob$name[i], ob$domain[i], ob$level[i])
    label[is.na(i)] <- names(w)[is.na(i)]
    data.frame(name = label, priority = .fmt_input(unname(w)))
  }
  note <- x$sensitivity_note
  if (is.null(tab) && budget_mode) {
    note <- note[-1L]
  }
  c(
    .joint_table(
      "Sensitivity of the binding targets",
      tab,
      20L,
      "$constraints"
    ),
    if (length(note) > 0L) {
      c(
        if (is.null(tab)) "",
        strwrap(paste(note, collapse = " "), width = getOption("width", 80L))
      )
    },
    .joint_table(
      "Equivalent sum-rule priorities",
      priorities,
      20L,
      "$optimization$objective_weights"
    )
  )
}
