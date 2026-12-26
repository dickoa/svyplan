## Console display of cluster designs and their assessments

#' The title of a cluster design, optimal only for a proven whole design
#' @keywords internal
#' @noRd
.cluster_title <- function(
  stages,
  search,
  mode,
  indicators = 0L,
  domains = 0L,
  costed = TRUE
) {
  proven <- costed &&
    (is.null(search$status) || identical(search$status, "optimal"))
  parts <- c(
    sprintf("%d stages", stages),
    if (domains > 0L) {
      .fmt_count_noun(domains, "domain")
    } else if (indicators > 1L) {
      .fmt_count_noun(indicators, "indicator")
    },
    mode
  )
  sprintf(
    "%s (%s)",
    if (proven) "Optimal cluster allocation" else "Cluster allocation",
    paste(parts, collapse = ", ")
  )
}

#' The stage sizes as a product, with the total in units
#' @keywords internal
#' @noRd
.cluster_chain <- function(n, fmt = .fmt_count_n, total = TRUE) {
  chain <- paste(vapply(n, fmt, ""), collapse = " x ")
  if (total) sprintf("%s (%s units)", chain, fmt(prod(n))) else chain
}

#' Stage names, when the user supplied them
#' @keywords internal
#' @noRd
.cluster_stage_names <- function(n) {
  nms <- names(n)
  if (is.null(nms) || identical(nms, paste0("stage_", seq_along(n)))) {
    return(NULL)
  }
  paste(nms, collapse = " x ")
}

#' A vector input as one value or a parenthesized list
#' @keywords internal
#' @noRd
.fmt_input_vector <- function(v) {
  shown <- ifelse(is.na(v), "NA", .fmt_input(v))
  if (length(v) == 1L) shown else sprintf("(%s)", paste(shown, collapse = ", "))
}

#' The search entry of a cluster design stopped at its node limit
#' @keywords internal
#' @noRd
.cluster_search_entry <- function(search, mode) {
  if (!identical(search$status, "limit")) {
    return(NULL)
  }
  limited <- search$by_domain %||% character(0)
  limited <- names(limited)[limited == "limit"]
  c(
    sprintf(
      "stopped at the node limit of %s%s",
      format(search$max_nodes, big.mark = ",", scientific = FALSE),
      if (length(limited)) {
        sprintf(" in %s", paste(limited, collapse = " and "))
      } else {
        ""
      }
    ),
    sprintf(
      "the best design found, not proven %s",
      if (identical(mode, "budget")) "most precise" else "cheapest"
    )
  )
}

#' Is the `icc` of a cluster design converted from a published design effect
#' @keywords internal
#' @noRd
.icc_converted <- function(p) {
  identical(p[["icc_source"]], "deff") && identical(p[["fpc"]], "stage")
}

#' The inputs of a cluster design as `arg = value` pairs
#' @keywords internal
#' @noRd
.cluster_assumptions <- function(p, mode, per_domain = FALSE, ind = NULL) {
  pair <- function(nm, v) if (!is.null(v)) sprintf("%s = %s", nm, v)
  resp <- p[["resp_rate"]]
  per_unit <- if ("eligible_per_unit" %in% names(ind)) {
    .summary_constant_rate(.summary_shared_value(ind, "eligible_per_unit"))
  } else {
    p[["eligible_per_unit"]]
  }
  fpc <- p[["fpc"]]
  c(
    pair(
      "budget",
      if (identical(mode, "budget") && !is.null(p$budget)) {
        paste0(
          .fmt_input(p$budget),
          if (per_domain) " per domain" else ""
        )
      }
    ),
    pair("stage_n", if (!is.null(p$stage_n)) .fmt_input_vector(p$stage_n)),
    pair(
      "icc",
      if (!is.null(p$icc)) {
        paste0(
          .fmt_input_vector(p$icc),
          if (.icc_converted(p)) " (from deff)" else ""
        )
      }
    ),
    pair(
      "unit_relvar",
      if (!is.null(p$unit_relvar)) .fmt_input_vector(p$unit_relvar)
    ),
    pair("deff", if (!is.null(p[["deff"]])) .fmt_input(p[["deff"]])),
    pair(
      "resp_rate",
      if (!is.null(resp) && any(resp < 1)) {
        last <- length(resp) > 1L && all(resp[-length(resp)] == 1)
        .fmt_input_vector(unname(if (last) resp[length(resp)] else resp))
      }
    ),
    pair(
      "eligibility_rate",
      if (!is.null(p[["eligibility_rate"]])) .fmt_input(p[["eligibility_rate"]])
    ),
    pair(
      "eligible_per_unit",
      if (!is.null(per_unit)) .fmt_input(per_unit)
    ),
    pair(
      "fixed_cost",
      if (isTRUE(p$fixed_cost > 0)) .fmt_input(p$fixed_cost)
    ),
    pair("N", if (!is.null(p[["N"]])) .fmt_input_vector(unname(p[["N"]]))),
    pair(
      "fpc",
      if (identical(fpc, "none")) {
        "none"
      } else if (!is.null(fpc) && is.null(p[["N"]])) {
        paste0(fpc, ", N from the indicators")
      } else if (identical(fpc, "unit")) {
        "unit"
      }
    ),
    pair("allocation", if (isTRUE(p$joint)) "joint"),
    pair(
      "min_n_domain",
      if (!is.null(p$min_n_domain)) .fmt_input(p$min_n_domain)
    )
  )
}

#' Respondent row of a cluster design, NULL when every unit responds
#' @keywords internal
#' @noRd
.cluster_yield_row <- function(p, total) {
  rate <- prod(p[["resp_rate"]] %||% 1) * (p[["eligibility_rate"]] %||% 1)
  per_unit <- p[["eligible_per_unit"]]
  if (!is.null(per_unit)) {
    list(`eligible respondents` = .fmt_expected(total * rate * per_unit))
  } else if (rate < 1) {
    list(`expected respondents` = .fmt_expected(total * rate))
  }
}

#' The design df row, NULL when it is not defined
#' @keywords internal
#' @noRd
.cluster_df_row <- function(x) {
  value <- tryCatch(suppressWarnings(design_df(x)), error = function(e) NULL)
  if (!is.null(value)) list(`design df` = .fmt_input(as.double(value)))
}

#' Indicator rows of a multi-indicator design at its integer solution
#' @keywords internal
#' @noRd
.cluster_indicator_rows <- function(ind, rows) {
  ind <- ind[rows, , drop = FALSE]
  out <- data.frame(name = .summary_label(ind$name), stringsAsFactors = FALSE)
  if (any(!is.na(ind$domain))) {
    out$domain <- .summary_label(ind$domain)
  }
  out$target <- .fmt_summary_target(ind$target_scale, ind$target)
  out$integer <- vapply(
    seq_len(nrow(ind)),
    function(i) .fmt_versus(ind$achieved[i], ind$target[i]),
    ""
  )
  out
}

#' Whether each indicator misses its target at the integer solution
#' @keywords internal
#' @noRd
.cluster_short <- function(ind) {
  !is.na(ind$cv) & ind$cv > ind$cv_target * (1 + 1e-9)
}

#' Display lines of a cluster design
#' @keywords internal
#' @noRd
.lines_cluster_n <- function(x) {
  p <- x$params
  mode <- .cluster_mode(p)
  search <- .cluster_search_entry(x$search, mode)
  if (!is.null(x$indicators)) {
    return(.lines_cluster_multi_n(x, mode, search))
  }
  cv <- x$cv
  rows <- c(
    list(
      `integer solution` = .cluster_chain(x$n),
      stages = .cluster_stage_names(x$n)
    ),
    .cluster_yield_row(p, x$total_n),
    list(
      cv = if (is.na(cv)) {
        "needs unit_relvar"
      } else if (identical(mode, "cv") && !is.null(p$cv)) {
        sprintf("%s (target %s)", .fmt_versus(cv, p$cv), .fmt_input(p$cv))
      } else {
        .fmt_sig(cv)
      },
      cost = if (!is.na(x$cost)) .fmt_amount(x$cost)
    ),
    .cluster_df_row(x),
    list(search = search, assumptions = .cluster_assumptions(p, mode))
  )
  c(
    .cluster_title(x$stages, x$search, mode, costed = !is.null(p$stage_cost)),
    .block_lines(rows)
  )
}

#' Display lines of a multi-indicator cluster design
#' @keywords internal
#' @noRd
.lines_cluster_multi_n <- function(x, mode, search) {
  p <- x$params
  s <- summary(x)
  ind <- s$indicators
  short <- .cluster_short(ind)
  shown <- if (any(short)) short else ind$binding
  domains <- s$domains
  n_targets <- sprintf("%d of %d pass", sum(!short), length(short))
  floors <- if (!is.null(domains) && !is.null(p$min_n_domain)) {
    sprintf(
      "%d of %d met",
      sum(domains$total_n >= p$min_n_domain),
      nrow(domains)
    )
  }
  rows <- if (is.null(domains)) {
    list(
      `integer solution` = .cluster_chain(x$n),
      stages = .cluster_stage_names(x$n),
      cost = if (!is.null(p$stage_cost)) .fmt_amount(x$cost),
      targets = n_targets
    )
  } else {
    list(
      n = .fmt_count_n(s$total[["total_n"]]),
      n_1 = .fmt_count_n(x$n_1),
      cost = if (!is.null(p$stage_cost)) .fmt_amount(s$total[["cost"]]),
      targets = n_targets,
      `domain floors` = floors
    )
  }
  rows <- c(
    rows,
    list(
      search = search,
      assumptions = .cluster_assumptions(
        p,
        mode,
        per_domain = !is.null(domains) && !isTRUE(p$joint),
        ind = x$indicators
      )
    )
  )
  domain_table <- if (!is.null(domains)) {
    stage_cols <- setdiff(
      names(domains),
      c("domain", "total_n", "cv", "cost", "binding")
    )
    out <- .summary_domain_table(s$domain_values)
    out$`integer solution` <- vapply(
      seq_len(nrow(domains)),
      function(i) .cluster_chain(unlist(domains[i, stage_cols]), total = FALSE),
      ""
    )
    out$n <- vapply(domains$total_n, .fmt_count_n, "")
    out$cv <- .fmt_sig(domains$cv)
    out$cost <- if (!is.null(domains$cost)) .fmt_amount(domains$cost)
    out$binding <- .summary_label(domains$binding)
    out
  }
  c(
    .cluster_title(
      x$stages,
      x$search,
      mode,
      indicators = nrow(x$detail %||% ind),
      domains = if (is.null(domains)) 0L else nrow(domains),
      costed = !is.null(p$stage_cost)
    ),
    .block_lines(rows),
    .joint_table("Domains", domain_table, 12L, "summary()$domains"),
    .joint_table(
      if (any(short)) "Violated" else "Binding",
      .cluster_indicator_rows(ind, which(shown)),
      12L,
      "summary()$indicators"
    )
  )
}

#' Display lines of a cluster assessment
#' @keywords internal
#' @noRd
.lines_cluster_prec <- function(x) {
  p <- x$params
  if (!is.null(x$detail)) {
    return(.lines_cluster_multi_prec(x))
  }
  n <- p$n
  whole <- all(n == floor(n))
  fmt <- if (whole) .fmt_count_n else function(v) .fmt_sig(v, 7L)
  note <- .solution_note(p)
  rows <- c(
    list(
      design = .cluster_chain(n, fmt, total = FALSE),
      stages = .cluster_stage_names(n),
      n = paste0(fmt(prod(n)), if (!is.null(note)) sprintf(" (%s)", note))
    ),
    .cluster_yield_row(p, prod(n)),
    list(
      se = if (!is.na(x$se[1L])) .fmt_sig(x$se[1L]),
      moe = if (!is.na(x$moe[1L])) {
        paste(.fmt_sig(x$moe[1L]), .fmt_level(p$alpha %||% 0.05))
      },
      cv = if (is.na(x$cv[1L])) "needs unit_relvar" else .fmt_sig(x$cv[1L]),
      rmoe = if (!is.null(x$rmoe) && !is.na(x$rmoe[1L])) {
        paste(.fmt_sig(x$rmoe[1L]), .fmt_level(p$alpha %||% 0.05))
      },
      assumptions = .cluster_assumptions(p, "cv")
    )
  )
  c(
    sprintf("Cluster precision (%d stages)", length(n)),
    .block_lines(rows)
  )
}

#' Display lines of a multi-indicator cluster assessment
#' @keywords internal
#' @noRd
.lines_cluster_multi_prec <- function(x) {
  d <- x$detail
  p <- x$params
  stage_cols <- grep("^(n_1|take_[0-9]+)$", names(d), value = TRUE)
  design <- vapply(
    seq_len(nrow(d)),
    function(i) {
      .cluster_chain(unlist(d[i, stage_cols]), .fmt_input, total = FALSE)
    },
    ""
  )
  key <- intersect(p$domain_cols %||% character(0), names(d))
  labels <- as.data.frame(
    lapply(d[key], .summary_label),
    col.names = key,
    check.names = FALSE
  )
  tab <- data.frame(name = .summary_label(d$name), stringsAsFactors = FALSE)
  if (length(key)) {
    tab <- cbind(tab, labels)
  }
  tab$se <- .fmt_sig(d$.se)
  tab$moe <- .fmt_sig(d$.moe)
  tab$rmoe <- .fmt_sig(d$.rmoe)
  tab$cv <- .fmt_sig(d$.cv)
  shared <- length(unique(design)) == 1L
  designs <- if (!shared) {
    out <- if (length(key)) labels else data.frame(name = tab$name)
    out$design <- design
    unique(out)
  }
  n_domains <- if (length(key)) nrow(unique(d[key])) else 0L
  note <- .solution_note(p)
  c(
    sprintf(
      "Cluster precision (%d stages, %s)",
      length(stage_cols),
      if (n_domains > 0L) {
        .fmt_count_noun(n_domains, "domain")
      } else {
        .fmt_count_noun(nrow(d), "indicator")
      }
    ),
    .block_lines(list(
      design = if (shared) {
        paste0(design[1L], if (!is.null(note)) sprintf(" (%s)", note))
      },
      solution = if (!shared) note,
      assumptions = .cluster_assumptions(p, "cv", ind = p$indicators)
    )),
    .joint_table("Designs", designs, 12L, "$detail"),
    .joint_table("Precision", tab, 12L, "$detail")
  )
}

#' Display lines of the summary of a cluster design
#' @keywords internal
#' @noRd
.lines_summary_cluster <- function(x) {
  multi <- identical(x$kind, "multi")
  ind <- x$indicators
  where <- "the summary object"
  header <- .block_lines(list(
    question = x$question,
    search = .cluster_search_entry(x$search, x$mode)
  ))

  design <- if (!is.null(x$design)) {
    d <- x$design
    label <- d$row
    label[label == "total_n"] <- "n"
    if (multi) {
      label[label == "cv"] <- "worst cv"
    }
    if (all(is.na(d$integer[d$row == "cv"]))) {
      keep <- d$row != "cv"
      d <- d[keep, , drop = FALSE]
      label <- label[keep]
    }
    field <- character(nrow(d))
    continuous <- character(nrow(d))
    for (i in seq_len(nrow(d))) {
      row <- d$row[i]
      if (row == "cv") {
        if (is.na(d$integer[i])) {
          field[i] <- "NA"
          continuous[i] <- "NA"
        } else {
          pair <- .fmt_pair(d$integer[i], d$continuous[i])
          field[i] <- pair[1L]
          continuous[i] <- pair[2L]
        }
      } else if (row == "cost") {
        field[i] <- .fmt_amount(d$integer[i])
        continuous[i] <- .fmt_amount(d$continuous[i])
      } else {
        field[i] <- .fmt_count_n(d$integer[i])
        continuous[i] <- .fmt_sig(d$continuous[i], 6L)
      }
    }
    data.frame(
      ` ` = label,
      integer = field,
      continuous = continuous,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }

  field_rows <- if (!multi) {
    f <- x$integer
    c(
      stats::setNames(
        list(.fmt_expected(f[["respondents"]])),
        if (isTRUE(x$eligible)) {
          "eligible respondents"
        } else {
          "expected respondents"
        }
      ),
      list(
        `net take per PSU` = .fmt_sig(f[["net_take"]]),
        `deff (no fpc)` = .fmt_sig(f[["deff"]]),
        `effective n (no fpc)` = .fmt_expected(f[["effective"]]),
        `design df` = if (!is.na(f[["df"]])) .fmt_input(f[["df"]]),
        cv = if (all(is.na(x$design$integer[x$design$row == "cv"]))) {
          "needs unit_relvar"
        }
      )
    )
  } else {
    short <- .cluster_short(ind)
    worst <- .summary_label(x$worst$name)
    if (!is.na(x$worst$domain)) {
      worst <- sprintf("%s in %s", worst, .summary_label(x$worst$domain))
    }
    list(
      n = if (!is.null(x$domains)) .fmt_count_n(x$total[["total_n"]]),
      cost = if (!is.null(x$domains) && !is.na(x$total[["cost"]])) {
        .fmt_amount(x$total[["cost"]])
      },
      targets = sprintf("%d of %d pass", sum(!short), length(short)),
      `worst cv` = sprintf("%s (%s)", .fmt_sig(x$worst$cv), worst),
      binding = sprintf(
        "%s (%s)",
        .summary_label(x$binding),
        x$binding_cause %||% "precision"
      )
    )
  }

  domains <- if (!is.null(x$domains)) {
    dd <- x$domains
    stage_cols <- setdiff(
      names(dd),
      c("domain", "total_n", "cv", "cost", "binding")
    )
    out <- .summary_domain_table(x$domain_values)
    out$`integer solution` <- vapply(
      seq_len(nrow(dd)),
      function(i) .cluster_chain(unlist(dd[i, stage_cols]), total = FALSE),
      ""
    )
    out$n <- vapply(dd$total_n, .fmt_count_n, "")
    out$cv <- .fmt_sig(dd$cv)
    out$cost <- if (!is.null(dd$cost)) .fmt_amount(dd$cost)
    out$binding <- .summary_label(dd$binding)
    out
  }

  precision <- if (multi) {
    out <- .cluster_indicator_rows(ind, seq_len(nrow(ind)))
    if (!all(ind$target_scale == "cv", na.rm = TRUE)) {
      out$cv <- .fmt_sig(ind$cv)
    }
    out$needs <- vapply(.whole_count(ind$needs), .fmt_count_n, "")
    short <- .cluster_short(ind)
    if (any(short)) {
      out$pass <- ifelse(short, "no", "yes")
    }
    out
  }

  cost <- if (!is.null(x$cost)) {
    labels <- names(x$cost)
    labels[labels == "Fixed"] <- "fixed"
    stats::setNames(as.list(.fmt_amount(x$cost)), labels)
  }

  a <- x$assumptions
  a <- a[!vapply(a, is.null, logical(1L))]
  assumptions <- lapply(names(a), function(nm) {
    v <- a[[nm]]
    if (is.character(v)) {
      paste(v, collapse = ", ")
    } else if (identical(nm, "N") || length(v) > 1L) {
      paste(.fmt_input(unname(v)), collapse = ", ")
    } else {
      .fmt_input(v)
    }
  })
  names(assumptions) <- names(a)
  if (!is.null(a$icc_source)) {
    assumptions$icc_1 <- paste(assumptions$icc_1, "(from deff)")
    assumptions$icc_source <- NULL
  }

  inputs <- NULL
  input_keys <- character(0)
  if (multi) {
    cols <- .summary_row_assumption_cols(ind)
    cols <- cols[!vapply(ind[cols], .summary_is_constant, logical(1L))]
    if (length(cols)) {
      inputs <- data.frame(
        name = .summary_label(ind$name),
        stringsAsFactors = FALSE
      )
      if (any(!is.na(ind$domain))) {
        inputs$domain <- .summary_label(ind$domain)
      }
      input_keys <- names(inputs)
      for (nm in cols) {
        inputs[[nm]] <- ifelse(is.na(ind[[nm]]), "", .fmt_input(ind[[nm]]))
      }
    }
  }

  c(
    .cluster_title(
      x$stages,
      x$search,
      x$mode,
      indicators = if (multi) nrow(ind) else 0L,
      domains = if (is.null(x$domains)) 0L else nrow(x$domains),
      costed = !is.null(x$cost) || !is.null(x$assumptions$stage_cost)
    ),
    header,
    .joint_table("Integer and continuous solutions", design, 20L, where),
    .titled_block("Integer solution", field_rows),
    .joint_table("Domains", domains, 20L, where),
    .joint_table("Precision", precision, 20L, where),
    if (!is.null(cost)) c("", "Cost by stage", .block_lines(cost)),
    "",
    "Assumptions",
    .block_lines(assumptions),
    .split_table("Planning inputs", inputs, input_keys, 20L, where)
  )
}
