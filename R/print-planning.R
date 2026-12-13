## Console display of planning components: variance components, design
## effects, design degrees of freedom and stratum boundaries

#' How the components were obtained, as pieces of a block row
#' @keywords internal
#' @noRd
.varcomp_design_pieces <- function(x) {
  sel <- x$selection
  if (is.null(sel) || anyNA(sel)) {
    return(NULL)
  }
  stage <- sub(
    "^stage_([0-9]+)$",
    "stage \\1",
    names(sel) %||% paste0("stage_", seq_along(sel))
  )
  c(
    paste(toupper(sel), stage),
    if (identical(x$input, "weighted")) "weighted sample" else "frame",
    if (identical(x$estimator, "ratio")) "ratio estimator"
  )
}

#' Display lines of variance components
#' @keywords internal
#' @noRd
.lines_varcomp <- function(x) {
  if (!is.null(x$strata)) {
    tab <- x$strata
    first <- c(
      "stratum",
      grep("^icc", names(tab), value = TRUE),
      grep("^var_ratio", names(tab), value = TRUE),
      grep("^between_relvar", names(tab), value = TRUE),
      grep("^within_relvar", names(tab), value = TRUE),
      "unit_relvar"
    )
    tab <- tab[c(intersect(first, names(tab)), setdiff(names(tab), first))]
    num <- vapply(tab, is.numeric, logical(1L))
    tab[num] <- lapply(tab[num], .fmt_sig)
    tab$stratum <- .summary_label(as.character(tab$stratum))
    return(c(
      sprintf(
        "Variance components (%d stages, %s)",
        x$stages,
        .fmt_count_noun(nrow(tab), "stratum", "strata")
      ),
      .block_lines(list(design = .varcomp_design_pieces(x))),
      .split_table("Strata", tab, "stratum", 20L, "$strata")
    ))
  }
  if (identical(x$source, "deff")) {
    take <- x$params[["take"]]
    nominal <- x$params[["take_nominal"]]
    deff <- x$var_ratio * (1 + x$icc * (take - 1))
    rows <- list(
      icc = .fmt_sig(x$icc),
      var_ratio = .fmt_sig(x$var_ratio),
      unit_relvar = if (!is.na(x$unit_relvar)) {
        paste(.fmt_sig(x$unit_relvar), "(from p)")
      },
      basis = paste0(
        sprintf("deff = %s at take = %s", .fmt_sig(deff), .fmt_sig(take)),
        if (isTRUE(abs(take - nominal) > 1e-8)) {
          sprintf(" (nominal %s, size-weighted)", .fmt_sig(nominal))
        }
      ),
      note = if (is.na(x$unit_relvar)) {
        "between_relvar, within_relvar and unit_relvar are not identified by a design effect"
      } else {
        "between_relvar and within_relvar are not identified by a design effect"
      }
    )
    return(c(
      sprintf(
        "Variance components (%d stages, from a design effect)",
        x$stages
      ),
      .block_lines(rows)
    ))
  }
  within_relvar <- as.list(.fmt_sig(x$within_relvar))
  names(within_relvar) <- if (
    length(x$within_relvar) > 1L && !is.null(names(x$within_relvar))
  ) {
    names(x$within_relvar)
  } else {
    rep("within_relvar", length(x$within_relvar))
  }
  rows <- c(
    list(
      icc = .fmt_sig(x$icc),
      var_ratio = .fmt_sig(x$var_ratio),
      between_relvar = .fmt_sig(x$between_relvar)
    ),
    within_relvar,
    list(
      unit_relvar = .fmt_sig(x$unit_relvar),
      design = .varcomp_design_pieces(x)
    )
  )
  c(
    sprintf("Variance components (%d stages)", x$stages),
    .block_lines(rows)
  )
}

#' Component names as they read in a display
#' @keywords internal
#' @noRd
.deff_display_labels <- function(components) {
  tolower(.deff_component_labels(components))
}

#' Display lines of a design effect
#' @keywords internal
#' @noRd
.lines_deff <- function(x) {
  components <- attr(x, "components", exact = TRUE)
  rows <- list(
    deff = .fmt_sig(as.double(x)),
    components = if (length(components) > 1L) {
      paste(.deff_display_labels(names(components)), .fmt_sig(components))
    },
    basis = .deff_summary_basis(components)
  )
  c("Design effect (planning)", .block_lines(rows))
}

#' Display lines of the summary of a design effect
#' @keywords internal
#' @noRd
.lines_summary_deff <- function(x) {
  labels <- .deff_display_labels(names(x$components))
  tab <- data.frame(
    component = c(labels, "overall"),
    deff = .fmt_sig(c(unname(x$components), x$deff)),
    stringsAsFactors = FALSE
  )
  notes <- x$notes
  keep <- nzchar(notes %||% character(0))
  assumptions <- if (any(keep)) {
    stats::setNames(as.list(unname(notes[keep])), labels[keep])
  }
  c(
    "Design effect summary",
    .block_lines(list(
      basis = x$basis,
      rule = if (length(x$components) > 1L) "the components multiply"
    )),
    .joint_table("Components", tab, 20L, "$components"),
    if (!is.null(assumptions)) c("", "Assumptions", .block_lines(assumptions))
  )
}

#' The counted units and constraints behind a design df
#' @keywords internal
#' @noRd
.df_count_text <- function(x) {
  units <- if (identical(attr(x, "stage", exact = TRUE), "psu")) {
    "PSUs"
  } else {
    "units"
  }
  n_strata <- attr(x, "n_strata", exact = TRUE)
  zoned <- !is.null(attr(x, "strata", exact = TRUE)$n_variance_strata)
  constraint <- if (zoned) "variance stratum" else "stratum"
  if (n_strata != 1L) {
    constraint <- if (zoned) "variance strata" else "strata"
  }
  sprintf(
    "%s %s - %d %s",
    format(attr(x, "n_units", exact = TRUE)),
    units,
    n_strata,
    constraint
  )
}

#' A df as a whole number when it is one, else four significant digits
#' @keywords internal
#' @noRd
.fmt_df <- function(v) {
  out <- .fmt_sig(v)
  whole <- !is.na(v) & v == round(v)
  out[whole] <- format(v[whole], scientific = FALSE, trim = TRUE)
  out
}

#' Display lines of design degrees of freedom
#' @keywords internal
#' @noRd
.lines_df <- function(x) {
  satterthwaite <- identical(attr(x, "method", exact = TRUE), "satterthwaite")
  strata <- attr(x, "strata", exact = TRUE)
  flagged <- if (!is.null(strata)) strata$.status != "ok" else logical(0)
  domains <- attr(x, "domains", exact = TRUE)
  rows <- list(
    df = if (satterthwaite) {
      paste(.fmt_df(as.double(x)), "(Satterthwaite)")
    } else {
      sprintf("%s (%s)", .fmt_df(as.double(x)), .df_count_text(x))
    },
    nominal = if (satterthwaite) {
      sprintf(
        "%s (%s)",
        .fmt_df(attr(x, "nominal", exact = TRUE)),
        .df_count_text(x)
      )
    },
    `no df from` = if (any(flagged)) {
      sprintf("%s (%s)", strata$stratum[flagged], strata$.status[flagged])
    },
    domains = if (!is.null(domains)) {
      sprintf(
        "%d, df from %s to %s",
        nrow(domains),
        .fmt_df(min(domains$.df)),
        .fmt_df(max(domains$.df))
      )
    }
  )
  c("Design degrees of freedom (planning)", .block_lines(rows))
}

#' Display lines of the summary of design degrees of freedom
#' @keywords internal
#' @noRd
.lines_summary_df <- function(x) {
  block <- .block_lines(list(
    stage = if (identical(x$stage, "psu")) "PSU" else "element",
    basis = x$basis,
    note = if (is.null(x$strata)) "per-stratum counts were not supplied"
  ))
  if (is.null(x$strata)) {
    tab <- data.frame(
      scope = "overall",
      units = format(x$n_units),
      constraints = format(x$n_strata),
      `design df` = .fmt_df(x$df),
      check.names = FALSE
    )
    return(c(
      "Design degrees of freedom summary",
      block,
      .joint_table("Overall", tab, 1L, "")
    ))
  }
  s <- x$strata
  status <- s$.status
  census <- status == "census"
  counted <- ifelse(census, 0, s$n_units)
  tab <- data.frame(
    stratum = c(.summary_label(as.character(s$stratum)), "overall"),
    stringsAsFactors = FALSE
  )
  if (any(census)) {
    tab$sampled <- format(c(s$n_units, sum(s$n_units)), trim = TRUE)
    tab$counted <- format(c(counted, x$n_units), trim = TRUE)
  } else {
    tab$units <- format(c(counted, x$n_units), trim = TRUE)
  }
  tab$constraints <- format(
    c(s$n_variance_strata %||% as.integer(!census), x$n_strata),
    trim = TRUE
  )
  tab$`design df` <- .fmt_df(c(s$df, x$df))
  if (identical(x$method, "satterthwaite") && !is.null(s$.share)) {
    tab$`variance share` <- .fmt_sig(c(s$.share, sum(s$.share, na.rm = TRUE)))
  }
  if (any(status != "ok")) {
    tab$status <- c(status, "")
  }
  domains <- x$domains
  if (!is.null(domains)) {
    id_cols <- setdiff(
      names(domains),
      c(".domain", ".n_units", ".df", ".status")
    )
    if (length(id_cols) > 0L) {
      domains$.domain <- NULL
    }
    domains$.df <- .fmt_df(domains$.df)
    names(domains) <- sub("^\\.n_units$", "units", names(domains))
    names(domains) <- sub("^\\.df$", "design df", names(domains))
    names(domains) <- sub("^\\.(domain|status)$", "\\1", names(domains))
    domains[] <- lapply(domains, function(v) {
      if (is.numeric(v)) format(v, trim = TRUE) else as.character(v)
    })
  }
  c(
    "Design degrees of freedom summary",
    block,
    .split_table("Strata", tab, "stratum", 30L, "summary()$strata"),
    .split_table(
      "Domains (not additive to the overall row)",
      domains,
      intersect(c("domain", id_cols), names(domains))[1L],
      30L,
      "summary()$domains"
    )
  )
}

#' The search entry of a boundary search, only when it fell short
#' @keywords internal
#' @noRd
.strata_search_entry <- function(search) {
  status <- search$status
  if (!identical(status, "gap") && !identical(status, "limit")) {
    return(NULL)
  }
  c(
    if (identical(status, "gap")) {
      sprintf("within %.3g%% of a bound", 100 * search$gap)
    } else {
      sprintf("stopped at the node limit, gap %.3g%%", 100 * search$gap)
    },
    sprintf("bound %s", format(signif(search$bound, 6), big.mark = ","))
  )
}

#' Display lines of stratum boundaries
#' @keywords internal
#' @noRd
.lines_strata <- function(x) {
  p <- x$params
  method <- switch(
    x$method,
    cumrootf = "Dalenius-Hodges",
    geo = "Geometric",
    lh = "LH-inspired coordinate search",
    kozak = "Kozak random search",
    x$method
  )
  take_all <- x$strata$take_all %||% rep(FALSE, nrow(x$strata))
  rate <- (p$resp_rate %||% 1) * (p$eligibility_rate %||% 1)
  n <- .whole_count(x$n)
  pair <- function(nm, v) {
    if (!is.null(v) && !isTRUE(all.equal(v, 1))) {
      sprintf("%s = %s", nm, .fmt_input(v))
    }
  }
  rows <- list(
    method = c(
      method,
      if (isTRUE(x$converged)) "converged",
      if (isFALSE(x$converged)) "not converged"
    ),
    n = format(n),
    `expected respondents` = if (rate < 1) .fmt_expected(n * rate),
    cv = if (!is.null(p$cv_target)) {
      sprintf(
        "%s (target %s)",
        .fmt_versus(x$cv, p$cv_target),
        .fmt_input(p$cv_target)
      )
    } else {
      .fmt_sig(x$cv)
    },
    allocation = if (is.character(x$alloc)) {
      if (identical(x$alloc, "power")) {
        sprintf("power, alloc_q = %s", .fmt_input(p$alloc_q))
      } else {
        x$alloc
      }
    },
    `take all` = if (any(take_all)) {
      paste0(
        if (sum(take_all) > 1L) "strata " else "stratum ",
        paste(x$strata$stratum[take_all], collapse = ", "),
        if (!is.null(p$take_all_above)) {
          paste(", values above", .fmt_boundary(unname(p$take_all_above)))
        }
      )
    },
    search = .strata_search_entry(x$search),
    assumptions = c(
      pair("deff", p$deff),
      pair("resp_rate", p$resp_rate),
      pair("eligibility_rate", p$eligibility_rate)
    )
  )
  df <- x$strata
  tab <- data.frame(
    stratum = as.character(df$stratum),
    lower = .fmt_boundary(df$lower),
    upper = .fmt_boundary(df$upper),
    N = format(df$N, trim = TRUE),
    share = sprintf("%.3f", df$share),
    sd = sprintf("%.1f", df$sd),
    mean = sprintf("%.1f", df$mean),
    n = format(df$n, trim = TRUE),
    stringsAsFactors = FALSE
  )
  c(
    sprintf(
      "Strata boundaries (%s)",
      .fmt_count_noun(x$n_strata, "stratum", "strata")
    ),
    .block_lines(rows),
    .split_table("Strata", tab, "stratum", 30L, "$strata")
  )
}
