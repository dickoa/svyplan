## Console display of pooled and change sizes and of one-stage precision

#' The scale a repeated-survey estimate is stated on, in a title
#' @keywords internal
#' @noRd
.repeated_scale <- function(p) {
  if (!is.null(p[["r"]])) {
    "ratio of totals"
  } else if (!is.null(p[["p"]])) {
    "proportion"
  } else {
    "mean"
  }
}

#' Title of a pooled or change result
#' @keywords internal
#' @noRd
.repeated_title <- function(lead, type, p) {
  sprintf(
    "%s %s (%s)",
    lead,
    if (identical(type, "pooled")) "pooled estimate" else "change",
    .repeated_scale(p)
  )
}

#' The size row of a pooled or change result
#' @keywords internal
#' @noRd
.repeated_n_row <- function(shown, note = NULL) {
  if (length(shown) == 1L) {
    list(`n per occasion` = paste(c(shown, note), collapse = " "))
  } else {
    list(n = paste(c(paste(shown, collapse = " then "), note), collapse = " "))
  }
}

#' A per-occasion figure, or one per occasion when the two sizes differ
#' @keywords internal
#' @noRd
.per_occasion <- function(shown) {
  if (length(shown) == 1L) {
    paste(shown, "per occasion")
  } else {
    paste(shown, collapse = " then ")
  }
}

#' Expected respondents per occasion at the sizes shown
#' @keywords internal
#' @noRd
.repeated_yield_row <- function(n, p) {
  label <- .net_label(p)
  if (is.null(label)) {
    return(NULL)
  }
  if (identical(label, "net")) {
    label <- "expected respondents"
  }
  stats::setNames(list(.per_occasion(.fmt_expected(n * .net_rate(p)))), label)
}

#' The inputs a pooled or change result rests on, as `arg = value` pairs
#' @keywords internal
#' @noRd
.repeated_assumptions <- function(type, p) {
  pair <- function(nm, v) if (!is.null(v)) sprintf("%s = %s", nm, v)
  vec <- function(v) if (!is.null(v)) .fmt_input_vector(v)
  estimand <- if (!is.null(p[["r"]])) {
    c(
      pair("r", vec(p[["r"]])),
      if (is.null(p[["cv_num"]])) {
        pair("unit_relvar", vec(p[["unit_relvar"]]))
      } else {
        c(
          pair("cv_num", vec(p[["cv_num"]])),
          pair("cv_den", vec(p[["cv_den"]])),
          pair("component_cor", vec(p[["component_cor"]]))
        )
      }
    )
  } else if (!is.null(p[["p"]])) {
    pair(
      "p",
      if (length(p[["p"]]) == 1L) {
        .fmt_prob(p[["p"]], "%.4g")
      } else {
        sprintf(
          "(%s)",
          paste(vapply(p[["p"]], .fmt_prob, "", "%.4g"), collapse = ", ")
        )
      }
    )
  } else {
    c(
      pair("var", vec(p[["var"]])),
      pair("mu", vec(p[["mu"]])),
      pair("change", vec(p[["change"]]))
    )
  }
  c(
    pair("occasions", vec(p[["occasions"]])),
    estimand,
    pair("deff", vec(p[["deff"]])),
    if ((p[["resp_rate"]] %||% 1) < 1) pair("resp_rate", vec(p[["resp_rate"]])),
    pair("eligibility_rate", vec(p[["eligibility_rate"]])),
    pair("eligible_per_unit", vec(p[["eligible_per_unit"]])),
    if (identical(type, "change") && !isTRUE((p[["ratio"]] %||% 1) == 1)) {
      pair("ratio", vec(p[["ratio"]]))
    },
    pair("cor_decay", vec(p[["cor_decay"]])),
    if (any(is.finite(p[["N"]] %||% Inf))) pair("N", vec(p[["N"]])),
    pair("df", vec(p[["df"]]))
  )
}

#' The between-occasion covariance of a pooled or change result
#'
#' Names the lag-1 overlap and correlation, how far the shared units
#' reach, a covariance that comes only from the finite population, and the
#' share of the independent-samples variance a change keeps.
#' @keywords internal
#' @noRd
.repeated_covariance <- function(type, p) {
  ov <- as.numeric(p$overlap %||% 0)
  rho <- as.numeric(p$overlap_cor %||% 0)
  draw <- if (nzchar(.fmt_overlap_draw(p))) "independent draws"
  rotation <- identical(type, "pooled") &&
    .pooled_coupled(p[["overlap_rotation"]], p$overlap_draw %||% "fixed") &&
    all(is.finite(p$N %||% Inf)) &&
    any(rho[ov == 0] > 0)
  if (all(ov * rho == 0) && !rotation && is.null(draw)) {
    return(c("none (overlap x overlap_cor = 0)", draw))
  }
  if (identical(type, "change")) {
    share <- p[["overlap_share"]] %||% .change_var_share(p)
    return(c(
      sprintf("overlap = %s", .fmt_input(ov)),
      sprintf("overlap_cor = %s", .fmt_input(rho)),
      if (!is.na(share)) {
        sprintf("%.1f%% of the independent variance", 100 * share)
      },
      draw
    ))
  }
  if (!any(ov > 0)) {
    return(c(
      "overlap = 0 at every lag",
      sprintf("overlap_cor = %s at lag 1", .fmt_input(rho[1L])),
      "disjoint cohorts",
      draw
    ))
  }
  c(
    sprintf("overlap = %s", .fmt_input(ov[1L])),
    sprintf("overlap_cor = %s at lag 1", .fmt_input(rho[1L])),
    sprintf("shared out to lag %d", max(which(ov > 0))),
    draw
  )
}

#' Display lines of a pooled or change size
#' @keywords internal
#' @noRd
.lines_repeated_n <- function(x) {
  p <- x$params
  pooled <- identical(x$type, "pooled")
  field <- if (!is.null(x[["n_int"]])) x[["n_int"]] else .whole_count(x$n)
  rows <- c(
    .repeated_n_row(vapply(field, .fmt_count_n, "")),
    .repeated_yield_row(field, p),
    list(covariance = .repeated_covariance(x$type, p)),
    .single_n_target(p),
    list(assumptions = .repeated_assumptions(x$type, p))
  )
  c(
    .repeated_title("Sample size for", x$type, p),
    .block_lines(rows)
  )
}

#' Precision rows shared by the one-stage and repeated assessments
#' @keywords internal
#' @noRd
.precision_rows <- function(x, alpha) {
  level <- .fmt_level(alpha %||% 0.05)
  val <- function(v) if (!is.null(v) && !is.na(v[1L])) .fmt_sig(v[1L])
  list(
    se = val(x$se),
    moe = if (!is.null(val(x$moe))) paste(val(x$moe), level),
    cv = val(x$cv),
    rmoe = if (!is.null(val(x$rmoe))) paste(val(x$rmoe), level)
  )
}

#' A size as evaluated, seven digits when it is fractional
#' @keywords internal
#' @noRd
.fmt_evaluated <- function(v) {
  ifelse(v == floor(v), vapply(v, .fmt_count_n, ""), .fmt_sig(v, 7L))
}

#' Display lines of a pooled or change assessment
#' @keywords internal
#' @noRd
.lines_repeated_prec <- function(x) {
  p <- x$params
  pooled <- identical(x$type, "pooled")
  n <- p$n
  rows <- c(
    .repeated_n_row(
      .fmt_evaluated(n),
      if (!is.null(note <- .continuous_optimum_note(p))) sprintf("(%s)", note)
    ),
    .repeated_yield_row(n, p),
    list(covariance = .repeated_covariance(x$type, p)),
    .precision_rows(x, p$alpha),
    list(assumptions = .repeated_assumptions(x$type, p))
  )
  c(
    .repeated_title("Sampling precision for", x$type, p),
    .block_lines(rows)
  )
}

#' Display lines of a proportion, mean or ratio assessment
#' @keywords internal
#' @noRd
.lines_single_prec <- function(x) {
  p <- x$params
  n <- sum(p$n)
  rate <- (p[["resp_rate"]] %||% 1) * (p[["eligibility_rate"]] %||% 1)
  epu <- p[["eligible_per_unit"]]
  solved <- x$solved
  assumptions <- .single_n_assumptions(x)
  if (!is.null(solved)) {
    assumptions <- assumptions[!startsWith(assumptions, paste(solved, "="))]
  }
  rows <- c(
    list(
      n = paste0(
        .fmt_evaluated(n),
        if (length(p$n) > 1L) sprintf(" (%d strata)", length(p$n)) else "",
        if (!is.null(note <- .continuous_optimum_note(p))) {
          sprintf(" (%s)", note)
        } else {
          ""
        }
      ),
      `expected respondents` = if (is.null(epu) && rate < 1) {
        .fmt_expected(sum(p$n * rate))
      },
      `eligible respondents` = if (!is.null(epu)) {
        .fmt_expected(sum(p$n * rate * epu))
      }
    ),
    if (!is.null(solved)) {
      stats::setNames(
        list(sprintf("%s (solved)", .fmt_sig(p[[solved]]))),
        solved
      )
    },
    .precision_rows(x, p$alpha),
    list(
      `expected cases` = if (!is.null(x$expected_cases)) {
        .fmt_expected(x$expected_cases)
      },
      assumptions = assumptions
    )
  )
  title <- sub(
    "^Sample size for",
    "Sampling precision for",
    .single_n_title(x$type, x$method)
  )
  c(title, .block_lines(rows))
}

#' Display lines of the summary of a pooled or change size
#' @keywords internal
#' @noRd
.lines_summary_repeated_n <- function(x) {
  pooled <- identical(x$kind, "pooled")
  a <- x$assumptions
  level <- .fmt_level(a$alpha %||% 0.05)
  s <- if (pooled) as.list(x$sizes) else x$n
  s <- s[!vapply(s, function(v) is.null(v) || all(is.na(v)), logical(1L))]
  both <- function(v) paste(v, collapse = " then ")
  basis <- if (!is.null(s$eligible)) {
    "eligible respondents"
  } else if (!is.null(s$respondents)) {
    "respondents"
  } else {
    "n"
  }
  sizes <- list(
    continuous = both(.fmt_sig(s$continuous, 7L)),
    n = both(vapply(s$field, .fmt_count_n, "")),
    `total n` = if (pooled) {
      sprintf(
        "%s over %d occasions",
        .fmt_count_n(s$total_field),
        as.integer(x$occasions)
      )
    },
    `expected respondents` = if (!is.null(s$respondents)) {
      both(.fmt_expected(s$respondents))
    },
    `eligible respondents` = if (!is.null(s$eligible)) {
      both(.fmt_expected(s$eligible))
    },
    `effective n` = sprintf(
      "%s (%s / deff)",
      both(.fmt_expected(s$effective)),
      basis
    )
  )
  pr <- x$precision
  leveled <- function(v, m) if (m %in% c("moe", "rmoe")) paste(v, level) else v
  precision <- list(
    covariance = if (!is.null(x$overlap_line)) {
      strsplit(x$overlap_line, ", ", fixed = TRUE)[[1L]]
    }
  )
  scale <- x$target$scale
  if (!is.null(scale)) {
    precision[[scale]] <- sprintf(
      "%s (target %s)",
      leveled(.fmt_versus(pr[[scale]], x$target$value), scale),
      .fmt_input(x$target$value)
    )
  }
  for (m in setdiff(c("se", "moe", "cv", "rmoe"), scale)) {
    if (!is.na(pr[[m]])) {
      precision[[m]] <- leveled(.fmt_sig(pr[[m]]), m)
    }
  }
  covaried <- any((a$overlap %||% 0) > 0) || any((a$overlap_cor %||% 0) > 0)
  estimand <- intersect(
    c(
      "p",
      "r",
      "unit_relvar",
      "cv_num",
      "cv_den",
      "component_cor",
      "var",
      "mu",
      "change"
    ),
    names(a)
  )
  shown <- c(
    a[estimand],
    list(
      deff = a$deff,
      resp_rate = if ((a$resp_rate %||% 1) < 1) a$resp_rate,
      eligibility_rate = a$eligibility_rate,
      eligible_per_unit = a$eligible_per_unit,
      ratio = a$ratio,
      overlap = if (covaried && !pooled) a$overlap,
      overlap_cor = if (covaried && !pooled) a$overlap_cor,
      cor_decay = a$cor_decay,
      overlap_draw = if (
        identical(a$overlap_draw, "independent") && covaried && !is.null(a$N)
      ) {
        a$overlap_draw
      },
      N = a$N,
      df = a$df
    )
  )
  shown <- shown[!vapply(shown, is.null, logical(1L))]
  assumptions <- lapply(shown, function(v) {
    if (is.character(v)) {
      v
    } else if (length(unique(v)) == 1L) {
      .fmt_input(v[1L])
    } else {
      .fmt_input_vector(v)
    }
  })
  c(
    sprintf(
      "Sample size for %s",
      if (pooled) {
        sprintf("pooled estimate (%d occasions)", as.integer(x$occasions))
      } else {
        "change between two occasions"
      }
    ),
    "",
    "Sizes, per occasion",
    .block_lines(sizes),
    "",
    sprintf("Precision at n = %s", both(vapply(s$field, .fmt_count_n, ""))),
    .block_lines(precision),
    "",
    "Assumptions",
    .block_lines(assumptions)
  )
}
