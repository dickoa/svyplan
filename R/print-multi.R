## Console display of multi-indicator sizes and their assessments

#' The inputs shared by every indicator, as `arg = value` pairs
#' @keywords internal
#' @noRd
.multi_assumptions <- function(a) {
  pair <- function(nm, v) if (!is.null(v)) sprintf("%s = %s", nm, v)
  c(
    pair(
      "alpha",
      if (!is.null(a$alpha) && a$alpha != 0.05) .fmt_input(a$alpha)
    ),
    pair("deff", if (!is.null(a$deff)) .fmt_input(a$deff)),
    pair(
      "resp_rate",
      if (!is.null(a$resp_rate) && a$resp_rate < 1) .fmt_input(a$resp_rate)
    ),
    pair(
      "eligibility_rate",
      if (!is.null(a$eligibility_rate)) .fmt_input(a$eligibility_rate)
    ),
    pair(
      "eligible_per_unit",
      if (!is.null(a$eligible_per_unit)) .fmt_input(a$eligible_per_unit)
    ),
    pair(
      "prop_method",
      if (!is.null(a$prop_method) && a$prop_method != "wald") a$prop_method
    ),
    pair(
      "min_n_domain",
      if (!is.null(a$min_n_domain)) .fmt_input(a$min_n_domain)
    ),
    pair("N", if (!is.null(a$N)) .fmt_count_n(a$N)),
    pair("df", if (!is.null(a$df)) .fmt_input(a$df))
  )
}

#' The constraint that sets a size, as its argument name
#' @keywords internal
#' @noRd
.multi_binding_label <- function(binding) {
  sub("^\\((.*)\\)$", "\\1", .summary_label(binding))
}

#' What binds the domain with the largest indicator requirement
#' @keywords internal
#' @noRd
.multi_largest_binding <- function(s) {
  ind <- s$indicators
  req <- vapply(
    s$domains$domain,
    function(d) max(ind$needs[ind$domain %in% d]),
    numeric(1L)
  )
  s$domains$binding[which.max(req)]
}

#' Indicator rows of a multi-indicator summary at the integer solution
#' @keywords internal
#' @noRd
.multi_indicator_rows <- function(ind, rows, deff = FALSE, needs = TRUE) {
  ind <- ind[rows, , drop = FALSE]
  out <- data.frame(name = .summary_label(ind$name), stringsAsFactors = FALSE)
  if (any(!is.na(ind$domain))) {
    out$domain <- .summary_label(ind$domain)
  }
  out$target <- .fmt_summary_target(ind$target_scale, ind$target)
  out$integer <- vapply(
    seq_len(nrow(ind)),
    function(i) {
      if (is.na(ind$achieved[i])) {
        ""
      } else {
        .fmt_versus(ind$achieved[i], ind$target[i])
      }
    },
    ""
  )
  if (deff) {
    out$deff <- .fmt_input(ind$deff)
  }
  if (needs) {
    out$needs <- vapply(.whole_count(ind$needs), .fmt_count_n, "")
  }
  if (any(ind$constraint != "precision")) {
    out$`set by` <- ifelse(ind$constraint == "precision", "", ind$constraint)
  }
  out
}

#' The domain table of a multi-indicator size
#' @keywords internal
#' @noRd
.multi_domain_rows <- function(s) {
  out <- .summary_domain_table(s$domain_values)
  if (identical(s$assumptions$domain_sampling, "natural")) {
    out$`expected n` <- .fmt_expected(s$domains$integer)
  } else {
    out$n <- vapply(s$domains$integer, .fmt_input, "")
  }
  out$binding <- .multi_binding_label(s$domains$binding)
  out
}

#' Display lines of a multi-indicator size
#' @keywords internal
#' @noRd
.lines_multi_n <- function(x) {
  s <- summary(x)
  ind <- s$indicators
  natural <- identical(x$params$domain_sampling, "natural")
  domains <- !is.null(s$domains)
  rows <- list(
    n = paste0(
      .fmt_count_n(.integer_n(x)),
      if (domains) {
        if (natural) " (largest quota / share)" else " (sum of domain quotas)"
      } else {
        ""
      }
    ),
    `expected respondents` = if (!is.na(s$sizes["respondents"])) {
      .fmt_expected(s$sizes[["respondents"]])
    },
    `largest domain` = if (!is.null(x$n_domain_max)) {
      sprintf(
        "%s (binding %s)",
        .fmt_count_n(.whole_count(x$n_domain_max)),
        .multi_binding_label(.multi_largest_binding(s))
      )
    },
    assumptions = .multi_assumptions(s$assumptions)
  )
  c(
    sprintf(
      "Multi-indicator sample size (%s)",
      if (domains) {
        sprintf(
          "%s, %s",
          .fmt_count_noun(nrow(s$domains), "domain"),
          if (natural) "natural incidence" else "separate quotas"
        )
      } else {
        .fmt_count_noun(nrow(ind), "indicator")
      }
    ),
    .block_lines(rows),
    if (domains) {
      .joint_table("Domains", .multi_domain_rows(s), 12L, "summary()$domains")
    },
    .joint_table(
      "Binding",
      .multi_indicator_rows(ind, which(ind$binding), needs = FALSE),
      12L,
      "summary()$indicators"
    )
  )
}

#' Display lines of the summary of a multi-indicator size
#' @keywords internal
#' @noRd
.lines_summary_multi_n <- function(x) {
  s <- x$sizes
  ind <- x$indicators
  natural <- identical(x$assumptions$domain_sampling, "natural")
  domains <- !is.null(x$domains)
  sizes <- list(
    continuous = .fmt_sig(s[["continuous"]], 7L),
    n = .fmt_count_n(s[["integer"]]),
    `expected respondents` = if (!is.na(s["respondents"])) {
      .fmt_expected(s[["respondents"]])
    },
    `largest domain` = if (!is.null(x$n_domain_max)) {
      sprintf(
        "%s (binding %s)",
        .fmt_count_n(.whole_count(x$n_domain_max)),
        .multi_binding_label(.multi_largest_binding(x))
      )
    },
    binding = local({
      label <- .multi_binding_label(x$binding)
      cause <- x$binding_cause %||% "precision"
      if (identical(label, cause)) label else sprintf("%s (%s)", label, cause)
    })
  )
  precision <- .multi_indicator_rows(
    ind,
    seq_len(nrow(ind)),
    deff = is.null(x$assumptions$deff)
  )
  if (
    is.na(s["respondents"]) && !isTRUE(all.equal(ind$respondents, ind$integer))
  ) {
    precision$respondents <- .fmt_expected(ind$respondents)
    precision <- precision[c(
      setdiff(names(precision), "set by"),
      intersect("set by", names(precision))
    )]
  }
  a <- x$assumptions
  a <- a[!vapply(a, is.null, logical(1L))]
  assumptions <- lapply(a, function(v) {
    if (is.character(v)) paste(v, collapse = ", ") else .fmt_input(v)
  })
  c(
    sprintf(
      "Multi-indicator sample size (%s)",
      if (domains) {
        sprintf(
          "%s, %s",
          .fmt_count_noun(nrow(x$domains), "domain"),
          if (natural) "natural incidence" else "separate quotas"
        )
      } else {
        .fmt_count_noun(nrow(ind), "indicator")
      }
    ),
    .block_lines(list(question = "the n that meets every indicator's target")),
    "",
    "Sizes",
    .block_lines(sizes),
    if (domains) {
      .joint_table("Domains", .multi_domain_rows(x), 20L, "the summary object")
    },
    .split_table(
      "Precision",
      precision,
      intersect(c("name", "domain"), names(precision)),
      20L,
      "the summary object"
    ),
    "",
    "Assumptions",
    .block_lines(assumptions)
  )
}

#' Display lines of a multi-indicator assessment
#' @keywords internal
#' @noRd
.lines_multi_prec <- function(x) {
  d <- x$detail
  p <- x$params
  inputs <- p$indicators
  key <- intersect(p$domain_cols %||% character(0), names(d))
  tab <- data.frame(name = .summary_label(d$name), stringsAsFactors = FALSE)
  for (nm in key) {
    tab[[nm]] <- .summary_label(d[[nm]])
  }
  n <- if (!is.null(inputs$n)) {
    labels <- .prec_multi_labels(inputs)
    inputs$n[match(
      do.call(paste, c(d[key], list(d$name), sep = "\r")),
      do.call(paste, c(inputs[key], list(labels), sep = "\r"))
    )]
  }
  shared <- !is.null(n) && length(unique(n)) == 1L
  fmt_n <- function(v) ifelse(v == floor(v), .fmt_input(v), .fmt_sig(v, 7L))
  if (!is.null(n) && !shared) {
    tab$n <- fmt_n(n)
  }
  tab$se <- .fmt_sig(d$.se)
  tab$moe <- .fmt_sig(d$.moe)
  tab$rmoe <- .fmt_sig(d$.rmoe)
  tab$cv <- .fmt_sig(d$.cv)
  n_domains <- if (length(key)) nrow(unique(d[key])) else 0L
  shared_value <- function(col) {
    v <- unique(inputs[[col]][!is.na(inputs[[col]])])
    if (length(v) == 1L) v
  }
  note <- .solution_note(p)
  rows <- list(
    n = if (shared) {
      paste0(fmt_n(n[1L]), if (!is.null(note)) sprintf(" (%s)", note) else "")
    },
    assumptions = .multi_assumptions(list(
      alpha = shared_value("alpha"),
      deff = shared_value("deff"),
      resp_rate = shared_value("resp_rate"),
      eligibility_rate = .summary_constant_rate(shared_value(
        "eligibility_rate"
      )),
      eligible_per_unit = .summary_constant_rate(
        shared_value("eligible_per_unit")
      ),
      prop_method = if (any(!is.na(inputs$p))) p$prop_method,
      min_n_domain = p$min_n_domain,
      N = .summary_shared_value(inputs, "N", finite = TRUE),
      df = .summary_shared_value(inputs, "df", finite = TRUE)
    ))
  )
  c(
    sprintf(
      "Multi-indicator precision (%s)",
      if (n_domains > 0L) {
        .fmt_count_noun(n_domains, "domain")
      } else {
        .fmt_count_noun(nrow(d), "indicator")
      }
    ),
    .block_lines(rows),
    .joint_table("Precision", tab, 12L, "$detail")
  )
}
