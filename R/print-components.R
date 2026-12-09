#' Print and coerce planning design effects
#'
#' Display and coercion methods for the composed design effect that
#' [design_effect()] returns. `print()` gives the overall value, its
#' components when there are several, and its basis, while `summary()` gives
#' the decomposition as a table and the assumptions behind each component. The coercion and arithmetic methods let the object stand
#' in for the overall value wherever a plain number is expected.
#'
#' @param x A `svyplan_deff` object from [design_effect()], or its summary for
#'   the summary print method.
#' @param object A `svyplan_deff` object to summarize.
#' @param value Replacement value. Replacement is refused, a design effect
#'   being the product of the components it carries.
#' @param row.names,optional Standard [as.data.frame()] arguments.
#' @param stringsAsFactors Logical. Retained for compatibility when a result
#'   is converted through [data.frame()].
#' @param validRN Logical. Accepted for compatibility with [data.frame()] in
#'   R 4.7.0 and later. Svyplan results already have valid row names.
#' @param e1,e2 Objects supplied to an arithmetic or comparison operator.
#' @param name,i A field name, one of those listed under Details. `[[` also
#'   accepts a numeric index, which reads the underlying numeric vector.
#' @param ... For mathematical transformations, additional arguments passed to
#'   the underlying operation. The other methods do not support additional
#'   arguments.
#'
#' @return `print()` returns `x` invisibly. `summary()` returns a
#'   `summary.svyplan_deff` object containing the overall value, named
#'   components, component notes, and the basis of the decomposition.
#'   `format()` returns a character scalar, and `as.double()` returns the
#'   overall design effect.
#'   `as.data.frame()` returns a one-row table with the overall value and one
#'   column per component. `as.list()` returns the same fields as a named
#'   list, and `$` and `[[` return one of them. Arithmetic and mathematical
#'   transformations return ordinary numeric results.
#'
#' @details
#' A `svyplan_deff` behaves as the numeric overall design effect wherever one
#' is expected. It can be passed to any `deff` argument, compared, and
#' arithmetically combined, with the components dropped by any such
#' operation.
#'
#' The decomposition is reached by name, under one set of names shared by
#' every access route: `deff` for the overall value and `deff_<component>`
#' for each part, so `d$deff_cluster`, `d[["deff_cluster"]]`,
#' `as.list(d)$deff_cluster`, and `as.data.frame(d)$deff_cluster` are the
#' same number. Naming a field that this design effect does not have is an
#' error listing the ones it does. The overall value is always present, so a
#' one-component design effect reports it twice, once as `deff` and once as
#' the component it is made of.
#'
#' @seealso [design_effect()], which builds these objects, and
#'   [print.svyplan] for the sample size and precision results.
#'
#' @examples
#' d <- design_effect(icc = 0.03, take = 20,
#'                    weights = rep(c(1, 3), c(400, 100)))
#' d
#' summary(d)
#'
#' # one component, by name
#' d$deff
#' d$deff_cluster
#'
#' # or the whole decomposition, as a list or a one-row table
#' as.list(d)
#' as.data.frame(d)
#'
#' # it is the overall value wherever a number is expected
#' as.double(d)
#' n_prop(p = 0.3, moe = 0.05, deff = d)
#'
#' @name print.svyplan_deff
NULL

#' @rdname print.svyplan_deff
#' @export
print.svyplan_deff <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_deff(x), sep = "\n")
  invisible(x)
}

#' @rdname print.svyplan_deff
#' @export
summary.svyplan_deff <- function(object, ...) {
  .check_unused_dots(...)
  components <- attr(object, "components", exact = TRUE)
  structure(
    list(
      deff = as.double(object),
      components = components,
      notes = attr(object, "notes", exact = TRUE),
      basis = .deff_summary_basis(components)
    ),
    class = "summary.svyplan_deff"
  )
}

#' @rdname print.svyplan_deff
#' @export
print.summary.svyplan_deff <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_summary_deff(x), sep = "\n")
  invisible(x)
}

#' Labels shared by the design-effect summary table and its assumptions
#' @keywords internal
#' @noRd
.deff_component_labels <- function(components) {
  labels <- c(
    cluster = "Clustering",
    weight = "Weighting",
    strata = "Stratification",
    calibration = "Calibration",
    allocation = "Allocation"
  )
  out <- unname(labels[components])
  unknown <- is.na(out)
  if (any(unknown)) {
    out[unknown] <- paste0(
      toupper(substr(components[unknown], 1L, 1L)),
      substring(components[unknown], 2L)
    )
  }
  out
}

#' Describe what the rows in a design-effect summary mean
#' @keywords internal
#' @noRd
.deff_summary_basis <- function(components) {
  component_names <- names(components)
  if ("allocation" %in% component_names) {
    if (length(component_names) == 1L) {
      return("direct allocation variance ratio")
    }
    has_w <- "weight" %in% component_names
    has_c <- "calibration" %in% component_names
    if (has_w && has_c) {
      return(
        "direct allocation variance ratio with weighting and calibration adjustments"
      )
    }
    if (has_c) {
      return("direct allocation variance ratio with a calibration adjustment")
    }
    return("direct allocation variance ratio with a Kish weighting adjustment")
  }
  if (length(component_names) > 1L) {
    return("approximate multiplicative decomposition")
  }
  switch(
    component_names,
    cluster = "cluster variance model",
    weight = "Kish weighting factor",
    strata = "proportional-allocation stratification factor",
    calibration = "auxiliary calibration variance reduction",
    "planning component"
  )
}

#' @rdname print.svyplan_deff
#' @export
format.svyplan_deff <- function(x, ...) {
  .check_unused_dots(...)
  components <- attr(x, "components", exact = TRUE)
  sprintf(
    "svyplan_deff [%s, %.4f]",
    paste(names(components), collapse = " x "),
    as.double(x)
  )
}

#' @rdname print.svyplan_deff
#' @export
as.double.svyplan_deff <- function(x, ...) {
  .check_unused_dots(...)
  unclass(x)[[1L]]
}

#' @rdname print.svyplan_deff
#' @export
as.list.svyplan_deff <- function(x, ...) {
  .check_unused_dots(...)
  components <- attr(x, "components", exact = TRUE)
  out <- c(list(deff = as.double(x)), as.list(components))
  names(out) <- c("deff", paste0("deff_", names(components)))
  out
}

#' @rdname print.svyplan_deff
#' @export
`$.svyplan_deff` <- function(x, name) {
  .deff_field(x, name)
}

#' @rdname print.svyplan_deff
#' @export
`[[.svyplan_deff` <- function(x, i, ...) {
  if (is.character(i)) {
    return(.deff_field(x, i))
  }
  unclass(x)[[i, ...]]
}

#' Look a design effect field up by name
#' @keywords internal
#' @noRd
.deff_field <- function(x, name) {
  fields <- as.list(x)
  if (length(name) != 1L || !name %in% names(fields)) {
    stop(
      sprintf(
        "no field '%s' in a design effect; available: %s",
        paste(name, collapse = ", "),
        paste(names(fields), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  fields[[name]]
}

#' @rdname print.svyplan_deff
#' @export
as.data.frame.svyplan_deff <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  as.data.frame(
    as.list(x),
    row.names = row.names,
    optional = optional,
    stringsAsFactors = stringsAsFactors
  )
}

#' Arithmetic on the classed numbers, which returns bare doubles
#'
#' The four classes share this one function object as their `Ops` method,
#' so an operation between two of them dispatches without a conflict.
#' @keywords internal
#' @noRd
.ops_svyplan_number <- function(e1, e2) {
  classes <- c(
    "svyplan_deff",
    "svyplan_df",
    "svyplan_overlap",
    "svyplan_rotation"
  )
  bare <- function(e) if (inherits(e, classes)) as.double(e) else e
  e1 <- bare(e1)
  if (missing(e2)) {
    return(do.call(.Generic, list(e1)))
  }
  do.call(.Generic, list(e1, bare(e2)))
}

#' @rdname print.svyplan_deff
#' @export
Ops.svyplan_deff <- .ops_svyplan_number

#' @rdname print.svyplan_deff
#' @export
Math.svyplan_deff <- function(x, ...) {
  do.call(.Generic, c(list(as.double(x)), list(...)))
}

#' @rdname print.svyplan
#' @name print.svyplan
#' @aliases print.svyplan_strata
#' @export
print.svyplan_strata <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_strata(x), sep = "\n")
  invisible(x)
}

#' A cut point at reading precision
#'
#' Five significant figures, and never in scientific notation: a boundary is
#' a value on the frame's own scale, and `3.018e+04` is not a number anyone
#' will compare against their data.
#' @keywords internal
#' @noRd
.fmt_boundary <- function(v) {
  # Element by element: formatting the vector at once pads every cut point to
  # the widest one's decimals, which puts a 428.4100 next to a 30185.00.
  vapply(
    v,
    function(z) format(signif(z, 5), scientific = FALSE, trim = TRUE),
    character(1L),
    USE.NAMES = FALSE
  )
}

#' @keywords internal
#' @noRd
.print_alloc_n <- function(x) {
  cat(.lines_alloc_n(x), sep = "\n")
}

#' The search entries of a whole design some of which was not searched
#' @keywords internal
#' @noRd
.search_skipped_text <- function(optimization) {
  records <- optimization$domains %||% list(all = optimization$search)
  skipped <- Filter(function(r) identical(r$status, "heuristic"), records)
  if (!length(skipped)) {
    return(character(0))
  }
  reason <- vapply(skipped, function(r) r$reason %||% "listing", character(1))
  shown <- function(nm) {
    lab <- unname(optimization$domain_labels[nm]) %||% nm
    paste0("'", ifelse(is.na(lab), nm, lab), "'")
  }
  label <- function(nm) if (identical(nm, "all")) NULL else shown(nm)
  out <- character(0)
  pruning <- reason == "pruning"
  repaired <- reason == "floor repair"
  rest <- !(pruning | repaired)
  if (any(rest)) {
    why <- vapply(
      reason[rest],
      function(r) {
        switch(
          r,
          floor = "its size floor set the design",
          listing = "too many take vectors to list",
          frontier = "too many frontier states",
          numerical = "too many designs at the variance floor"
        )
      },
      character(1)
    )
    where <- if (identical(names(skipped)[rest], "all")) {
      why
    } else {
      paste0(shown(names(skipped)[rest]), ": ", why)
    }
    out <- c(
      out,
      sprintf(
        "search: not run (%s), so that design is the rounded continuous one",
        paste(where, collapse = "; ")
      )
    )
  }
  if (any(pruning)) {
    out <- c(
      out,
      sprintf(
        "search: incomplete (%s), so the feasible starting design is used",
        paste(
          vapply(
            names(skipped)[pruning],
            function(nm) {
              label(nm) %||% "numerical pruning"
            },
            character(1)
          ),
          collapse = ", "
        )
      )
    )
  }
  if (any(repaired)) {
    out <- c(
      out,
      sprintf(
        "search: ran, then the floor repair raised %s, so that design is not proven",
        paste(
          vapply(
            names(skipped)[repaired],
            function(nm) {
              label(nm) %||% "the design"
            },
            character(1)
          ),
          collapse = ", "
        )
      )
    )
  }
  sub("^search: ", "", out)
}

#' Print generalized allocation precision
#' @keywords internal
#' @noRd
.print_bethel_prec <- function(x) {
  cat(.lines_bethel_prec(x), sep = "\n")
}

#' @rdname print.svyplan
#' @export
format.svyplan_strata <- function(x, ...) {
  .check_unused_dots(...)
  paste0(
    "svyplan_strata [",
    x$method,
    ", ",
    x$n_strata,
    " strata, n=",
    .whole_count(x$n),
    "]"
  )
}

#' @rdname print.svyplan
#' @export
as.data.frame.svyplan_strata <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  as.data.frame(x$strata, row.names = row.names, optional = optional)
}

#' @rdname print.svyplan
#' @export
as.integer.svyplan_strata <- function(x, ...) {
  .check_unused_dots(...)
  .coerce_count(.whole_count(x$n))
}

#' @rdname print.svyplan
#' @export
as.double.svyplan_strata <- function(x, ...) {
  .check_unused_dots(...)
  as.double(x$n)
}

#' Assign observations to strata
#'
#' Apply strata boundaries from a [strata_bound()] result to a numeric
#' vector, returning a factor of stratum assignments.
#'
#' @param object A `svyplan_strata` object.
#' @param newdata Numeric vector to stratify.
#' @param labels Labels for the resulting factor levels. Default `NULL`
#'   generates labels from the boundary intervals.
#' @param ... Additional arguments are not supported and produce an error.
#'
#' @return A factor of stratum assignments with length equal to
#'   `length(newdata)`. Values beyond the original training range are
#'   assigned to the lowest or highest stratum.
#'
#' @seealso [strata_bound()] to compute the boundaries.
#'
#' @examples
#' set.seed(1103)
#' x <- rlnorm(500, meanlog = 6, sdlog = 1.5)
#' sb <- strata_bound(x, n_strata = 4, n = 100)
#'
#' # Default interval labels
#' head(predict(sb, x))
#'
#' # Custom labels
#' predict(sb, x, labels = c("Low", "Mid-Low", "Mid-High", "High"))
#'
#' @export
predict.svyplan_strata <- function(object, newdata, labels = NULL, ...) {
  .check_unused_dots(...)
  if (!is.numeric(newdata)) {
    stop("'newdata' must be a numeric vector", call. = FALSE)
  }
  breaks <- c(-Inf, object$boundaries, Inf)
  if (!is.null(labels) && length(labels) != object$n_strata) {
    stop(
      sprintf(
        "'labels' must have length %d (number of strata)",
        object$n_strata
      ),
      call. = FALSE
    )
  }
  bins <- findInterval(newdata, object$boundaries, left.open = TRUE) + 1L
  take_all_above <- object$params$take_all_above
  if (!is.null(take_all_above)) {
    bins[newdata >= take_all_above] <- object$n_strata
  }
  factor(
    bins,
    levels = seq_len(object$n_strata),
    labels = labels %||%
      .strata_interval_labels(
        c(-Inf, object$boundaries, Inf),
        !is.null(take_all_above)
      )
  )
}

#' Interval labels that follow the assignment rule of strata_bound()
#'
#' Strata are right-closed, the first is closed at both ends, and a
#' take-all last stratum is closed at its cutoff.
#' @keywords internal
#' @noRd
.strata_interval_labels <- function(edges, take_all) {
  h <- length(edges) - 1L
  fin <- is.finite(edges)
  for (digits in 3:15) {
    e <- trimws(formatC(edges, digits = digits, width = 1L))
    if (!anyDuplicated(e[fin])) break
  }
  open <- c("[", rep("(", h - 1L))
  close <- rep("]", h)
  if (take_all && h > 1L) {
    close[h - 1L] <- ")"
    open[h] <- "["
  }
  paste0(open, e[-length(e)], ",", e[-1L], close)
}

#' @rdname print.svyplan
#' @export
print.svyplan_twophase <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_twophase(x), sep = "\n")
  invisible(x)
}

#' The design as it would be fielded
#'
#' Every count printed here is a whole unit off `$operational`, so one block
#' never mixes the continuous and fielded designs.
#' @keywords internal
#' @noRd
.twophase_shown <- function(x) {
  o <- x$operational
  if (is.null(o)) {
    return(list(
      n = round(x$n),
      n_int = round(x$detail$n_issued),
      cost = x$cost,
      cv = x$cv
    ))
  }
  list(n = o$n, n_int = o$n_int, cost = o$cost, cv = o$cv)
}

#' The stratum table at two widths
#'
#' `brief` is what `print()` shows. The continuous `n_issued` is dropped
#' there: it and `n_int` differ by less than a unit, so side by side they
#' read as two answers to one question.
#' @keywords internal
#' @noRd
.fmt_twophase_detail <- function(x, brief = FALSE) {
  d <- x$detail
  shown <- .twophase_shown(x)
  out <- data.frame(
    stratum = d$stratum,
    share = formatC(d$share, format = "f", digits = 3),
    sd = formatC(d$sd, format = "f", digits = 2),
    unit_cost = formatC(d$unit_cost, format = "f", digits = 2),
    stringsAsFactors = FALSE
  )
  if (!isTRUE(all.equal(d$deff, rep(1, nrow(d))))) {
    out$deff <- formatC(d$deff, format = "f", digits = 2)
  }
  show_resp <- !isTRUE(all.equal(d$resp_rate, rep(1, nrow(d))))
  if (show_resp) {
    out$resp <- formatC(d$resp_rate, format = "f", digits = 2)
  }
  # The print reads the field design, so nu is the whole take over the whole
  # pool. summary() keeps the continuous fraction.
  nu <- if (brief) {
    r1 <- (x$params$resp_rate %||% 1) *
      (x$params[["eligibility_rate"]] %||% 1)
    pool <- if (is.null(d[["n_classified"]])) {
      .twophase_pool(shown$n[["n_phase1"]], r1 * d$share)
    } else {
      r1 <- sum(d[["n_classified"]]) / shown$n[["n_phase1"]]
      d[["n_classified"]]
    }
    ifelse(pool > 0, r1 * shown$n_int / pool, 0)
  } else {
    d$nu
  }
  out$nu <- formatC(nu, format = "f", digits = 4)
  if (!brief) {
    out$n_issued <- format(round(d$n_issued))
  }
  out$n_int <- format(shown$n_int)
  if (!is.null(d[["n_classified"]])) {
    out$n_classified <- format(d[["n_classified"]])
  }
  for (bound in c(".lower", ".upper")) {
    if (any(!is.na(d[[bound]]))) {
      out[[bound]] <- ifelse(is.na(d[[bound]]), "", format(d[[bound]]))
    }
  }
  if (show_resp) {
    out$n_resp <- format(round(shown$n_int * d$resp_rate))
  }
  if (any(d$take_all)) {
    out$take_all <- ifelse(d$take_all, "*", "")
  }
  out
}

#' Analyze a two-phase allocation
#'
#' `print()` on a [n_twophase()] result gives the design as it would be
#' fielded: the two phase sizes in whole units, the precision and cost they
#' buy, the per-stratum subsampling fractions, and which of the two designs
#' to run. Its `nu` is the fielded fraction, each stratum's `n_int` over the
#' whole pool phase 1 classifies, times `resp_rate * eligibility_rate`, so a
#' stratum that takes its whole pool reads that product. `summary()` gives
#' what that answer was
#' chosen against: the continuous optimum beside the fielded one, the full
#' stratum table with the continuous `nu` and issue, the single-phase
#' comparator in whole units and at its continuous optimum, whether it
#' reaches the target, and the planning assumptions.
#'
#' @param object A `svyplan_twophase` object.
#' @param x A `summary.svyplan_twophase` object.
#' @param ... Additional arguments are not supported and produce an error.
#' @return `summary()` returns an object of class
#'   `summary.svyplan_twophase`. Its `print()` method returns it invisibly.
#' @seealso [n_twophase()] for the planner, and [print.svyplan] for the
#'   printed block this expands on.
#'
#' @examples
#' frame <- data.frame(
#'   stratum   = c("A", "B", "C", "D"),
#'   share     = c(0.35, 0.25, 0.25, 0.15),
#'   sd        = c(12, 25, 8, 40),
#'   mean      = c(40, 70, 35, 90),
#'   unit_cost = c(20, 50, 10, 90)
#' )
#' plan <- n_twophase(frame, phase1_cost = 1, budget = 50000)
#' plan
#' summary(plan)
#' summary(plan)$detail
#'
#' @name summary.svyplan_twophase
NULL

#' @rdname summary.svyplan_twophase
#' @export
summary.svyplan_twophase <- function(object, ...) {
  .check_unused_dots(...)
  structure(
    list(
      plan = object,
      n = object$n,
      operational = object$operational %||% .twophase_shown(object),
      detail = .fmt_twophase_detail(object, brief = FALSE),
      single_phase = object$single_phase,
      params = object$params
    ),
    class = "summary.svyplan_twophase"
  )
}

#' @rdname summary.svyplan_twophase
#' @export
print.summary.svyplan_twophase <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_summary_twophase(x), sep = "\n")
  invisible(x)
}

#' Print and coerce design degrees of freedom
#'
#' Display and coercion methods for the count that [design_df()] returns.
#' `print()` shows the headline count and the numbers it was formed from,
#' while `summary()` gives the additive per-stratum decomposition and the
#' separate per-domain counts. The coercion and arithmetic methods let the
#' object stand in for the headline count wherever a plain number is expected.
#'
#' @param x A `svyplan_df` object from [design_df()], or its summary for the
#'   summary print method.
#' @param object A `svyplan_df` object to summarize.
#' @param value Replacement value. Replacement is refused, the count being
#'   derived from the strata and domains it carries.
#' @param row.names,optional Standard [as.data.frame()] arguments.
#' @param stringsAsFactors Logical. Retained for compatibility when a result
#'   is converted through [data.frame()].
#' @param validRN Logical. Accepted for compatibility with [data.frame()] in
#'   R 4.7.0 and later. Svyplan results already have valid row names.
#' @param e1,e2 Objects supplied to an arithmetic or comparison operator.
#' @param name,i A field name, one of those listed under Details. `[[` also
#'   accepts a numeric index, which reads the underlying numeric vector.
#' @param ... For mathematical transformations, additional arguments passed
#'   to the underlying operation. The other methods do not support
#'   additional arguments.
#'
#' @return `print()` returns `x` invisibly. `summary()` returns a
#'   `summary.svyplan_df` object containing the overall count, its inputs,
#'   the per-stratum decomposition when available, the per-domain counts,
#'   and the counting basis. `format()` returns a character scalar, and
#'   `as.double()` returns the degrees of freedom.
#'   `as.data.frame()` returns a one-row table of the scalar fields.
#'   `as.list()` returns every field, including the per-stratum and
#'   per-domain tables, and `$` and `[[` return one of them. Arithmetic and
#'   mathematical transformations return ordinary numeric results.
#'
#' @details
#' A `svyplan_df` behaves as the numeric degrees of freedom wherever one is
#' expected. It can be passed to any `df` argument, compared, and
#' arithmetically combined, with the detail dropped by any such operation.
#'
#' The fields are `df` for the count itself, `n_units` for the units it
#' counts and `stage` for what those units are (`"psu"` or `"element"`),
#' `n_strata` for the constraints subtracted, and the `strata` and
#' `domains` tables, which are `NULL` for an unstratified or domain-free
#' plan. Naming a field the object does not have is an error listing the
#' ones it does.
#'
#' The summary's stratum table is an additive decomposition. A contributing
#' stratum uses one constraint and contributes its sampled units minus one.
#' A census stratum has no units counted and no constraint, while a singleton
#' uses its one constraint and contributes zero. The domain table is printed
#' separately because domain degrees of freedom are alternative subpopulation
#' counts, not additional contributions to the overall design.
#'
#' @seealso [design_df()], which builds these objects, and
#'   [print.svyplan_deff] for the design effect's counterpart.
#'
#' @examples
#' d <- design_df(n_psu = 300, n_strata = 20)
#' d
#' d$df
#' as.double(d) + 1
#' as.data.frame(d)
#' summary(d)
#'
#' @name print.svyplan_df
NULL

#' @rdname print.svyplan_df
#' @export
print.svyplan_df <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_df(x), sep = "\n")
  invisible(x)
}

#' @rdname print.svyplan_df
#' @export
summary.svyplan_df <- function(object, ...) {
  .check_unused_dots(...)
  stage <- attr(object, "stage", exact = TRUE)
  unit_label <- if (identical(stage, "psu")) "PSUs" else "units"
  method <- attr(object, "method", exact = TRUE) %||% "nominal"
  nominal <- attr(object, "nominal", exact = TRUE)
  structure(
    list(
      df = as.double(object),
      n_units = attr(object, "n_units", exact = TRUE),
      n_strata = attr(object, "n_strata", exact = TRUE),
      stage = stage,
      strata = attr(object, "strata", exact = TRUE),
      domains = attr(object, "domains", exact = TRUE),
      basis = if (identical(method, "satterthwaite")) {
        sprintf(
          "Satterthwaite, combining the per-stratum df by each stratum's share of the variance. The per-stratum df add to the nominal %s, counted %s minus contributing strata",
          format(nominal),
          unit_label
        )
      } else if (is.null(attr(object, "strata", exact = TRUE)$n_groups)) {
        sprintf("counted %s minus contributing strata", unit_label)
      } else {
        sprintf(
          "counted %s minus variance groups (zones, or collapsed zones)",
          unit_label
        )
      },
      method = method,
      nominal = nominal
    ),
    class = "summary.svyplan_df"
  )
}

#' @rdname print.svyplan_df
#' @export
print.summary.svyplan_df <- function(x, ...) {
  .check_unused_dots(...)
  cat(.lines_summary_df(x), sep = "\n")
  invisible(x)
}

#' @rdname print.svyplan_df
#' @export
format.svyplan_df <- function(x, ...) {
  .check_unused_dots(...)
  sprintf("svyplan_df [%s, %g]", attr(x, "stage", exact = TRUE), as.double(x))
}

#' @rdname print.svyplan_df
#' @export
as.double.svyplan_df <- function(x, ...) {
  .check_unused_dots(...)
  unclass(x)[[1L]]
}

#' @rdname print.svyplan_df
#' @export
as.list.svyplan_df <- function(x, ...) {
  .check_unused_dots(...)
  list(
    df = as.double(x),
    n_units = attr(x, "n_units", exact = TRUE),
    n_strata = attr(x, "n_strata", exact = TRUE),
    stage = attr(x, "stage", exact = TRUE),
    strata = attr(x, "strata", exact = TRUE),
    domains = attr(x, "domains", exact = TRUE),
    method = attr(x, "method", exact = TRUE) %||% "nominal",
    nominal = attr(x, "nominal", exact = TRUE)
  )
}

#' @rdname print.svyplan_df
#' @export
`$.svyplan_df` <- function(x, name) {
  .df_field(x, name)
}

#' @rdname print.svyplan_df
#' @export
`[[.svyplan_df` <- function(x, i, ...) {
  if (is.character(i)) {
    return(.df_field(x, i))
  }
  unclass(x)[[i, ...]]
}

#' Look a degrees-of-freedom field up by name
#' @keywords internal
#' @noRd
.df_field <- function(x, name) {
  fields <- as.list(x)
  if (length(name) != 1L || !name %in% names(fields)) {
    stop(
      sprintf(
        "no field '%s' in a design df; available: %s",
        paste(name, collapse = ", "),
        paste(names(fields), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  fields[[name]]
}

#' @rdname print.svyplan_df
#' @export
as.data.frame.svyplan_df <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  stringsAsFactors = FALSE,
  validRN = TRUE,
  ...
) {
  .check_unused_dots(...)
  # The two tables are data frames in their own right and are read from
  # $strata and $domains; a one-row export carries the scalars only.
  out <- data.frame(
    df = as.double(x),
    n_units = attr(x, "n_units", exact = TRUE),
    n_strata = attr(x, "n_strata", exact = TRUE),
    stage = attr(x, "stage", exact = TRUE),
    method = attr(x, "method", exact = TRUE) %||% "nominal",
    nominal = attr(x, "nominal", exact = TRUE) %||% NA_real_,
    stringsAsFactors = stringsAsFactors
  )
  as.data.frame(out, row.names = row.names, optional = optional)
}

#' @rdname print.svyplan_df
#' @export
Ops.svyplan_df <- .ops_svyplan_number

#' @rdname print.svyplan_df
#' @export
Math.svyplan_df <- function(x, ...) {
  do.call(.Generic, c(list(as.double(x)), list(...)))
}
