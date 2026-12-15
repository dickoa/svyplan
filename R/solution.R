#' Validate a `solution` argument
#'
#' `several` allows both solutions, for a reading that returns a table.
#' @keywords internal
#' @noRd
.match_solution <- function(solution, several = TRUE) {
  values <- c("integer", "continuous")
  ok <- is.character(solution) &&
    !is.object(solution) &&
    is.null(dim(solution)) &&
    length(solution) >= 1L &&
    length(solution) <= (if (several) 2L else 1L) &&
    !anyNA(solution) &&
    all(solution %in% values) &&
    !anyDuplicated(solution)
  if (!ok) {
    stop(
      if (several) {
        "'solution' must be \"integer\", \"continuous\", or both"
      } else {
        "'solution' must be \"integer\" or \"continuous\""
      },
      call. = FALSE
    )
  }
  unname(solution)
}

#' Stop when a `solution` comes with given sizes
#' @keywords internal
#' @noRd
.refuse_solution <- function(given) {
  if (given) {
    stop(
      "'solution' applies only to sizes solved by a fit, not to given sizes",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' A result read at one of its solutions
#'
#' The integer solution replaces the top-level fields of the same names.
#' @keywords internal
#' @noRd
.solution_view <- function(x, solution) {
  int <- x[["integer"]]
  x[["integer"]] <- NULL
  if (
    identical(solution, "continuous") &&
      identical(x[["continuous_status"]], "infeasible")
  ) {
    stop(errorCondition(
      "the continuous solution of this result is infeasible under its bounds. Use solution = \"integer\"",
      class = "svyplan_error_no_solution"
    ))
  }
  if (identical(solution, "integer")) {
    if (is.null(int)) {
      stop(errorCondition(
        "this result has no integer solution",
        class = "svyplan_error_no_solution"
      ))
    }
    for (nm in names(int)) {
      x[nm] <- list(int[[nm]])
    }
  }
  x
}

#' Rows of each requested solution, labeled in `.solution`
#'
#' `.solution` goes before the first computed (dotted) column, or first.
#' @keywords internal
#' @noRd
.solution_rows <- function(x, solution, row_fn) {
  rows <- lapply(solution, function(s) {
    tryCatch(
      row_fn(.solution_view(x, s)),
      svyplan_error_no_solution = function(e) e
    )
  })
  absent <- vapply(rows, inherits, logical(1), "svyplan_error_no_solution")
  template <- if (any(!absent)) {
    rows[[which(!absent)[1L]]]
  } else {
    ## The schema of a solution not requested, read and not returned.
    other <- setdiff(c("integer", "continuous"), solution)
    if (length(other) == 0L) {
      stop(rows[[1L]])
    }
    tryCatch(
      row_fn(.solution_view(x, other[1L])),
      svyplan_error_no_solution = function(e) stop(rows[[1L]])
    )
  }
  ## An absent solution keeps the keys of the other one and misses the rest.
  for (j in which(absent)) {
    out <- template
    ## The stratum bounds are inputs and hold for both solutions.
    kept <- c(".lower", ".upper")
    for (nm in setdiff(names(out)[startsWith(names(out), ".")], kept)) {
      out[[nm]][] <- NA
    }
    if (".status" %in% names(out)) {
      out$.status <- "infeasible"
    }
    rows[[j]] <- out
  }
  rows <- lapply(seq_along(solution), function(j) {
    out <- rows[[j]]
    s <- solution[j]
    at <- match(TRUE, startsWith(names(out), "."), nomatch = 1L) - 1L
    out <- cbind(
      out[seq_len(at)],
      data.frame(.solution = rep(s, nrow(out)), stringsAsFactors = FALSE),
      out[setdiff(seq_along(out), seq_len(at))]
    )
    out
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
