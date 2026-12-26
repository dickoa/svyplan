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

#' Store the two solutions of a fit
#'
#' The integer solution takes the plain fields. The continuous values of the
#' same fields move to `$continuous`, under the same names.
#' @keywords internal
#' @noRd
.store_solutions <- function(x, integer) {
  continuous <- unclass(x)[intersect(names(integer), names(x))]
  for (nm in names(integer)) {
    x[nm] <- list(integer[[nm]])
  }
  x$continuous <- continuous
  x
}

#' Store the number of PSUs of each solution of a multistage fit
#'
#' `$n_1` goes after `$n`. A PSU register has no continuous count.
#' @keywords internal
#' @noRd
.store_n_psu <- function(x) {
  if (!isTRUE(x$stages > 1)) {
    return(x)
  }
  add <- function(v) {
    total <- if (".n_1" %in% names(v$detail)) {
      sum(v$detail$.n_1)
    } else if (!is.null(v$domains)) {
      sum(v$domains[[names(v$n)[1L]]])
    } else {
      v$n[1L]
    }
    at <- match("n", names(v))
    c(v[seq_len(at)], list(n_1 = as.double(total)), v[-seq_len(at)])
  }
  fields <- add(unclass(x))
  fields$continuous <- add(x$continuous)
  kept <- attributes(x)
  kept$names <- names(fields)
  attributes(fields) <- kept
  fields
}

#' The continuous solution of a fit, or the result itself when it has one
#' @keywords internal
#' @noRd
.continuous <- function(x) {
  x[["continuous"]] %||% x
}

## Fields that describe the integer solution alone.
.integer_only <- c(
  "status",
  "search",
  "all_pass",
  "budget_residual",
  "n_certain",
  "n_psu_draw",
  "variance",
  "screening",
  "assured",
  "assured_phase1",
  "assured_capacity",
  "assured_cost",
  "assured_in_budget",
  "assured_feasible"
)

#' A result read at one of its solutions
#'
#' The continuous solution replaces the plain fields of the same names.
#' @keywords internal
#' @noRd
.solution_view <- function(x, solution) {
  continuous <- x[["continuous"]]
  if (identical(solution, "integer")) {
    if (is.null(continuous) || .panel_fit_without_integer(x)) {
      stop(errorCondition(
        "this result has no integer solution",
        class = "svyplan_error_no_solution"
      ))
    }
    x[["continuous"]] <- NULL
    return(x)
  }
  if (is.null(continuous)) {
    return(x)
  }
  if (identical(continuous[["status"]], "infeasible")) {
    stop(errorCondition(
      "the continuous solution of this result is infeasible under its bounds. Use solution = \"integer\"",
      class = "svyplan_error_no_solution"
    ))
  }
  x[c("continuous", .integer_only)] <- NULL
  for (nm in names(continuous)) {
    x[nm] <- list(continuous[[nm]])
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
