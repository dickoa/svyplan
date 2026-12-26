## The survey generics are registered when survey's namespace loads, so
## loading svyplan never loads survey.

#' @exportS3Method survey::SE
SE.svyplan_n <- function(object, ...) {
  .check_unused_dots(...)
  object$se
}

#' @exportS3Method survey::SE
SE.svyplan_prec <- function(object, ...) {
  .check_unused_dots(...)
  object$se
}

#' @exportS3Method survey::SE
SE.svyplan_cluster <- function(object, ...) {
  .check_unused_dots(...)
  object$se
}

#' @exportS3Method survey::cv
cv.svyplan_n <- function(object, ...) {
  .check_unused_dots(...)
  object$cv
}

#' @exportS3Method survey::cv
cv.svyplan_prec <- function(object, ...) {
  .check_unused_dots(...)
  object$cv
}

#' @exportS3Method survey::cv
cv.svyplan_cluster <- function(object, ...) {
  .check_unused_dots(...)
  object$cv
}

#' `SE()` and `cv()` for results that may not store a standard error
#'
#' Read with `[[` so that a class without `se` gives `NA` rather than a
#' partial match on another field (`$se` on a stratification result finds
#' `search`). A panel without an integer solution is an error.
#' @keywords internal
#' @noRd
.svyplan_se <- function(object, ...) {
  .check_unused_dots(...)
  .check_integer_panel(object)
  object[["se"]] %||% NA_real_
}

#' @keywords internal
#' @noRd
.svyplan_cv <- function(object, ...) {
  .check_unused_dots(...)
  .check_integer_panel(object)
  object[["cv"]] %||% NA_real_
}

#' @exportS3Method survey::SE
SE.svyplan_alloc <- function(object, ...) .svyplan_se(object, ...)

#' @exportS3Method survey::SE
SE.svyplan_twophase <- function(object, ...) {
  .check_unused_dots(...)
  mu <- object$params[["mean"]]
  cv <- object$cv
  if (is.null(mu) || is.na(cv)) NA_real_ else cv * abs(mu)
}

#' @exportS3Method survey::SE
SE.svyplan_panel <- function(object, ...) .svyplan_se(object, ...)

#' @exportS3Method survey::SE
SE.svyplan_strata <- function(object, ...) .svyplan_se(object, ...)

#' @exportS3Method survey::cv
cv.svyplan_alloc <- function(object, ...) .svyplan_cv(object, ...)

#' @exportS3Method survey::cv
cv.svyplan_twophase <- function(object, ...) .svyplan_cv(object, ...)

#' @exportS3Method survey::cv
cv.svyplan_panel <- function(object, ...) .svyplan_cv(object, ...)

#' @exportS3Method survey::cv
cv.svyplan_strata <- function(object, ...) .svyplan_cv(object, ...)

#' @exportS3Method survey::SE
SE.svyplan_power <- function(object, ...) {
  .stop_power_precision("standard error")
}

#' @exportS3Method survey::cv
cv.svyplan_power <- function(object, ...) {
  .stop_power_precision("coefficient of variation")
}

#' @keywords internal
#' @noRd
.stop_power_precision <- function(what) {
  stop(
    sprintf("a power result has no %s. Use a prec_ function", what),
    call. = FALSE
  )
}
