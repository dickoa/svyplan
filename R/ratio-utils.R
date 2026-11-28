#' Check the correlation between a ratio's numerator and denominator
#'
#' Distinct from `check_overlap_cor()`, which bounds a repeated-occasion
#' correlation at zero. Two variables measured on the same unit may be
#' negatively correlated, so the admissible range is the full one.
#' @keywords internal
#' @noRd
check_component_cor <- function(component_cor, name = "component_cor") {
  if (
    !is.numeric(component_cor) ||
      length(component_cor) != 1L ||
      anyNA(component_cor) ||
      component_cor < -1 ||
      component_cor > 1
  ) {
    stop(sprintf("'%s' must be a number in [-1, 1]", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Check the four moments a ratio estimand is planned from
#' @keywords internal
#' @noRd
.check_ratio_moments <- function(r, cv_num, cv_den, component_cor) {
  if (
    is.null(r) || is.null(cv_num) || is.null(cv_den) || is.null(component_cor)
  ) {
    stop(
      "a ratio needs 'r', 'cv_num', 'cv_den', and 'component_cor'",
      call. = FALSE
    )
  }
  check_mu(r, "r")
  check_scalar(cv_num, "cv_num")
  check_scalar(cv_den, "cv_den")
  check_component_cor(component_cor)
  invisible(TRUE)
}

#' Unit relative variance of a ratio of two totals
#'
#' `sign(r)` carries the sign of `mu_y * mu_x`, without which the covariance
#' term has the wrong sign when the means differ in sign.
#' @keywords internal
#' @noRd
.ratio_unit_relvar <- function(r, cv_num, cv_den, component_cor) {
  cross <- cv_num * cv_den
  value <- cv_num^2 + cv_den^2 - 2 * component_cor * cross * sign(r)
  tol <- 8 *
    .Machine$double.eps *
    (cv_num^2 + cv_den^2 + 2 * abs(component_cor) * cross)
  # An overflowing cv makes the tolerance infinite, and a comparison with Inf
  # would clamp a genuine Inf to zero.
  decidable <- is.finite(value) & is.finite(tol)
  if (any(decidable & value < -tol)) {
    stop(
      "internal error: negative unit relative variance for a ratio",
      call. = FALSE
    )
  }
  ifelse(decidable & abs(value) <= tol, 0, value)
}

#' Refuse a ratio with no sampling variance, and flag one that nearly has none
#' @keywords internal
#' @noRd
.check_ratio_relvar <- function(
  unit_relvar,
  cv_num,
  cv_den,
  component_cor,
  sizing = TRUE
) {
  if (!is.finite(unit_relvar)) {
    stop(
      "the ratio's unit relative variance is not finite at these moments: ",
      "'cv_num' and 'cv_den' are too large to square without overflow",
      call. = FALSE
    )
  }
  if (unit_relvar == 0 && sizing) {
    stop(
      "the ratio has no sampling variance at these moments: 'cv_num' and ",
      "'cv_den' are equal and 'component_cor' is at its bound, which makes ",
      "the numerator proportional to the denominator and the ratio constant. ",
      "No sample size is identified",
      call. = FALSE
    )
  }
  if (unit_relvar < 1e-3 * max(cv_num^2, cv_den^2)) {
    warning(
      "the ratio's unit relative variance (",
      signif(unit_relvar, 3),
      ") is far below its components': the plan rests on 'component_cor' = ",
      signif(component_cor, 4),
      " being known to that precision. Vary it with predict() before ",
      "committing to this size",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Precision of a ratio estimate at a gross sample size
#'
#' Only ratio-scale quantities are returned, as the equivalent variance is not a
#' variance of either component.
#' @keywords internal
#' @noRd
.prec_engine_ratio <- function(
  r,
  unit_relvar,
  n,
  alpha,
  N,
  deff,
  resp_rate,
  df = NULL
) {
  # Never form r^2, which overflows or underflows. At r = 1e200 the answer is
  # about 4e198, not Inf.
  rel <- .prec_engine_mean(unit_relvar, 1, n, alpha, N, deff, resp_rate, df)
  list(se = abs(r) * rel$se, moe = abs(r) * rel$moe, cv = rel$cv)
}

#' The relative standard error a ratio target implies
#'
#' All three targets reduce to one, exactly rather than approximately: a
#' margin of error on the ratio scale is `q * abs(r)` times its relative
#' standard error.
#' @keywords internal
#' @noRd
.ratio_target_cv <- function(r, moe, cv, rmoe, q) {
  moe_used <- if (is.null(rmoe)) moe else .moe_from_rmoe(rmoe, r, "r")
  if (is.null(moe_used)) cv else moe_used / (q * abs(r))
}

#' Rows of an indicator table that declare a ratio estimand
#'
#' A non-missing `r` is the marker. `unit_relvar` cannot serve as one: it is
#' already a valid column for cluster planning of means and proportions and
#' says nothing about the estimand's scale.
#' @keywords internal
#' @noRd
.is_ratio_row <- function(indicators) {
  if (!"r" %in% names(indicators)) {
    return(rep(FALSE, nrow(indicators)))
  }
  !is.na(indicators$r)
}

#' Validate the moment quartet on every row that declares a ratio
#'
#' Row by row, because a mixed table leaves the ratio columns missing on its
#' proportion and mean rows, and that is not an error there.
#' @keywords internal
#' @noRd
.check_ratio_rows <- function(indicators, sizing = TRUE) {
  is_ratio <- .is_ratio_row(indicators)
  if (!any(is_ratio)) {
    return(invisible(TRUE))
  }
  absent <- setdiff(c("cv_num", "cv_den", "component_cor"), names(indicators))
  if (length(absent) > 0L) {
    stop(
      sprintf(
        "a ratio row needs 'r', 'cv_num', 'cv_den', and 'component_cor'; column(s) %s are absent",
        paste(sQuote(absent), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  for (i in which(is_ratio)) {
    moments <- c(
      cv_num = indicators$cv_num[i],
      cv_den = indicators$cv_den[i],
      component_cor = indicators$component_cor[i]
    )
    if (anyNA(moments)) {
      stop(
        sprintf(
          "row %d sets 'r' but leaves %s missing",
          i,
          paste(sQuote(names(moments)[is.na(moments)]), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    .check_ratio_moments(
      indicators$r[i],
      moments[["cv_num"]],
      moments[["cv_den"]],
      moments[["component_cor"]]
    )
    relvar <- .ratio_unit_relvar(
      indicators$r[i],
      moments[["cv_num"]],
      moments[["cv_den"]],
      moments[["component_cor"]]
    )
    .check_ratio_relvar(
      relvar,
      moments[["cv_num"]],
      moments[["cv_den"]],
      moments[["component_cor"]],
      sizing = sizing
    )
  }
  if ("unit_relvar" %in% names(indicators)) {
    # Results store the derived coefficient, so the check is on the value and
    # not on its presence.
    for (i in which(is_ratio & !is.na(indicators$unit_relvar))) {
      derived <- .ratio_unit_relvar(
        indicators$r[i],
        indicators$cv_num[i],
        indicators$cv_den[i],
        indicators$component_cor[i]
      )
      supplied <- indicators$unit_relvar[i]
      if (!isTRUE(all.equal(supplied, derived, tolerance = 1e-8))) {
        stop(
          sprintf(
            paste0(
              "row %d gives 'unit_relvar' = %s, but its moments imply %s. A ",
              "ratio row derives its unit relative variance from 'cv_num', ",
              "'cv_den' and 'component_cor', so drop 'unit_relvar' on that ",
              "row or correct the moments"
            ),
            i,
            format(supplied),
            format(derived)
          ),
          call. = FALSE
        )
      }
    }
  }
  invisible(TRUE)
}

#' Gross sample size a ratio target needs
#' @keywords internal
#' @noRd
.n_ratio_from_target <- function(
  r,
  unit_relvar,
  moe,
  cv,
  rmoe,
  alpha,
  N,
  deff,
  resp_rate,
  df = NULL,
  eligibility_rate = 1,
  eligible_per_unit = 1
) {
  q <- .q_alpha(alpha, df)
  target_cv <- .ratio_target_cv(r, moe, cv, rmoe, q)
  yield <- eligibility_rate * eligible_per_unit
  N_elig <- N * yield
  n <- deff * unit_relvar / (target_cv^2 + deff * unit_relvar / N_elig)
  n <- .census_size(.apply_resp_rate(n, resp_rate * yield), N)
  .check_attainable(n, N, resp_rate, eligibility_rate, eligible_per_unit)
  .check_whole_size(n, function(whole) .check_gross_n(whole, N, whole = TRUE))
  n
}
