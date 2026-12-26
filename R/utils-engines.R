#' Normalize scalar or length-2 input to always length-2
#' @keywords internal
#' @noRd
.as_pair <- function(x, name, positive = TRUE) {
  if (!is.numeric(x) || anyNA(x) || !all(is.finite(x))) {
    stop(sprintf("'%s' must be finite numeric", name), call. = FALSE)
  }
  if (length(x) == 1L) {
    if (positive && x <= 0) {
      stop(sprintf("'%s' must be positive", name), call. = FALSE)
    }
    return(c(x, x))
  }
  if (length(x) == 2L) {
    if (positive && any(x <= 0)) {
      stop(sprintf("all '%s' elements must be positive", name), call. = FALSE)
    }
    return(x)
  }
  stop(sprintf("'%s' must be length 1 or 2", name), call. = FALSE)
}

#' Validate and normalize n for power functions
#' @keywords internal
#' @noRd
.check_power_n <- function(n) {
  if (!is.numeric(n) || anyNA(n) || !all(is.finite(n))) {
    stop("'n' must be finite numeric", call. = FALSE)
  }
  if (!length(n) %in% c(1L, 2L)) {
    stop(
      "'n' must be length 1 (equal groups) or 2 (unequal groups)",
      call. = FALSE
    )
  }
  if (any(n < 2)) {
    stop("'n' must be >= 2", call. = FALSE)
  }
  n
}

#' Resolve n/ratio when solving for n
#' @keywords internal
#' @noRd
.resolve_ratio <- function(n, ratio) {
  if (is.null(ratio)) {
    return(1)
  }
  if (
    !is.numeric(ratio) ||
      length(ratio) != 1L ||
      is.na(ratio) ||
      ratio <= 0 ||
      !is.finite(ratio)
  ) {
    stop("'ratio' must be a positive finite scalar", call. = FALSE)
  }
  if (!is.null(n) && ratio != 1) {
    stop("'ratio' cannot be used when 'n' is provided", call. = FALSE)
  }
  ratio
}

#' Two-sided interval quantile, normal or t
#'
#' `.z_alpha()` below is deliberately separate and stays normal-only, as power
#' functions need a normal deviate.
#' @keywords internal
#' @noRd
.q_alpha <- function(alpha, df = NULL) {
  q <- qnorm(1 - alpha / 2)
  if (is.null(df) || all(is.na(df))) {
    return(q)
  }
  df <- rep_len(as.double(df), length(alpha))
  use <- !is.na(df)
  check_df(df[use], scalar = FALSE)
  q[use] <- stats::qt(1 - alpha[use] / 2, df[use])
  q
}

#' Check degrees of freedom for an interval quantile
#'
#' At least one df is required, though t exists for every positive df, as less
#' than one is not a fieldable design.
#' @keywords internal
#' @noRd
check_df <- function(df, name = "df", scalar = TRUE) {
  if (scalar) {
    if (!is.numeric(df) || length(df) != 1L || is.na(df) || df < 1) {
      stop(sprintf("'%s' must be a single number >= 1", name), call. = FALSE)
    }
  } else if (!is.numeric(df) || anyNA(df) || any(df < 1)) {
    stop(sprintf("'%s' values must be numbers >= 1", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Refuse degrees of freedom where the quantile is not an interval
#'
#' Substituting a t quantile for a power calculation's normal deviate does not
#' produce a t-based power calculation.
#' @keywords internal
#' @noRd
.stop_power_df <- function(...) {
  if ("df" %in% (...names() %||% character(0))) {
    stop(
      "'df' is not accepted by the power functions: their quantile is a normal deviate for an alternative, not an interval half-width, and a t-based power calculation is a different procedure rather than a substituted quantile. It applies to n_prop(), n_mean(), n_alloc() and their precision counterparts",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Compute z_alpha for power functions
#' @keywords internal
#' @noRd
.z_alpha <- function(alpha, alternative) {
  qnorm(1 - alpha / if (alternative == "two.sided") 2 else 1)
}

#' Check power population size N (scalar or length-2)
#' @keywords internal
#' @noRd
.check_power_N <- function(N) {
  if (!is.numeric(N) || anyNA(N) || !all(is.finite(N) | is.infinite(N))) {
    stop("'N' must be numeric, finite, or Inf", call. = FALSE)
  }
  if (!length(N) %in% c(1L, 2L)) {
    stop(
      "'N' must be length 1 (equal groups) or 2 (group-specific)",
      call. = FALSE
    )
  }
  if (any(N <= 1)) {
    stop("'N' values must be greater than 1 (or Inf)", call. = FALSE)
  }
  if (length(N) == 1L) c(N, N) else N
}

#' Effective N for n2 when ratio constraint links n1 = ratio * n2
#' @keywords internal
#' @noRd
.N2_for_ratio <- function(N_pair, ratio) {
  min(N_pair[2], N_pair[1] / ratio)
}

#' Upper bound for gross n2 from frame and respondent-overlap constraints
#'
#' `N_pair` is the population in scope and `resp_rate` the share of an
#' issued unit that responds in scope, so the overlap bound counts
#' respondents against `N_pair`. An issued sample also holds the units out
#' of scope, so the gross bound is the frame, `N_frame`.
#' @keywords internal
#' @noRd
.n2_upper_bound <- function(
  N_pair,
  ratio,
  resp_rate,
  overlap = 0,
  within_arm = FALSE,
  N_frame = N_pair
) {
  ratio_cap <- function(N) {
    min(if (is.infinite(N[1])) Inf else N[1] / ratio, N[2])
  }
  cap <- ratio_cap(N_frame)
  if (overlap > 0) {
    overlap_cap <- if (within_arm) {
      ratio_cap(N_pair) / (resp_rate * (2 - overlap))
    } else {
      N_pair[1L] / (resp_rate * (1 + ratio * (1 - overlap)))
    }
    cap <- min(cap, overlap_cap)
  }
  cap
}

#' Solve n2 by inverting a monotone power function
#' @keywords internal
#' @noRd
.solve_n2_from_power <- function(
  target_power,
  power_fn,
  N_pair,
  ratio,
  resp_rate,
  tol = 1e-8,
  overlap = 0,
  within_arm = FALSE,
  N_frame = N_pair
) {
  lo <- max(2, 2 / ratio)
  hi_cap <- .n2_upper_bound(
    N_pair,
    ratio,
    resp_rate,
    overlap,
    within_arm,
    N_frame
  )
  if (hi_cap < lo) {
    stop(
      "target power is unattainable under finite population and overlap constraints",
      call. = FALSE
    )
  }
  p_lo <- suppressWarnings(power_fn(lo))
  if (!is.finite(p_lo)) {
    p_lo <- 0
  }
  if (target_power <= p_lo) {
    return(lo)
  }

  if (is.finite(hi_cap)) {
    hi <- hi_cap
    if (hi <= lo) {
      stop(
        "target power is unattainable under finite population and overlap constraints",
        call. = FALSE
      )
    }
    p_hi <- suppressWarnings(power_fn(hi))
    if (!is.finite(p_hi) || p_hi < target_power - 32 * .Machine$double.eps) {
      stop(
        "target power is unattainable under finite population and overlap constraints",
        call. = FALSE
      )
    }
    if (abs(p_hi - target_power) <= 32 * .Machine$double.eps) return(hi)
  } else {
    hi <- max(2, lo * 2)
    p_hi <- suppressWarnings(power_fn(hi))
    iter <- 0L
    while ((is.na(p_hi) || p_hi < target_power) && iter < 100L) {
      hi <- hi * 2
      p_hi <- suppressWarnings(power_fn(hi))
      iter <- iter + 1L
    }
    if (!is.finite(p_hi) || p_hi < target_power) {
      stop("could not bracket sample size for target power", call. = FALSE)
    }
  }

  root <- uniroot(
    function(n2) power_fn(n2) - target_power,
    interval = c(lo, hi),
    tol = tol
  )$root
  # The root is only within tol of a whole size that meets the target exactly,
  # so that size is returned when it reaches the target, on either occasion.
  meets <- function(n2) {
    n2 >= lo &&
      n2 <= hi &&
      power_fn(n2) >= target_power - 32 * .Machine$double.eps
  }
  k <- round(root)
  if (abs(root - k) <= 2 * tol && meets(k)) {
    return(k)
  }
  k1 <- round(ratio * root)
  if (abs(ratio * root - k1) <= 2 * tol * ratio && meets(k1 / ratio)) {
    return(k1 / ratio)
  }
  root
}

#' Validate a power target used for inversion
#' @keywords internal
#' @noRd
.check_power_target <- function(power, alpha) {
  if (power <= alpha) {
    stop(
      sprintf(
        "'power' must be greater than 'alpha' (%.4g) when solving for sample size or minimum detectable effect; alpha is the power at zero effect",
        alpha
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Normal-approximation power for a standardized absolute effect
#' @keywords internal
#' @noRd
.normal_power <- function(effect, se, alpha, alternative) {
  if (se == 0) {
    return(if (effect == 0) alpha else 1)
  }
  z_a <- .z_alpha(alpha, alternative)
  z <- abs(effect) / se
  out <- pnorm(z - z_a)
  if (alternative == "two.sided") {
    out <- out + pnorm(-z - z_a)
  }
  min(out, 1)
}

#' Refuse a minimum detectable effect that a census does not have
#'
#' Enumerating the population leaves no sampling variance, so power is
#' `alpha` at exactly zero effect and 1 at every nonzero effect. No effect
#' has any intermediate power, so the requested target has no solution and
#' reporting zero alongside it would state a power the design never achieves.
#' @keywords internal
#' @noRd
.stop_census_mde <- function(census = TRUE) {
  why <- if (census) {
    "the design enumerates its population, so the sampling variance is zero"
  } else {
    "overlap and overlap_cor leave the difference no sampling variance at any size"
  }
  stop(
    sprintf(
      "no minimum detectable effect exists: %s, and power is 'alpha' at zero effect and 1 at any nonzero effect",
      why
    ),
    call. = FALSE
  )
}

#' Invert normal-approximation power for an absolute effect
#' @keywords internal
#' @noRd
.solve_normal_mde <- function(
  power,
  se,
  alpha,
  alternative,
  tol = 1e-10,
  census = TRUE
) {
  if (se == 0) {
    .stop_census_mde(census)
  }
  if (alternative == "one.sided") {
    return((.z_alpha(alpha, alternative) + qnorm(power)) * se)
  }
  hi <- (.z_alpha(alpha, alternative) + qnorm(power)) * se
  hi <- max(hi, se * sqrt(.Machine$double.eps))
  while (.normal_power(hi, se, alpha, alternative) < power) {
    hi <- hi * 2
  }
  uniroot(
    function(effect) .normal_power(effect, se, alpha, alternative) - power,
    c(0, hi),
    tol = tol
  )$root
}

#' Per-group FPC factor (returns 1 for Inf, 0-clamped)
#' @keywords internal
#' @noRd
.fpc_factor <- function(n, N) {
  if (is.infinite(N)) {
    return(1)
  }
  max(0, 1 - n / N)
}

#' Finite population correction on N - 1 degrees of freedom
#'
#' The Bernoulli population variance \eqn{S^2 = Np(1-p)/(N-1)} makes the factor
#' \eqn{(N-n)/(N-1)}, not \eqn{1 - n/N}.
#' @keywords internal
#' @noRd
.fpc_factor_prop <- function(n, N) {
  if (is.infinite(N)) {
    return(1)
  }
  max(0, (N - n) / (N - 1))
}

#' Smallest proportion a design measures to a given CV
#'
#' The interval method governs `moe` rather than `se`, so it does not enter here
#' and the signature does not carry it.
#' @keywords internal
#' @noRd
.prec_solve_prop <- function(cv, n, N, deff, resp_rate) {
  n_net <- n * resp_rate
  if (!is.infinite(N) && n_net >= N) {
    stop(
      "a census has no sampling variance, so every proportion meets any 'cv'; give 'p' instead",
      call. = FALSE
    )
  }

  # Every positive cv has a root in (0, 1), p -> 1 as cv -> 0 and p -> 0 as
  # cv grows, but double precision resolves neither end.
  n_eff <- .effective_from_n(n_net, N, deff)
  p <- .p_from_odds_ratio(n_eff * cv^2)
  .check_solved_p(
    p,
    cv,
    "cv",
    n,
    achieved = sqrt((1 - p) / (p * n_eff)),
    tolerance = 1e-5
  )
}

#' The proportion `1 / (1 + x)`, read as `1 - x / (1 + x)` near 1
#' @keywords internal
#' @noRd
.p_from_odds_ratio <- function(x) {
  if (x < 1) 1 - x / (1 + x) else 1 / (1 + x)
}

#' Refuse a solved proportion that double precision cannot represent
#'
#' `achieved` is the target read back at `p`, so a stray root is refused.
#' @keywords internal
#' @noRd
.check_solved_p <- function(
  p,
  target,
  name,
  n,
  achieved = NULL,
  tolerance = 1e-8
) {
  if (
    p > 0 &&
      p < 1 &&
      (is.null(achieved) || abs(achieved / target - 1) <= tolerance)
  ) {
    return(p)
  }
  why <- if (!(p < 1)) {
    "the proportion that meets it lies closer to 1 than double precision resolves"
  } else if (!(p > 0)) {
    "the proportion that meets it lies closer to 0 than double precision resolves"
  } else {
    sprintf("the closest proportion found, %.4g, gives %.4g", p, achieved)
  }
  stop(
    sprintf(
      "'%s' = %.4g is out of range at n = %.4g: %s",
      name,
      target,
      n,
      why
    ),
    call. = FALSE
  )
}

#' Smallest proportion a design measures to a given relative margin of error
#'
#' Wilson and Korn-Graubard have a positive floor in `moe(p) / p`, and the
#' log-odds ratio turns upward, so the bracket ends at that turn.
#' @keywords internal
#' @noRd
.prec_solve_prop_rmoe <- function(
  rmoe,
  n,
  alpha,
  N,
  deff,
  resp_rate,
  method,
  df = NULL
) {
  n_net <- n * resp_rate
  if (!is.infinite(N) && n_net >= N) {
    stop(
      "a census has no sampling variance, so every proportion meets any 'rmoe'; give 'p' instead",
      call. = FALSE
    )
  }
  if (method == "wald") {
    z <- .q_alpha(alpha, df)
    n_eff <- .effective_from_n(n_net, N, deff)
    p <- .p_from_odds_ratio(n_eff * (rmoe / z)^2)
    return(.check_solved_p(
      p,
      rmoe,
      "rmoe",
      n,
      achieved = z * sqrt((1 - p) / (p * n_eff)),
      tolerance = 1e-5
    ))
  }
  relative <- function(p) {
    .prec_engine_prop(p, n, alpha, N, deff, resp_rate, method, df)$moe / p
  }
  lower <- 1e-12
  cap <- 1 - 1e-9
  ## The turn sits near p = 1 - O(1 / n), so it is searched on the logit,
  ## which resolves 1 - p there.
  upper <- if (method == "logodds") {
    stats::plogis(
      stats::optimize(
        function(u) relative(stats::plogis(u)),
        stats::qlogis(c(lower, cap)),
        tol = 1e-10
      )$minimum
    )
  } else {
    cap
  }
  attainable <- relative(upper)
  if (rmoe <= attainable) {
    stop(
      sprintf(
        "'rmoe' = %.4g is unattainable: at n = %.4g the '%s' interval's relative margin of error never falls below %.4g",
        rmoe,
        n,
        method,
        attainable
      ),
      call. = FALSE
    )
  }
  if (relative(lower) <= rmoe) {
    stop(
      sprintf(
        "'rmoe' = %.4g is out of range at n = %.4g: every proportion down to %.4g meets it under the '%s' interval",
        rmoe,
        n,
        lower,
        method
      ),
      call. = FALSE
    )
  }
  ## On the log scale the tolerance is relative to p, which a root near
  ## 1e-11 needs.
  p <- exp(
    uniroot(
      function(u) relative(exp(u)) - rmoe,
      log(c(lower, upper)),
      tol = .Machine$double.eps^0.75
    )$root
  )
  .check_solved_p(p, rmoe, "rmoe", n, achieved = relative(p))
}

#' Shared precision engine for proportions
#'
#' Deriving `se` as moe/q instead would make the reported standard error move
#' when only the interval construction changed.
#' @keywords internal
#' @noRd
.prec_engine_prop <- function(
  p,
  n,
  alpha,
  N,
  deff,
  resp_rate,
  method,
  df = NULL
) {
  q <- .q_alpha(alpha, df)
  q_complement <- 1 - p
  n_net <- n * resp_rate
  fpc <- if (is.infinite(N)) 1 else (N - n_net) / (N - 1)
  fpc <- .clamp_fpc(fpc, n_net, N)
  n_eff <- .effective_from_n(n_net, N, deff)
  # A census has no sampling variance under any method. Returning here keeps
  # the single census warning raised by .clamp_fpc() above.
  if (is.infinite(n_eff)) {
    return(list(se = 0, moe = 0, cv = 0))
  }

  se <- sqrt(p * q_complement / n_eff)

  moe <- if (method == "wald") {
    q * se
  } else if (method == "wilson") {
    .wilson_moe(p, n_eff, q)
  } else if (method == "logodds") {
    .logodds_moe(p, n_net, alpha, N, deff, df)
  } else {
    .beta_moe(p, .kg_effective(n_eff, n_net, alpha, df), alpha)
  }

  list(se = se, moe = moe, cv = se / p)
}

#' Convert a net sample size to its infinite-population equivalent
#'
#' `n_eff` is the size at which an infinite-population SRS has the same
#' variance as `n_net` responding units under `deff` and the finite
#' population correction, so `p q / n_eff == deff p q fpc / n_net`. It is
#' infinite for a census, where the design carries no sampling variance.
#' @keywords internal
#' @noRd
.effective_from_n <- function(n_net, N, deff) {
  if (is.infinite(N)) {
    return(n_net / deff)
  }
  if (n_net >= N) {
    return(Inf)
  }
  n_net * (N - 1) / (deff * (N - n_net))
}

#' Invert `.effective_from_n()`
#'
#' Solves `n_eff = n_net (N - 1) / (deff (N - n_net))` for `n_net`. The
#' result approaches but never reaches `N`, so a finite frame can always
#' meet a positive margin of error.
#' @keywords internal
#' @noRd
.n_from_effective <- function(n_eff, N, deff) {
  if (is.infinite(N)) {
    return(n_eff * deff)
  }
  n_eff * deff * N / (N - 1 + n_eff * deff)
}

#' Half-width of the Wilson score interval
#' @keywords internal
#' @noRd
.wilson_moe <- function(p, n_eff, z) {
  z * sqrt(p * (1 - p) / n_eff + z^2 / (4 * n_eff^2)) / (1 + z^2 / n_eff)
}

#' Degrees-of-freedom adjusted effective sample size (Korn-Graubard 2.2)
#' @keywords internal
#' @noRd
.kg_effective <- function(n_eff, n_net, alpha, df = NULL) {
  if (is.null(df) || is.infinite(n_eff)) {
    return(n_eff)
  }
  check_df(df)
  if (is.infinite(df)) {
    return(n_eff)
  }
  reference <- max(n_net - 1, df)
  n_eff *
    (stats::qt(1 - alpha / 2, reference) /
      stats::qt(1 - alpha / 2, df))^2
}

#' Korn-Graubard (1998) confidence limits for a proportion
#'
#' The Clopper-Pearson limits evaluated at the effective sample size, with
#' `x = p * n_eff` playing the role of the observed positive count. Written
#' in the equivalent beta form of Korn and Graubard's equation (1.2).
#' @keywords internal
#' @noRd
.beta_limits <- function(p, n_eff, alpha) {
  if (is.infinite(n_eff)) {
    return(c(p, p))
  }
  x <- p * n_eff
  c(
    stats::qbeta(alpha / 2, x, n_eff - x + 1),
    stats::qbeta(1 - alpha / 2, x + 1, n_eff - x)
  )
}

#' Half-width of the Korn-Graubard interval
#'
#' The interval is asymmetric about `p`, so this half-width is a summary of
#' its length rather than an offset either limit sits at. Use [confint()] for
#' the limits themselves. It decreases monotonically in `n_eff`, which is
#' what lets `n_prop()` invert it.
#' @keywords internal
#' @noRd
.beta_moe <- function(p, n_eff, alpha) {
  limits <- .beta_limits(p, n_eff, alpha)
  (limits[2L] - limits[1L]) / 2
}

#' Half-width of the back-transformed log-odds interval
#'
#' The variance of `p_hat` is the Wald method's, so the two agree as the margin
#' of error shrinks.
#' @keywords internal
#' @noRd
.logodds_moe <- function(p, n_net, alpha, N, deff = 1, df = NULL) {
  if (!is.infinite(N) && n_net >= N) {
    warning("net sample size >= population size; moe is 0", call. = FALSE)
    return(0)
  }
  bernoulli <- if (is.infinite(N)) 1 else N / (N - 1)
  fraction <- if (is.infinite(N)) 0 else 1 / N
  var_p <- deff * bernoulli * p * (1 - p) * (1 / n_net - fraction)
  spread <- .q_alpha(alpha, df) * sqrt(var_p) / (p * (1 - p))
  center <- qlogis(p)
  (plogis(center + spread) - plogis(center - spread)) / 2
}

#' Smallest mean a design measures to a given CV
#'
#' Only the magnitude is recoverable, `cv` being defined against `abs(mu)`, and
#' the positive root is returned.
#' @keywords internal
#' @noRd
.prec_solve_mean <- function(
  target,
  var,
  n,
  alpha,
  N,
  deff,
  resp_rate,
  df = NULL,
  metric = "cv"
) {
  prec <- .prec_engine_mean(var, NULL, n, alpha, N, deff, resp_rate, df)
  if (prec$se == 0) {
    stop(
      sprintf(
        "a census has no sampling variance, so every mean meets any '%s'; give 'mean' instead",
        metric
      ),
      call. = FALSE
    )
  }
  (if (identical(metric, "rmoe")) prec$moe else prec$se) / target
}

#' Shared precision engine for means
#'
#' Same convention as .prec_engine_prop(), with fpc(n) = 1 - n / N.
#' @keywords internal
#' @noRd
.prec_engine_mean <- function(
  var,
  mu,
  n,
  alpha,
  N,
  deff,
  resp_rate,
  df = NULL
) {
  q <- .q_alpha(alpha, df)
  n_net <- n * resp_rate
  n_eff <- n_net / deff
  fpc <- if (is.infinite(N)) 1 else 1 - n_net / N
  fpc <- .clamp_fpc(fpc, n_net, N)
  se <- sqrt(var * fpc / n_eff)
  list(se = se, moe = q * se, cv = .cv_of(se, mu))
}

#' Collision-free key for domain grouping and matching
#'
#' Length-prefixed encoding of each column value, so pasted keys are
#' injective regardless of separators inside the values. Keys built from
#' different data frames are comparable. Missing domain values error.
#' @keywords internal
#' @noRd
.domain_key <- function(df, cols) {
  vals <- lapply(cols, function(col) {
    v <- df[[col]]
    if (anyNA(v)) {
      stop(
        sprintf("domain column '%s' must not contain missing values", col),
        call. = FALSE
      )
    }
    v <- as.character(v)
    paste0(nchar(v), "_", v)
  })
  do.call(paste, c(vals, list(sep = ":")))
}

#' Error when a supplied gross sample exceeds a finite frame
#'
#' Vectorized over groups and indicators. `label` names the offender, and
#' `whole` holds whole sizes to the whole count the frame holds.
#' @keywords internal
#' @noRd
.check_gross_n <- function(n, N, label = NULL, whole = FALSE) {
  len <- max(length(n), length(N))
  n <- rep_len(n, len)
  N <- rep_len(N, len)
  bad <- is.finite(N) & if (whole) n > .whole_floor(N) else n > N * (1 + 1e-9)
  if (any(bad)) {
    i <- which(bad)[1L]
    where <- if (!is.null(label)) {
      sprintf(" for %s", rep_len(label, len)[i])
    } else {
      ""
    }
    stop(
      sprintf(
        "'n' exceeds the population%s: cannot draw %s units without replacement from N = %s",
        where,
        round(n[i], 1),
        N[i]
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' A gross size within rounding of a finite frame is its census
#'
#' Within a relative 1e-7 of `N` the size is the census, since `N - n` from two
#' nearly equal numbers loses its digits. A size that fits the whole count of a
#' fractional frame stays, since the census would round up past the frame.
#' @keywords internal
#' @noRd
.census_size <- function(n, N) {
  near <- is.finite(N) &
    n >= N * (1 - 1e-7) &
    n <= N * (1 + 1e-9) &
    !(.whole_count(n) <= .whole_floor(N) & .whole_floor(N) < N)
  ifelse(near, N, n)
}

#' Error when a gross sample cannot be drawn from a finite frame
#' @keywords internal
#' @noRd
.check_attainable <- function(
  n,
  N,
  resp_rate,
  eligibility_rate = 1,
  eligible_per_unit = 1
) {
  if (!is.infinite(N) && n > N * (1 + 1e-9)) {
    stop(
      sprintf(
        "required sample (%s units drawn) exceeds the population (N = %s): even a census yields about %s respondents at resp_rate = %s%s%s; the target is unattainable",
        round(n, 1),
        N,
        round(N * resp_rate * eligibility_rate * eligible_per_unit),
        resp_rate,
        if (eligibility_rate == 1) {
          ""
        } else {
          sprintf(" and eligibility_rate = %s", eligibility_rate)
        },
        if (eligible_per_unit == 1) {
          ""
        } else {
          sprintf(" with eligible_per_unit = %s", eligible_per_unit)
        }
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' A size above a finite frame by rounding only is the census of that frame
#' @keywords internal
#' @noRd
.snap_to_frame <- function(n, N) {
  over <- is.finite(N) & n > N & n <= N * (1 + 1e-9)
  if (any(over)) min(N[over]) else n
}

#' Error when a multi-indicator size exceeds a row's finite population
#'
#' The single-indicator engines refuse a target a census cannot meet, but
#' the indicator table raises sizes after them, by a floor or by another
#' row, and a census would then read as cv 0. `whole` also checks the size
#' after rounding up, for a size that is selected as it is and not an
#' expected yield.
#' @keywords internal
#' @noRd
.check_multi_attainable <- function(n, indicators, where = "", whole = TRUE) {
  N <- indicators$N
  bad <- is.finite(N) & n > N * (1 + 1e-9)
  if (!any(bad)) {
    if (whole) {
      label <- if ("name" %in% names(indicators)) {
        sQuote(indicators$name)
      } else {
        seq_len(nrow(indicators))
      }
      label <- paste0("indicator ", label, where)
      .check_whole_size(
        n,
        function(size) .check_gross_n(size, N, label = label, whole = TRUE)
      )
    }
    return(invisible(TRUE))
  }
  i <- which(bad)[1L]
  label <- if ("name" %in% names(indicators)) {
    sQuote(indicators$name[i])
  } else {
    i
  }
  stop(
    sprintf(
      "required sample (%s units drawn%s) exceeds the population of indicator %s (N = %s). A census cannot meet it, so lower the floor or the target",
      round(n, 1),
      where,
      label,
      N[i]
    ),
    call. = FALSE
  )
}

#' Expected number of positive cases a proportion design will yield
#'
#' `deff` has no part in it, since a design effect says nothing about how many
#' cases turn up.
#' @keywords internal
#' @noRd
.expected_cases <- function(n, params, type) {
  if (!identical(type, "proportion") || is.null(params$p) || is.null(n)) {
    return(NULL)
  }
  n * (params$resp_rate %||% 1) * .params_yield(params) * params$p
}

#' Sample size the minimum expected count of positive cases demands
#'
#' Gross units, on the same footing as every other size the package
#' returns: the count is realized among respondents, so the drawn sample
#' carries the `1 / resp_rate` inflation.
#' @keywords internal
#' @noRd
.n_from_min_cases <- function(min_cases, p, resp_rate) {
  check_scalar(min_cases, "min_cases")
  min_cases / (p * resp_rate)
}

#' Smallest issued size whose respondent count clears a target at `level`
#'
#' Walking up from the expected count does not return the smallest size, so the
#' bracket is anchored at `need - 1`.
#' @keywords internal
#' @noRd
.assure_size <- function(m, r, level) {
  r <- rep_len(r, length(m))
  vapply(
    seq_along(m),
    function(i) {
      need <- .whole_count(m[i])
      if (need <= 0) {
        return(0)
      }
      clears <- function(g) {
        stats::pbinom(need - 1L, g, r[i], lower.tail = FALSE) >= level
      }
      lo <- need - 1L
      # A rate is at most 1, so this is at least `need` and no separate floor is
      # needed.
      hi <- ceiling(need / r[i])
      step <- max(1, hi - lo)
      while (!clears(hi)) {
        lo <- hi
        hi <- hi + step
        step <- step * 2
        if (hi > 1e9) {
          stop("the assurance search did not converge", call. = FALSE)
        }
      }
      while (hi - lo > 1) {
        mid <- lo + (hi - lo) %/% 2
        if (clears(mid)) hi <- mid else lo <- mid
      }
      as.double(hi)
    },
    numeric(1)
  )
}

#' Validate computed variance term before sqrt
#' @keywords internal
#' @noRd
.safe_variance <- function(V, what = "variance") {
  if (!is.finite(V)) {
    stop(
      sprintf("%s is not finite; check input parameters", what),
      call. = FALSE
    )
  }
  tol <- sqrt(.Machine$double.eps)
  if (V < -tol) {
    stop(
      sprintf(
        "%s is negative; reduce overlap or overlap_cor, or adjust inputs",
        what
      ),
      call. = FALSE
    )
  }
  if (V < 0) 0 else V
}


#' A key no two different value tuples share
#' @keywords internal
#' @noRd
.collision_free_key <- function(...) {
  vals <- list(...)
  enc <- lapply(vals, function(x) {
    x <- as.character(x)
    if (anyNA(x)) {
      stop("join keys must not contain missing values", call. = FALSE)
    }
    paste0(nchar(x), "_", x)
  })
  do.call(paste, c(enc, list(sep = ":")))
}
