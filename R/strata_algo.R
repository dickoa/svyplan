#' @keywords internal
#' @noRd
.alloc_weights <- function(
  alloc,
  q,
  N_h,
  S_h,
  cost_h,
  deff_h = 1,
  resp_rate_h = 1,
  mean_h = NULL,
  alloc_measure = NULL
) {
  size_only <- all(is.na(S_h))
  if (alloc == "power") {
    if (
      !size_only &&
        (!is.numeric(mean_h) ||
          length(mean_h) != length(N_h) ||
          anyNA(mean_h) ||
          any(!is.finite(mean_h)) ||
          any(mean_h == 0))
    ) {
      stop(structure(
        list(
          message = "Bankier allocation requires finite nonzero 'mean' (or 'p') values in every stratum"
        ),
        class = c("svyplan_error_alloc_infeasible", "error", "condition")
      ))
    }
    if (
      !is.null(alloc_measure) &&
        (!is.numeric(alloc_measure) ||
          length(alloc_measure) != length(N_h) ||
          anyNA(alloc_measure) ||
          any(!is.finite(alloc_measure)) ||
          any(alloc_measure <= 0))
    ) {
      stop(
        "'alloc_measure' must contain one positive finite value per stratum",
        call. = FALSE
      )
    }
    if (size_only) {
      measure <- if (is.null(alloc_measure)) N_h else alloc_measure
      log_weight <- q * log(measure) + 0.5 * (log(deff_h) - log(resp_rate_h))
      return(exp(log_weight - max(log_weight)))
    }
    # Common rescaling leaves allocation unchanged. Log weights avoid
    # overflow in the population CV and default total N * abs(mean).
    log_weight <- log(S_h) + 0.5 * (log(deff_h) - log(resp_rate_h))
    if (is.null(alloc_measure)) {
      log_weight <- log_weight + q * log(N_h) + (q - 1) * log(abs(mean_h))
    } else {
      log_weight <- log_weight - log(abs(mean_h)) + q * log(alloc_measure)
    }
    if (all(S_h == 0)) {
      return(rep(0, length(S_h)))
    }
    return(exp(log_weight - max(log_weight)))
  }
  # Proportional is a count rule rather than an optimum, so it takes 1 / R
  # and no deff. Both collapse to the plain weights under scalar inputs.
  var_adj <- sqrt(deff_h / resp_rate_h)
  switch(
    alloc,
    proportional = N_h / resp_rate_h,
    neyman = N_h * S_h * var_adj,
    optimal = N_h * S_h * var_adj / sqrt(cost_h)
  )
}

#' @keywords internal
#' @noRd
.strata_precompute <- function(x_sort) {
  center <- x_sort[ceiling(length(x_sort) / 2)]
  centered <- x_sort - center
  scale <- max(abs(centered))
  if (scale == 0) {
    scale <- 1
  }
  z <- centered / scale
  list(
    cs = c(0, cumsum(z)),
    cs2 = c(0, cumsum(z^2)),
    cs_abs = c(0, cumsum(abs(z))),
    center = center,
    scale = scale,
    n = length(x_sort),
    x_sort = x_sort
  )
}

#' @keywords internal
#' @noRd
.bk_to_idx <- function(x_sort, bk) {
  c(0L, findInterval(bk, x_sort), length(x_sort))
}

#' @keywords internal
#' @noRd
.strata_stats_from_prefix <- function(pre, idx) {
  L <- length(idx) - 1L
  N_h <- diff(idx)
  lo <- idx[seq_len(L)] + 1L
  hi <- idx[seq_len(L) + 1L] + 1L
  sum_h <- pre$cs[hi] - pre$cs[lo]
  sum2_h <- pre$cs2[hi] - pre$cs2[lo]
  mean_z <- ifelse(N_h > 0L, sum_h / N_h, 0)
  m2 <- sum2_h - N_h * mean_z^2
  # Differences of cumulative sums can lose a tight stratum's spread. Ranges
  # inside the rounding bound are recomputed directly, not read as constant.
  error <- 8 *
    .Machine$double.eps *
    (pre$cs2[hi] +
      pre$cs2[lo] +
      2 * abs(mean_z) * (pre$cs_abs[hi] + pre$cs_abs[lo]) +
      N_h * mean_z^2)
  # Require the estimated roundoff to stay below 1e-8 of the range moment.
  suspect <- which(N_h > 1L & m2 <= 1e8 * error)
  mean_h <- ifelse(N_h > 0L, pre$center + pre$scale * mean_z, 0)
  single <- which(N_h == 1L)
  mean_h[single] <- pre$x_sort[idx[single] + 1L]
  S_h <- pre$scale * sqrt(ifelse(N_h > 1L, pmax(0, m2) / (N_h - 1L), 0))
  for (h in suspect) {
    values <- pre$x_sort[seq.int(idx[h] + 1L, idx[h + 1L])]
    mean_h[h] <- mean(values)
    S_h[h] <- sd(values)
  }
  list(
    N_h = N_h,
    W_h = N_h / pre$n,
    S_h = S_h,
    mean_h = mean_h
  )
}

#' @keywords internal
#' @noRd
.rna_alloc <- function(a_h, n_total, m_h, M_h) {
  if (
    !is.numeric(a_h) ||
      !is.numeric(m_h) ||
      !is.numeric(M_h) ||
      length(a_h) == 0L ||
      length(m_h) != length(a_h) ||
      length(M_h) != length(a_h) ||
      anyNA(a_h) ||
      anyNA(m_h) ||
      anyNA(M_h) ||
      any(!is.finite(a_h)) ||
      any(!is.finite(m_h)) ||
      any(!is.finite(M_h)) ||
      any(a_h < 0) ||
      any(m_h > M_h)
  ) {
    stop("internal error: invalid bounded-allocation inputs", call. = FALSE)
  }

  if (
    !is.numeric(n_total) ||
      length(n_total) != 1L ||
      is.na(n_total) ||
      !is.finite(n_total)
  ) {
    stop("internal error: invalid bounded-allocation total", call. = FALSE)
  }
  tol <- max(1e-10, 1e-10 * max(1, abs(n_total)))
  lo_total <- sum(m_h)
  hi_total <- sum(M_h)
  if (
    n_total < lo_total - tol ||
      n_total > hi_total + tol
  ) {
    stop(structure(
      list(
        message = sprintf(
          "bounded allocation total %.10g is infeasible; feasible range is %.10g to %.10g",
          n_total,
          lo_total,
          hi_total
        )
      ),
      class = c("svyplan_error_alloc_infeasible", "error", "condition")
    ))
  }

  n_total <- min(max(n_total, lo_total), hi_total)
  if (abs(n_total - lo_total) <= tol) {
    return(.rna_check(as.numeric(m_h), n_total, m_h, M_h, tol))
  }
  if (abs(n_total - hi_total) <= tol) {
    return(.rna_check(as.numeric(M_h), n_total, m_h, M_h, tol))
  }

  # Exact, not an approximation. An in-bounds ratio allocation is the bounded
  # solution, and a zero weight with a positive lower bound fails this test.
  sa <- sum(a_h)
  if (sa > 0) {
    raw <- n_total * a_h / sa
    if (
      all(raw >= m_h) &&
        all(raw <= M_h) &&
        all(is.finite(raw)) &&
        abs(sum(raw) - n_total) <= tol
    ) {
      return(.rna_check(raw, n_total, m_h, M_h, tol))
    }
  }

  pos <- a_h > 0
  reachable <- sum(ifelse(pos, M_h, m_h))
  target_pos <- min(n_total, reachable)
  n_h <- as.numeric(m_h)

  if (any(pos) && target_pos > lo_total + tol) {
    idx_pos <- which(pos)
    budget <- target_pos - sum(m_h[!pos])
    lower_bp <- m_h[idx_pos] / a_h[idx_pos]
    upper_bp <- M_h[idx_pos] / a_h[idx_pos]
    breakpoints <- sort(unique(c(lower_bp, upper_bp)))
    total_at <- function(lambda) {
      sum(pmin(pmax(a_h[idx_pos] * lambda, m_h[idx_pos]), M_h[idx_pos]))
    }
    # The total is nondecreasing in lambda, so bisection finds the first hit.
    lo <- 1L
    hit <- length(breakpoints)
    while (lo < hit) {
      mid <- (lo + hit) %/% 2L
      if (total_at(breakpoints[mid]) >= budget - tol) {
        hit <- mid
      } else {
        lo <- mid + 1L
      }
    }

    if (abs(total_at(breakpoints[hit]) - budget) <= tol) {
      lambda <- breakpoints[hit]
    } else {
      lambda_lo <- if (hit == 1L) 0 else breakpoints[hit - 1L]
      lambda_hi <- breakpoints[hit]
      lambda_mid <- (lambda_lo + lambda_hi) / 2
      raw_mid <- lambda_mid * a_h[idx_pos]
      active <- raw_mid > m_h[idx_pos] & raw_mid < M_h[idx_pos]
      fixed <- ifelse(raw_mid <= m_h[idx_pos], m_h[idx_pos], M_h[idx_pos])
      fixed[active] <- 0
      lambda <- (budget - sum(fixed)) / sum(a_h[idx_pos][active])
    }
    n_h[idx_pos] <- pmin(
      pmax(lambda * a_h[idx_pos], m_h[idx_pos]),
      M_h[idx_pos]
    )
  }

  residual <- n_total - sum(n_h)
  if (residual > tol) {
    zero <- which(!pos & M_h > n_h + tol)
    capacity <- M_h[zero] - n_h[zero]
    runs <- rle(sort(capacity))
    used <- 0
    remaining <- length(capacity)
    level <- 0
    for (j in seq_along(runs$values)) {
      cap <- runs$values[j]
      if (used + remaining * (cap - level) >= residual - tol) {
        level <- level + (residual - used) / remaining
        break
      }
      used <- used + remaining * (cap - level)
      remaining <- remaining - runs$lengths[j]
      level <- cap
    }
    n_h[zero] <- n_h[zero] + pmin(level, capacity)
  }

  total_gap <- n_total - sum(n_h)
  if (abs(total_gap) <= tol && total_gap != 0) {
    candidates <- which(
      n_h + total_gap >= m_h - tol & n_h + total_gap <= M_h + tol
    )
    if (length(candidates) > 0L) {
      idx <- candidates[1L]
      n_h[idx] <- n_h[idx] + total_gap
    }
  }
  .rna_check(n_h, n_total, m_h, M_h, tol)
}

#' Post-condition every bounded allocation must satisfy
#'
#' Both the fast path and the breakpoint search return through here, so no
#' route out of `.rna_alloc()` can skip the total-and-bounds guarantee its
#' callers rely on.
#' @keywords internal
#' @noRd
.rna_check <- function(n_h, n_total, m_h, M_h, tol) {
  if (
    abs(sum(n_h) - n_total) > tol ||
      any(n_h < m_h - tol) ||
      any(n_h > M_h + tol)
  ) {
    stop(
      "internal error: bounded allocation violated its total or bounds",
      call. = FALSE
    )
  }
  n_h
}

#' Reject a stratification that cannot support its own allocation
#'
#' A one-unit sampled stratum would let a search meet a total that should be
#' refused. A take-all stratum is enumerated, so one unit is enough there.
#' @keywords internal
#' @noRd
.strata_degenerate <- function(N_h, take_all_idx = NULL, min_units = 2L) {
  floor_h <- rep(min_units, length(N_h))
  if (!is.null(take_all_idx)) {
    floor_h[take_all_idx] <- 1L
  }
  any(N_h < floor_h)
}

#' Stratified variance of the mean under the package's shared convention
#'
#' It is the expression `.alloc_metrics()` uses, so `strata_bound()` and
#' `n_alloc()` report the same `cv`.
#' @keywords internal
#' @noRd
.strata_variance <- function(W_h, S_h, n_h, N_h, deff = 1, resp_rate = 1) {
  n_net <- n_h * resp_rate
  n_eff <- n_net / deff
  active <- N_h > 0 & n_eff > 0
  fpc <- pmax(0, 1 - n_net[active] / N_h[active])
  sum(W_h[active]^2 * S_h[active]^2 * fpc / n_eff[active])
}

#' Smallest total whose allocation reaches a target variance
#'
#' It is the one sizing routine of the LH and Kozak paths. The fallback returns
#' `hi`, the side known to meet the target.
#' @keywords internal
#' @noRd
.strata_size_for_target <- function(
  W_h,
  S_h,
  N_h,
  a_h,
  m_h,
  M_h,
  target_V,
  deff = 1,
  resp_rate = 1,
  abs_tol = 1e-8,
  rel_tol = 1e-12,
  max_iter = 200L
) {
  lo <- sum(m_h)
  hi <- sum(M_h)

  variance_at <- function(n_total) {
    n_h <- .rna_alloc(a_h, n_total, m_h, M_h)
    .strata_variance(W_h, S_h, n_h, N_h, deff, resp_rate)
  }

  # At its two end totals the allocator returns the bounds themselves.
  if (.strata_variance(W_h, S_h, m_h, N_h, deff, resp_rate) <= target_V) {
    return(lo)
  }
  if (.strata_variance(W_h, S_h, M_h, N_h, deff, resp_rate) > target_V) {
    return(Inf)
  }

  if (all(a_h > 0)) {
    c_h <- a_h / sum(a_h)
    ws <- W_h^2 * S_h^2
    A <- deff / resp_rate * sum(ws / c_h)
    B <- deff * sum(ws / N_h)
    if (is.finite(A) && A > 0 && is.finite(B)) {
      cand <- A / (target_V + B)
      if (is.finite(cand) && cand >= lo && cand <= hi) {
        n_cand <- cand * c_h
        if (
          all(n_cand >= m_h) &&
            all(n_cand <= M_h) &&
            variance_at(cand) <= target_V
        ) {
          return(cand)
        }
      }
    }
  }

  exact <- .strata_size_on_segments(
    W_h,
    S_h,
    N_h,
    a_h,
    m_h,
    M_h,
    target_V,
    deff,
    resp_rate
  )
  if (!is.null(exact) && exact >= lo && exact <= hi) {
    for (nudge in c(0, 1e-12, 1e-10)) {
      cand <- min(hi, exact * (1 + nudge))
      if (variance_at(cand) <= target_V) {
        return(cand)
      }
    }
  }

  for (i in seq_len(max_iter)) {
    if (hi - lo <= max(abs_tol, rel_tol * max(1, hi))) {
      break
    }
    mid <- (lo + hi) / 2
    if (variance_at(mid) > target_V) lo <- mid else hi <- mid
  }
  hi
}

#' Size meeting a variance target when bounds bind, solved per clamp segment
#' @keywords internal
#' @noRd
.strata_size_on_segments <- function(
  W_h,
  S_h,
  N_h,
  a_h,
  m_h,
  M_h,
  target_V,
  deff = 1,
  resp_rate = 1
) {
  pos <- a_h > 0
  if (!any(pos)) {
    return(NULL)
  }
  k <- deff / resp_rate
  ws <- W_h^2 * S_h^2
  B <- deff * sum(ws / N_h)
  fixed_zero <- k * sum(ws[!pos] / m_h[!pos])
  a <- a_h[pos]
  m <- m_h[pos]
  M <- M_h[pos]
  w <- ws[pos]
  bp <- sort(unique(c(m / a, M / a)))
  n_at <- pmin(pmax(outer(a, bp), m), M)
  V_at <- k * colSums(w / n_at) + fixed_zero - B
  hit <- which(V_at <= target_V)
  if (length(hit) == 0L) {
    return(NULL)
  }
  j <- hit[1L]
  lambda <- if (j == 1L) {
    bp[1L]
  } else {
    mid <- (bp[j - 1L] + bp[j]) / 2
    free <- mid * a > m & mid * a < M
    clamped <- ifelse(mid * a <= m, m, M)
    D <- k * sum(w[free] / a[free])
    C <- k * sum(w[!free] / clamped[!free]) + fixed_zero - B
    if (D <= 0 || target_V <= C) {
      bp[j]
    } else {
      min(max(D / (target_V - C), bp[j - 1L]), bp[j])
    }
  }
  sum(pmin(pmax(lambda * a, m), M)) + sum(m_h[!pos])
}

#' Evaluate stratified allocation for given boundaries
#' @keywords internal
#' @noRd
.strata_alloc <- function(
  x,
  bk,
  n_total,
  alloc,
  q,
  cost_h,
  take_all_idx = NULL,
  .pre = NULL,
  deff = 1,
  resp_rate = 1
) {
  L <- length(bk) + 1L

  if (!is.null(.pre)) {
    idx <- .bk_to_idx(.pre$x_sort, bk)
    stats <- .strata_stats_from_prefix(.pre, idx)
    N_h <- stats$N_h
    N <- .pre$n
    W_h <- stats$W_h
    S_h <- stats$S_h
    mean_h <- stats$mean_h
    breaks <- c(.pre$x_sort[1L], bk, .pre$x_sort[N])
  } else {
    x_range <- range(x)
    breaks <- c(x_range[1L], bk, x_range[2L])
    bins <- findInterval(x, bk, left.open = TRUE) + 1L
    if (!is.null(take_all_idx)) {
      # Cutpoints are right-closed, but the take-all rule is x >= its threshold.
      bins[x >= bk[take_all_idx - 1L]] <- take_all_idx
    }
    N_h <- tabulate(bins, nbins = L)
    N <- length(x)
    W_h <- N_h / N

    bins_f <- factor(bins, levels = seq_len(L))
    x_split <- split(x, bins_f)
    S_h <- vapply(
      x_split,
      function(xi) {
        if (length(xi) < 2L) {
          return(0)
        }
        sqrt(var(xi))
      },
      numeric(1L)
    )
    mean_h <- vapply(x_split, mean, numeric(1L))
    mean_h[is.nan(mean_h)] <- 0
  }

  a_h <- .alloc_weights(alloc, q, N_h, S_h, cost_h, mean_h = mean_h)
  m_h <- pmin(rep(2, L), N_h)
  M_h <- N_h
  if (!is.null(take_all_idx)) {
    a_h[take_all_idx] <- 0
    m_h[take_all_idx] <- N_h[take_all_idx]
  }

  n_h <- .rna_alloc(a_h, n_total, m_h, M_h)

  V <- .strata_variance(W_h, S_h, n_h, N_h, deff, resp_rate)
  ybar <- .aggregate_mean(W_h, mean_h)
  cv <- if (ybar == 0) Inf else sqrt(V) / abs(ybar)

  list(
    N_h = N_h,
    W_h = W_h,
    S_h = S_h,
    mean_h = mean_h,
    a_h = a_h,
    n_h = n_h,
    cv = cv,
    V = V,
    lower = breaks[-length(breaks)],
    upper = breaks[-1L]
  )
}

#' Objective function: CV given boundaries (for minimization)
#' @keywords internal
#' @noRd
.strata_obj <- function(
  x,
  bk,
  n_total,
  alloc,
  q,
  cost_h,
  take_all_idx = NULL,
  .pre = NULL,
  deff = 1,
  resp_rate = 1
) {
  if (is.unsorted(bk)) {
    return(Inf)
  }
  res <- tryCatch(
    .strata_alloc(
      x,
      bk,
      n_total,
      alloc,
      q,
      cost_h,
      take_all_idx,
      .pre,
      deff,
      resp_rate
    ),
    svyplan_error_alloc_infeasible = function(e) NULL
  )
  if (is.null(res)) {
    return(Inf)
  }
  if (.strata_degenerate(res$N_h, take_all_idx)) {
    return(Inf)
  }
  # The population mean is the same for every partition, so the se ranks
  # partitions as the cv does and stays finite when the mean is zero.
  sqrt(res$V)
}

#' Required n to achieve target CV
#' @keywords internal
#' @noRd
.strata_n_for_cv <- function(
  x,
  bk,
  target_cv,
  alloc,
  q,
  cost_h,
  take_all_idx = NULL,
  .pre = NULL,
  deff = 1,
  resp_rate = 1,
  target_V = NULL,
  objective = "n",
  min_units = 2L
) {
  if (is.unsorted(bk)) {
    return(Inf)
  }
  L <- length(bk) + 1L

  if (!is.null(.pre)) {
    idx <- .bk_to_idx(.pre$x_sort, bk)
    stats <- .strata_stats_from_prefix(.pre, idx)
    N_h <- stats$N_h
    if (.strata_degenerate(N_h, take_all_idx, min_units)) {
      return(Inf)
    }
    N <- .pre$n
    W_h <- stats$W_h
    S_h <- stats$S_h
    mean_h <- stats$mean_h
  } else {
    bins <- findInterval(x, bk, left.open = TRUE) + 1L
    if (!is.null(take_all_idx)) {
      bins[x >= bk[take_all_idx - 1L]] <- take_all_idx
    }
    N_h <- tabulate(bins, nbins = L)
    if (.strata_degenerate(N_h, take_all_idx, min_units)) {
      return(Inf)
    }
    N <- length(x)
    W_h <- N_h / N

    bins_f <- factor(bins, levels = seq_len(L))
    x_split <- split(x, bins_f)
    S_h <- vapply(
      x_split,
      function(xi) {
        if (length(xi) < 2L) {
          return(0)
        }
        sqrt(var(xi))
      },
      numeric(1L)
    )
    mean_h <- vapply(x_split, mean, numeric(1L))
    mean_h[is.nan(mean_h)] <- 0
  }

  ybar <- .aggregate_mean(W_h, mean_h)
  if (is.null(target_V)) {
    target_V <- (target_cv * abs(ybar))^2
  }

  if (alloc == "power" && any(mean_h == 0)) {
    return(Inf)
  }
  a_h <- .alloc_weights(alloc, q, N_h, S_h, cost_h, mean_h = mean_h)
  m_h <- pmin(rep(2, L), N_h)
  M_h <- N_h
  if (!is.null(take_all_idx)) {
    a_h[take_all_idx] <- 0
    m_h[take_all_idx] <- N_h[take_all_idx]
  }

  size <- .strata_size_for_target(
    W_h,
    S_h,
    N_h,
    a_h,
    m_h,
    M_h,
    target_V,
    deff,
    resp_rate
  )
  if (identical(objective, "cost")) {
    .strata_cost_at(size, a_h, m_h, M_h, cost_h)
  } else {
    size
  }
}

#' Whether a cv-mode boundary search minimizes cost rather than the sample
#' @keywords internal
#' @noRd
.strata_by_cost <- function(alloc, cost_h) {
  identical(alloc, "optimal") && length(unique(cost_h)) > 1L
}

#' Cost of the allocation of a total over the strata
#' @keywords internal
#' @noRd
.strata_cost_at <- function(size, a_h, m_h, M_h, cost_h) {
  if (!is.finite(size)) {
    return(Inf)
  }
  sum(cost_h * .rna_alloc(a_h, size, m_h, M_h))
}

#' Dalenius-Hodges cumulative sqrt(f) rule
#' @keywords internal
#' @noRd
.strata_cumrootf <- function(x, L, n_class = NULL, warn = TRUE) {
  if (is.null(n_class)) {
    ## hist() caps the breaks at 1e6 itself, with a warning.
    n_class <- min(nclass.FD(x), 1e6)
  }
  n_class <- max(n_class, L)
  h <- hist(x, breaks = n_class, plot = FALSE)
  csf <- cumsum(sqrt(h$counts))
  total <- csf[length(csf)]
  targets <- total * seq_len(L - 1L) / L
  idx <- vapply(targets, function(t) which.min(abs(csf - t)), integer(1L))
  idx <- pmin(idx, length(h$breaks) - 1L)
  bk <- unique(h$breaks[idx + 1L])
  ## A histogram end sits at or beyond the data and cannot cut it.
  bk <- bk[bk > min(x) & bk < max(x)]
  if (length(bk) < L - 1L) {
    bk <- .strata_cumrootf_discrete(x, L, warn = warn)
  }
  bk
}

#' Fallback boundaries for concentrated or discrete distributions
#'
#' Applies the cumulative-root-frequency rule to the distinct observed
#' values and forces strictly increasing cuts, so any input with at
#' least `L` distinct values yields `L` nonempty strata. Boundaries are
#' placed midway between adjacent distinct values.
#' @keywords internal
#' @noRd
.strata_cumrootf_discrete <- function(x, L, warn = TRUE) {
  ux <- sort(unique(x))
  nu <- length(ux)
  if (nu < L) {
    stop(
      sprintf(
        "'cumrootf' cannot form %d strata from %d distinct values; reduce 'n_strata'",
        L,
        nu
      ),
      call. = FALSE
    )
  }
  if (warn) {
    warning(
      "cumulative-root-frequency boundaries are degenerate for this distribution; boundaries placed between adjacent distinct values",
      call. = FALSE
    )
  }
  counts <- tabulate(match(x, ux), nbins = nu)
  csf <- cumsum(sqrt(counts))
  targets <- csf[nu] * seq_len(L - 1L) / L
  idx <- vapply(targets, function(t) which.min(abs(csf - t)), integer(1L))
  for (j in seq_along(idx)) {
    lo <- if (j == 1L) 1L else idx[j - 1L] + 1L
    hi <- nu - (L - 1L) + j - 1L
    idx[j] <- min(max(idx[j], lo), hi)
  }
  (ux[idx] + ux[idx + 1L]) / 2
}

#' Geometric progression boundaries
#' @keywords internal
#' @noRd
.strata_geo <- function(x, L) {
  b0 <- min(x)
  bL <- max(x)
  r <- (bL / b0)^(1 / L)
  b0 * r^seq_len(L - 1L)
}

#' LH-inspired coordinate-wise boundary optimization
#' @keywords internal
#' @noRd
.strata_lh <- function(
  x_sort,
  L,
  n_total,
  target_cv,
  alloc,
  q,
  cost_h,
  max_iter,
  take_all_idx = NULL,
  deff = 1,
  resp_rate = 1,
  target_V = NULL
) {
  x_uniq <- sort(unique(x_sort))
  nu <- length(x_uniq)

  if (nu < L) {
    stop("fewer unique values than requested strata", call. = FALSE)
  }

  quant_p <- seq(0, 1, length.out = L + 1L)[2:L]
  bk <- unname(quantile(x_sort, probs = quant_p))
  ## Distinct values of x, so no starting stratum is empty on discrete data.
  r <- pmin(
    pmax(findInterval(bk, x_uniq), seq_len(L - 1L)),
    nu - L + seq_len(L - 1L)
  )
  for (h in seq_len(L - 1L)[-1L]) {
    r[h] <- max(r[h], r[h - 1L] + 1L)
  }
  bk <- x_uniq[r]

  pre <- .strata_precompute(x_sort)

  use_cv <- !is.null(target_cv)
  raw_obj <- if (use_cv) {
    function(bk_) {
      .strata_n_for_cv(
        x_sort,
        bk_,
        target_cv,
        alloc,
        q,
        cost_h,
        take_all_idx,
        .pre = pre,
        deff = deff,
        resp_rate = resp_rate,
        target_V = target_V,
        objective = if (.strata_by_cost(alloc, cost_h)) "cost" else "n"
      )
    }
  } else {
    function(bk_) {
      .strata_obj(
        x_sort,
        bk_,
        n_total,
        alloc,
        q,
        cost_h,
        take_all_idx,
        .pre = pre,
        deff = deff,
        resp_rate = resp_rate
      )
    }
  }

  # Keyed by cut indices. The cache is fit-local, and infinite objectives are
  # cached on purpose.
  memo <- new.env(hash = TRUE, parent = emptyenv())
  obj_fn <- function(bk_) {
    key <- paste0(findInterval(bk_, x_sort), collapse = ",")
    hit <- memo[[key]]
    if (!is.null(hit)) {
      return(hit)
    }
    val <- raw_obj(bk_)
    assign(key, val, envir = memo)
    val
  }

  # Pinning boundaries to observations makes an unchanged index vector mean
  # convergence. Boundaries at tied values do not round-trip and stay put.
  canonicalize <- function(bk_) {
    p <- findInterval(bk_, x_sort)
    keep <- p >= 1L
    if (!any(keep)) {
      return(bk_)
    }
    cand <- x_sort[pmax(p, 1L)]
    ok <- keep & findInterval(cand, x_sort) == p
    bk_[ok] <- cand[ok]
    bk_
  }
  key_of <- function(bk_) paste0(findInterval(bk_, x_sort), collapse = ",")

  ## Below every gap between distinct values, so no boundary is held still.
  tol <- min(diff(range(x_sort)) * 1e-6, min(diff(x_uniq)) / 2)
  rank_of <- seq_len(nu)

  # optimize() scales its tolerance with the coordinate's size, so each
  # boundary is searched on a unit interval.
  search <- function(bk, on_rank) {
    # Canonicalize first. A sweep from a non-canonical start can otherwise be
    # called converged while a sweep from the returned boundaries still moves.
    bk <- canonicalize(bk)
    best_obj <- obj_fn(bk)
    if (!is.finite(best_obj)) {
      best_obj <- Inf
    }
    best_bk <- bk
    best_key <- key_of(bk)
    converged <- FALSE
    seen <- new.env(hash = TRUE, parent = emptyenv())
    prev_key <- best_key
    assign(prev_key, TRUE, envir = seen)

    for (iter in seq_len(max_iter)) {
      for (h in seq_len(L - 1L)) {
        lo <- if (h == 1L) x_uniq[1L] + tol else bk[h - 1L] + tol
        hi <- if (h == L - 1L) x_uniq[nu] - tol else bk[h + 1L] - tol
        if (lo >= hi) {
          next
        }
        at <- if (on_rank) {
          j_lo <- stats::approx(x_uniq, rank_of, xout = lo)$y
          j_hi <- stats::approx(x_uniq, rank_of, xout = hi)$y
          function(b) {
            stats::approx(rank_of, x_uniq, xout = j_lo + b * (j_hi - j_lo))$y
          }
        } else {
          function(b) lo + b * (hi - lo)
        }
        opt <- suppressWarnings(optimize(
          function(b) {
            bk_try <- bk
            bk_try[h] <- at(b)
            obj_fn(bk_try)
          },
          interval = c(0, 1),
          tol = 1e-8
        ))
        # optimize() assumes a unimodal objective and can propose a worse step.
        # Keep a move that does not worsen, or any move out of infeasibility.
        cand <- bk
        cand[h] <- at(opt$minimum)
        cur_obj <- obj_fn(bk)
        if (!is.finite(cur_obj) || obj_fn(cand) <= cur_obj) {
          bk <- cand
        }
      }
      bk <- canonicalize(bk)
      new_obj <- obj_fn(bk)
      key <- key_of(bk)
      if (
        is.finite(new_obj) &&
          (is.infinite(best_obj) || new_obj < best_obj)
      ) {
        best_obj <- new_obj
        best_bk <- bk
        best_key <- key
      }

      if (identical(key, prev_key)) {
        # Converged only when the returned best partition is the fixed point.
        converged <- is.finite(new_obj) && identical(key, best_key)
        break
      }
      if (!is.null(seen[[key]])) {
        # A cycle, not a fixed point, so converged stays FALSE.
        break
      }
      assign(key, TRUE, envir = seen)
      prev_key <- key
    }
    list(bk = canonicalize(best_bk), obj = best_obj, converged = converged)
  }

  # The x search misses good boundaries on a skewed frame. A rank pass is kept
  # only when it improves, so the result never loses to the x search alone.
  res <- search(bk, on_rank = FALSE)
  for (pass in seq_len(max_iter)) {
    alt <- search(res$bk, on_rank = TRUE)
    if (!(alt$obj < res$obj)) {
      break
    }
    again <- search(alt$bk, on_rank = FALSE)
    res <- if (again$obj <= alt$obj) again else alt
  }
  list(
    bk = res$bk,
    converged = res$converged,
    feasible = is.finite(res$obj)
  )
}

#' Kozak's random search, tuned as the current stratification package
#' @keywords internal
#' @noRd
.strata_kozak <- function(
  x_sort,
  L,
  n_total,
  target_cv,
  alloc,
  q,
  cost_h,
  max_iter,
  n_restart,
  take_all_idx = NULL,
  deff = 1,
  resp_rate = 1,
  target_V = NULL
) {
  x_uniq <- sort(unique(x_sort))
  nu <- length(x_uniq)

  if (nu < L) {
    stop("fewer unique values than requested strata", call. = FALSE)
  }

  pre <- .strata_precompute(x_sort)
  N <- pre$n
  use_cv <- !is.null(target_cv)
  by_cost <- .strata_by_cost(alloc, cost_h)

  # Map each unique value to its rightmost position in x_sort (prefix index)
  uniq_pidx <- findInterval(x_uniq, x_sort)

  obj_from_pidx <- function(pidx) {
    N_h <- diff(pidx)
    if (.strata_degenerate(N_h, take_all_idx)) {
      return(Inf)
    }
    st <- .strata_stats_from_prefix(pre, pidx)
    mean_h <- st$mean_h
    S_h <- st$S_h
    W_h <- st$W_h
    if (alloc == "power" && any(mean_h == 0)) {
      return(Inf)
    }
    a_h <- .alloc_weights(alloc, q, N_h, S_h, cost_h, mean_h = mean_h)
    if (!is.null(take_all_idx)) {
      a_h[take_all_idx] <- 0
    }
    m_h <- pmin(rep(2, L), N_h)
    M_h <- N_h
    if (!is.null(take_all_idx)) {
      m_h[take_all_idx] <- N_h[take_all_idx]
    }

    if (use_cv) {
      ybar <- .aggregate_mean(W_h, mean_h)
      tgt_V <- if (is.null(target_V)) {
        (target_cv * abs(ybar))^2
      } else {
        target_V
      }
      size <- .strata_size_for_target(
        W_h,
        S_h,
        N_h,
        a_h,
        m_h,
        M_h,
        tgt_V,
        deff,
        resp_rate
      )
      if (by_cost) .strata_cost_at(size, a_h, m_h, M_h, cost_h) else size
    } else {
      if (n_total < sum(m_h) || n_total > sum(M_h)) {
        return(Inf)
      }
      n_h <- .rna_alloc(a_h, n_total, m_h, M_h)
      sqrt(.strata_variance(W_h, S_h, n_h, N_h, deff, resp_rate))
    }
  }

  obj_from_idx <- function(idx) obj_from_pidx(c(0L, uniq_pidx[idx], N))

  n_pos <- nu - 1L
  if (choose(n_pos, L - 1L) <= 10000) {
    sets <- utils::combn(n_pos, L - 1L)
    obj <- apply(sets, 2L, obj_from_idx)
    best <- which.min(obj)
    return(list(
      bk = x_uniq[sets[, best]],
      converged = TRUE,
      feasible = is.finite(obj[best])
    ))
  }

  idx_of <- function(bk_) {
    k <- findInterval(bk_, x_uniq, all.inside = TRUE)
    k1 <- k + 1L
    k <- ifelse(abs(x_uniq[k1] - bk_) < abs(x_uniq[k] - bk_), k1, k)
    pmin(pmax(k, 1L), n_pos)
  }
  admissible <- function(idx) {
    length(idx) == L - 1L &&
      !anyNA(idx) &&
      all(diff(idx) > 0L) &&
      idx[1L] >= 1L &&
      idx[L - 1L] <= n_pos
  }

  starts <- list(idx_of(.strata_cumrootf(x_sort, L, warn = FALSE)))
  if (x_uniq[1L] > 0) {
    starts <- c(starts, list(idx_of(.strata_geo(x_sort, L))))
  }
  quant_p <- seq(0, 1, length.out = L + 1L)[2:L]
  starts <- c(starts, list(idx_of(unname(quantile(x_sort, probs = quant_p)))))
  starts <- Filter(admissible, starts)
  starts <- starts[!duplicated(lapply(starts, paste, collapse = ","))]
  if (length(starts) == 0L) {
    starts <- list(as.integer(round(seq(1, n_pos, length.out = L - 1L))))
  }

  maxstep <- min(100L, as.integer(ceiling(nu / 10)))
  maxstill <- min(500L, max(50L, 10L * maxstep))
  moves <- c(-(maxstep:1L), 1:maxstep)

  run <- function(idx) {
    cur_obj <- obj_from_idx(idx)
    h_draw <- sample.int(L - 1L, max_iter, replace = TRUE)
    step_draw <- moves[sample.int(length(moves), max_iter, replace = TRUE)]
    still <- 0L
    for (it in seq_len(max_iter)) {
      if (still >= maxstill) {
        break
      }
      h <- h_draw[it]
      new_h <- idx[h] + step_draw[it]
      lower <- if (h > 1L) idx[h - 1L] + 1L else 1L
      upper <- if (h < L - 1L) idx[h + 1L] - 1L else n_pos
      still <- still + 1L
      if (new_h < lower || new_h > upper) {
        next
      }
      cand <- idx
      cand[h] <- new_h
      new_obj <- obj_from_idx(cand)
      if (is.finite(new_obj) && new_obj < cur_obj) {
        idx <- cand
        cur_obj <- new_obj
        still <- 0L
      }
    }
    list(idx = idx, obj = cur_obj, converged = still >= maxstill)
  }

  best <- list(obj = Inf, converged = FALSE, idx = starts[[1L]])
  for (start in starts) {
    for (r in seq_len(n_restart)) {
      res <- run(start)
      if (res$obj < best$obj) best <- res
    }
  }
  list(
    bk = x_uniq[best$idx],
    converged = isTRUE(best$converged),
    feasible = is.finite(best$obj)
  )
}

#' Largest-remainder rounding constrained to integer bounds
#'
#' Preserves the (rounded) total while keeping every element inside
#' `[lo, hi]`. Errors when no integer vector can satisfy both.
#' @keywords internal
#' @noRd
.round_oric_bounded <- function(x, lo, hi, total = NULL) {
  T <- as.integer(round(if (is.null(total)) sum(x) else total))
  if (sum(lo) > T || sum(hi) < T) {
    stop(
      sprintf(
        "no integer allocation preserves the total (%d) within the integer bounds (feasible totals: %.0f to %.0f); relax the constraints or change the target",
        T,
        sum(lo),
        sum(hi)
      ),
      call. = FALSE
    )
  }
  # No element of a nonnegative allocation exceeds its total, so a cap above
  # it binds nothing and the bounds fit in integers.
  lo <- as.integer(lo)
  hi <- as.integer(pmin(hi, T))
  m <- pmin(pmax(as.integer(floor(x)), lo), hi)
  d <- T - sum(m)
  while (d != 0L) {
    if (d > 0L) {
      cand <- which(m < hi)
      j <- cand[which.max(x[cand] - m[cand])]
      m[j] <- m[j] + 1L
      d <- d - 1L
    } else {
      cand <- which(m > lo)
      j <- cand[which.max(m[cand] - x[cand])]
      m[j] <- m[j] - 1L
      d <- d + 1L
    }
  }
  m
}


#' Squared allocation weights, scaled to a maximum of one
#'
#' A rule's whole-count variance is `sum(a_h^2 / n_h)` up to a constant, and
#' the scaling keeps the squares inside the double range.
#' @keywords internal
#' @noRd
.inverse_weights_sq <- function(a_h) {
  a <- pmax(as.numeric(a_h), 0)
  mx <- max(a)
  if (!is.finite(mx) || mx <= 0) {
    return(rep(0, length(a)))
  }
  (a / mx)^2
}

#' Whether a fixed-total rule minimizes `sum(a_h^2 / n_h)`
#'
#' Neyman, power and equal-cost optimal allocation do. Proportional
#' allocation and optimal allocation with unequal costs are rounded as rules.
#' @keywords internal
#' @noRd
.inverse_eligible_fixed_n <- function(alloc, cost_h, S_h, a_h) {
  if (!alloc %in% c("neyman", "power", "optimal")) {
    return(FALSE)
  }
  if (alloc == "optimal" && !all(cost_h == cost_h[1L])) {
    return(FALSE)
  }
  if (!is.null(S_h) && !all(is.na(S_h)) && all(S_h == 0)) {
    return(FALSE)
  }
  any(is.finite(a_h) & a_h > 0)
}

#' Exact whole allocation minimizing `sum(A / n)` at a fixed total
#'
#' Wright (2014), Algorithm III, within the whole bounds `[lo, hi]`.
#' @keywords internal
#' @noRd
.whole_inverse <- function(A, lo, hi, total) {
  T_val <- round(as.numeric(total))
  lo_d <- as.double(lo)
  hi_d <- as.double(pmin(hi, T_val))
  if (sum(lo_d) > T_val || sum(hi_d) < T_val) {
    stop(
      sprintf(
        "no integer allocation reaches total %.0f within the integer bounds (feasible totals: %.0f to %.0f)",
        T_val,
        sum(lo_d),
        sum(hi_d)
      ),
      call. = FALSE
    )
  }
  res <- .Call(C_whole_inverse, as.double(A), lo_d, hi_d, as.double(T_val))
  .as_count(res, "the whole-unit allocation", "in a stratum")
}

#' Exact whole allocation under floors on disjoint domain totals
#'
#' Each domain is first filled to its floor at its own optimum. For a
#' separable convex objective an optimum at a larger domain total lies above
#' that fill, so the second pass takes it as the lower bound.
#' @keywords internal
#' @noRd
.whole_inverse_floored <- function(A, lo, hi, total, dom, need) {
  lo_d <- as.double(lo)
  hi_d <- as.double(hi)
  for (d in seq_along(need)) {
    idx <- which(dom == d)
    if (length(idx) == 0L) {
      next
    }
    req <- round(need[d])
    if (req > sum(lo_d[idx])) {
      lo_d[idx] <- .whole_inverse(A[idx], lo_d[idx], hi_d[idx], req)
    }
  }
  .whole_inverse(A, lo_d, hi_d, total)
}

#' Bounded allocation with a floor on each domain's total
#'
#' @param dom Domain index of each stratum, `1` to `length(floor_d)`.
#' @param floor_d Floor on each domain's total, `0` for none.
#' @keywords internal
#' @noRd
.rna_alloc_floored <- function(a_h, n_total, m_h, M_h, dom, floor_d) {
  D <- length(floor_d)
  fixed <- rep(FALSE, D)
  tol <- max(1e-8, 1e-10 * max(1, abs(n_total)))
  repeat {
    n_h <- numeric(length(a_h))
    for (d in which(fixed)) {
      idx <- dom == d
      n_h[idx] <- .rna_alloc(a_h[idx], floor_d[d], m_h[idx], M_h[idx])
    }
    free <- !fixed[dom]
    if (any(free)) {
      rest <- n_total - sum(floor_d[fixed])
      n_h[free] <- .rna_alloc(a_h[free], rest, m_h[free], M_h[free])
    }
    total_d <- vapply(seq_len(D), function(d) sum(n_h[dom == d]), numeric(1))
    short <- !fixed & total_d < floor_d - tol
    if (!any(short)) {
      return(n_h)
    }
    fixed[short] <- TRUE
  }
}
