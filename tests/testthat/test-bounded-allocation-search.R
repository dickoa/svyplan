## The bounded ratio allocation found by bisection over its breakpoints

## Evaluation of the total at every breakpoint, the full scan the bisection
## must reproduce.
rna_alloc_previous <- function(a_h, n_total, m_h, M_h) {
  tol <- max(1e-10, 1e-10 * max(1, abs(n_total)))
  lo_total <- sum(m_h)
  hi_total <- sum(M_h)
  n_total <- min(max(n_total, lo_total), hi_total)
  if (abs(n_total - lo_total) <= tol) {
    return(as.numeric(m_h))
  }
  if (abs(n_total - hi_total) <= tol) {
    return(as.numeric(M_h))
  }
  sa <- sum(a_h)
  if (sa > 0) {
    raw <- n_total * a_h / sa
    if (
      all(raw >= m_h) &&
        all(raw <= M_h) &&
        all(is.finite(raw)) &&
        abs(sum(raw) - n_total) <= tol
    ) {
      return(raw)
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
    values <- colSums(pmin(
      pmax(outer(a_h[idx_pos], breakpoints), m_h[idx_pos]),
      M_h[idx_pos]
    ))
    hit <- which(values >= budget - tol)[1L]
    if (abs(values[hit] - budget) <= tol) {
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
    caps <- sort(unique(capacity))
    used <- 0
    remaining <- length(capacity)
    level <- 0
    for (cap in caps) {
      if (used + remaining * (cap - level) >= residual - tol) {
        level <- level + (residual - used) / remaining
        break
      }
      used <- used + remaining * (cap - level)
      remaining <- remaining - sum(capacity == cap)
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
  n_h
}

## A random bounded problem. Integer weights and bounds drawn from short
## ranges put ties among the breakpoints m / a and M / a.
bounded_problem <- function(kind) {
  L <- if (kind == "single") 1L else sample(2:40, 1L)
  if (kind == "ties") {
    a_h <- sample(c(0, 1, 2, 4), L, replace = TRUE)
    m_h <- sample(c(0, 2, 4), L, replace = TRUE)
    M_h <- m_h + sample(c(0, 4, 8), L, replace = TRUE)
  } else {
    a_h <- rlnorm(L, 0, 2)
    a_h[runif(L) < 0.2] <- 0
    m_h <- sample(0:5, L, replace = TRUE)
    M_h <- m_h + sample(0:300, L, replace = TRUE)
  }
  lo <- sum(m_h)
  hi <- sum(M_h)
  n_total <- switch(
    sample(c("low", "high", "inside", "inside", "inside"), 1L),
    low = lo,
    high = hi,
    inside = lo + runif(1L) * (hi - lo)
  )
  list(a_h = a_h, n_total = n_total, m_h = m_h, M_h = M_h)
}

## Oracles: the optimality conditions of the bounded ratio allocation
## (closed form), beside the full scan (another route to the same result).

test_that("bisection returns the allocation of the full breakpoint scan", {
  set.seed(20261204)
  kinds <- rep(c("spread", "ties", "single"), c(1200L, 700L, 100L))
  reached <- character()
  differs <- integer()
  not_optimal <- integer()
  for (i in seq_along(kinds)) {
    kind <- kinds[i]
    p <- bounded_problem(kind)
    got <- svyplan:::.rna_alloc(p$a_h, p$n_total, p$m_h, p$M_h)
    old <- rna_alloc_previous(p$a_h, p$n_total, p$m_h, p$M_h)
    if (max(abs(got - old)) > 1e-10 * max(1, p$n_total)) {
      differs <- c(differs, i)
    }
    if (!is_bounded_ratio(p, got)) {
      not_optimal <- c(not_optimal, i)
    }
    if (any(p$a_h == 0) && any(got[p$a_h == 0] > p$m_h[p$a_h == 0])) {
      reached <- c(reached, "zero weight filled")
    }
    if (p$n_total == sum(p$m_h)) {
      reached <- c(reached, "total at floor")
    }
    if (p$n_total == sum(p$M_h)) {
      reached <- c(reached, "total at ceiling")
    }
    if (kind == "single") {
      reached <- c(reached, "one stratum")
    }
    if (kind == "ties") reached <- c(reached, "tied breakpoints")
  }
  expect_identical(differs, integer())
  expect_identical(not_optimal, integer())
  expect_setequal(
    unique(reached),
    c(
      "zero weight filled",
      "total at floor",
      "total at ceiling",
      "one stratum",
      "tied breakpoints"
    )
  )
})

## Weights 1e18 apart, where a running sum of slopes would lose the total.

test_that("weights spread over many orders of magnitude keep the solution", {
  p <- list(
    a_h = c(1e12, 1, 1e-6, 0),
    n_total = 5e5,
    m_h = c(0, 0, 0, 0),
    M_h = c(1, 1e6, 1e6, 10)
  )
  got <- svyplan:::.rna_alloc(p$a_h, p$n_total, p$m_h, p$M_h)
  expect_true(is_bounded_ratio(p, got))
  expect_equal(got[1L], 1)
})

test_that("twenty thousand strata are allocated under their bounds", {
  set.seed(42)
  H <- 20000L
  p <- list(
    a_h = c(rlnorm(H - 500L, 0, 1.5), rep(0, 500L)),
    m_h = rep(2, H),
    M_h = sample(3:400, H, replace = TRUE)
  )
  zero <- (H - 499L):H
  p$M_h[zero] <- p$M_h[zero] + seq_len(500L)
  reachable <- sum(p$M_h[-zero]) + sum(p$m_h[zero])

  p$n_total <- (sum(p$m_h) + reachable) / 2
  got <- svyplan:::.rna_alloc(p$a_h, p$n_total, p$m_h, p$M_h)
  expect_true(is_bounded_ratio(p, got))
  inside <- got > p$m_h & got < p$M_h
  expect_gt(sum(inside), 1000L)
  expect_true(all(got[zero] == 2))

  p$n_total <- reachable + 0.5 * sum(p$M_h[zero] - p$m_h[zero])
  got <- svyplan:::.rna_alloc(p$a_h, p$n_total, p$m_h, p$M_h)
  expect_true(is_bounded_ratio(p, got))
  expect_equal(got[-zero], p$M_h[-zero])
  expect_true(any(got[zero] == p$M_h[zero]))
  expect_true(any(got[zero] < p$M_h[zero] & got[zero] > p$m_h[zero]))
})
