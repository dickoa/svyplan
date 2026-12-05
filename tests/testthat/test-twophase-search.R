## The phase-1 search of a whole two-phase design

## S1. A pinned pool that changes far from the incumbent

## Oracle: enumeration over every phase-1 size. With equal stratum means the
## two-phase variance is sum(W_h^2 S_h^2 / n_h), here 1 / paid + 1e-4 / pinned,
## where the take-all stratum issues its whole pool at no cost.
test_that("a budget design is optimal over every phase-1 size", {
  f <- data.frame(
    share = c(0.9999, 0.0001),
    sd = c(1 / 0.9999, 100),
    mean = 1,
    unit_cost = c(1, 0),
    take_all = c(FALSE, TRUE)
  )
  fit <- suppressWarnings(n_twophase(f, phase1_cost = 1, budget = 91000))
  n1 <- 10000:90999
  paid <- pmin(floor(n1 * 0.9999 + 1e-10), 91000 - n1)
  pinned <- floor(n1 * 0.0001 + 1e-10)
  v <- 1 / paid + 1e-4 / pinned
  expect_identical(fit$operational$status, "optimal")
  expect_equal(fit$operational$n[["n_phase1"]], n1[which.min(v)])
  expect_equal(fit$operational$cv^2, min(v), tolerance = 1e-10)
})

## S2. Whole designs against enumeration over every phase-1 size and every
## phase-2 split, two strata. With N infinite and `between` left to the
## stratum means, the variance of the mean is A / n1 + sum((W_h S_h)^2 / n_h)
## with A = sum(W_h (mean_h - mu)^2), and each pool is floor(W_h n1).

## Least variance within a budget, NULL when nothing fits.
enum_budget <- function(W, S, m, cost, c1, B) {
  mu <- sum(W * m)
  A <- sum(W * (m - mu)^2)
  best <- Inf
  for (n1 in seq_len(floor(B / c1))) {
    pool <- floor(W * n1 + 1e-9)
    if (any(pool < 1)) {
      next
    }
    x <- seq_len(pool[1])
    y <- pmin(pool[2], floor((B - c1 * n1 - cost[1] * x) / cost[2] + 1e-9))
    ok <- y >= 1
    if (any(ok)) {
      v <- A / n1 + (W[1] * S[1])^2 / x[ok] + (W[2] * S[2])^2 / y[ok]
      best <- min(best, v)
    }
  }
  best
}

## Least cost that meets a cv target, Inf when nothing does.
enum_cv <- function(W, S, m, cost, c1, cv, n1_max = 3000) {
  mu <- sum(W * m)
  A <- sum(W * (m - mu)^2)
  target <- (cv * mu)^2
  best <- Inf
  for (n1 in seq_len(n1_max)) {
    if (c1 * n1 >= best) {
      break
    }
    pool <- floor(W * n1 + 1e-9)
    if (any(pool < 1)) {
      next
    }
    x <- seq_len(pool[1])
    rem <- target - A / n1 - (W[1] * S[1])^2 / x
    y <- ifelse(rem > 0, pmax(1, ceiling((W[2] * S[2])^2 / rem - 1e-9)), Inf)
    ok <- y <= pool[2]
    if (any(ok)) {
      best <- min(best, c1 * n1 + cost[1] * x[ok] + cost[2] * y[ok])
    }
  }
  best
}

test_that("budget designs reach the enumerated least variance", {
  set.seed(21)
  wrong <- integer()
  checked <- 0L
  for (i in seq_len(40L)) {
    w1 <- sample(c(0.08, 0.2, 0.35, 0.5), 1L)
    W <- c(w1, 1 - w1)
    S <- sample(c(3, 10, 25), 2L, replace = TRUE)
    m <- sample(c(40, 60, 80), 2L)
    cost <- sample(c(1, 2, 5, 9), 2L, replace = TRUE)
    c1 <- sample(c(0.5, 1, 2), 1L)
    B <- sample(30:250, 1L)
    fr <- data.frame(
      stratum = c("a", "b"),
      share = W,
      sd = S,
      mean = m,
      unit_cost = cost
    )
    best <- enum_budget(W, S, m, cost, c1, B)
    fit <- tryCatch(
      suppressWarnings(n_twophase(fr, phase1_cost = c1, budget = B)),
      error = function(e) NULL
    )
    if (is.null(fit) || !is.finite(best)) {
      if (!is.null(fit) && is.finite(fit$operational$cv) || is.finite(best)) {
        wrong <- c(wrong, i)
      }
      next
    }
    o <- fit$operational
    v <- (o$cv * sum(W * m))^2
    if (o$cost > B + 1e-8 || abs(v / best - 1) > 1e-9) {
      wrong <- c(wrong, i)
    }
    checked <- checked + 1L
  }
  expect_identical(wrong, integer())
  expect_gt(checked, 30L)
})

test_that("cv designs reach the enumerated least cost", {
  set.seed(77)
  wrong <- integer()
  for (i in seq_len(25L)) {
    w1 <- sample(c(0.08, 0.2, 0.35, 0.5), 1L)
    W <- c(w1, 1 - w1)
    S <- sample(c(3, 10, 25), 2L, replace = TRUE)
    m <- sample(c(40, 60, 80), 2L)
    cost <- sample(c(1, 2, 5), 2L, replace = TRUE)
    c1 <- sample(c(0.5, 1, 2), 1L)
    cv <- sample(c(0.04, 0.06, 0.1), 1L)
    fr <- data.frame(
      stratum = c("a", "b"),
      share = W,
      sd = S,
      mean = m,
      unit_cost = cost
    )
    fit <- suppressWarnings(n_twophase(fr, phase1_cost = c1, cv = cv))
    o <- fit$operational
    best <- enum_cv(W, S, m, cost, c1, cv)
    if (o$cv > cv * (1 + 1e-9) || abs(o$cost / best - 1) > 1e-9) {
      wrong <- c(wrong, i)
    }
  }
  expect_identical(wrong, integer())
})

## S3. A fixed phase 1 with a take-all stratum, by enumeration: the take-all
## stratum issues its whole pool and the other takes what the budget leaves.

test_that("a fixed phase 1 spends what the budget leaves after the pinned pool", {
  set.seed(3)
  wrong <- integer()
  for (i in seq_len(60L)) {
    W <- c(0.36, 0.64)
    n1 <- sample(10:40, 1L)
    cost <- sample(c(0.5, 1, 2), 1L)
    c1 <- sample(c(0.5, 1, 1.5), 1L)
    fr <- data.frame(
      share = W,
      mean = c(22, 49),
      sd = c(10, 5),
      unit_cost = cost,
      take_all = c(TRUE, FALSE)
    )
    pool <- floor(W * n1 + 1e-9)
    B <- c1 *
      n1 +
      cost * pool[1] +
      cost * sample(seq_len(pool[2]), 1L) +
      sample(c(0, 0.25), 1L)
    fit <- suppressWarnings(
      n_twophase(fr, phase1_cost = c1, n_phase1 = n1, budget = B)
    )
    y <- min(pool[2], floor((B - c1 * n1 - cost * pool[1]) / cost + 1e-9))
    if (!identical(as.numeric(fit$detail$n_int), as.numeric(c(pool[1], y)))) {
      wrong <- c(wrong, i)
    }
  }
  expect_identical(wrong, integer())
})

## S4. A take-all stratum that costs something, with phase 1 free: its cost
## grows with phase 1, so the interval bound must price it at the left end.

test_that("a priced take-all stratum keeps the enumerated least variance", {
  set.seed(8)
  wrong <- integer()
  for (i in seq_len(30L)) {
    w1 <- sample(c(0.1, 0.2, 0.3), 1L)
    W <- c(w1, 1 - w1)
    S <- c(sample(c(5, 20), 1L), sample(c(3, 10), 1L))
    m <- c(30, 60)
    cost <- c(sample(c(1, 3), 1L), sample(c(1, 2, 4), 1L))
    c1 <- sample(c(0.5, 1), 1L)
    B <- sample(60:300, 1L)
    fr <- data.frame(
      share = W,
      sd = S,
      mean = m,
      unit_cost = cost,
      take_all = c(TRUE, FALSE)
    )
    mu <- sum(W * m)
    A <- sum(W * (m - mu)^2)
    n1 <- seq_len(floor(B / c1))
    pool <- outer(n1, W, function(n, w) floor(n * w + 1e-9))
    y <- pmin(
      pool[, 2],
      floor((B - c1 * n1 - cost[1] * pool[, 1]) / cost[2] + 1e-9)
    )
    ok <- pool[, 1] >= 1 & y >= 1
    fit <- tryCatch(
      suppressWarnings(n_twophase(fr, phase1_cost = c1, budget = B)),
      error = function(e) NULL
    )
    if (!any(ok)) {
      if (!is.null(fit) && is.finite(fit$operational$cv)) {
        wrong <- c(wrong, i)
      }
      next
    }
    best <- min(
      A / n1[ok] + (W[1] * S[1])^2 / pool[ok, 1] + (W[2] * S[2])^2 / y[ok]
    )
    v <- (fit$operational$cv * mu)^2
    if (is.null(fit) || abs(v / best - 1) > 1e-9) {
      wrong <- c(wrong, i)
    }
  }
  expect_identical(wrong, integer())
})

## S5. A pool whose product rounds just below a whole count.

test_that("a share times phase 1 that rounds below a whole count keeps it", {
  expect_lt(0.29 * 100, 29)
  fr <- data.frame(
    share = c(0.29, 0.71),
    sd = c(4, 2),
    mean = c(10, 20),
    unit_cost = 1,
    take_all = c(TRUE, FALSE)
  )
  fit <- n_twophase(fr, phase1_cost = 1, n_phase1 = 100, budget = 150)
  expect_identical(fit$detail$n_int[1], 29)
})

## S6. The search from no incumbent, so that only its interval bounds can
## prune. A bound that overstates any interval loses the optimum here.

test_that("the search alone finds the enumerated optimum with a priced pin", {
  set.seed(4)
  wrong <- integer()
  for (i in seq_len(40L)) {
    w1 <- sample(c(0.2, 0.3, 0.5), 1L)
    W <- c(w1, 1 - w1)
    S <- c(sample(c(5, 20), 1L), sample(c(3, 10), 1L))
    m <- c(30, sample(c(30, 60), 1L))
    cost <- c(sample(c(1, 3, 6), 1L), sample(c(1, 2), 1L))
    c1 <- sample(c(0.5, 1), 1L)
    B <- sample(80:400, 1L)
    mu <- sum(W * m)
    A <- sum(W * (m - mu)^2)
    term <- W^2 * S^2
    r <- svyplan:::.twophase_search(
      "budget",
      term,
      cost,
      W,
      1,
      c1,
      A,
      budget = B,
      incumbent = Inf,
      n1_range = c(1, floor(B / c1)),
      pinned = c(TRUE, FALSE)
    )
    n1 <- seq_len(floor(B / c1))
    pool <- outer(n1, W, function(n, w) floor(n * w + 1e-9))
    y <- pmin(
      pool[, 2],
      floor((B - c1 * n1 - cost[1] * pool[, 1]) / cost[2] + 1e-9)
    )
    ok <- pool[, 1] >= 1 & y >= 1
    best <- min(A / n1[ok] + term[1] / pool[ok, 1] + term[2] / y[ok])
    got <- if (is.null(r$found)) {
      Inf
    } else {
      A / r$found$n1 + sum(term / r$found$n_int)
    }
    if (abs(got / best - 1) > 1e-9) {
      wrong <- c(wrong, i)
    }
  }
  expect_identical(wrong, integer())
})
