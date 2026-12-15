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
  expect_identical(fit$integer$status, "optimal")
  expect_equal(fit$integer$n[["n_phase1"]], n1[which.min(v)])
  expect_equal(fit$integer$cv^2, min(v), tolerance = 1e-10)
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
      if (!is.null(fit) && is.finite(fit$integer$cv) || is.finite(best)) {
        wrong <- c(wrong, i)
      }
      next
    }
    o <- fit$integer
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
    o <- fit$integer
    best <- enum_cv(W, S, m, cost, c1, cv)
    if (o$cv > cv * (1 + 1e-9) || abs(o$cost / best - 1) > 1e-9) {
      wrong <- c(wrong, i)
    }
  }
  expect_identical(wrong, integer())
})

## S3. A fixed phase 1 with a take-all stratum, by enumeration: the take-all
## stratum issues its whole pool and the other takes what the budget leaves.

test_that("a fixed phase 1 spends the budget left after the pinned pool", {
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
    if (
      !identical(
        as.numeric(fit$integer$detail$.n_issued),
        as.numeric(c(pool[1], y))
      )
    ) {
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
      if (!is.null(fit) && is.finite(fit$integer$cv)) {
        wrong <- c(wrong, i)
      }
      next
    }
    best <- min(
      A / n1[ok] + (W[1] * S[1])^2 / pool[ok, 1] + (W[2] * S[2])^2 / y[ok]
    )
    v <- (fit$integer$cv * mu)^2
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
  expect_identical(fit$integer$detail$.n_issued[1], 29)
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

## S7. A budget met exactly, at decimal costs

## Oracle: enumeration in whole tenths, so that no cost sum is rounded. Costs
## and the budget are counts of tenths and shares are counts of tenths of the
## population, which makes each pool (w10 * n1) %/% 10 and each design's cost
## an integer. The variance is A / n1 + sum((W_h S_h)^2 / n_h), as in S2.
enum_tenths <- function(w10, S, m, cost10, c10, B10) {
  W <- w10 / 10
  mu <- sum(W * m)
  A <- sum(W * (m - mu)^2)
  best <- list(v = Inf)
  for (n1 in seq_len(B10 %/% c10)) {
    pool <- (w10 * n1) %/% 10
    if (any(pool < 1)) {
      next
    }
    g <- expand.grid(lapply(pool, seq_len))
    spend <- c10 * n1 + as.matrix(g) %*% cost10
    g <- g[spend <= B10, , drop = FALSE]
    if (nrow(g) == 0L) {
      next
    }
    v <- A / n1 + as.vector((1 / as.matrix(g)) %*% (W * S)^2)
    if (min(v) < best$v) {
      best <- list(v = min(v), n1 = n1)
    }
  }
  best
}

test_that("the last phase-1 size a budget pays for exactly is searched", {
  w10 <- c(4, 4, 2)
  S <- c(8, 5, 2)
  m <- c(35, 35, 10)
  mu <- sum(w10 / 10 * m)
  grid <- expand.grid(
    cost = list(c(16, 9, 14), c(7, 13, 3), c(11, 6, 19)),
    c10 = c(3, 7),
    B10 = c(60, 70, 90, 110)
  )
  tenth <- seq(0.1, 2.5, by = 0.1)
  checked <- 0L
  at_budget <- 0L
  for (i in seq_len(nrow(grid))) {
    cost10 <- grid$cost[[i]]
    oracle <- enum_tenths(w10, S, m, cost10, grid$c10[i], grid$B10[i])
    if (!is.finite(oracle$v)) {
      next
    }
    f <- data.frame(
      share = w10 / 10,
      sd = S,
      mean = m,
      unit_cost = tenth[cost10]
    )
    fit <- suppressWarnings(n_twophase(
      f,
      phase1_cost = grid$c10[i] / 10,
      budget = grid$B10[i] / 10
    ))
    label <- paste(grid$c10[i], grid$B10[i], paste(cost10, collapse = "-"))
    expect_identical(fit$integer$status, "optimal", info = label)
    expect_equal(
      (fit$integer$cv * mu)^2,
      oracle$v,
      tolerance = 1e-10,
      info = label
    )
    checked <- checked + 1L
    at_budget <- at_budget +
      isTRUE(all.equal(fit$integer$cost, grid$B10[i] / 10))
  }
  expect_identical(checked, 20L)
  expect_gte(at_budget, 1L)
})

## Invariance: a problem with every cost and the budget divided or multiplied
## by 1,000 is the same problem, so it has the same whole design. The designs
## named are those of the whole-number scale.
test_that("a whole design does not depend on the unit of cost", {
  cases <- list(
    list(
      f = data.frame(
        share = c(0.6, 0.25, 0.15),
        sd = c(0, 2, 2),
        mean = c(35, 12, 10)
      ),
      cost = c(2, 1, 2),
      c1 = 2,
      budget = 90,
      N = 400,
      n = c(42, 1, 2, 1)
    ),
    list(
      f = data.frame(share = c(0.7, 0.3), sd = c(0, 1), mean = c(12, 12)),
      cost = c(3, 2),
      c1 = 0.5,
      budget = 300,
      N = Inf,
      n = NULL
    )
  )
  for (x in cases) {
    design <- lapply(c(1 / 1000, 1, 1000), function(s) {
      f <- x$f
      f$unit_cost <- if (s < 1) x$cost / 1000 else x$cost * s
      fit <- suppressWarnings(n_twophase(
        f,
        phase1_cost = if (s < 1) x$c1 / 1000 else x$c1 * s,
        budget = if (s < 1) x$budget / 1000 else x$budget * s,
        N = x$N
      ))
      expect_identical(fit$integer$status, "optimal")
      unname(c(fit$integer$n[["n_phase1"]], fit$integer$detail$.n_issued))
    })
    expect_equal(design[[1]], design[[2]])
    expect_equal(design[[3]], design[[2]])
    if (!is.null(x$n)) {
      expect_equal(design[[2]], x$n)
    }
  }
})

## Enumeration by hand: at n_phase1 = 20 the take-all stratum's pool is
## floor(20 * 0.5 * 0.72) = 7 units at 7 each, screening costs 10, and the
## budget of 60 leaves 1 for a single unit of the other stratum. The expected
## pool of 7.2 would cost 60.4, so only the whole design fits.
test_that("a fixed phase 1 whose whole take-all pool fits the budget is planned", {
  f <- data.frame(
    stratum = c("a", "b"),
    share = c(0.5, 0.5),
    sd = c(2, 5),
    mean = c(35, 12),
    unit_cost = c(1, 7),
    take_all = c(FALSE, TRUE)
  )
  fit <- n_twophase(
    f,
    phase1_cost = 0.5,
    budget = 60,
    n_phase1 = 20,
    resp_rate = 0.72
  )
  expect_identical(fit$continuous_status, "infeasible")
  expect_identical(fit$integer$status, "optimal")
  expect_equal(unname(fit$integer$detail$.n_issued), c(1, 7))
  expect_equal(fit$integer$cost, 60)
  expect_error(
    n_twophase(
      f,
      phase1_cost = 0.5,
      budget = 59.5,
      n_phase1 = 20,
      resp_rate = 0.72
    ),
    "does not reach phase 2"
  )
})

## S8. Refusals, warnings and prints at the edges

## Oracle: enum_tenths(). The first stratum has no variance and costs
## nothing, so its unit is free at every phase-1 size.
test_that("a free stratum without variance gives a plan at every budget", {
  w10 <- c(5, 3, 2)
  S <- c(0, 5, 5)
  m <- c(12, 12, 35)
  mu <- sum(w10 / 10 * m)
  f <- data.frame(share = w10 / 10, sd = S, mean = m, unit_cost = c(0, 1, 3))
  budgets <- 24:60
  for (B in budgets) {
    oracle <- enum_tenths(w10, S, m, c(0, 10, 30), 20, 10 * B)
    fit <- suppressWarnings(n_twophase(f, phase1_cost = 2, budget = B))
    expect_equal(
      (fit$integer$cv * mu)^2,
      oracle$v,
      tolerance = 1e-10,
      info = paste("budget", B)
    )
  }
  expect_true(all(c(26, 27, 52, 54) %in% budgets))
})

## Invariance, as in S7, with a floor on each stratum, which sends the
## continuous design through the bounded solver.
test_that("a floored design does not depend on the unit of cost", {
  f <- data.frame(share = c(0.5, 0.5), sd = c(2, 2), mean = c(12, 12))
  design <- lapply(c(1e-5, 1, 1e5), function(s) {
    f$unit_cost <- if (s < 1) c(2, 1) / 1e5 else c(2, 1) * s
    fit <- n_twophase(
      f,
      phase1_cost = if (s < 1) 2 / 1e5 else 2 * s,
      budget = if (s < 1) 300 / 1e5 else 300 * s,
      N = 100,
      resp_rate = 0.8,
      min_n_stratum = 2
    )
    unname(c(fit$integer$n[["n_phase1"]], fit$integer$detail$.n_issued))
  })
  expect_equal(design[[1]], design[[2]])
  expect_equal(design[[3]], design[[2]])
})

test_that("an unsampled stratum is blamed on the pool or on the budget", {
  f <- data.frame(
    stratum = c("a", "b", "c"),
    share = c(0.5, 0.3, 0.2),
    sd = c(3, 8, 5),
    mean = c(10, 20, 15),
    unit_cost = c(2, 3, 4)
  )
  caught <- function(expr) {
    seen <- character()
    withCallingHandlers(expr, warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    seen
  }
  ## The pool of c is 12 units. After screening, 6 are left of the budget
  ## and one unit each of a, b and c costs 9.
  short <- caught(n_twophase(f, phase1_cost = 1, budget = 66, n_phase1 = 60))
  expect_length(short, 1L)
  expect_match(short, "the budget leaves no phase-2 unit for 'c'")
  ## floor(60 * 0.01) = 0 units in the pool of c.
  f$share <- c(0.6, 0.39, 0.01)
  empty <- caught(n_twophase(f, phase1_cost = 1, budget = 200, n_phase1 = 60))
  expect_length(empty, 1L)
  expect_match(empty, "the phase-1 pool rounds to zero units in 'c'")
})

test_that("a cv out of reach names bounds only when one is set", {
  f <- data.frame(
    stratum = c("a", "b", "c"),
    share = c(0.5, 0.3, 0.2),
    sd = c(3, 8, 5),
    mean = c(10, 20, 15),
    unit_cost = c(2, 3, 4)
  )
  expect_error(
    n_twophase(
      f,
      phase1_cost = 1,
      cv = 0.01,
      n_phase1 = 60,
      n_classified = c(28, 20, 10)
    ),
    "out of reach at this 'n_phase1' at the classified counts",
    fixed = TRUE
  )
  expect_error(
    n_twophase(f, phase1_cost = 1, cv = 0.01, n_phase1 = 60, max_n_stratum = 5),
    "out of reach at this 'n_phase1' under the current stratum bounds",
    fixed = TRUE
  )
  expect_error(
    n_twophase(
      data.frame(share = c(0.2, 0.8), sd = c(1, 1), unit_cost = c(2, 1)),
      phase1_cost = 2,
      cv = 0.12,
      n_phase1 = 8,
      N = 250,
      resp_rate = 0.5,
      eligibility_rate = 0.9,
      between = 4,
      mu = 15
    ),
    "reaches cv = Inf at most",
    fixed = TRUE
  )
})

## By hand: the classified units of phase 1 are n_phase1 * resp_rate *
## eligibility_rate, or the observed counts when they are given.
test_that("a two-phase precision prints the classified units as its net phase 1", {
  f <- data.frame(
    stratum = c("a", "b", "c"),
    share = c(0.5, 0.3, 0.2),
    sd = c(3, 8, 5),
    mean = c(10, 20, 15),
    unit_cost = c(2, 3, 4)
  )
  net_line <- function(fit, ...) {
    p <- prec_twophase(fit, n = fit$integer$detail$.n_issued, ...)
    grep("respondents +", capture.output(print(p)), value = TRUE)
  }
  both <- n_twophase(
    f,
    phase1_cost = 1,
    cv = 0.05,
    N = 2000,
    resp_rate = 0.8,
    eligibility_rate = 0.5
  )
  n1 <- both$integer$n[["n_phase1"]]
  expect_match(
    net_line(both, n_phase1 = n1),
    sprintf("  %.1f in phase 1, ", n1 * 0.8 * 0.5),
    fixed = TRUE
  )
  eligible <- n_twophase(
    f,
    phase1_cost = 1,
    cv = 0.05,
    N = 2000,
    eligibility_rate = 0.5
  )
  n1 <- eligible$integer$n[["n_phase1"]]
  expect_match(
    net_line(eligible, n_phase1 = n1),
    sprintf("  %.1f in phase 1, ", n1 * 0.5),
    fixed = TRUE
  )
  observed <- n_twophase(
    f,
    phase1_cost = 1,
    budget = 200,
    n_phase1 = 60,
    n_classified = c(20, 20, 10)
  )
  expect_match(net_line(observed), "  50 classified in phase 1, ", fixed = TRUE)
})
