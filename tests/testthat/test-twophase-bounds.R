## Floors and ceilings on the phase-2 issue of a two-phase design

## Oracle: every whole (n1, n_a, n_b) of two strata. With N infinite and the
## stratum means giving the between term, the variance of the mean is
## A / n1 + sum((W_h S_h)^2 / n_h), and each pool is floor(W_h n1).
bounded_enum <- function(
  fr,
  c1,
  lo,
  hi,
  budget = NULL,
  cv = NULL,
  n1_fixed = NULL,
  n1_max = 400
) {
  W <- fr$share
  mu <- sum(W * fr$mean)
  A <- sum(W * (fr$mean - mu)^2)
  term <- (W * fr$sd)^2
  n1_seq <- if (!is.null(n1_fixed)) {
    n1_fixed
  } else if (!is.null(budget)) {
    seq_len(floor(budget / c1))
  } else {
    seq_len(n1_max)
  }
  best <- Inf
  for (n1 in n1_seq) {
    cap <- pmin(floor(W * n1 + 1e-9), hi)
    if (any(cap < lo)) {
      next
    }
    grid <- expand.grid(a = seq.int(lo[1], cap[1]), b = seq.int(lo[2], cap[2]))
    cost <- c1 * n1 + fr$unit_cost[1] * grid$a + fr$unit_cost[2] * grid$b
    cv_at <- sqrt(A / n1 + term[1] / grid$a + term[2] / grid$b) / mu
    if (!is.null(budget)) {
      ok <- cost <= budget + 1e-9
      if (any(ok)) best <- min(best, cv_at[ok])
    } else {
      ok <- cv_at <= cv * (1 + 1e-12)
      if (any(ok)) best <- min(best, cost[ok])
    }
  }
  best
}

## B1. Slack bounds change nothing

test_that("bounds that never bind leave the design as it was", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    share = c(0.2, 0.5, 0.3),
    sd = c(15, 8, 20),
    mean = c(60, 40, 75),
    unit_cost = c(4, 2, 6)
  )
  for (args in list(
    list(budget = 4000),
    list(cv = 0.03),
    list(budget = 4000, n_phase1 = 800),
    list(cv = 0.03, n_phase1 = 1200)
  )) {
    u <- do.call(n_twophase, c(list(fr, phase1_cost = 1), args))
    b <- do.call(
      n_twophase,
      c(
        list(fr, phase1_cost = 1, min_n_stratum = 1, max_n_stratum = 1e6),
        args
      )
    )
    expect_equal(b$continuous$n, u$continuous$n, tolerance = 1e-6)
    expect_equal(b$continuous$cv, u$continuous$cv, tolerance = 1e-6)
    expect_equal(b$continuous$cost, u$continuous$cost, tolerance = 1e-5)
    expect_equal(b$n, u$n)
    expect_equal(b$detail$.n_issued, u$detail$.n_issued)
  }
})

## B2. Binding floors and ceilings against enumeration

test_that("binding bounds give the enumerated whole design in every mode", {
  fr <- data.frame(
    stratum = c("rare", "common"),
    share = c(0.25, 0.75),
    sd = c(12, 18),
    mean = c(40, 65),
    unit_cost = c(3, 2)
  )
  lo <- c(15, 5)
  hi <- c(40, 25)
  in_bounds <- function(fit) {
    all(
      fit$detail$.n_issued >= lo & fit$detail$.n_issued <= hi
    ) &&
      all(
        fit$continuous$detail$.n_issued >= lo - 1e-6 &
          fit$continuous$detail$.n_issued <= hi + 1e-6
      )
  }

  fb <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 160,
    min_n_stratum = lo,
    max_n_stratum = hi
  )
  ## The floor of 15 at a share of 0.25 needs n_phase1 >= 60.
  expect_gte(fb$continuous$n[["n_phase1"]], 60 - 1e-6)
  expect_true(in_bounds(fb))
  expect_lte(fb$cost, 160 + 1e-9)
  expect_equal(
    fb$cv,
    bounded_enum(fr, 1, lo, hi, budget = 160),
    tolerance = 1e-10
  )

  fc <- n_twophase(
    fr,
    phase1_cost = 1,
    cv = 0.08,
    min_n_stratum = lo,
    max_n_stratum = hi
  )
  expect_true(in_bounds(fc))
  expect_lte(fc$cv, 0.08 * (1 + 1e-12))
  expect_equal(
    fc$cost,
    bounded_enum(fr, 1, lo, hi, cv = 0.08),
    tolerance = 1e-10
  )

  fb_fix <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 170,
    n_phase1 = 80,
    min_n_stratum = lo,
    max_n_stratum = hi
  )
  expect_identical(fb_fix$n[["n_phase1"]], 80)
  expect_true(in_bounds(fb_fix))
  expect_equal(
    fb_fix$cv,
    bounded_enum(fr, 1, lo, hi, budget = 170, n1_fixed = 80),
    tolerance = 1e-10
  )

  fc_fix <- n_twophase(
    fr,
    phase1_cost = 1,
    cv = 0.08,
    n_phase1 = 80,
    min_n_stratum = lo,
    max_n_stratum = hi
  )
  expect_identical(fc_fix$n[["n_phase1"]], 80)
  expect_true(in_bounds(fc_fix))
  expect_equal(
    fc_fix$cost,
    bounded_enum(fr, 1, lo, hi, cv = 0.08, n1_fixed = 80),
    tolerance = 1e-10
  )

  fc_col <- n_twophase(
    transform(fr, min_n_stratum = lo, max_n_stratum = hi),
    phase1_cost = 1,
    cv = 0.08
  )
  expect_equal(fc_col$detail$.n_issued, fc$detail$.n_issued)
  named <- n_twophase(
    fr,
    phase1_cost = 1,
    cv = 0.08,
    min_n_stratum = c(common = 5, rare = 15),
    max_n_stratum = c(rare = 40, common = 25)
  )
  expect_equal(named$detail$.n_issued, fc$detail$.n_issued)
  back <- n_twophase(prec_twophase(fc_col, solution = "continuous"))
  expect_equal(back$continuous$n, fc_col$continuous$n, tolerance = 1e-5)
  expect_equal(back$detail$.n_issued, fc_col$detail$.n_issued)
  expect_equal(fc$continuous$detail$.lower, lo)
  expect_equal(fc$continuous$detail$.upper, hi)
})

test_that("random bounds give the enumerated whole design", {
  skip_on_cran()
  set.seed(21)
  wrong <- integer()
  checked <- 0L
  for (i in seq_len(40L)) {
    w1 <- sample(c(0.2, 0.35, 0.5), 1L)
    fr <- data.frame(
      stratum = c("a", "b"),
      share = c(w1, 1 - w1),
      sd = sample(c(3, 10, 25), 2L, replace = TRUE),
      mean = sample(c(40, 60, 80), 2L),
      unit_cost = sample(c(1, 2, 5), 2L, replace = TRUE)
    )
    c1 <- sample(c(0.5, 1, 2), 1L)
    lo <- c(1, sample(2:6, 1L))
    hi <- c(sample(3:15, 1L), Inf)
    budget_mode <- i %% 2 == 0
    args <- list(
      fr,
      phase1_cost = c1,
      min_n_stratum = c(NA, lo[2]),
      max_n_stratum = c(hi[1], NA)
    )
    if (budget_mode) {
      args$budget <- sample(40:200, 1L)
      best <- bounded_enum(fr, c1, lo, hi, budget = args$budget)
    } else {
      args$cv <- sample(c(0.06, 0.1), 1L)
      best <- bounded_enum(fr, c1, lo, hi, cv = args$cv, n1_max = 1500)
    }
    fit <- tryCatch(
      suppressWarnings(do.call(n_twophase, args)),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      if (is.finite(best)) {
        wrong <- c(wrong, i)
      }
      next
    }
    o <- fit
    got <- if (budget_mode) o$cv else o$cost
    if (
      !is.finite(best) ||
        abs(got / best - 1) > 1e-9 ||
        any(o$detail$.n_issued < lo | o$detail$.n_issued > hi)
    ) {
      wrong <- c(wrong, i)
    }
    checked <- checked + 1L
  }
  expect_identical(wrong, integer())
  expect_gt(checked, 25L)
})

## B3. Refusals

test_that("conflicting or unreachable bounds are an error", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(0.2, 0.8),
    sd = c(15, 10),
    mean = c(60, 40),
    unit_cost = c(4, 2)
  )
  expect_error(
    n_twophase(
      fr,
      phase1_cost = 1,
      budget = 500,
      min_n_stratum = 30,
      max_n_stratum = 20
    ),
    "'min_n_stratum' exceeds 'max_n_stratum'"
  )
  expect_error(
    n_twophase(
      transform(fr, take_all = c(TRUE, FALSE)),
      phase1_cost = 1,
      budget = 500,
      max_n_stratum = 20
    ),
    "'max_n_stratum' cannot be set on 'take_all'"
  )
  expect_error(
    n_twophase(
      fr,
      phase1_cost = 1,
      budget = 500,
      n_phase1 = 50,
      min_n_stratum = c(15, NA)
    ),
    "'min_n_stratum' exceeds the phase-1 classified pool"
  )
  expect_error(
    n_twophase(
      fr,
      phase1_cost = 1,
      budget = 500,
      N = 50,
      min_n_stratum = c(15, NA)
    ),
    "exceeds what a phase-1 census"
  )
  expect_error(
    n_twophase(fr, phase1_cost = 1, budget = 80, min_n_stratum = c(20, 10)),
    "cannot fund 'min_n_stratum'"
  )
  expect_error(
    n_twophase(fr, phase1_cost = 1, cv = 0.001, max_n_stratum = c(10, 10)),
    "unattainable under 'max_n_stratum'"
  )
  for (bound in c("min_n_stratum", "max_n_stratum")) {
    profile <- do.call(svyplan, stats::setNames(list(5), bound))
    expect_error(
      n_twophase(fr, phase1_cost = 1, budget = 500, plan = profile),
      sprintf("the profile sets '%s'", bound)
    )
    expect_error(
      prec_twophase(transform(fr, nu = 0.5), n_phase1 = 100, plan = profile),
      sprintf("the profile sets '%s'.*prec_twophase", bound)
    )
  }
})

## A bound given in the call overrides the profile's, as every argument
## does, so the profile's other settings still apply.
test_that("an explicit two-phase bound overrides a profile bound", {
  fr <- data.frame(
    stratum = c("a", "b"),
    share = c(0.4, 0.6),
    sd = c(10, 4),
    mean = c(5, 8),
    unit_cost = 2
  )
  profile <- svyplan(min_n_stratum = 20, max_n_stratum = 400, N = 5000)
  direct <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 500,
    N = 5000,
    min_n_stratum = 30
  )
  via <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 500,
    plan = profile,
    min_n_stratum = 30,
    max_n_stratum = NULL
  )
  expect_identical(
    via$detail$.n_issued,
    direct$detail$.n_issued
  )
  expect_identical(via$params$N, 5000)
  expect_error(
    n_twophase(
      fr,
      phase1_cost = 1,
      budget = 500,
      plan = profile,
      min_n_stratum = 30
    ),
    "the profile sets 'max_n_stratum'.*'max_n_stratum = NULL' for none"
  )
  issued <- c(40, 60)
  expect_identical(
    prec_twophase(
      fr,
      n_phase1 = 300,
      n = issued,
      plan = profile,
      min_n_stratum = NULL,
      max_n_stratum = NULL
    )$se,
    prec_twophase(fr, n_phase1 = 300, n = issued, N = 5000)$se
  )
})

## B4. Whole counts at the edge of the expected pools

test_that("a floor at an integer boundary of the pool is met", {
  ## 0.58 * 50 rounds just below 29 in floating point.
  f <- data.frame(share = c(0.58, 0.42), mean = c(80, 40), sd = c(25, 10))
  fit <- n_twophase(
    f,
    phase1_cost = 1,
    n_phase1 = 50,
    N = 50,
    budget = 100,
    min_n_stratum = c(29, NA)
  )
  expect_equal(fit$detail$.n_issued, c(29, 21))
  expect_identical(fit$status, "optimal")
})

test_that("whole counts can fit a budget the expected pools exceed", {
  f <- data.frame(
    share = c(0.36, 0.64),
    mean = c(22, 49),
    sd = c(10, 5),
    unit_cost = 0.5,
    take_all = c(TRUE, FALSE)
  )
  ## Expected take-all pool 0.36 * 21 = 7.56 costs 1.5 * 21 + 0.5 * 7.56 +
  ## 0.5 * 2 = 36.28 over the budget, while the whole pool of 7 costs 36.
  fit <- n_twophase(
    f,
    phase1_cost = 1.5,
    n_phase1 = 21,
    budget = 36,
    min_n_stratum = c(3, 2),
    max_n_stratum = c(NA, 5)
  )
  expect_identical(fit$continuous$status, "infeasible")
  expect_identical(fit$status, "optimal")
  expect_equal(fit$detail$.n_issued, c(7, 2))
  expect_equal(fit$cost, 36)
  expect_equal(unname(fit$n), c(21, 9))
  expect_true(all(is.na(unlist(fit$continuous[c("n", "cost", "cv")]))))
  out <- capture.output(print(fit))
  expect_true(any(grepl(
    "^  continuous +exceeds the budget at expected pool sizes$",
    out
  )))
  out_s <- capture.output(print(summary(fit)))
  expect_true(any(grepl(
    "exceeds the budget at expected pool sizes",
    out_s,
    fixed = TRUE
  )))
})

test_that("the print shows the bounds under their detail names", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(0.4, 0.6),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  fit <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 3000,
    min_n_stratum = c(B = 100)
  )
  out <- capture.output(print(summary(fit)))
  header <- grep("^stratum ", out, value = TRUE)
  expect_true(any(grepl(" lower", header)))
  expect_false(any(grepl(" upper", header)))
  expect_true(any(grepl("^B .* 100$", out)))
  expect_equal(fit$continuous$detail$.lower, c(NA, 100))
  expect_true(all(is.na(fit$continuous$detail$.upper)))
  plain <- n_twophase(fr, phase1_cost = 1, budget = 3000)
  expect_null(plain$continuous$detail$.lower)
  expect_lt(max(nchar(out)), 80L)
})

## B5. The continuous design across the kink of a stratum without variance

## A stratum without variance takes min(1, W n1) units, so its cost bends at
## n1 = 1 / W. Oracle: for each n1, the least phase-2 cost found by a
## one-dimensional search on n_b, n_c following from the variance left, and
## a fine grid over n1 refined by optimize().
test_that("the continuous optimum is exact across the kink of a zero-variance stratum", {
  fr <- data.frame(
    share = c(0.01, 0.49, 0.5),
    sd = c(0, 5, 5),
    mean = c(50, 30, 70),
    unit_cost = c(200, 3, 3)
  )
  fit <- n_twophase(
    fr,
    phase1_cost = 0.1,
    cv = 0.05,
    max_n_stratum = c(NA, 11, NA)
  )
  W <- fr$share
  mu <- sum(W * fr$mean)
  A <- sum(W * (fr$mean - mu)^2)
  t2 <- (W[2] * fr$sd[2])^2
  t3 <- (W[3] * fr$sd[3])^2
  cost_at <- function(n1) {
    room <- (0.05 * mu)^2 - A / n1
    u2 <- min(11, W[2] * n1)
    if (room <= 0 || t2 / u2 >= room) {
      return(Inf)
    }
    inner <- function(n2) {
      n3 <- t3 / (room - t2 / n2)
      if (n3 > W[3] * n1) 1e300 else 3 * n2 + 3 * n3
    }
    best <- optimize(inner, c(t2 / room * (1 + 1e-12), u2), tol = 1e-10)
    0.1 * n1 + 200 * min(1, W[1] * n1) + min(best$objective, inner(u2))
  }
  grid <- exp(seq(log(10), log(5000), length.out = 2000))
  costs <- vapply(grid, cost_at, numeric(1))
  k <- which.min(costs)
  refined <- optimize(
    cost_at,
    grid[c(max(1, k - 1), min(length(grid), k + 1))],
    tol = 1e-10
  )
  expect_equal(
    fit$continuous$cost,
    min(costs[k], refined$objective),
    tolerance = 1e-6
  )
})

## B6. A cv target at the floor the stratum caps allow

## With N infinite and every stratum capped, the variance falls to
## V_inf = sum(W_h^2 S_h^2 / max_h) at a finite phase-1 size and no further.
## A target within the accepted tolerance of that floor once made the
## phase-1 search double its bracket forever. Oracle (closed form): two
## strata of share 1/2, sd 10, cap 100, no between-strata term, so
## V_inf = 2 * 25 / 100 = 0.5 is reached once each pool holds 100 units,
## at n_phase1 = 200.
test_that("a cv target at the floor of the stratum caps is solved", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(0.5, 0.5),
    sd = c(10, 10),
    unit_cost = c(10, 10)
  )
  for (rel in c(-5e-13, 0, 5e-13)) {
    fit <- n_twophase(
      fr,
      phase1_cost = 1,
      cv = sqrt(0.5 / (1 + rel)) / 10,
      mean = 10,
      max_n_stratum = c(100, 100)
    )
    n1 <- fit$continuous$n[["n_phase1"]]
    expect_equal(n1, 200, tolerance = 1e-9)
    expect_equal(fit$continuous$detail$.nu * fit$detail$share * n1, c(100, 100))
    expect_equal(fit$detail$.n_issued, c(100, 100))
  }
  expect_error(
    n_twophase(
      fr,
      phase1_cost = 1,
      cv = sqrt(0.5 / (1 + 1e-9)) / 10,
      mean = 10,
      max_n_stratum = c(100, 100)
    ),
    "unattainable under 'max_n_stratum'"
  )
})

## A bound that never binds leaves the continuous design as it is without
## one. The bounded solver once floored phase 1 at one unit, a floor the
## free solver does not have. Oracle: the same call without the bound.
test_that("a slack stratum ceiling does not change the continuous design", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(0.5, 0.5),
    sd = c(10, 50),
    unit_cost = c(10, 100)
  )
  for (target in list(list(cv = 0.9), list(budget = 30))) {
    free <- suppressWarnings(do.call(
      n_twophase,
      c(list(fr, phase1_cost = 1, mean = 100), target)
    ))
    slack <- suppressWarnings(do.call(
      n_twophase,
      c(
        list(fr, phase1_cost = 1, mean = 100, max_n_stratum = c(1e9, 1e9)),
        target
      )
    ))
    expect_lt(free$continuous$n[["n_phase1"]], 1)
    expect_equal(slack$continuous$n, free$continuous$n, tolerance = 1e-8)
    expect_equal(slack$continuous$cv, free$continuous$cv, tolerance = 1e-8)
  }
})

## A take-all stratum without variance

## Its pool was left out of the strata that need a unit, so phase 1 could
## be sized below one expected unit there. A share of 0.01 gave n_int
## (0, 25), a design prec_twophase() refuses. Oracle: the package's own
## precondition, that every stratum phase 1 reaches has a phase-2 unit.
test_that("a take-all stratum without variance is given a unit", {
  checked <- 0L
  for (share in c(0.001, 0.005, 0.01, 0.05, 0.2)) {
    f <- data.frame(
      stratum = c("A", "B"),
      share = c(share, 1 - share),
      sd = c(0, 20),
      mean = c(100, 50),
      unit_cost = c(10, 20),
      take_all = c(TRUE, FALSE)
    )
    fits <- list(
      cv = n_twophase(f, phase1_cost = 1, cv = 0.08),
      budget = n_twophase(f, phase1_cost = 1, budget = 2500)
    )
    for (mode in names(fits)) {
      op <- fits[[mode]]
      info <- paste(share, mode)
      expect_true(all(op$detail$.n_issued >= 1), info = info)
      expect_no_error(
        prec_twophase(
          fits[[mode]],
          n_phase1 = op$n[["n_phase1"]],
          n = op$detail$.n_issued
        ),
        message = info
      )
      checked <- checked + 1L
    }
  }
  expect_identical(checked, 10L)
})

## A budget at the cost of the floors

## The cost of the floors was accepted up to 1e-9 above the budget, and the
## root search then ran on an interval whose two ends exceed it, with a raw
## uniroot() error. Every budget near that cost gives a design or the
## documented refusal.
test_that("a budget at the cost of the floors gives a design or an error", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(0.5, 0.5),
    sd = c(10, 20),
    mean = c(40, 60),
    unit_cost = c(10, 20),
    take_all = c(TRUE, FALSE)
  )
  outcome <- character(0)
  for (k in -20:20) {
    budget <- 1600 * (1 + k * 1e-10)
    fit <- tryCatch(
      n_twophase(
        f,
        phase1_cost = 1,
        budget = budget,
        min_n_stratum = c(NA, 50)
      ),
      error = function(e) conditionMessage(e)
    )
    if (is.character(fit)) {
      expect_match(fit, "cannot fund 'min_n_stratum'", info = k)
      outcome <- c(outcome, "refused")
    } else {
      expect_lte(fit$cost, budget * (1 + 1e-9))
      outcome <- c(outcome, "design")
    }
  }
  expect_setequal(outcome, c("refused", "design"))
})


## The bound a take_all stratum misses

## A take_all stratum that takes its whole pool but falls below
## min_n_stratum was labeled "take_all".
test_that("a take_all stratum at its pool names the floor it misses", {
  fr <- data.frame(
    stratum = c("a", "b", "c"),
    share = c(0.2, 0.3, 0.5),
    sd = c(10, 20, 30),
    unit_cost = 10,
    take_all = c(TRUE, FALSE, FALSE)
  )
  at_pool <- prec_twophase(
    fr,
    n_phase1 = 200,
    n = c(40, 60, 80),
    min_n_stratum = 50,
    phase1_cost = 1
  )$detail
  expect_identical(at_pool$.bound_source, c("min_n_stratum", NA, NA))
  below_pool <- prec_twophase(
    fr,
    n_phase1 = 200,
    n = c(30, 60, 80),
    min_n_stratum = 50,
    phase1_cost = 1
  )$detail
  expect_identical(below_pool$.bound_source, c("take_all", NA, NA))
  expect_identical(below_pool$.within_bounds, c(FALSE, TRUE, TRUE))
})

## A take-all rate on observed counts

## The rate route rebuilt issue as nu * share * n_phase1, which rounds past
## the pool, so a take_all stratum read as missing its pool from n_phase1
## near 1e7, and from 1e13 the call refused the issue. Oracle (rung 1): at
## the observed yield every stratum issues its whole pool, so the rate route
## equals the count route.
test_that("a take_all rate at the observed yield issues each pool whole", {
  skip_on_cran()
  set.seed(20261209)
  for (mag in 7:14) {
    for (i in 1:5) {
      n1 <- round(10^(mag + runif(1)))
      c1 <- round(n1 * runif(1, 0.3, 0.9))
      counts <- c(c1, max(1, round((n1 - c1) * runif(1, 0, 0.5))))
      fr <- data.frame(
        share = c(0.8, 0.2),
        sd = 1,
        mean = 10,
        take_all = TRUE,
        nu = sum(counts) / n1
      )
      by_rate <- prec_twophase(fr, n_phase1 = n1, n_classified = counts)
      by_count <- prec_twophase(
        fr,
        n_phase1 = n1,
        n_classified = counts,
        n = counts
      )
      info <- paste(n1, counts[1], counts[2])
      expect_identical(by_rate$detail$.n_issued, counts, info = info)
      expect_true(all(by_rate$detail$.within_bounds), info = info)
      expect_identical(by_rate$se, by_count$se, info = info)
    }
  }
  fr$nu <- 1.000001 * sum(counts) / n1
  expect_error(
    prec_twophase(fr, n_phase1 = n1, n_classified = counts),
    "exceeds the observed 'n_classified' pool"
  )
})
