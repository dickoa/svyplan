## Two-phase designs after screening, screening assurance, and scenarios

test_that("observed phase-1 pools control the design and both variance terms", {
  f <- data.frame(
    stratum = c("rare", "common"),
    share = c(.08, .92),
    mean = c(80, 40),
    sd = c(25, 10)
  )
  pool <- c(16, 84)
  args <- list(
    frame = f,
    phase1_cost = 1,
    n_phase1 = 100,
    N = 1000,
    budget = 155,
    min_n_stratum = c(12, NA),
    max_n_stratum = c(14, NA)
  )
  expect_error(do.call(n_twophase, args), "exceeds the phase-1 classified pool")
  fit <- do.call(
    n_twophase,
    c(args, list(n_classified = c(common = 84, rare = 16)))
  )
  expect_equal(fit$detail$.n_issued, c(14, 41))
  expect_equal(fit$detail$share, f$share)
  expect_equal(fit$detail$n_classified, pool)
  expect_equal(fit$continuous$detail$.upper, c(14, NA))

  n2 <- fit$detail$.n_issued
  mu <- sum(f$share * f$mean)
  V1 <- sum(f$share * (f$sd^2 + (f$mean - mu)^2)) * (1 / 100 - 1 / 1000)
  V2 <- sum((pool / sum(pool))^2 * f$sd^2 * (1 / n2 - 1 / pool))
  p <- prec_twophase(fit, n = n2)
  expect_equal(p$variance, c(phase1 = V1, phase2 = V2))
  expect_true(all(p$detail$.within_bounds))
  expect_equal(p$se^2, V1 + V2)
  expect_equal(p$cv, fit$cv)
  expect_equal(n_twophase(p, budget = 155)$detail$.n_issued, n2)
  expect_error(prec_twophase(fit, n = c(17, 38)), "exceeds the observed")

  over <- prec_twophase(fit, n = c(15, 40))
  expect_identical(over$detail$.within_bounds, c(FALSE, TRUE))
  grid <- predict(fit, data.frame(budget = c(155, 160)))
  expect_equal(grid$.n_issued[[1]], n2)
  expect_equal(grid$.n_issued[[2]], c(14, 46))
})

test_that("observed take-all and empty strata use the realized pools", {
  f <- data.frame(
    share = c(.1, .2, .7),
    mean = c(10, 20, 40),
    sd = c(5, 6, 8),
    unit_cost = c(1, 0, 1),
    take_all = c(FALSE, TRUE, FALSE),
    n_classified = c(0, 28, 72)
  )
  fit <- n_twophase(f, phase1_cost = 1, n_phase1 = 100, budget = 140)
  expect_equal(fit$detail$.n_issued, c(0, 28, 40))
  expect_equal(prec_twophase(fit)$detail$.share_phase1, c(0, .28, .72))
  expect_error(
    n_twophase(
      f,
      phase1_cost = 1,
      n_phase1 = 100,
      budget = 140,
      min_n_stratum = 1
    ),
    "exceeds the phase-1 classified pool"
  )
  expect_error(
    n_twophase(f, phase1_cost = 1, budget = 140),
    "requires a fixed whole 'n_phase1'"
  )
})

test_that("screening assurance sizes phase 1 with the requested probability", {
  f <- data.frame(share = c(.08, .92), mean = c(80, 40), sd = c(25, 10))
  fit <- n_twophase(
    f,
    phase1_cost = 1,
    budget = 700,
    min_n_stratum = c(40, NA),
    screening_assurance = .95
  )
  s <- fit$screening
  expect_equal(s$n_phase1_min, 631)
  expect_gte(s$familywise_lower, .95)
  expect_true(s$meets_level)
  expect_error(
    n_twophase(
      f,
      phase1_cost = 1,
      n_phase1 = 500,
      budget = 700,
      min_n_stratum = c(40, NA),
      screening_assurance = .95
    ),
    "cannot meet 'screening_assurance'"
  )

  finite <- n_twophase(
    f,
    phase1_cost = 1,
    N = 600,
    budget = 740,
    min_n_stratum = c(40, 100),
    screening_assurance = .95,
    screening_model = "hypergeometric"
  )$screening
  expect_lt(finite$n_phase1_min, 600)
  expect_gte(finite$familywise_lower, .95)
  expect_equal(length(finite$probability), 2)
})

test_that("respondent assurance checks ceilings and budget separately", {
  f <- data.frame(
    share = c(.5, .5),
    mean = c(50, 60),
    sd = c(10, 12),
    resp_rate = c(.5, 1)
  )
  expect_warning(
    fit <- n_twophase(
      f,
      phase1_cost = 1,
      budget = 300,
      max_n_stratum = c(20, NA),
      assurance = .95
    ),
    "exceeds 'max_n_stratum'"
  )
  expect_false(fit$assured_feasible)
  expect_false(fit$assured_in_budget)
  expect_equal(fit$assured_capacity[1], 20)
})

test_that("prec_twophase() reads an infeasible continuous design and issued counts", {
  f <- data.frame(
    share = c(.36, .64),
    mean = c(22, 49),
    sd = c(10, 5),
    unit_cost = .5,
    take_all = c(TRUE, FALSE)
  )
  fit <- n_twophase(
    f,
    phase1_cost = 1.5,
    n_phase1 = 21,
    budget = 36,
    min_n_stratum = c(3, 2),
    max_n_stratum = c(NA, 5)
  )
  pr <- prec_twophase(fit)
  expect_identical(pr$detail$.within_bounds, c(TRUE, TRUE))
  expect_no_match(capture.output(print(pr))[1], "continuous solution")

  f2 <- data.frame(
    stratum = c("rare", "common"),
    share = c(.08, .92),
    mean = c(80, 40),
    sd = c(25, 10)
  )
  fit2 <- n_twophase(
    f2,
    phase1_cost = 1,
    n_phase1 = 100,
    N = 1000,
    budget = 155,
    n_classified = c(16, 84)
  )
  pr2 <- prec_twophase(fit2, n = fit2$detail$.n_issued)
  expect_no_match(capture.output(print(pr2))[1], "continuous solution")
})

test_that("n_classified errors on totals above N * eligibility_rate and warns on zero variance", {
  f <- data.frame(share = c(.3, .7), mean = c(40, 60), sd = c(10, 15))
  expect_error(
    n_twophase(
      f,
      phase1_cost = 1,
      n_phase1 = 100,
      N = 200,
      eligibility_rate = 0.4,
      budget = 140,
      n_classified = c(30, 60)
    ),
    "eligible population size"
  )
  expect_error(
    prec_twophase(
      f,
      n_phase1 = 100,
      N = 200,
      eligibility_rate = 0.4,
      n_classified = c(30, 60),
      n = c(10, 20)
    ),
    "eligible population size"
  )

  f0 <- data.frame(share = c(.3, .7), mean = c(50, 50), sd = c(0, 0))
  expect_warning(
    fit0 <- n_twophase(
      f0,
      phase1_cost = 1,
      n_phase1 = 100,
      budget = 150,
      n_classified = c(30, 70)
    ),
    "no variability to plan for"
  )
  expect_equal(fit0$detail$.n_issued, c(1, 1))
})

test_that("predict.svyplan_twophase surfaces assurance, clears NA screening, and preserves means across round-trips", {
  f <- data.frame(
    share = c(.3, .7),
    mean = c(40, 80),
    sd = c(10, 15),
    resp_rate = c(.8, .8)
  )
  fit <- n_twophase(f, phase1_cost = 1, budget = 500, assurance = 0.8)
  ga <- suppressWarnings(predict(
    fit,
    data.frame(assurance = c(0.8, 0.9, 0.95))
  ))
  expect_true(all(
    c(
      ".assured_phase1",
      ".assured_phase2",
      ".assured_cost",
      ".assured_feasible",
      ".assured_in_budget"
    ) %in%
      names(ga)
  ))
  expect_true(ga$.assured_phase2[3] > ga$.assured_phase2[1])
  expect_true(ga$.assured_cost[3] > ga$.assured_cost[1])

  # Round-trip through prec_twophase() preserves stratum means for share sweeps
  fit_rt <- n_twophase(
    prec_twophase(fit, solution = "continuous"),
    budget = 500
  )
  p_orig <- predict(fit, data.frame(share = I(list(c(.5, .5)))))
  p_rt <- predict(fit_rt, data.frame(share = I(list(c(.5, .5)))))
  expect_equal(p_rt$.cv, p_orig$.cv, tolerance = 1e-12)
  expect_identical(p_rt$.n_issued[[1]], p_orig$.n_issued[[1]])

  # Screening assurance columns and NA_real_ clearing on hypergeometric fits
  fs <- data.frame(share = c(.08, .92), mean = c(80, 40), sd = c(25, 10))
  fits <- n_twophase(
    fs,
    phase1_cost = 1,
    N = 600,
    budget = 740,
    min_n_stratum = c(40, 100),
    screening_assurance = 0.95,
    screening_model = "hypergeometric"
  )
  gs <- predict(fits, data.frame(screening_assurance = c(0.90, 0.95, NA_real_)))
  expect_true(all(
    c(
      ".screening_phase1_min",
      ".screening_lower",
      ".screening_meets"
    ) %in%
      names(gs)
  ))
  expect_true(gs$.screening_phase1_min[2] > gs$.screening_phase1_min[1])
  expect_true(is.na(gs$.screening_phase1_min[3]))
  expect_true(gs$.n_phase1[3] < gs$.n_phase1[2])
})

test_that("a take-all stratum reports under-issue without explicit bounds", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(.25, .75),
    sd = c(12, 8),
    mean = c(50, 60),
    take_all = c(TRUE, FALSE)
  )
  short <- prec_twophase(f, n_phase1 = 101, n = c(24, 35))
  whole <- prec_twophase(f, n_phase1 = 101, n = c(25, 35))
  fractional <- prec_twophase(f, n_phase1 = 101.5, n = c(25, 35))
  expect_identical(short$detail$.within_bounds, c(FALSE, TRUE))
  expect_identical(whole$detail$.within_bounds, c(TRUE, TRUE))
  expect_identical(fractional$detail$.within_bounds, c(FALSE, TRUE))
})

test_that("two-phase share scenarios derive each population quantity independently", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(.3, .7),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  base <- n_twophase(f, phase1_cost = 1, budget = 500)
  new_share <- c(.5, .5)
  grid <- data.frame(share = I(list(new_share)))
  fixed_mu <- n_twophase(prec_twophase(base, mean = 60), budget = 500)
  fixed_between <- n_twophase(prec_twophase(base), budget = 500, between = 180)

  direct_mu <- n_twophase(
    transform(f, share = new_share),
    phase1_cost = 1,
    budget = 500,
    mean = 60
  )
  direct_between <- n_twophase(
    transform(f, share = new_share),
    phase1_cost = 1,
    budget = 500,
    between = 180
  )
  pm <- predict(fixed_mu, grid)
  pb <- predict(fixed_between, grid)
  expect_identical(pm$.n_issued[[1]], direct_mu$detail$.n_issued)
  expect_equal(pm$.cv, direct_mu$cv)
  expect_identical(pb$.n_issued[[1]], direct_between$detail$.n_issued)
  expect_equal(pb$.cv, direct_between$cv)

  # Older fitted objects only stored the evaluated population quantities.
  older <- base
  older$params$population_inputs <- NULL
  expect_equal(prec_twophase(older)$cv, prec_twophase(base)$cv)
})

## Oracles computed from the distributions directly.

test_that("screening sizes equal the least n from pbinom() and phyper()", {
  f <- data.frame(share = c(0.08, 0.92), mean = c(80, 40), sd = c(25, 10))
  n <- 1:2000
  ## One floored stratum, binomial: the whole 5% goes to it.
  first <- n[which(1 - pbinom(39, n, 0.08) >= 0.95)[1]]
  expect_identical(first, 631L)
  fit <- n_twophase(
    f,
    phase1_cost = 1,
    budget = 700,
    min_n_stratum = c(40, NA),
    screening_assurance = 0.95
  )
  expect_equal(fit$screening$n_phase1_min, first)
  expect_equal(
    unname(fit$screening$probability),
    1 - pbinom(39, fit$n[["n_phase1"]], 0.08)
  )

  ## Two floored strata, hypergeometric at N = 600: 2.5% each.
  m <- 1:600
  short <- pmax(
    phyper(39, 48, 552, m),
    phyper(99, 552, 48, m)
  )
  first_h <- m[which(short <= 0.025)[1]]
  hyper <- n_twophase(
    f,
    phase1_cost = 1,
    N = 600,
    budget = 740,
    min_n_stratum = c(40, 100),
    screening_assurance = 0.95,
    screening_model = "hypergeometric"
  )$screening
  expect_equal(hyper$n_phase1_min, first_h)
  expect_lt(first_h, first)
})

## The frame share is an expected share, so phase 1 may find more units in a
## stratum than N * share. Only the total is bounded, by N * eligibility_rate.
test_that("observed counts may exceed a stratum's expected share", {
  f <- data.frame(
    stratum = c("rare", "common"),
    share = c(0.08, 0.92),
    mean = c(80, 40),
    sd = c(25, 10)
  )
  fit <- n_twophase(
    f,
    phase1_cost = 1,
    n_phase1 = 100,
    N = 1000,
    budget = 155,
    n_classified = c(90, 10)
  )
  expect_equal(fit$detail$n_classified, c(90, 10))
  expect_equal(fit$continuous$detail$.share_phase1, c(0.9, 0.1))
  expect_true(all(fit$detail$.n_issued <= c(90, 10)))
  assessed <- prec_twophase(
    f,
    n_phase1 = 100,
    N = 1000,
    n_classified = c(90, 10),
    n = c(20, 5)
  )
  expect_true(is.finite(assessed$se))
  expect_error(
    n_twophase(
      f,
      phase1_cost = 1,
      n_phase1 = 100,
      N = 1000,
      eligibility_rate = 0.09,
      budget = 155,
      n_classified = c(85, 6)
    ),
    "'n_classified' total exceeds the eligible population size"
  )
})

## The eligible population is a whole count, so a census of it passes and
## one unit more is refused, at a size where a relative tolerance spans units.
test_that("the classified total is held to the whole eligible population", {
  f <- data.frame(
    stratum = c("a", "b"),
    share = c(0.5, 0.5),
    mean = c(1, 2),
    sd = 1
  )
  assess <- function(total) {
    prec_twophase(
      f,
      n_phase1 = 4e12,
      N = 4e12,
      eligibility_rate = 0.5,
      n_classified = c(total - 1e12, 1e12),
      n = c(100, 100)
    )
  }
  expect_equal(assess(2e12)$variance[["phase1"]], 0)
  expect_error(
    assess(2e12 + 1),
    "'n_classified' total exceeds the eligible population size"
  )
  ## At 4e15 a relative allowance of a few eps exceeds one unit.
  for (total in c(2e15, 2e15 + 1)) {
    counts <- c(total - 1e15, 1e15)
    routes <- list(
      function() {
        prec_twophase(
          f,
          n_phase1 = total,
          N = 4e15,
          eligibility_rate = 0.5,
          n_classified = counts,
          n = c(100, 100)
        )
      },
      function() {
        n_twophase(
          f,
          phase1_cost = 1,
          n_phase1 = total,
          N = 4e15,
          eligibility_rate = 0.5,
          n_classified = counts,
          cv = 0.05
        )
      }
    )
    for (route in routes) {
      if (total == 2e15) {
        expect_no_error(route())
      } else {
        expect_error(
          route(),
          "'n_classified' total exceeds the eligible population size"
        )
      }
    }
  }
  ## 1000 * 0.3 is 300 in floating point only after rounding.
  expect_no_error(prec_twophase(
    f,
    n_phase1 = 1000,
    N = 1000,
    eligibility_rate = 0.3,
    n_classified = c(150, 150),
    n = c(10, 10)
  ))
})

## A rate taken as k / N gives back less than k when multiplied by N
## (2.4e-7 short at N = 2.2e9), so every count rebuilt from it must hold k.
test_that("a rate given as a count over N gives that exact count", {
  N <- 2.2e9
  k <- 1760000054
  f <- data.frame(stratum = c("a", "b"), share = 0.5, mean = c(1, 2), sd = 1)
  for (extra in 0:1) {
    counts <- c(k / 2, k / 2 + extra)
    routes <- list(
      function() {
        prec_twophase(
          f,
          n_phase1 = sum(counts),
          N = N,
          eligibility_rate = k / N,
          n_classified = counts,
          n = c(100, 100)
        )
      },
      function() {
        n_twophase(
          f,
          phase1_cost = 1,
          n_phase1 = sum(counts),
          N = N,
          eligibility_rate = k / N,
          n_classified = counts,
          cv = 0.05
        )
      }
    )
    for (route in routes) {
      if (extra == 0) {
        expect_no_error(route())
      } else {
        expect_error(
          route(),
          "'n_classified' total exceeds the eligible population size"
        )
      }
    }
  }
  census <- n_twophase(
    data.frame(stratum = "a", share = 1, mean = 1, sd = 1),
    phase1_cost = 1,
    N = N,
    eligibility_rate = k / N,
    min_n_stratum = k,
    budget = 1e10
  )
  expect_identical(census$n[["n_phase1"]], N)

  pairs <- list(
    c(N, k),
    c(4e15, 2e15),
    c(1000, 300),
    c(141589542, 66608964),
    c(987654321, 123456789),
    c(2^40 + 3, 2^39 + 7)
  )
  for (p in pairs) {
    expect_identical(svyplan:::.twophase_pool(p[1], p[2] / p[1]), p[2])
    expect_identical(
      svyplan:::.twophase_pool(p[1] - 1, p[2] / p[1]) < p[2],
      TRUE
    )
    expect_identical(svyplan:::.twophase_phase1_min(p[2], p[2] / p[1]), p[1])
  }
})

## Shares taken as exact counts over N give the counts back only to a few
## rounding steps, which exceeds 1e-8 once counts reach about 1e8.
test_that("hypergeometric screening accepts shares built from whole counts", {
  N <- 141589542
  a <- 66608964
  f <- data.frame(
    stratum = c("a", "b"),
    share = c(a, N - a) / N,
    mean = c(1, 2),
    sd = 1
  )
  screening <- n_twophase(
    f,
    phase1_cost = 1,
    N = N,
    budget = 5000,
    min_n_stratum = c(40, 40),
    screening_assurance = .95,
    screening_model = "hypergeometric"
  )$screening
  expect_gte(screening$familywise_lower, .95)
  f$share <- c(a + 0.5, N - a - 0.5) / N
  expect_error(
    n_twophase(
      f,
      phase1_cost = 1,
      N = N,
      budget = 5000,
      min_n_stratum = c(40, 40),
      screening_assurance = .95,
      screening_model = "hypergeometric"
    ),
    "whole stratum counts"
  )
})

## Counts are often taken with table(), whose class must not reach the
## result. A factor keeps a class phase 1 never met as a zero.
test_that("counts given as a table equal the same counts as a vector", {
  f <- data.frame(
    stratum = c("a", "b", "c"),
    share = c(0.3, 0.5, 0.2),
    sd = c(5, 2, 4),
    unit_cost = 4
  )
  seen <- c(rep("b", 250), rep("a", 150), rep("c", 100))
  plain <- n_twophase(
    f,
    phase1_cost = 1,
    n_phase1 = 500,
    budget = 1500,
    n_classified = c(150, 250, 100)
  )
  for (counts in list(table(seen), table(factor(seen, levels = f$stratum)))) {
    fit <- n_twophase(
      f,
      phase1_cost = 1,
      n_phase1 = 500,
      budget = 1500,
      n_classified = counts
    )
    expect_identical(
      names(fit$continuous$detail),
      names(plain$continuous$detail)
    )
    expect_identical(fit$continuous$detail, plain$continuous$detail)
    expect_identical(
      prec_twophase(fit, n = table(rep(c("c", "a", "b"), c(10, 20, 30))))$se,
      prec_twophase(fit, n = c(20, 30, 10))$se
    )
  }
})

## A two-way table has as many cells as four strata but no stratum names,
## so its cells must not be read in frame row order.
test_that("a multiway table or a matrix as per-stratum values is an error", {
  f <- data.frame(
    stratum = c("a", "b", "c", "d"),
    share = 0.25,
    mean = c(10, 20, 30, 40),
    sd = 3
  )
  fa <- data.frame(
    stratum = c("a", "b", "c", "d"),
    N = c(500, 600, 700, 800),
    sd = c(3, 4, 5, 6)
  )
  two_way <- table(
    rep(c("x", "y", "x", "y"), c(10, 20, 30, 40)),
    rep(c("p", "p", "q", "q"), c(10, 20, 30, 40))
  )
  for (v in list(two_way, matrix(c(10, 20, 30, 40), 2))) {
    expect_error(
      n_twophase(
        f,
        phase1_cost = 1,
        n_phase1 = 100,
        n_classified = v,
        cv = 0.1
      ),
      "'n_classified' must be a vector or a one-way table"
    )
    expect_error(
      n_twophase(
        f,
        phase1_cost = 1,
        n_phase1 = 400,
        min_n_stratum = v,
        cv = 0.1
      ),
      "'min_n_stratum' must be a vector or a one-way table"
    )
    expect_error(
      prec_twophase(f, phase1_cost = 1, n_phase1 = 400, n = v),
      "'n' must be a vector or a one-way table"
    )
    expect_error(
      prec_alloc(fa, n = v),
      "'n' must be a vector or a one-way table"
    )
    expect_error(
      n_alloc(fa, n = 200, min_n_stratum = v),
      "'min_n_stratum' must be a vector or a one-way table"
    )
    expect_error(
      n_alloc(fa, n = 80, max_n_stratum = v),
      "'max_n_stratum' must be a vector or a one-way table"
    )
  }
  one_way <- table(rep(c("d", "c", "b", "a"), c(40, 30, 20, 10)))
  expect_identical(
    prec_alloc(fa, n = one_way)$se,
    prec_alloc(fa, n = c(10, 20, 30, 40))$se
  )
})

## Shares normalized from exact counts do not give the counts back in
## floating point, so a census of those counts must still pass.
test_that("a census classified from exact counts is accepted", {
  cnt <- c(173721231, 92846367, 71135067)
  f <- data.frame(
    stratum = c("a", "b", "c"),
    share = cnt / sum(cnt),
    mean = c(1, 2, 3),
    sd = 1
  )
  fit <- prec_twophase(
    f,
    n_phase1 = sum(cnt),
    N = sum(cnt),
    n_classified = cnt,
    n = c(100, 100, 100)
  )
  expect_equal(fit$variance[["phase1"]], 0)
  ## With phase 1 a census, only the within-stratum term remains, less its
  ## correction for the units classified.
  W <- cnt / sum(cnt)
  expect_equal(fit$se^2, sum(W^2 / 100) - 1 / sum(cnt), tolerance = 1e-12)
})

## The single-phase comparator reads the population

## Given n_classified, the strata shares of the spec became the classified
## shares, and the single-phase comparator, which draws from the
## population, read them too. Its unit cost fell from 55 to 19 and its n
## rose from 90.9 to 263.2 only because the phase-1 counts were given.
## With the population shares (0.5, 0.5) and costs (10, 100) the unit
## cost is 55, so a budget of 5000 buys 5000 / 55 units.
test_that("n_classified does not change the single-phase comparator", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(0.5, 0.5),
    sd = c(10, 50),
    unit_cost = c(10, 100)
  )
  base <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 5000,
    mean = 100,
    n_phase1 = 100
  )
  cls <- n_twophase(
    fr,
    phase1_cost = 1,
    budget = 5000,
    mean = 100,
    n_phase1 = 100,
    n_classified = c(90, 10)
  )
  expect_equal(cls$single_phase$continuous$n, 5000 / 55)
  expect_identical(cls$single_phase, base$single_phase)
  k <- c("n", "cv", "cost", "continuous")
  cv_base <- n_twophase(
    fr,
    phase1_cost = 1,
    cv = 0.05,
    mean = 100,
    n_phase1 = 400
  )
  cv_cls <- n_twophase(
    fr,
    phase1_cost = 1,
    cv = 0.05,
    mean = 100,
    n_phase1 = 400,
    n_classified = c(300, 100)
  )
  expect_identical(cv_cls$single_phase[k], cv_base$single_phase[k])
})

## A rate that issues more than the observed pool

## Counts above n_classified were refused, but a rate was compared with the
## classified fraction within sqrt(eps), which spans whole units on a large
## pool. nu = 0.50000001 on a pool of 5e7 issued one unit above it. Oracle:
## the count route, which refuses an issue above the pool exactly.
test_that("a rate and a count agree on the observed pool", {
  frame <- data.frame(share = 1, sd = 1, mean = 10)
  issued <- function(n, pool, rate) {
    n1 <- 2 * pool
    fit <- tryCatch(
      if (rate) {
        prec_twophase(
          transform(frame, nu = n / n1),
          n_phase1 = n1,
          n_classified = pool
        )
      } else {
        prec_twophase(frame, n = n, n_phase1 = n1, n_classified = pool)
      },
      error = function(e) NULL
    )
    if (is.null(fit)) NA_real_ else fit$detail$.n_issued
  }
  for (pool in 10^(3:12)) {
    for (d in -1:1) {
      by_count <- issued(pool + d, pool, FALSE)
      by_rate <- issued(pool + d, pool, TRUE)
      info <- paste(pool, d)
      expect_identical(is.na(by_rate), d > 0, info = info)
      expect_identical(is.na(by_count), d > 0, info = info)
      if (d <= 0) expect_equal(by_rate, by_count, info = info)
    }
  }

  set.seed(7)
  frame2 <- data.frame(share = c(0.5, 0.5), sd = 1, mean = 10)
  checked <- 0L
  for (i in seq_len(200)) {
    n1 <- round(10^runif(1, 2, 12))
    cls <- c(
      max(2, round(n1 * runif(1, 0.05, 0.95))),
      max(1, round(n1 * runif(1, 0.01, 0.04)))
    )
    W <- cls / sum(cls)
    for (d in 0:1) {
      nu <- c((cls[1] + d) / (W[1] * n1), 0.5 * cls[2] / (W[2] * n1))
      fit <- tryCatch(
        prec_twophase(
          transform(frame2, nu = nu),
          n_phase1 = n1,
          n_classified = cls
        ),
        error = function(e) conditionMessage(e)
      )
      if (d == 0) {
        expect_false(is.character(fit), info = paste(n1, cls[1]))
      } else {
        expect_identical(
          fit,
          "phase-2 issue exceeds the observed 'n_classified' pool"
        )
      }
      checked <- checked + 1L
    }
  }
  expect_identical(checked, 400L)
})

## A floor equal to the eligible pool of a census

## Both floor prechecks allowed an absolute 1e-8, below the rounding of
## N * (k / N) once N passes 1e9. At N = 2.2e9 the fixed-phase-1 route
## refused an exact floor of k units, and at 1e9 the free route did. Oracle
## (rung 2): the eligible pool k is the capacity of a census, so a floor of k
## is met and a floor of k + 1 is not, on both routes.
test_that("a census meets a floor of exactly its eligible pool", {
  frame <- data.frame(share = 1, sd = 10, mean = 50)
  at_floor <- function(N, eligible, floor, n_phase1 = NULL) {
    tryCatch(
      {
        n_twophase(
          frame,
          N = N,
          eligibility_rate = eligible / N,
          n_phase1 = n_phase1,
          min_n_stratum = floor,
          phase1_cost = 1,
          budget = 3 * N
        )
        "met"
      },
      error = function(e) "refused"
    )
  }
  expect_identical(at_floor(2.2e9, 1760000054, 1760000054, 2.2e9), "met")
  expect_identical(at_floor(1e9, 800000019, 800000019), "met")
  set.seed(3)
  checked <- 0L
  for (i in seq_len(200)) {
    N <- round(10^runif(1, 2, 12))
    k <- max(1, round(N * runif(1, 0.3, 0.95)))
    for (n_phase1 in list(NULL, N)) {
      info <- paste(N, k, is.null(n_phase1))
      expect_identical(at_floor(N, k, k, n_phase1), "met", info = info)
      expect_identical(at_floor(N, k, k + 1, n_phase1), "refused", info = info)
      checked <- checked + 1L
    }
  }
  expect_identical(checked, 400L)
})

## The stratum counts of hypergeometric screening

## Only the strata with a floor were checked for whole counts, and nothing
## checked that the counts make up N. Shares of (20, 40.5, 40.5) / 101 with a
## floor on the first stratum were screened, and so were two halves of
## 1e15 + 1, which round to 1e15. Halves that round one up and one down kept
## the total, and passed near 1e15 where the window spanned 0.89 units.
## Oracle (rung 2): a partition built from known whole counts is accepted up
## to 2^40, and one with a fractional count or a total other than N is
## refused.
test_that("hypergeometric screening reads a whole partition of N", {
  screen <- function(counts, N, floors, n_phase1 = NULL) {
    n_twophase(
      data.frame(share = counts / N, sd = 2, mean = 10),
      N = N,
      phase1_cost = 1,
      budget = 1e6,
      n_phase1 = n_phase1,
      min_n_stratum = floors,
      screening_assurance = 0.8,
      screening_model = "hypergeometric"
    )
  }
  partition <- "requires a finite whole 'N', whole stratum counts"
  expect_error(screen(c(20, 40.5, 40.5), 101, c(1, NA, NA)), partition)
  expect_error(screen(c(20.5, 40, 40.5), 101, c(1, NA, NA)), partition)
  expect_error(screen(c(20, 40.4, 40.6), 101, c(1, NA, NA)), partition)
  N <- 1e12
  halves <- c(N / 2 + 0.5, N / 2 - 0.5)
  expect_identical(sum(round(halves)), N)
  expect_error(screen(halves, N, c(1, 1), n_phase1 = 20), partition)
  expect_error(screen(rev(halves), N, c(1, 1), n_phase1 = 20), partition)
  range <- "at most 2\\^40"
  N <- 1e15 + 1
  expect_error(screen(rep(N / 2, 2), N, c(1, 1), n_phase1 = 20), range)
  expect_error(screen(c(2^52, 2^52), 2^53, c(1, 1)), range)
  expect_error(screen(c(2^39, 2^39 + 1), 2^40 + 1, c(1, 1)), range)
  fit <- screen(c(2^39 - 7, 2^39 + 7), 2^40, c(1, 1), n_phase1 = 20)
  expect_true(fit$screening$meets_level)

  set.seed(11)
  checked <- 0L
  for (i in seq_len(100)) {
    N <- round(10^runif(1, 2, 12))
    H <- sample(2:5, 1)
    counts <- diff(c(0, round(sort(runif(H - 1, 1, N - 1))), N))
    fit <- screen(counts, N, c(1, rep(NA, H - 1)))
    expect_true(fit$screening$meets_level, info = N)
    checked <- checked + 1L
  }
  expect_identical(checked, 100L)
})

## Observed counts at 2^53

## Above 2^53 a sum of counts can round down onto n_phase1, so c(2^53, 1)
## passed as at most n_phase1 = 2^53. Below that limit sums of whole counts
## are exact, and the limit check is exact too.
test_that("observed counts from 2^53 are an error", {
  frame <- data.frame(share = c(0.5, 0.5), sd = 2, mean = c(10, 20))
  below <- "must be below 2\\^53"
  expect_error(
    prec_twophase(
      frame,
      n_phase1 = 2^53,
      n_classified = c(2^53, 1),
      n = c(1, 1)
    ),
    below
  )
  expect_error(
    prec_twophase(frame, n_phase1 = 2^53, n_classified = c(5, 1), n = c(1, 1)),
    below
  )
  fit <- prec_twophase(
    frame,
    n_phase1 = 2^53 - 1,
    n_classified = c(2^53 - 2, 1),
    n = c(1, 1)
  )
  expect_identical(fit$detail$n_classified, c(2^53 - 2, 1))
  expect_error(
    prec_twophase(
      frame,
      n_phase1 = 2^53 - 1,
      n_classified = c(2^53 - 1, 1),
      n = c(1, 1)
    ),
    "must sum to a positive count at most 'n_phase1'"
  )
})

## A finite N past 2^53 with observed counts

## At N = 1e16 the rates of k and k + 1 eligible units are one number, so
## k + 1 counts passed the eligible total k / N. Below 2^53 the rate check
## is exact.
test_that("a finite N from 2^53 with observed counts is an error", {
  frame <- data.frame(share = 1, sd = 1, mean = 10)
  k <- 8000000000000001
  past <- "finite 'N' with 'n_classified' must be below 2\\^53"
  expect_error(
    prec_twophase(
      frame,
      N = 1e16,
      eligibility_rate = k / 1e16,
      n_phase1 = k + 1,
      n_classified = k + 1,
      n = 10
    ),
    past
  )
  expect_error(
    n_twophase(
      frame,
      N = 2^53,
      n_phase1 = 100,
      n_classified = 90,
      phase1_cost = 1,
      budget = 1000
    ),
    past
  )
  N <- 2^53 - 1
  k <- 2^52
  fit <- prec_twophase(
    frame,
    N = N,
    eligibility_rate = k / N,
    n_phase1 = k,
    n_classified = k,
    n = 10
  )
  expect_identical(fit$detail$n_classified, k)
  expect_error(
    prec_twophase(
      frame,
      N = N,
      eligibility_rate = k / N,
      n_phase1 = k + 1,
      n_classified = k + 1,
      n = 10
    ),
    "exceeds the eligible population size"
  )
})

test_that("$variance reports the two phases of a screened pool", {
  share <- c(0.3, 0.7)
  sd <- c(1, 2)
  mean <- c(2, 5)
  pool <- c(30, 70)
  fit <- n_twophase(
    data.frame(share = share, sd = sd, mean = mean),
    n_phase1 = 100,
    n_classified = pool,
    phase1_cost = 1,
    cv = 0.1
  )
  n <- fit$detail$.n_issued
  # The classified shares equal the population shares here.
  within <- sum(share^2 * sd^2 * (1 / n - 1 / pool))
  total <- sum(share * sd^2) + sum(share * (mean - sum(share * mean))^2)
  expect_named(fit$variance, c("phase1", "phase2"))
  expect_equal(fit$variance[["phase1"]], total / 100)
  expect_equal(fit$variance[["phase2"]], within)
})
