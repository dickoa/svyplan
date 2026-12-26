test_that("n_mean MOE mode", {
  result <- n_mean(var = 100, moe = 2)
  z <- qnorm(0.975)
  expected <- z^2 * 100 / (4 + z^2 * 100 / Inf)
  expect_equal(result$continuous$n, expected, tolerance = 1e-6)
  expect_s3_class(result, "svyplan_n")
  expect_equal(result$type, "mean")
})

test_that("n_mean CV mode", {
  result <- n_mean(var = 100, mean = 50, cv = 0.05)
  CVpop <- sqrt(100) / 50 # 0.2
  expected <- CVpop^2 / (0.05^2 + CVpop^2 / Inf)
  expect_equal(result$continuous$n, expected, tolerance = 1e-6)
})

test_that("n_mean MOE with FPC", {
  result <- n_mean(var = 100, moe = 2, N = 5000)
  z <- qnorm(0.975)
  expected <- z^2 * 100 / (4 + z^2 * 100 / 5000)
  expect_equal(result$continuous$n, expected, tolerance = 1e-6)
})

test_that("n_mean CV with FPC", {
  result <- n_mean(var = 100, mean = 50, cv = 0.05, N = 5000)
  CVpop <- sqrt(100) / 50
  expected <- CVpop^2 / (0.05^2 + CVpop^2 / 5000)
  expect_equal(result$continuous$n, expected, tolerance = 1e-6)
})

test_that("n_mean deff multiplier works", {
  base <- n_mean(var = 100, moe = 2)
  with_deff <- n_mean(var = 100, moe = 2, deff = 1.5)
  expect_equal(
    with_deff$continuous$n,
    base$continuous$n * 1.5,
    tolerance = 1e-6
  )
})

test_that("n_mean returns correct S3 class", {
  result <- n_mean(var = 100, moe = 2)
  expect_true(inherits(result, "svyplan_n"))
  expect_equal(as.integer(result), ceiling(result$continuous$n))
  expect_equal(as.double(result), result$n)
})

test_that("n_mean validates inputs", {
  expect_error(n_mean(var = -1, moe = 2), "positive")
  expect_error(n_mean(var = 100), "specify exactly one")
  expect_error(n_mean(var = 100, moe = 2, cv = 0.05), "specify exactly one")
  expect_error(n_mean(var = 100, cv = 0.05), "'mean' is required")
  expect_s3_class(n_mean(var = 100, moe = 2, deff = 0.5), "svyplan_n")
  expect_error(n_mean(var = 100, moe = 2, deff = 0), "must be positive")
  expect_error(n_mean(var = 100, moe = 2, deff = -1), "must be positive")
})

test_that("svyplan_n has se/moe/cv fields for mean", {
  res <- n_mean(var = 100, moe = 2, mean = 50)
  expect_true(is.numeric(res$continuous$se))
  expect_true(res$continuous$se > 0)
  expect_true(res$continuous$moe > 0)
  expect_true(res$continuous$cv > 0)
})

test_that("mean moe round-trip: moe from n matches target", {
  res <- n_mean(var = 100, moe = 2)
  expect_equal(res$continuous$moe, 2, tolerance = 1e-6)
})

test_that("mean moe round-trip with finite N", {
  res <- n_mean(var = 100, moe = 2, N = 5000)
  expect_equal(res$continuous$moe, 2, tolerance = 1e-6)
})

test_that("mean cv is NA when mean not provided", {
  res <- n_mean(var = 100, moe = 2)
  expect_true(is.na(res$continuous$cv))
})

test_that("n_mean requires N above 1", {
  expect_error(n_mean(var = 100, moe = 2, N = 1), "greater than 1")
})

test_that("deff multiplies the SRS variance at the actual net n (finite N)", {
  z <- qnorm(0.975)
  for (deff in c(0.8, 2)) {
    got <- n_mean(var = 100, moe = 2, N = 500, deff = deff)$continuous$n
    expected <- z^2 * deff * 100 / (2^2 + z^2 * deff * 100 / 500)
    expect_equal(got, expected, tolerance = 1e-10)
    pm <- prec_mean(var = 100, n = got, N = 500, deff = deff)
    expect_equal(pm$moe, 2, tolerance = 1e-8)
  }
})

test_that("a CV target is planned on the magnitude of the mean", {
  # the formula uses mu^2, so the sign cannot matter
  expect_equal(
    n_mean(sd = 10, mean = -20, cv = 0.1)$continuous$n,
    n_mean(sd = 10, mean = 20, cv = 0.1)$continuous$n
  )
  expect_equal(
    prec_mean(sd = 10, mean = -20, n = 100)$cv,
    prec_mean(sd = 10, mean = 20, n = 100)$cv
  )
  expect_gt(prec_mean(sd = 10, mean = -20, n = 100)$cv, 0)

  # zero is the value with no relative scale
  expect_error(
    n_mean(sd = 10, mean = 0, cv = 0.1),
    "'cv' is undefined at 'mean' = 0"
  )
  expect_true(is.na(prec_mean(sd = 10, mean = 0, n = 100)$cv))

  # and the frame paths agree with the scalar ones
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(100, 100),
    sd = c(1, 2),
    mean = c(-10, -20)
  )
  flipped <- transform(frame, mean = c(10, 20))
  expect_equal(
    n_alloc(frame, n = 100, alloc = "neyman")$continuous$cv,
    n_alloc(flipped, n = 100, alloc = "neyman")$continuous$cv
  )

  two_phase <- data.frame(
    stratum = c("A", "B"),
    share = c(0.6, 0.4),
    sd = c(10, 20),
    mean = c(-50, -70),
    unit_cost = 1
  )
  expect_equal(
    n_twophase(two_phase, phase1_cost = 1, budget = 5000)$continuous$cv,
    n_twophase(
      transform(two_phase, mean = c(50, 70)),
      phase1_cost = 1,
      budget = 5000
    )$continuous$cv
  )
})

test_that("a tiny target gives the census rather than a size that misses it", {
  for (t in 10^seq(-6, -10, by = -0.25)) {
    n <- suppressWarnings(n_mean(
      var = 4,
      moe = t,
      N = 1000,
      deff = 2
    ))$continuous$n
    got <- suppressWarnings(prec_mean(var = 4, n = n, N = 1000, deff = 2))$moe
    expect_lte(got, t * (1 + 1e-8), label = t)
  }
  fit <- n_mean(var = 4, moe = 1e-3, N = 1000, deff = 2)
  expect_lt(fit$continuous$n, 1000)
  expect_equal(
    prec_mean(var = 4, n = fit$continuous$n, N = 1000, deff = 2)$moe,
    1e-3,
    tolerance = 1e-8
  )
})

## A zero mean serves an absolute target

test_that("a zero mean is accepted with an absolute target, its relative measures NA", {
  # Closed form: the size and se do not involve the mean at all.
  plain <- n_mean(var = 4, moe = 1)
  zero <- n_mean(var = 4, mean = 0, moe = 1)
  expect_equal(zero$continuous$n, plain$continuous$n)
  expect_true(is.na(zero$continuous$cv))
  expect_true(is.na(zero$continuous$rmoe))
  p <- prec_mean(var = 4, mean = 0, n = 100)
  expect_equal(p$se, sqrt(4 / 100))
  expect_true(is.na(p$cv))
  expect_true(is.na(p$rmoe))
  expect_true(is.na(prec_mean(zero)$cv))
  expect_error(
    n_mean(var = 4, mean = 0, cv = 0.1),
    "'cv' is undefined at 'mean' = 0"
  )
  expect_error(
    n_mean(var = 4, mean = 0, rmoe = 0.1),
    "'rmoe' is undefined at 'mean' = 0"
  )
})

test_that("pooled and change results give NA, not Inf, at a zero level", {
  checked <- character(0)
  for (case in list(
    list("pooled", prec_pooled(var = 4, n = 100, occasions = 2, mean = 0)),
    list("pooled_n", n_pooled(var = 4, moe = 1, occasions = 2, mean = 0)),
    list("change", prec_change(var = 4, n = 100, change = 0))
  )) {
    expect_true(is.na(case[[2]]$cv), info = case[[1]])
    expect_true(is.na(case[[2]]$rmoe), info = case[[1]])
    checked <- c(checked, case[[1]])
  }
  expect_setequal(checked, c("pooled", "pooled_n", "change"))
})

test_that("n_multi accepts a zero mean on a moe row and not on a cv row", {
  m <- n_multi(data.frame(name = c("a", "b"), var = 4, mean = c(0, 5), moe = 1))
  expect_equal(m$continuous$detail$.n[1], n_mean(var = 4, moe = 1)$continuous$n)
  expect_true(is.na(m$continuous$detail$.cv[1]))
  expect_error(
    n_multi(data.frame(var = 4, mean = 0, cv = 0.1)),
    "must be non-zero on a row with a 'cv' target"
  )
  expect_error(
    n_cluster(
      data.frame(var = 4, mean = 0, moe = 1, icc_1 = 0.05),
      stage_cost = c(500, 50)
    ),
    "multistage mode"
  )
})

## A total with ineligible units

# Rung 2. The variance of the expansion total of a simple random sample is
# known from the population, where the ineligible units count as 0.
test_that("the inputs given for a total with ineligible units are exact", {
  N <- 5000
  for (P in c(0.9, 0.6, 0.2)) {
    set.seed(9)
    y <- 10 + 5 * as.vector(scale(rnorm(N * P)))
    all_units <- c(y, rep(0, N * (1 - P)))
    exact <- sqrt((1 / 500 - 1 / N) * var(all_units)) / mean(all_units)
    inputs <- list(var = P * 25 + P * (1 - P) * 100, mean = P * 10, N = N)
    planned <- do.call(prec_mean, c(inputs, n = 500))$cv
    expect_equal(planned, exact, tolerance = 1e-3)
    size <- do.call(n_mean, c(inputs, cv = exact))$continuous$n
    expect_equal(size, 500, tolerance = 2e-3)
    of_mean <- prec_mean(25, n = 500, mean = 10, N = N, eligibility_rate = P)$cv
    expect_gt(exact, 1.1 * of_mean)
  }
})
