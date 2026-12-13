## Solved sizes past 2^53

## Sizing functions returned any size, 3.8e16 from n_mean() and 2^56 from
## power_did(). Past 2^53 a whole size has no meaning, since n + 1 == n.
## Oracle (rung 1): n = z^2 p (1 - p) / moe^2 for a proportion, so the
## margin for a chosen n is known in closed form.
moe_at <- function(n) sqrt(0.25 / n) * stats::qnorm(0.975)

test_that("a solved size past 2^53 is an error on every sizing route", {
  range <- "exceeds 2\\^53"
  cls <- "svyplan_error_count_range"
  expect_error(n_prop(p = 0.5, moe = moe_at(2^53 + 1e6)), range, class = cls)
  expect_error(n_mean(var = 1, moe = 1e-8), range, class = cls)
  expect_error(n_change(var = 100, moe = 1e-7, ratio = 2), class = cls)
  expect_error(n_pooled(var = 100, moe = 1e-7, occasions = 4), class = cls)
  expect_error(
    n_multi(data.frame(name = c("a", "b"), p = c(0.5, 0.4), moe = 1e-9)),
    class = cls
  )
  did <- function(n, power, ratio = 1) {
    power_did(
      treat = c(0, 3e-7),
      control = c(0, 0),
      var = c(1, 1),
      n = n,
      power = power,
      ratio = ratio,
      alternative = "one.sided",
      N = c(2e14, Inf)
    )
  }
  n <- c(1e14, 2^54)
  expect_error(did(NULL, did(n, NULL)$power, n[1] / n[2]), class = cls)
  expect_error(power_mean(effect = 3e-8, var = 1, power = 0.8), class = cls)
  expect_error(
    n_twophase(
      data.frame(share = c(0.5, 0.5), sd = c(1, 2), mean = 10),
      phase1_cost = 1,
      cv = 1e-9
    ),
    class = cls
  )
  target <- n_prop(p = 0.5, moe = moe_at(6e15))
  expect_error(n_panel(target, retention = c(0.5, 0.5)), class = cls)
})

test_that("a solved size at or below 2^53 is returned", {
  fit <- n_prop(p = 0.5, moe = moe_at(2^53 - 1e6))
  expect_equal(fit$n, 2^53 - 1e6, tolerance = 1e-9)
  panel <- n_panel(
    n_prop(p = 0.5, moe = moe_at(1e15)),
    retention = c(0.5, 0.5)
  )
  expect_lte(panel$n_issued, 2^53)
  ## A size given as input, with power solved, is not a solved size.
  expect_s3_class(
    power_mean(effect = 1e-8, var = 1, n = 1e17, power = NULL),
    "svyplan_power"
  )
})

## The guard read finite sizes only, so a margin of 1e-200 returned n = Inf,
## and it read each stage or stratum, so totals of 1e16 built from in-range
## parts were returned.
test_that("an infinite size and a total past 2^53 are an error", {
  cls <- "svyplan_error_count_range"
  expect_error(n_mean(var = 1, moe = 1e-200), "size Inf exceeds", class = cls)
  expect_error(
    power_mean(
      effect = 1e-160,
      var = 1,
      power = 0.8,
      alternative = "one.sided"
    ),
    class = cls
  )
  cluster <- function(s) {
    n_cluster(
      c(1, 1),
      icc = 0.05,
      unit_relvar = 1,
      budget = s * (s + 1),
      stage_n = c(NA, s)
    )
  }
  expect_error(cluster(1e8 + 1), class = cls)
  expect_identical(unname(cluster(1e7)$operational$n), c(10000000L, 10000000L))
  joint <- function(floor) {
    n_alloc_joint(
      data.frame(stratum = c("a", "b"), N = 6e15),
      data.frame(stratum = c("a", "b"), name = "y", mean = 1, sd = 1),
      targets = data.frame(name = "y", cv = 0.1),
      min_n_stratum = floor
    )
  }
  expect_error(joint(5e15), class = cls)
  expect_identical(joint(4e15)$operational$n, 8e15)
})
