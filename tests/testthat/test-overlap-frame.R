test_that("positive overlap must fit the finite responding frame", {
  for (rho in c(0, 0.5, 1)) {
    expect_error(
      prec_change(n = 100, var = 1, N = 100, overlap = .5, overlap_cor = rho),
      "require 150 distinct units"
    )
  }
  for (rho in c(0, 0.1)) {
    expect_error(
      prec_pooled(
        n = 90,
        var = 1,
        N = 100,
        occasions = 2,
        overlap = .5,
        overlap_cor = rho
      ),
      "require 135 distinct units"
    )
  }
  expect_error(
    n_change(var = 1, moe = .22, N = 100, overlap = .5, overlap_cor = 1),
    "overlap is infeasible"
  )
  expect_error(
    n_pooled(
      var = 1,
      moe = .01,
      N = 100,
      occasions = 2,
      overlap = .5,
      overlap_cor = 0
    ),
    "overlap is infeasible"
  )

  # 80 + 60 - .5*80 = 100, exactly the finite frame, with unequal waves.
  fit <- prec_change(
    var = 1,
    n = c(80, 60),
    N = 100,
    overlap = .5,
    overlap_cor = .3
  )
  expect_gt(fit$se, 0)
  expect_equal(n_change(fit)$continuous$n, c(80, 60), tolerance = 1e-8)
  expect_error(
    prec_change(var = 1, n = c(80, 60.001), N = 100, overlap = .5),
    "overlap is infeasible"
  )
  # Responding counts, not issued counts, determine the union.
  net <- prec_change(var = 1, n = 60, N = 100, overlap = .5, overlap_cor = .4)
  gross <- prec_change(
    var = 1,
    n = 100,
    resp_rate = .6,
    N = 100,
    overlap = .5,
    overlap_cor = .4
  )
  expect_equal(gross$se, net$se)
  expect_equal(prec_change(var = 1, n = 100, N = 100, overlap = 1)$se, 0)
  expect_equal(prec_change(var = 1, n = 100, N = 100, overlap = 0)$se, 0)
  expect_s3_class(prec_change(var = 1, n = 1000, overlap = .5), "svyplan_prec")
})

test_that("contradictory frame overlaps are an error in power evaluation and MDE", {
  for (solve_power in c(TRUE, FALSE)) {
    expect_error(
      power_mean(
        var = 1,
        n = 100,
        N = 100,
        overlap = .5,
        effect = if (solve_power) .2 else NULL,
        power = if (solve_power) NULL else .8
      ),
      "overlap is infeasible"
    )
    expect_error(
      power_prop(
        .2,
        n = 100,
        N = 100,
        overlap = .5,
        p2 = if (solve_power) .3 else NULL,
        power = if (solve_power) NULL else .8
      ),
      "overlap is infeasible"
    )
    expect_error(
      power_did(
        c(0, .2),
        control = c(0, 0),
        var = 1,
        n = 100,
        N = 100,
        overlap = .5,
        effect = if (solve_power) .2 else NULL,
        power = if (solve_power) NULL else .8
      ),
      "overlap is infeasible"
    )
  }
})

test_that("power sizing brackets only feasible sizes including the endpoint", {
  # Maximum size under half overlap is 99/1.5 = 66, not the census of 99.
  n_max <- 99 / 1.5
  for (alternative in c("one.sided", "two.sided")) {
    at_bound <- power_mean(
      var = 1,
      effect = .2,
      n = n_max,
      power = NULL,
      N = 99,
      overlap = .5,
      overlap_cor = 1,
      alternative = alternative
    )
    fit <- power_mean(
      var = 1,
      effect = .2,
      power = at_bound$power,
      N = 99,
      overlap = .5,
      overlap_cor = 1,
      alternative = alternative
    )
    expect_equal(fit$continuous$n, n_max)
    expect_error(
      power_mean(
        var = 1,
        effect = .2,
        power = .8,
        N = 99,
        overlap = .5,
        overlap_cor = 1,
        alternative = alternative
      ),
      "unattainable.*overlap"
    )
    prop <- power_prop(
      .3,
      p2 = .4,
      n = n_max,
      power = NULL,
      N = 99,
      overlap = .5,
      overlap_cor = .3,
      alternative = alternative
    )
    back <- power_prop(
      .3,
      p2 = .4,
      power = prop$power,
      N = 99,
      overlap = .5,
      overlap_cor = .3,
      alternative = alternative
    )
    expect_equal(back$continuous$n, n_max)
    # At N = 100 the endpoint 100/1.5 fits only before rounding up, since
    # the whole size 67 needs 100.5 distinct units.
    edge <- power_mean(
      var = 1,
      effect = .2,
      n = 100 / 1.5,
      power = NULL,
      N = 100,
      overlap = .5,
      overlap_cor = 1,
      alternative = alternative
    )
    expect_error(
      power_mean(
        var = 1,
        effect = .2,
        power = edge$power,
        N = 100,
        overlap = .5,
        overlap_cor = 1,
        alternative = alternative
      ),
      "only before rounding up"
    )
  }
  # Even a huge effect cannot justify the n=2 floor if the union cannot fit.
  expect_error(
    power_mean(var = 1, effect = 100, power = .8, N = 2, overlap = .5),
    "unattainable.*overlap"
  )
  expect_error(
    power_prop(.01, p2 = .99, power = .8, N = 2, overlap = .5),
    "unattainable.*overlap"
  )
  expect_equal(
    power_mean(
      var = 1,
      effect = 100,
      power = .8,
      N = 2,
      overlap = 1
    )$continuous$n,
    2
  )
})

test_that("DiD overlap is within each arm and supports unequal arm sizes", {
  # Full within-arm panels are valid even with n_treat/n_control > 1.
  fit <- power_did(
    c(0, .2),
    control = c(0, 0),
    var = 1,
    n = c(80, 40),
    power = NULL,
    N = c(100, 60),
    overlap = 1,
    overlap_cor = .5
  )
  expect_gt(fit$power, .05)
  back <- power_did(
    c(0, .2),
    control = c(0, 0),
    var = 1,
    power = fit$power,
    ratio = 2,
    N = c(100, 60),
    overlap = 1,
    overlap_cor = .5
  )
  expect_equal(unname(back$continuous$n), c(80, 40), tolerance = 1e-7)
  expect_error(
    power_did(
      c(0, .2),
      control = c(0, 0),
      var = 1,
      n = c(80, 40),
      power = NULL,
      N = c(100, 60),
      overlap = .5
    ),
    "require 120 distinct units"
  )
  # The control arm binds even though the treated arm has more respondents.
  expect_error(
    power_did(
      c(0, .2),
      control = c(0, 0),
      var = 1,
      n = c(60, 50),
      power = NULL,
      N = c(100, 60),
      overlap = .5
    ),
    "require 75 distinct units"
  )
  at_bound <- power_did(
    c(0, .2),
    control = c(0, 0),
    var = 1,
    n = c(60, 30),
    power = NULL,
    N = c(90, 60),
    overlap = .5,
    overlap_cor = .5
  )
  back <- power_did(
    c(0, .2),
    control = c(0, 0),
    var = 1,
    power = at_bound$power,
    ratio = 2,
    N = c(90, 60),
    overlap = .5,
    overlap_cor = .5
  )
  expect_equal(unname(back$continuous$n), c(60, 30), tolerance = 1e-7)
})

test_that("pooled feasibility checks later lags even at zero correlation", {
  expect_error(
    prec_pooled(
      var = 1,
      n = 85,
      N = 100,
      occasions = 3,
      overlap = c(.9, .8),
      overlap_cor = 0
    ),
    "require 102 distinct units"
  )
  expect_s3_class(
    prec_pooled(
      var = 1,
      n = 85,
      N = 100,
      occasions = 3,
      resp_rate = .5,
      overlap = c(.9, .8),
      overlap_cor = 0
    ),
    "svyplan_prec"
  )
})

test_that("feasible change variance agrees with exhaustive coordinated SRS", {
  y1 <- c(1, 2, 4, 5, 8, 10)
  y2 <- c(2, 4, 3, 8, 7, 12)
  samples <- combn(6, 4, simplify = FALSE)
  changes <- numeric()
  for (s1 in samples) {
    for (s2 in samples) {
      if (length(intersect(s1, s2)) == 2) {
        changes <- c(changes, mean(y2[s2]) - mean(y1[s1]))
      }
    }
  }
  fit <- prec_change(
    n = 4,
    var = c(var(y1), var(y2)),
    N = 6,
    overlap = .5,
    overlap_cor = cor(y1, y2)
  )
  expect_equal(fit$se^2, mean((changes - mean(changes))^2), tolerance = 1e-10)
})

test_that("a named pair of equal N is one population and adds no names", {
  N <- c(before = 300, after = 300)
  for (r in c(1, 1.2)) {
    fit <- n_change(var = 1, moe = 0.3, N = N, overlap = 0.5, ratio = r)
    expect_null(names(fit$continuous$n))
    expect_null(names(fit$continuous$se))
    expect_null(names(fit$continuous$moe))
    expect_equal(prec_change(fit, solution = "continuous")$moe, 0.3)
  }
  expect_silent(power_mean(var = 1, effect = 1, N = N, overlap = 0.5))
  expect_silent(power_prop(0.2, p2 = 0.6, N = N, overlap = 0.5))
})

test_that("overlapping population counts must agree exactly", {
  expect_error(
    prec_change(var = 1, n = 60, N = c(1e8, 1e8 + 1), overlap = 0.5),
    "one population"
  )
})

## The cohorts of a rotation over the horizon

# The cohorts are listed by their first period. Each one counts its largest
# size among the periods inside the horizon.
rotation_union <- function(mass, occasions, n) {
  life <- length(mass)
  total <- 0
  for (entry in (2 - life):occasions) {
    period <- seq_len(occasions) - entry + 1
    total <- total + max(mass[period[period >= 1 & period <= life]])
  }
  total * n / sum(mass)
}

test_that("the cohorts of a rotation must fit the frame together", {
  patterns <- list(
    "2" = c(1, 1),
    "2-2-2" = c(1, 1, 0, 0, 1, 1),
    "4" = c(1, 1, 1, 1)
  )
  checked <- character(0)
  for (name in names(patterns)) {
    for (occasions in c(2, 4, 8, 12)) {
      units <- rotation_union(patterns[[name]], occasions, 100)
      plan <- function(N, n = 100, eligibility_rate = 1) {
        prec_pooled(
          var = 1,
          n = n,
          N = N,
          occasions = occasions,
          overlap = design_overlap(name),
          eligibility_rate = eligibility_rate
        )
      }
      expect_gt(plan(units)$se, 0)
      expect_gt(plan(2 * units, 200, 0.5)$se, 0)
      if (occasions > 2) {
        # The first and the last sample are then the whole union.
        pair <- name == "4" && occasions == 4
        msg <- if (pair) {
          "require 175 distinct units"
        } else {
          sprintf("requires %.10g distinct respondents", units)
        }
        expect_error(plan(units - 1), msg, fixed = TRUE)
        checked <- c(checked, paste(name, occasions))
      }
    }
  }
  expect_length(checked, 9)

  expect_error(
    n_pooled(
      var = 1,
      N = 80,
      occasions = 4,
      moe = .092,
      overlap = design_overlap("2"),
      overlap_cor = .2
    ),
    "distinct respondents over 4 occasions"
  )
})

test_that("eligible units, and not issued ones, are counted", {
  plan <- function(N) {
    prec_pooled(
      var = 1,
      n = 200,
      N = N,
      occasions = 4,
      overlap = design_overlap("2"),
      eligibility_rate = .5
    )
  }
  expect_gt(plan(500)$se, 0)
  expect_error(plan(499), "requires 250 distinct respondents")
})

test_that("a rotating panel is checked on its distinct respondents", {
  plan <- function(rotation, resp_rate, occasions, N) {
    panel <- suppressWarnings(n_panel(
      n_prop(.5, moe = .1),
      resp_rate = resp_rate,
      retention = rep(.9, 3),
      design = "rotating",
      rotation = rotation
    ))
    prec_pooled(
      var = 1,
      n = 100,
      N = N,
      resp_rate = resp_rate,
      occasions = occasions,
      overlap = design_overlap(panel)
    )
  }
  four <- rotation_union(.8 * .9^(0:3), 8, 80)
  # The response of the two spells, and none in the gap.
  gap <- rotation_union(c(1, .9, 0, 0, .81, .729), 4, 100)
  expect_equal(four, 242.838, tolerance = 1e-6)
  expect_equal(gap, 234.3414, tolerance = 1e-6)
  expect_gt(plan("4", .8, 8, 243)$se, 0)
  expect_error(plan("4", .8, 8, 242), "distinct respondents over 8")
  expect_gt(plan("2-2-2", 1, 4, gap + 1e-6)$se, 0)
  expect_error(plan("2-2-2", 1, 4, gap - 1e-6), "distinct respondents over 4")
})

test_that("independent added units can repeat a unit of the frame", {
  expect_gt(
    prec_pooled(
      var = 1,
      n = 80,
      N = 100,
      occasions = 2,
      overlap = design_overlap("2"),
      overlap_draw = "independent",
      overlap_cor = .2
    )$se,
    0
  )
})

test_that("three samples of one size must be able to share their overlaps", {
  plan <- function(overlap, ...) {
    prec_pooled(var = 1, n = 100, overlap = overlap, overlap_cor = .5, ...)
  }
  expect_error(plan(c(.9, .2), occasions = 3), "at lag 2 must be at least 0.8")
  expect_error(plan(c(.9, .79), occasions = 3), "at lag 2 must be at least 0.8")
  expect_error(
    n_pooled(var = 1, moe = .1, overlap = c(.9, .79), occasions = 3),
    "at lag 2 must be at least 0.8"
  )
  expect_gt(plan(c(.9, .8), occasions = 3)$se, 0)
  expect_gt(plan(c(.5, .1), occasions = 3)$se, 0)
  # Two pairs of equal samples with 0.1 in common have overlaps of 1, 0.1 and
  # 1 between neighbors, a mean of 0.7. At lag 2 they share 0.1, below 0.4.
  expect_gt(plan(c(.7, .1, .1), occasions = 4)$se, 0)
})

test_that("an invalid covariance reports the units of the whole rotation", {
  # 13 cohorts of 20 units meet 12 occasions.
  expect_error(
    prec_pooled(
      var = 1,
      n = 40,
      N = 80,
      occasions = 12,
      overlap = design_overlap("2"),
      overlap_cor = .2
    ),
    "not a valid covariance.*requires 260 distinct respondents"
  )
})
