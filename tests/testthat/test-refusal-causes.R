## Refusals that name their own cause

test_that("a continuous infeasibility is not called a rounding problem", {
  expect_error(
    n_change(var = 100, moe = 0.5, overlap = 0.5, N = 1000),
    "^finite population overlap is infeasible"
  )
  expect_error(
    n_pooled(var = 100, moe = 0.2, occasions = 3, overlap = 0.5, N = 1000),
    "^finite population overlap is infeasible"
  )
})

test_that("a zero-variance difference names overlap, not a census", {
  msg <- "overlap and overlap_cor leave the difference no sampling variance"
  expect_error(
    power_mean(var = 100, n = 100, power = 0.8, overlap = 1, overlap_cor = 1),
    msg
  )
  expect_error(
    power_did(
      treat = c(0.3, 0.3),
      control = c(0.3, 0.3),
      n = 100,
      power = 0.8,
      outcome = "prop",
      overlap = 1,
      overlap_cor = 1
    ),
    msg
  )
  expect_error(
    power_mean(var = 100, n = 1000, power = 0.8, N = 1000),
    "the design enumerates its population"
  )
})

test_that("the lag diagnostic counts the units drawn in scope", {
  K <- matrix(c(1, 2, 2, 1), 2)
  at <- function(e) {
    tryCatch(
      .check_lag_psd(
        K,
        150,
        150 * e,
        200,
        c(0.5, 0),
        0.5,
        4,
        "fixed",
        eligibility_rate = e
      ),
      error = conditionMessage
    )
  }
  expect_match(at(1), "draws 1.50 times the population")
  expect_no_match(at(0.5), "times the population")
})

test_that("the panel guard reads every count the precision reads", {
  tgt <- n_prop(p = 0.5, moe = 0.05, N = 2000, eligibility_rate = 0.4)
  at <- function(n_recruit, start) {
    suppressWarnings(prec_panel(
      tgt,
      n_recruit = n_recruit,
      retention = c(0.9, 0.9, 0.9),
      design = "rotating",
      eligibility_rate = 0.9,
      start = start
    ))
  }
  expect_error(
    at(250, "immediate"),
    "the panel's start-up period 1 holds 900.0 respondents"
  )
  expect_error(
    at(350, "gradual"),
    "the panel's rotating equilibrium holds 1083.3 respondents"
  )
  expect_no_error(at(250, "gradual"))
})

test_that("each refusal names the argument the caller gave", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(0.6, 0.4),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  expect_error(
    n_twophase(fr, phase1_cost = 1, cv = 0.05, single_resp_rate = 1.5),
    "'single_resp_rate' must be a number"
  )
  dom <- data.frame(
    stratum = c("A", "B", "C", "D"),
    region = c("N", "N", "S", "S"),
    N = c(5000, 8000, 3000, 6000),
    sd = c(10, 12, 9, 14),
    mean = 50
  )
  expect_error(
    n_alloc(dom, n = 301, domains = "region", min_n_domain = 150.2),
    "no allocation in whole units meets every 'min_n_domain'"
  )
  joint <- n_alloc_joint(
    data.frame(stratum = c("A", "B"), N = c(5000, 8000)),
    data.frame(stratum = c("A", "B"), name = "y", mean = 50, sd = c(10, 12)),
    targets = data.frame(name = "y", cv = 0.05)
  )
  expect_error(confint(joint), "back with prec_alloc_joint\\(\\)")
  expect_error(design_rotation("Inf"), "'Inf' is not a rotation spec")
  vc <- varcomp(
    y ~ g,
    data = data.frame(
      y = c(1, 3, 2, 5, 4, 6, 8, 7, 9, 12, 10, 11),
      g = rep(1:4, each = 3)
    )
  )
  expect_error(
    prec_cluster(vc, c(50, 12)),
    "a varcomp\\(\\) result goes to 'icc'"
  )
  expect_error(prec_cluster(c(50, 12), 0.05), "every other input by name")
  expect_error(
    varcomp(data.frame(y = 1:12, g = rep(1:4, each = 3)), y ~ g),
    "through the formula interface"
  )
})
