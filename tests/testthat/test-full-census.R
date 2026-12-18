## Full enumeration with an eligibility rate and eligible units per unit
##
## Oracle (rung 1): when every unit is issued and responds, the sampling
## variance is zero, so every margin is zero and no level gives a positive
## CV. The eligible population and the respondents are the same count, and
## N * e * u and N * (e * u) can differ in the last bit.

census_rates <- expand.grid(
  N = c(100, 137, 1000),
  eligibility_rate = c(0.15, 0.35, 0.7, 0.85),
  eligible_per_unit = c(0.7, 1.1, 1.3, 2.4)
)

each_census <- function(f) {
  for (i in seq_len(nrow(census_rates))) {
    a <- as.list(census_rates[i, ])
    f(c(a, n = a$N), i)
  }
}

## The census warning is expected, and any other warning fails the test.
census_call <- function(f, args) {
  withCallingHandlers(do.call(f, args), warning = function(w) {
    if (grepl("FPC set to 0 (census)", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}

test_that("the rates include products that differ in the last bit", {
  x <- census_rates
  frame <- x$N * x$eligibility_rate * x$eligible_per_unit
  respondents <- x$N * (x$eligibility_rate * x$eligible_per_unit)
  expect_true(any(frame > respondents))
  expect_true(any(frame < respondents))
})

test_that("a full census has zero standard error and margin", {
  each_census(function(a, i) {
    for (method in c("wald", "wilson", "logodds", "beta")) {
      fit <- census_call(prec_prop, c(a, p = 0.1, method = method))
      expect_identical(c(fit$se, fit$moe), c(0, 0), info = c(i, method))
      expect_equal(as.numeric(confint(fit)), c(0.1, 0.1))
    }
    fits <- list(
      mean = census_call(prec_mean, c(a, var = 4)),
      ratio = census_call(
        prec_ratio,
        c(a, r = 2, cv_num = 1.1, cv_den = 0.6, component_cor = 0.7)
      ),
      change = census_call(prec_change, c(a, var = 4)),
      pooled = census_call(
        prec_pooled,
        c(a, var = 4, occasions = 2, overlap = 1, overlap_cor = 0.5)
      )
    )
    for (nm in names(fits)) {
      expect_identical(fits[[nm]]$se, 0, info = c(i, nm))
      expect_identical(fits[[nm]]$moe, 0, info = c(i, nm))
    }
  })
})

test_that("no level is solved from a precision target at a full census", {
  each_census(function(a, i) {
    expect_error(census_call(prec_prop, c(a, cv = 0.1)), info = i)
    expect_error(census_call(prec_prop, c(a, rmoe = 0.1)), info = i)
    expect_error(census_call(prec_mean, c(a, var = 4, cv = 0.1)), info = i)
    expect_error(census_call(prec_mean, c(a, var = 4, rmoe = 0.1)), info = i)
  })
})

test_that("one unit fewer, or incomplete response, keeps a positive margin", {
  a <- list(N = 100, eligibility_rate = 0.7, eligible_per_unit = 1.3)
  for (method in c("wald", "wilson", "logodds", "beta")) {
    run <- function(...) {
      do.call(prec_prop, c(a, p = 0.1, method = method, list(...)))$moe
    }
    expect_gt(run(n = 99), 1e-3)
    expect_gt(run(n = 100, resp_rate = 0.99), 1e-3)
  }
  ## By hand: 4 (91 - 90.09) / 91 / 90.09 at 99 of 100 units.
  expect_equal(
    do.call(prec_mean, c(a, var = 4, n = 99))$se^2,
    4 * (1 / 90.09 - 1 / 91)
  )
})
