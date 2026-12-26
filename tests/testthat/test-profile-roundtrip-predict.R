## Profiles, round trips and predict() grids

## R1. A NULL default leaves the profile without it
## Oracle: specification. svyplan(<field> = NULL) equals the profile
## without that field, as update() already reads it.

test_that("a NULL default unsets every profile field", {
  for (k in svyplan:::.svyplan_allowed_defaults()) {
    kept <- if (k == "deff") list(alpha = 0.1) else list(deff = 1.5)
    with_null <- do.call(svyplan, c(kept, stats::setNames(list(NULL), k)))
    expect_identical(with_null$defaults, kept, label = k)
  }
})

test_that("an unknown name is an error in update() even when it is NULL", {
  expect_error(
    update(svyplan(deff = 1.5), nonexistent_typo = NULL),
    "unknown default\\(s\\): nonexistent_typo"
  )
  expect_identical(update(svyplan(deff = 1.5), deff = NULL)$defaults, list())
})

## R2. A profile piped into strata_bound()
## Oracle: metamorphic, the same call with plan =.

test_that("a profile pipes into strata_bound() as into the other functions", {
  x <- c(1:50, seq(100, 1000, 20))
  pl <- svyplan(deff = 1.2)
  ref <- strata_bound(x, 3, n = 30, plan = pl)
  expect_equal(pl |> strata_bound(x, 3, n = 30), ref)
  expect_equal(pl |> strata_bound(x = x, n_strata = 3, n = 30), ref)
  expect_equal(pl |> strata_bound(x, n_strata = 3, n = 30), ref)
})

## R3. A round trip that switches estimand drops the stored level
## Oracle: metamorphic, the direct call at the new estimand.

test_that("a pooled refit on a proportion drops the stored mean", {
  fit <- prec_pooled(
    var = 4,
    occasions = 3,
    n = 200,
    mean = 10,
    overlap = 0.5,
    overlap_cor = 0.6
  )
  expect_equal(
    n_pooled(fit, p = 0.3, moe = 0.05)$continuous$n,
    n_pooled(
      p = 0.3,
      occasions = 3,
      moe = 0.05,
      overlap = 0.5,
      overlap_cor = 0.6
    )$continuous$n
  )
})

test_that("unsetting the screening assurance unsets its model", {
  ft <- data.frame(
    stratum = c("A", "B", "C"),
    share = c(0.2, 0.3, 0.5),
    sd = c(10, 20, 30),
    unit_cost = c(10, 10, 10)
  )
  fit <- n_twophase(
    ft,
    phase1_cost = 1,
    cv = 0.05,
    mean = 20,
    N = 5000,
    min_n_stratum = 30,
    screening_assurance = 0.9,
    screening_model = "hypergeometric"
  )
  pf <- prec_twophase(fit)
  unset <- n_twophase(pf, screening_assurance = NULL)
  expect_identical(unset$params$screening_model, "binomial")
  expect_equal(
    unset$continuous$n,
    n_twophase(
      pf,
      screening_assurance = NULL,
      screening_model = "binomial"
    )$continuous$n
  )
})

## R4. A pooled grid keeps the correlation decay
## Oracle: the closed form at two occasions,
## n = z^2 S^2 (1 + overlap * rho) / (2 moe^2), then the direct call
## at more occasions (rung 5, anchored by the closed form).

test_that("a pooled grid over occasions extends the correlation decay", {
  fit <- n_pooled(
    var = 400,
    moe = 2,
    occasions = 2,
    overlap = 0.5,
    cor_decay = 0.8
  )
  grid <- predict(fit, data.frame(occasions = 2:4), solution = "continuous")
  expect_equal(grid$.n[1], qnorm(0.975)^2 * 400 * (1 + 0.5 * 0.8) / (2 * 4))
  direct <- vapply(
    2:4,
    function(k) {
      n_pooled(
        var = 400,
        moe = 2,
        occasions = k,
        overlap = 0.5,
        cor_decay = 0.8
      )$continuous$n
    },
    numeric(1)
  )
  expect_equal(grid$.n, direct)
  three <- n_pooled(
    var = 400,
    moe = 2,
    occasions = 3,
    overlap = 0.5,
    cor_decay = 0.8
  )
  expect_equal(
    predict(three, data.frame(occasions = 4), solution = "continuous")$.n,
    direct[3]
  )

  pf <- prec_pooled(
    var = 400,
    n = 100,
    occasions = 2,
    overlap = 0.5,
    cor_decay = 0.8
  )
  expect_equal(
    predict(pf, data.frame(occasions = 2:4))$.se,
    vapply(
      2:4,
      function(k) {
        prec_pooled(
          var = 400,
          n = 100,
          occasions = k,
          overlap = 0.5,
          cor_decay = 0.8
        )$se
      },
      numeric(1)
    )
  )
  expect_error(
    predict(pf, data.frame(overlap_cor = 0.5, cor_decay = 0.5)),
    "both 'overlap_cor' and 'cor_decay'"
  )
})

## R5. predict() columns and inputs
## Oracle: specification (decision on the ratio of a difference in
## differences, and the help on NA and on .status).

test_that("a difference-in-differences grid does not vary the ratio", {
  d <- power_did(
    treat = c(0.3, 0.4),
    control = c(0.3, 0.32),
    outcome = "prop",
    n = 400,
    power = NULL
  )
  expect_error(
    predict(d, data.frame(ratio = c(1, 2))),
    "unknown parameter\\(s\\) in newdata: .ratio."
  )
})

test_that("an all-NA logical column reads as NA_real_, and status is .status", {
  ft <- data.frame(
    stratum = c("A", "B", "C"),
    share = c(0.2, 0.3, 0.5),
    sd = c(10, 20, 30),
    unit_cost = c(10, 10, 10)
  )
  fit <- n_twophase(ft, phase1_cost = 1, cv = 0.05, mean = 20, assurance = 0.9)
  logical_na <- predict(fit, data.frame(assurance = c(NA, NA)))
  real_na <- predict(fit, data.frame(assurance = c(NA_real_, NA_real_)))
  expect_identical(logical_na[-1], real_na[-1])
  expect_true(".status" %in% names(real_na))
  expect_false("status" %in% names(real_na))
})
