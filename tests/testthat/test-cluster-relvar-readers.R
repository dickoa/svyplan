## A cluster plan without a unit relvariance, and what its readers read

test_that("a cv target without unit_relvar is an error", {
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = 0.05, cv = 0.05),
    "a 'cv' target requires 'unit_relvar'.*\\(1 - p\\) / p"
  )
  vc <- varcomp(deff = 1.8, take = 20)
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = vc, cv = 0.05),
    "a 'cv' target requires 'unit_relvar'"
  )
  expect_error(
    svyplan(stage_cost = c(500, 50), icc = 0.05) |>
      n_cluster(cv = 0.05),
    "a 'cv' target requires 'unit_relvar'"
  )
})

test_that("a budget plans without unit_relvar and reports no cv", {
  bare <- n_cluster(stage_cost = c(500, 50), icc = 0.05, budget = 1e5)
  given <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 1e5,
    unit_relvar = 2
  )
  # The most precise design for a budget does not depend on the scale.
  expect_identical(bare$n, given$n)
  expect_equal(bare$continuous$n, given$continuous$n)
  expect_true(is.na(bare$continuous$cv))
  expect_true(is.na(bare$cv))
  expect_null(bare$params$unit_relvar)
  expect_match(
    capture.output(print(bare)),
    "^  cv +needs unit_relvar$",
    all = FALSE
  )
  expect_no_error(capture.output(summary(bare)))
  vc <- varcomp(deff = 1.8, take = 20)
  expect_true(is.na(
    n_cluster(stage_cost = c(500, 50), icc = vc, budget = 1e5)$continuous$cv
  ))
  pc <- prec_cluster(c(20, 10), icc = 0.05, stage_cost = c(500, 50))
  expect_true(is.na(pc$cv))
  expect_match(
    capture.output(print(pc)),
    "^  cv +needs unit_relvar$",
    all = FALSE
  )
  expect_equal(prec_cluster(bare)$cv, NA_real_)
})

# Rung 1. The planning design effect of a two-stage design is
# 1 + icc (b r - 1) at its responding take b r, here the field take.
test_that("design_effect() and effective_n() read the field design", {
  seen <- character()
  for (rr in c(1, 0.8)) {
    for (icc in c(0.02, 0.1)) {
      fit <- n_cluster(
        stage_cost = c(500, 50),
        icc = icc,
        cv = 0.05,
        unit_relvar = 1.5,
        resp_rate = rr
      )
      op <- fit$n
      deff <- 1 + icc * (op[[2]] * rr - 1)
      expect_equal(as.double(design_effect(fit)), deff)
      expect_equal(effective_n(fit), prod(op) * rr / deff)
      expect_identical(as.double(design_df(fit)), op[[1]] - 1)
      expect_match(
        capture.output(print(fit))[2],
        sprintf("^  integer solution +%d x %d ", op[[1]], op[[2]])
      )
      cont <- 1 + icc * (fit$continuous$n[[2]] * rr - 1)
      expect_equal(as.double(design_effect(fit, solution = "continuous")), cont)
      expect_equal(
        effective_n(fit, solution = "continuous"),
        prod(fit$continuous$n) * rr / cont
      )
      seen <- c(seen, paste(rr, icc))
    }
  }
  expect_length(unique(seen), 4L)
  expect_error(
    design_effect(fit, solution = NA),
    "'solution' must be \"integer\" or \"continuous\""
  )
})

test_that("an allocation's readers take its whole counts by default", {
  fc <- data.frame(
    stratum = c("A", "B"),
    N = c(5000, 8000),
    N_1 = c(250, 400),
    sd = c(10, 12),
    mean = 50,
    icc_1 = 0.1,
    take_2 = 10,
    cost_1 = 100,
    cost_2 = 10
  )
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(5000, 8000),
    sd = c(10, 12),
    mean = 50
  )
  for (fit in list(
    suppressWarnings(n_alloc(fc, cv = 0.05)),
    n_alloc(fr, cv = 0.05)
  )) {
    whole <- suppressWarnings(prec_alloc(fit, n = fit$detail$.n))
    expect_equal(as.double(design_effect(fit)), as.double(design_effect(whole)))
    expect_equal(effective_n(fit), effective_n(whole))
    expect_false(isTRUE(all.equal(
      as.double(design_effect(fit, solution = "continuous")),
      as.double(design_effect(whole)),
      tolerance = 1e-12
    )))
  }
})
