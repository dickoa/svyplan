## Additions of decision D11

test_that("prec_mean() solves the mean an rmoe target needs", {
  fit <- n_mean(var = 100, mean = 30, rmoe = 0.04)
  x <- prec_mean(var = 100, n = fit$continuous$n, rmoe = 0.04)
  expect_identical(x$solved, "mean")
  expect_equal(x$params$mean, 30, tolerance = 1e-12)
  expect_equal(x$rmoe, 0.04, tolerance = 1e-12)
  expect_equal(x$params$mean, x$moe / 0.04, tolerance = 1e-12)
  expect_equal(
    n_mean(x, rmoe = 0.04)$continuous$n,
    fit$continuous$n,
    tolerance = 1e-12
  )
  g <- predict(x, data.frame(rmoe = c(0.04, 0.08)))
  expect_equal(g$.mean, c(30, 15), tolerance = 1e-12)
  for (a in list(
    list(cv = 0.1, rmoe = 0.1),
    list(mean = 3, rmoe = 0.1),
    list(mean = 3, cv = 0.1)
  )) {
    expect_error(
      do.call(prec_mean, c(list(var = 100, n = 10), a)),
      "specify at most one of 'mean', 'cv' or 'rmoe'"
    )
  }
  expect_error(
    suppressWarnings(prec_mean(var = 100, n = 10, N = 10, rmoe = 0.1)),
    "every mean meets any 'rmoe'"
  )
})

test_that("a two-phase fit coerces, reports its SE and takes overrides", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(0.6, 0.4),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  x <- n_twophase(fr, cv = 0.02, phase1_cost = 1)
  expect_identical(
    as.integer(x),
    setNames(as.integer(x$n), names(x$continuous$n))
  )
  expect_identical(as.double(x), x$n)
  p <- prec_twophase(x)
  expect_equal(survey::SE(x), p$se, tolerance = 1e-12)
  expect_equal(survey::SE(x), x$cv * x$params$mean, tolerance = 1e-12)
  whole <- as.integer(x)[["n_phase1"]]
  q <- prec_twophase(x, n_phase1 = whole, alpha = 0.1)
  d <- x$continuous$detail
  d$nu <- d$.nu
  ref <- prec_twophase(
    d[c("stratum", "share", "sd", "unit_cost", "deff", "resp_rate", "nu")],
    n_phase1 = whole,
    phase1_cost = 1,
    between = x$params$between,
    mean = x$params$mean,
    alpha = 0.1
  )
  expect_equal(q$se, ref$se, tolerance = 1e-12)
  expect_equal(q$moe, ref$moe, tolerance = 1e-12)
  expect_null(q$params$solution)
  expect_identical(p$params$solution, "integer")
  expect_error(prec_twophase(x, foo = 1), "unused argument: 'foo'")
  nomu <- n_twophase(
    fr[names(fr) != "mean"],
    budget = 3000,
    phase1_cost = 1,
    between = 50
  )
  expect_true(is.na(survey::SE(nomu)))
})

test_that("eligible_per_unit folds into eligibility_rate on the three pairs", {
  e <- 0.8
  fold <- function(f) {
    a <- f(list(eligible_per_unit = e))
    b <- f(list(eligibility_rate = e))
    expect_equal(a$continuous$n, b$continuous$n, tolerance = 1e-12)
    expect_equal(a$continuous$se, b$continuous$se, tolerance = 1e-12)
    expect_identical(a$params$eligible_per_unit, e)
  }
  ratio <- list(r = 2, cv_num = 0.5, cv_den = 0.3, component_cor = 0.4)
  fold(function(a) {
    do.call(n_ratio, c(ratio, list(cv = 0.05, N = 3000, resp_rate = 0.9), a))
  })
  fold(function(a) {
    do.call(
      n_change,
      c(
        list(
          var = 100,
          moe = 2,
          overlap = 0.5,
          overlap_cor = 0.6,
          N = 4000,
          resp_rate = 0.9
        ),
        a
      )
    )
  })
  fold(function(a) {
    do.call(
      n_pooled,
      c(
        list(
          var = 100,
          moe = 2,
          occasions = 4,
          overlap = 0.5,
          overlap_cor = 0.6,
          N = 4000
        ),
        a
      )
    )
  })
  pr <- function(a) do.call(prec_ratio, c(ratio, list(n = 200, N = 3000), a))
  expect_equal(
    pr(list(eligible_per_unit = e))$se,
    pr(list(eligibility_rate = e))$se,
    tolerance = 1e-12
  )
  pc <- function(a) {
    do.call(
      prec_change,
      c(list(var = 100, n = 150, overlap = 0.5, overlap_cor = 0.6, N = 4000), a)
    )
  }
  expect_equal(
    pc(list(eligible_per_unit = e))$se,
    pc(list(eligibility_rate = e))$se,
    tolerance = 1e-12
  )
  pp <- function(a) {
    do.call(
      prec_pooled,
      c(
        list(
          var = 100,
          n = 150,
          occasions = 3,
          overlap = 0.5,
          overlap_cor = 0.6,
          N = 4000
        ),
        a
      )
    )
  }
  expect_equal(
    pp(list(eligible_per_unit = e))$se,
    pp(list(eligibility_rate = e))$se,
    tolerance = 1e-12
  )
  expect_equal(
    n_ratio(
      r = 2,
      cv_num = 0.5,
      cv_den = 0.3,
      component_cor = 0.4,
      cv = 0.05,
      eligible_per_unit = e
    )$continuous$n,
    n_ratio(
      r = 2,
      cv_num = 0.5,
      cv_den = 0.3,
      component_cor = 0.4,
      cv = 0.05,
      resp_rate = e
    )$continuous$n,
    tolerance = 1e-12
  )
})

test_that("above 1 the factor survives the integer round trip", {
  fits <- list(
    n_ratio(
      r = 2,
      cv_num = 0.5,
      cv_den = 0.3,
      component_cor = 0.4,
      cv = 0.05,
      N = 3000,
      eligible_per_unit = 2.4
    ),
    n_change(
      var = 100,
      moe = 2,
      overlap = 0.5,
      overlap_cor = 0.6,
      N = 4000,
      eligible_per_unit = 2.4
    ),
    n_pooled(
      var = 100,
      moe = 2,
      occasions = 4,
      overlap = 0.5,
      overlap_cor = 0.6,
      N = 4000,
      eligible_per_unit = 2.4
    )
  )
  for (x in fits) {
    w <- as.integer(x)
    p <- switch(
      x$type,
      ratio = prec_ratio(x, n = w),
      change = prec_change(x, n = w),
      pooled = prec_pooled(x, n = w)
    )
    expect_identical(p$params$eligible_per_unit, 2.4)
    back <- switch(
      x$type,
      ratio = n_ratio(p),
      change = n_change(p),
      pooled = n_pooled(p)
    )
    expect_identical(as.integer(back), w)
    out <- capture.output(print(x))
    expect_true(any(grepl("eligible respondents", out, fixed = TRUE)))
  }
  pl <- svyplan(eligible_per_unit = 2, resp_rate = 0.9)
  expect_equal(
    n_pooled(var = 100, moe = 2, occasions = 3, plan = pl)$continuous$n,
    n_pooled(
      var = 100,
      moe = 2,
      occasions = 3,
      eligible_per_unit = 2,
      resp_rate = 0.9
    )$continuous$n
  )
  s <- summary(fits[[3]])
  expect_identical(s$assumptions$eligible_per_unit, 2.4)
  g <- predict(
    fits[[2]],
    data.frame(eligible_per_unit = c(1, 2.4)),
    solution = "continuous"
  )
  expect_equal(g$.n1[2], fits[[2]]$continuous$n, tolerance = 1e-12)
})

test_that("ratio rows take eligible_per_unit in every multi-indicator route", {
  ind <- data.frame(
    name = c("a", "r"),
    p = c(0.3, NA),
    moe = c(0.05, NA),
    cv = c(NA, 0.05),
    r = c(NA, 2),
    cv_num = c(NA, 0.5),
    cv_den = c(NA, 0.3),
    component_cor = c(NA, 0.4),
    N = 5000
  )
  a <- n_multi(ind, eligible_per_unit = 0.8)
  b <- n_multi(ind, eligibility_rate = 0.8)
  expect_equal(
    a$continuous$detail$.n,
    b$continuous$detail$.n,
    tolerance = 1e-12
  )
  ci <- data.frame(
    name = c("a", "r"),
    p = c(0.3, NA),
    cv = 0.08,
    r = c(NA, 2),
    cv_num = c(NA, 0.5),
    cv_den = c(NA, 0.3),
    component_cor = c(NA, 0.4),
    icc_1 = 0.05
  )
  x <- n_cluster(
    ci,
    stage_cost = c(500, 50),
    budget = 1e5,
    eligible_per_unit = 0.8
  )
  y <- n_cluster(
    ci,
    stage_cost = c(500, 50),
    budget = 1e5,
    eligibility_rate = 0.8
  )
  expect_equal(x$continuous$n, y$continuous$n, tolerance = 1e-12)
  expect_equal(x$continuous$cv, y$continuous$cv, tolerance = 1e-12)
})
