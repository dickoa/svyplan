test_that("n_cluster 2-stage budget mode", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_s3_class(result, "svyplan_cluster")

  n2_opt <- sqrt(500 / 50 * (1 - 0.05) / 0.05)
  n1_opt <- 100000 / (500 + 50 * n2_opt)
  cv_expected <- sqrt(1 / (n1_opt * n2_opt) * 1 * (1 + 0.05 * (n2_opt - 1)))

  expect_equal(result$continuous$n[["stage_2"]], n2_opt, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_opt, tolerance = 1e-6)
  expect_equal(result$continuous$cv, cv_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cost, 100000)
  expect_equal(result$stages, 2L)
})

test_that("n_cluster 2-stage CV mode", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )

  n2_opt <- sqrt(500 / 50 * (1 - 0.05) / 0.05)
  n1_opt <- 1 * 1 * (1 + 0.05 * (n2_opt - 1)) / (n2_opt * 0.05^2)
  cost_expected <- 500 * n1_opt + 50 * n1_opt * n2_opt

  expect_equal(result$continuous$n[["stage_2"]], n2_opt, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_opt, tolerance = 1e-6)
  expect_equal(result$continuous$cost, cost_expected, tolerance = 1e-4)
})

test_that("n_cluster 2-stage fixed m budget mode", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    stage_n = c(40, NA),
    unit_relvar = 1
  )

  n2_expected <- (100000 - 500 * 40) / (50 * 40)
  cv_expected <- sqrt(
    1 * 1 / (40 * n2_expected) * (1 + 0.05 * (n2_expected - 1))
  )

  expect_equal(result$continuous$n[["stage_1"]], 40, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], n2_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cv, cv_expected, tolerance = 1e-6)
})

test_that("n_cluster 2-stage fixed m CV mode", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    stage_n = c(40, NA),
    unit_relvar = 1
  )

  n2_expected <- (1 - 0.05) / (0.05^2 * 40 / (1 * 1) - 0.05)
  cost_expected <- 500 * 40 + 50 * 40 * n2_expected

  expect_equal(result$continuous$n[["stage_1"]], 40, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], n2_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cost, cost_expected, tolerance = 1e-4)
})

test_that("n_cluster 3-stage budget mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    unit_relvar = 1
  )

  k2 <- 1 - 0.01
  n3_opt <- sqrt((1 - 0.05) / 0.05 * 100 / 50)
  n2_opt <- 1 / n3_opt * sqrt((1 - 0.05) / 0.01 * 500 / 50 * k2 / 1)
  n1_opt <- 500000 / (500 + 100 * n2_opt + 50 * n2_opt * n3_opt)

  expect_equal(result$continuous$n[["stage_3"]], n3_opt, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], n2_opt, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_opt, tolerance = 1e-6)
  expect_equal(result$stages, 3L)
})

test_that("n_cluster 3-stage CV mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    unit_relvar = 1
  )

  k2 <- 1 - 0.01
  n3_opt <- sqrt((1 - 0.05) / 0.05 * 100 / 50)
  n2_opt <- 1 / n3_opt * sqrt((1 - 0.05) / 0.01 * 500 / 50 * k2 / 1)
  n1_opt <- 1 /
    (0.05^2 * n2_opt * n3_opt) *
    (1 * 0.01 * n2_opt * n3_opt + k2 * (1 + 0.05 * (n3_opt - 1)))

  expect_equal(result$continuous$n[["stage_3"]], n3_opt, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], n2_opt, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_opt, tolerance = 1e-6)
})

test_that("n_cluster accepts svyplan_varcomp", {
  vc <- .new_svyplan_varcomp(
    between_relvar = 0.01,
    within_relvar = 1.0,
    icc = 0.05,
    var_ratio = 1.0,
    unit_relvar = 1.0,
    stages = 2L
  )
  result <- n_cluster(stage_cost = c(500, 50), icc = vc, budget = 100000)
  expect_s3_class(result, "svyplan_cluster")
  expect_equal(result$stages, 2L)
})

test_that("n_cluster round-trips with prec_cluster", {
  plan <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  cv_check <- prec_cluster(
    n = unname(plan$continuous$n),
    icc = 0.05,
    unit_relvar = 1
  )$cv
  expect_equal(cv_check, plan$continuous$cv, tolerance = 1e-6)
})

test_that("boundary icc values are an error in n_cluster", {
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = 0, budget = 1e5, unit_relvar = 1),
    "to optimize a take"
  )
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = 1, cv = 0.05, unit_relvar = 1),
    "to optimize a take"
  )
})

test_that("near-boundary icc values are an error in n_cluster", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 1e-12,
      budget = 1e5,
      unit_relvar = 1
    ),
    "to optimize a take"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 1 - 1e-12,
      cv = 0.05,
      unit_relvar = 1
    ),
    "to optimize a take"
  )
})

test_that("a svyplan_varcomp with near-zero icc is an error in n_cluster", {
  vc <- .new_svyplan_varcomp(
    between_relvar = 1e-12,
    within_relvar = 1,
    icc = 1e-12,
    var_ratio = 1,
    unit_relvar = 1,
    stages = 2L
  )
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = vc, cv = 0.1),
    "to optimize a take"
  )
})

test_that("n_cluster validates inputs", {
  expect_error(
    n_cluster(stage_cost = 500, icc = 0.05, budget = 100000, unit_relvar = 1),
    "length >= 2"
  )
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = 0.05),
    "specify exactly one"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      budget = 100000,
      unit_relvar = 1
    ),
    "specify exactly one"
  )
  res4 <- n_cluster(
    stage_cost = c(500, 50, 20, 10),
    icc = c(0.01, 0.02, 0.03),
    budget = 100000,
    unit_relvar = 1
  )
  expect_s3_class(res4, "svyplan_cluster")
  expect_equal(res4$stages, 4L)
  expect_length(res4$continuous$n, 4L)
})

test_that("n_cluster is an S3 generic", {
  expect_true(is.function(n_cluster))
  # Verify dispatch works on numeric (default method)
  res <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_s3_class(res, "svyplan_cluster")
})

test_that("n_cluster params store cv in CV mode", {
  res <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  expect_equal(res$params$cv, 0.05)
  expect_null(res$params$budget)
  expect_null(res$params$stage_n)
})

test_that("n_cluster params store budget and stage_n", {
  res <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    stage_n = c(40, NA),
    unit_relvar = 1
  )
  expect_equal(res$params$budget, 100000)
  expect_equal(unname(res$params$stage_n), c(40, NA))
  expect_null(res$params$cv)
})

test_that("n_cluster params store budget without stage_n", {
  res <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_equal(res$params$budget, 100000)
  expect_null(res$params$stage_n)
})

test_that("n_cluster 3-stage params store cv", {
  res <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    unit_relvar = 1
  )
  expect_equal(res$params$cv, 0.05)
  expect_null(res$params$budget)
})

test_that("n_cluster 3-stage params store budget and stage_n", {
  res <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(50, NA, NA),
    unit_relvar = 1
  )
  expect_equal(res$params$budget, 500000)
  expect_equal(unname(res$params$stage_n), c(50, NA, NA))
})

test_that("svyplan_cluster has se/moe/cv fields", {
  res <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_true("se" %in% names(res))
  expect_true("moe" %in% names(res))
  expect_true("cv" %in% names(res))
  expect_true(is.na(res$se))
  expect_true(is.na(res$moe))
  expect_true(res$continuous$cv > 0)
})

test_that("an invalid unit_relvar is an error in n_cluster", {
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = 0.05, unit_relvar = -1, cv = 0.05),
    "must be positive"
  )
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = 0.05, unit_relvar = 0, cv = 0.05),
    "must be positive"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      unit_relvar = NA_real_,
      cv = 0.05
    ),
    "must not be NA"
  )
})

test_that("an invalid var_ratio is an error in n_cluster", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      var_ratio = -1,
      cv = 0.05,
      unit_relvar = 1
    ),
    "positive"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      var_ratio = 0,
      cv = 0.05,
      unit_relvar = 1
    ),
    "positive"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      var_ratio = NA,
      cv = 0.05,
      unit_relvar = 1
    ),
    "positive"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 100, 50),
      icc = c(0.01, 0.05),
      var_ratio = c(1, -1),
      cv = 0.05,
      unit_relvar = 1
    ),
    "positive"
  )
})

test_that("n_cluster fixed-m CV error reports actionable floor diagnostic", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.001,
      stage_n = c(5, NA),
      unit_relvar = 1
    ),
    "below the achievable floor"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.001,
      stage_n = c(5, NA),
      unit_relvar = 1
    ),
    "achievable floor"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 100, 50),
      icc = c(0.01, 0.05),
      cv = 0.001,
      stage_n = c(5, NA, NA),
      unit_relvar = 1
    ),
    "below the achievable floor"
  )
})

test_that("fixed_cost = 0 is backward compatible", {
  r1 <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  r2 <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    fixed_cost = 0,
    unit_relvar = 1
  )
  expect_equal(r1$continuous$n, r2$continuous$n)
  expect_equal(r1$continuous$cost, r2$continuous$cost)
  expect_null(r2$params$fixed_cost)
})

test_that("fixed_cost 2-stage budget mode reduces n1, n2 unchanged", {
  base <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  fc <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    fixed_cost = 5000,
    unit_relvar = 1
  )
  expect_equal(
    fc$continuous$n[["stage_2"]],
    base$continuous$n[["stage_2"]],
    tolerance = 1e-10
  )
  expect_true(fc$continuous$n[["stage_1"]] < base$continuous$n[["stage_1"]])
  expect_equal(fc$continuous$cost, 100000)
  expect_equal(fc$params$fixed_cost, 5000)
})

test_that("fixed_cost in 2-stage CV mode does not change n and adds to cost", {
  base <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  fc <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    fixed_cost = 5000,
    unit_relvar = 1
  )
  expect_equal(fc$continuous$n, base$continuous$n, tolerance = 1e-10)
  expect_equal(
    fc$continuous$cost,
    base$continuous$cost + 5000,
    tolerance = 1e-6
  )
})

test_that("fixed_cost 3-stage budget mode reduces n1", {
  base <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    unit_relvar = 1
  )
  fc <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    fixed_cost = 10000,
    unit_relvar = 1
  )
  expect_equal(
    fc$continuous$n[["stage_2"]],
    base$continuous$n[["stage_2"]],
    tolerance = 1e-10
  )
  expect_equal(
    fc$continuous$n[["stage_3"]],
    base$continuous$n[["stage_3"]],
    tolerance = 1e-10
  )
  expect_true(fc$continuous$n[["stage_1"]] < base$continuous$n[["stage_1"]])
  expect_equal(fc$continuous$cost, 500000)
})

test_that("fixed_cost 3-stage CV mode adds to cost", {
  base <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    unit_relvar = 1
  )
  fc <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    fixed_cost = 10000,
    unit_relvar = 1
  )
  expect_equal(fc$continuous$n, base$continuous$n, tolerance = 1e-10)
  expect_equal(
    fc$continuous$cost,
    base$continuous$cost + 10000,
    tolerance = 1e-6
  )
})

test_that("invalid fixed_cost inputs are an error", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      fixed_cost = -1,
      unit_relvar = 1
    ),
    "non-negative"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      fixed_cost = NA,
      unit_relvar = 1
    ),
    "non-negative"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      fixed_cost = c(1, 2),
      unit_relvar = 1
    ),
    "non-negative"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      budget = 100000,
      fixed_cost = 100000,
      unit_relvar = 1
    ),
    "less than"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      budget = 100000,
      fixed_cost = 200000,
      unit_relvar = 1
    ),
    "less than"
  )
})

test_that("as.integer returns the operational stage vector", {
  res <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_identical(
    as.integer(res),
    setNames(as.integer(res$n), names(res$n))
  )
  expect_named(res$n, c("stage_1", "stage_2"))
})

test_that("fixed_cost round-trip n_cluster -> prec_cluster -> n_cluster", {
  orig <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    fixed_cost = 5000,
    unit_relvar = 1
  )
  prec <- prec_cluster(orig, solution = "continuous")
  expect_equal(prec$params$fixed_cost, 5000)
  back <- n_cluster(prec)
  expect_equal(
    unname(back$continuous$n),
    unname(orig$continuous$n),
    tolerance = 1e-4
  )
  expect_equal(back$params$fixed_cost, 5000)
})

test_that("cluster display totals come from the operational design", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  op <- x
  expect_equal(op$total_n, prod(op$n))
  expect_match(format(x), as.character(op$total_n))
  out <- capture.output(print(x))
  expect_true(any(grepl(sprintf("\\(%d units\\)$", op$total_n), out)))
})

test_that("n_cluster accepts named icc vector in correct order", {
  ref <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    unit_relvar = 1
  )
  named <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(icc_1 = 0.01, icc_2 = 0.05),
    cv = 0.05,
    unit_relvar = 1
  )
  expect_equal(named$continuous$n, ref$continuous$n)
  expect_equal(named$continuous$cv, ref$continuous$cv)
})

test_that("n_cluster reorders named icc vector", {
  ref <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    unit_relvar = 1
  )
  swapped <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(icc_2 = 0.05, icc_1 = 0.01),
    cv = 0.05,
    unit_relvar = 1
  )
  expect_equal(swapped$continuous$n, ref$continuous$n)
  expect_equal(swapped$continuous$cv, ref$continuous$cv)
})

test_that("invalid names in icc are an error in n_cluster", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = c(foo = 0.05),
      cv = 0.05,
      unit_relvar = 1
    ),
    "unrecognized names"
  )
})

test_that("n_cluster accepts named var_ratio vector", {
  ref <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    var_ratio = c(1.2, 1.2 * 0.99),
    cv = 0.05,
    unit_relvar = 1
  )
  swapped <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    var_ratio = c(var_ratio_2 = 1.2 * 0.99, var_ratio_1 = 1.2),
    cv = 0.05,
    unit_relvar = 1
  )
  expect_equal(swapped$continuous$n, ref$continuous$n)
})

test_that("n_cluster accepts named cost vectors and reorders", {
  ref2 <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  named2 <- n_cluster(
    stage_cost = c(cost_2 = 50, cost_1 = 500),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  custom2 <- n_cluster(
    stage_cost = c(ea = 500, hh = 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  expect_equal(named2$continuous$n, ref2$continuous$n)
  expect_equal(unname(custom2$continuous$n), unname(ref2$continuous$n))
  expect_named(custom2$continuous$n, c("ea", "hh"))

  ref3 <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    unit_relvar = 1
  )
  named3 <- n_cluster(
    stage_cost = c(cost_3 = 50, cost_1 = 500, cost_2 = 100),
    icc = c(0.01, 0.05),
    cv = 0.05,
    unit_relvar = 1
  )
  expect_equal(named3$continuous$n, ref3$continuous$n)
})

test_that("invalid names in cost are an error in n_cluster", {
  expect_error(
    n_cluster(
      stage_cost = c(a = 500, a = 50),
      icc = 0.05,
      cv = 0.05,
      unit_relvar = 1
    ),
    "duplicate names"
  )
  expect_error(
    n_cluster(
      stage_cost = c(a = 500, 50),
      icc = 0.05,
      cv = 0.05,
      unit_relvar = 1
    ),
    "non-empty"
  )
})

test_that("n_cluster stores stage-named cost in params (2-stage)", {
  x <- n_cluster(
    stage_cost = c(750, 100),
    icc = 0.05,
    budget = 1e5,
    unit_relvar = 1
  )
  expect_equal(names(x$params$stage_cost), c("stage_1", "stage_2"))
  expect_equal(unname(x$params$stage_cost), c(750, 100))
})

test_that("n_cluster stores stage-named cost/icc/var_ratio in params (3-stage)", {
  x <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    var_ratio = c(1.2, 1.2 * 0.99),
    cv = 0.05,
    unit_relvar = 1
  )
  expect_equal(names(x$params$stage_cost), c("stage_1", "stage_2", "stage_3"))
  expect_equal(names(x$params$icc), c("icc_1", "icc_2"))
  expect_equal(names(x$params$var_ratio), c("var_ratio_1", "var_ratio_2"))
})

test_that("cost names survive prec_cluster round-trip", {
  x <- n_cluster(
    stage_cost = c(750, 100),
    icc = 0.05,
    budget = 1e5,
    unit_relvar = 1
  )
  pr <- prec_cluster(x)
  x2 <- n_cluster(pr, budget = 1e5)
  expect_equal(names(x2$params$stage_cost), c("stage_1", "stage_2"))
  expect_equal(x2$continuous$n, x$continuous$n, tolerance = 1e-6)
})

test_that("n_cluster 2-stage fixed stage_2 budget mode", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    stage_n = c(NA, 20),
    unit_relvar = 1
  )

  n1_expected <- 100000 / (500 + 50 * 20)
  n1_eff <- n1_expected * 1
  cv_expected <- sqrt(1 * 1 / (n1_eff * 20) * (1 + 0.05 * (20 - 1)))

  expect_equal(result$continuous$n[["stage_2"]], 20, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cv, cv_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cost, 100000)
})

test_that("n_cluster 2-stage fixed stage_2 CV mode", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    stage_n = c(NA, 20),
    unit_relvar = 1
  )

  n1_expected <- 1 * 1 * (1 + 0.05 * (20 - 1)) / (20 * 0.05^2)
  cost_expected <- 500 * n1_expected + 50 * n1_expected * 20

  expect_equal(result$continuous$n[["stage_2"]], 20, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cv, 0.05, tolerance = 1e-6)
  expect_equal(result$continuous$cost, cost_expected, tolerance = 1e-4)
})

# Given a fixed stage_2, the final-stage optimum is not the unrestricted
# sqrt((1 - icc_2) / icc_2 * C2 / C3), which ignores stage_2 and C1.
n3_conditional <- function(n2, icc_1, icc_2, stage_cost) {
  k2 <- 1 - icc_1
  a <- icc_1 + k2 * icc_2 / n2
  g <- k2 * (1 - icc_2) / n2
  sqrt(g * (stage_cost[1L] + stage_cost[2L] * n2) / (a * stage_cost[3L] * n2))
}

test_that("n_cluster 3-stage fixed stage_2 budget mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(NA, 10, NA),
    unit_relvar = 1
  )

  n3_opt <- n3_conditional(10, 0.01, 0.05, c(500, 100, 50))
  n1_expected <- 500000 / (500 + 100 * 10 + 50 * 10 * n3_opt)

  expect_equal(result$continuous$n[["stage_2"]], 10, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_3"]], n3_opt, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cost, 500000)

  # The property the formula exists for: no other final take buys more
  # precision from the same budget.
  cv_at <- function(q) {
    n1 <- 500000 / (500 + 100 * 10 + 50 * 10 * q)
    prec_cluster(n = c(n1, 10, q), icc = c(0.01, 0.05), unit_relvar = 1)$cv
  }
  expect_equal(
    result$continuous$n[["stage_3"]],
    stats::optimize(cv_at, c(1.0001, 200), tol = 1e-10)$minimum,
    tolerance = 1e-5
  )
})

test_that("n_cluster 3-stage fixed stage_2 CV mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    stage_n = c(NA, 10, NA),
    unit_relvar = 1
  )

  k2 <- 1 - 0.01
  n3_opt <- n3_conditional(10, 0.01, 0.05, c(500, 100, 50))
  n1_expected <- 1 /
    (0.05^2 * 10 * n3_opt) *
    (1 * 0.01 * 10 * n3_opt + k2 * (1 + 0.05 * (n3_opt - 1)))

  expect_equal(result$continuous$n[["stage_2"]], 10, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_3"]], n3_opt, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cv, 0.05, tolerance = 1e-6)

  # And no other final take reaches that CV more cheaply.
  cost_at <- function(q) {
    p <- prec_cluster_candidate(
      n = c(1, 10, q),
      icc = c(0.01, 0.05),
      unit_relvar = 1
    )
    (p$cv / 0.05)^2 * (500 + 100 * 10 + 50 * 10 * q)
  }
  expect_equal(
    result$continuous$n[["stage_3"]],
    stats::optimize(cost_at, c(1.0001, 200), tol = 1e-10)$minimum,
    tolerance = 1e-5
  )
  expect_lt(
    result$continuous$cost,
    local({
      q <- sqrt((1 - 0.05) / 0.05 * 100 / 50)
      cost_at(q)
    })
  )
})

test_that("n_cluster requires a free stage (2-stage)", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      budget = 100000,
      stage_n = c(40, 20),
      unit_relvar = 1
    ),
    "cannot fix all stages|at least one stage"
  )
})

test_that("a stage_n of the wrong length is an error for 2-stage", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      budget = 100000,
      stage_n = c(NA, NA, 8),
      unit_relvar = 1
    ),
    "stage_n"
  )
})

test_that("n_cluster requires a free stage (3-stage)", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 100, 50),
      icc = c(0.01, 0.05),
      budget = 500000,
      stage_n = c(50, 10, 8),
      unit_relvar = 1
    ),
    "cannot fix all stages|at least one stage"
  )
})

test_that("n_cluster params store stage_n (2-stage)", {
  res <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    stage_n = c(NA, 20),
    unit_relvar = 1
  )
  expect_equal(unname(res$params$stage_n), c(NA, 20))
})

test_that("stage_n round-trip n_cluster -> prec_cluster -> n_cluster", {
  orig <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    stage_n = c(NA, 20),
    unit_relvar = 1
  )
  prec <- prec_cluster(orig)
  expect_equal(unname(prec$params$stage_n), c(NA, 20))
  back <- n_cluster(prec)
  expect_equal(
    unname(back$continuous$n),
    unname(orig$continuous$n),
    tolerance = 1e-4
  )
  expect_equal(unname(back$params$stage_n), c(NA, 20))
})

test_that("fixed_cost with stage_n 2-stage budget mode reduces n1", {
  base <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    stage_n = c(NA, 20),
    unit_relvar = 1
  )
  fc <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    stage_n = c(NA, 20),
    fixed_cost = 5000,
    unit_relvar = 1
  )
  expect_equal(fc$continuous$n[["stage_2"]], 20, tolerance = 1e-10)
  expect_true(fc$continuous$n[["stage_1"]] < base$continuous$n[["stage_1"]])
  expect_equal(fc$continuous$cost, 100000)
})

test_that("n_cluster 3-stage stage_3 only budget mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(NA, NA, 8),
    unit_relvar = 1
  )
  k2 <- 1 - 0.01
  n3 <- 8
  n2_expected <- sqrt(
    k2 * (1 + 0.05 * (n3 - 1)) * 500 / (n3 * 1 * 0.01 * (100 + 50 * n3))
  )
  n1_expected <- 500000 / (500 + 100 * n2_expected + 50 * n2_expected * n3)

  expect_equal(result$continuous$n[["stage_3"]], 8, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], n2_expected, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cost, 500000)
})

test_that("n_cluster 3-stage stage_3 only CV mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    stage_n = c(NA, NA, 8),
    unit_relvar = 1
  )
  k2 <- 1 - 0.01
  n3 <- 8
  n2 <- sqrt(
    k2 * (1 + 0.05 * (n3 - 1)) * 500 / (n3 * 1 * 0.01 * (100 + 50 * n3))
  )
  n1_expected <- 1 /
    (0.05^2 * n2 * n3) *
    (1 * 0.01 * n2 * n3 + k2 * (1 + 0.05 * (n3 - 1)))

  expect_equal(result$continuous$n[["stage_3"]], 8, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], n2, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cv, 0.05, tolerance = 1e-6)
})

test_that("n_cluster 3-stage stage_1 + stage_3 budget mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(50, NA, 8),
    unit_relvar = 1
  )
  n3 <- 8
  n2_expected <- (500000 / 50 - 500) / (100 + 50 * n3)

  expect_equal(result$continuous$n[["stage_1"]], 50, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_3"]], 8, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], n2_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cost, 500000)
})

test_that("n_cluster 3-stage stage_1 + stage_3 CV mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    stage_n = c(50, NA, 8),
    unit_relvar = 1
  )
  k2 <- 1 - 0.01
  n3 <- 8
  n1_eff <- 50
  n2_expected <- k2 *
    (1 + 0.05 * (n3 - 1)) /
    (n3 * (0.05^2 * n1_eff / 1 - 1 * 0.01))

  expect_equal(result$continuous$n[["stage_1"]], 50, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_3"]], 8, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], n2_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cv, 0.05, tolerance = 1e-6)
})

test_that("n_cluster 3-stage stage_2 + stage_3 budget mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(NA, 10, 8),
    unit_relvar = 1
  )
  n1_expected <- 500000 / (500 + 100 * 10 + 50 * 10 * 8)

  expect_equal(result$continuous$n[["stage_2"]], 10, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_3"]], 8, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_1"]], n1_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cost, 500000)
})

test_that("n_cluster 3-stage stage_2 + stage_3 CV mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    stage_n = c(NA, 10, 8),
    unit_relvar = 1
  )
  k2 <- 1 - 0.01
  n1_eff_expected <- 1 /
    (0.05^2 * 10 * 8) *
    (1 * 0.01 * 10 * 8 + k2 * (1 + 0.05 * (8 - 1)))

  expect_equal(result$continuous$n[["stage_2"]], 10, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_3"]], 8, tolerance = 1e-6)
  expect_equal(
    result$continuous$n[["stage_1"]],
    n1_eff_expected,
    tolerance = 1e-6
  )
  expect_equal(result$continuous$cv, 0.05, tolerance = 1e-6)
})

test_that("n_cluster 3-stage stage_1 + stage_2 budget mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(50, 10, NA),
    unit_relvar = 1
  )
  n3_expected <- (500000 - 500 * 50 - 100 * 50 * 10) / (50 * 50 * 10)

  expect_equal(result$continuous$n[["stage_1"]], 50, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], 10, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_3"]], n3_expected, tolerance = 1e-6)
  expect_equal(result$continuous$cost, 500000)
})

test_that("n_cluster 3-stage stage_1 + stage_2 CV mode", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.0465,
    stage_n = c(50, 10, NA),
    unit_relvar = 1
  )
  k2 <- 1 - 0.01
  n1_eff <- 50
  denom <- 10 * (0.0465^2 * n1_eff / 1 - 1 * 0.01) - k2 * 0.05
  n3_expected <- k2 * (1 - 0.05) / denom

  expect_equal(result$continuous$n[["stage_1"]], 50, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_2"]], 10, tolerance = 1e-6)
  expect_equal(result$continuous$n[["stage_3"]], n3_expected, tolerance = 1e-6)
  expect_gte(result$continuous$n[["stage_3"]], 1)
  expect_equal(result$continuous$cv, 0.0465, tolerance = 1e-6)
})

test_that("n_cluster clamps sub-unit stage sizes to 1 and reports achieved cv", {
  result <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    stage_n = c(50, 10, NA),
    unit_relvar = 1
  )
  expect_equal(result$continuous$n[["stage_3"]], 1)
  cv_expected <- sqrt(1 / (50 * 10) * (0.01 * 10 + (1 - 0.01)))
  expect_equal(result$continuous$cv, cv_expected, tolerance = 1e-8)
  expect_lt(result$continuous$cv, 0.05)
})

test_that("n_cluster params store stage_n (3-stage)", {
  res <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(NA, NA, 8),
    unit_relvar = 1
  )
  expect_equal(unname(res$params$stage_n), c(NA, NA, 8))
})

test_that("stage_n 3-stage round-trip n_cluster -> prec_cluster -> n_cluster", {
  orig <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    cv = 0.05,
    stage_n = c(50, NA, 8),
    unit_relvar = 1
  )
  prec <- prec_cluster(orig, solution = "continuous")
  expect_equal(unname(prec$params$stage_n), c(50, NA, 8))
  back <- n_cluster(prec)
  expect_equal(
    unname(back$continuous$n),
    unname(orig$continuous$n),
    tolerance = 1e-4
  )
})

test_that("n_cluster 3-stage all combos verify against prec_cluster", {
  verify <- function(...) {
    res <- n_cluster(..., unit_relvar = 1)
    cv_check <- prec_cluster(
      n = unname(res$continuous$n),
      icc = c(0.01, 0.05),
      unit_relvar = 1
    )$cv
    expect_equal(cv_check, res$continuous$cv, tolerance = 1e-6)
  }
  verify(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(NA, NA, 8)
  )
  verify(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(50, NA, 8)
  )
  verify(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(NA, 10, 8)
  )
  verify(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 500000,
    stage_n = c(50, 10, NA)
  )
})

test_that("prec_cluster accepts named icc and reorders", {
  ref <- prec_cluster(n = c(50, 12, 8), icc = c(0.01, 0.05), unit_relvar = 1)
  swapped <- prec_cluster(
    n = c(50, 12, 8),
    icc = c(icc_2 = 0.05, icc_1 = 0.01),
    unit_relvar = 1
  )
  expect_equal(swapped$cv, ref$cv)
})

test_that("budget mode requires a budget of at least one realizable PSU", {
  expect_error(
    suppressWarnings(n_cluster(
      stage_cost = c(1, 1000),
      icc = 0.9,
      budget = 100,
      unit_relvar = 1
    )),
    "too small for any realizable design"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 100, 50),
      icc = c(0.01, 0.05),
      budget = 600,
      unit_relvar = 1
    ),
    "too small for any realizable design"
  )
})

test_that("the cheapest budget design takes enough units for one respondent", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      budget = 560,
      resp_rate = 0.5,
      unit_relvar = 1
    ),
    "cheapest design costs 600"
  )
  fit <- suppressWarnings(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      budget = 620,
      resp_rate = 0.5,
      unit_relvar = 1
    )
  )
  expect_equal(unname(fit$continuous$n), c(1, 2.4))
  expect_error(
    n_cluster(
      stage_cost = c(500, 100, 50),
      icc = c(0.05, 0.1),
      budget = 640,
      resp_rate = 0.5,
      unit_relvar = 1
    ),
    "cheapest design costs 700"
  )
})

test_that("cost-optimal stage_2 below 1 is clamped with a warning", {
  expect_warning(
    res <- n_cluster(
      stage_cost = c(1, 1000),
      icc = 0.9,
      budget = 5000,
      unit_relvar = 1
    ),
    "clamped to 1"
  )
  expect_equal(res$continuous$n[["stage_2"]], 1)
  expect_gte(res$continuous$n[["stage_1"]], 1)
})

test_that("fixed stage sizes below 1 are an error", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      stage_n = c(NA, 0.5),
      unit_relvar = 1
    ),
    ">= 1"
  )
})

test_that("operational budget designs never exceed the budget", {
  grid <- expand.grid(
    C1 = c(50, 500, 2000),
    C2 = c(10, 50),
    icc = c(0.02, 0.3),
    budget = c(1500, 25000)
  )
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    x <- suppressWarnings(try(
      n_cluster(
        stage_cost = c(g$C1, g$C2),
        icc = g$icc,
        budget = g$budget,
        unit_relvar = 1
      ),
      silent = TRUE
    ))
    if (inherits(x, "try-error")) {
      next
    }
    op <- x
    expect_lte(op$cost, g$budget + 1e-8)
    expect_true(all(op$n >= 1))
    expect_equal(
      op$cv,
      prec_cluster_candidate(n = op$n, icc = g$icc, unit_relvar = 1)$cv,
      tolerance = 1e-10
    )
  }
})

test_that("operational cv designs meet the target at whole units", {
  for (target in c(0.03, 0.05, 0.1)) {
    x <- n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = target,
      unit_relvar = 1
    )
    op <- x
    expect_lte(op$cv, target + 1e-10)
    expect_true(all(op$n == round(op$n)))
    x3 <- n_cluster(
      stage_cost = c(500, 100, 50),
      icc = c(0.01, 0.05),
      cv = target,
      unit_relvar = 1
    )
    op3 <- x3
    expect_lte(op3$cv, target + 1e-10)
    expect_gte(x3$continuous$cost, 0.99 * op3$cost - 2 * (500 + 100 + 50))
  }
})

test_that("3-stage operational budget design fits and is more precise than the naive ceiling", {
  x <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 20000,
    unit_relvar = 1
  )
  op <- x
  expect_lte(op$cost, 20000)
  expect_equal(op$total_n, prod(op$n))
  naive <- ceiling(x$continuous$n)
  naive_cost <- naive[[1]] *
    (500 + 100 * naive[[2]] + 50 * naive[[2]] * naive[[3]])
  expect_true(naive_cost > 20000 || op$cv <= x$cv * 1.5)
})

## Three-stage whole-unit search over the ultimate take

# Reference design, written straight from the documented three-stage cv so it
# shares no algebra with the search it checks. Enumerates every whole design in
# the box and returns the cheapest that meets the target, or the most precise
# that fits the budget.
op3_reference <- function(
  stage_cost,
  icc,
  var_ratio,
  unit_relvar = 1,
  cv = NULL,
  budget = NULL,
  n_psu = NULL,
  n_per_psu = NULL,
  n_per_ssu = NULL,
  resp_rate_psu = 1,
  resp_rate_ssu = 1,
  resp_rate = 1,
  m_max = 60L,
  q_max = 20000L
) {
  ms <- if (is.null(n_per_psu)) seq_len(m_max) else as.integer(n_per_psu)
  qs <- if (is.null(n_per_ssu)) seq_len(q_max) else as.integer(n_per_ssu)
  m <- rep(ms, times = length(qs))
  q <- rep(qs, each = length(ms))
  mr <- m * resp_rate_ssu
  qr <- q * resp_rate
  numer <- unit_relvar /
    (resp_rate_psu * mr * qr) *
    (var_ratio[1L] *
      icc[1L] *
      mr *
      qr +
      var_ratio[2L] * (1 + icc[2L] * (qr - 1)))
  per_psu <- stage_cost[1L] + stage_cost[2L] * m + stage_cost[3L] * m * q
  if (is.null(budget)) {
    a <- if (is.null(n_psu)) {
      pmax(1, ceiling(numer / cv^2 - 1e-9))
    } else {
      rep(as.integer(n_psu), length(m))
    }
    key <- a * per_psu
    key[numer / a > cv^2 + 1e-12] <- Inf
  } else {
    a <- if (is.null(n_psu)) {
      floor(budget / per_psu)
    } else {
      rep(as.integer(n_psu), length(m))
    }
    key <- numer / a
    key[a < 1 | a * per_psu > budget + 1e-8] <- Inf
  }
  i <- which.min(key)
  list(
    n = c(a[i], m[i], q[i]),
    cost = a[i] * per_psu[i],
    cv = sqrt(numer[i] / a[i])
  )
}

test_that("the three-stage search finds the whole-unit optimum a q window misses", {
  x <- suppressWarnings(n_cluster(
    cv = 0.05,
    stage_cost = c(1000, 200, 0.02),
    icc = c(0.02, 0.0005),
    unit_relvar = 1.5
  ))
  op <- x
  expect_identical(as.integer(op$n), c(13L, 1L, 833L))
  expect_equal(op$cost, 15816.58, tolerance = 1e-6)
  expect_lte(op$cv, 0.05)
  # The continuous n_per_psu clamps to one, and n_per_ssu is then the
  # optimum at that take. The whole-unit optimum sits where the PSU count is
  # a tight ceiling, about half that take.
  k <- unname(x$params$var_ratio)
  expect_equal(
    x$continuous$n[["stage_3"]],
    sqrt(k[2] * (1 - 0.0005) * 1200 / ((k[1] * 0.02 + k[2] * 0.0005) * 0.02))
  )
  expect_gt(op$n[["stage_3"]], 400)
})

test_that("three-stage cv designs match an exhaustive whole-unit search", {
  grid <- expand.grid(
    C3 = c(0.02, 5, 60),
    icc2 = c(0.0005, 0.05),
    cv = c(0.05, 0.1),
    V = c(1, 1.5)
  )
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    icc <- c(0.02, g$icc2)
    vr <- c(1, 1 - 0.02)
    x <- suppressWarnings(n_cluster(
      cv = g$cv,
      stage_cost = c(1000, 200, g$C3),
      icc = icc,
      unit_relvar = g$V
    ))
    ref <- op3_reference(c(1000, 200, g$C3), icc, vr, g$V, cv = g$cv)
    expect_lte(x$cv, g$cv + 1e-12)
    expect_equal(x$cost, ref$cost, tolerance = 1e-9)
  }
})

test_that("three-stage budget designs match an exhaustive whole-unit search", {
  grid <- expand.grid(
    C3 = c(1, 20, 50),
    icc2 = c(0.005, 0.05),
    budget = c(20000, 250000)
  )
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    icc <- c(0.01, g$icc2)
    vr <- c(1, 1 - 0.01)
    x <- suppressWarnings(n_cluster(
      budget = g$budget,
      stage_cost = c(500, 100, g$C3),
      icc = icc,
      unit_relvar = 1
    ))
    ref <- op3_reference(c(500, 100, g$C3), icc, vr, budget = g$budget)
    expect_lte(x$cost, g$budget + 1e-8)
    expect_lte(x$cv, ref$cv * (1 + 1e-9))
  }
})

test_that("a cheap final stage buys a take past any window on the continuous one", {
  # The most precise affordable design spends the residual budget on ultimate
  # units, so the take runs well past where a window around the continuous
  # optimum would stop.
  x <- suppressWarnings(n_cluster(
    budget = 5e4,
    stage_cost = c(1000, 200, 0.02),
    icc = c(0.02, 0.0005),
    unit_relvar = 1
  ))
  op <- x
  expect_gt(op$n[["stage_3"]], 400)
  expect_lte(op$cost, 5e4 + 1e-8)
  ref <- op3_reference(
    c(1000, 200, 0.02),
    c(0.02, 0.0005),
    c(1, 1 - 0.02),
    budget = 5e4,
    q_max = 6000L
  )
  expect_lte(op$cv, ref$cv * (1 + 1e-9))
})

test_that("the three-stage search is exact with stages fixed", {
  cost <- c(500, 100, 20)
  icc <- c(0.01, 0.03)
  vr <- c(1, 1 - 0.01)
  combos <- list(
    list(stage_n = c(40, NA, NA), ref = list(n_psu = 40)),
    list(stage_n = c(NA, 6, NA), ref = list(n_per_psu = 6)),
    list(stage_n = c(NA, NA, 4), ref = list(n_per_ssu = 4)),
    list(stage_n = c(40, 6, NA), ref = list(n_psu = 40, n_per_psu = 6)),
    list(stage_n = c(40, NA, 4), ref = list(n_psu = 40, n_per_ssu = 4)),
    list(stage_n = c(NA, 6, 4), ref = list(n_per_psu = 6, n_per_ssu = 4))
  )
  for (fix in combos) {
    for (mode in list(list(cv = 0.05), list(budget = 3e5))) {
      args <- c(
        list(
          stage_cost = cost,
          icc = icc,
          stage_n = fix$stage_n,
          unit_relvar = 1
        ),
        mode
      )
      x <- suppressWarnings(do.call(n_cluster, args))
      ref <- do.call(
        op3_reference,
        c(
          list(cost, icc, vr),
          fix$ref,
          mode,
          list(q_max = 5000L)
        )
      )
      if (is.null(mode$budget)) {
        expect_lte(x$cv, 0.05 + 1e-12)
        expect_equal(x$cost, ref$cost, tolerance = 1e-9)
      } else {
        expect_lte(x$cost, 3e5 + 1e-8)
        expect_lte(x$cv, ref$cv * (1 + 1e-9))
      }
    }
  }
})

test_that("stage response rates keep the three-stage search exact", {
  cost <- c(800, 150, 3)
  icc <- c(0.02, 0.01)
  vr <- c(1, 1 - 0.02)
  x <- suppressWarnings(n_cluster(
    cv = 0.06,
    stage_cost = cost,
    icc = icc,
    resp_rate = c(0.9, 0.85, 0.8),
    unit_relvar = 1
  ))
  ref <- op3_reference(
    cost,
    icc,
    vr,
    cv = 0.06,
    resp_rate_psu = 0.9,
    resp_rate_ssu = 0.85,
    resp_rate = 0.8
  )
  expect_lte(x$cv, 0.06 + 1e-12)
  expect_equal(x$cost, ref$cost, tolerance = 1e-9)
})

test_that("a loose target settles on a single PSU rather than below one", {
  x <- suppressWarnings(n_cluster(
    cv = 0.4,
    stage_cost = c(500, 100, 20),
    icc = c(0.005, 0.02),
    unit_relvar = 1
  ))
  op <- x
  expect_identical(op$n[["stage_1"]], 1L)
  expect_lte(op$cv, 0.4 + 1e-12)
  ref <- op3_reference(
    c(500, 100, 20),
    c(0.005, 0.02),
    c(1, 1 - 0.005),
    cv = 0.4
  )
  expect_equal(op$cost, ref$cost, tolerance = 1e-9)
})

test_that("one indicator row reaches the same three-stage design", {
  ind <- data.frame(
    name = "x",
    var = 1.5,
    mean = 1,
    cv = 0.05,
    icc_1 = 0.02,
    icc_2 = 0.0005
  )
  nc <- suppressWarnings(n_cluster(
    cv = 0.05,
    icc = c(0.02, 0.0005),
    unit_relvar = 1.5,
    stage_cost = c(1000, 200, 0.02)
  ))
  nm <- suppressWarnings(n_cluster(ind, stage_cost = c(1000, 200, 0.02)))
  expect_identical(as.integer(nm$n), as.integer(nc$n))
  expect_equal(nm$cost, nc$cost)

  ncb <- suppressWarnings(n_cluster(
    budget = 2e5,
    icc = c(0.02, 0.005),
    stage_cost = c(500, 100, 20),
    unit_relvar = 1
  ))
  nmb <- suppressWarnings(n_cluster(
    data.frame(
      name = "x",
      var = 1,
      mean = 1,
      cv = 0.05,
      icc_1 = 0.02,
      icc_2 = 0.005
    ),
    stage_cost = c(500, 100, 20),
    budget = 2e5
  ))
  expect_identical(as.integer(nmb$n), as.integer(ncb$n))
})

test_that("the binding indicator drives the multi-indicator three-stage search", {
  ind <- data.frame(
    name = c("loose", "tight"),
    var = c(1, 1.5),
    mean = c(1, 1),
    cv = c(0.2, 0.05),
    icc_1 = c(0.01, 0.02),
    icc_2 = c(0.02, 0.0005)
  )
  nm <- suppressWarnings(n_cluster(ind, stage_cost = c(1000, 200, 0.02)))
  tight <- suppressWarnings(n_cluster(
    ind[2, ],
    stage_cost = c(1000, 200, 0.02)
  ))
  expect_identical(
    as.integer(nm$n),
    as.integer(tight$n)
  )
  expect_true(all(nm$detail$.cv <= ind$cv + 1e-12))
})

## The two entry modes refuse each other's arguments

test_that("the scalar design inputs are an error in the several-indicators mode", {
  ind <- data.frame(name = "y", p = 0.3, cv = 0.05, icc_1 = 0.05)
  base <- list(x = ind, stage_cost = c(500, 50))
  refused <- list(
    icc = 0.05,
    unit_relvar = 2,
    var_ratio = 1.2,
    cv = 0.05
  )
  columns <- c(
    icc = "icc_1",
    unit_relvar = "unit_relvar",
    var_ratio = "var_ratio_1",
    cv = "cv"
  )
  for (nm in names(refused)) {
    expect_error(
      do.call(n_cluster, c(base, refused[nm])),
      sprintf(
        "'%s' is supplied in the 'indicators' column '%s'",
        nm,
        columns[[nm]]
      ),
      info = nm
    )
  }
  expect_error(
    do.call(n_cluster, c(base, refused[c("icc", "cv")])),
    "'icc', 'cv' are supplied in the 'indicators' columns 'icc_1', 'cv'"
  )
})

test_that("the several-indicators arguments are an error in the scalar mode", {
  base <- list(stage_cost = c(500, 50), icc = 0.05, cv = 0.05, unit_relvar = 1)
  refused <- list(
    domains = "region",
    allocation = "joint",
    domain_sampling = "separate",
    min_n_domain = 100
  )
  for (nm in names(refused)) {
    expect_error(
      do.call(n_cluster, c(base, refused[nm])),
      sprintf(
        "'%s' applies only when the first argument to n_cluster\\(\\) is an indicator data frame",
        nm
      ),
      info = nm
    )
  }
  expect_error(
    do.call(n_cluster, c(base, refused[c("domains", "min_n_domain")])),
    "'domains', 'min_n_domain' apply only when the first argument to n_cluster\\(\\) is an indicator data frame"
  )
})

test_that("a profile supplies only the defaults the entry mode accepts", {
  plan <- svyplan(stage_cost = c(500, 50), icc = 0.05, unit_relvar = 7 / 3)
  ind <- data.frame(name = "y", p = 0.3, cv = 0.05, icc_1 = 0.05)
  from_plan <- n_cluster(ind, plan = plan)
  direct <- n_cluster(ind, stage_cost = c(500, 50))
  expect_equal(from_plan$continuous$n, direct$continuous$n)

  scalar_plan <- svyplan(stage_cost = c(500, 50), min_n_domain = 100)
  expect_s3_class(
    n_cluster(icc = 0.05, cv = 0.05, plan = scalar_plan, unit_relvar = 1),
    "svyplan_cluster"
  )
})

test_that("scalar icc/cv are an error in n_cluster.data.frame() and indicators= directs to the first argument", {
  ind <- data.frame(name = "y", p = 0.3, cv = 0.05, icc_1 = 0.05)
  expect_error(
    n_cluster(ind, icc = 0.05, cv = 0.05, unit_relvar = 1),
    "supplied in the 'indicators' columns"
  )
  expect_error(
    n_cluster(indicators = ind, stage_cost = c(500, 50)),
    "pass the indicator table as the first argument"
  )
})

## A budget that buys less than one PSU at the cost-optimal takes can still
## buy one PSU at smaller takes. It is refused only when even the cheapest
## PSU, one SSU and one unit, is past it.

test_that("a budget below one PSU at the optimal take gets a one-PSU design", {
  expect_warning(
    two <- n_cluster(
      stage_cost = c(2000, 2),
      icc = 0.002,
      unit_relvar = 1,
      budget = 2500
    ),
    "single PSU"
  )
  expect_identical(two$n[[1]], 1L)
  expect_lte(two$cost, 2500)

  expect_warning(
    three <- n_cluster(
      stage_cost = c(1610, 3, 5),
      icc = c(0.00152324, 0.288999),
      unit_relvar = 0.527333,
      budget = 2493
    ),
    "single PSU"
  )
  expect_identical(three$n[[1]], 1L)
  expect_lte(three$cost, 2493)
})

test_that("a budget below the cheapest PSU is an error that gives that cost", {
  expect_error(
    n_cluster(
      stage_cost = c(2000, 2),
      icc = 0.002,
      unit_relvar = 1,
      budget = 1500
    ),
    "cheapest design costs 2002"
  )
  expect_error(
    n_cluster(
      stage_cost = c(1610, 3, 5),
      icc = c(0.0015, 0.29),
      unit_relvar = 0.5,
      budget = 1600
    ),
    "cheapest design costs 1618"
  )
})

## A fixed PSU count with a free SSU take

# Every take m at a fixed PSU count a, with the smallest whole q meeting
# the target, from cv^2 a m q >= k1 delta1 m q + k2 (1 + delta2 (q - 1))
# at unit relvariance and full response.
three_stage_takes <- function(a, cv, icc, k, cost, m = seq_len(30000)) {
  slope <- m * (cv^2 * a - k[1] * icc[1]) - k[2] * icc[2]
  q <- ifelse(slope > 0, ceiling(k[2] * (1 - icc[2]) / slope - 1e-9), Inf)
  q <- pmax(q, 1)
  list(m = m, q = q, cost = a * (cost[1] + cost[2] * m + cost[3] * m * q))
}

test_that("a fixed PSU count finds the cheapest take, however large", {
  # Two PSUs reach the target only above 500 SSUs each.
  args <- list(
    stage_cost = c(500, 1, 1),
    icc = c(0.0049, 0.05),
    cv = 0.05,
    stage_n = c(2, NA, NA),
    unit_relvar = 1
  )
  fit <- do.call(n_cluster, args)
  all <- three_stage_takes(
    2,
    0.05,
    args$icc,
    fit$params$var_ratio,
    args$stage_cost
  )
  expect_equal(fit$cost, min(all$cost))
  expect_lte(fit$cv, 0.05 + 1e-12)
  expect_gt(fit$n[["stage_2"]], 500)
  multi <- n_cluster(
    data.frame(
      name = "y",
      var = 1,
      mean = 1,
      cv = 0.05,
      icc_1 = 0.0049,
      icc_2 = 0.05
    ),
    stage_cost = args$stage_cost,
    stage_n = c(2, NA, NA)
  )
  expect_identical(
    as.integer(multi$n),
    as.integer(fit$n)
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 1, 1),
      icc = c(0.03, 0.05),
      cv = 0.05,
      stage_n = c(2, NA, NA),
      unit_relvar = 1
    ),
    "below the achievable floor"
  )
})

test_that("a fixed PSU count under a budget searches every affordable take", {
  fit <- n_cluster(
    stage_cost = c(500, 1, 1),
    icc = c(0.0049, 0.05),
    budget = 50000,
    stage_n = c(2, NA, NA),
    unit_relvar = 1
  )
  k <- fit$params$var_ratio
  m <- seq_len(floor((50000 / 2 - 500) / 2))
  q <- floor((50000 / 2 - 500 - m) / m)
  cv <- sqrt(
    1 / (2 * m * q) * (k[1] * 0.0049 * m * q + k[2] * (1 + 0.05 * (q - 1)))
  )
  expect_equal(fit$cv, min(cv[q >= 1]), tolerance = 1e-12)
  expect_gt(fit$n[["stage_2"]], 400)
})

test_that("a fixed PSU count and ultimate take leave the SSU take free", {
  icc <- c(0.0049, 0.05)
  fit <- n_cluster(
    stage_cost = c(500, 1, 1),
    icc = icc,
    cv = 0.05,
    stage_n = c(2, NA, 19),
    unit_relvar = 1
  )
  k <- fit$params$var_ratio
  m <- seq_len(30000)
  cv <- sqrt(
    1 / (2 * m * 19) * (k[1] * icc[1] * m * 19 + k[2] * (1 + icc[2] * 18))
  )
  expect_identical(
    fit$n[["stage_2"]],
    as.integer(min(m[cv <= 0.05 + 1e-12]))
  )
  bud <- n_cluster(
    stage_cost = c(500, 1, 1),
    icc = icc,
    budget = 41000,
    stage_n = c(2, NA, 19),
    unit_relvar = 1
  )
  expect_identical(bud$n[["stage_2"]], 1000L)
  expect_equal(bud$cost, 41000)
  for (args in list(list(cv = 0.05), list(budget = 41000))) {
    multi <- do.call(
      n_cluster,
      c(
        list(
          x = data.frame(
            name = "y",
            var = 1,
            mean = 1,
            cv = 0.05,
            icc_1 = icc[1],
            icc_2 = icc[2]
          ),
          stage_cost = c(500, 1, 1),
          stage_n = c(2, NA, 19)
        ),
        if (!is.null(args$budget)) list(budget = args$budget)
      )
    )
    scalar <- if (is.null(args$budget)) fit else bud
    expect_identical(
      as.integer(multi$n),
      as.integer(scalar$n)
    )
  }
})

test_that("with one three-stage take clamped, the other is at its restricted optimum", {
  skip_on_cran()
  free_psu <- suppressWarnings(n_cluster(
    stage_cost = c(500, 50, 5),
    icc = c(0.8, 0.1),
    cv = 0.05,
    unit_relvar = 7 / 3
  ))
  fixed_psu <- n_cluster(
    stage_cost = c(500, 50, 5),
    icc = c(0.8, 0.1),
    cv = 0.05,
    unit_relvar = 7 / 3,
    stage_n = c(NA, 1, NA)
  )
  expect_equal(free_psu$continuous$n, fixed_psu$continuous$n)
  expect_equal(free_psu$continuous$cost, fixed_psu$continuous$cost)

  free_ssu <- suppressWarnings(n_cluster(
    stage_cost = c(500, 50, 500),
    icc = c(0.05, 0.8),
    cv = 0.05,
    unit_relvar = 1
  ))
  fixed_ssu <- n_cluster(
    stage_cost = c(500, 50, 500),
    icc = c(0.05, 0.8),
    cv = 0.05,
    stage_n = c(NA, NA, 1),
    unit_relvar = 1
  )
  expect_equal(free_ssu$continuous$n, fixed_ssu$continuous$n)
  expect_equal(free_ssu$continuous$cost, fixed_ssu$continuous$cost)
  expect_lt(free_ssu$continuous$cost, 337910)

  table <- n_cluster(
    data.frame(var = 1, mean = 1, cv = 0.05, icc_1 = 0.05, icc_2 = 0.8),
    stage_cost = c(500, 50, 500)
  )
  expect_equal(
    unname(table$continuous$n),
    unname(free_ssu$continuous$n),
    tolerance = 1e-6
  )
})

## A name on a scalar argument stays out of the stage names

test_that("named scalar arguments give the unnamed design", {
  i3 <- data.frame(
    name = "p",
    p = 0.5,
    cv = 0.12,
    icc_1 = 0.2,
    icc_2 = 0.7,
    resp_rate = 0.42,
    resp_rate_2 = 0.42,
    resp_rate_1 = 0.8
  )
  i2 <- i3[c("name", "p", "cv", "icc_1", "resp_rate")]
  scalar3 <- list(
    stage_cost = c(50, 5, 20),
    icc = c(0.2, 0.7),
    unit_relvar = 1,
    resp_rate = c(0.8, 0.42, 0.42)
  )
  scalar2 <- list(
    stage_cost = c(50, 5),
    icc = 0.2,
    unit_relvar = 1,
    resp_rate = 0.42
  )
  calls <- list(
    table3 = list(x = i3, stage_cost = c(50, 5, 20)),
    scalar3 = scalar3,
    table2 = list(x = i2, stage_cost = c(50, 5)),
    scalar2 = scalar2
  )
  fixed3 <- list(
    s1 = c(60, NA, NA),
    s2 = c(NA, 2.6, NA),
    s3 = c(NA, NA, 3)
  )
  fixed2 <- list(s1 = c(60, NA), s2 = c(NA, 2.6))
  for (call in names(calls)) {
    fixed <- if (grepl("2$", call)) fixed2 else fixed3
    for (arg in names(fixed)) {
      for (mode in c("cv", "budget")) {
        base <- calls[[call]]
        if (mode == "budget") {
          base$budget <- 2e4
        }
        if (mode == "cv" && grepl("^scalar", call)) {
          base$cv <- 0.12
        }
        info <- paste(call, arg, mode)
        sn_bare <- fixed[[arg]]
        sn_named <- rev(setNames(sn_bare, paste0("stage_", seq_along(sn_bare))))
        bare <- tryCatch(
          suppressWarnings(do.call(
            n_cluster,
            c(base, list(stage_n = sn_bare))
          )),
          error = function(e) conditionMessage(e)
        )
        named <- tryCatch(
          suppressWarnings(do.call(
            n_cluster,
            c(base, list(stage_n = sn_named))
          )),
          error = function(e) conditionMessage(e)
        )
        if (is.character(bare)) {
          expect_identical(named, bare, info = info)
          next
        }
        expect_identical(named$continuous$n, bare$continuous$n, info = info)
        expect_identical(named$n, bare$n, info = info)
      }
    }
  }
})

test_that("a named target or budget keeps the stage names", {
  x <- n_cluster(
    stage_cost = c(50, 5),
    icc = 0.2,
    cv = c(target = 0.05),
    unit_relvar = 1
  )
  expect_named(x$continuous$n, c("stage_1", "stage_2"))
  expect_no_error(prec_cluster(x))
  y <- n_cluster(
    stage_cost = c(50, 5),
    icc = 0.2,
    budget = c(b = 2e4),
    stage_n = c(stage_1 = 90, stage_2 = NA),
    unit_relvar = 1
  )
  expect_named(y$continuous$n, c("stage_1", "stage_2"))
  expect_no_error(prec_cluster(y))
})

## The whole stage search returns the least feasible take

test_that("an exact integer take comes back as the least feasible take", {
  takes <- c(10000:10050, 100000:100050)
  for (m in takes) {
    p <- prec_cluster(c(10, m), icc = 0.5, unit_relvar = 1)
    got <- unname(n_cluster(
      c(500, 50),
      icc = 0.5,
      cv = p$cv,
      stage_n = c(10, NA),
      unit_relvar = 1
    )$n[2])
    meets <- function(k) {
      prec_cluster(c(10, k), icc = 0.5, unit_relvar = 1)$cv^2 <=
        p$cv^2 * (1 + 1e-9)
    }
    expect_lte(got, m)
    expect_true(meets(got))
    expect_false(meets(got - 1))
  }
  for (icc in c(0.05, 0.9)) {
    p <- prec_cluster(c(10, 501), icc = icc, unit_relvar = 1)
    expect_equal(
      unname(n_cluster(
        c(500, 50),
        icc = icc,
        cv = p$cv,
        stage_n = c(10, NA),
        unit_relvar = 1
      )$n[2]),
      501
    )
  }
})

test_that("a joint minimax search stops at a census it can reach", {
  tab <- data.frame(
    name = "y",
    p = 0.3,
    cv = 0.1,
    icc_1 = 0.05,
    region = c("a", "b"),
    N = 50,
    N_1 = 5
  )
  args <- NULL
  real <- .joint_whole_minimax
  local_mocked_bindings(.joint_whole_minimax = function(...) {
    args <<- list(...)
    real(...)
  })
  n_cluster(
    tab,
    stage_cost = c(100, 10),
    domains = "region",
    budget = 2000,
    allocation = "joint",
    fpc = "stage"
  )
  args[[5]] <- list(c(4, 10), c(4, 10))
  r <- do.call(real, args)
  expect_equal(r$ratio, 0)
  expect_identical(r$status, "optimal")
  expect_equal(r$trials, 1L)
})

## Korn-Graubard targets that cycle under a budget

## A Korn-Graubard target depends on the net size, so the budget solve
## repeats at each design found. On this table the designs alternated
## between 20 x 13 and 22 x 10 and the call stopped with an internal error.
## With domains the cycle check had no design key and no achieved cv, so it
## never fired. Oracle (rung 2): every whole design within the budget,
## scored by the worst ratio of its prec_cluster() margin to the requested
## one. Each domain repeats the table under its own budget.
test_that("a Korn-Graubard cycle under a budget returns the design nearest its targets", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.08, 0.50),
    moe = c(0.05, 0.05),
    icc_1 = c(0.15, 0.005),
    prop_method = c("beta", "wald"),
    df = c(10, NA)
  )
  fit <- n_cluster(ind, stage_cost = c(500, 20), budget = 15500)
  best <- c(Inf, NA, NA)
  for (n1 in 1:31) {
    for (take in seq_len(floor((15500 / n1 - 500) / 20))) {
      moe <- .quiet_lonely_psu(prec_cluster(
        transform(ind, n_1 = n1, take_2 = take),
        stage_cost = c(500, 20)
      ))$detail$.moe
      if (max(moe / 0.05) < best[1]) best <- c(max(moe / 0.05), n1, take)
    }
  }
  expect_equal(unname(fit$n), best[2:3])
  expect_lte(fit$cost, 15500)

  by_dom <- n_cluster(
    rbind(cbind(dom = "D1", ind), cbind(dom = "D2", ind)),
    stage_cost = c(500, 20),
    budget = 15500,
    domains = "dom"
  )
  op <- by_dom$domains
  expect_equal(op$stage_1, rep(best[2], 2))
  expect_equal(op$stage_2, rep(best[3], 2))
  expect_true(all(op$.cost <= 15500))
})

## A cycling domain beside a domain that settles was returned at the first
## pass, solved before any Korn-Graubard adjustment: the worst ratio pooled
## both domains, so the settled one tied every visited design. Oracle
## (rung 2): each domain's whole designs within its budget, scored by the
## worst ratio of its prec_cluster() margin to the requested one.
test_that("each domain settles its own Korn-Graubard cycle", {
  skip_on_cran()
  ind <- data.frame(
    dom = c("D1", "D1", "D2", "D2"),
    name = c("a", "b", "a", "b"),
    p = c(0.08, 0.50, 0.15, 0.45),
    moe = c(0.05, 0.05, 0.04, 0.05),
    icc_1 = c(0.15, 0.005, 0.08, 0.01),
    prop_method = c("beta", "wald", "beta", "wald"),
    df = c(10, NA, 8, NA)
  )
  fit <- n_cluster(
    ind,
    stage_cost = c(500, 20),
    budget = 15500,
    domains = "dom"
  )
  for (d in c("D1", "D2")) {
    rows <- ind[ind$dom == d, -1]
    best <- c(Inf, NA, NA)
    for (n1 in 1:31) {
      for (take in seq_len(floor((15500 / n1 - 500) / 20))) {
        moe <- .quiet_lonely_psu(prec_cluster(
          transform(rows, n_1 = n1, take_2 = take),
          stage_cost = c(500, 20)
        ))$detail$.moe
        if (max(moe / rows$moe) < best[1]) {
          best <- c(max(moe / rows$moe), n1, take)
        }
      }
    }
    op <- fit$domains[fit$domains$dom == d, ]
    expect_equal(c(op$stage_1, op$stage_2), best[2:3], info = d)
    alone <- n_cluster(rows, stage_cost = c(500, 20), budget = 15500)
    expect_equal(
      fit$continuous$detail$.cv_target[fit$detail$dom == d],
      alone$continuous$detail$.cv_target,
      info = d
    )
  }
})

test_that("a domain column named like a stage is an error", {
  tab <- data.frame(
    stage_1 = rep(c("N", "S"), each = 2),
    name = rep(c("y1", "y2"), 2),
    p = c(0.3, 0.5, 0.35, 0.45),
    cv = c(0.08, 0.06, 0.08, 0.06),
    icc_1 = 0.05
  )
  expect_error(
    n_cluster(tab, stage_cost = c(500, 50), domains = "stage_1"),
    "domain column(s) 'stage_1' are named like a stage of the design",
    fixed = TRUE
  )
  named <- n_cluster(
    tab,
    stage_cost = c(ea = 500, hh = 50),
    domains = "stage_1"
  )
  expect_identical(named$domains$stage_1, c("N", "S"))
  names(tab)[1] <- "ea"
  expect_error(
    n_cluster(tab, stage_cost = c(ea = 500, hh = 50), domains = "ea"),
    "domain column(s) 'ea' are named like a stage of the design",
    fixed = TRUE
  )
})

## Homogeneity of 0 and 1 at fixed takes

# Rung 2. At a take m, the design effect is 1 for icc = 0 and m for icc = 1.
test_that("fixed takes accept an icc of 0 and 1", {
  psus <- function(deff) ceiling(2 * deff / (0.05^2 * 10) - 1e-9)
  for (icc in c(0, 1)) {
    deff <- 1 + icc * 9
    fit <- n_cluster(stage_n = c(NA, 10), icc = icc, cv = 0.05, unit_relvar = 2)
    expect_equal(unname(fit$n), c(psus(deff), 10))
    expect_equal(fit$cv, sqrt(2 * deff / (psus(deff) * 10)))

    plan <- svyplan(stage_n = c(NA, 10), icc = icc, unit_relvar = 2)
    expect_equal(n_cluster(cv = 0.05, plan = plan)$n, fit$n)

    row <- data.frame(name = "x", p = 1 / 3, icc_1 = icc, cv = 0.05)
    several <- n_cluster(row, stage_n = c(NA, 10))
    expect_equal(unname(several$n), unname(fit$n))
  }
  three <- n_cluster(
    stage_n = c(NA, 4, 5),
    icc = c(0, 0.1),
    cv = 0.05,
    unit_relvar = 2
  )
  expect_equal(unname(three$n[1]), ceiling(2 * 1.4 / (0.05^2 * 20)))
})

test_that("a free take names the way to fix it when icc is 0", {
  expect_error(
    n_cluster(
      stage_n = c(50, NA),
      stage_cost = c(300, 40),
      icc = 0,
      cv = 0.05,
      unit_relvar = 2
    ),
    "Fix every take after the first stage with 'stage_n'"
  )
  plan <- svyplan(stage_cost = c(300, 40), icc = 0, unit_relvar = 2)
  expect_error(n_cluster(cv = 0.05, plan = plan), "to optimize a take")
})

## Design effect not due to clustering

# Rung 2. The variance is multiplied by the factor in closed form, with the
# correction of each stage when counts are given.
test_that("deff multiplies the variance of a cluster design", {
  cv2 <- function(a, b, deff, A = Inf, M = Inf) {
    2 * deff * (0.05 * (1 - a / A) + 0.95 * (1 - b / M) / b) / a
  }
  psus <- function(deff, ...) {
    a <- 1:400
    a[which(cv2(a, 10, deff, ...) <= 0.05^2 * (1 + 1e-9))[1]]
  }
  sized <- function(...) {
    n_cluster(stage_n = c(NA, 10), icc = 0.05, cv = 0.05, unit_relvar = 2, ...)
  }
  for (deff in c(0.8, 1.3, 2)) {
    fit <- sized(deff = deff)
    expect_equal(unname(fit$n), c(psus(deff), 10))
    expect_equal(fit$cv, sqrt(cv2(psus(deff), 10, deff)))
    expect_equal(prec_cluster(fit)$cv, fit$cv)
    expect_equal(n_cluster(prec_cluster(fit))$n, fit$n)
    expect_equal(as.double(design_effect(fit)), deff * 1.45)
    expect_equal(effective_n(fit), 2 / fit$cv^2)

    with_counts <- sized(deff = deff, N = c(200, 20000))
    expect_equal(with_counts$n[[1]], psus(deff, A = 200, M = 100))

    row <- data.frame(name = "y", p = 1 / 3, icc_1 = 0.05, cv = 0.05)
    several <- n_cluster(row, stage_n = c(NA, 10), deff = deff)
    expect_equal(unname(several$n), unname(fit$n))
    expect_equal(several$indicators$unit_relvar, 2)
    back <- prec_cluster(several)
    expect_equal(back$detail$.cv, fit$cv)
    expect_equal(n_cluster(back)$n, several$n)
  }
  grid <- data.frame(deff = c(1, 1.3))
  expect_equal(
    predict(sized(), grid)$.stage_1,
    vapply(grid$deff, psus, numeric(1))
  )
  row <- data.frame(name = "y", p = 1 / 3, icc_1 = 0.05, cv = 0.05)
  several <- n_cluster(row, stage_n = c(NA, 10), deff = 2)
  expect_equal(predict(several, grid)$.stage_1, predict(sized(), grid)$.stage_1)
  expect_equal(
    predict(several, data.frame(target_mult = 1))$.stage_1,
    several$n[[1]]
  )
})

test_that("a design effect with a clustering component is an error beside an icc", {
  cluster <- design_effect(icc = 0.05, take = 10)
  weights <- design_effect(weights = rep(1:3, 20))
  sized <- function(deff) {
    n_cluster(
      stage_n = c(NA, 10),
      icc = 0.05,
      cv = 0.05,
      unit_relvar = 2,
      deff = deff
    )
  }
  expect_error(sized(cluster), "'cluster' component")
  expect_equal(sized(weights)$n, sized(as.double(weights))$n)
  expect_error(
    prec_cluster(c(80, 10), icc = 0.05, unit_relvar = 2, deff = cluster),
    "'cluster' component"
  )
  frame <- data.frame(stratum = "a", N = 1e5, sd = 1, mean = 2)
  expect_no_error(n_alloc(frame, cv = 0.05, deff = cluster))
  frame[c("icc_1", "take_2")] <- list(0.05, 10)
  expect_error(n_alloc(frame, cv = 0.05, deff = cluster), "'cluster' component")
  frame$deff <- cluster
  expect_error(prec_alloc(frame, n = 500), "'cluster' component")
  total <- data.frame(name = "y", p = 0.3, cv = 0.1, deff = 1.8)
  expect_error(
    n_cluster(total, stage_n = c(NA, 10), deff = 1.3),
    "not both"
  )
})
