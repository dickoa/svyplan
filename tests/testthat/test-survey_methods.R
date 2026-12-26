test_that("SE and cv work via $ access (no survey needed)", {
  s1 <- n_prop(p = 0.3, moe = 0.05)
  expect_false(is.na(s1$continuous$se))
  expect_false(is.na(s1$continuous$cv))
  expect_false(is.na(s1$continuous$moe))

  p1 <- prec_prop(p = 0.3, n = 400)
  expect_false(is.na(p1$se))
  expect_false(is.na(p1$cv))

  c1 <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_true(is.na(c1$se))
  expect_false(is.na(c1$continuous$cv))
})

test_that("svyplan_n stores consistent precision measures", {
  s1 <- n_prop(p = 0.3, moe = 0.05)
  z <- qnorm(0.975)
  expect_equal(s1$continuous$moe, z * s1$continuous$se, tolerance = 1e-6)
  expect_equal(s1$continuous$cv, s1$continuous$se / 0.3, tolerance = 1e-6)
})

test_that("svyplan_n for mean stores consistent precision measures", {
  s1 <- n_mean(var = 100, moe = 2, mean = 50)
  z <- qnorm(0.975)
  expect_equal(s1$continuous$moe, z * s1$continuous$se, tolerance = 1e-6)
  expect_equal(s1$continuous$cv, s1$continuous$se / 50, tolerance = 1e-6)
})

test_that("svyplan_n for a mean result without mean gives NA cv", {
  s1 <- n_mean(var = 100, moe = 2)
  expect_false(is.na(s1$continuous$se))
  expect_false(is.na(s1$continuous$moe))
  expect_true(is.na(s1$continuous$cv))
})

test_that("svyplan_n for multi gives NA precision", {
  tgt <- data.frame(p = c(0.3, 0.5), moe = c(0.05, 0.05))
  s1 <- n_multi(tgt)
  expect_true(is.na(s1$se))
  expect_true(is.na(s1$moe))
  expect_true(is.na(s1$cv))
})

test_that("survey::SE and survey::cv work when survey is loaded", {
  skip_if_not_installed("survey")

  ## A fit is read at its integer solution, here 323 units.
  s1 <- n_prop(p = 0.3, moe = 0.05)
  expect_identical(s1$n, 323)
  expect_equal(survey::SE(s1), sqrt(0.3 * 0.7 / 323), tolerance = 1e-12)
  expect_equal(survey::cv(s1), sqrt(0.3 * 0.7 / 323) / 0.3, tolerance = 1e-12)

  p1 <- prec_prop(p = 0.3, n = 400)
  expect_equal(survey::SE(p1), p1$se)
  expect_equal(survey::cv(p1), p1$cv)

  c1 <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_true(is.na(survey::SE(c1)))
  expect_equal(survey::cv(c1), c1$cv)
  expect_equal(survey::cv(c1), prec_cluster(c1)$cv, tolerance = 1e-12)
})
