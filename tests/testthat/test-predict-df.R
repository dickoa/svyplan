## predict() once dropped a 'df' the object was built with, reporting a
## normal interval for an object whose own interval used t. The two branches,
## predict.svyplan_n() and predict.svyplan_prec(), are covered separately.

test_that("predict on a sized mean keeps the object's own df", {
  obj <- n_mean(var = 4, mean = 10, cv = 0.05, df = 12)
  grid <- predict(obj, data.frame(deff = c(1, 1.5)), solution = "continuous")

  # At deff = 1 the row is the object.
  expect_equal(grid$.n[1L], obj$continuous$n, tolerance = 1e-10)
  expect_equal(grid$.moe[1L], obj$continuous$moe, tolerance = 1e-10)
  expect_equal(grid$.rmoe[1L], obj$continuous$rmoe, tolerance = 1e-10)
  expect_gt(grid$.moe[1L], qnorm(0.975) * grid$.se[1L])
  expect_equal(grid$.moe[1L], qt(0.975, 12) * grid$.se[1L], tolerance = 1e-10)
})

test_that("predict on a mean precision result keeps the object's own df", {
  obj <- prec_mean(var = 4, mean = 10, n = 200, df = 12)
  grid <- predict(obj, data.frame(n = c(200, 400)))

  expect_equal(grid$.se[1L], obj$se, tolerance = 1e-10)
  expect_equal(grid$.moe[1L], obj$moe, tolerance = 1e-10)
  expect_equal(grid$.moe[1L], qt(0.975, 12) * grid$.se[1L], tolerance = 1e-10)
  expect_gt(grid$.moe[1L], qnorm(0.975) * grid$.se[1L])
})

test_that("df can be varied in a mean grid, both directions", {
  sized <- n_mean(var = 4, mean = 10, moe = 0.5)
  by_df <- predict(
    sized,
    data.frame(df = c(3, 10, 1e6)),
    solution = "continuous"
  )
  expect_true(all(diff(by_df$.n) < 0))

  prec <- prec_mean(var = 4, mean = 10, n = 200)
  prec_df <- predict(prec, data.frame(df = c(3, 10, 1e6)))
  expect_length(prec_df$.moe, 3L)
  expect_true(all(diff(prec_df$.moe) < 0))
  expect_equal(prec_df$.se[1L], prec_df$.se[3L])
})

test_that("a mean without df is unaffected", {
  obj <- n_mean(var = 4, mean = 10, cv = 0.05)
  grid <- predict(obj, data.frame(deff = c(1, 1.5)), solution = "continuous")

  expect_equal(grid$.moe[1L], obj$continuous$moe, tolerance = 1e-10)
  expect_equal(grid$.moe[1L], qnorm(0.975) * grid$.se[1L], tolerance = 1e-10)
})

test_that("predict on a ratio keeps the object's own df, both directions", {
  sized <- n_ratio(
    r = 2,
    cv_num = 1.1,
    cv_den = 0.6,
    component_cor = 0.7,
    moe = 0.2,
    df = 12
  )
  grid <- predict(sized, data.frame(deff = c(1, 1.5)), solution = "continuous")
  expect_equal(grid$.n[1L], sized$continuous$n, tolerance = 1e-10)
  expect_equal(grid$.moe[1L], qt(0.975, 12) * grid$.se[1L], tolerance = 1e-10)

  prec <- prec_ratio(
    r = 2,
    n = 400,
    cv_num = 1.1,
    cv_den = 0.6,
    component_cor = 0.7,
    df = 12
  )
  prec_grid <- predict(prec, data.frame(n = c(400, 900)))
  expect_equal(prec_grid$.moe[1L], prec$moe, tolerance = 1e-10)
  expect_equal(
    prec_grid$.moe[1L],
    qt(0.975, 12) * prec_grid$.se[1L],
    tolerance = 1e-10
  )
})

test_that("predict on an allocation keeps the fit's df", {
  fr <- data.frame(N = c(5000, 3000), sd = c(2, 3), mean = 10)
  x <- n_alloc(fr, n = 200, df = 5)
  expect_equal(
    predict(x, data.frame(n = 200))$.moe,
    x$moe,
    tolerance = 1e-10
  )

  jf <- data.frame(stratum = c("A", "B"), N = c(50000, 30000))
  ms <- data.frame(stratum = c("A", "B"), name = "y", p = c(0.3, 0.4))
  tg <- data.frame(name = "y", moe = 0.03)
  floor_cost <- n_alloc_joint(
    jf,
    measures = ms,
    targets = tg,
    df = 5
  )$cost
  fit <- n_alloc_joint(
    jf,
    measures = ms,
    targets = tg,
    objective = "y",
    budget = 3 * floor_cost,
    df = 5
  )
  expect_equal(svyplan:::.budget_grid(fit, 3)[1], floor_cost)
  short <- suppressWarnings(predict(fit, data.frame(budget = floor_cost - 1)))
  expect_false(short$.feasible)
})

test_that("df can be varied for change, pooled and allocation results", {
  change <- n_change(p = c(0.3, 0.35), moe = 0.03, df = 30)
  res <- predict(change, data.frame(df = c(20, 40)), solution = "continuous")
  expect_equal(
    res$.n1,
    c(
      n_change(p = c(0.3, 0.35), moe = 0.03, df = 20)$continuous$n[1],
      n_change(p = c(0.3, 0.35), moe = 0.03, df = 40)$continuous$n[1]
    )
  )
  pooled <- n_pooled(p = 0.3, moe = 0.02, occasions = 3, df = 30)
  res <- predict(pooled, data.frame(df = c(20, 40)), solution = "continuous")
  expect_equal(
    res$.n,
    c(
      n_pooled(p = 0.3, moe = 0.02, occasions = 3, df = 20)$continuous$n,
      n_pooled(p = 0.3, moe = 0.02, occasions = 3, df = 40)$continuous$n
    )
  )
  f <- data.frame(stratum = c("a", "b"), N = c(1000, 2000), p = c(0.2, 0.4))
  alloc <- n_alloc(f, n = 500, df = 30)
  res <- predict(alloc, data.frame(df = c(5, 40)))
  expect_equal(
    res$.moe,
    c(
      n_alloc(f, n = 500, df = 5)$moe,
      n_alloc(f, n = 500, df = 40)$moe
    )
  )
  expect_equal(
    predict(alloc, data.frame(alpha = 0.05))$.moe,
    alloc$moe
  )
})

test_that("a joint grid reads df = NA as no df", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(30, 40, 50),
    unit_cost = c(1, 1, 2)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("a", "b"), each = 3),
    mean = 1,
    sd = c(1, 2, 4, 4, 2, 1)
  )
  fit <- n_alloc_joint(
    frame,
    measures,
    targets = data.frame(name = "a", moe = 0.7, df = 3)
  )
  plain <- n_alloc_joint(
    frame,
    measures,
    targets = data.frame(name = "a", moe = 0.7)
  )
  out <- predict(fit, data.frame(df = c(3, NA)))
  expect_equal(out$.n[2], plain$n, tolerance = 1e-10)
  expect_true(out$.feasible[2])
})
