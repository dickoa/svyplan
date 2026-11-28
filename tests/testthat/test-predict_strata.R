test_that("predict returns factor with correct levels", {
  set.seed(1)
  x <- rlnorm(500, meanlog = 6, sdlog = 1.5)
  sb <- strata_bound(x, n_strata = 4, n = 100)
  f <- predict(sb, x)
  expect_s3_class(f, "factor")
  expect_equal(nlevels(f), 4L)
  expect_equal(length(f), length(x))
  expect_false(anyNA(f))
})

test_that("predict assigns all observations", {
  set.seed(12)
  x <- rlnorm(500, meanlog = 6, sdlog = 1.5)
  sb <- strata_bound(x, n_strata = 4, n = 100)
  f <- predict(sb, x)
  expect_equal(as.integer(table(f)), sb$strata$N)
})

test_that("predict accepts custom labels", {
  set.seed(123)
  x <- rlnorm(200, meanlog = 6, sdlog = 1.5)
  sb <- strata_bound(x, n_strata = 3, n = 60)
  labs <- c("Low", "Mid", "High")
  f <- predict(sb, x, labels = labs)
  expect_equal(levels(f), labs)
})

test_that("predict assigns out-of-range values to extreme strata", {
  set.seed(1920)
  x <- rlnorm(200, meanlog = 6, sdlog = 1.5)
  sb <- strata_bound(x, n_strata = 3, n = 60)
  newx <- c(-1, x, max(x) + 1e6)
  f <- predict(sb, newx)
  expect_false(anyNA(f))
  expect_equal(as.integer(f[1L]), 1L)
  expect_equal(as.integer(f[length(f)]), 3L)
})

test_that("predict works with new data of different length", {
  set.seed(1248)
  x <- rlnorm(500, meanlog = 6, sdlog = 1.5)
  sb <- strata_bound(x, n_strata = 4, n = 100)
  newx <- rlnorm(50, meanlog = 6, sdlog = 1.5)
  f <- predict(sb, newx)
  expect_equal(length(f), 50L)
  expect_equal(nlevels(f), 4L)
})

test_that("predict works with take_all stratum", {
  set.seed(3)
  x <- rlnorm(500, meanlog = 6, sdlog = 1.5)
  sb <- strata_bound(
    x,
    n_strata = 3,
    n = 80,
    take_all_above = quantile(x, 0.95)
  )
  f <- predict(sb, x)
  expect_equal(nlevels(f), 3L)
  expect_equal(length(f), length(x))
})

test_that("predict assigns equality at the threshold to the take-all stratum", {
  sb <- strata_bound(
    c(1:89, rep(90, 5), 91:100),
    n_strata = 3,
    n = 30,
    take_all_above = 90,
    method = "cumrootf"
  )
  assigned <- predict(sb, c(89, 90, 91))
  expect_equal(as.integer(assigned), c(2L, 3L, 3L))
})

test_that("predict validates inputs", {
  set.seed(4)
  x <- rlnorm(200, meanlog = 6, sdlog = 1.5)
  sb <- strata_bound(x, n_strata = 3, n = 60)
  expect_error(predict(sb, "text"), "numeric vector")
  expect_error(predict(sb, x, labels = c("A", "B")), "length 3")
})
