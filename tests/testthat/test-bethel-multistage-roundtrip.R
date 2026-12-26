test_that("the fixed-take precision of both solutions round-trips", {
  for (stages in 2:3) {
    z <- .bethel_multistage_fixture(stages)
    fit <- n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      fpc = "unit"
    )
    continuous <- prec_alloc_joint(fit, solution = "continuous")
    operational <- prec_alloc_joint(fit, n = fit$detail$.n)
    expect_equal(prec_alloc_joint(fit)$detail, operational$detail)

    expect_equal(
      continuous$detail$.achieved,
      fit$continuous$constraints$.achieved
    )
    expect_equal(
      operational$detail$.achieved,
      fit$constraints$.achieved
    )
    expect_equal(continuous$params$achieved$n, sum(fit$continuous$detail$.n))
    expect_equal(operational$params$achieved$n, sum(fit$detail$.n))
  }
})

test_that("named ultimate-unit allocations convert to whole PSU counts", {
  z <- .bethel_multistage_fixture(3L)
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    fpc = "unit"
  )
  n <- setNames(fit$detail$.n, fit$detail$stratum)
  direct <- prec_alloc_joint(fit, n = n)
  reordered <- prec_alloc_joint(fit, n = n[rev(names(n))])
  expect_equal(direct$detail$.achieved, reordered$detail$.achieved)

  bad <- n
  bad[1] <- bad[1] + 1
  expect_error(
    prec_alloc_joint(fit, n = bad),
    "whole number of PSUs"
  )
})

test_that("fixed-take precision inverts to the same continuous allocation", {
  for (stages in 2:3) {
    z <- .bethel_multistage_fixture(stages)
    first <- n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      fpc = "unit"
    )
    second <- n_alloc_joint(prec_alloc_joint(first, solution = "continuous"))
    expect_equal(
      second$continuous$detail$.n_1,
      first$continuous$detail$.n_1,
      tolerance = 1e-5
    )
    expect_equal(
      second$params$achieved$cost,
      first$params$achieved$cost,
      tolerance = 1e-6
    )
  }
})
