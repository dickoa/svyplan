## The two solutions of an allocation result

strat_se <- function(N, sd, n) {
  W <- N / sum(N)
  sqrt(sum(W^2 * sd^2 / n * (1 - n / N)))
}

frame_e <- data.frame(
  stratum = c("A", "B", "C"),
  N = c(4000, 3000, 3000),
  sd = c(10, 15, 8),
  mean = c(50, 60, 55)
)

test_that("each solution's precision is the stratified formula at its sizes", {
  fit <- n_alloc(frame_e, n = 601)
  int <- fit
  expect_equal(int$detail$.n, round(int$detail$.n))
  expect_equal(int$n, sum(int$detail$.n))
  expect_equal(fit$continuous$n, sum(fit$continuous$detail$.n))
  expect_equal(
    int$se,
    strat_se(frame_e$N, frame_e$sd, int$detail$.n),
    tolerance = 1e-10
  )
  expect_equal(
    fit$continuous$se,
    strat_se(frame_e$N, frame_e$sd, fit$continuous$detail$.n),
    tolerance = 1e-10
  )
  expect_equal(int$detail$.weight, frame_e$N / int$detail$.n)
  expect_equal(
    fit$continuous$detail$.weight,
    frame_e$N / fit$continuous$detail$.n
  )
  expect_identical(as.integer(fit), as.integer(int$n))
})

test_that("both tables of a solution have the same columns", {
  fits <- list(
    n_alloc(frame_e, n = 601),
    n_alloc(
      transform(frame_e, N_1 = N / 20, take_2 = 10, icc_1 = 0.05),
      n = 600
    )
  )
  for (fit in fits) {
    expect_identical(names(fit$continuous$detail), names(fit$detail))
    both <- as.data.frame(fit, solution = c("integer", "continuous"))
    expect_identical(nrow(both), 2L * nrow(fit$continuous$detail))
    expect_identical(
      unique(both$.solution),
      c("integer", "continuous")
    )
    expect_false(any(c("n_int", "n_1_int", "take_2_int") %in% names(both)))
  }
})

test_that("prec_alloc() of a fit assesses the solution it names", {
  fit <- n_alloc(frame_e, n = 601)
  whole <- prec_alloc(fit)
  cont <- prec_alloc(fit, solution = "continuous")
  expect_equal(whole$se, fit$se, tolerance = 1e-12)
  expect_equal(cont$se, fit$continuous$se, tolerance = 1e-12)
  expect_identical(whole$params$solution, "integer")
  expect_identical(cont$params$solution, "continuous")
  expect_error(
    prec_alloc(fit, n = c(200, 200, 201), solution = "continuous"),
    "applies only to sizes solved by a fit"
  )
})

test_that("a cluster fit's integer solution uses whole PSU counts and takes", {
  cl <- transform(
    frame_e,
    N_1 = N / 20,
    take_2 = 10,
    icc_1 = 0.05,
    cost_1 = 50,
    cost_2 = 1
  )
  fit <- n_alloc(cl, n = 600)
  d <- fit$detail
  expect_equal(d$.n_1, round(d$.n_1))
  expect_equal(d$.n, d$.n_1 * d$.take_2)
  expect_true(all(is.na(fit$continuous$status)))
  expect_equal(prec_alloc(fit)$se, fit$se, tolerance = 1e-12)
})

test_that("status is optimal only where the rule is proved", {
  neyman <- n_alloc(frame_e, n = 601, alloc = "neyman")
  expect_identical(neyman$continuous$status, "optimal")
  expect_identical(neyman$status, "optimal")
  prop <- n_alloc(frame_e, n = 601, alloc = "proportional")
  expect_true(is.na(prop$continuous$status))
  expect_true(is.na(prop$status))
})

test_that("predict() rows of each solution match the stored solutions", {
  fit <- n_alloc(frame_e, n = 601)
  p <- predict(
    fit,
    data.frame(cv = 0.012),
    solution = c("integer", "continuous")
  )
  ref <- n_alloc(frame_e, cv = 0.012)
  expect_identical(p$.solution, c("integer", "continuous"))
  expect_equal(p$.n, c(ref$n, ref$continuous$n))
  expect_equal(p$.cv, c(ref$cv, ref$continuous$cv), tolerance = 1e-10)
})

test_that("prec_alloc_joint() of a fit assesses the solution it names", {
  frame <- data.frame(
    stratum = c("North urban", "North rural", "South urban"),
    region = c("North", "North", "South"),
    N = c(1000, 1800, 1200)
  )
  measures <- data.frame(
    stratum = frame$stratum,
    name = "coverage",
    p = c(0.5, 0.4, 0.6)
  )
  fit <- n_alloc_joint(
    frame,
    measures,
    targets = data.frame(name = "coverage", cv = 0.06)
  )
  whole <- prec_alloc_joint(fit)
  given <- prec_alloc_joint(
    frame,
    n = fit$detail$.n,
    measures = measures,
    targets = data.frame(name = "coverage", cv = 0.06)
  )
  expect_equal(whole$detail$.achieved, given$detail$.achieved)
  expect_equal(whole$detail$.achieved, fit$constraints$.achieved)
  cont <- prec_alloc_joint(fit, solution = "continuous")
  expect_equal(
    cont$detail$.achieved,
    fit$continuous$constraints$.achieved,
    tolerance = 1e-10
  )
  expect_error(
    prec_alloc_joint(fit, n = fit$detail$.n, solution = "integer"),
    "applies only to sizes solved by a fit"
  )
})
