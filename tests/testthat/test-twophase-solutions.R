## The two solutions of a two-phase result

tp_solution_frame <- data.frame(
  stratum = c("A", "B"),
  share = c(0.6, 0.4),
  sd = c(12, 25),
  mean = c(40, 70),
  unit_cost = c(2, 5),
  resp_rate = c(0.8, 0.7)
)

test_that("a two-phase fit holds its integer solution in its plain fields", {
  fit <- n_twophase(
    tp_solution_frame,
    cv = 0.02,
    phase1_cost = 1,
    resp_rate = 0.9
  )
  expect_null(fit[["operational"]])
  int <- fit
  n1 <- int$n[["n_phase1"]]
  take <- int$detail$.n_issued
  expect_identical(n1, round(n1))
  expect_identical(take, round(take))
  expect_equal(int$n[["n_phase2"]], sum(take))
  ## Rung 1: respondents and rates from the whole counts and the inputs
  expect_equal(
    int$responding,
    c(n_phase1 = 0.9 * n1, n_phase2 = sum(c(0.8, 0.7) * take))
  )
  expect_equal(int$detail$.n_resp, c(0.8, 0.7) * take)
  expect_equal(int$detail$.nu, take / (c(0.6, 0.4) * n1))
  expect_equal(int$cost, n1 + sum(c(2, 5) * take))
  ## Oracle: the assessment of a frame given the whole design by hand
  by_hand <- prec_twophase(
    transform(tp_solution_frame, nu = take / (share * n1)),
    n_phase1 = n1,
    phase1_cost = 1,
    resp_rate = 0.9
  )
  expect_equal(int$cv, by_hand$cv, tolerance = 1e-12)
  expect_identical(as.integer(fit), setNames(as.integer(int$n), names(int$n)))
  expect_false(any(
    c("nu", "n_issued", "n_int", "n_resp") %in% names(fit$continuous$detail)
  ))
})

test_that("the single-phase comparator holds its whole design in its plain fields", {
  fit <- n_twophase(tp_solution_frame, budget = 3000, phase1_cost = 1)
  s <- fit$single_phase
  expect_named(s$continuous, c("n", "cv", "cost"))
  expect_identical(s$n, floor(s$continuous$n + 1e-9))
  expect_equal(s$cost, s$n * sum(c(0.6, 0.4) * c(2, 5)))
  expect_lte(s$cost, 3000)
  expect_gt(s$cv, s$continuous$cv)
})

test_that("predict() reads one row per solution of a two-phase fit", {
  fit <- n_twophase(tp_solution_frame, cv = 0.02, phase1_cost = 1)
  g <- predict(
    fit,
    data.frame(cv = 0.02),
    solution = c("integer", "continuous")
  )
  expect_named(
    g,
    c(
      "cv",
      ".solution",
      ".n_phase1",
      ".n_phase2",
      ".cost",
      ".cv",
      ".status",
      ".n_issued"
    )
  )
  expect_identical(g$.solution, c("integer", "continuous"))
  expect_equal(c(g$.n_phase1[1], g$.n_phase2[1]), unname(fit$n))
  expect_equal(c(g$.n_phase1[2], g$.n_phase2[2]), unname(fit$continuous$n))
  expect_equal(g$.cost, c(fit$cost, fit$continuous$cost))
  expect_equal(g$.cv, c(fit$cv, fit$continuous$cv))
  expect_identical(g$.status, c(fit$status, fit$continuous$status))
  expect_equal(g$.n_issued[[1]], fit$detail$.n_issued)
  expect_equal(g$.n_issued[[2]], fit$continuous$detail$.n_issued)
  expect_identical(predict(fit, data.frame(cv = 0.02)), g[1, ])
})

test_that("assurance columns of a continuous row are NA", {
  fit <- n_twophase(
    tp_solution_frame,
    budget = 3000,
    phase1_cost = 1,
    assurance = 0.9
  )
  g <- predict(
    fit,
    data.frame(budget = 3000),
    solution = c("integer", "continuous")
  )
  expect_equal(g$.assured_phase1[1], fit$assured_phase1)
  expect_equal(g$.assured_phase2[1], sum(fit$assured))
  expect_true(all(is.na(unlist(g[2, grep("^[.]assured", names(g))]))))
})

test_that("as.data.frame() of a two-phase fit gives the table of a solution", {
  fit <- n_twophase(tp_solution_frame, cv = 0.02, phase1_cost = 1)
  both <- as.data.frame(fit, solution = c("integer", "continuous"))
  expect_identical(both$.solution, rep(c("integer", "continuous"), each = 2))
  expect_equal(both$.n_issued[1:2], fit$detail$.n_issued)
  expect_equal(both$.n_issued[3:4], fit$continuous$detail$.n_issued)
  expect_identical(which(names(both) == ".solution"), 7L)
})

test_that("prec_twophase() of a fit assesses the solution asked for", {
  fit <- n_twophase(tp_solution_frame, cv = 0.02, phase1_cost = 1)
  whole <- prec_twophase(fit)
  expect_identical(whole$params$solution, "integer")
  expect_equal(whole$cv, fit$cv, tolerance = 1e-12)
  expect_equal(whole$params$n_phase1, fit$n[["n_phase1"]])
  cont <- prec_twophase(fit, solution = "continuous")
  expect_identical(cont$params$solution, "continuous")
  expect_equal(cont$cv, fit$continuous$cv, tolerance = 1e-12)
  ## A given n_phase1 keeps the continuous rates
  n1 <- fit$n[["n_phase1"]]
  given <- prec_twophase(fit, n_phase1 = n1)
  expect_null(given$params$solution)
  expect_equal(given$detail$nu, fit$continuous$detail$.nu)
  expect_error(
    prec_twophase(fit, n_phase1 = n1, solution = "integer"),
    "only to sizes solved by a fit"
  )
  expect_error(
    prec_twophase(fit, solution = c("integer", "continuous")),
    "'solution' must be \"integer\" or \"continuous\""
  )
})
