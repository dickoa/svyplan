## The two solutions of a cluster result

test_that("a cluster fit stores its integer solution in $integer", {
  fit <- n_cluster(c(500, 50), icc = 0.05, cv = 0.05, unit_relvar = 1)
  expect_null(fit[["operational"]])
  expect_named(
    fit$integer,
    c("n", "total_n", "cost", "cv", "search", "status"),
    ignore.order = TRUE
  )
  ## Rung 1: the whole sizes, their cost and their cv from the formulas
  k <- fit$integer$n[["stage_1"]]
  m <- fit$integer$n[["stage_2"]]
  expect_equal(fit$integer$total_n, k * m)
  expect_equal(fit$integer$cost, 500 * k + 50 * k * m)
  expect_equal(fit$integer$cv^2, 0.05 / k + 0.95 / (k * m), tolerance = 1e-12)
  expect_identical(fit$integer$status, fit$integer$search$status)
  expect_identical(as.integer(fit), fit$integer$n)
})

test_that("the integer cv of each indicator is its precision at the whole sizes", {
  tab <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.1),
    cv = c(0.1, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  fit <- n_cluster(tab, stage_cost = c(500, 50))
  ## Oracle: an assessment of the whole sizes given as numbers
  at_n <- prec_cluster(
    transform(tab, n_1 = fit$integer$n[[1L]], take_2 = fit$integer$n[[2L]])
  )
  expect_equal(fit$integer$detail$.cv, at_n$detail$.cv, tolerance = 1e-12)
  expect_equal(fit$integer$cv, max(at_n$detail$.cv), tolerance = 1e-12)
  ratio <- fit$integer$detail$.cv / fit$integer$detail$.cv_target
  expect_identical(fit$integer$detail$.binding, ratio == max(ratio))
  expect_identical(
    fit$integer$detail$name[fit$integer$detail$.binding],
    fit$integer$binding
  )
  expect_false(isTRUE(all.equal(fit$detail$.cv, fit$integer$detail$.cv)))
  expect_false(".cv_achieved" %in% names(fit$detail))
})

test_that("each domain's integer cv matches its row of $integer$domains", {
  tab <- data.frame(
    region = rep(c("N", "S"), each = 2),
    name = rep(c("a", "b"), 2),
    p = 0.3,
    cv = c(0.05, 0.0685, 0.05, 0.06),
    icc_1 = c(0.02, 0.2, 0.02, 0.2)
  )
  for (allocation in c("separate", "joint")) {
    fit <- suppressWarnings(n_cluster(
      tab,
      stage_cost = c(500, 50),
      domains = "region",
      budget = 1e5,
      allocation = allocation
    ))
    det <- fit$integer$detail
    worst <- tapply(det$.cv, det$region, max)
    dom <- fit$integer$domains
    expect_equal(dom$.cv, as.vector(worst[dom$region]), info = allocation)
    bind <- det$name[det$.binding]
    expect_identical(bind, dom$.binding, info = allocation)
  }
})

test_that("predict() reads one row per solution of a cluster fit", {
  fit <- n_cluster(c(500, 50), icc = 0.05, cv = 0.05, unit_relvar = 1)
  g <- predict(
    fit,
    data.frame(cv = 0.05),
    solution = c("integer", "continuous")
  )
  expect_named(
    g,
    c(
      "cv",
      ".solution",
      ".stage_1",
      ".stage_2",
      ".total_n",
      ".cv",
      ".cost",
      ".status",
      ".nodes"
    )
  )
  expect_identical(g$.solution, c("integer", "continuous"))
  expect_equal(c(g$.stage_1[1], g$.stage_2[1]), as.numeric(fit$integer$n))
  expect_equal(c(g$.stage_1[2], g$.stage_2[2]), unname(fit$n))
  expect_identical(g$.status, c(fit$integer$status, NA))
  expect_identical(is.na(g$.nodes), c(FALSE, TRUE))
  expect_identical(predict(fit, data.frame(cv = 0.05)), g[1, ])
})

test_that("prec_cluster() of a fit assesses the solution asked for", {
  fit <- n_cluster(c(500, 50), icc = 0.05, cv = 0.05, unit_relvar = 1)
  whole <- prec_cluster(fit)
  expect_identical(whole$params$solution, "integer")
  expect_equal(whole$cv, fit$integer$cv, tolerance = 1e-12)
  cont <- prec_cluster(fit, solution = "continuous")
  expect_equal(cont$cv, fit$cv, tolerance = 1e-12)
  expect_error(
    prec_cluster(fit, solution = "both"),
    "'solution' must be \"integer\" or \"continuous\""
  )
  expect_error(
    prec_cluster(fit, n = c(40, 10), solution = "continuous"),
    "only to sizes solved by a fit"
  )
})

test_that("a stage name that reads as a solution column is an error", {
  for (nm in c("status", "nodes", "solution")) {
    expect_error(
      n_cluster(
        stage_cost = setNames(c(500, 50), c("psu", nm)),
        icc = 0.05,
        cv = 0.05,
        unit_relvar = 1
      ),
      "stage names must differ from the columns of predict"
    )
  }
  fit <- n_cluster(
    stage_cost = c(psu = 500, hh_int = 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  expect_named(fit$n, c("psu", "hh_int"))
})
