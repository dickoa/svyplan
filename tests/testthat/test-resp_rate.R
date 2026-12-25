test_that("n_prop resp_rate inflates sample size", {
  base <- n_prop(p = 0.3, moe = 0.05)
  rr <- n_prop(p = 0.3, moe = 0.05, resp_rate = 0.8)
  expect_equal(rr$continuous$n, base$continuous$n / 0.8, tolerance = 1e-6)
  expect_equal(rr$params$resp_rate, 0.8)
})

test_that("n_prop resp_rate = 1 gives same result", {
  base <- n_prop(p = 0.3, moe = 0.05)
  rr <- n_prop(p = 0.3, moe = 0.05, resp_rate = 1)
  expect_equal(rr$continuous$n, base$continuous$n, tolerance = 1e-6)
})

test_that("n_mean resp_rate inflates sample size", {
  base <- n_mean(var = 100, moe = 2)
  rr <- n_mean(var = 100, moe = 2, resp_rate = 0.8)
  expect_equal(rr$continuous$n, base$continuous$n / 0.8, tolerance = 1e-6)
})

test_that("n_cluster stage-1 resp_rate inflates stage-1 in CV mode", {
  base <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  rr <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    resp_rate = c(0.8, 1),
    unit_relvar = 1
  )
  expect_equal(rr$continuous$n[1], base$continuous$n[1] / 0.8, tolerance = 1e-6)
  expect_equal(
    unname(rr$continuous$n[2]),
    unname(base$continuous$n[2]),
    tolerance = 1e-6
  )
})

test_that("power_prop resp_rate works for solve-n", {
  base <- power_prop(p1 = 0.3, p2 = 0.35, n = NULL, power = 0.8)
  rr <- power_prop(p1 = 0.3, p2 = 0.35, n = NULL, power = 0.8, resp_rate = 0.8)
  expect_equal(rr$continuous$n, base$continuous$n / 0.8, tolerance = 1e-6)
})

test_that("power_mean resp_rate works for solve-n", {
  base <- power_mean(effect = 5, var = 100, n = NULL, power = 0.8)
  rr <- power_mean(
    effect = 5,
    var = 100,
    n = NULL,
    power = 0.8,
    resp_rate = 0.8
  )
  expect_equal(rr$continuous$n, base$continuous$n / 0.8, tolerance = 1e-6)
})

test_that("resp_rate validation works", {
  expect_error(n_prop(p = 0.3, moe = 0.05, resp_rate = 0), "resp_rate")
  expect_error(n_prop(p = 0.3, moe = 0.05, resp_rate = 1.5), "resp_rate")
  expect_error(n_prop(p = 0.3, moe = 0.05, resp_rate = -0.1), "resp_rate")
  expect_error(n_prop(p = 0.3, moe = 0.05, resp_rate = NA), "resp_rate")
})

test_that("print shows net when resp_rate < 1", {
  result <- n_prop(p = 0.3, moe = 0.05, resp_rate = 0.8)
  out <- capture.output(print(result))
  expect_true("  expected respondents  323.2" %in% out)
  expect_true(any(grepl("resp_rate = 0.8", out, fixed = TRUE)))
})

test_that("single-size print labels gross n and handles large finite counts", {
  result <- n_prop(p = 0.5, moe = 0.05, deff = 1.8, resp_rate = 0.1)
  out <- capture.output(print(result))
  expect_true("  n                     6915" %in% out)
  expect_true("  expected respondents  691.5" %in% out)

  huge <- n_prop(p = 0.5, moe = 0.05, resp_rate = 1e-9)
  expect_no_error(capture.output(print(huge)))
})

test_that("print hides net when resp_rate = 1", {
  result <- n_prop(p = 0.3, moe = 0.05)
  out <- capture.output(print(result))
  expect_false(any(grepl("respondents", out)))
})

test_that("resp_rate near boundary (0.01) inflates heavily", {
  base <- n_prop(p = 0.3, moe = 0.05)
  rr <- n_prop(p = 0.3, moe = 0.05, resp_rate = 0.01)
  expect_equal(rr$continuous$n, base$continuous$n / 0.01, tolerance = 1e-6)
})

test_that("resp_rate = 0.99 barely inflates", {
  base <- n_prop(p = 0.3, moe = 0.05)
  rr <- n_prop(p = 0.3, moe = 0.05, resp_rate = 0.99)
  expect_equal(rr$continuous$n, base$continuous$n / 0.99, tolerance = 1e-6)
  expect_true(abs(rr$continuous$n - base$continuous$n) < 5)
})

test_that("n_multi accepts a scalar response-rate default", {
  indicators <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.5),
    moe = c(0.05, 0.04)
  )
  scalar <- n_multi(indicators, resp_rate = 0.8)
  column <- n_multi(transform(indicators, resp_rate = 0.8))
  expect_equal(scalar$continuous$n, column$continuous$n)
  expect_equal(scalar$continuous$detail$.n, column$continuous$detail$.n)
  expect_equal(scalar$indicators$resp_rate, c(0.8, 0.8))
})

test_that("multi response-rate columns override the scalar row by row", {
  indicators <- data.frame(
    p = c(0.3, 0.5),
    moe = c(0.05, 0.04),
    resp_rate = c(0.6, NA)
  )
  result <- n_multi(indicators, resp_rate = 0.8)
  expect_equal(result$indicators$resp_rate, c(0.6, 0.8))
  expect_equal(
    result$continuous$detail$.n,
    c(
      n_prop(0.3, moe = 0.05, resp_rate = 0.6)$continuous$n,
      n_prop(0.5, moe = 0.04, resp_rate = 0.8)$continuous$n
    )
  )
})

test_that("prec_multi accepts response rate directly and through a plan", {
  indicators <- data.frame(p = c(0.3, 0.5), n = c(500, 500))
  direct <- prec_multi(indicators, resp_rate = 0.8)
  column <- prec_multi(transform(indicators, resp_rate = 0.8))
  planned <- prec_multi(indicators, plan = svyplan(resp_rate = 0.8))
  expect_equal(direct$detail, column$detail)
  expect_equal(planned$detail, column$detail)

  sized <- n_multi(
    transform(indicators, n = NULL, moe = c(0.05, 0.04)),
    plan = svyplan(resp_rate = 0.8)
  )
  expect_equal(sized$indicators$resp_rate, c(0.8, 0.8))
})

test_that("multi round trips can override the response rate", {
  sized <- n_multi(data.frame(p = 0.3, moe = 0.05), resp_rate = 0.8)
  precision <- prec_multi(sized, resp_rate = 0.5)
  expect_equal(precision$params$indicators$resp_rate, 0.5)
  expect_gt(precision$detail$.moe, 0.05)

  resized <- n_multi(precision, resp_rate = 0.9)
  expect_equal(resized$indicators$resp_rate, 0.9)
})

test_that("multi-cluster scalar stage rates match indicator columns", {
  indicators <- data.frame(p = 0.3, cv = 0.1, icc_1 = 0.05)
  direct <- n_cluster(
    indicators,
    stage_cost = c(500, 50),
    resp_rate = c(0.9, 0.8)
  )
  column <- n_cluster(
    transform(indicators, resp_rate_1 = 0.9, resp_rate = 0.8),
    stage_cost = c(500, 50)
  )
  expect_equal(direct$continuous$n, column$continuous$n)
  expect_equal(direct$continuous$total_n, column$continuous$total_n)

  achieved <- prec_cluster(
    data.frame(p = 0.3, n_1 = 40, take_2 = 10, icc_1 = 0.05),
    resp_rate = c(0.9, 0.8)
  )
  achieved_column <- prec_cluster(data.frame(
    p = 0.3,
    n_1 = 40,
    take_2 = 10,
    icc_1 = 0.05,
    resp_rate_1 = 0.9,
    resp_rate = 0.8
  ))
  expect_setequal(names(achieved$detail), names(achieved_column$detail))
  expect_equal(
    achieved$detail[names(achieved_column$detail)],
    achieved_column$detail
  )
})

test_that("multi-cluster validates every stage response rate", {
  three_stage <- data.frame(
    p = 0.3,
    cv = 0.1,
    icc_1 = 0.05,
    icc_2 = 0.1
  )
  for (rate in c("resp_rate_1", "resp_rate_2", "resp_rate")) {
    bad <- three_stage
    bad[[rate]] <- 0
    expect_error(
      n_cluster(bad, stage_cost = c(500, 100, 50)),
      paste0("'", rate, "' values must be in")
    )
  }

  expect_error(
    prec_cluster(data.frame(
      p = 0.3,
      n_1 = 20,
      take_2 = 10,
      icc_1 = 0.05,
      resp_rate_1 = 0
    )),
    "'resp_rate_1' values must be in"
  )
  expect_error(
    n_cluster(
      data.frame(p = 0.3, cv = 0.1, icc_1 = 0.05),
      stage_cost = c(500, 50),
      resp_rate = c(1, 0.9, 1)
    ),
    "resp_rate"
  )
})

test_that("prec_prop resp_rate deflates effective n", {
  base <- prec_prop(p = 0.3, n = 400)
  rr <- prec_prop(p = 0.3, n = 400, resp_rate = 0.8)
  expect_true(rr$se > base$se)
  n_eff_base <- 400
  n_eff_rr <- 400 * 0.8
  expect_equal(rr$se / base$se, sqrt(n_eff_base / n_eff_rr), tolerance = 1e-6)
})

test_that("prec_mean resp_rate deflates effective n", {
  base <- prec_mean(var = 100, n = 400)
  rr <- prec_mean(var = 100, n = 400, resp_rate = 0.8)
  expect_true(rr$se > base$se)
  expect_equal(rr$se / base$se, sqrt(1 / 0.8), tolerance = 1e-6)
})

test_that("n_prop and prec_prop round-trip with resp_rate", {
  s <- n_prop(p = 0.3, moe = 0.05, resp_rate = 0.8)
  p <- prec_prop(p = 0.3, n = s$continuous$n, resp_rate = 0.8)
  expect_equal(p$moe, 0.05, tolerance = 1e-6)
})

test_that("n_mean and prec_mean round-trip with resp_rate", {
  s <- n_mean(var = 100, moe = 2, resp_rate = 0.8)
  p <- prec_mean(var = 100, n = s$continuous$n, resp_rate = 0.8)
  expect_equal(p$moe, 2, tolerance = 1e-6)
})

test_that("resp_rate interacts correctly with deff", {
  base <- n_prop(p = 0.3, moe = 0.05)
  both <- n_prop(p = 0.3, moe = 0.05, deff = 2, resp_rate = 0.8)
  expect_equal(both$continuous$n, base$continuous$n * 2 / 0.8, tolerance = 1e-6)
})

test_that("resp_rate interacts correctly with FPC", {
  s1 <- n_prop(p = 0.3, moe = 0.05, N = 1000)
  s2 <- n_prop(p = 0.3, moe = 0.05, N = 1000, resp_rate = 0.8)
  expect_equal(s2$continuous$n, s1$continuous$n / 0.8, tolerance = 1e-6)
})

test_that("power_prop resp_rate works for solve-power", {
  base <- power_prop(p1 = 0.3, p2 = 0.35, n = 500, power = NULL)
  rr <- power_prop(p1 = 0.3, p2 = 0.35, n = 500, power = NULL, resp_rate = 0.8)
  expect_true(rr$power < base$power)
})

## Stage-specific response rates: the cluster family names its stage

test_that("the cluster family's two rates act at different stages", {
  base <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  psu <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    resp_rate = c(0.8, 1),
    unit_relvar = 1
  )
  unit <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    resp_rate = 0.8,
    unit_relvar = 1
  )

  # Losing whole PSUs is a pure sample-size loss: the take is unchanged and
  # stage 1 is inflated to cover it.
  expect_equal(
    unname(psu$continuous$n[["stage_2"]]),
    unname(base$continuous$n[["stage_2"]]),
    tolerance = 1e-9
  )
  expect_equal(
    unname(psu$continuous$n[["stage_1"]]),
    unname(base$continuous$n[["stage_1"]]) / 0.8,
    tolerance = 1e-9
  )

  # Losing ultimate units shrinks the realized cluster and so moves the
  # cost-optimal take itself; the two are not interchangeable.
  expect_false(isTRUE(all.equal(
    unname(unit$continuous$n[["stage_2"]]),
    unname(base$continuous$n[["stage_2"]])
  )))
  expect_false(isTRUE(all.equal(
    unname(unit$continuous$n[["stage_1"]]),
    unname(psu$continuous$n[["stage_1"]])
  )))
})

test_that("stage columns are an error where the design has no such stage", {
  # A single-stage design has no PSU or SSU stage to lose units at.
  tg2 <- data.frame(
    name = c("a", "b"),
    p = c(0.30, 0.10),
    moe = c(0.05, 0.05),
    resp_rate_1 = c(0.5, 0.9)
  )
  expect_error(n_multi(tg2), "stages this design does not have")
  expect_error(
    prec_multi(transform(tg2, moe = NULL, n = 500)),
    "stages this design does not have"
  )

  # A 2-stage cluster design has no SSU stage; those units are the ultimate
  # ones, so their nonresponse is 'resp_rate'.
  tg3 <- data.frame(
    name = c("a", "b"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    resp_rate_2 = c(0.9, 0.9)
  )
  expect_error(
    n_cluster(tg3, stage_cost = c(500, 50)),
    "not applicable for 2-stage"
  )
  expect_error(
    prec_cluster(transform(tg3, cv = NULL, n_1 = 50, take_2 = 10)),
    "not applicable for 2-stage"
  )
})

test_that("a cluster frame's two rates act at different stages", {
  base <- data.frame(name = "a", p = 0.30, cv = 0.10, icc_1 = 0.02)
  psu <- transform(base, resp_rate_1 = 0.8)
  unit <- transform(base, resp_rate = 0.8)

  r0 <- n_cluster(base, stage_cost = c(500, 50))
  r1 <- n_cluster(psu, stage_cost = c(500, 50))
  r2 <- n_cluster(unit, stage_cost = c(500, 50))

  expect_equal(
    unname(r1$continuous$n[["stage_2"]]),
    unname(r0$continuous$n[["stage_2"]]),
    tolerance = 1e-9
  )
  expect_false(isTRUE(all.equal(
    unname(r2$continuous$n[["stage_2"]]),
    unname(r0$continuous$n[["stage_2"]])
  )))
})

test_that("stage resp_rate validation names the argument in error", {
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      resp_rate = c(0, 1),
      unit_relvar = 1
    ),
    "resp_rate"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      resp_rate = c(1.5, 1),
      unit_relvar = 1
    ),
    "resp_rate"
  )
})

test_that("a plan passes stage resp_rate to the cluster family", {
  plan <- svyplan(
    stage_cost = c(500, 50),
    icc = 0.05,
    resp_rate = c(0.85, 1),
    unit_relvar = 1
  )
  expect_equal(plan$defaults$resp_rate, c(0.85, 1))
  expect_equal(
    n_cluster(cv = 0.05, plan = plan)$continuous$n,
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      resp_rate = c(0.85, 1),
      unit_relvar = 1
    )$continuous$n
  )
  expect_error(svyplan(resp_rate = c(0, 1)), "resp_rate")
})

test_that("the three stage rates enter the CV where decision 7 derives them", {
  V <- 1.5
  k1 <- 1
  k2 <- 1
  d1 <- 0.03
  d2 <- 0.10
  r1 <- 0.95
  r2 <- 0.90
  r3 <- 0.85
  a <- 200
  m <- 25
  q <- 2

  got <- prec_cluster(
    n = c(a, m, q),
    icc = c(d1, d2),
    unit_relvar = V,
    var_ratio = c(k1, k2),
    resp_rate = c(r1, r2, r3)
  )$cv
  mr <- m * r2
  qr <- q * r3
  manual <- sqrt(
    V * k1 * d1 / (a * r1) + V * k2 * (1 + d2 * (qr - 1)) / (a * r1 * mr * qr)
  )
  expect_equal(got, manual, tolerance = 1e-12)

  # Lumping the two later rates into the PSU rate is the error the split
  # exists to prevent: it is conservative but wrong, by about 5 percent here.
  lumped <- prec_cluster(
    n = c(a, m, q),
    icc = c(d1, d2),
    unit_relvar = V,
    var_ratio = c(k1, k2),
    resp_rate = c(r1 * r2 * r3, 1, 1)
  )$cv
  expect_gt(lumped, got)
  expect_gt(lumped / got, 1.03)
})

test_that("the cost-optimal take follows sqrt(C1(1-icc)/(C2 icc r))", {
  C1 <- 500
  C2 <- 50
  icc <- 0.05
  for (r in c(1, 0.9, 0.8, 0.6)) {
    got <- n_cluster(
      stage_cost = c(C1, C2),
      icc = icc,
      cv = 0.05,
      resp_rate = r,
      unit_relvar = 1
    )$continuous$n[["stage_2"]]
    expect_equal(
      unname(got),
      sqrt(C1 * (1 - icc) / (C2 * icc * r)),
      tolerance = 1e-9
    )
  }

  # stage-1 resp_rate is a pure 1/n_1 factor and must not move the take.
  base <- n_cluster(
    stage_cost = c(C1, C2),
    icc = icc,
    cv = 0.05,
    unit_relvar = 1
  )
  psu <- n_cluster(
    stage_cost = c(C1, C2),
    icc = icc,
    cv = 0.05,
    resp_rate = c(0.7, 1),
    unit_relvar = 1
  )
  expect_equal(
    unname(psu$continuous$n[["stage_2"]]),
    unname(base$continuous$n[["stage_2"]]),
    tolerance = 1e-12
  )
  expect_equal(
    unname(psu$continuous$n[["stage_1"]]),
    unname(base$continuous$n[["stage_1"]]) / 0.7,
    tolerance = 1e-9
  )
})

test_that("cost is charged on the gross take and n stays gross", {
  C1 <- 500
  C2 <- 50
  res <- n_cluster(
    stage_cost = c(C1, C2),
    icc = 0.05,
    cv = 0.05,
    resp_rate = 0.8,
    unit_relvar = 1
  )
  a <- res$continuous$n[["stage_1"]]
  m <- res$continuous$n[["stage_2"]]
  expect_equal(res$continuous$cost, a * (C1 + C2 * m), tolerance = 1e-8)
  expect_equal(res$continuous$total_n, a * m, tolerance = 1e-9)

  # and the operational design pays for whole issued units
  op <- res
  expect_equal(
    op$cost,
    op$n[["stage_1"]] * (C1 + C2 * op$n[["stage_2"]]),
    tolerance = 1e-8
  )
})

test_that("n_alloc rebuilds its inflation factor from the responding take", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(50000, 60000),
    sd = c(10, 12),
    icc_1 = c(0.05, 0.05),
    cost_1 = c(500, 500),
    cost_2 = c(10, 10)
  )
  base <- n_alloc(fr, n = 2000)$continuous$detail$.take_2
  unit <- n_alloc(
    transform(fr, resp_rate = 0.8),
    n = 2000
  )$continuous$detail$.take_2
  psu <- n_alloc(
    transform(fr, resp_rate_1 = 0.8),
    n = 2000
  )$continuous$detail$.take_2

  expect_equal(
    unname(unit[1]),
    sqrt(500 / 10 * (1 - 0.05) / (0.05 * 0.8)),
    tolerance = 1e-9
  )
  expect_equal(psu, base, tolerance = 1e-12)
})

test_that("the stratum SD is inflated by the responding take, not the issued one", {
  # Takes are fixed, so the take is not the channel here. The strata differ
  # only in response, so their realized cluster sizes differ and the
  # clustering penalty must differ with them; using the gross take would
  # inflate both alike and misallocate between them.
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(50000, 60000),
    sd = c(10, 10),
    icc_1 = c(0.05, 0.05),
    take_2 = c(20, 20),
    resp_rate = c(0.5, 1.0)
  )
  res <- n_alloc(fr, n = 2000)

  # Stratum A realizes clusters of 10 and B of 20, so A suffers less
  # clustering per issued unit and takes the larger share.
  expect_gt(res$continuous$detail$.n[1], res$continuous$detail$.n[2])

  # The decisive check: the cluster frame must match an element-level frame
  # whose SDs are inflated by hand at the *responding* take. Using the issued
  # take instead inflates both strata alike and misallocates between them.
  rates <- c(0.5, 1.0)
  equivalent <- n_alloc(
    data.frame(
      stratum = c("A", "B"),
      N = c(50000, 60000),
      sd = 10 * sqrt(1 + 0.05 * (20 * rates - 1)),
      resp_rate = rates
    ),
    n = 2000
  )
  expect_equal(
    res$continuous$detail$.n,
    equivalent$continuous$detail$.n,
    tolerance = 1e-10
  )
  expect_equal(res$continuous$se, equivalent$continuous$se, tolerance = 1e-12)
})

test_that("an expected take below one unit is an error", {
  err <- tryCatch(
    n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      stage_n = c(NA, 1),
      resp_rate = 0.4,
      unit_relvar = 1
    ),
    error = conditionMessage
  )
  expect_match(err, "expected-take planning approximation is unsupported")
  # It says the approximation is unsupported, not that the design is invalid.
  expect_false(grepl("invalid|impossible", err))
})

test_that("effective_n nets every stage a cluster design loses units at", {
  plan <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.02, 0.05),
    cv = 0.05,
    resp_rate = c(0.95, 0.9, 0.85),
    unit_relvar = 1
  )
  expect_equal(
    as.double(effective_n(plan, solution = "continuous")),
    plan$continuous$total_n *
      (0.95 * 0.9 * 0.85) /
      as.double(design_effect(plan, solution = "continuous")),
    tolerance = 1e-8
  )
})

test_that("a plan and predict() pass every stage rate", {
  plan <- svyplan(
    stage_cost = c(500, 100, 50),
    icc = c(0.02, 0.05),
    resp_rate = c(0.95, 0.9, 0.85),
    unit_relvar = 1
  )
  expect_equal(
    n_cluster(cv = 0.05, plan = plan)$continuous$n,
    n_cluster(
      stage_cost = c(500, 100, 50),
      icc = c(0.02, 0.05),
      cv = 0.05,
      resp_rate = c(0.95, 0.9, 0.85),
      unit_relvar = 1
    )$continuous$n
  )

  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  grid <- predict(
    x,
    data.frame(resp_rate = c(1, 0.8, 0.6)),
    solution = "continuous"
  )
  expect_equal(nrow(grid), 3L)
  expect_true(all(diff(grid$.stage_2) > 0))
})
