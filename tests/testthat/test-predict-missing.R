## An NA in a prediction grid: an error before any refit, except in the
## columns where NA has a documented meaning

test_that("an NA without a meaning stops every method before any refit", {
  fd <- data.frame(
    stratum = c("Urban", "Rural"),
    N = c(2000, 3000),
    sd = c(12, 18),
    mean = c(55, 48)
  )
  strata <- data.frame(
    stratum = c("A", "B", "C"),
    share = c(0.5, 0.3, 0.2),
    sd = c(3, 8, 5),
    mean = c(10, 20, 15),
    unit_cost = c(20, 30, 40)
  )
  fj <- data.frame(
    stratum = c("A", "B"),
    N = c(600, 400),
    N_1 = c(20, 10),
    cost_1 = c(10, 12),
    cost_2 = c(1, 2)
  )
  mj <- data.frame(stratum = c("A", "B"), name = "y", p = 0.37, icc_1 = 0.3)
  cl <- function(...) {
    n_cluster(stage_cost = c(500, 50), icc = 0.05, unit_relvar = 1, ...)
  }
  cases <- list(
    `n_prop deff` = list(n_prop(p = 0.3, moe = 0.05), "deff", 1),
    `n_mean var` = list(n_mean(var = 100, moe = 2), "var", 100),
    `power_prop p2` = list(power_prop(p1 = 0.3, p2 = 0.4), "p2", 0.45),
    `n_multi target_mult` = list(
      n_multi(data.frame(name = c("a", "b"), p = c(0.3, 0.4), moe = 0.05)),
      "target_mult",
      1
    ),
    `n_alloc deff` = list(n_alloc(fd, cv = 0.05), "deff", 1),
    `n_alloc n` = list(n_alloc(fd, n = 100), "n", 100),
    `n_cluster icc` = list(cl(cv = 0.05), "icc", 0.05),
    `n_cluster budget` = list(cl(budget = 2e4), "budget", 2e4),
    `n_twophase resp_rate` = list(
      n_twophase(strata, phase1_cost = 1, budget = 4000),
      "resp_rate",
      0.8
    ),
    `n_alloc_joint deff` = list(
      suppressWarnings(n_alloc_joint(fj, mj, objective = "y", budget = 600)),
      "deff",
      1
    ),
    `prec_prop n` = list(prec_prop(p = 0.3, n = 400), "n", 400),
    `prec_alloc deff` = list(prec_alloc(n_alloc(fd, cv = 0.05)), "deff", 1)
  )
  seen <- character(0)
  for (label in names(cases)) {
    fit <- cases[[label]][[1]]
    col <- cases[[label]][[2]]
    ## Row 1 is valid, so a check after the refits would warn on row 2
    grid <- stats::setNames(data.frame(c(cases[[label]][[3]], NA)), col)
    expect_no_warning(expect_error(
      predict(fit, grid),
      sprintf("each row of newdata must give '%s'. Row 2 has NA", col),
      fixed = TRUE
    ))
    seen <- c(seen, label)
  }
  expect_setequal(seen, names(cases))
})

test_that("NaN reads as NA and several rows are named", {
  fit <- n_prop(p = 0.3, moe = 0.05)
  expect_error(
    predict(fit, data.frame(deff = c(1, NaN, NA))),
    "each row of newdata must give 'deff'. Rows 2 and 3 have NA",
    fixed = TRUE
  )
})

test_that("a fixed stage left NA in a cluster grid is optimized", {
  fit <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1,
    stage_n = c(NA, 10)
  )
  g <- predict(fit, data.frame(take_2 = c(NA, 10)), solution = "continuous")
  ## Rung 1: the optimal take of a two-stage design, sqrt(c1 / c2 * (1 - icc) / icc)
  expect_equal(g$.stage_2[1], sqrt(500 / 50 * 0.95 / 0.05), tolerance = 1e-6)
  expect_equal(g$.stage_2[2], 10)
  expect_equal(g$.cv, c(0.05, 0.05), tolerance = 1e-8)
})

test_that("n_phase1 = NA clears the fixed phase-1 size of a two-phase grid", {
  strata <- data.frame(
    stratum = c("A", "B", "C"),
    share = c(0.5, 0.3, 0.2),
    sd = c(3, 8, 5),
    mean = c(10, 20, 15),
    unit_cost = c(20, 30, 40)
  )
  fixed <- n_twophase(strata, phase1_cost = 1, budget = 4000, n_phase1 = 1500)
  free <- n_twophase(strata, phase1_cost = 1, budget = 4000)
  g <- predict(fixed, data.frame(n_phase1 = c(NA, 1500)))
  expect_equal(g$.n_phase1, c(free$integer$n[[1]], 1500))
  expect_equal(g$.cv[1], free$integer$cv, tolerance = 1e-10)
})
