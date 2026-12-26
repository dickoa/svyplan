## B0. Inputs predict() reads and the stage names it writes

test_that("a newdata column with several columns is an error", {
  x <- n_prop(p = 0.3, moe = 0.05)
  nd <- data.frame(alpha = c(0.05, 0.10))
  nd$deff <- matrix(c(1, 2, 3, 4), 2)
  expect_error(predict(x, nd), "deff. has several columns")

  cl <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  nd <- data.frame(id = 1:2)
  nd$cv <- matrix(c(0.05, 0.04, 0.03, 0.02), 2)
  nd$id <- NULL
  expect_error(predict(cl, nd), "cv. has several columns")

  ## A one-column matrix holds one value per row and gives the vector result
  one <- data.frame(alpha = c(0.05, 0.10))
  one$deff <- matrix(c(1, 2), 2)
  expect_equal(
    predict(x, one)$.n,
    predict(x, data.frame(alpha = c(0.05, 0.10), deff = c(1, 2)))$.n
  )
})

test_that("a stage name that predict() reads or writes is an error", {
  reserved <- c(
    "total_n",
    "cost",
    "cv",
    "budget",
    ".nodes",
    "n_1",
    "cost_1",
    "status",
    "solution"
  )
  for (nm in reserved) {
    expect_error(
      n_cluster(
        stage_cost = setNames(c(500, 50), c("psu", nm)),
        icc = 0.05,
        cv = 0.05,
        unit_relvar = 1
      ),
      "stage names must differ",
      label = nm
    )
  }
  ind <- data.frame(name = "y", p = 0.3, cv = 0.1, icc_1 = 0.02)
  expect_error(
    n_cluster(ind, stage_cost = c(psu = 500, cost = 50)),
    "stage names must differ"
  )
  ## The complete numbered form only orders the stages
  fit <- n_cluster(
    stage_cost = c(cost_2 = 50, cost_1 = 500),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  expect_named(fit$continuous$n, c("stage_1", "stage_2"))
})

test_that("predict() keeps the fitted spelling of stage names", {
  cl <- n_cluster(
    stage_cost = c(`my psu` = 500, hh = 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  res <- predict(cl, data.frame(cv = c(0.05, 0.04)), solution = "continuous")
  expect_identical(names(res)[3:4], c(".my psu", ".hh"))
  ## Oracle: the fit at the same target (another route through the solver)
  expect_equal(
    unlist(res[1, c(".my psu", ".hh")]),
    cl$continuous$n,
    tolerance = 1e-10,
    ignore_attr = TRUE
  )

  tab <- data.frame(
    name = c("y", "z"),
    p = c(0.3, 0.2),
    cv = c(0.05, 0.08),
    icc_1 = 0.05
  )
  multi <- n_cluster(tab, stage_cost = c(`my psu` = 500, hh = 50))
  expect_identical(
    names(predict(multi, data.frame(target_mult = 1)))[3:4],
    c(".my psu", ".hh")
  )

  local_mocked_bindings(n_cluster.default = function(...) {
    stop(structure(
      list(message = "no design", call = NULL),
      class = c("svyplan_error_search_limit", "error", "condition")
    ))
  })
  stopped <- predict(cl, data.frame(cv = 0.05))
  expect_identical(stopped$.status, "unknown")
  expect_identical(names(stopped), names(res))
})

## B1. Precision targets that differ by row

test_that("a proportion grid takes one precision target per row", {
  ## Oracle: n = p q / s^2 for the standard error s each target requires
  p <- 0.078
  z <- qnorm(0.975)
  fit <- n_prop(p = p, cv = 0.1)
  grid <- data.frame(
    cv = c(0.1, NA, NA),
    moe = c(NA, 0.02, NA),
    rmoe = c(NA, NA, 0.1)
  )
  res <- predict(fit, grid, solution = "continuous")
  s <- c(0.1 * p, 0.02 / z, 0.1 * p / z)
  expect_equal(res$.n, p * (1 - p) / s^2, tolerance = 1e-10)
  expect_equal(res$.se, s, tolerance = 1e-10)
  expect_equal(res$.cv, s / p, tolerance = 1e-10)
  expect_equal(res$.moe, z * s, tolerance = 1e-10)
  expect_equal(res$.rmoe, z * s / p, tolerance = 1e-10)
  expect_identical(res[names(grid)], grid)
  expect_named(
    res,
    c("cv", "moe", "rmoe", ".solution", ".n", ".se", ".moe", ".cv", ".rmoe")
  )
  expect_identical(predict(fit, grid)$.n, ceiling(p * (1 - p) / s^2))
})

test_that("mean and ratio grids take one precision target per row", {
  ## Oracle: n = var / s^2 for a mean, n = relvar / cv^2 for a ratio
  z <- qnorm(0.975)
  m <- predict(
    n_mean(var = 100, mean = 50, moe = 2),
    data.frame(
      moe = c(2, NA, NA),
      cv = c(NA, 0.05, NA),
      rmoe = c(NA, NA, 0.04)
    ),
    solution = "continuous"
  )
  s <- c(2 / z, 50 * 0.05, 50 * 0.04 / z)
  expect_equal(m$.n, 100 / s^2, tolerance = 1e-10)

  r <- predict(
    n_ratio(
      r = 0.5,
      cv_num = 0.8,
      cv_den = 0.6,
      component_cor = 0.3,
      cv = 0.05
    ),
    data.frame(
      cv = c(0.05, NA, NA),
      moe = c(NA, 0.02, NA),
      rmoe = c(NA, NA, 0.1)
    ),
    solution = "continuous"
  )
  relvar <- 0.8^2 + 0.6^2 - 2 * 0.3 * 0.8 * 0.6
  cv <- c(0.05, 0.02 / z / 0.5, 0.1 / z)
  expect_equal(r$.n, relvar / cv^2, tolerance = 1e-10)
})

test_that("change and pooled grids give the size of the direct call", {
  ## Oracle: the exported function with the row's target (same solver)
  cases <- list(
    change = list(
      fun = n_change,
      args = list(p = c(0.3, 0.36), overlap = 0.5, overlap_cor = 0.6),
      targets = list(moe = 0.05, cv = 0.5, rmoe = 0.9)
    ),
    change_ratio = list(
      fun = n_change,
      args = list(
        r = c(0.5, 0.55),
        cv_num = 0.8,
        cv_den = 0.6,
        component_cor = 0.3,
        overlap = 0.5,
        overlap_cor = 0.6
      ),
      targets = list(moe = 0.05, cv = 0.5, rmoe = 0.9)
    ),
    pooled = list(
      fun = n_pooled,
      args = list(p = 0.3, occasions = 3, overlap = 0.5, overlap_cor = 0.5),
      targets = list(moe = 0.03, cv = 0.05, rmoe = 0.1)
    ),
    pooled_ratio = list(
      fun = n_pooled,
      args = list(
        r = 0.5,
        cv_num = 0.8,
        cv_den = 0.6,
        component_cor = 0.3,
        occasions = 3,
        overlap = 0.5,
        overlap_cor = 0.5
      ),
      targets = list(moe = 0.02, cv = 0.05, rmoe = 0.1)
    )
  )
  checked <- character(0)
  for (label in names(cases)) {
    cs <- cases[[label]]
    fit <- do.call(cs$fun, c(cs$args, cs$targets[1]))
    grid <- data.frame(
      moe = c(cs$targets$moe, NA, NA),
      cv = c(NA, cs$targets$cv, NA),
      rmoe = c(NA, NA, cs$targets$rmoe)
    )
    res <- predict(fit, grid, solution = "continuous")
    size <- if (".n1" %in% names(res)) res$.n1 else res$.n
    for (i in 1:3) {
      direct <- do.call(cs$fun, c(cs$args, cs$targets[i]))
      expect_equal(
        size[i],
        direct$continuous$n[1],
        tolerance = 1e-10,
        label = label
      )
    }
    checked <- c(checked, label)
  }
  expect_setequal(checked, names(cases))
})

test_that("an allocation grid takes one precision target per row", {
  ## Oracle: Neyman, n = (sum w S)^2 / (s^2 + sum w^2 S^2 / N) (rung 1)
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(1000, 1500),
    mean = c(10, 20),
    sd = c(5, 9)
  )
  fit <- n_alloc(fr, n = 100)
  res <- predict(
    fit,
    data.frame(
      cv = c(0.05, NA, NA),
      moe = c(NA, 0.5, NA),
      rmoe = c(NA, NA, 0.1)
    ),
    solution = "continuous"
  )
  w <- fr$N / sum(fr$N)
  z <- qnorm(0.975)
  s <- c(0.05 * 16, 0.5 / z, 0.1 * 16 / z)
  expect_equal(
    res$.n,
    sum(w * fr$sd)^2 / (s^2 + sum(w^2 * fr$sd^2 / fr$N)),
    tolerance = 1e-10
  )
  expect_error(
    predict(fit, data.frame(n = 100, cv = 0.05)),
    "one of the three at a time"
  )
  expect_equal(predict(fit, data.frame(budget = 200))$.n, 200)
})

test_that("a mixed grid agrees with its rows taken apart", {
  fit <- n_prop(p = 0.078, cv = 0.1)
  grid <- data.frame(
    cv = c(0.1, NA, NA, 0.2),
    moe = c(NA, 0.02, NA, NA),
    rmoe = c(NA, NA, 0.1, NA)
  )
  res <- predict(fit, grid)
  perm <- c(3, 1, 4, 2)
  expect_equal(predict(fit, grid[perm, ])$.n, res$.n[perm])
  apart <- c(
    predict(fit, data.frame(cv = c(0.1, 0.2)))$.n,
    predict(fit, data.frame(moe = 0.02))$.n,
    predict(fit, data.frame(rmoe = 0.1))$.n
  )
  expect_equal(res$.n[c(1, 4, 2, 3)], apart)

  ## Oracle: without a population size, n scales by deff / resp_rate
  crossed <- merge(
    grid[1:3, ],
    expand.grid(deff = c(1, 2), resp_rate = c(0.8, 1)),
    by = NULL
  )
  out <- predict(fit, crossed, solution = "continuous")
  res <- predict(fit, grid, solution = "continuous")
  target <- ifelse(!is.na(out$cv), 1, ifelse(!is.na(out$moe), 2, 3))
  expect_equal(
    out$.n,
    res$.n[target] * out$deff / out$resp_rate,
    tolerance = 1e-10
  )
})

test_that("an NA or NaN beside the row's target counts as not given", {
  fit <- n_prop(p = 0.3, moe = 0.05)
  ref <- predict(fit, data.frame(moe = c(0.02, 0.03)))$.n
  expect_equal(
    predict(fit, data.frame(moe = c(0.02, 0.03), cv = NA))$.n,
    ref
  )
  res <- predict(fit, data.frame(moe = c(0.02, NaN), cv = c(NaN, 0.1)))
  expect_equal(res$.n, c(ref[1], as.integer(n_prop(p = 0.3, cv = 0.1))))
})

test_that("a row with no target or two targets is an error before any refit", {
  fit <- n_prop(p = 0.3, moe = 0.05)
  ## Row 1 fails in the solver, so a check placed after the refits warns
  expect_no_warning(expect_error(
    predict(
      fit,
      data.frame(moe = c(Inf, 0.02, NA), cv = c(NA, 0.1, NA))
    ),
    "Row 3 has none, row 2 has more than one",
    fixed = TRUE
  ))
  expect_error(
    predict(fit, data.frame(moe = c(0.02, NA))),
    "Row 2 has none",
    fixed = TRUE
  )
  expect_error(
    predict(fit, data.frame(moe = c(0.02, rep(NA, 7)), cv = NA)),
    "Rows 2, 3, 4, 5, 6 and 2 more have none",
    fixed = TRUE
  )
  ## A target the solver refuses is a failed row, not a missing target
  expect_warning(
    res <- predict(fit, data.frame(moe = c(0.02, Inf))),
    "predict row 2 failed"
  )
  expect_false(is.na(res$.n[1]))
})

test_that("a row whose refit fails leaves the other targets computed", {
  fit <- n_mean(var = 100, moe = 2)
  expect_warning(
    res <- predict(
      fit,
      data.frame(moe = c(2, NA), cv = c(NA, 0.05)),
      solution = "continuous"
    ),
    "predict row 2 failed: 'mean' is required"
  )
  expect_equal(res$.n[1], fit$continuous$n)
  expect_true(is.na(res$.n[2]))
  both <- predict(
    fit,
    data.frame(moe = c(2, NA), cv = c(NA, 0.05), mean = 50),
    solution = "continuous"
  )
  expect_equal(both$.n[2], n_mean(var = 100, mean = 50, cv = 0.05)$continuous$n)
})

test_that("the fitted target leaves the base as named NULL elements", {
  ## `p$cv` would otherwise match `cv_num` when it is the only cv_ name
  r <- .resolve_targets(
    data.frame(moe = 0.02),
    list(cv_num = 0.8, cv = 0.05)
  )
  expect_named(r$base, c("cv_num", "cv", "moe", "rmoe"))
  expect_null(r$base$cv)
  expect_identical(r$absent, "moe")
})

test_that("a grid without target columns keeps the fitted target", {
  for (target in list(list(moe = 0.02), list(cv = 0.1), list(rmoe = 0.1))) {
    fit <- do.call(n_prop, c(list(p = 0.078), target))
    expect_equal(
      predict(fit, data.frame(deff = 1), solution = "continuous")$.n,
      fit$continuous$n,
      tolerance = 1e-10,
      label = names(target)
    )
  }
})

## B2. Whole sizes of scalar results

test_that("the integer solution is the whole size print() shows, not a raw ceiling", {
  ## Rung 1: n = q / (p cv^2) = 1 / cv^2 at p = 0.5
  fit <- n_prop(p = 0.5, cv = 0.1)
  grid <- data.frame(cv = sqrt(1 / (2 + c(1e-12, 1e-7))))
  expect_gt(predict(fit, grid, solution = "continuous")$.n[1], 2)
  expect_identical(predict(fit, grid)$.n, c(2, 3))
})

test_that("the integer solution follows min_cases and stays exact past the integer range", {
  ## Rung 1: 0.7 / (0.3 cv^2), or 400 / 0.3 when the floor binds
  rare <- n_prop(p = 0.3, cv = 0.05, min_cases = 400)
  res <- predict(rare, data.frame(cv = c(0.03, 0.05, 0.08)))
  expect_identical(res$.n, c(2593, 1334, 1334))

  expect_warning(
    big <- predict(
      n_prop(p = 0.5, cv = 0.1),
      data.frame(moe = c(1e-5, 0.05, -1))
    ),
    "predict row 3 failed"
  )
  expect_type(big$.n, "double")
  expect_identical(
    big$.n,
    c(ceiling(qnorm(0.975)^2 * 0.25 / 1e-10), 385, NA)
  )
})

test_that("a change prediction gives the whole pair the frame takes", {
  ## Rung 2: the pair (3, 6) of independent ceilings exceeds the frame
  fit <- n_change(
    var = c(1, 0.25),
    N = 8,
    overlap = 0.25,
    ratio = 0.5,
    moe = 0.982
  )
  res <- predict(
    fit,
    data.frame(moe = 0.982),
    solution = c("integer", "continuous")
  )
  expect_identical(c(res$.n1[1], res$.n2[1]), c(3, 5))
  expect_identical(ceiling(c(res$.n1[2], res$.n2[2])), c(3, 6))
  expect_lte(
    prec_change(var = c(1, 0.25), n = c(3, 5), N = 8, overlap = 0.25)$moe,
    0.982
  )
})

test_that("a domain prediction sums the whole quota of each domain", {
  ## Rung 1: two domains, each z^2 p q / moe^2 rounded up
  dt <- data.frame(region = c("N", "S"), name = "a", p = 0.3, moe = 0.03)
  fit <- n_multi(dt, domains = "region")
  res <- predict(fit, data.frame(target_mult = c(1, 2)))
  cont <- predict(
    fit,
    data.frame(target_mult = c(1, 2)),
    solution = "continuous"
  )
  per_domain <- qnorm(0.975)^2 * 0.21 / (0.03 * c(1, 2))^2
  expect_equal(cont$.n, 2 * per_domain, tolerance = 1e-12)
  expect_identical(res$.n, 2 * ceiling(per_domain))
  expect_identical(res$.n[1], as.numeric(as.integer(fit)))
})

test_that("a power prediction gives the whole size and its power", {
  ## Rung 1: n = 2 (z_a + z_b)^2 var / effect^2 per group, one-sided
  fit <- power_mean(
    effect = 5,
    var = 100,
    power = 0.8,
    alternative = "one.sided"
  )
  res <- predict(fit, data.frame(power = c(0.8, 0.9)))
  cont <- predict(fit, data.frame(power = c(0.8, 0.9)), solution = "continuous")
  n <- 2 * (qnorm(0.95) + qnorm(c(0.8, 0.9)))^2 * 100 / 25
  expect_equal(cont$.n, n, tolerance = 1e-10)
  expect_identical(res$.n, ceiling(n))
  expect_equal(
    res$.power,
    pnorm(sqrt(res$.n / 2) * 5 / 10 - qnorm(0.95)),
    tolerance = 1e-12
  )

  solved_power <- power_mean(effect = 5, var = 100, n = 40, power = NULL)
  given <- predict(solved_power, data.frame(n = c(20.3, 50)))
  expect_named(given, c("n", ".power", ".effect"))
  expect_identical(given$n, c(20.3, 50))
})

## B3. Whole designs of allocation and cluster results

test_that("an allocation prediction gives the smallest whole design", {
  ## Rung 2: every split of a total over the two strata
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(1000, 1500),
    mean = c(10, 20),
    sd = c(5, 9)
  )
  w <- fr$N / sum(fr$N)
  mu <- sum(w * fr$mean)
  best_se <- function(n) {
    se <- vapply(
      seq_len(n - 1),
      function(k) {
        n_h <- c(k, n - k)
        sqrt(sum(w^2 * (1 - n_h / fr$N) * fr$sd^2 / n_h))
      },
      numeric(1)
    )
    min(se)
  }
  z <- qnorm(0.975)
  fit <- n_alloc(fr, cv = 0.05)
  res <- predict(
    fit,
    data.frame(
      cv = c(0.05, NA, NA),
      moe = c(NA, 0.5, NA),
      rmoe = c(NA, NA, 0.1)
    )
  )
  max_se <- c(0.05 * mu, 0.5 / z, 0.1 * mu / z)
  expect_equal(res$.n, c(83, 619, 80))
  for (i in 1:3) {
    expect_lte(best_se(res$.n[i]), max_se[i])
    expect_gt(best_se(res$.n[i] - 1L), max_se[i])
    expect_equal(res$.se[i], best_se(res$.n[i]), tolerance = 1e-12)
  }
  expect_equal(res$.cv, res$.se / mu, tolerance = 1e-12)
  expect_equal(res$.moe, z * res$.se, tolerance = 1e-12)
  expect_equal(res$.rmoe, z * res$.se / mu, tolerance = 1e-12)
  expect_identical(res$.cost, c(83, 619, 80))
  expect_identical(res$.status, rep("optimal", 3))

  sized <- predict(fit, data.frame(n = c(100, 200)))
  expect_identical(sized$.cost, c(100, 200))
  expect_identical(sized$.status, c("optimal", "optimal"))
})

test_that("a cluster prediction gives the cheapest whole design", {
  ## Rung 2: cv^2 = 0.05 / k + 0.95 / (k m) <= 0.05^2 gives (k - 20) m >= 380
  cl <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  res <- predict(cl, data.frame(cv = 0.05))
  res_c <- predict(cl, data.frame(cv = 0.05), solution = "continuous")
  k <- 21:floor(57200 / 550)
  m <- ceiling(380 / (k - 20))
  expect_identical(res$.cost, min(k * (500 + 50 * m)))
  k_int <- res$.stage_1
  m_int <- res$.stage_2
  expect_identical(res$.total_n, k_int * m_int)
  expect_identical(res$.cost, 500 * k_int + 50 * k_int * m_int)
  expect_equal(
    res$.cv^2,
    0.05 / k_int + 0.95 / (k_int * m_int),
    tolerance = 1e-12
  )
  expect_lte(res$.cv, 0.05)
  expect_gt(res$.cost, res_c$.cost)
})

test_that(".binding names the binding indicator of the whole design", {
  ## Rung 1: the ratio of each indicator's cv to its target
  tab <- data.frame(
    name = c("a", "b"),
    p = 0.3,
    cv = c(0.08, 0.098),
    icc_1 = c(0.02, 0.15)
  )
  ratio <- function(k, m) {
    sqrt((0.7 / 0.3) * (tab$icc_1 + (1 - tab$icc_1) / m) / k) / tab$cv
  }
  fit <- n_cluster(tab, stage_cost = c(50, 10), budget = 820)
  res <- predict(fit, data.frame(budget = 820))
  res_c <- predict(fit, data.frame(budget = 820), solution = "continuous")
  expect_identical(res_c$.binding, "b")
  expect_identical(which.max(ratio(res_c$.stage_1, res_c$.stage_2)), 2L)
  expect_identical(res$.binding, "a")
  expect_identical(which.max(ratio(res$.stage_1, res$.stage_2)), 1L)
  expect_identical(
    res$.cost,
    50 * res$.stage_1 + 10 * res$.stage_1 * res$.stage_2
  )
  expect_lte(res$.cost, 820)
})

test_that("a row stopped by the node limit keeps the column types", {
  limit <- structure(
    list(message = "no design", call = NULL),
    class = c("svyplan_error_search_limit", "error", "condition")
  )
  cl <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  full <- predict(cl, data.frame(cv = c(0.05, 0.04)))
  real_one <- n_cluster.default
  local_mocked_bindings(n_cluster.default = function(..., cv) {
    if (identical(cv, 0.04)) {
      stop(limit)
    }
    real_one(..., cv = cv)
  })
  grid <- predict(cl, data.frame(cv = c(0.04, 0.05, 0.04)))
  expect_identical(grid$.status, c("unknown", "optimal", "unknown"))
  expect_identical(lapply(grid, typeof), lapply(full, typeof))
  expect_identical(unlist(grid[2, ]), unlist(full[1, ]))
  expect_true(all(is.na(unlist(grid[c(1, 3), c(".stage_1", ".cv")]))))

  tab <- data.frame(
    name = c("a", "b"),
    p = 0.3,
    cv = c(0.08, 0.098),
    icc_1 = c(0.02, 0.15)
  )
  multi <- n_cluster(tab, stage_cost = c(50, 10), budget = 820)
  full_m <- predict(multi, data.frame(budget = c(820, 1000)))
  real_tab <- n_cluster.data.frame
  local_mocked_bindings(n_cluster.data.frame = function(..., budget) {
    if (identical(budget, 1000)) {
      stop(limit)
    }
    real_tab(..., budget = budget)
  })
  grid_m <- predict(multi, data.frame(budget = c(1000, 820, 1000)))
  expect_identical(grid_m$.status, c("unknown", "optimal", "unknown"))
  expect_identical(lapply(grid_m, typeof), lapply(full_m, typeof))
  expect_identical(grid_m$.binding, c(NA, "a", NA))
})
