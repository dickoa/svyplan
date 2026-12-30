## Stratum ceilings and stratum bounds given by name

## C1. A ceiling caps the sample and leaves N in weights and precision

test_that("a ceiling caps the sample while N stays in weights and precision", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(200, 300, 500),
    sd = c(25, 10, 8),
    mean = c(50, 55, 48)
  )
  fit <- n_alloc(fr, n = 300, max_n_stratum = c(90, NA, NA))
  expect_equal(fit$continuous$detail$.n[1], 90, tolerance = 1e-8)
  expect_identical(fit$detail$.n[1], 90L)
  expect_equal(fit$continuous$detail$.weight[1], 200 / 90, tolerance = 1e-10)
  expect_equal(fit$continuous$detail$.upper, c(90, 300, 500))
  expect_true(fit$continuous$detail$.binding[1])
  expect_identical(fit$continuous$detail$.bound_source[1], "max_n_stratum")

  ## Closed form at the cap: the correction is 1 - 90 / 200, not zero.
  se_A <- sqrt(fr$sd[1]^2 * (1 - 90 / 200) / 90)
  expect_equal(fit$continuous$detail$.se[1], se_A, tolerance = 1e-10)

  ## The other strata share the rest in proportion to N * sd.
  a <- fr$N[2:3] * fr$sd[2:3]
  expect_equal(
    fit$continuous$detail$.n[2:3],
    210 * a / sum(a),
    tolerance = 1e-10
  )

  fr_col <- transform(fr, max_n_stratum = c(90, NA, NA))
  expect_identical(
    n_alloc(fr_col, n = 300)$detail$.n,
    fit$detail$.n
  )
  over <- n_alloc(fr_col, n = 300, max_n_stratum = 110)
  expect_true(all(over$detail$.n <= 110L))
  expect_equal(over$continuous$detail$.upper, c(110, 110, 110))

  back <- n_alloc(prec_alloc(fit), n = 300)
  expect_identical(back$detail$.n, fit$detail$.n)
  expect_equal(back$continuous$detail$.upper, fit$continuous$detail$.upper)

  plan <- svyplan(max_n_stratum = 110)
  expect_identical(
    n_alloc(fr, n = 300, plan = plan)$detail$.n,
    over$detail$.n
  )
  expect_error(svyplan(max_n_stratum = c(1, 2)))
})

## C2. Bounds by stratum name

test_that("named bounds align to frame$stratum and leave omitted strata free", {
  fr <- data.frame(
    stratum = c("A-low", "A-high", "B", "C"),
    N = c(25, 25, 50, 50),
    sd = c(6.5, 8.2, 2.1, 4.3),
    mean = c(20, 35, 15, 25)
  )
  floors_pos <- c(5, 5, 10, 10)
  floors_rev <- c(C = 10, B = 10, "A-high" = 5, "A-low" = 5)
  fit_pos <- n_alloc(
    fr,
    n = 50,
    min_n_stratum = floors_pos,
    max_n_stratum = c(NA, NA, NA, 14)
  )
  fit_named <- n_alloc(
    fr,
    n = 50,
    min_n_stratum = floors_rev,
    max_n_stratum = c(C = 14)
  )
  expect_identical(fit_named$detail$.n, fit_pos$detail$.n)
  expect_identical(fit_named$continuous$detail$.upper, c(25, 25, 50, 14))
  expect_equal(fit_named$params$min_n_stratum, floors_pos)
  expect_equal(fit_named$params$max_n_stratum, c(NA, NA, NA, 14))
  expect_identical(
    n_alloc(prec_alloc(fit_named), n = 50)$detail$.n,
    fit_pos$detail$.n
  )

  fr_j <- fr[, c("stratum", "N")]
  meas <- data.frame(
    stratum = fr$stratum,
    name = "y",
    mean = fr$mean,
    sd = fr$sd
  )
  targ <- data.frame(name = "y", cv = 0.08)
  fj_pos <- n_alloc_joint(
    fr_j,
    meas,
    targets = targ,
    min_n_stratum = c(NA, NA, 10, NA),
    max_n_stratum = c(NA, NA, NA, 14)
  )
  fj_named <- n_alloc_joint(
    fr_j,
    meas,
    targets = targ,
    min_n_stratum = c(B = 10),
    max_n_stratum = c(C = 14)
  )
  expect_identical(fj_named$detail$.n, fj_pos$detail$.n)
  pj_named <- prec_alloc_joint(
    fr_j,
    n = c(10, 10, 8, 16),
    measures = meas,
    targets = targ,
    min_n_stratum = c(B = 10),
    max_n_stratum = c(C = 14)
  )
  pj_free <- prec_alloc_joint(
    fr_j,
    n = c(10, 10, 8, 16),
    measures = meas,
    targets = targ
  )
  expect_identical(pj_named$bounds$.pass, c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(
    pj_named$bounds$.upper_violation,
    c(FALSE, FALSE, FALSE, TRUE)
  )
  expect_equal(
    pj_named$detail$.achieved,
    pj_free$detail$.achieved,
    tolerance = 1e-12
  )

  ## Without a stratum column, names are row numbers.
  fr_rows <- fr[, c("N", "sd", "mean")]
  expect_identical(
    n_alloc(fr_rows, n = 50, max_n_stratum = c("4" = 14))$detail$.n,
    n_alloc(
      fr_rows,
      n = 50,
      max_n_stratum = c(NA, NA, NA, 14)
    )$detail$.n
  )
})

test_that("unknown, duplicate, unnamed and empty entries of named bounds are an error", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(100, 200, 300),
    sd = c(10, 15, 12)
  )
  expect_error(
    n_alloc(fr, n = 50, max_n_stratum = c(Z = 14)),
    "unknown stratum names in 'max_n_stratum': 'Z'"
  )
  expect_error(
    n_alloc(fr, n = 50, min_n_stratum = c(B = 5, B = 6)),
    "duplicate stratum names in 'min_n_stratum': 'B'"
  )
  expect_error(
    n_alloc(fr, n = 50, min_n_stratum = c(B = 5, 6)),
    "non-empty stratum name. Remove the names with unname() to give 'min_n_stratum' in frame row order",
    fixed = TRUE
  )
  expect_error(
    n_alloc(fr, n = 50, max_n_stratum = c(Z = 14)),
    "Remove the names with unname() to give 'max_n_stratum' in frame row order",
    fixed = TRUE
  )
  expect_error(
    n_alloc(fr, n = 50, max_n_stratum = setNames(numeric(0), character(0))),
    "must not be empty"
  )
  expect_error(
    n_alloc(fr, n = 50, max_n_stratum = c(A = -1)),
    "positive and finite, or NA for no ceiling"
  )
  fr_dup <- data.frame(
    province = c("North", "North", "South", "South"),
    stratum = c("Urban", "Rural", "Urban", "Rural"),
    N = c(200, 300, 200, 300),
    sd = c(10, 15, 10, 15)
  )
  expect_error(
    n_alloc(
      fr_dup,
      domains = "province",
      n = 100,
      min_n_stratum = c(Urban = 10)
    ),
    "duplicate values"
  )
})

## C3. Conflicting bounds are refused with the bound named

test_that("a ceiling below a floor, a weight cap or a take-all census is an error", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(100, 200, 300),
    sd = c(10, 15, 12),
    mean = c(40, 50, 45)
  )
  expect_error(
    n_alloc(
      fr,
      n = 120,
      min_n_stratum = c(50, 20, 20),
      max_n_stratum = c(40, 100, 100)
    ),
    "lower bounds exceed 'max_n_stratum'"
  )
  expect_error(
    n_alloc(
      transform(fr, max_weight = c(2, NA, NA)),
      n = 120,
      max_n_stratum = c(A = 40)
    ),
    "lower bounds exceed 'max_n_stratum'"
  )
  expect_error(
    n_alloc(fr, n = 200, max_n_stratum = c(50, 50, 50)),
    "maximum feasible total \\(stratum ceiling\\)"
  )
  take <- transform(fr, take_all = c(TRUE, FALSE, FALSE))
  expect_error(
    n_alloc(take, n = 180, max_n_stratum = 80),
    "'max_n_stratum' caps 'take_all' stratum 'A'"
  )
  expect_error(
    n_alloc(take, n = 180, min_n_stratum = rep(120, 3)),
    "'min_n_stratum' exceeds population 'N' on 'take_all' stratum 'A'"
  )
  ## Closed form: B and C share 80 in proportion to N * sd, 3000 to 3600.
  ok <- n_alloc(take, n = 180, max_n_stratum = c(NA, 60, 60))
  expect_equal(ok$continuous$detail$.n, c(100, 80 * c(3000, 3600) / 6600))
  expect_identical(ok$detail$.n, c(100L, 36L, 44L))

  cl <- transform(fr, icc_1 = 0.05, cost_1 = 200, cost_2 = 20)
  expect_error(
    n_alloc(cl, cv = 0.05, max_n_stratum = 50),
    "'max_n_stratum' applies to element frames only"
  )
  expect_error(
    prec_alloc(cl, n = c(20, 20, 20), max_n_stratum = 50),
    "'max_n_stratum' applies to element frames only"
  )
})

## C4. A budget the ceilings cannot spend

test_that("a binding ceiling leaves the budget unspent and the print reports it", {
  f <- data.frame(stratum = c("A", "B"), N = c(100, 100), sd = c(10, 20))
  fit <- n_alloc(f, budget = 175, max_n_stratum = c(A = 50))
  expect_identical(fit$detail$.n, c(50L, 100L))
  expect_equal(fit$params$achieved$cost, 150)
  expect_output(
    print(fit),
    "175 (not binding at the upper bounds, 25 unspent)",
    fixed = TRUE
  )
  expect_error(n_alloc(f, budget = 500), "census bound")

  spent <- n_alloc(f, budget = 120, max_n_stratum = c(A = 50))
  expect_equal(spent$params$achieved$cost, 120)
  expect_no_match(
    paste(capture.output(print(spent)), collapse = "\n"),
    "unspent"
  )
})

## A budget above the census cost is refused whatever the ceilings, and a
## ceiling leaves money unspent only below it. Census cost here: 200.
test_that("a budget above the census is an error under any ceiling", {
  f <- data.frame(N = c(100, 100), sd = c(10, 10), unit_cost = 1)
  for (cap in list(NULL, c(100, NA), c(99, NA))) {
    expect_error(
      n_alloc(f, budget = 500, max_n_stratum = cap),
      "census bound"
    )
  }
  short <- n_alloc(f, budget = 199.5, max_n_stratum = c(99, NA))
  expect_identical(short$detail$.n, c(99L, 100L))
  expect_equal(short$params$achieved$cost, 199)
})

## C5. Assessing counts against bounds they break

test_that("prec_alloc() reports counts outside the bounds and keeps the precision", {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(100, 100),
    mean = c(40, 60),
    sd = c(10, 20)
  )
  n <- c(70, 30)
  plain <- prec_alloc(f, n = n)
  expect_null(plain$detail$.within_bounds)
  bounded <- prec_alloc(
    f,
    n = n,
    min_n_stratum = c(B = 40),
    max_n_stratum = c(A = 50)
  )
  expect_identical(bounded$detail$.within_bounds, c(FALSE, FALSE))
  expect_equal(bounded$detail$n, n)
  expect_identical(bounded$se, plain$se)
  expect_identical(bounded$cv, plain$cv)
  column <- prec_alloc(transform(f, max_n_stratum = c(50, NA)), n = n)
  expect_identical(column$detail$.within_bounds, c(FALSE, TRUE))
  expect_error(
    prec_alloc(f, n = c(101, 30), max_n_stratum = c(A = 50)),
    "population bound"
  )

  fit <- n_alloc(
    f,
    n = 120,
    min_n_stratum = c(B = 40),
    max_n_stratum = c(A = 50)
  )
  field <- prec_alloc(fit, n = n)
  expect_identical(field$detail$.within_bounds, c(FALSE, FALSE))
  expect_equal(n_alloc(field, n = 120)$detail$.n, fit$detail$.n)
})

## C6. The joint problem keeps N as the anchor of the correction

test_that("joint precision at a capped census reads the population, not the cap", {
  f <- data.frame(stratum = "A", N = 1e9)
  m <- data.frame(stratum = "A", name = "y", mean = 50, sd = 10)
  targets <- data.frame(name = "y", cv = 1e-9)
  objective <- data.frame(name = "y")
  for (n in c(f$N - 1, f$N)) {
    plain <- prec_alloc_joint(
      f,
      n = n,
      measures = m,
      targets = targets,
      objective = objective
    )
    capped <- prec_alloc_joint(
      f,
      n = c(A = n),
      measures = m,
      targets = targets,
      objective = objective,
      max_n_stratum = c(A = 1)
    )
    expect_identical(capped$detail$.achieved, plain$detail$.achieved)
    expect_identical(capped$objective_value, plain$objective_value)
    expect_true(capped$bounds$.upper_violation)
    ## Closed form: cv = (sd / mean) * sqrt((N - n) / (n * N)).
    expected <- 0.2 * sqrt((f$N - n) / (n * f$N))
    if (n == f$N) {
      expect_identical(capped$detail$.achieved, 0)
    } else {
      expect_equal(capped$detail$.achieved / expected, 1)
    }
  }
  expect_error(
    prec_alloc_joint(
      f,
      n = f$N + 1,
      measures = m,
      targets = targets,
      max_n_stratum = 1
    ),
    "population bound"
  )
})

test_that("a ceiling below N leaves the joint variance at its population", {
  fr <- data.frame(stratum = c("A", "B"), N = c(400, 600))
  meas <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    mean = c(50, 60),
    sd = c(20, 10)
  )
  tg <- data.frame(name = "y", cv = 0.012)
  fit <- n_alloc_joint(fr, meas, targets = tg, max_n_stratum = c(A = 120))
  n <- fit$continuous$detail$.n
  expect_equal(n[1], 120, tolerance = 1e-8)
  expect_equal(fit$continuous$detail$.weight, fr$N / n, tolerance = 1e-10)
  ## Closed form of the stratified mean's cv with N in the correction. With
  ## the cap there, stratum A would add no variance and B would need less.
  W <- fr$N / sum(fr$N)
  v <- sum(W^2 * meas$sd^2 / n * (1 - n / fr$N))
  expect_equal(sqrt(v) / sum(W * meas$mean), 0.012, tolerance = 1e-8)
  expect_equal(fit$continuous$constraints$.achieved, 0.012, tolerance = 1e-8)

  ## A floor equal to the ceiling fixes A at 120, where it keeps a variance.
  fixed <- n_alloc_joint(
    fr,
    meas,
    targets = tg,
    min_n_stratum = c(A = 120),
    max_n_stratum = c(A = 120)
  )
  n <- fixed$continuous$detail$.n
  expect_identical(n[1], 120)
  v <- sum(W^2 * meas$sd^2 / n * (1 - n / fr$N))
  expect_equal(sqrt(v) / sum(W * meas$mean), 0.012, tolerance = 1e-8)
})

## C7. Joint allocation on element frames

test_that("n_alloc_joint() honors a ceiling column, which is an error on cluster frames", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(200, 300, 500),
    unit_cost = c(1, 2, 1.5),
    max_n_stratum = c(80, NA, 250)
  )
  meas <- data.frame(
    stratum = rep(c("A", "B", "C"), 2),
    name = rep(c("y1", "y2"), each = 3),
    mean = c(50, 60, 55, 20, 30, 25),
    sd = c(20, 12, 10, 10, 6, 8)
  )
  tg <- data.frame(name = c("y1", "y2"), cv = c(0.03, 0.04))

  fit <- n_alloc_joint(fr, meas, targets = tg)
  expect_lte(fit$continuous$detail$.n[1], 80 + 1e-8)
  expect_lte(fit$detail$.n[1], 80)
  expect_equal(fit$continuous$detail$.upper, c(80, 300, 250))
  expect_equal(
    fit$continuous$detail$.weight[1],
    200 / fit$continuous$detail$.n[1],
    tolerance = 1e-10
  )
  expect_identical(fit$status, "optimal")

  back <- n_alloc_joint(prec_alloc_joint(fit, solution = "continuous"))
  expect_equal(
    back$continuous$detail$.n,
    fit$continuous$detail$.n,
    tolerance = 1e-6
  )
  expect_equal(back$continuous$detail$.upper, fit$continuous$detail$.upper)

  for (rule in c("sum", "worst")) {
    fit_b <- n_alloc_joint(
      fr,
      meas,
      objective = c("y1", "y2"),
      budget = 400,
      objective_rule = rule
    )
    expect_lte(fit_b$detail$.n[1], 80)
  }

  fr_ms <- data.frame(
    stratum = c("A", "B"),
    N = c(2000, 3000),
    N_1 = c(100, 150),
    take_2 = c(10, 10),
    cost_1 = c(100, 100),
    cost_2 = c(10, 10)
  )
  meas_ms <- data.frame(
    stratum = c("A", "B"),
    name = "y1",
    mean = c(50, 60),
    sd = c(10, 12),
    icc_1 = c(0.05, 0.05)
  )
  expect_error(
    n_alloc_joint(
      fr_ms,
      meas_ms,
      targets = data.frame(name = "y1", cv = 0.05),
      max_n_stratum = 500
    ),
    "'max_n_stratum' applies to element frames only"
  )
})

## C8. A later wave, and the edges of whole rounding under a ceiling

test_that("issued counts as named floors give the next wave", {
  fr <- data.frame(stratum = c("A", "B"), N = c(500, 500), sd = c(10, 10))
  issued <- c(A = 80, B = 20)
  fit <- n_alloc(fr, n = sum(issued) + 40, min_n_stratum = issued)
  expect_identical(fit$detail$.n, c(80L, 60L))
  expect_identical(fit$detail$.n - as.integer(issued), c(0L, 40L))
})

test_that("fractional bounds and steps keep whole counts inside the ceiling", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(400, 300, 90),
    sd = c(10, 20, 5),
    mean = c(50, 80, 20)
  )
  frac <- n_alloc(fr, n = 100, max_n_stratum = c(10.5, NA, NA))
  expect_equal(frac$continuous$detail$.n[1], 10.5)
  expect_identical(frac$detail$.n[1], 10L)
  expect_identical(sum(frac$detail$.n), 100L)

  stepped <- n_alloc(
    transform(fr, n_step = 4),
    n = 120,
    max_n_stratum = c(A = 46)
  )
  expect_true(all(stepped$detail$.n %% 4L == 0L))
  expect_lte(stepped$detail$.n[1], 44L)
  expect_identical(sum(stepped$detail$.n), 120L)

  fit <- n_alloc(fr, n = 200, max_n_stratum = c(NA, 80, NA))
  expect_warning(
    grid <- predict(
      fit,
      data.frame(max_n_stratum = c(40, 80, 120)),
      solution = "continuous"
    ),
    "predict row 1 failed: 'n' exceeds the maximum feasible total \\(stratum ceiling\\)"
  )
  expect_true(is.na(grid$.se[1]))
  expect_equal(
    grid$.se[2],
    n_alloc(fr, n = 200, max_n_stratum = 80)$continuous$se
  )
  expect_lt(grid$.se[3], grid$.se[2])
})

## C9. The continuous allocation under ceilings is the bounded ratio
## allocation (optimality conditions, weights computed from the frame), and
## the whole design keeps the total and the whole bounds.

test_that("random ceilings give the bounded ratio allocation", {
  set.seed(20261204)
  reached <- character()
  failed <- integer()
  for (i in seq_len(150L)) {
    H <- sample(2:6, 1L)
    N <- sample(5:200, H, replace = TRUE)
    S <- round(runif(H, 0, 8), 1)
    rr <- if (runif(1L) < 0.5) rep(1, H) else round(runif(H, 0.4, 1), 2)
    fr <- data.frame(
      stratum = letters[seq_len(H)],
      N = N,
      sd = S,
      resp_rate = rr
    )
    mx <- ifelse(runif(H) < 0.5, pmin(N, sample(3:60, H, TRUE)), NA)
    mn <- ifelse(runif(H) < 0.3, sample(2:4, H, TRUE), NA)
    lo <- pmax(1, ifelse(is.na(mn), 1, mn))
    hi <- ifelse(is.na(mx), N, mx)
    if (any(lo > hi) || sum(hi) - sum(lo) < 2) {
      next
    }
    n <- sample((sum(ceiling(lo)) + 1):(sum(floor(hi)) - 1), 1L)
    fit <- n_alloc(fr, n = n, min_n_stratum = mn, max_n_stratum = mx)
    d <- fit$continuous$detail
    p <- list(a_h = N * S / sqrt(rr), n_total = n, m_h = lo, M_h = hi)
    ok <- identical(d$.upper, as.numeric(hi)) &&
      identical(d$.lower, as.numeric(lo)) &&
      is_bounded_ratio(p, d$.n) &&
      sum(fit$detail$.n) == n &&
      all(
        fit$detail$.n >= ceiling(lo) &
          fit$detail$.n <= floor(hi)
      )
    if (!ok) {
      failed <- c(failed, i)
    }
    capped <- d$.bound_source %in% "max_n_stratum"
    if (any(capped)) {
      reached <- c(reached, "ceiling binds")
    }
    if (any(d$.bound_source %in% "min_n_stratum")) {
      reached <- c(reached, "floor binds")
    }
    if (any(rr < 1) && any(capped)) {
      reached <- c(reached, "ceiling with response rates")
    }
  }
  expect_identical(failed, integer())
  expect_setequal(
    unique(reached),
    c("ceiling binds", "floor binds", "ceiling with response rates")
  )
})

## C10. Named counts in the precision of a given allocation

test_that("prec_alloc() and prec_twophase() read named counts by stratum", {
  f <- data.frame(stratum = c("A", "B"), N = c(100, 400), sd = c(10, 5))
  expect_identical(
    prec_alloc(f, n = c(B = 20, A = 80))$se,
    prec_alloc(f, n = c(80, 20))$se
  )
  expect_error(
    prec_alloc(f, n = c(A = 80, C = 20)),
    "named 'n' must match every frame stratum exactly. Remove the names",
    fixed = TRUE
  )
  ## Without a stratum column, the names are row numbers.
  f0 <- f[c("N", "sd")]
  expect_identical(
    prec_alloc(f0, n = c("2" = 20, "1" = 80))$se,
    prec_alloc(f0, n = c(80, 20))$se
  )

  tf <- data.frame(
    stratum = c("rare", "common"),
    share = c(0.4, 0.6),
    mean = c(50, 60),
    sd = c(30, 5)
  )
  fit <- n_twophase(
    tf,
    phase1_cost = 1,
    n_phase1 = 100,
    budget = 140,
    n_classified = c(40, 60)
  )
  expect_identical(
    prec_twophase(fit, n = c(common = 10, rare = 30))$se,
    prec_twophase(fit, n = c(30, 10))$se
  )
  expect_error(
    prec_twophase(fit, n = c(rare = 30, other = 10)),
    "named 'n' must match every frame stratum exactly"
  )
})

## C11. On a cluster frame the upper bound is what the PSUs hold at their
## takes, N_1 * take_2 here, in prec_alloc() as in n_alloc().

test_that("prec_alloc() bounds a cluster stratum by its PSUs", {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(10000, 20000),
    N_1 = c(50, 100),
    take_2 = c(10, 10),
    icc_1 = 0.05,
    sd = c(10, 15)
  )
  fit <- n_alloc(f, n = 900, min_n_stratum = 200)
  expect_equal(fit$continuous$detail$.upper, c(500, 1000))
  expect_equal(prec_alloc(fit)$detail$.upper, c(500, 1000))
  expect_equal(prec_alloc(f, n = c(400, 500))$detail$.upper, c(500, 1000))
  expect_error(
    prec_alloc(f, n = c(400, 500), min_n_stratum = c(600, 200)),
    "the PSU universe 'N_1' caps the stratum below its own lower bound"
  )
})

## C12. A ceiling that is not a whole number, in cv mode

## Oracle: the closed form of the stratified cv on an element frame,
## sqrt(sum(W_h^2 S_h^2 (1 / n_h - 1 / N_h))) / mean, computed from the frame.
## The whole design must meet the target within the whole part of each
## ceiling, and equal the design under the ceilings rounded down.
test_that("a fractional ceiling keeps the whole design at its cv target", {
  cv_of <- function(f, n) {
    W <- f$N / sum(f$N)
    sqrt(sum(W^2 * f$sd^2 * (1 / n - 1 / f$N))) / sum(W * f$mean)
  }
  f <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(500, 300, 200),
    sd = c(10, 20, 5),
    mean = c(50, 60, 40)
  )
  fit <- n_alloc(f, cv = 0.0217, alloc = "power", max_n_stratum = 0.135 * f$N)
  expect_equal(fit$detail$.n, c(56, 40, 20))
  expect_lte(cv_of(f, fit$detail$.n), 0.0217)

  grid <- expand.grid(
    rate = c(0.135, 0.11, 0.27),
    slack = c(1.02, 1.1, 1.3),
    alloc = c("power", "proportional"),
    sd_b = c(20, 6),
    stringsAsFactors = FALSE
  )
  checked <- 0L
  above <- 0L
  for (i in seq_len(nrow(grid))) {
    f$sd[2] <- grid$sd_b[i]
    cap <- grid$rate[i] * f$N
    target <- cv_of(f, floor(cap)) * grid$slack[i]
    fit <- n_alloc(f, cv = target, alloc = grid$alloc[i], max_n_stratum = cap)
    whole <- n_alloc(
      f,
      cv = target,
      alloc = grid$alloc[i],
      max_n_stratum = floor(cap)
    )
    label <- paste(grid[i, ], collapse = " ")
    expect_lte(
      cv_of(f, fit$detail$.n),
      target * (1 + 1e-12),
      label = label
    )
    expect_true(all(fit$detail$.n <= cap), info = label)
    expect_equal(fit$detail$.n, whole$detail$.n, info = label)
    checked <- checked + 1L
    above <- above + any(fit$continuous$detail$.n > floor(cap))
  }
  expect_identical(checked, 36L)
  expect_identical(above, 3L)
})

test_that("a target only the fractional part of a ceiling reaches is an error", {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(100, 100),
    sd = c(10, 10),
    mean = c(50, 50)
  )
  W <- c(0.5, 0.5)
  cv_at <- function(n) sqrt(sum(W^2 * 100 * (1 / n - 1 / 100))) / 50
  target <- (cv_at(c(10.5, 10.5)) + cv_at(c(10, 10))) / 2
  expect_error(
    n_alloc(f, cv = target, alloc = "proportional", max_n_stratum = 10.5),
    "unattainable in whole units under the stratum ceilings"
  )
})

## C13. prec_alloc() refuses a bound no count could satisfy and names the
## stratum, and reports a count outside a feasible bound. The standard error
## is the closed form sqrt(sum(W_h^2 S_h^2 (1 / n_h - 1 / N_h))).
test_that("prec_alloc() distinguishes an impossible floor from a count below a floor", {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(500, 20),
    sd = c(10, 20),
    mean = c(50, 60)
  )
  n <- c(40, 10)
  W <- f$N / sum(f$N)
  se <- sqrt(sum(W^2 * f$sd^2 * (1 / n - 1 / f$N)))
  expect_error(
    prec_alloc(f, n = n, min_n_stratum = c(30, 30)),
    "lower bounds exceed stratum population for stratum: B"
  )
  out <- prec_alloc(f, n = n, min_n_stratum = c(30, 15))
  expect_equal(out$se, se, tolerance = 1e-12)
  expect_identical(out$detail$.within_bounds, c(TRUE, FALSE))
})

## C14. On a frame with n_step, prec_alloc() evaluates counts whose total is
## not a whole number of steps. The cv is the fit's target, and whole counts
## come back as given.
test_that("prec_alloc() evaluates counts off the steps of the frame", {
  f <- data.frame(
    stratum = c("a", "b"),
    N = c(30, 20),
    sd = c(3, 1),
    mean = c(1, 2),
    n_step = 2
  )
  fit <- n_alloc(f, cv = 0.3)
  expect_equal(round(sum(fit$continuous$detail$.n)) %% 2, 1)
  expect_equal(
    prec_alloc(fit, solution = "continuous")$cv,
    0.3,
    tolerance = 1e-6
  )
  expect_equal(prec_alloc(f, n = c(13, 4))$detail$n, c(13, 4))
  expect_equal(prec_alloc(f, n = c(14, 4))$detail$n, c(14, 4))
  expect_error(n_alloc(f, n = 17), "no allocation in steps of 'n_step'")
})

## C15. A joint target met only at the ceilings

## Oracle: closed form. The cv of y1, which varies in A and B only, is set to
## its value at the ceilings of A and B, so both strata sit there. The cv of
## y2 then gives the size of C from
## sum(W_h^2 S_h^2 (1 / n_h - 1 / N_h)) = (cv * mean)^2.
test_that("a joint target reached only at the ceilings holds its strata there", {
  fr <- data.frame(stratum = c("A", "B", "C"), N = c(400, 300, 300))
  W <- fr$N / sum(fr$N)
  cap <- c(30, 20)
  s1 <- c(12, 9, 0)
  s2 <- c(10, 15, 20)
  m1 <- c(50, 40, 45)
  m2 <- c(30, 35, 25)
  meas <- data.frame(
    stratum = rep(fr$stratum, 2),
    name = rep(c("y1", "y2"), each = 3),
    mean = c(m1, m2),
    sd = c(s1, s2)
  )
  v1 <- sum(W[1:2]^2 * s1[1:2]^2 * (1 / cap - 1 / fr$N[1:2]))
  cv1 <- sqrt(v1) / sum(W * m1)
  v2_ab <- sum(W[1:2]^2 * s2[1:2]^2 * (1 / cap - 1 / fr$N[1:2]))
  n_c <- 60
  v2 <- v2_ab + W[3]^2 * s2[3]^2 * (1 / n_c - 1 / fr$N[3])
  cv2 <- sqrt(v2) / sum(W * m2)
  for (shift in c(0, -1e-9, 1e-12)) {
    fit <- n_alloc_joint(
      fr,
      meas,
      targets = data.frame(
        name = c("y1", "y2"),
        cv = c(cv1 * (1 + shift), cv2)
      ),
      max_n_stratum = c(A = 30, B = 20)
    )
    expect_equal(
      fit$continuous$detail$.n,
      c(cap, n_c),
      tolerance = 1e-6,
      info = paste("shift", shift)
    )
    expect_equal(
      fit$detail$.n,
      c(cap, n_c),
      info = paste("shift", shift)
    )
  }
  expect_error(
    n_alloc_joint(
      fr,
      meas,
      targets = data.frame(name = c("y1", "y2"), cv = c(cv1 * (1 - 1e-4), cv2)),
      max_n_stratum = c(A = 30, B = 20)
    ),
    "precision targets are infeasible"
  )
})

## The package's own evaluation at the ceilings, given back as the target, on
## frames built by arithmetic. Every stratum sits at its ceiling.
test_that("a joint target taken at the ceilings returns the ceilings", {
  tg0 <- data.frame(name = "y", domain = ".overall", level = NA, moe = 1e6)
  checked <- 0L
  for (i in 1:40) {
    H <- 2L + i %% 3L
    h <- seq_len(H)
    fr <- data.frame(stratum = letters[h], N = 20 + (7 * i * h) %% 180)
    meas <- data.frame(
      stratum = fr$stratum,
      name = "y",
      mean = 20 + (11 * i + 5 * h) %% 40,
      sd = 5 + (3 * i + 7 * h) %% 20
    )
    cap <- pmin(fr$N, 3 + (5 * i + 2 * h) %% 12)
    tg <- tg0
    tg$moe <- prec_alloc_joint(fr, meas, targets = tg0, n = cap)$detail$.moe[1]
    fit <- n_alloc_joint(fr, meas, targets = tg, max_n_stratum = cap)
    expect_equal(fit$detail$.n, cap, info = paste("case", i))
    checked <- checked + 1L
  }
  expect_identical(checked, 40L)
})

## C16. A minimum weight caps the stratum at N / min_weight
##
## Oracle: closed form (rung 1). Neyman at n = 120 gives stratum 3 a share
## 120 * 800 / 3400 = 28.2, above its cap 100 / 5 = 20. The remaining 100
## split by N * sd over strata 1 and 2 gives 100 * 1000 / 2600 and
## 100 * 1600 / 2600.
test_that("min_weight caps a stratum at N / min_weight", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(1000, 400, 100),
    sd = c(1, 4, 8),
    min_weight = c(NA, NA, 5)
  )
  fit <- n_alloc(fr, n = 120, alloc = "neyman")
  expect_equal(
    fit$continuous$detail$.n,
    c(100 * 1000 / 2600, 100 * 1600 / 2600, 20),
    tolerance = 1e-10
  )
  expect_equal(fit$continuous$detail$.upper, c(1000, 400, 20))
  expect_identical(fit$continuous$detail$.bound_source[3], "min_weight")
  expect_true(fit$continuous$detail$.binding[3])
  expect_identical(sum(fit$detail$.n), 120L)
  expect_true(fit$detail$.n[3] <= 20L)

  ## A fractional cap 100 / 4.5 = 22.2 with steps of 5 rounds down to 20.
  st <- transform(fr, min_weight = c(NA, NA, 4.5), n_step = 5)
  fit_st <- n_alloc(st, n = 120, alloc = "neyman")
  expect_equal(fit_st$continuous$detail$.upper[3], 20)
  expect_identical(fit_st$continuous$detail$.bound_source[3], "min_weight")
  expect_true(fit_st$detail$.n[3] <= 20L)
  expect_true(all(fit_st$detail$.n %% 5L == 0L))
  expect_identical(sum(fit_st$detail$.n), 120L)
})

## C17. The weight columns are validated together

test_that("min_weight is validated and is an error with max_weight or take_all", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(100, 200, 300),
    sd = c(10, 15, 12),
    mean = c(40, 50, 45)
  )
  for (bad in list(c(0.5, NA, NA), c(Inf, NA, NA))) {
    expect_error(
      n_alloc(transform(fr, min_weight = bad), n = 100),
      "'min_weight' must be >= 1 and finite when provided",
      fixed = TRUE
    )
  }
  expect_error(
    n_alloc(transform(fr, min_weight = "a"), n = 100),
    "'min_weight' must be numeric",
    fixed = TRUE
  )

  cross <- transform(fr, min_weight = c(3, NA, NA), max_weight = c(2, NA, NA))
  crossing <- "'min_weight' exceeds 'max_weight' in stratum 'A'"
  expect_error(n_alloc(cross, n = 100), crossing, fixed = TRUE)
  expect_error(prec_alloc(cross, n = c(40, 30, 30)), crossing, fixed = TRUE)
  meas <- data.frame(
    stratum = fr$stratum,
    name = "y",
    mean = fr$mean,
    sd = fr$sd
  )
  expect_error(
    n_alloc_joint(
      cross[c("stratum", "N", "min_weight", "max_weight")],
      meas,
      targets = data.frame(name = "y", cv = 0.05)
    ),
    crossing,
    fixed = TRUE
  )

  take <- transform(fr, take_all = c(TRUE, FALSE, FALSE))
  expect_error(
    n_alloc(transform(take, min_weight = c(2, NA, NA)), n = 180),
    "'min_weight' caps 'take_all' stratum 'A' below its population 'N'",
    fixed = TRUE
  )
  ## A minimum weight of 1 allows the census and changes nothing.
  same <- n_alloc(transform(take, min_weight = c(1, NA, NA)), n = 180)
  expect_identical(
    same$detail$.n,
    n_alloc(take, n = 180)$detail$.n
  )
  expect_identical(
    n_alloc(transform(fr, min_weight = NA), n = 100)$detail$.n,
    n_alloc(fr, n = 100)$detail$.n
  )

  expect_error(
    n_alloc(
      transform(fr, min_weight = c(4, NA, NA)),
      n = 180,
      min_n_stratum = c(A = 30)
    ),
    "lower bounds exceed N / 'min_weight'",
    fixed = TRUE
  )
})

## C18. Element frames only

test_that("min_weight is an error wherever the sample is not counted in elements", {
  msg <- "'min_weight' applies to element frames only"
  refused <- character(0)
  check <- function(label, expr) {
    expect_error(expr, msg, fixed = TRUE, info = label)
    refused <<- c(refused, label)
  }
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(100, 200, 300),
    sd = c(10, 15, 12),
    mean = c(40, 50, 45),
    icc_1 = 0.05,
    cost_1 = 200,
    cost_2 = 20,
    min_weight = c(2, NA, NA)
  )
  check("n_alloc cluster", n_alloc(fr, cv = 0.05))
  check("prec_alloc cluster", prec_alloc(fr, n = c(20, 20, 20)))

  ms <- data.frame(
    stratum = c("A", "B"),
    N = c(2000, 3000),
    N_1 = c(100, 150),
    take_2 = c(10, 10),
    cost_1 = 100,
    cost_2 = 10,
    min_weight = c(5, NA)
  )
  ms_meas <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    mean = c(50, 60),
    sd = c(10, 12),
    icc_1 = 0.05
  )
  ms_tg <- data.frame(name = "y", cv = 0.05)
  check("n_alloc_joint stages", n_alloc_joint(ms, ms_meas, targets = ms_tg))
  check(
    "prec_alloc_joint stages",
    prec_alloc_joint(ms, n = c(200, 300), measures = ms_meas, targets = ms_tg)
  )

  reg <- data.frame(
    stratum = c("A", "B"),
    N = 1000,
    take_2 = 10,
    min_weight = c(5, NA)
  )
  psu <- data.frame(
    stratum = rep(c("A", "B"), each = 20),
    psu_id = 1:40,
    N = 50
  )
  reg_meas <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    p = 0.3,
    icc_1 = 0.08
  )
  reg_tg <- data.frame(name = "y", cv = 0.2)
  check(
    "n_alloc_joint register",
    n_alloc_joint(reg, reg_meas, targets = reg_tg, psu = psu)
  )
  check(
    "prec_alloc_joint register",
    prec_alloc_joint(
      reg,
      n = c(100, 100),
      measures = reg_meas,
      targets = reg_tg,
      psu = psu
    )
  )

  ft <- data.frame(
    stratum = c("A", "B"),
    N = c(18, 24),
    N_1 = c(6, 6),
    cost_1 = c(12, 8),
    cost_2 = c(2, 3),
    min_weight = c(2, NA)
  )
  ft_meas <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    p = c(0.35, 0.45),
    icc_1 = c(0.34, 0.08)
  )
  check(
    "n_alloc_joint free take",
    n_alloc_joint(
      ft,
      ft_meas,
      targets = data.frame(name = "y", cv = 0.3),
      take_2_min = 1,
      take_2_max = c(3, 4)
    )
  )
  expect_setequal(
    refused,
    c(
      "n_alloc cluster",
      "prec_alloc cluster",
      "n_alloc_joint stages",
      "prec_alloc_joint stages",
      "n_alloc_joint register",
      "prec_alloc_joint register",
      "n_alloc_joint free take"
    )
  )

  ## A column of NA is no bound and passes on every path.
  expect_no_error(n_alloc(transform(fr, min_weight = NA), cv = 0.02))
  expect_no_error(
    n_alloc_joint(
      transform(reg, min_weight = NA),
      reg_meas,
      targets = reg_tg,
      psu = psu
    )
  )
})

## C19. A minimum weight is a ceiling wherever a ceiling is named

test_that("a binding min_weight cap leaves the budget unspent and the print reports it", {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(100, 100),
    sd = c(10, 20),
    min_weight = c(2, NA)
  )
  fit <- n_alloc(f, budget = 175)
  expect_identical(fit$detail$.n, c(50L, 100L))
  expect_identical(fit$continuous$detail$.bound_source[1], "min_weight")
  expect_equal(fit$params$achieved$cost, 150)
  expect_output(
    print(fit),
    "175 (not binding at the upper bounds, 25 unspent)",
    fixed = TRUE
  )
})

## Census cost 200. The cap of A is 100 / 1.25 = 80, so a budget of 185
## buys 180 and leaves 5 unspent, while 500 exceeds the census.
test_that("a budget above the census is an error under a min_weight cap", {
  f <- data.frame(N = c(100, 100), sd = c(10, 10), unit_cost = 1)
  capped <- transform(f, min_weight = c(1.25, NA))
  expect_error(n_alloc(capped, budget = 500), "census bound")
  short <- n_alloc(capped, budget = 185)
  expect_identical(short$detail$.n, c(80L, 100L))
  expect_equal(short$params$achieved$cost, 180)
})

test_that("n above the total min_weight allows is an error, as for a stratum ceiling", {
  fr <- data.frame(N = c(100, 200, 300), sd = c(10, 15, 12), min_weight = 2)
  expect_error(
    n_alloc(fr, n = 301),
    "maximum feasible total (stratum ceiling)",
    fixed = TRUE
  )
  expect_identical(sum(n_alloc(fr, n = 300)$detail$.n), 300L)
})

## The standard error is the closed form sqrt(sum(W_h^2 S_h^2 (1 / n_h -
## 1 / N_h))), read at the counts given, whatever the bounds.
test_that("prec_alloc() flags a count above N / min_weight and keeps the precision", {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(100, 100),
    mean = c(40, 60),
    sd = c(10, 20)
  )
  n <- c(70, 30)
  W <- c(0.5, 0.5)
  se <- sqrt(sum(W^2 * f$sd^2 * (1 / n - 1 / f$N)))
  out <- prec_alloc(transform(f, min_weight = c(2, NA)), n = n)
  expect_identical(out$detail$.within_bounds, c(FALSE, TRUE))
  expect_equal(out$detail$.upper, c(50, 100))
  expect_equal(out$se, se, tolerance = 1e-12)
  expect_identical(out$se, prec_alloc(f, n = n)$se)
})

test_that("n_alloc_joint() honors a min_weight column", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(200, 300, 500),
    unit_cost = c(1, 2, 1.5),
    min_weight = c(2.5, NA, 2)
  )
  meas <- data.frame(
    stratum = rep(c("A", "B", "C"), 2),
    name = rep(c("y1", "y2"), each = 3),
    mean = c(50, 60, 55, 20, 30, 25),
    sd = c(20, 12, 10, 10, 6, 8)
  )
  tg <- data.frame(name = c("y1", "y2"), cv = c(0.012, 0.016))
  fit <- n_alloc_joint(fr, meas, targets = tg)
  expect_equal(fit$continuous$detail$.upper, c(80, 300, 250))
  expect_equal(fit$continuous$detail$.n[1], 80, tolerance = 1e-8)
  expect_lte(fit$detail$.n[1], 80)
  expect_true(fit$continuous$detail$.binding[1])
  expect_identical(fit$status, "optimal")

  back <- n_alloc_joint(prec_alloc_joint(fit, solution = "continuous"))
  expect_equal(
    back$continuous$detail$.n,
    fit$continuous$detail$.n,
    tolerance = 1e-6
  )
  expect_equal(back$continuous$detail$.upper, fit$continuous$detail$.upper)
  over <- prec_alloc_joint(
    fr,
    n = c(90, 100, 200),
    measures = meas,
    targets = tg
  )
  expect_identical(over$bounds$.upper_violation, c(TRUE, FALSE, FALSE))
})

## C20. Fractional and stepped caps from min_weight

test_that("whole counts stay inside a fractional min_weight cap with steps", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(400, 300, 90),
    sd = c(10, 20, 5),
    mean = c(50, 80, 20)
  )
  frac <- n_alloc(transform(fr, min_weight = c(38, NA, NA)), n = 100)
  expect_equal(frac$continuous$detail$.n[1], 400 / 38)
  expect_identical(frac$detail$.n[1], 10L)
  expect_identical(sum(frac$detail$.n), 100L)

  ## The cap 400 / 8.7 = 45.98 holds 44 in steps of 4.
  stepped <- n_alloc(
    transform(fr, n_step = 4, min_weight = c(8.7, NA, NA)),
    n = 120
  )
  expect_equal(stepped$continuous$detail$.upper[1], 44)
  expect_true(all(stepped$detail$.n %% 4L == 0L))
  expect_lte(stepped$detail$.n[1], 44L)
  expect_identical(sum(stepped$detail$.n), 120L)
})

## Oracle: the closed form of the stratified cv, as in C12. The cap of each
## stratum is N / min_weight, a fraction of a unit above its whole part.
test_that("a fractional min_weight cap keeps the whole design at its cv target", {
  cv_of <- function(f, n) {
    W <- f$N / sum(f$N)
    sqrt(sum(W^2 * f$sd^2 * (1 / n - 1 / f$N))) / sum(W * f$mean)
  }
  f <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(500, 300, 200),
    sd = c(10, 20, 5),
    mean = c(50, 60, 40)
  )
  grid <- expand.grid(
    rate = c(0.135, 0.11, 0.27),
    slack = c(1.02, 1.1, 1.3),
    alloc = c("power", "proportional"),
    sd_b = c(20, 6),
    stringsAsFactors = FALSE
  )
  checked <- 0L
  above <- 0L
  for (i in seq_len(nrow(grid))) {
    f$sd[2] <- grid$sd_b[i]
    cap <- grid$rate[i] * f$N
    target <- cv_of(f, floor(cap)) * grid$slack[i]
    fit <- n_alloc(
      transform(f, min_weight = 1 / grid$rate[i]),
      cv = target,
      alloc = grid$alloc[i]
    )
    label <- paste(grid[i, ], collapse = " ")
    expect_lte(
      cv_of(f, fit$detail$.n),
      target * (1 + 1e-12),
      label = label
    )
    expect_true(all(fit$detail$.n <= cap + 1e-9), info = label)
    checked <- checked + 1L
    above <- above + any(fit$continuous$detail$.n > floor(cap) + 1e-9)
  }
  expect_identical(checked, 36L)
  expect_gt(above, 0L)
})

test_that("a target only the fractional part of a min_weight cap reaches is an error", {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(100, 100),
    sd = c(10, 10),
    mean = c(50, 50),
    min_weight = 100 / 10.5
  )
  W <- c(0.5, 0.5)
  cv_at <- function(n) sqrt(sum(W^2 * 100 * (1 / n - 1 / 100))) / 50
  target <- (cv_at(c(10.5, 10.5)) + cv_at(c(10, 10))) / 2
  expect_error(
    n_alloc(f, cv = target, alloc = "proportional"),
    "unattainable in whole units under the stratum ceilings"
  )
})

## Oracle: closed form, as in C15, with the caps 400 / 10 and 300 / 15.
test_that("a joint target reached only at the min_weight caps holds its strata there", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(400, 300, 300),
    min_weight = c(10, 15, NA)
  )
  W <- fr$N / sum(fr$N)
  cap <- c(40, 20)
  s1 <- c(12, 9, 0)
  s2 <- c(10, 15, 20)
  m1 <- c(50, 40, 45)
  m2 <- c(30, 35, 25)
  meas <- data.frame(
    stratum = rep(fr$stratum, 2),
    name = rep(c("y1", "y2"), each = 3),
    mean = c(m1, m2),
    sd = c(s1, s2)
  )
  v1 <- sum(W[1:2]^2 * s1[1:2]^2 * (1 / cap - 1 / fr$N[1:2]))
  cv1 <- sqrt(v1) / sum(W * m1)
  n_c <- 60
  v2 <- sum(W[1:2]^2 * s2[1:2]^2 * (1 / cap - 1 / fr$N[1:2])) +
    W[3]^2 * s2[3]^2 * (1 / n_c - 1 / fr$N[3])
  cv2 <- sqrt(v2) / sum(W * m2)
  fit <- n_alloc_joint(
    fr,
    meas,
    targets = data.frame(name = c("y1", "y2"), cv = c(cv1, cv2))
  )
  expect_equal(fit$continuous$detail$.n, c(cap, n_c), tolerance = 1e-6)
  expect_equal(fit$detail$.n, c(cap, n_c))
  expect_error(
    n_alloc_joint(
      fr,
      meas,
      targets = data.frame(name = c("y1", "y2"), cv = c(cv1 * (1 - 1e-4), cv2))
    ),
    "precision targets are infeasible"
  )
})

test_that("a joint target taken at the min_weight caps returns the caps", {
  tg0 <- data.frame(name = "y", domain = ".overall", level = NA, moe = 1e6)
  checked <- 0L
  for (i in 1:40) {
    H <- 2L + i %% 3L
    h <- seq_len(H)
    fr <- data.frame(stratum = letters[h], N = 20 + (7 * i * h) %% 180)
    meas <- data.frame(
      stratum = fr$stratum,
      name = "y",
      mean = 20 + (11 * i + 5 * h) %% 40,
      sd = 5 + (3 * i + 7 * h) %% 20
    )
    cap <- pmin(fr$N, 3 + (5 * i + 2 * h) %% 12)
    tg <- tg0
    tg$moe <- prec_alloc_joint(fr, meas, targets = tg0, n = cap)$detail$.moe[1]
    fit <- n_alloc_joint(
      transform(fr, min_weight = fr$N / cap),
      meas,
      targets = tg
    )
    expect_equal(fit$detail$.n, cap, info = paste("case", i))
    checked <- checked + 1L
  }
  expect_identical(checked, 40L)
})

## C21. Invariant sweep: whole counts respect min_weight beside the other
## caps, on every mode and rule, and refits keep the column.

test_that("whole counts respect min_weight, max_n_stratum and max_weight", {
  skip_on_cran()
  set.seed(20261207)
  rules <- c("neyman", "optimal", "proportional", "power")
  modes <- c("n", "cv", "budget")
  reached <- character(0)
  bind_wmin <- 0L
  bind_maxn <- 0L
  refits <- 0L
  for (i in 1:144) {
    H <- sample(3:7, 1)
    N <- sample(12:5000, H)
    f <- data.frame(
      stratum = letters[seq_len(H)],
      N = N,
      sd = stats::runif(H, 1, 30),
      mean = stats::runif(H, 20, 80),
      unit_cost = stats::runif(H, 1, 5)
    )
    wmin <- ifelse(stats::runif(H) < 0.6, stats::runif(H, 1, 25), NA)
    f$min_weight <- wmin
    with_maxn <- i %% 3L == 1L
    with_maxw <- i %% 3L == 2L
    maxn <- if (with_maxn) {
      ifelse(stats::runif(H) < 0.5, stats::runif(H, 5, N), NA)
    }
    if (with_maxw) {
      f$max_weight <- ifelse(
        stats::runif(H) < 0.7,
        pmax(wmin, 1, na.rm = TRUE) * stats::runif(H, 1.5, 6),
        NA
      )
    }
    rule <- rules[(i - 1L) %% 4L + 1L]
    mode <- modes[((i - 1L) %/% 4L) %% 3L + 1L]
    upper <- pmin(N, maxn %||% Inf, N / wmin, na.rm = TRUE)
    lower <- if (with_maxw) pmax(1, N / f$max_weight, na.rm = TRUE) else 1
    lower <- pmax(lower, 1)
    n_mid <- round(
      sum(lower) + stats::runif(1, 0.2, 0.9) * (sum(upper) - sum(lower))
    )
    base <- tryCatch(
      n_alloc(f, n = n_mid, alloc = rule, max_n_stratum = maxn),
      error = function(e) NULL
    )
    if (is.null(base)) {
      next
    }
    fit <- switch(
      mode,
      n = base,
      cv = tryCatch(
        n_alloc(
          f,
          cv = base$continuous$cv * 1.01,
          alloc = rule,
          max_n_stratum = maxn
        ),
        error = function(e) NULL
      ),
      budget = tryCatch(
        n_alloc(
          f,
          budget = sum(base$continuous$detail$.n * f$unit_cost),
          alloc = rule,
          max_n_stratum = maxn
        ),
        error = function(e) NULL
      )
    )
    if (is.null(fit)) {
      next
    }
    label <- paste(mode, rule)
    d <- fit$continuous$detail
    has_w <- !is.na(wmin)
    expect_true(
      all(fit$detail$.n[has_w] <= floor(N[has_w] / wmin[has_w] + 1e-9)),
      info = paste(i, label)
    )
    if (with_maxn) {
      has_m <- !is.na(maxn)
      expect_true(
        all(fit$detail$.n[has_m] <= floor(maxn[has_m] + 1e-9)),
        info = paste(i, label)
      )
    }
    if (with_maxw) {
      has_x <- !is.na(f$max_weight)
      expect_true(
        all(
          N[has_x] / fit$detail$.n[has_x] <= f$max_weight[has_x] * (1 + 1e-12)
        ),
        info = paste(i, label)
      )
    }
    ## The source of a binding upper bound is the tightest cap.
    cap_m <- if (with_maxn) ifelse(is.na(maxn), Inf, maxn) else rep(Inf, H)
    cap_w <- ifelse(is.na(wmin), Inf, N / wmin)
    expect_src <- ifelse(
      cap_w < pmin(N, cap_m),
      "min_weight",
      ifelse(cap_m < N, "max_n_stratum", "N")
    )
    on_upper <- d$.binding &
      abs(d$.n - d$.upper) < 1e-6 &
      abs(d$.n - d$.lower) >= 1e-6
    expect_identical(
      d$.bound_source[on_upper],
      expect_src[on_upper],
      info = paste(i, label)
    )
    expect_equal(d$.upper, pmin(N, cap_m, cap_w), info = paste(i, label))
    bind_wmin <- bind_wmin + sum(d$.bound_source %in% "min_weight")
    bind_maxn <- bind_maxn + sum(d$.bound_source %in% "max_n_stratum")
    reached <- union(reached, label)

    ## Refits read the stored frame, which keeps the column.
    expect_identical(summary(fit)$bounds$upper, d$.upper)
    if (mode == "n") {
      again <- predict(fit, data.frame(n = n_mid), solution = "continuous")
      expect_equal(
        again$.se,
        fit$continuous$se,
        tolerance = 1e-10,
        info = paste(i, label)
      )
      refits <- refits + 1L
    }
  }
  expect_setequal(reached, as.vector(outer(modes, rules, paste)))
  expect_gt(bind_wmin, 20L)
  expect_gt(bind_maxn, 5L)
  expect_gt(refits, 20L)
})

## A fractional ceiling in a domain

## With domains, the re-solve under the whole ceilings did not run, so
## the capped stratum lost its fraction and nothing made it up: domain D1
## was fielded at (16, 22) with cv 0.0507 against 0.05. It now runs per
## domain. Rung 1: the domain cv is the stratified closed form
## sqrt(sum W^2 S^2 / n (1 - n / N)) / mean with W = 1 / 2, and A2 = 59
## is the least whole size that meets it beside A1 = 16. At a ceiling
## of 15.9 only the fraction reaches the target, so it is refused.
test_that("a fractional ceiling in a domain is met at the whole counts", {
  fr <- data.frame(
    stratum = c("A1", "A2", "B1", "B2"),
    domain = c("D1", "D1", "D2", "D2"),
    N = 1000,
    sd = c(40, 10, 10, 10),
    mean = 100
  )
  cap <- function(a1) c(A1 = a1, A2 = 1000, B1 = 1000, B2 = 1000)
  fit <- n_alloc(
    fr,
    cv = 0.05,
    alloc = "proportional",
    domains = "domain",
    max_n_stratum = cap(16.5)
  )
  expect_identical(fit$detail$.n, c(16L, 59L, 2L, 2L))
  cv_d1 <- function(n) {
    sqrt(sum(0.25 * c(40, 10)^2 / n * (1 - n / 1000))) / 100
  }
  expect_lte(cv_d1(c(16, 59)), 0.05)
  expect_gt(cv_d1(c(16, 58)), 0.05)
  field <- prec_alloc(fr, n = fit$detail$.n, domains = "domain")
  expect_equal(field$domains$.cv[1], cv_d1(c(16, 59)))
  expect_true(all(field$domains$.cv <= 0.05))
  for (a1 in c(15.9, 15)) {
    expect_error(
      n_alloc(
        fr,
        cv = 0.05,
        alloc = "proportional",
        domains = "domain",
        max_n_stratum = cap(a1)
      ),
      "target 'cv' is unattainable in domain 'D1'"
    )
  }
})
