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
  expect_equal(fit$detail$n[1], 90, tolerance = 1e-8)
  expect_identical(fit$detail$n_int[1], 90L)
  expect_equal(fit$detail$weight[1], 200 / 90, tolerance = 1e-10)
  expect_equal(fit$detail$.upper, c(90, 300, 500))
  expect_true(fit$detail$.binding[1])
  expect_identical(fit$detail$.bound_source[1], "max_n_stratum")

  ## Closed form at the cap: the correction is 1 - 90 / 200, not zero.
  se_A <- sqrt(fr$sd[1]^2 * (1 - 90 / 200) / 90)
  expect_equal(fit$detail$.se[1], se_A, tolerance = 1e-10)

  ## The other strata share the rest in proportion to N * sd.
  a <- fr$N[2:3] * fr$sd[2:3]
  expect_equal(fit$detail$n[2:3], 210 * a / sum(a), tolerance = 1e-10)

  fr_col <- transform(fr, max_n_stratum = c(90, NA, NA))
  expect_identical(n_alloc(fr_col, n = 300)$detail$n_int, fit$detail$n_int)
  over <- n_alloc(fr_col, n = 300, max_n_stratum = 110)
  expect_true(all(over$detail$n_int <= 110L))
  expect_equal(over$detail$.upper, c(110, 110, 110))

  back <- n_alloc(prec_alloc(fit), n = 300)
  expect_identical(back$detail$n_int, fit$detail$n_int)
  expect_equal(back$detail$.upper, fit$detail$.upper)

  plan <- svyplan(max_n_stratum = 110)
  expect_identical(
    n_alloc(fr, n = 300, plan = plan)$detail$n_int,
    over$detail$n_int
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
  expect_identical(fit_named$detail$n_int, fit_pos$detail$n_int)
  expect_identical(fit_named$detail$.upper, c(25, 25, 50, 14))
  expect_equal(fit_named$params$min_n_stratum, floors_pos)
  expect_equal(fit_named$params$max_n_stratum, c(NA, NA, NA, 14))
  expect_identical(
    n_alloc(prec_alloc(fit_named), n = 50)$detail$n_int,
    fit_pos$detail$n_int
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
  expect_identical(fj_named$detail$n_int, fj_pos$detail$n_int)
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
    n_alloc(fr_rows, n = 50, max_n_stratum = c("4" = 14))$detail$n_int,
    n_alloc(fr_rows, n = 50, max_n_stratum = c(NA, NA, NA, 14))$detail$n_int
  )
})

test_that("named bounds refuse unknown, duplicate, unnamed and empty entries", {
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

test_that("a ceiling below a floor, a weight cap or a take-all census is refused", {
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
    n_alloc(take, n = 180, min_n_stratum = 120),
    "'min_n_stratum' exceeds population 'N' on 'take_all' stratum 'A'"
  )
  ## Closed form: B and C share 80 in proportion to N * sd, 3000 to 3600.
  ok <- n_alloc(take, n = 180, max_n_stratum = c(NA, 60, 60))
  expect_equal(ok$detail$n, c(100, 80 * c(3000, 3600) / 6600))
  expect_identical(ok$detail$n_int, c(100L, 36L, 44L))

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

test_that("a binding ceiling leaves the budget unspent and the print says so", {
  f <- data.frame(stratum = c("A", "B"), N = c(100, 100), sd = c(10, 20))
  fit <- n_alloc(f, budget = 175, max_n_stratum = c(A = 50))
  expect_identical(fit$detail$n_int, c(50L, 100L))
  expect_equal(fit$params$achieved$cost, 150)
  expect_output(
    print(fit),
    "the budget is not binding at the upper bounds, 25 unspent",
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
test_that("a budget above the census is refused under any ceiling", {
  f <- data.frame(N = c(100, 100), sd = c(10, 10), unit_cost = 1)
  for (cap in list(NULL, c(100, NA), c(99, NA))) {
    expect_error(
      n_alloc(f, budget = 500, max_n_stratum = cap),
      "census bound"
    )
  }
  short <- n_alloc(f, budget = 199.5, max_n_stratum = c(99, NA))
  expect_identical(short$detail$n_int, c(99L, 100L))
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
  expect_equal(bounded$detail$n_int, n)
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
  expect_equal(n_alloc(field, n = 120)$detail$n_int, fit$detail$n_int)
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
  n <- fit$detail$n
  expect_equal(n[1], 120, tolerance = 1e-8)
  expect_equal(fit$detail$weight, fr$N / n, tolerance = 1e-10)
  ## Closed form of the stratified mean's cv with N in the correction. With
  ## the cap there, stratum A would add no variance and B would need less.
  W <- fr$N / sum(fr$N)
  v <- sum(W^2 * meas$sd^2 / n * (1 - n / fr$N))
  expect_equal(sqrt(v) / sum(W * meas$mean), 0.012, tolerance = 1e-8)
  expect_equal(fit$constraints$.achieved, 0.012, tolerance = 1e-8)

  ## A floor equal to the ceiling fixes A at 120, where it keeps a variance.
  fixed <- n_alloc_joint(
    fr,
    meas,
    targets = tg,
    min_n_stratum = c(A = 120),
    max_n_stratum = c(A = 120)
  )
  n <- fixed$detail$n
  expect_identical(n[1], 120)
  v <- sum(W^2 * meas$sd^2 / n * (1 - n / fr$N))
  expect_equal(sqrt(v) / sum(W * meas$mean), 0.012, tolerance = 1e-8)
})

## C7. Joint allocation on element frames

test_that("n_alloc_joint() honors a ceiling column and refuses it on cluster frames", {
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
  expect_lte(fit$detail$n[1], 80 + 1e-8)
  expect_lte(fit$detail$n_int[1], 80)
  expect_equal(fit$detail$.upper, c(80, 300, 250))
  expect_equal(fit$detail$weight[1], 200 / fit$detail$n[1], tolerance = 1e-10)
  expect_identical(fit$operational$status, "optimal")

  back <- n_alloc_joint(prec_alloc_joint(fit))
  expect_equal(back$detail$n, fit$detail$n, tolerance = 1e-6)
  expect_equal(back$detail$.upper, fit$detail$.upper)

  for (rule in c("sum", "worst")) {
    fit_b <- n_alloc_joint(
      fr,
      meas,
      objective = c("y1", "y2"),
      budget = 400,
      objective_rule = rule
    )
    expect_lte(fit_b$detail$n_int[1], 80)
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
  expect_identical(fit$detail$n_int, c(80L, 60L))
  expect_identical(fit$detail$n_int - as.integer(issued), c(0L, 40L))
})

test_that("fractional bounds and steps keep whole counts inside the ceiling", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(400, 300, 90),
    sd = c(10, 20, 5),
    mean = c(50, 80, 20)
  )
  frac <- n_alloc(fr, n = 100, max_n_stratum = c(10.5, NA, NA))
  expect_equal(frac$detail$n[1], 10.5)
  expect_identical(frac$detail$n_int[1], 10L)
  expect_identical(sum(frac$detail$n_int), 100L)

  stepped <- n_alloc(
    transform(fr, n_step = 4),
    n = 120,
    max_n_stratum = c(A = 46)
  )
  expect_true(all(stepped$detail$n_int %% 4L == 0L))
  expect_lte(stepped$detail$n_int[1], 44L)
  expect_identical(sum(stepped$detail$n_int), 120L)

  fit <- n_alloc(fr, n = 200, max_n_stratum = c(NA, 80, NA))
  expect_warning(
    grid <- predict(fit, data.frame(max_n_stratum = c(40, 80, 120))),
    "predict row 1 failed: 'n' exceeds the maximum feasible total \\(stratum ceiling\\)"
  )
  expect_true(is.na(grid$se[1]))
  expect_equal(grid$se[2], n_alloc(fr, n = 200, max_n_stratum = 80)$se)
  expect_lt(grid$se[3], grid$se[2])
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
    d <- fit$detail
    p <- list(a_h = N * S / sqrt(rr), n_total = n, m_h = lo, M_h = hi)
    ok <- identical(d$.upper, as.numeric(hi)) &&
      identical(d$.lower, as.numeric(lo)) &&
      is_bounded_ratio(p, d$n) &&
      sum(d$n_int) == n &&
      all(d$n_int >= ceiling(lo) & d$n_int <= floor(hi))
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
  expect_equal(fit$detail$.upper, c(500, 1000))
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
  expect_equal(fit$detail$n_int, c(56, 40, 20))
  expect_lte(cv_of(f, fit$detail$n_int), 0.0217)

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
    expect_lte(cv_of(f, fit$detail$n_int), target * (1 + 1e-12), label = label)
    expect_true(all(fit$detail$n_int <= cap), info = label)
    expect_equal(fit$detail$n_int, whole$detail$n_int, info = label)
    checked <- checked + 1L
    above <- above + any(fit$detail$n > floor(cap))
  }
  expect_identical(checked, 36L)
  expect_identical(above, 3L)
})

test_that("a target only the fractional part of a ceiling reaches is refused", {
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
test_that("prec_alloc() tells an impossible floor from a count below a floor", {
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
  expect_equal(round(sum(fit$detail$n)) %% 2, 1)
  expect_equal(prec_alloc(fit)$cv, 0.3, tolerance = 1e-6)
  expect_equal(prec_alloc(f, n = c(13, 4))$detail$n_int, c(13, 4))
  expect_equal(prec_alloc(f, n = c(14, 4))$detail$n_int, c(14, 4))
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
      fit$detail$n,
      c(cap, n_c),
      tolerance = 1e-6,
      info = paste("shift", shift)
    )
    expect_equal(fit$detail$n_int, c(cap, n_c), info = paste("shift", shift))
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
    expect_equal(fit$detail$n_int, cap, info = paste("case", i))
    checked <- checked + 1L
  }
  expect_identical(checked, 40L)
})
