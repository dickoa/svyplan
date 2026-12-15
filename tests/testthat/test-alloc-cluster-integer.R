## Whole-cluster designs in n mode

cluster_frame <- function(N_1 = NULL) {
  fr <- data.frame(
    stratum = c("North", "South"),
    N = c(40000, 60000),
    sd = c(12, 15),
    mean = c(50, 60),
    icc_1 = c(0.05, 0.08),
    var_ratio_1 = 1,
    cost_1 = c(400, 550),
    cost_2 = c(45, 60)
  )
  if (!is.null(N_1)) {
    fr$N_1 <- N_1
  }
  fr
}

test_that("the whole take stays at its optimum for any factorization of the total", {
  fr <- cluster_frame()
  totals <- 1900:2060
  fits <- lapply(totals, function(n) n_alloc(fr, n = n))
  drift <- vapply(
    fits,
    function(x) {
      max(abs(x$integer$detail$.take_2 - x$detail$.take_2))
    },
    numeric(1L)
  )
  expect_true(all(drift < 1))

  cost <- vapply(fits, function(x) x$integer$cost, numeric(1L))
  psu_cost <- max(fr$cost_1 + fr$cost_2 * 20)
  expect_true(all(abs(diff(cost)) <= psu_cost))
})

test_that("the field total is the closest the whole takes can reach", {
  fr <- cluster_frame()
  for (n in c(1999, 2000, 2001, 2003, 2311)) {
    d <- n_alloc(fr, n = n)$integer$detail
    gap <- abs(n - sum(d$.n))
    expect_lt(gap, max(d$.take_2))
    moved <- abs(n - sum(d$.n) + outer(c(-1, 1), d$.take_2))
    expect_true(all(moved >= gap))
    expect_equal(d$.n, d$.n_1 * d$.take_2)
  }
})

test_that("a binding N_1 bounds the PSU count and loses no units", {
  fr <- cluster_frame(N_1 = c(40, 900))
  for (n in c(2000, 2500, 3000, 3500)) {
    x <- n_alloc(fr, n = n)
    d <- x$integer$detail
    expect_identical(d$.bound_source[[1L]], "N_1")
    expect_true(all(d$.n_1 <= fr$N_1))
    expect_equal(d$.n_1[[1L]], 40L)
    expect_lt(abs(sum(d$.n) - n), max(d$.take_2))
    expect_equal(x$integer$n, sum(d$.n))
  }
})

test_that("moves in several strata at once close the total", {
  fit <- n_alloc(cluster_frame(), n = 1999)
  d <- fit$integer$detail
  expect_equal(d$.take_2, c(13L, 10L))
  expect_equal(sum(d$.n), 1999L)
  expect_equal(fit$integer$n, 1999)
})

test_that("one PSU per stratum reaches the closest total those moves allow", {
  set.seed(8)
  for (i in seq_len(300)) {
    H <- sample(2:6, 1)
    b <- sample(1:30, H, replace = TRUE)
    e <- sample(50:2000, H, replace = TRUE)
    a <- pmax(1L, as.integer(round(e / b)))
    lo <- pmax(1L, a - sample(0:2, H, replace = TRUE))
    hi <- a + sample(0:2, H, replace = TRUE)
    got <- svyplan:::.cluster_close_total(a, b, lo, hi, e)
    expect_true(all(got >= lo & got <= hi & abs(got - a) <= 1L))
    grid <- as.matrix(expand.grid(lapply(seq_len(H), function(h) {
      seq.int(max(lo[h], a[h] - 1L), min(hi[h], a[h] + 1L))
    })))
    gap <- abs(sum(e) - sum(got * b))
    expect_equal(gap, min(abs(sum(e) - grid %*% b)))
    if (all(lo < a & hi > a)) expect_lte(gap, max(b) / 2)
  }
})

test_that("a take is chosen only if its PSU count fits the universe", {
  south <- cluster_frame(N_1 = c(40, 40))[2, ]
  fit <- n_alloc(south, n = 405, min_n_stratum = 405)
  expect_lte(fit$integer$detail$.n_1, 40L)
  expect_gte(fit$integer$n, 405)
  expect_equal(
    fit$integer$detail$.n,
    fit$integer$detail$.n_1 * fit$integer$detail$.take_2
  )
})

test_that("a capped stratum's shortfall moves to strata with room", {
  fr <- cluster_frame(N_1 = c(5000, 1000))
  fit <- n_alloc(fr, n = 20000)
  d <- fit$detail
  di <- fit$integer$detail
  expect_identical(d$.bound_source[[2L]], "N_1")
  expect_true(all(di$.n_1 <= fr$N_1))
  expect_equal(fit$integer$n, 20000)
  expect_gt(di$.n[[1L]], round(d$.n[[1L]]))
})

test_that("a take rises rather than the total falling when every stratum is capped", {
  fr <- cluster_frame(N_1 = c(1000, 1000))
  fit <- n_alloc(fr, n = 23200)
  d <- fit$integer$detail
  expect_equal(fit$integer$n, 23200)
  expect_true(all(d$.n_1 <= fr$N_1))
  expect_equal(d$.n, d$.n_1 * d$.take_2)
  for (n in seq(22800, 23250, by = 50)) {
    op <- n_alloc(fr, n = n)$integer$n
    expect_lte(abs(op - n), 7, label = paste("n =", n))
  }
})

test_that("a shortfall within half a take keeps the cost-optimal take", {
  ## 40 units per PSU hold the cost-optimal take of 37.7.
  fr <- data.frame(
    stratum = "A",
    N = 2000,
    sd = 10,
    mean = 50,
    icc_1 = 0.05,
    var_ratio_1 = 1,
    cost_1 = 1500,
    cost_2 = 20,
    N_1 = 50
  )
  fit <- n_alloc(fr, n = 997)
  d <- fit$detail
  di <- fit$integer$detail
  expect_lt(abs(di$.take_2 - d$.take_2), 1)
  expect_lte(997 - fit$integer$n, di$.take_2 / 2)
  expect_lte(di$.n_1, 50L)
})

test_that("an overshoot beyond half a take is an error naming the smallest design", {
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(1000, 1000),
    sd = 10,
    mean = 50,
    icc_1 = 0.05,
    take_2 = 10,
    cost_1 = 500,
    cost_2 = 50
  )
  expect_error(n_alloc(fr, n = 30, min_n_stratum = 15), "holds 40 units")
  expect_equal(n_alloc(fr, n = 36, min_n_stratum = 15)$integer$n, 40)

  five <- data.frame(
    stratum = letters[1:5],
    N = 1000,
    sd = 10,
    mean = 50,
    icc_1 = 0.05,
    take_2 = 10,
    cost_1 = 500,
    cost_2 = 50
  )
  expect_error(n_alloc(five, n = 30), "holds 50 units")
})

## The field design and prec_alloc() agree

test_that("prec_alloc() at the fielded stage sizes reproduces $integer", {
  fr <- cluster_frame()
  fits <- list(
    n = n_alloc(fr, n = 2000),
    cv = n_alloc(fr, cv = 0.01),
    budget = n_alloc(fr, budget = 3e5),
    stage = n_alloc(
      transform(fr, N_1 = c(2000, 3000)),
      n = 2000,
      fpc = "stage"
    ),
    capped = n_alloc(cluster_frame(N_1 = c(40, 900)), n = 3000)
  )
  for (mode in names(fits)) {
    fit <- fits[[mode]]
    d <- fit$integer$detail
    field <- prec_alloc(fit, n = d$.n, take_2 = d$.take_2)
    expect_equal(field$cv, fit$integer$cv, tolerance = 1e-12, label = mode)
    expect_equal(field$se, fit$integer$se, tolerance = 1e-12, label = mode)
    expect_equal(prec_alloc(fit)$se, fit$integer$se, tolerance = 1e-12)
  }
})

test_that("an element allocation's field design needs no take", {
  fr <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(1000, 2000, 500),
    sd = c(10, 20, 5)
  )
  fit <- n_alloc(fr, n = 301)
  expect_equal(
    prec_alloc(fit, n = fit$integer$detail$.n)$cv,
    fit$integer$cv,
    tolerance = 1e-12
  )
  expect_error(prec_alloc(fit, take_2 = 5), "no cluster stages")
})

test_that("the take_2 override is honored and validated", {
  fit <- n_alloc(cluster_frame(), n = 2000)
  d <- fit$integer$detail
  base <- prec_alloc(fit, n = d$.n)$cv
  expect_false(isTRUE(all.equal(
    prec_alloc(fit, n = d$.n, take_2 = d$.take_2)$cv,
    base
  )))
  expect_equal(
    prec_alloc(fit, n = d$.n, take_2 = 10)$cv,
    prec_alloc(fit, n = d$.n, take_2 = c(10, 10))$cv
  )
  expect_error(prec_alloc(fit, take_2 = c(1, 2, 3)), "one per stratum")
  expect_error(prec_alloc(fit, take_2 = 0), "positive")

  joint <- n_alloc_joint(
    data.frame(
      stratum = c("a", "b"),
      N = c(2e5, 1e5),
      N_1 = c(5e3, 3e3),
      take_2 = 20,
      cost_1 = 300,
      cost_2 = 25
    ),
    measures = data.frame(
      stratum = c("a", "b"),
      name = "y",
      p = c(0.3, 0.4),
      icc_1 = 0.05,
      var_ratio_1 = 1
    ),
    targets = data.frame(name = "y", cv = 0.05)
  )
  same <- prec_alloc_joint(joint, take_2 = 20)$detail$.achieved
  expect_equal(same, prec_alloc_joint(joint)$detail$.achieved)
  expect_false(isTRUE(all.equal(
    prec_alloc_joint(joint, take_2 = 40)$detail$.achieved,
    same
  )))
  expect_identical(summary(prec_alloc_joint(joint))$basis, "integer solution")
  expect_identical(
    summary(prec_alloc_joint(joint, solution = "continuous"))$basis,
    "continuous solution"
  )
  expect_identical(
    summary(prec_alloc_joint(joint, take_2 = 40))$basis,
    "supplied allocation"
  )
})

test_that("a PSU register keeps its own takes", {
  z <- .psu_fixture()
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    psu = z$psu
  )
  expect_error(prec_alloc_joint(fit, take_2 = 10), "PSU register")
})

## A free take at a stage size just below a whole number

## The 2-stage search capped a free take at floor(N / N_1 + 1e-9) while
## prec_alloc() validates against floor(N / N_1). At N / N_1 = 2.999999999
## the search took 3 units per PSU and the assessment of that design
## refused it. Oracle: prec_alloc() on the returned design, the package's
## own validation, for ratios just below and above whole numbers.
test_that("a searched take passes the take cap prec_alloc() applies", {
  checked <- 0L
  for (ratio in c(2.999999999, 3, 3.000000001, 4.9999999999, 5)) {
    f <- data.frame(
      stratum = c("A", "B"),
      N = c(ratio * 1e9, 300),
      N_1 = c(1e9, 100),
      sd = 10,
      mean = 50,
      icc_1 = 0.05,
      cost_1 = 100,
      cost_2 = 10
    )
    fit <- suppressWarnings(n_alloc(f, budget = 6000, alloc = "optimal"))
    take <- fit$integer$detail$.take_2
    expect_true(all(take <= floor(f$N / f$N_1)), info = ratio)
    expect_no_error(
      suppressWarnings(
        prec_alloc(transform(f, take_2 = take), n = fit$integer$detail$.n)
      ),
      message = paste(ratio)
    )
    checked <- checked + 1L
  }
  expect_identical(checked, 5L)
})
