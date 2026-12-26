## An icc from a published design effect under the correction by stage
##
## Two oracles, and neither uses the formula of the package. The model oracle
## is the variance of (sample mean - population mean) from the covariance
## matrix of all the units. The frame oracle is the variance of the mean under
## simple random sampling at both stages, from the frame alone.

model_variance <- function(icc, H, M, k, t) {
  S <- diag(1 - icc, H * M) + icc * kronecker(diag(H), matrix(1, M, M))
  u <- rep(-1 / (H * M), H * M)
  taken <- rep(seq_len(H), each = M) <= k & rep(seq_len(M), H) <= t
  u[taken] <- u[taken] + 1 / (k * t)
  drop(t(u) %*% S %*% u)
}

published <- function(icc, take = 10) {
  varcomp(deff = 1 + (take - 1) * icc, take = take)
}

frame_of <- function(prev, M, take) {
  p <- mean(prev)
  S <- var(prev)
  W <- mean(prev * (1 - prev)) * M / (M - 1)
  H <- length(prev)
  list(
    p = p,
    S = S,
    H = H,
    deff = (S + (1 / take - 1 / M) * W) / (p * (1 - p) / take),
    variance = function(k, t) S * (1 / k - 1 / H) + W * (1 / t - 1 / M) / k
  )
}

test_that("the variance is the one of the model of the identity", {
  grid <- expand.grid(
    icc = c(0, 0.02, 0.2),
    H = c(5, 10),
    M = c(5, 20),
    k = c(2, 4),
    t = c(2, 5)
  )
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    fit <- prec_cluster(
      c(g$k, g$t),
      icc = published(g$icc),
      unit_relvar = 1,
      N = c(g$H, g$H * g$M)
    )
    expect_equal(
      fit$cv^2,
      model_variance(g$icc, g$H, g$M, g$k, g$t),
      tolerance = 1e-12
    )
  }
})

test_that("eligibility and multiplicity set the units per PSU", {
  # 8 units per PSU and a take of 4, all of them halved or doubled.
  at <- function(...) {
    prec_cluster(
      c(3, 4),
      icc = published(0.1),
      unit_relvar = 1,
      N = c(6, 48),
      ...
    )$cv^2
  }
  expect_equal(at(eligibility_rate = 0.5), model_variance(0.1, 6, 4, 3, 2))
  expect_equal(at(eligible_per_unit = 2), model_variance(0.1, 6, 16, 3, 8))
})

test_that("a standard error gives the variance of its design effect", {
  by_se <- varcomp(se = sqrt(1.9 * 0.21 / 500), p = 0.3, n = 500, take = 10)
  fit <- prec_cluster(c(4, 5), icc = by_se, N = c(10, 200))
  expect_equal(
    fit$cv^2,
    (0.7 / 0.3) * model_variance(0.1, 10, 20, 4, 5),
    tolerance = 1e-12
  )
})

test_that("the variance differs from the one of a frame by a known term", {
  set.seed(1)
  k <- 40
  for (M in c(50, 100, 200)) {
    for (b in c(10, 20, 25)) {
      f <- frame_of(round(rbeta(400, 4.5, 10.5) * M) / M, M, b)
      for (t in c(b, 5, M)) {
        fit <- prec_cluster(
          c(k, t),
          icc = varcomp(deff = f$deff, take = b),
          p = f$p,
          N = c(f$H, f$H * M)
        )
        term <- f$S /
          (f$H * (b - 1)) *
          ((1 - b / M) * (1 / k - 1 / f$H) - b * (1 / t - 1 / M) / k)
        expect_equal(
          (fit$cv * f$p)^2 / f$variance(k, t),
          1 + term / f$variance(k, t),
          tolerance = 1e-10
        )
        expect_lt(abs(term) / f$variance(k, t), 0.001)
      }
    }
  }
  # With 10 PSUs the term is 8 percent.
  small <- frame_of(rep(c(0.3, 0.7), 5), 10, 2)
  fit <- prec_cluster(
    c(4, 10),
    icc = varcomp(deff = small$deff, take = 2),
    p = 0.5,
    N = c(10, 100)
  )
  expect_equal((fit$cv * 0.5)^2 / small$variance(4, 10), 1.08)
})

test_that("a plan with complete takes has the PSUs that the frame requires", {
  counts <- c(rep(c(8, 12), 30), rep(c(7, 13), 20))
  f <- frame_of(counts / 20, 20, 20)
  needed <- which(sqrt(f$variance(1:100, 20)) / 0.5 <= 0.05)[1]
  vc <- varcomp(deff = 40 / 33, take = 20)
  fit <- n_cluster(
    c(50, 1),
    N = c(100, 2000),
    icc = vc,
    p = 0.5,
    cv = 0.05,
    stage_n = c(NA, 20)
  )
  expect_equal(f$deff, 40 / 33)
  expect_identical(needed, 20L)
  expect_equal(fit$n[[1]], needed)
  expect_equal(fit$cv, sqrt(f$variance(20, 20)) / 0.5)
  # The stored icc stays the published one.
  expect_equal(as.numeric(design_effect(fit)), 40 / 33)
  expect_equal(as.numeric(effective_n(fit)), 400 / (40 / 33))
})

test_that("a design effect of 1 is a simple random sample", {
  vc <- varcomp(deff = 1, take = 20)
  fit <- prec_cluster(c(8, 25), icc = vc, unit_relvar = 1, N = c(40, 1000))
  expect_equal(fit$cv^2, 1 / 200 - 1 / 1000)
})

test_that("every route from a result keeps the source of the icc", {
  vc <- published(0.05, 20)
  call <- function(fun, x, ..., icc = vc, N = c(400, 40000)) {
    fun(x, icc = icc, unit_relvar = 7 / 3, N = N, ...)
  }
  cost <- c(500, 50)
  fit <- call(n_cluster, cost, cv = 0.05)
  prec <- call(prec_cluster, c(40, 20))
  plan <- function(...) call(n_cluster, cost, cv = 0.05, ...)$n

  expect_equal(prec_cluster(fit)$cv, fit$cv)
  expect_equal(
    prec_cluster(fit, resp_rate = 0.8)$cv,
    call(prec_cluster, fit$n, resp_rate = 0.8)$cv
  )
  expect_equal(n_cluster(prec, stage_cost = cost, cv = 0.05)$n, plan())
  grid <- predict(fit, data.frame(N = c(20000, 40000, 120000)))
  expect_equal(
    grid$.stage_1,
    vapply(
      c(20000, 40000, 120000),
      function(N) plan(N = c(400, N))[[1]],
      numeric(1)
    )
  )
  expect_equal(
    predict(fit, data.frame(resp_rate = 0.8))$.stage_1,
    plan(resp_rate = 0.8)[[1]]
  )

  # A typed icc replaces the published one and its source.
  typed <- plan(icc = 0.05)
  expect_lt(typed[[1]], plan()[[1]])
  for (name in c("icc", "icc_1")) {
    row <- predict(fit, setNames(data.frame(0.05), name))
    expect_equal(c(row$.stage_1, row$.stage_2), unname(typed))
  }
  expect_equal(
    n_cluster(prec, stage_cost = cost, cv = 0.05, icc = 0.05)$n,
    typed
  )
  expect_equal(
    prec_cluster(fit, icc = 0.05)$cv,
    call(prec_cluster, fit$n, icc = 0.05)$cv
  )
  expect_null(attributes(fit$params$icc)$source)
})

test_that("the other sources and corrections do not change", {
  at <- function(icc, ...) {
    prec_cluster(c(40, 20), icc = icc, unit_relvar = 1, ...)$cv
  }
  vc <- published(0.05, 20)
  N <- c(400, 40000)
  expect_identical(at(vc), at(vc$icc))
  expect_identical(at(vc, N = N, fpc = "unit"), at(vc$icc, N = N, fpc = "unit"))

  # Frame components with equal PSU means have no variance at complete takes.
  y <- rep(rep(0:1, 5), 12)
  frame <- varcomp(y, stage_id = list(rep(1:12, each = 10)))
  fit <- prec_cluster(c(4, 10), icc = frame, N = c(12, 120))
  expect_equal(fit$cv, 0)
})

test_that("the pair of the help gives the same variance in a stratum", {
  icc <- 0.05
  M <- 100
  a <- icc + (1 - icc) / M
  frame <- data.frame(
    stratum = "s",
    N = 40000,
    N_1 = 400,
    p = 0.3,
    take_2 = 20,
    icc_1 = a / (a + 1 - icc),
    var_ratio_1 = a + 1 - icc
  )
  by_unit <- prec_cluster(
    c(40, 20),
    icc = published(icc, 20),
    p = 0.3,
    N = c(400, 40000)
  )
  expect_equal(prec_alloc(frame, n = 800)$cv, by_unit$cv)
})

test_that("the output states an icc converted from a design effect", {
  vc <- published(0.05, 20)
  shown <- function(x) paste(capture.output(print(x)), collapse = "\n")
  label <- "icc = 0.05 (from deff)"
  in_summary <- "icc_1 +0\\.05 \\(from deff\\)"
  plans <- function(icc, ...) {
    list(
      n_cluster(c(500, 50), icc = icc, unit_relvar = 1, cv = 0.05, ...),
      prec_cluster(c(40, 20), icc = icc, unit_relvar = 1, ...)
    )
  }
  N <- c(400, 40000)
  for (fit in plans(vc, N = N)) {
    expect_match(shown(fit), label, fixed = TRUE)
  }
  fit <- plans(vc, N = N)[[1]]
  expect_match(shown(prec_cluster(fit)), label, fixed = TRUE)
  expect_match(shown(summary(fit)), in_summary)
  expect_equal(summary(fit)$assumptions$icc_1, 0.05)

  # No conversion, no label.
  others <- c(
    plans(vc),
    plans(vc, N = N, fpc = "unit"),
    plans(vc$icc, N = N)
  )
  for (fit in others) {
    expect_no_match(shown(fit), "from deff")
    expect_no_match(shown(summary(fit)), "from deff")
  }
})
