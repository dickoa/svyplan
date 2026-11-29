## The three-stage element-in-PSU term from a sample

vc3_frame <- function() {
  set.seed(11)
  fr <- expand.grid(k = 1:20, ssu = 1:20, psu = 1:40)
  a <- rnorm(40, 0, 8)
  b <- rnorm(800, 0, 8)
  fr$y <- 50 + a[fr$psu] + b[(fr$psu - 1) * 20 + fr$ssu] + rnorm(nrow(fr), 0, 3)
  fr
}
vc3_sample <- function(fr, seed, n_ssu) {
  set.seed(seed)
  do.call(
    rbind,
    lapply(sample(40, 10), function(i) {
      do.call(
        rbind,
        lapply(sample(20, n_ssu), function(j) {
          u <- fr[fr$psu == i & fr$ssu == j, ][sample(20, 10), ]
          u$w2 <- 20 / n_ssu
          u$w3 <- 2
          u
        })
      )
    })
  )
}

# Rung 2. The frame's icc_1 is B / (B + E) with B = A^2 var(T_i) and
# E = A sum N_i^2 S_i^2 over the 40 PSUs.
test_that("the frame's icc_1 is its definition", {
  fr <- vc3_frame()
  t_i <- tapply(fr$y, fr$psu, sum)
  s2_i <- tapply(fr$y, fr$psu, var)
  b <- 40^2 * var(t_i)
  e <- 40 * sum(400^2 * s2_i)
  vc <- suppressWarnings(varcomp(y ~ psu / ssu, data = fr))
  expect_equal(unname(vc$icc[1]), b / (b + e), tolerance = 1e-12)
})

# Rung 3, 4 Monte Carlo standard errors of the frame value.
test_that("a three-stage sample estimates icc_1 without bias", {
  skip_on_cran()
  fr <- vc3_frame()
  truth <- suppressWarnings(varcomp(y ~ psu / ssu, data = fr))
  want <- c(truth$icc[1], truth$varb, truth$varw[1])
  for (n_ssu in c(2, 10)) {
    est <- t(vapply(
      seq_len(400),
      function(r) {
        v <- suppressWarnings(varcomp(
          y ~ psu / ssu,
          data = vc3_sample(fr, 500 + r, n_ssu),
          weights = ~ w2 + w3
        ))
        c(v$icc[1], v$varb, v$varw[1])
      },
      numeric(3)
    ))
    z <- (colMeans(est) - want) / (apply(est, 2, sd) / sqrt(nrow(est)))
    expect_true(all(abs(z) < 4), info = paste(n_ssu, "SSUs"))
  }
})

test_that("a PSU observed in full at one element has no within spread", {
  ## Rung 1: a census PSU of one element and a census PSU of two equal
  ## elements share the total and have zero spread, so the PSU stage agrees.
  s <- data.frame(
    psu = c(1, rep(2:4, each = 4)),
    ssu = c(1, rep(2:7, each = 2)),
    y = 11:23,
    w2 = c(1, rep(2, 12)),
    w3 = c(1, rep(2, 12))
  )
  s$w <- s$w2 * s$w3
  d <- rbind(transform(s[1, ], y = 5.5), transform(s[1, ], y = 5.5), s[-1, ])
  for (wf in list(~ w2 + w3, ~w)) {
    single <- suppressWarnings(varcomp(y ~ psu / ssu, data = s, weights = wf))
    pair <- suppressWarnings(varcomp(y ~ psu / ssu, data = d, weights = wf))
    expect_true(all(is.finite(c(single$varb, single$varw, single$var_ratio))))
    expect_equal(single$varb, pair$varb, tolerance = 1e-12)
    expect_equal(single$icc[[1]], pair$icc[[1]], tolerance = 1e-12)
    expect_equal(single$varw, pair$varw, tolerance = 1e-12)
    expect_equal(single$icc, pair$icc, tolerance = 1e-12)
  }
  two <- lapply(list(s, d), function(x) {
    suppressWarnings(varcomp(y ~ psu, data = x, weights = ~w))
  })
  expect_equal(two[[1]]$varw, two[[2]]$varw, tolerance = 1e-12)
  expect_equal(two[[1]]$icc, two[[2]]$icc, tolerance = 1e-12)
})

test_that("a population singleton gets no within variance, a sampled one the mean", {
  expect_identical(
    .vc_fill_singletons(c(NA, NA, 2, 4), size = c(1, 3, 5, 5)),
    c(0, 3, 2, 4)
  )
  expect_identical(
    .vc_fill_singletons(c(NA, 2, 4), size = c(1, 5, 5)),
    c(0, 2, 4)
  )
  for (size in list(c(1, 1), c(1, 3))) {
    expect_warning(
      out <- .vc_fill_singletons(c(NA, NA), size = size),
      "all clusters are singletons"
    )
    expect_identical(out, c(0, 0))
  }
})

test_that("a weight below 1 is refused as no expansion factor", {
  s <- data.frame(
    psu = rep(1:4, each = 2),
    ssu = rep(1:4, each = 2),
    y = c(3, 6, 4, 6, 11, 14, 10, 16),
    w2 = 0.5,
    w3 = 1
  )
  msg <- "must be at least 1, since they are read as expansion factors"
  expect_error(varcomp(y ~ psu / ssu, data = s, weights = ~ w2 + w3), msg)
  expect_error(varcomp(y ~ psu, data = s, weights = ~w2), msg)
  expect_error(varcomp(s$y, stage_id = list(s$psu), weights = s$w2), msg)
  s$w2 <- 1 - 1e-12
  expect_no_error(suppressWarnings(varcomp(y ~ psu, data = s, weights = ~w2)))
})
