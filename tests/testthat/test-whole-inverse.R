## Exact whole allocation at a fixed total

## Every allocation of `total` with lo <= n <= hi, by recursion.
whole_grid <- function(lo, hi, total) {
  out <- list()
  walk <- function(h, left, cur) {
    if (h == length(lo)) {
      if (left >= lo[h] && left <= hi[h]) {
        out[[length(out) + 1L]] <<- c(cur, left)
      }
      return(invisible())
    }
    if (lo[h] > left) {
      return(invisible())
    }
    for (v in lo[h]:min(hi[h], left)) {
      walk(h + 1L, left - v, c(cur, v))
    }
  }
  walk(1L, total, integer())
  do.call(rbind, out)
}

## W1. The two worked examples of Wright (2014), Sections 2.3 and 4.2

test_that("the Wright (2014) examples give the published allocations", {
  fr <- data.frame(
    stratum = c("1", "2", "3"),
    N = c(47, 61, 41),
    var = c(100, 36, 16)
  )
  var_total <- function(n) sum(fr$N^2 * fr$var * (1 / n - 1 / fr$N))

  ## Section 2.3: rounding the Neyman shares (4.70, 3.66, 1.64) gives
  ## (5, 4, 1) with a variance of 97,013, and the optimum is (4, 4, 2).
  fit <- n_alloc(fr, n = 10, alloc = "neyman")
  expect_identical(fit$detail$.n, c(4L, 4L, 2L))
  expect_equal(var_total(fit$detail$.n), 94610, tolerance = 1e-12)
  expect_equal((sum(fr$N) * fit$se)^2, 94610, tolerance = 1e-10)
  expect_equal(round(var_total(c(5, 4, 1))), 97013)

  ## Section 4.2, Table 1: under 1 <= n1 <= 5, 2 <= n2 <= 6, 3 <= n3 <= 4.
  fit_m <- n_alloc(
    fr,
    n = 10,
    alloc = "neyman",
    min_n_stratum = c(1, 2, 3),
    max_n_stratum = c(5, 6, 4)
  )
  expect_identical(fit_m$detail$.n, c(4L, 3L, 3L))
  expect_equal(
    var_total(fit_m$detail$.n),
    101290 + 1 / 3,
    tolerance = 1e-12
  )
})

## W2. Enumeration over every whole allocation of the total

test_that("fixed-n Neyman, power and equal-cost optimal reach the enumerated minimum", {
  set.seed(2026)
  worse <- character()
  rules <- character()
  for (trial in seq_len(60L)) {
    H <- sample(2:4, 1L)
    N <- sample(8:40, H, replace = TRUE)
    sd_h <- round(runif(H, 0, 18), 1)
    if (runif(1L) < 0.2) {
      sd_h[sample(H, 1L)] <- 0
    }
    if (all(sd_h == 0)) {
      next
    }
    mean_h <- round(runif(H, 20, 80))
    deff_h <- round(runif(H, 1, 2), 2)
    resp_h <- if (runif(1L) < 0.5) rep(1, H) else round(runif(H, 0.5, 1), 2)
    lo <- sample(1:3, H, replace = TRUE)
    hi <- pmin(N, lo + sample(3:12, H, replace = TRUE))
    if (sum(hi) - sum(lo) < 2L) {
      next
    }
    n_tot <- sample((sum(lo) + 1L):(sum(hi) - 1L), 1L)
    fr <- data.frame(
      stratum = letters[seq_len(H)],
      N = N,
      sd = sd_h,
      mean = mean_h,
      unit_cost = 3.5,
      deff = deff_h,
      resp_rate = resp_h
    )
    grid <- whole_grid(lo, hi, n_tot)
    A <- list(
      neyman = (N * sd_h)^2 * deff_h / resp_h,
      optimal = (N * sd_h)^2 * deff_h / resp_h,
      power = ((N * mean_h)^0.5 * sd_h / mean_h)^2 * deff_h / resp_h
    )
    for (rule in names(A)) {
      fit <- n_alloc(
        fr,
        n = n_tot,
        alloc = rule,
        min_n_stratum = lo,
        max_n_stratum = hi
      )
      got <- fit$detail$.n
      objective <- function(n) sum(A[[rule]] / n)
      best <- min(apply(grid, 1L, objective))
      if (
        sum(got) != n_tot ||
          any(got < lo | got > hi) ||
          objective(got) > best * (1 + 1e-12)
      ) {
        worse <- c(worse, sprintf("%d %s", trial, rule))
      }
      rules <- c(rules, rule)
    }
  }
  expect_identical(worse, character())
  expect_setequal(unique(rules), c("neyman", "optimal", "power"))
})

## W3. Domain floors, by enumeration over the allocations that meet them

test_that("min_n_domain at a fixed n keeps the enumerated minimum", {
  set.seed(31)
  worse <- integer()
  checked <- 0L
  for (i in seq_len(40L)) {
    N <- sample(8:40, 4L, replace = TRUE)
    sd_h <- round(runif(4L, 0.5, 9), 1)
    fd <- data.frame(
      region = rep(c("N", "S"), each = 2L),
      stratum = c("U", "R", "U", "R"),
      N = N,
      sd = sd_h,
      mean = 50
    )
    fl <- sample(4:min(sum(N[1:2]), sum(N[3:4]), 20L), 1L)
    if (sum(N) - 2L * fl < 4L) {
      next
    }
    n <- sample((2L * fl + 2L):min(sum(N) - 2L, 2L * fl + 30L), 1L)
    fit <- suppressWarnings(
      n_alloc(fd, n = n, domains = "region", min_n_domain = fl)
    )
    grid <- whole_grid(rep(1L, 4L), N, n)
    grid <- grid[
      grid[, 1] + grid[, 2] >= fl & grid[, 3] + grid[, 4] >= fl,
      ,
      drop = FALSE
    ]
    A <- (N * sd_h)^2
    best <- min(apply(grid, 1L, function(x) sum(A / x)))
    got <- fit$detail$.n
    if (
      sum(got) != n ||
        sum(got[1:2]) < fl ||
        sum(got[3:4]) < fl ||
        sum(A / got) > best * (1 + 1e-12)
    ) {
      worse <- c(worse, i)
    }
    checked <- checked + 1L
  }
  expect_identical(worse, integer())
  expect_gt(checked, 30L)
})

## W4. The C routine against marginal analysis written out in R

## One unit at a time to the largest gain A / (n (n + 1)), ties to the first
## stratum, then to zero weights in stratum order once the rest are full.
greedy_inverse <- function(A, lo, hi, total) {
  n <- as.numeric(lo)
  rem <- total - sum(n)
  while (rem > 0) {
    open <- which(A > 0 & n < hi)
    j <- if (length(open) > 0L) {
      open[which.max(A[open] / (n[open] * (n[open] + 1)))]
    } else {
      which(n < hi)[1L]
    }
    n[j] <- n[j] + 1
    rem <- rem - 1
  }
  as.integer(n)
}

test_that("the solver equals marginal analysis, including ties and zeros", {
  set.seed(42)
  H <- 120L
  A <- runif(H, 0.1, 100)^2
  A[c(10, 50, 90)] <- 0
  lo <- sample(1:5, H, replace = TRUE)
  hi <- lo + sample(5:40, H, replace = TRUE)
  tot <- sum(lo) + 1200L
  got <- svyplan:::.whole_inverse(A, lo, hi, tot)
  ref <- greedy_inverse(A, lo, hi, tot)
  pos <- A > 0
  expect_equal(
    sum(A[pos] / got[pos]),
    sum(A[pos] / ref[pos]),
    tolerance = 1e-12
  )
  expect_identical(sum(got), tot)
  expect_true(all(got >= lo & got <= hi))

  full <- sum(hi[pos]) + sum(lo[!pos]) + 5L
  got_full <- svyplan:::.whole_inverse(A, lo, hi, full)
  expect_identical(got_full, greedy_inverse(A, lo, hi, full))
  expect_identical(got_full[pos], as.integer(hi[pos]))

  expect_identical(
    svyplan:::.whole_inverse(rep(10, 4), rep(1, 4), rep(10, 4), 6),
    c(2L, 2L, 1L, 1L)
  )
  expect_identical(
    svyplan:::.whole_inverse(c(4, 1, 4, 1), rep(1, 4), rep(9, 4), 11),
    greedy_inverse(c(4, 1, 4, 1), rep(1, 4), rep(9, 4), 11)
  )
})

test_that("the solver handles totals at the bounds, zero weights and large counts", {
  lo <- c(1, 2, 3)
  hi <- c(5, 6, 4)
  A <- c(9, 4, 1)
  expect_identical(svyplan:::.whole_inverse(A, lo, hi, 6), c(1L, 2L, 3L))
  expect_identical(svyplan:::.whole_inverse(A, lo, hi, 15), c(5L, 6L, 4L))
  expect_identical(
    svyplan:::.whole_inverse(c(0, 0, 0), lo, hi, 9),
    greedy_inverse(c(0, 0, 0), lo, hi, 9)
  )
  expect_error(
    svyplan:::.whole_inverse(A, lo, hi, 16),
    "no integer allocation reaches total 16"
  )

  ## Past the integer range: weights (1, 4) at a total of 3k give (k, 2k),
  ## since no single move gains more than it loses.
  k <- 2^31 + 1
  big <- .Call(
    svyplan:::C_whole_inverse,
    c(1, 4),
    c(1, 1),
    c(2^52, 2^52),
    3 * k
  )
  expect_identical(big, c(k, 2 * k))

  f <- data.frame(N = rep(2^53, 1024), sd = seq_len(1024))
  fit <- n_alloc(f, n = 2048)
  expect_identical(sum(fit$detail$.n), 2048L)
  expect_identical(
    as.integer(.Call(
      svyplan:::C_whole_inverse,
      rep(1, 1024),
      rep(1, 1024),
      f$N,
      2048
    )),
    rep(2L, 1024)
  )
  expect_identical(
    n_alloc(
      data.frame(N = c(1e16, 1e16), sd = c(10, 20)),
      n = 100
    )$detail$.n,
    c(33L, 67L)
  )
})

## W5. strata_bound() and n_alloc() give one whole allocation

test_that("strata_bound() at a fixed n gives the n_alloc() allocation", {
  set.seed(11)
  x <- rlnorm(300, meanlog = 4, sdlog = 1.2)
  for (rule in c("neyman", "power")) {
    sb <- strata_bound(x, n_strata = 4, n = 40, alloc = rule)
    na <- n_alloc(sb$strata, n = 40, alloc = rule, min_n_stratum = 2)
    expect_identical(sb$strata$n, na$detail$.n)
  }
})

test_that("strata_bound() at a fixed n reaches the enumerated minimum", {
  set.seed(11)
  x <- rlnorm(300, meanlog = 4, sdlog = 1.2)
  worse <- integer()
  for (n in 12:40) {
    st <- strata_bound(x, n_strata = 3, n = n, alloc = "neyman")$strata
    A <- (st$N * st$sd)^2
    grid <- whole_grid(pmin(2, st$N), st$N, n)
    best <- min(apply(grid, 1L, function(v) sum(A / v)))
    if (sum(st$n) != n || sum(A / st$n) > best * (1 + 1e-12)) {
      worse <- c(worse, n)
    }
  }
  expect_identical(worse, integer())
})

## W-tie. The cv mode returns the most precise allocation of its least total

test_that("n_alloc(cv = ) with equal costs reaches the enumerated minimum", {
  ## Oracle: every whole allocation of the total and of the total less one.
  variance <- function(fr, n) {
    colSums(fr$N^2 * fr$sd^2 * (1 / t(n) - 1 / fr$N))
  }
  frames <- list(
    data.frame(N = c(40, 30, 10), sd = c(10, 20, 40), mean = 50),
    data.frame(N = c(60, 40, 20), sd = c(10, 20, 30), mean = 50),
    data.frame(N = c(50, 50, 25), sd = c(20, 20, 40), mean = 50)
  )
  checked <- 0
  tied <- 0
  for (fr in frames) {
    fr$stratum <- seq_len(nrow(fr))
    for (cv in seq(0.03, 0.12, by = 0.0025)) {
      for (alloc in c("neyman", "optimal")) {
        fit <- n_alloc(fr, cv = cv, alloc = alloc, min_n_stratum = 1)
        target <- (cv * 50 * sum(fr$N))^2
        all_n <- whole_grid(rep(1, 3), fr$N, fit$n)
        v <- variance(fr, all_n)
        expect_equal(
          (fit$se * sum(fr$N))^2,
          min(v),
          tolerance = 1e-10
        )
        if (fit$n > 3) {
          fewer <- whole_grid(rep(1, 3), fr$N, fit$n - 1)
          expect_gt(min(variance(fr, fewer)), target)
        }
        checked <- checked + 1
        tied <- tied + (sum(v <= target) > 1)
      }
    }
  }
  expect_identical(checked, 222)
  expect_gt(tied, 50)
})

test_that("the least total is kept in a frame with tied allocations", {
  fr <- data.frame(
    stratum = 1:3,
    N = c(4000, 3000, 1000),
    sd = c(10, 20, 40),
    mean = 58.7
  )
  fit <- n_alloc(fr, cv = 0.02)
  expect_identical(fit$n, 215L)
  expect_lt(fit$cv, 0.01998)
  expect_identical(fit$detail$.n, n_alloc(fr, n = 215)$detail$.n)

  ## By domain, each domain is its own problem.
  two <- rbind(transform(fr, d = "a"), transform(fr, d = "b", stratum = 4:6))
  by_domain <- n_alloc(two, cv = 0.02, domains = "d")
  expect_equal(by_domain$domains$.cv, rep(fit$cv, 2), tolerance = 1e-12)

  ## A common step keeps every size on it.
  stepped <- n_alloc(transform(fr, n_step = 5), cv = 0.02)
  expect_true(all(stepped$detail$.n %% 5 == 0))
  expect_lte(stepped$cv, 0.02)
})
