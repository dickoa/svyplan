## The Korn-Graubard interval with a design df

test_that("the beta margin of error never rises with n", {
  seen <- character()
  for (df in c(4, 10, 25, 59, 100, Inf)) {
    moe <- vapply(
      1:60,
      function(n) {
        prec_prop(p = 0.3, n = n, method = "beta", df = df)$moe
      },
      numeric(1)
    )
    expect_true(all(diff(moe) <= 1e-12), info = df)
    seen <- c(seen, format(df))
  }
  # Below about 5 respondents n * t_{n-1}^2 falls, so a df under 4 keeps
  # the interval monotone from the turning point the sizing starts at.
  for (df in 1:3) {
    moe <- vapply(
      5:60,
      function(n) {
        prec_prop(p = 0.3, n = n, method = "beta", df = df)$moe
      },
      numeric(1)
    )
    expect_true(all(diff(moe) <= 1e-12), info = df)
    seen <- c(seen, format(df))
  }
  expect_length(unique(seen), 9L)
})

test_that("the factor is 1 up to n = df + 1 and below 1 after it", {
  df <- 10
  plain <- function(n) prec_prop(p = 0.3, n = n, method = "beta")$moe
  for (n in c(2, 5, 11)) {
    # An unset df reads the reference n - 1, the same as df = n - 1.
    expect_equal(
      prec_prop(p = 0.3, n = n, method = "beta", df = df)$moe,
      prec_prop(p = 0.3, n = n, method = "beta", df = max(n - 1, 1))$moe,
      tolerance = 1e-12
    )
  }
  expect_gt(prec_prop(p = 0.3, n = 40, method = "beta", df = df)$moe, plain(40))
})

## The cluster indicator route

kg_indicator <- function(moe, icc, df) {
  data.frame(
    name = "y",
    p = 0.3,
    moe = moe,
    icc_1 = icc,
    prop_method = "beta",
    df = df
  )
}
kg_design <- function(ind, n_1, take) {
  row <- ind[, setdiff(names(ind), "moe")]
  row$n_1 <- n_1
  row$take_2 <- take
  prec_cluster(row, stage_cost = c(50, 5))
}

# The df reference reads the net size, not the effective size.
test_that("the cluster precision is prec_prop() at the design's net size", {
  for (df in c(5, 25)) {
    for (design in list(c(13, 11), c(5, 6), c(40, 7))) {
      pc <- kg_design(kg_indicator(0.1, 0.05, df), design[1], design[2])
      n_net <- prod(design)
      n_eff <- 0.7 / (0.3 * pc$detail$.cv^2)
      want <- prec_prop(
        p = 0.3,
        n = n_net,
        deff = n_net / n_eff,
        method = "beta",
        df = df
      )$moe
      expect_equal(pc$detail$.moe, want, tolerance = 1e-12)
    }
  }
})

# The sized design meets its margin as the precision side reads it, and one
# PSU fewer at the same take does not, on a pinned grid.
test_that("a Korn-Graubard cluster size round-trips and is minimal", {
  seen <- character()
  for (df in c(5, 25)) {
    for (icc in c(0.02, 0.2)) {
      for (moe in c(0.05, 0.08, 0.12, 0.18, 0.25)) {
        ind <- kg_indicator(moe, icc, df)
        fit <- suppressWarnings(n_cluster(ind, stage_cost = c(50, 5)))
        op <- as.numeric(fit$n)
        at <- suppressWarnings(kg_design(ind, op[1], op[2]))
        expect_lte(at$detail$.moe, moe * (1 + 1e-9))
        if (op[1] > 1) {
          less <- suppressWarnings(kg_design(ind, op[1] - 1, op[2]))
          expect_gt(less$detail$.moe, moe)
        }
        seen <- c(seen, paste(df, icc, moe))
      }
    }
  }
  expect_length(unique(seen), 20L)
})

test_that("each domain's design reads its own net size", {
  ind <- data.frame(
    name = "y",
    p = c(0.3, 0.4),
    moe = 0.1,
    icc_1 = 0.05,
    prop_method = "beta",
    df = 25,
    region = c("N", "S")
  )
  fit <- n_cluster(ind, stage_cost = c(50, 5), domains = "region")
  dom <- fit$domains
  for (d in seq_len(nrow(dom))) {
    row <- ind[d, setdiff(names(ind), c("moe", "region"))]
    row$n_1 <- dom$stage_1[d]
    row$take_2 <- dom$stage_2[d]
    pc <- prec_cluster(row, stage_cost = c(50, 5))
    expect_lte(pc$detail$.moe, 0.1 * (1 + 1e-9))
  }
})

## A Korn-Graubard row in a budget cluster solve

## The budget solve converted the beta row's moe to a cv target once, at
## the factor of an infinite design, so the minimax balanced both rows at
## 1.087 of targets that were wrong for the beta row. It now repeats the
## conversion at each design found, as cv mode does. Here the beta row
## binds, so the continuous take is the one that minimizes that row's
## variance at fixed cost, sqrt(c1 (1 - icc) / (c2 icc)) = sqrt(230), and
## the PSU count spends the budget. The old solve took 21 units per PSU.
test_that("a beta row in a budget cluster solve reads its target at the design", {
  ind <- data.frame(
    name = c("rare", "common"),
    p = c(0.02, 0.30),
    moe = c(0.025, 0.065),
    icc_1 = c(0.08, 0.01),
    prop_method = c("beta", "wald"),
    df = c(5, 5)
  )
  cl <- n_cluster(ind, stage_cost = c(1000, 50), budget = 35000)
  m_star <- sqrt(1000 * 0.92 / (50 * 0.08))
  expect_equal(unname(cl$continuous$n[2]), m_star, tolerance = 1e-6)
  expect_equal(
    unname(cl$continuous$n[1]),
    35000 / (1000 + 50 * m_star),
    tolerance = 1e-6
  )
  target_at <- function(total) {
    svyplan:::.convert_moe_to_cv(transform(ind, alpha = 0.05), rep(total, 2))$cv
  }
  expect_equal(
    cl$continuous$detail$.cv_target,
    target_at(cl$continuous$total_n)
  )
  expect_equal(cl$detail$.cv_target, target_at(cl$total_n))
  expect_true(cl$continuous$detail$.binding[1])
})

## Each design at its own net size, and the df + 1 floor

## The oracle is the Korn-Graubard half-width written out from its
## definition: Clopper-Pearson at the effective size n / deff, scaled by the
## squared ratio of t quantiles at max(n - 1, df) and df. The net total
## solves the margin, then rises to df + 1 when that is larger.
kg_net_total <- function(p, moe, deff, df, alpha = 0.05) {
  half <- function(n) {
    n_eff <- n /
      deff *
      (qt(1 - alpha / 2, max(n - 1, df)) / qt(1 - alpha / 2, df))^2
    x <- p * n_eff
    (qbeta(1 - alpha / 2, x + 1, n_eff - x) -
      qbeta(alpha / 2, x, n_eff - x + 1)) /
      2
  }
  if (half(df + 1) <= moe) {
    return(df + 1)
  }
  uniroot(function(n) half(n) - moe, c(df + 1, 1e6), tol = 1e-12)$root
}

test_that("a beta row sizes the continuous design at its own net size", {
  seen <- character()
  for (df in c(10, 30, 100)) {
    for (take in c(5, 20, 60)) {
      for (moe in c(0.02, 0.05, 0.1)) {
        ind <- kg_indicator(moe, 0.02, df)
        fit <- n_cluster(ind, stage_n = c(NA, take))
        net <- kg_net_total(0.3, moe, 1 + 0.02 * (take - 1), df)
        expect_equal(fit$continuous$total_n, net, tolerance = 1e-8)
        expect_equal(
          unname(fit$n[1]),
          ceiling(net / take - 1e-9),
          info = paste(df, take, moe)
        )
        seen <- c(seen, paste(df, take, moe))
      }
    }
  }
  expect_length(unique(seen), 27L)
})

test_that("each solution reports the target at its own net size", {
  ind <- kg_indicator(0.08, 0.05, 25)
  fit <- n_cluster(ind, stage_cost = c(50, 5))
  target_at <- function(total) {
    svyplan:::.convert_moe_to_cv(transform(ind, alpha = 0.05), total)$cv
  }
  expect_false(isTRUE(all.equal(fit$continuous$total_n, fit$total_n)))
  expect_equal(
    fit$continuous$detail$.cv_target,
    target_at(fit$continuous$total_n)
  )
  expect_equal(fit$continuous$detail$.cv, fit$continuous$detail$.cv_target)
  expect_equal(fit$detail$.cv_target, target_at(fit$total_n))
  expect_false(any(c(".cv_whole", ".min_total") %in% names(fit$indicators)))
})

test_that("a beta row with a large df takes df + 1 respondents", {
  ind <- kg_indicator(0.1, 0.02, 100)
  ind$resp_rate <- 0.8
  ind$eligible_per_unit <- 1.25
  fit <- n_cluster(ind, stage_n = c(NA, 5))
  expect_equal(fit$continuous$total_n, 101, tolerance = 1e-10)
  expect_equal(unname(fit$n[1]), 21)
  free <- n_cluster(ind, stage_cost = c(50, 5))
  expect_gte(free$continuous$total_n, 101 * (1 - 1e-10))
  expect_gte(free$total_n, 101)
  deff <- transform(ind, deff = 1.08, icc_1 = NULL)
  expect_equal(
    n_cluster(deff, stage_n = c(NA, 5))$n[[1]],
    ceiling(n_multi(deff)$n / 5)
  )
})

test_that("each domain takes its own df + 1 floor", {
  ind <- data.frame(
    region = c("N", "S"),
    name = "y",
    p = 0.3,
    moe = c(0.1, 0.03),
    icc_1 = 0.02,
    prop_method = "beta",
    df = 100
  )
  fit <- n_cluster(ind, stage_n = c(NA, 5), domains = "region")
  dom <- fit$continuous$domains
  expect_equal(dom$.total_n[dom$region == "N"], 101, tolerance = 1e-10)
  expect_equal(
    dom$.total_n[dom$region == "S"],
    kg_net_total(0.3, 0.03, 1.08, 100),
    tolerance = 1e-8
  )
  expect_gt(dom$.total_n[dom$region == "S"], 101)
})

test_that("a budget sets the size of a beta row without the floor", {
  ind <- kg_indicator(0.1, 0.02, 100)
  fit <- n_cluster(
    ind,
    stage_cost = c(50, 5),
    stage_n = c(NA, 5),
    budget = 1000
  )
  expect_equal(unname(fit$n), c(13, 5))
  expect_lt(fit$continuous$total_n, 101)
})

test_that("a df + 1 floor above the population is an error", {
  ind <- kg_indicator(0.2, 0.02, 100)
  expect_error(
    n_cluster(ind, stage_n = c(NA, 10), N = c(4, 400), fpc = "stage"),
    "requires at least 101 issued units, above the maximum population total 40"
  )
  expect_no_error(
    n_cluster(
      transform(ind, df = 30),
      stage_n = c(NA, 10),
      N = c(4, 400),
      fpc = "stage"
    )
  )
})

test_that("a joint budget reads each domain's targets at its own net sizes", {
  ind <- data.frame(
    region = c("N", "S"),
    name = "y",
    p = c(0.3, 0.2),
    moe = 0.08,
    icc_1 = 0.05,
    prop_method = "beta",
    df = 25
  )
  fit <- n_cluster(
    ind,
    stage_cost = c(50, 5),
    budget = 6000,
    domains = "region",
    allocation = "joint"
  )
  target_at <- function(dom) {
    total <- dom$.total_n[match(ind$region, dom$region)]
    svyplan:::.convert_moe_to_cv(transform(ind, alpha = 0.05), total)$cv
  }
  expect_false(isTRUE(all.equal(
    fit$continuous$domains$.total_n,
    fit$domains$.total_n
  )))
  expect_equal(
    fit$continuous$detail$.cv_target,
    target_at(fit$continuous$domains)
  )
  expect_equal(fit$detail$.cv_target, target_at(fit$domains))
})
