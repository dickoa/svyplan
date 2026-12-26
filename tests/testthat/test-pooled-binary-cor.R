# A binary variable on one full panel of three occasions. A unit whose status
# differs between the first and the last occasion has changed between two
# consecutive ones, so at a common proportion the lag-2 correlation is at
# least twice the lag-1 correlation minus one. The reference values come from
# joint distributions of the unit statuses written out cell by cell.

pooled_calls <- function(cor, occasions = 3, overlap = 1, ...) {
  args <- list(..., occasions = occasions, overlap = overlap, overlap_cor = cor)
  list(
    prec = function() do.call(prec_pooled, c(args, n = 100)),
    size = function() do.call(n_pooled, c(args, moe = 0.08))
  )
}

expect_both_refuse <- function(cor, ..., msg) {
  for (f in pooled_calls(cor, ...)) {
    expect_error(f(), msg, fixed = TRUE)
  }
}

expect_both_accept <- function(cor, ...) {
  calls <- pooled_calls(cor, ...)
  expect_gt(calls$prec()$se, 0)
  expect_gt(calls$size()$continuous$n, 0)
}

# Correlation matrix of binary statuses with cell probabilities `w`
binary_cor <- function(cells, w) {
  stats::cov.wt(cells, w, cor = TRUE, method = "ML")$cor
}

lag_means <- function(R) {
  occ <- nrow(R)
  vapply(
    seq_len(occ - 1L),
    function(m) mean(R[cbind(seq_len(occ - m), seq_len(occ - m) + m)]),
    numeric(1)
  )
}

## Three occasions, refused below the bound

test_that("an impossible lag-2 correlation is refused by both functions", {
  expect_both_refuse(
    c(0.7, 0.1),
    msg = "with three occasions, full overlap and a proportion, 'overlap_cor' at lag 2 must be at least 0.4 when it is 0.7 at lag 1. The supplied value is 0.1",
    p = 0.5
  )
  expect_both_refuse(
    c(1, 0.9),
    msg = "must be at least 1 when it is 1 at lag 1. The supplied value is 0.9",
    p = 0.5
  )
})

test_that("the bound holds at every common proportion", {
  for (p in c(0.01, 0.1, 0.3, 0.5, 0.8, 0.99)) {
    for (r1 in c(0.55, 0.7, 0.9, 0.95)) {
      bound <- 2 * r1 - 1
      expect_both_refuse(
        c(r1, bound - 0.01),
        msg = "'overlap_cor' at lag 2",
        p = p
      )
      expect_both_accept(c(r1, bound), p = p)
      expect_both_accept(c(r1, bound + 0.01), p = p)
    }
  }
})

test_that("a plan and a predict grid meet the same check", {
  plan <- svyplan(deff = 1.2)
  expect_error(
    prec_pooled(
      p = 0.5,
      n = 100,
      occasions = 3,
      overlap = 1,
      overlap_cor = c(0.7, 0.1),
      plan = plan
    ),
    "'overlap_cor' at lag 2",
    fixed = TRUE
  )

  res <- prec_pooled(
    p = 0.5,
    n = 100,
    occasions = 3,
    overlap = 0.5,
    overlap_cor = c(0.7, 0.1)
  )
  expect_warning(
    grid <- predict(res, data.frame(overlap = c(0.5, 1))),
    "'overlap_cor' at lag 2",
    fixed = TRUE
  )
  expect_identical(is.na(grid$.se), c(FALSE, TRUE))
})

## Three occasions, accepted

test_that("correlations at or above the bound are accepted", {
  expect_both_accept(c(0.7, 0.4), p = 0.5)
  expect_both_accept(c(0.7, 0.5), p = 0.5)
  expect_both_accept(c(0.5, 0), p = 0.5)
  expect_both_accept(c(0, 0.8), p = 0.5)
  expect_both_accept(c(1, 1), p = 0.5)
  expect_both_accept(0.9, p = 0.5)
})

test_that("a geometric decay is accepted at any rate", {
  for (d in c(0, 0.2, 0.5, 0.9, 0.999, 1 - 1e-9, 1)) {
    res <- prec_pooled(
      p = 0.5,
      n = 100,
      occasions = 3,
      overlap = 1,
      cor_decay = d
    )
    expect_gt(res$se, 0)
  }
})

test_that("the bound is attained by a realizable panel at any proportion", {
  # Share `a` of the units changes at each transition, in disjoint groups
  # and in both directions, so the proportion is constant.
  cells <- rbind(
    c(0, 0, 0),
    c(1, 1, 1),
    c(0, 1, 1),
    c(1, 0, 0),
    c(0, 0, 1),
    c(1, 1, 0)
  )
  for (p in c(0.2, 0.5, 0.7)) {
    a <- 0.04
    w <- c(1 - p - 2 * a, p - 2 * a, a, a, a, a)
    expect_equal(colSums(cells * w), rep(p, 3))
    R <- binary_cor(cells, w)
    cor <- lag_means(R)
    expect_equal(cor[2], 2 * cor[1] - 1)
    res <- prec_pooled(
      p = p,
      n = 100,
      occasions = 3,
      overlap = 1,
      overlap_cor = cor
    )
    expect_equal(res$se, sqrt(p * (1 - p) * sum(R) / 9 / 100))
  }
})

test_that("a fit at the bound round trips", {
  fit <- n_pooled(
    p = 0.5,
    moe = 0.08,
    occasions = 3,
    overlap = 1,
    overlap_cor = c(0.7, 0.4)
  )
  expect_equal(fit$n, 111)
  expect_equal(prec_pooled(fit, solution = "continuous")$moe, 0.08)
})

## Outside the condition

test_that("a mean, a ratio and a partial overlap have no binary bound", {
  expect_both_accept(c(0.7, 0.1), var = 0.25, mean = 0.5)
  expect_both_accept(
    c(0.7, 0.1),
    overlap = 0.75,
    p = 0.5
  )
  ratio <- prec_pooled(
    r = 0.5,
    cv_num = 1,
    cv_den = 0.5,
    component_cor = 0.3,
    n = 100,
    occasions = 3,
    overlap = 1,
    overlap_cor = c(0.7, 0.1)
  )
  expect_gt(ratio$se, 0)
})

test_that("four occasions accept the lag averages of a realizable panel", {
  # Changes of 10, 25 and 10 percent at the three transitions, in disjoint
  # groups and in both directions. The averages are 0.7, 0.3 and 0.1, and
  # 0.3 is below 2 * 0.7 - 1.
  up <- rbind(c(0, 0, 0, 0), c(0, 1, 1, 1), c(0, 0, 1, 1), c(0, 0, 0, 1))
  cells <- rbind(up, 1 - up)
  w <- rep(c(0.55, 0.1, 0.25, 0.1), 2) / 2
  expect_equal(colSums(cells * w), rep(0.5, 4))
  R <- binary_cor(cells, w)
  expect_equal(lag_means(R), c(0.7, 0.3, 0.1))

  expect_both_accept(c(0.7, 0.3, 0.1), occasions = 4, p = 0.5)
  res <- prec_pooled(
    p = 0.5,
    n = 100,
    occasions = 4,
    overlap = 1,
    overlap_cor = c(0.7, 0.3, 0.1)
  )
  expect_equal(res$se, sqrt(0.25 * sum(R) / 16 / 100))
})
