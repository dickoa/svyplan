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
        op <- as.numeric(fit$operational$n)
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
  dom <- fit$operational$domains
  for (d in seq_len(nrow(dom))) {
    row <- ind[d, setdiff(names(ind), c("moe", "region"))]
    row$n_1 <- dom$stage_1[d]
    row$take_2 <- dom$stage_2[d]
    pc <- prec_cluster(row, stage_cost = c(50, 5))
    expect_lte(pc$detail$.moe, 0.1 * (1 + 1e-9))
  }
})
