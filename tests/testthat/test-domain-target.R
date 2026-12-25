## A precision target with domains applies in each domain

province_frame <- function() {
  data.frame(
    province = c("North", "North", "South", "South"),
    stratum = c("Urban", "Rural", "Urban", "Rural"),
    N = c(2000, 3000, 1800, 3200),
    sd = c(12, 18, 10, 16),
    mean = c(55, 48, 58, 50)
  )
}

## The se, moe, cv and rmoe of each domain mean, from stratum sizes n
domain_precision <- function(fr, n) {
  z <- qnorm(0.975)
  out <- lapply(split(seq_len(nrow(fr)), fr$province), function(i) {
    w <- fr$N[i] / sum(fr$N[i])
    se <- sqrt(sum(w^2 * (1 - n[i] / fr$N[i]) * fr$sd[i]^2 / n[i]))
    mu <- sum(w * fr$mean[i])
    c(se = se, moe = z * se, cv = se / mu, rmoe = z * se / mu)
  })
  do.call(rbind, out)
}

test_that("the worst domain of a domain target has its own columns", {
  ## Rung 1: domain precision recomputed from the stratum sizes of each fit
  fr <- province_frame()
  fit <- n_alloc(fr, domains = "province", cv = 0.05)
  grid <- data.frame(
    cv = c(0.05, NA, NA),
    moe = c(NA, 2, NA),
    rmoe = c(NA, NA, 0.1)
  )
  res <- predict(fit, grid, solution = "continuous")
  whole <- predict(fit, grid)
  refits <- list(
    n_alloc(fr, domains = "province", cv = 0.05),
    n_alloc(fr, domains = "province", moe = 2),
    n_alloc(fr, domains = "province", rmoe = 0.1)
  )
  for (i in 1:3) {
    dom <- domain_precision(fr, refits[[i]]$continuous$detail$.n)
    expect_equal(res$.max_domain_cv[i], max(dom[, "cv"]), tolerance = 1e-10)
    expect_equal(res$.max_domain_moe[i], max(dom[, "moe"]), tolerance = 1e-10)
    expect_equal(
      res$.max_domain_rmoe[i],
      max(dom[, "rmoe"]),
      tolerance = 1e-10
    )
    expect_equal(res$.se[i], refits[[i]]$continuous$se, tolerance = 1e-12)
    expect_equal(res$.cv[i], refits[[i]]$continuous$cv, tolerance = 1e-12)
    expect_equal(res$.moe[i], refits[[i]]$continuous$moe, tolerance = 1e-12)
    dom <- domain_precision(fr, refits[[i]]$detail$.n)
    expect_equal(whole$.max_domain_cv[i], max(dom[, "cv"]), tolerance = 1e-10)
    expect_equal(
      whole$.max_domain_moe[i],
      max(dom[, "moe"]),
      tolerance = 1e-10
    )
    expect_equal(
      whole$.max_domain_rmoe[i],
      max(dom[, "rmoe"]),
      tolerance = 1e-10
    )
    expect_equal(whole$.cv[i], refits[[i]]$cv, tolerance = 1e-12)
  }
  expect_equal(
    c(res$.max_domain_cv[1], res$.max_domain_moe[2], res$.max_domain_rmoe[3]),
    c(0.05, 2, 0.1),
    tolerance = 1e-8
  )
  expect_lt(fit$continuous$cv, 0.05 * 0.8)

  kept <- predict(fit, data.frame(deff = 1), solution = "continuous")
  expect_equal(kept$.cv, fit$continuous$cv, tolerance = 1e-12)
})

test_that("a domain floor gives an achieved value better than the target", {
  ## Rung 1: both domains raised to 200 units
  fr <- province_frame()
  fit <- n_alloc(fr, domains = "province", cv = 0.05, min_n_domain = 200)
  res <- predict(fit, data.frame(cv = 0.05), solution = "continuous")
  dom <- domain_precision(fr, fit$continuous$detail$.n)
  expect_equal(res$.max_domain_cv, max(dom[, "cv"]), tolerance = 1e-10)
  expect_lt(res$.max_domain_cv, 0.05)
})

test_that("print() gives a domain target beside the worst domain", {
  fr <- province_frame()
  for (target in list(list(cv = 0.05), list(moe = 2), list(rmoe = 0.1))) {
    m <- names(target)
    fit <- do.call(n_alloc, c(list(fr, domains = "province"), target))
    out <- capture.output(print(fit))
    worst <- grep(paste0("^  worst domain ", m, " "), out, value = TRUE)
    expect_length(worst, 1L)
    expect_match(worst, paste0("\\(target ", target[[1]], "\\)$"))
    expect_length(grep("target", out), 1L)
    expect_match(out[grep("^province", out)], paste0(" ", m, "$"))
  }
  sized <- capture.output(print(n_alloc(fr, domains = "province", n = 400)))
  expect_length(grep("target", sized), 0L)
  expect_length(grep("^  worst domain cv ", sized), 1L)
  plain <- capture.output(print(n_alloc(fr[1:2, ], cv = 0.05)))
  expect_match(grep("^  cv ", plain, value = TRUE), "\\(target 0.05\\)$")
})
