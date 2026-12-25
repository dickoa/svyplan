test_that("n_prop wald MOE mode", {
  result <- n_prop(p = 0.3, moe = 0.05)
  expect_s3_class(result, "svyplan_n")
  expect_equal(result$type, "proportion")
  expect_equal(result$method, "wald")

  # Infinite pop: a=1, z=1.96, n = 1*1.96^2*0.3*0.7 / (0.05^2 + 1.96^2*0.3*0.7/Inf)
  z <- qnorm(0.975)
  expected <- z^2 * 0.3 * 0.7 / 0.05^2
  expect_equal(result$continuous$n, expected, tolerance = 1e-6)
})

test_that("n_prop wald CV mode", {
  result <- n_prop(p = 0.5, cv = 0.10)
  # a=1, q/p = 1, n = 1 * 1 / (0.01 + 1/Inf) = 100
  expect_equal(result$continuous$n, 100, tolerance = 1e-6)
})

test_that("n_prop wald MOE with FPC", {
  result <- n_prop(p = 0.3, moe = 0.05, N = 1000)
  z <- qnorm(0.975)
  a <- 1000 / 999
  expected <- a * z^2 * 0.3 * 0.7 / (0.05^2 + z^2 * 0.3 * 0.7 / 999)
  expect_equal(result$continuous$n, expected, tolerance = 1e-6)
})

test_that("n_prop wald CV with FPC", {
  result <- n_prop(p = 0.5, cv = 0.10, N = 5000)
  a <- 5000 / 4999
  expected <- a * 1 / (0.01 + 1 / 4999)
  expect_equal(result$continuous$n, expected, tolerance = 1e-6)
})

test_that("n_prop wilson method", {
  result <- n_prop(p = 0.3, moe = 0.05, method = "wilson")
  z <- qnorm(0.975)
  q <- 0.7
  e <- 0.05
  rad <- e^2 - 0.3 * q * (4 * e^2 - 0.3 * q)
  expected <- (0.3 * q - 2 * e^2 + sqrt(rad)) * (z / e)^2 / 2
  expect_equal(result$continuous$n, expected, tolerance = 1e-6)
})

test_that("n_prop logodds method", {
  result <- n_prop(p = 0.3, moe = 0.05, method = "logodds")
  z <- qnorm(0.975)
  q <- 0.7
  e <- 0.05
  kk <- q / 0.3
  rad <- e^2 * (1 + kk^2)^2 + kk^2 * (1 - 2 * e) * (1 + 2 * e)
  x <- (e * (1 + kk^2) + sqrt(rad)) / (kk * (1 - 2 * e))
  expected <- 1 / ((sqrt(0.3 * q) / z * log(x))^2)
  expect_equal(result$continuous$n, expected, tolerance = 1e-6)
})

test_that("n_prop deff multiplier works", {
  base <- n_prop(p = 0.3, moe = 0.05)
  with_deff <- n_prop(p = 0.3, moe = 0.05, deff = 2)
  expect_equal(with_deff$continuous$n, base$continuous$n * 2, tolerance = 1e-6)
})

test_that("n_prop returns correct S3 class", {
  result <- n_prop(p = 0.3, moe = 0.05)
  expect_true(inherits(result, "svyplan_n"))
  expect_true(is.list(result))
  expect_equal(as.integer(result), ceiling(result$continuous$n))
  expect_equal(as.double(result), result$n)
})

test_that("n_prop validates inputs", {
  expect_error(n_prop(p = 0, moe = 0.05), "must be in \\(0, 1\\)")
  expect_error(n_prop(p = 1, moe = 0.05), "must be in \\(0, 1\\)")
  expect_error(n_prop(p = 0.3), "specify exactly one")
  expect_error(n_prop(p = 0.3, moe = 0.05, cv = 0.10), "specify exactly one")
  expect_s3_class(n_prop(p = 0.3, moe = 0.05, deff = 0.5), "svyplan_n")
  expect_error(n_prop(p = 0.3, moe = 0.05, deff = 0), "must be positive")
  expect_error(n_prop(p = 0.3, moe = 0.05, deff = -1), "must be positive")
  expect_error(n_prop(p = 0.3, moe = 0.05, N = -1), "greater than 1")
  expect_error(n_prop(p = 0.3, moe = 0.05, N = 1), "greater than 1")
  expect_error(
    n_prop(p = 0.3, cv = 0.10, method = "wilson"),
    "wilson\" requires a 'moe' or 'rmoe'"
  )
  expect_error(
    n_prop(p = 0.3, cv = 0.10, method = "logodds"),
    "logodds\" requires a 'moe' or 'rmoe'"
  )
})

test_that("svyplan_n has se/moe/cv fields for proportion", {
  res <- n_prop(p = 0.3, moe = 0.05)
  expect_true(!is.null(res$continuous$se))
  expect_true(!is.null(res$continuous$moe))
  expect_true(!is.null(res$continuous$cv))
  expect_true(is.numeric(res$continuous$se))
  expect_true(res$continuous$se > 0)
  expect_true(res$continuous$moe > 0)
  expect_true(res$continuous$cv > 0)
})

test_that("se/moe/cv use Cochran FPC for proportion (infinite pop)", {
  res <- n_prop(p = 0.3, moe = 0.05)
  z <- qnorm(0.975)
  n_eff <- res$continuous$n
  se_expected <- sqrt(0.3 * 0.7 / n_eff)
  expect_equal(res$continuous$se, se_expected, tolerance = 1e-6)
  expect_equal(res$continuous$moe, z * se_expected, tolerance = 1e-6)
  expect_equal(res$continuous$cv, se_expected / 0.3, tolerance = 1e-6)
})

test_that("se/moe/cv use Cochran FPC for proportion (finite pop)", {
  res <- n_prop(p = 0.3, moe = 0.05, N = 500)
  z <- qnorm(0.975)
  n_eff <- res$continuous$n
  fpc <- (500 - n_eff) / (500 - 1)
  se_expected <- sqrt(0.3 * 0.7 * fpc / n_eff)
  expect_equal(res$continuous$se, se_expected, tolerance = 1e-6)
  expect_equal(res$continuous$moe, z * se_expected, tolerance = 1e-6)
})

test_that("proportion FPC round-trip: moe from n matches target", {
  res <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(res$continuous$moe, 0.05, tolerance = 1e-6)
})

test_that("proportion FPC round-trip with finite N", {
  res <- n_prop(p = 0.3, moe = 0.05, N = 1000)
  expect_equal(res$continuous$moe, 0.05, tolerance = 1e-6)
})

test_that("logodds requires a margin of error below 0.5", {
  expect_error(
    n_prop(p = 0.3, moe = 0.5, method = "logodds"),
    "margin of error below 0.5"
  )
  expect_error(
    n_prop(p = 0.3, moe = 0.6, method = "logodds"),
    "margin of error below 0.5"
  )
})

test_that("deff multiplies the SRS variance at the actual net n (finite N)", {
  z <- qnorm(0.975)
  for (deff in c(0.8, 2)) {
    got <- n_prop(p = 0.5, moe = 0.1, N = 100, deff = deff)$continuous$n
    expected <- z^2 * deff * 0.25 * 100 / (0.1^2 * 99 + z^2 * deff * 0.25)
    expect_equal(got, expected, tolerance = 1e-10)
    pr <- prec_prop(p = 0.5, n = got, N = 100, deff = deff)
    expect_equal(pr$moe, 0.1, tolerance = 1e-8)
  }
})

test_that("a census has zero sampling variance regardless of deff", {
  expect_warning(pr <- prec_prop(p = 0.5, n = 100, N = 100, deff = 2), "census")
  expect_equal(pr$se, 0)
  expect_warning(
    pm <- prec_mean(var = 100, n = 100, N = 100, deff = 2),
    "census"
  )
  expect_equal(pm$se, 0)
})

test_that("unattainable finite-population targets error", {
  expect_error(
    n_mean(var = 100, moe = 1, N = 100, deff = 2, resp_rate = 0.8),
    "unattainable"
  )
  expect_error(
    n_prop(p = 0.5, moe = 0.02, N = 100, resp_rate = 0.5),
    "unattainable"
  )
})

test_that("Wilson and log-odds sizes invert their precision counterparts", {
  for (method in c("wilson", "logodds")) {
    for (p in c(0.05, 0.3, 0.5, 0.9)) {
      for (moe in c(0.01, 0.03, 0.08)) {
        n <- n_prop(p = p, moe = moe, method = method)$continuous$n
        back <- prec_prop(p = p, n = n, method = method)$moe
        expect_equal(back, moe, tolerance = 1e-8)
      }
    }
  }
})

test_that("every method inverts its precision counterpart under deff, N, resp_rate", {
  for (method in c("wald", "wilson", "logodds")) {
    for (N in c(Inf, 10000, 2000, 600)) {
      for (deff in c(1, 2)) {
        for (resp_rate in c(1, 0.8)) {
          n <- n_prop(
            p = 0.2,
            moe = 0.04,
            method = method,
            N = N,
            deff = deff,
            resp_rate = resp_rate
          )$continuous$n
          back <- prec_prop(
            p = 0.2,
            n = n,
            method = method,
            N = N,
            deff = deff,
            resp_rate = resp_rate
          )$moe
          expect_equal(back, 0.04, tolerance = 1e-8)
        }
      }
    }
  }
})

test_that("the Wilson method applies the finite population correction", {
  # Sizes shrink as the frame shrinks, and the infinite-population default
  # is unchanged.
  sizes <- vapply(
    c(Inf, 1e5, 5000, 1000, 500),
    function(N) {
      n_prop(p = 0.2, moe = 0.04, method = "wilson", N = N)$continuous$n
    },
    numeric(1L)
  )
  expect_true(all(diff(sizes) < 0))
  expect_equal(sizes[1L], 382.4532, tolerance = 1e-4)

  # A finite frame never requires more than a census, for any target.
  expect_lt(
    n_prop(p = 0.5, moe = 0.001, method = "wilson", N = 800)$continuous$n,
    800
  )

  # The three methods agree closely at the same allocation, because they
  # now share one variance.
  moes <- vapply(
    c("wald", "wilson", "logodds"),
    function(m) prec_prop(p = 0.2, n = 400, N = 500, method = m)$moe,
    numeric(1L)
  )
  expect_equal(max(moes) / min(moes), 1, tolerance = 0.01)
})

test_that("Wilson and log-odds inversion holds with deff and finite N", {
  n <- n_prop(p = 0.25, moe = 0.04, method = "wilson", deff = 1.8)$continuous$n
  expect_equal(
    prec_prop(p = 0.25, n = n, method = "wilson", deff = 1.8)$moe,
    0.04,
    tolerance = 1e-8
  )
  n <- n_prop(
    p = 0.25,
    moe = 0.04,
    method = "logodds",
    deff = 1.8,
    N = 5000
  )$continuous$n
  expect_equal(
    prec_prop(p = 0.25, n = n, method = "logodds", deff = 1.8, N = 5000)$moe,
    0.04,
    tolerance = 1e-8
  )
})

test_that("log-odds converges to Wald as the margin of error shrinks", {
  # Both use Var(p_hat) = deff * N/(N-1) * p q (1/n - 1/N); the log-odds
  # interval is asymmetric, so they agree only in the limit.
  for (N in c(2000, Inf)) {
    ratios <- vapply(
      c(0.02, 0.005, 0.001, 0.0002),
      function(moe) {
        n_prop(p = 0.3, moe = moe, method = "logodds", N = N)$continuous$n /
          n_prop(p = 0.3, moe = moe, method = "wald", N = N)$continuous$n
      },
      numeric(1L)
    )
    expect_true(all(diff(abs(ratios - 1)) < 0))
    expect_equal(ratios[length(ratios)], 1, tolerance = 1e-6)
  }
})

test_that("a margin of error of 1/2 or more is an error, not a wrong size", {
  expect_error(
    n_prop(p = 0.5, moe = 0.5, method = "wilson"),
    "requires a margin of error below 0.5"
  )
  expect_error(
    n_prop(p = 0.5, moe = 0.6, method = "wilson"),
    "requires a margin of error below 0.5"
  )
  expect_error(
    n_prop(p = 0.5, moe = 0.5, method = "logodds"),
    "requires a margin of error below 0.5"
  )
})

test_that("Wilson sizes fall with the margin of error and rise toward p = 0.5", {
  sizes <- vapply(
    c(0.02, 0.03, 0.05, 0.1),
    function(moe) {
      n_prop(p = 0.3, moe = moe, method = "wilson")$continuous$n
    },
    numeric(1L)
  )
  expect_true(all(diff(sizes) < 0))
  expect_gt(
    n_prop(p = 0.5, moe = 0.03, method = "wilson")$continuous$n,
    n_prop(p = 0.1, moe = 0.03, method = "wilson")$continuous$n
  )
})

test_that("the beta method reproduces survey::svyciprop(method = 'beta')", {
  skip_if_not_installed("survey")
  # An SRS design has deff 1 and no FPC, so the effective size svyciprop
  # derives from its variance estimate is the one svyplan uses, and the two
  # interval constructions must agree exactly.
  for (spec in list(
    c(n = 200, k = 6),
    c(n = 500, k = 25),
    c(n = 123, k = 13)
  )) {
    y <- c(rep(1, spec[["k"]]), rep(0, spec[["n"]] - spec[["k"]]))
    design <- suppressWarnings(
      survey::svydesign(id = ~1, data = data.frame(y = y))
    )
    fit <- survey::svyciprop(~y, design, method = "beta", level = 0.95)
    p_hat <- as.numeric(coef(fit))
    n_eff <- p_hat * (1 - p_hat) / as.numeric(vcov(fit))
    expect_equal(
      as.numeric(.beta_limits(p_hat, n_eff, 0.05)),
      as.numeric(attr(fit, "ci")),
      tolerance = 1e-10
    )
  }
})

test_that("the degrees-of-freedom adjustment follows Korn-Graubard eq (2.2)", {
  # Korn and Graubard (1998), Table 7: the HHANES cocaine example has
  # n = 123 with 8 degrees of freedom, for which the paper states that the
  # second factor of (2.2) is 0.794.
  n_star <- 1000
  adjusted <- .kg_effective(n_star, n_net = 123, alpha = 0.10, df = 8)
  expect_equal(adjusted / n_star, 0.794, tolerance = 1e-3)

  # Fewer degrees of freedom widen the interval and so raise the size.
  expect_gt(
    n_prop(p = 0.05, moe = 0.02, method = "beta", df = 20)$continuous$n,
    n_prop(p = 0.05, moe = 0.02, method = "beta")$continuous$n
  )
  # Omitting 'df' is the same as claiming the variance is as stable as one
  # from a simple random sample of the same size, i.e. df = n_net - 1.
  expect_equal(
    prec_prop(p = 0.05, n = 400, method = "beta", df = 399)$moe,
    prec_prop(p = 0.05, n = 400, method = "beta")$moe
  )
  # More degrees of freedom than that do not adjust the interval, since the
  # reference df is never below df.
  expect_equal(
    prec_prop(p = 0.05, n = 400, method = "beta", df = Inf)$moe,
    prec_prop(p = 0.05, n = 400, method = "beta")$moe
  )
})

test_that("the beta size with df falls as the margin widens", {
  for (alpha in c(0.10, 0.05, 0.01)) {
    for (df in c(1, 4, 10, 30)) {
      moe <- seq(0.45, 0.01, by = -0.01)
      n <- vapply(
        moe,
        function(m) {
          n_prop(
            p = 0.5,
            moe = m,
            alpha = alpha,
            method = "beta",
            df = df
          )$continuous$n
        },
        numeric(1)
      )
      info <- sprintf("alpha %g, df %g", alpha, df)
      expect_true(all(diff(n) >= 0), info = info)
      expect_true(all(n >= df + 1), info = info)
      inside <- n > min(n) + 1e-6
      back <- vapply(
        n[inside],
        function(k) {
          prec_prop(p = 0.5, n = k, alpha = alpha, method = "beta", df = df)$moe
        },
        numeric(1)
      )
      expect_equal(back, moe[inside], tolerance = 1e-8, info = info)
    }
  }
  expect_equal(
    n_prop(p = 0.5, moe = 0.45, method = "beta", df = 10)$continuous$n,
    11
  )
})

test_that("the beta interval stays inside (0, 1) and is asymmetric", {
  fit <- prec_prop(p = 0.02, n = 150, method = "beta")
  ci <- confint(fit)
  expect_gt(ci[1L], 0)
  expect_lt(ci[2L], 1)
  # The upper arm is longer than the lower one for a rare outcome, which is
  # the behavior Wald cannot reproduce: its lower limit is negative here.
  expect_gt(ci[2L] - 0.02, 0.02 - ci[1L])
  expect_lt(
    confint(prec_prop(p = 0.02, n = 150, method = "wald"))[1L] |> unname(),
    1e-12
  )
})

test_that("the beta method honors deff, N, resp_rate and df", {
  expect_lt(
    prec_prop(p = 0.08, n = 400, method = "beta", N = 600)$moe,
    prec_prop(p = 0.08, n = 400, method = "beta")$moe
  )
  expect_gt(
    prec_prop(p = 0.08, n = 400, method = "beta", deff = 2)$moe,
    prec_prop(p = 0.08, n = 400, method = "beta")$moe
  )
  expect_warning(
    res <- prec_prop(p = 0.08, n = 500, N = 500, method = "beta"),
    "net sample size .* >= population size"
  )
  expect_equal(res$moe, 0)

  expect_error(
    n_prop(p = 0.3, cv = 0.1, method = "beta"),
    "requires a 'moe' or 'rmoe' target"
  )
  # df now sets the interval quantile for every method
  expect_gt(
    n_prop(p = 0.3, moe = 0.05, method = "wilson", df = 10)$continuous$n,
    n_prop(p = 0.3, moe = 0.05, method = "wilson")$continuous$n
  )
  expect_error(
    prec_prop(p = 0.3, n = 100, method = "beta", df = 0.5),
    "'df' must be a single number >= 1"
  )
})

test_that("reported moe equals the confint half-width for every method", {
  for (method in c("wald", "wilson", "logodds", "beta")) {
    for (N in c(Inf, 5000, 600)) {
      for (deff in c(1, 2)) {
        fit <- prec_prop(p = 0.08, n = 400, method = method, N = N, deff = deff)
        ci <- confint(fit)
        expect_equal(
          as.numeric((ci[2L] - ci[1L]) / 2),
          fit$moe,
          tolerance = 1e-10
        )
      }
    }
  }
})

## Minimum expected number of positive cases

test_that("the count constraint binds only when it exceeds precision", {
  precision_only <- n_prop(p = 0.02, moe = 0.02)
  bound <- n_prop(p = 0.02, moe = 0.02, min_cases = 30)
  slack <- n_prop(p = 0.02, moe = 0.02, min_cases = 2)

  expect_equal(bound$continuous$n, 30 / 0.02)
  expect_gt(bound$continuous$n, precision_only$continuous$n)
  expect_identical(bound$binding, "min_cases")

  expect_equal(slack$continuous$n, precision_only$continuous$n)
  expect_identical(slack$binding, "precision")
  expect_null(precision_only$binding)
})

test_that("the response rate inflates a count-driven size by 1 / resp_rate", {
  full <- n_prop(p = 0.02, moe = 0.02, min_cases = 30)
  netted <- n_prop(p = 0.02, moe = 0.02, min_cases = 30, resp_rate = 0.8)
  expect_equal(netted$continuous$n, full$continuous$n / 0.8)
  expect_equal(netted$continuous$expected_cases, 30)
})

test_that("the case-count size is independent of the design effect", {
  plain <- n_prop(p = 0.02, moe = 0.02, min_cases = 30)
  clustered <- n_prop(p = 0.02, moe = 0.02, min_cases = 30, deff = 2)
  # deff raises the precision-driven size but not the count-driven one, so
  # it can only change which constraint binds
  expect_equal(plain$continuous$n, 1500)
  expect_identical(clustered$binding, "min_cases")
  expect_equal(clustered$continuous$n, 1500)

  bigger <- n_prop(p = 0.02, moe = 0.02, min_cases = 30, deff = 10)
  expect_identical(bigger$binding, "precision")
  expect_equal(
    bigger$continuous$n,
    n_prop(p = 0.02, moe = 0.02, deff = 10)$continuous$n
  )
})

test_that("expected cases are reported on every proportion result", {
  res <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(res$continuous$expected_cases, res$continuous$n * 0.3)

  netted <- n_prop(p = 0.3, moe = 0.05, resp_rate = 0.8)
  expect_equal(
    netted$continuous$expected_cases,
    netted$continuous$n * 0.8 * 0.3
  )

  prec <- prec_prop(p = 0.02, n = 900, deff = 2)
  expect_equal(prec$expected_cases, 900 * 0.02)
  expect_null(n_mean(var = 4, moe = 0.5)$expected_cases)
})

test_that("expected cases agree across the round trip", {
  res <- n_prop(p = 0.02, moe = 0.02, min_cases = 30, resp_rate = 0.9)
  back <- prec_prop(res, solution = "continuous")
  expect_equal(back$expected_cases, res$continuous$expected_cases)
  expect_equal(n_prop(back)$continuous$n, res$continuous$n)
  expect_equal(
    n_prop(back)$continuous$expected_cases,
    res$continuous$expected_cases
  )
})

test_that("the count constraint survives the precision round trip", {
  res <- n_prop(p = 0.02, moe = 0.02, min_cases = 30)
  expect_equal(res$params$min_cases, 30)
  # the size comes back exactly because the precision prec_prop() reports
  # is the precision at the floored size, so inverting it returns that
  # size whether or not the floor itself travelled
  expect_equal(n_prop(prec_prop(res))$continuous$n, res$continuous$n)
  expect_equal(n_prop(prec_prop(res), min_cases = 60)$continuous$n, 60 / 0.02)
})

test_that("min_cases is validated", {
  expect_error(
    n_prop(p = 0.02, moe = 0.02, min_cases = 0),
    "'min_cases' must be positive"
  )
  expect_error(
    n_prop(p = 0.02, moe = 0.02, min_cases = -5),
    "'min_cases' must be positive"
  )
  expect_error(
    n_prop(p = 0.02, moe = 0.02, min_cases = c(10, 20)),
    "'min_cases' must be a numeric scalar"
  )
  expect_error(
    n_prop(p = 0.02, moe = 0.02, min_cases = 30, N = 1000),
    "unattainable"
  )
})

test_that("min_cases applies to every interval method", {
  for (m in c("wald", "wilson", "logodds", "beta")) {
    res <- n_prop(p = 0.02, moe = 0.02, method = m, min_cases = 30)
    expect_equal(res$continuous$n, 1500)
    expect_identical(res$binding, "min_cases")
  }
})

test_that("predict varies the case floor", {
  res <- n_prop(p = 0.02, moe = 0.02, min_cases = 30)
  grid <- predict(
    res,
    data.frame(min_cases = c(10, 30, 60)),
    solution = "continuous"
  )
  expect_equal(grid$.n, c(500, 1500, 3000))
  expect_identical(grid$min_cases, c(10, 30, 60))
})

test_that("proportion results print their expected cases", {
  out <- capture.output(print(n_prop(p = 0.3, moe = 0.05)))
  expect_true("  expected cases  96.9" %in% out)
  expect_false(any(grepl("binding", out)))

  bound <- capture.output(print(n_prop(p = 0.02, moe = 0.02, min_cases = 30)))
  expect_true("  expected cases  30.0" %in% bound)
  expect_true("  binding         min_cases = 30" %in% bound)

  prec <- capture.output(print(prec_prop(p = 0.02, n = 900)))
  expect_true("  expected cases  18.0" %in% prec)
})

test_that("a margin reached only by a census returns the census under every method", {
  # Korn-Graubard and log-odds search up to just below N, which this margin
  # still misses there.
  for (m in c("wald", "wilson", "beta", "logodds")) {
    fit <- suppressWarnings(n_prop(p = 0.3, moe = 1e-9, N = 1000, method = m))
    expect_equal(fit$continuous$n, 1000, label = m)
    expect_error(
      n_prop(p = 0.3, moe = 1e-9, N = 1000, method = m, resp_rate = 0.8),
      "even a census yields about 800",
      label = m
    )
  }
})

test_that("a tiny target gives the census rather than a size that misses it", {
  # Closed-form sizes sit a few rounding steps below N here, and the
  # precision read back from them missed the target by up to 13 percent.
  for (t in 10^seq(-6, -10, by = -0.25)) {
    for (m in c("wald", "wilson")) {
      n <- suppressWarnings(n_prop(
        p = 0.3,
        moe = t,
        N = 1000,
        deff = 2,
        method = m
      ))$continuous$n
      got <- suppressWarnings(prec_prop(
        p = 0.3,
        n = n,
        N = 1000,
        deff = 2,
        method = m
      ))$moe
      expect_lte(got, t * (1 + 1e-8), label = paste(m, t))
    }
    n <- suppressWarnings(n_prop(
      p = 0.3,
      cv = t,
      N = 1000,
      deff = 2
    ))$continuous$n
    got <- suppressWarnings(prec_prop(p = 0.3, n = n, N = 1000, deff = 2))$cv
    expect_lte(got, t * (1 + 1e-8), label = paste("cv", t))
  }
  expect_identical(
    suppressWarnings(n_prop(p = 0.3, moe = 1e-9, N = 1000))$continuous$n,
    1000
  )
  # Away from the census the size still inverts its own precision.
  fit <- n_prop(p = 0.3, moe = 1e-4, N = 1000, deff = 2)
  expect_lt(fit$continuous$n, 1000)
  expect_equal(
    prec_prop(p = 0.3, n = fit$continuous$n, N = 1000, deff = 2)$moe,
    1e-4,
    tolerance = 1e-8
  )
})

test_that("finite-N interval sizing never reads the near-census endpoint early", {
  # at N * (1 - 1e-12) the effective size is near 1e17, where qbeta() can
  # return NaN, so the bracket must grow from below
  for (method in c("beta", "logodds")) {
    n <- n_prop(0.3, moe = 0.05, N = 1e5, method = method)$continuous$n
    expect_lt(n, 1000)
    expect_equal(
      prec_prop(0.3, n, N = 1e5, method = method)$moe,
      0.05,
      tolerance = 1e-8
    )
  }
  expect_equal(
    n_prop(0.3, moe = 0.05, N = 1e5, method = "beta")$continuous$n,
    339.0194,
    tolerance = 1e-6
  )
  # a root close to the census is still found below it
  n <- n_prop(0.3, moe = 0.001, N = 1e5, method = "beta")$continuous$n
  expect_equal(n, 88983.29, tolerance = 1e-6)
  expect_equal(
    prec_prop(0.3, n, N = 1e5, method = "beta")$moe,
    0.001,
    tolerance = 1e-8
  )
  # a margin met only nearer the census than qbeta() reaches is a census,
  # as for the methods whose half-width stays finite up to the cap
  for (method in c("beta", "logodds", "wilson")) {
    expect_warning(
      fit <- n_prop(0.3, moe = 1e-9, N = 1e5, method = method),
      "FPC set to 0 \\(census\\)"
    )
    expect_equal(fit$continuous$n, 1e5)
  }
  # the NaN of a near-census probe is not the caller's warning
  caught <- character(0)
  withCallingHandlers(
    n_prop(0.3, moe = 1e-9, N = 1e5, method = "beta"),
    warning = function(w) {
      caught <<- c(caught, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(caught, 1L)
  expect_match(caught, "census")
  # a root about one unit below the census is still found
  n <- n_prop(0.3, moe = 1e-5, N = 1e5, method = "beta")$continuous$n
  expect_lt(n, 1e5)
  expect_equal(
    prec_prop(0.3, n, N = 1e5, method = "beta")$moe,
    1e-5,
    tolerance = 1e-6
  )
  n <- n_prop(0.3, moe = 0.001, N = 1000, method = "beta")$continuous$n
  expect_lt(n, 1000)
  expect_equal(
    prec_prop(0.3, n, N = 1000, method = "beta")$moe,
    0.001,
    tolerance = 1e-8
  )
})

## Degrees of freedom are one number at the scalar entry points

test_that("a vector or empty df is an error at every scalar entry point", {
  msg <- "'df' must be a single number >= 1"
  for (df in list(c(1, 100), numeric(0))) {
    expect_error(n_prop(0.5, moe = 0.05, df = df), msg)
    expect_error(n_prop(0.5, moe = 0.05, method = "beta", df = df), msg)
    expect_error(prec_prop(0.5, n = 100, df = df), msg)
    expect_error(prec_prop(0.5, n = 100, method = "beta", df = df), msg)
    expect_error(n_mean(var = 100, moe = 2, df = df), msg)
    expect_error(prec_mean(var = 100, n = 100, df = df), msg)
    expect_error(
      n_ratio(
        r = 0.5,
        cv_num = 0.3,
        cv_den = 0.2,
        component_cor = 0.5,
        moe = 0.05,
        df = df
      ),
      msg
    )
    expect_error(
      prec_ratio(
        r = 0.5,
        cv_num = 0.3,
        cv_den = 0.2,
        component_cor = 0.5,
        n = 100,
        df = df
      ),
      msg
    )
    expect_error(n_change(p = c(0.3, 0.35), moe = 0.05, df = df), msg)
    expect_error(prec_change(p = c(0.3, 0.35), n = 100, df = df), msg)
    expect_error(n_pooled(var = 100, moe = 1, occasions = 4, df = df), msg)
    expect_error(prec_pooled(var = 100, n = 100, occasions = 4, df = df), msg)
    expect_error(svyplan(df = df), msg)
  }
  expect_equal(
    n_prop(0.5, moe = 0.05, df = Inf)$continuous$n,
    n_prop(0.5, moe = 0.05)$continuous$n
  )
})

## Under method = "beta", df = Inf leaves the interval unadjusted at every
## size, as df = NULL does, so it imposes no minimum on the sample: the two
## give the same size, including below the turning point of about 5.

test_that("df = Inf sizes a beta sample as df = NULL does", {
  for (moe in c(0.4, 0.3, 0.05)) {
    for (alpha in c(0.05, 0.01)) {
      a <- n_prop(p = 0.5, moe = moe, N = 10, method = "beta", alpha = alpha)
      b <- n_prop(
        p = 0.5,
        moe = moe,
        N = 10,
        method = "beta",
        alpha = alpha,
        df = Inf
      )
      expect_equal(b$continuous$n, a$continuous$n)
      expect_equal(prec_prop(b, solution = "continuous")$moe, moe)
    }
  }
})

test_that("df = Inf gives the beta size and margin of df = NULL at any accepted alpha", {
  for (alpha in c(0.05, 1e-10)) {
    expect_equal(
      n_prop(
        p = 0.5,
        moe = 0.4,
        method = "beta",
        alpha = alpha,
        df = Inf
      )$continuous$n,
      n_prop(p = 0.5, moe = 0.4, method = "beta", alpha = alpha)$continuous$n
    )
    expect_equal(
      prec_prop(p = 0.5, n = 200, method = "beta", alpha = alpha, df = Inf)$moe,
      prec_prop(p = 0.5, n = 200, method = "beta", alpha = alpha)$moe
    )
  }
})

## Counts past the integer range

test_that("a data frame keeps a count past the integer range", {
  x <- n_prop(p = 0.5, moe = 1e-5)
  expect_no_warning(d <- as.data.frame(x))
  expect_equal(d$n, 9603647052)
  expect_no_warning(
    d <- as.data.frame(power_prop(p1 = 0.5, p2 = 0.50001, power = 0.8))
  )
  expect_equal(d$n1, d$n2)
  expect_gt(d$n1, .Machine$integer.max)
})
