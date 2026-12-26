test_that("power_prop solve-n matches the closed-form starting value", {
  p1 <- 0.30
  p2 <- 0.35
  power <- 0.80
  alpha <- 0.05
  z_a <- qnorm(1 - alpha / 2)
  z_b <- qnorm(power)
  V <- p1 * (1 - p1) + p2 * (1 - p2)
  icc <- abs(p1 - p2)
  expected <- (z_a + z_b)^2 * V / icc^2

  res <- power_prop(p1 = p1, p2 = p2)
  expect_s3_class(res, "svyplan_power")
  expect_equal(res$continuous$n, expected, tolerance = 1e-4)
  expect_equal(res$solved, "n")
  expect_equal(res$type, "proportion")
  expect_equal(res$continuous$power, 0.80)
  expect_equal(res$effect, 0.05)
})

test_that("power_prop solve-power matches formula", {
  p1 <- 0.30
  p2 <- 0.35
  n <- 1500
  alpha <- 0.05
  z_a <- qnorm(1 - alpha / 2)
  V <- p1 * (1 - p1) + p2 * (1 - p2)
  icc <- abs(p1 - p2)
  se <- sqrt(V / n)
  expected <- pnorm(icc / se - z_a) + pnorm(-icc / se - z_a)

  res <- power_prop(p1 = p1, p2 = p2, n = n, power = NULL)
  expect_equal(res$power, expected, tolerance = 1e-6)
  expect_equal(res$solved, "power")
  expect_equal(res$n, 1500)
})

test_that("power_prop solve-mde returns valid p2", {
  res <- power_prop(p1 = 0.30, n = 1000)
  expect_equal(res$solved, "mde")
  expect_true(res$params$p2 > 0 && res$params$p2 < 1)
  expect_equal(res$effect, abs(res$params$p2 - 0.30), tolerance = 1e-8)
})

test_that("power_prop deff multiplier", {
  base <- power_prop(p1 = 0.30, p2 = 0.35)
  deff2 <- power_prop(p1 = 0.30, p2 = 0.35, deff = 2)
  expect_equal(deff2$continuous$n, base$continuous$n * 2, tolerance = 1e-6)
})

test_that("power_prop FPC reduces n", {
  base <- power_prop(p1 = 0.30, p2 = 0.35)
  fpc <- power_prop(p1 = 0.30, p2 = 0.35, N = 5000)
  expect_true(fpc$continuous$n < base$continuous$n)
})

test_that("power_prop panel overlap reduces n", {
  base <- power_prop(p1 = 0.30, p2 = 0.35)
  panel <- power_prop(p1 = 0.30, p2 = 0.35, overlap = 0.5, overlap_cor = 0.6)
  expect_true(panel$continuous$n < base$continuous$n)
})

test_that("power_prop one-sided needs smaller n", {
  two <- power_prop(p1 = 0.30, p2 = 0.35)
  one <- power_prop(p1 = 0.30, p2 = 0.35, alternative = "one.sided")
  expect_true(one$continuous$n < two$continuous$n)
})

test_that("power_prop round-trip n -> power", {
  res_n <- power_prop(p1 = 0.30, p2 = 0.35, power = 0.80)
  res_pw <- power_prop(
    p1 = 0.30,
    p2 = 0.35,
    n = res_n$continuous$n,
    power = NULL
  )
  expect_equal(res_pw$power, 0.80, tolerance = 1e-4)
})

test_that("power_prop round-trip n -> mde", {
  res_n <- power_prop(p1 = 0.30, p2 = 0.35, power = 0.80)
  res_mde <- power_prop(p1 = 0.30, n = res_n$continuous$n, power = 0.80)
  expect_true(res_mde$effect <= abs(0.35 - 0.30) + 1e-3)
  expect_true(res_mde$effect > 0)
})

test_that("power_prop coercion methods", {
  res <- power_prop(p1 = 0.30, p2 = 0.35)
  expect_equal(as.integer(res), as.integer(ceiling(res$continuous$n)))
  expect_equal(as.double(res), res$n)
})

test_that("power_prop validates inputs", {
  expect_error(power_prop(p1 = 0), "must be in \\(0, 1\\)")
  expect_error(
    power_prop(p1 = 0.3, p2 = 0.4, n = 100, power = 0.8),
    "exactly one"
  )
  expect_error(power_prop(p1 = 0.3, p2 = 0.3), "must differ")
  expect_error(
    power_prop(p1 = 0.3, p2 = 0.4, n = 100, power = NULL, alternative = "bad"),
    "'alternative' must be one of"
  )
  expect_error(
    power_prop(p1 = 0.3, p2 = 0.4, n = 100, power = NULL, overlap = -1),
    "overlap"
  )
  expect_error(
    power_prop(p1 = 0.3, p2 = 0.4, n = 100, power = NULL, overlap_cor = 2),
    "overlap_cor"
  )
})

test_that("finite-population Wald power uses the Bernoulli population variance", {
  p <- c(0.2, 0.6)
  N <- 10
  n <- 5
  S2 <- N / (N - 1) * p * (1 - p)
  se <- sqrt(sum(S2 * (1 / n - 1 / N)))
  z_a <- qnorm(0.975)
  expected <- pnorm(abs(diff(p)) / se - z_a) +
    pnorm(-abs(diff(p)) / se - z_a)

  got <- power_prop(p[1], p2 = p[2], n = n, power = NULL, N = N)
  expect_equal(got$power, expected, tolerance = 1e-12)
  expect_equal(got$power, 0.4751009, tolerance = 1e-7)
})

test_that("Wald overlap errors on unattainable Bernoulli correlations", {
  expect_error(
    power_prop(
      0.01,
      p2 = 0.9,
      n = 100,
      power = NULL,
      overlap = 1,
      overlap_cor = 0.9
    ),
    "0.0335"
  )

  bound <- (min(0.3, 0.4) - 0.3 * 0.4) /
    sqrt(0.3 * 0.7 * 0.4 * 0.6)
  expect_silent(
    power_prop(
      0.3,
      p2 = 0.4,
      n = 100,
      power = NULL,
      overlap = 1,
      overlap_cor = bound * (1 - 1e-10)
    )
  )
})

test_that("power_prop format and print", {
  res <- power_prop(p1 = 0.30, p2 = 0.35)
  expect_match(format(res), "svyplan_power")
  expect_output(print(res), "Power analysis for proportions")
  expect_output(print(res), "solved for sample size")
})

test_that("power_prop MDE works for extreme high p1 (downward solve)", {
  expect_warning(
    res <- power_prop(p1 = 0.999, n = 100),
    "no increase from 'p1'"
  )
  expect_true(res$params$p2 < 0.999)
  expect_true(res$effect > 0)
})

test_that("power_prop MDE works for extreme low p1 (upward solve)", {
  expect_warning(
    res <- power_prop(p1 = 0.001, n = 100),
    "no decrease from 'p1'"
  )
  expect_true(res$params$p2 > 0.001)
  expect_true(res$effect > 0)
})

test_that("power_prop MDE returns closest root", {
  res <- power_prop(p1 = 0.5, n = 500)
  expect_true(res$effect > 0)
  expect_true(res$params$p2 > 0 && res$params$p2 < 1)
})

test_that("power_prop MDE errors when no solution exists", {
  expect_error(
    power_prop(p1 = 0.5, n = 2, power = 0.999),
    "no detectable alternative"
  )
})

test_that("power_prop ratio returns length-2 n", {
  res <- power_prop(p1 = 0.30, p2 = 0.35, ratio = 2)
  expect_equal(length(res$continuous$n), 2L)
  expect_equal(res$continuous$n[1] / res$continuous$n[2], 2, tolerance = 1e-8)
})

test_that("power_prop unequal n power computation", {
  res <- power_prop(p1 = 0.30, p2 = 0.35, n = c(500, 1000), power = NULL)
  res_eq <- power_prop(p1 = 0.30, p2 = 0.35, n = 750, power = NULL)
  expect_false(isTRUE(all.equal(res$power, res_eq$power)))
  expect_equal(length(res$n), 2L)
})

test_that("power_prop handles partial and full censuses for every method", {
  for (method in c("wald", "arcsine", "logodds")) {
    partial <- power_prop(
      p1 = 0.4,
      p2 = 0.5,
      n = c(100, 10),
      power = NULL,
      N = c(100, 100),
      method = method
    )
    expect_gt(partial$power, 0)
    expect_lt(partial$power, 1)

    full <- power_prop(
      p1 = 0.4,
      p2 = 0.5,
      n = 100,
      power = NULL,
      N = 100,
      method = method
    )
    expect_equal(full$power, 1)

    # A census leaves no sampling variance, so no effect has the requested
    # power and there is nothing to report as a minimum detectable one.
    expect_error(
      power_prop(p1 = 0.4, n = 100, power = 0.8, N = 100, method = method),
      "no minimum detectable effect exists",
      info = method
    )
  }
})

test_that("power_prop overlap + ratio reduces n", {
  res0 <- power_prop(p1 = 0.3, p2 = 0.35, ratio = 2)
  res_ov <- power_prop(
    p1 = 0.3,
    p2 = 0.35,
    ratio = 2,
    overlap = 0.3,
    overlap_cor = 0.5
  )
  expect_true(res_ov$continuous$n[2] < res0$continuous$n[2])
})

test_that("power_prop overlap exceeds 1/ratio errors", {
  expect_error(
    power_prop(
      p1 = 0.3,
      p2 = 0.35,
      ratio = 2,
      overlap = 0.6,
      overlap_cor = 0.5
    ),
    "overlap.*must be.*1/ratio"
  )
})

test_that("power_prop overlap not supported with arcsine", {
  expect_error(
    power_prop(
      p1 = 0.3,
      p2 = 0.35,
      overlap = 0.5,
      overlap_cor = 0.5,
      method = "arcsine"
    ),
    "overlap is only supported with method = 'wald'"
  )
})

test_that("power_prop overlap not supported with logodds", {
  expect_error(
    power_prop(
      p1 = 0.3,
      p2 = 0.35,
      overlap = 0.5,
      overlap_cor = 0.5,
      method = "logodds"
    ),
    "overlap is only supported with method = 'wald'"
  )
})

test_that("Valliant Example 4.8 (Wald, one-sided)", {
  res <- power_prop(
    p1 = 0.15,
    p2 = 0.18,
    power = 0.80,
    alternative = "one.sided"
  )
  expect_equal(ceiling(res$continuous$n), 1890L, tolerance = 2)
})

test_that("arcsine method matches Valliant Example 4.11", {
  res <- power_prop(
    p1 = 0.15,
    p2 = 0.18,
    power = 0.80,
    alternative = "one.sided",
    method = "arcsine"
  )
  expect_equal(ceiling(res$continuous$n), 1889L, tolerance = 2)
})

test_that("logodds method matches Valliant Example 4.11", {
  res <- power_prop(
    p1 = 0.15,
    p2 = 0.18,
    power = 0.80,
    alternative = "one.sided",
    method = "logodds"
  )
  expect_equal(ceiling(res$continuous$n), 1889L, tolerance = 2)
})

test_that("arcsine and logodds near-equivalence", {
  arc <- power_prop(
    p1 = 0.15,
    p2 = 0.18,
    power = 0.80,
    alternative = "one.sided",
    method = "arcsine"
  )
  lo <- power_prop(
    p1 = 0.15,
    p2 = 0.18,
    power = 0.80,
    alternative = "one.sided",
    method = "logodds"
  )
  expect_equal(
    ceiling(arc$continuous$n),
    ceiling(lo$continuous$n),
    tolerance = 5
  )
})

test_that("arcsine solve-power works", {
  res <- power_prop(
    p1 = 0.15,
    p2 = 0.18,
    n = 1889,
    power = NULL,
    alternative = "one.sided",
    method = "arcsine"
  )
  expect_equal(res$power, 0.80, tolerance = 0.01)
})

test_that("logodds solve-power works", {
  res <- power_prop(
    p1 = 0.15,
    p2 = 0.18,
    n = 1889,
    power = NULL,
    alternative = "one.sided",
    method = "logodds"
  )
  expect_equal(res$power, 0.80, tolerance = 0.01)
})

test_that("arcsine MDE returns valid p2", {
  res <- power_prop(p1 = 0.30, n = 1000, method = "arcsine")
  expect_equal(res$solved, "mde")
  expect_true(res$params$p2 > 0 && res$params$p2 < 1)
  expect_true(res$effect > 0)
})

test_that("logodds MDE returns valid p2", {
  res <- power_prop(p1 = 0.30, n = 1000, method = "logodds")
  expect_equal(res$solved, "mde")
  expect_true(res$params$p2 > 0 && res$params$p2 < 1)
  expect_true(res$effect > 0)
})

test_that("arcsine round-trip n -> power", {
  res_n <- power_prop(p1 = 0.20, p2 = 0.25, power = 0.80, method = "arcsine")
  res_pw <- power_prop(
    p1 = 0.20,
    p2 = 0.25,
    n = res_n$continuous$n,
    power = NULL,
    method = "arcsine"
  )
  expect_equal(res_pw$power, 0.80, tolerance = 1e-3)
})

test_that("logodds round-trip n -> power", {
  res_n <- power_prop(p1 = 0.20, p2 = 0.25, power = 0.80, method = "logodds")
  res_pw <- power_prop(
    p1 = 0.20,
    p2 = 0.25,
    n = res_n$continuous$n,
    power = NULL,
    method = "logodds"
  )
  expect_equal(res_pw$power, 0.80, tolerance = 1e-3)
})

test_that("arcsine ratio returns correct structure", {
  res <- power_prop(p1 = 0.30, p2 = 0.35, ratio = 2, method = "arcsine")
  expect_equal(length(res$continuous$n), 2L)
  expect_equal(res$continuous$n[1] / res$continuous$n[2], 2, tolerance = 1e-8)
})

test_that("logodds ratio returns correct structure", {
  res <- power_prop(p1 = 0.30, p2 = 0.35, ratio = 2, method = "logodds")
  expect_equal(length(res$continuous$n), 2L)
  expect_equal(res$continuous$n[1] / res$continuous$n[2], 2, tolerance = 1e-8)
})

test_that("swap-group invariance for solve-power (wald)", {
  pw1 <- power_prop(p1 = 0.30, p2 = 0.40, n = c(500, 800), power = NULL)
  pw2 <- power_prop(p1 = 0.40, p2 = 0.30, n = c(800, 500), power = NULL)
  expect_equal(pw1$power, pw2$power, tolerance = 1e-6)
})

test_that("power_prop ratio errors when n provided", {
  expect_error(
    power_prop(p1 = 0.3, p2 = 0.35, n = 500, power = NULL, ratio = 2),
    "ratio.*cannot be used"
  )
})

test_that("power_prop ratio validation is clean when n provided", {
  expect_error(
    power_prop(p1 = 0.3, p2 = 0.35, n = 500, power = NULL, ratio = NA_real_),
    "ratio.*positive finite scalar"
  )
  expect_error(
    power_prop(p1 = 0.3, p2 = 0.35, n = 500, power = NULL, ratio = c(1, 2)),
    "ratio.*positive finite scalar"
  )
})

test_that("power_prop ratio solve-n respects finite scalar N bounds", {
  res <- power_prop(p1 = 0.3, p2 = 0.45, power = 0.80, ratio = 2, N = 100)
  expect_equal(length(res$continuous$n), 2L)
  expect_lte(res$continuous$n[1], 100)
  expect_lte(res$continuous$n[2], 100)
})

test_that("power_prop ratio solve-n respects length-2 N bounds across methods", {
  methods <- c("wald", "arcsine", "logodds")
  for (m in methods) {
    res <- power_prop(
      p1 = 0.3,
      p2 = 0.5,
      power = 0.80,
      ratio = 2,
      N = c(80, 120),
      method = m
    )
    expect_equal(length(res$continuous$n), 2L)
    expect_lte(res$continuous$n[1], 80)
    expect_lte(res$continuous$n[2], 120)
  }
})

test_that("power_prop errors when target is unattainable under finite N", {
  expect_error(
    power_prop(p1 = 0.3, p2 = 0.31, power = 0.80, ratio = 2, N = 100),
    "unattainable"
  )
})

test_that("power_prop finite N ratio solve-n round-trips (wald)", {
  res_n <- power_prop(
    p1 = 0.30,
    p2 = 0.35,
    power = 0.80,
    ratio = 2,
    N = 2000,
    method = "wald"
  )
  res_pw <- power_prop(
    p1 = 0.30,
    p2 = 0.35,
    n = res_n$continuous$n,
    power = NULL,
    N = 2000,
    method = "wald"
  )
  expect_equal(res_pw$power, 0.80, tolerance = 1e-4)
})

test_that("power_prop finite vector N ratio solve-n round-trips across methods", {
  methods <- c("wald", "arcsine", "logodds")
  for (m in methods) {
    res_n <- power_prop(
      p1 = 0.30,
      p2 = 0.35,
      power = 0.80,
      ratio = 1.5,
      N = c(2500, 1800),
      method = m
    )
    res_pw <- power_prop(
      p1 = 0.30,
      p2 = 0.35,
      n = res_n$continuous$n,
      power = NULL,
      N = c(2500, 1800),
      method = m
    )
    expect_equal(res_pw$power, 0.80, tolerance = 1e-4)
  }
})

test_that("print shows method for non-wald", {
  res <- power_prop(p1 = 0.15, p2 = 0.18, method = "arcsine")
  expect_output(print(res), "method = arcsine")
})

test_that("print shows ratio when != 1", {
  res <- power_prop(p1 = 0.30, p2 = 0.35, ratio = 2)
  expect_output(print(res), "ratio")
})

test_that("print shows vector n", {
  res <- power_prop(p1 = 0.30, p2 = 0.35, ratio = 2)
  out <- capture.output(print(res))
  whole <- as.integer(res)
  expect_identical(
    out[2:4],
    sprintf(
      c("  n1           %d", "  n2           %d", "  total n      %d"),
      c(whole, sum(whole))
    )
  )
})

test_that("format handles vector n", {
  res <- power_prop(p1 = 0.30, p2 = 0.35, ratio = 2)
  fmt <- format(res)
  expect_match(fmt, ",")
})

test_that("arcsine MDE round-trips to the requested power", {
  res <- power_prop(p1 = 0.5, n = 400, power = 0.80, method = "arcsine")
  for (p2 in c(0.5 - res$effect, 0.5 + res$effect)) {
    chk <- power_prop(
      p1 = 0.5,
      p2 = p2,
      n = 400,
      power = NULL,
      method = "arcsine"
    )
    expect_equal(chk$power, 0.80, tolerance = 1e-4)
  }
})

test_that("arcsine MDE excludes reflected roots", {
  expect_warning(
    res <- power_prop(p1 = 0.05, n = 20, power = 0.80, method = "arcsine"),
    "no decrease from 'p1'"
  )
  expect_gt(res$effect, 0.05)
  chk <- power_prop(
    p1 = 0.05,
    p2 = 0.05 + res$effect,
    n = 20,
    power = NULL,
    method = "arcsine"
  )
  expect_equal(chk$power, 0.80, tolerance = 1e-4)
})

test_that("supplied-n power and mde modes error on gross draws above N", {
  expect_error(
    power_prop(
      p1 = 0.3,
      p2 = 0.4,
      n = 120,
      power = NULL,
      N = 100,
      resp_rate = 0.8
    ),
    "cannot draw"
  )
  expect_error(
    power_prop(p1 = 0.3, n = 120, power = 0.8, N = 100),
    "cannot draw"
  )
  expect_error(
    power_mean(
      effect = 0.1,
      var = 1,
      n = 120,
      power = NULL,
      N = 100,
      resp_rate = 0.8
    ),
    "cannot draw"
  )
  expect_error(
    power_mean(
      effect = 0.1,
      var = 1,
      n = c(50, 120),
      power = NULL,
      N = c(200, 100)
    ),
    "for group 2"
  )
  expect_error(
    power_did(
      treat = c(0.3, 0.4),
      control = c(0.3, 0.3),
      outcome = "prop",
      effect = 0.1,
      n = 120,
      power = NULL,
      N = 100
    ),
    "treatment group"
  )
})

test_that("power_prop applies the overlap correction like power_mean", {
  za <- qnorm(0.975)
  p1 <- 0.30
  p2 <- 0.40
  nn <- c(60, 60)
  NN <- 400
  v <- NN / (NN - 1) * c(p1 * (1 - p1), p2 * (1 - p2))
  for (rho in c(0.4, 0.8)) {
    for (ov in c(0.3, 0.8)) {
      exact <- v[1] *
        (1 / nn[1] - 1 / NN) +
        v[2] * (1 / nn[2] - 1 / NN) -
        2 * rho * sqrt(v[1] * v[2]) * (ov / nn[2] - 1 / NN)
      got <- power_prop(
        p1 = p1,
        p2 = p2,
        n = nn,
        power = NULL,
        N = NN,
        overlap = ov,
        overlap_cor = rho
      )
      se <- 1 /
        (qnorm(got$power - pnorm(-abs(p1 - p2) / sqrt(exact) - za)) + za) *
        abs(p1 - p2)
      expect_equal(se^2, exact, tolerance = 1e-7)
    }
  }
  expect_error(
    power_prop(
      p1 = 0.3,
      p2 = 0.4,
      n = 60,
      power = NULL,
      N = c(400, 900),
      overlap = 0.5,
      overlap_cor = 1
    ),
    "one population"
  )
})

## Log-odds pooled null under unequal allocation

# The statistic power_prop(method = "logodds") powers, written out from the
# formulas in ?power_prop so these tests do not lean on the implementation.
logodds_power_ref <- function(
  p1,
  p2,
  n,
  alpha = 0.05,
  N = c(Inf, Inf),
  deff = 1,
  alternative = "two.sided"
) {
  n <- if (length(n) == 1L) c(n, n) else n
  N <- if (length(N) == 1L) c(N, N) else N
  z_a <- if (alternative == "two.sided") {
    qnorm(1 - alpha / 2)
  } else {
    qnorm(1 - alpha)
  }
  d <- log(p1 / (1 - p1)) - log(p2 / (1 - p2))
  p_bar <- (n[1] * p1 + n[2] * p2) / (n[1] + n[2])
  q_bar <- 1 - p_bar
  # A finite Bernoulli population has S^2 = N p (1 - p)/(N - 1), so the factor
  # on the per-unit term is (N - n)/(N - 1) rather than 1 - n/N.
  f <- vapply(
    1:2,
    function(i) {
      if (is.infinite(N[i])) 1 else max(0, (N[i] - n[i]) / (N[i] - 1))
    },
    numeric(1L)
  )
  V0 <- deff * (f[1] / (n[1] * p_bar * q_bar) + f[2] / (n[2] * p_bar * q_bar))
  VA <- deff * (f[1] / (n[1] * p1 * (1 - p1)) + f[2] / (n[2] * p2 * (1 - p2)))
  pw <- pnorm((abs(d) - z_a * sqrt(V0)) / sqrt(VA))
  if (alternative == "two.sided") {
    pw <- pw + pnorm((-abs(d) - z_a * sqrt(V0)) / sqrt(VA))
  }
  min(pw, 1)
}

test_that("the log-odds pooled null is weighted by the allocation", {
  # Hand-calculated one-tail starting value at ratio 4. The two-sided solver
  # then closes the tiny far-tail difference numerically.
  z_a <- qnorm(0.975)
  z_b <- qnorm(0.80)
  p1 <- 0.1
  p2 <- 0.2
  r <- 4
  d <- log(p1 / 0.9) - log(p2 / 0.8)
  p_bar <- (r * p1 + p2) / (r + 1)
  V0 <- (1 / r + 1) / (p_bar * (1 - p_bar))
  VA <- 1 / (r * p1 * 0.9) + 1 / (p2 * 0.8)
  n2 <- ((z_a * sqrt(V0) + z_b * sqrt(VA)) / abs(d))^2

  res <- power_prop(p1 = p1, p2 = p2, ratio = r, method = "logodds")
  expect_equal(unname(res$continuous$n), c(r * n2, n2), tolerance = 1e-4)
  expect_equal(res$continuous$power, 0.8, tolerance = 1e-8)
  expect_equal(ceiling(unname(res$continuous$n)), c(523, 131))

  # The unweighted null the allocation-weighted one replaces.
  pb0 <- (p1 + p2) / 2
  n2_flat <- ((z_a * sqrt((1 / r + 1) / (pb0 * (1 - pb0))) + z_b * sqrt(VA)) /
    abs(d))^2
  expect_gt(n2, n2_flat * 1.1)
})

test_that("equal allocation puts the log-odds pooled null at the midpoint", {
  z_a <- qnorm(0.975)
  z_b <- qnorm(0.80)
  p1 <- 0.1
  p2 <- 0.2
  d <- log(p1 / 0.9) - log(p2 / 0.8)
  p_bar <- (p1 + p2) / 2
  V0 <- 2 / (p_bar * (1 - p_bar))
  VA <- 1 / (p1 * 0.9) + 1 / (p2 * 0.8)
  n_ref <- ((z_a * sqrt(V0) + z_b * sqrt(VA)) / abs(d))^2

  res <- power_prop(p1 = p1, p2 = p2, method = "logodds")
  expect_equal(unname(res$continuous$n), n_ref, tolerance = 1e-4)
  expect_equal(res$continuous$power, 0.8, tolerance = 1e-8)
  expect_equal(
    res$continuous$n,
    power_prop(p1 = p1, p2 = p2, ratio = 1, method = "logodds")$continuous$n
  )
})

test_that("the log-odds power path weights the null by the realized sizes", {
  for (n in list(c(400, 100), c(150, 600), 250, c(523, 131))) {
    for (alt in c("two.sided", "one.sided")) {
      res <- power_prop(
        p1 = 0.1,
        p2 = 0.2,
        n = n,
        power = NULL,
        alternative = alt,
        method = "logodds"
      )
      expect_equal(
        res$power,
        logodds_power_ref(0.1, 0.2, n, alternative = alt),
        tolerance = 1e-12
      )
    }
  }
  res <- power_prop(
    p1 = 0.12,
    p2 = 0.2,
    n = c(800, 200),
    power = NULL,
    deff = 1.6,
    alpha = 0.10,
    method = "logodds"
  )
  expect_equal(
    res$power,
    logodds_power_ref(0.12, 0.2, c(800, 200), alpha = 0.10, deff = 1.6),
    tolerance = 1e-12
  )
})

test_that("log-odds sizing inverts to its target power at any allocation", {
  for (r in c(0.25, 0.5, 1, 2, 4, 7)) {
    for (target in c(0.8, 0.9)) {
      # One-sided, where the closed form and the power formula are the same
      # equation and the inversion is exact.
      res <- power_prop(
        p1 = 0.1,
        p2 = 0.2,
        ratio = r,
        power = target,
        alternative = "one.sided",
        method = "logodds"
      )
      back <- power_prop(
        p1 = 0.1,
        p2 = 0.2,
        n = res$continuous$n,
        power = NULL,
        alternative = "one.sided",
        method = "logodds"
      )
      expect_equal(back$power, target, tolerance = 1e-10)
      expect_equal(
        logodds_power_ref(
          0.1,
          0.2,
          res$continuous$n,
          alternative = "one.sided"
        ),
        target,
        tolerance = 1e-10
      )

      # Two-sided sizing numerically includes the far tail.
      res2 <- power_prop(
        p1 = 0.1,
        p2 = 0.2,
        ratio = r,
        power = target,
        method = "logodds"
      )
      back2 <- power_prop(
        p1 = 0.1,
        p2 = 0.2,
        n = res2$continuous$n,
        power = NULL,
        method = "logodds"
      )
      expect_equal(back2$power, target, tolerance = 1e-8)
      expect_equal(
        logodds_power_ref(0.1, 0.2, res2$continuous$n),
        back2$power,
        tolerance = 1e-12
      )
    }
  }
})

test_that("the log-odds pooled null includes the finite population correction", {
  for (N in list(c(5000, 5000), c(4000, 1500))) {
    res <- power_prop(p1 = 0.1, p2 = 0.2, ratio = 4, N = N, method = "logodds")
    back <- power_prop(
      p1 = 0.1,
      p2 = 0.2,
      n = res$continuous$n,
      N = N,
      power = NULL,
      method = "logodds"
    )
    expect_equal(back$power, 0.80, tolerance = 1e-6)
    expect_equal(
      logodds_power_ref(0.1, 0.2, res$continuous$n, N = N),
      0.80,
      tolerance = 1e-6
    )
    # a finite population is easier than an infinite one
    inf_n <- power_prop(
      p1 = 0.1,
      p2 = 0.2,
      ratio = 4,
      method = "logodds"
    )$continuous$n
    expect_lt(res$continuous$n[[2]], inf_n[[2]])
  }
  res <- power_prop(
    p1 = 0.1,
    p2 = 0.2,
    n = c(1200, 300),
    N = c(3000, 900),
    power = NULL,
    method = "logodds"
  )
  expect_equal(
    res$power,
    logodds_power_ref(0.1, 0.2, c(1200, 300), N = c(3000, 900)),
    tolerance = 1e-12
  )
})

test_that("the log-odds pooled null is invariant to relabelling the groups", {
  a <- power_prop(
    p1 = 0.1,
    p2 = 0.2,
    n = c(500, 125),
    power = NULL,
    method = "logodds"
  )
  b <- power_prop(
    p1 = 0.2,
    p2 = 0.1,
    n = c(125, 500),
    power = NULL,
    method = "logodds"
  )
  expect_equal(a$power, b$power, tolerance = 1e-12)
})

## Log-odds detectable effect past the power peak

test_that("the log-odds detectable effect is found on the rise to the peak", {
  fit <- power_prop(
    p1 = 0.3,
    n = 500,
    power = 0.8,
    method = "logodds",
    alternative = "one.sided"
  )
  expect_equal(
    power_prop(
      p1 = 0.3,
      p2 = fit$params$p2,
      n = 500,
      power = NULL,
      method = "logodds",
      alternative = "one.sided"
    )$power,
    0.8,
    tolerance = 1e-6
  )
  for (alternative in c("one.sided", "two.sided")) {
    for (n in c(50, 200, 1000, 5000)) {
      for (p1 in c(0.05, 0.3, 0.7)) {
        solve <- function() {
          power_prop(
            p1 = p1,
            n = n,
            power = 0.8,
            method = "logodds",
            alternative = alternative
          )$params$p2
        }
        # The decrease is absent or close to 0 at the smallest size.
        if (n == 50 && p1 == 0.05) {
          expect_warning(
            p2 <- solve(),
            switch(
              alternative,
              one.sided = "no decrease from 'p1'",
              two.sided = "a rejection in the wrong direction"
            )
          )
        } else {
          p2 <- solve()
        }
        expect_equal(
          power_prop(
            p1 = p1,
            p2 = p2,
            n = n,
            power = NULL,
            method = "logodds",
            alternative = alternative
          )$power,
          0.8,
          tolerance = 1e-6,
          info = sprintf("%s, n %g, p1 %g", alternative, n, p1)
        )
      }
    }
  }
  expect_equal(
    power_prop(
      p1 = 0.3,
      n = 500,
      power = 0.8,
      method = "logodds"
    )$detectable[["decrease"]],
    0.2224067,
    tolerance = 1e-6
  )
})

## A detectable alternative closer than 1e-8

test_that("the MDE is found however close a large sample puts it", {
  for (m in c("wald", "logodds")) {
    for (n in c(1e17, 1e18)) {
      x <- power_prop(p1 = 0.3, n = n, power = 0.8, method = m)
      expect_lt(x$effect, 1e-8)
      expect_equal(
        power_prop(
          p1 = 0.3,
          p2 = 0.3 + x$effect,
          n = n,
          power = NULL,
          method = m
        )$power,
        0.8,
        tolerance = 1e-6
      )
    }
  }
})

## A one-sided log-odds size below half power

## The closed form squares z_a sqrt(V0) + z_b sqrt(VA). Below half power
## z_b is negative, and with the alternative variance much larger than
## the null one the sum is negative, so squaring it returned n = 43.77
## (power 0.64) for a target of 0.10 that n = 2 already reaches. A
## nonpositive sum now gives the least size. Rung 2: the whole size is
## the first of n = 2, 3, ... whose power reaches the target.
test_that("a one-sided log-odds size is the least that reaches the power", {
  pw_at <- function(n) {
    power_prop(
      p1 = 0.001,
      p2 = 0.05,
      n = n,
      power = NULL,
      alternative = "one.sided",
      method = "logodds"
    )$power
  }
  seen <- 0L
  floor_hit <- 0L
  for (target in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8)) {
    fit <- power_prop(
      p1 = 0.001,
      p2 = 0.05,
      power = target,
      alternative = "one.sided",
      method = "logodds"
    )
    first <- 2
    while (pw_at(first) < target - 1e-9) {
      first <- first + 1
    }
    expect_identical(ceiling(fit$continuous$n - 1e-9), first, label = target)
    floor_hit <- floor_hit + (first == 2)
    seen <- seen + 1L
  }
  expect_identical(c(seen, floor_hit), c(7L, 3L))
})

## The two directions of the detectable effect

# Rung 2. The power of the two-sided Wald test, written out.
test_that("both directions of the detectable effect reach the power", {
  power_of <- function(p1, p2, n, z) {
    shift <- abs(p2 - p1) / sqrt((p1 * (1 - p1) + p2 * (1 - p2)) / n)
    pnorm(shift - z) + if (z > 1.9) pnorm(-shift - z) else 0
  }
  for (alternative in c("two.sided", "one.sided")) {
    z <- qnorm(if (alternative == "two.sided") 0.975 else 0.95)
    for (p1 in c(0.1, 0.3, 0.8)) {
      fit <- power_prop(p1 = p1, n = 500, alternative = alternative)
      p2 <- fit$detectable
      expect_named(p2, c("decrease", "increase"))
      expect_true(p2[["decrease"]] < p1 && p2[["increase"]] > p1)
      expect_equal(power_of(p1, unname(p2), 500, z), c(0.8, 0.8))
      expect_equal(fit$effect, max(abs(p2 - p1)))
      expect_equal(
        fit$params$p2,
        p2[[if (p1 < 0.5) "increase" else "decrease"]]
      )
      either <- power_of(p1, p1 + c(-1, 1) * fit$effect, 500, z)
      expect_true(all(either >= 0.8 - 1e-9))
      for (way in names(p2)) {
        one <- power_prop(
          p1 = p1,
          n = 500,
          alternative = alternative,
          direction = way
        )
        expect_equal(one$detectable, p2[way])
        expect_equal(one$effect, abs(p2[[way]] - p1))
        expect_equal(predict(one, data.frame(n = 500))$.effect, one$effect)
      }
    }
  }
})

test_that("each method solves both directions", {
  for (method in c("wald", "arcsine", "logodds")) {
    fit <- power_prop(p1 = 0.2, n = 800, method = method)
    reached <- vapply(
      fit$detectable,
      function(p2) {
        power_prop(
          p1 = 0.2,
          p2 = p2,
          n = 800,
          power = NULL,
          method = method
        )$power
      },
      numeric(1)
    )
    expect_equal(unname(reached), c(0.8, 0.8), info = method)
  }
})

test_that("a direction without a detectable change is stated", {
  expect_warning(
    fit <- power_prop(p1 = 0.02, n = 100),
    "no decrease from 'p1' reaches the power"
  )
  expect_identical(is.na(fit$detectable), c(decrease = TRUE, increase = FALSE))
  expect_equal(fit$effect, fit$detectable[["increase"]] - 0.02)
  expect_error(
    power_prop(p1 = 0.02, n = 100, direction = "decrease"),
    "no detectable decrease exists"
  )
  expect_no_warning(power_prop(p1 = 0.02, n = 100, direction = "increase"))
  expect_error(
    power_prop(p1 = 0.2, p2 = 0.3, direction = "increase"),
    "'direction' applies when 'p2' is solved for"
  )
})

## Rejections in the wrong direction under the log-odds approximation

wrong_direction <- "svyplan_warning_logodds_direction"

test_that("a log-odds power from the wrong direction gives a warning", {
  plan <- function(p1, ...) power_prop(p1, ..., method = "logodds")
  expect_warning(size <- plan(0.01, p2 = 1e-5), class = wrong_direction)
  expect_equal(size$n, 2)
  expect_warning(
    plan(0.01, p2 = 1e-5, n = 200, power = NULL),
    class = wrong_direction
  )
  # The rare outcome can be the complement.
  expect_warning(plan(0.99, p2 = 1 - 1e-5), class = wrong_direction)

  expect_no_warning(plan(0.05, p2 = 0.02))
  expect_no_warning(plan(0.01, p2 = 0.001))
  expect_no_warning(plan(0.01, p2 = 1e-5, alternative = "one.sided"))
  expect_no_warning(plan(0.01, p2 = 1e-5, n = 1e5, power = NULL))
  expect_no_warning(plan(0.01, p2 = 1e-5, n = 50, power = NULL, N = 50))
  for (method in c("wald", "arcsine")) {
    expect_no_warning(power_prop(0.01, p2 = 1e-5, method = method))
  }
})

test_that("the warning states the probability and the smallest count", {
  n <- c(300, 150)
  p <- c(0.01, 1e-5)
  net <- n * 0.8
  fpc <- (c(4000, 3000) - net) / (c(4000, 3000) - 1)
  pooled <- sum(net * p) / sum(net)
  V0 <- 1.5 * sum(fpc / (net * pooled * (1 - pooled)))
  VA <- 1.5 * sum(fpc / (net * p * (1 - p)))
  wrong <- pnorm(
    (qlogis(p[2]) - qlogis(p[1]) - qnorm(0.975) * sqrt(V0)) / sqrt(VA)
  )
  expect_gt(wrong, 0.025)
  expect_warning(
    power_prop(
      p[1],
      p2 = p[2],
      n = n,
      power = NULL,
      deff = 1.5,
      N = c(4000, 3000),
      resp_rate = 0.8,
      method = "logodds"
    ),
    sprintf(
      "with probability %.2g, above 'alpha / 2'. The smallest expected cell count is %.2g",
      wrong,
      min(net * p)
    ),
    fixed = TRUE
  )
})

test_that("every detectable alternative is examined", {
  conditions <- function(...) {
    found <- character(0)
    fit <- withCallingHandlers(
      power_prop(..., method = "logodds"),
      warning = function(w) {
        found <<- c(found, class(w)[1])
        invokeRestart("muffleWarning")
      }
    )
    list(n = sum(found == wrong_direction), fit = fit)
  }
  # The probability at each alternative, from the power of that alternative.
  wrong <- function(p1, p2, n) {
    two <- suppressWarnings(
      power_prop(p1, p2 = p2, n = n, power = NULL, method = "logodds")
    )$power
    one <- suppressWarnings(power_prop(
      p1,
      p2 = p2,
      n = n,
      power = NULL,
      alpha = 0.025,
      alternative = "one.sided",
      method = "logodds"
    ))$power
    two - one
  }
  flagged <- 0
  for (p1 in c(0.005, 0.02, 0.1, 0.5, 0.98)) {
    for (n in c(5, 20, 100, 1000)) {
      for (direction in c("both", "decrease", "increase")) {
        got <- tryCatch(
          conditions(p1, n = n, direction = direction),
          error = function(e) NULL
        )
        if (is.null(got)) {
          next
        }
        at <- got$fit$detectable
        above <- any(vapply(
          at[!is.na(at)],
          function(p2) wrong(p1, p2, n) > 0.025,
          logical(1)
        ))
        expect_identical(got$n, as.integer(above))
        flagged <- flagged + above
      }
    }
  }
  expect_gt(flagged, 0)
})

test_that("predict() and plot() do not repeat the warning", {
  size <- suppressWarnings(power_prop(0.01, p2 = 1e-5, method = "logodds"))
  grid <- data.frame(p2 = c(1e-5, 1e-6, 0.001))
  seen <- list()
  out <- withCallingHandlers(
    predict(size, grid),
    warning = function(w) {
      seen <<- c(seen, list(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_equal(nrow(out), 3)
  expect_length(seen, 1)
  expect_s3_class(seen[[1]], wrong_direction)
  expect_match(conditionMessage(seen[[1]]), "in 2 rows")
  expect_no_warning(predict(size, data.frame(p2 = c(0.001, 0.002))))
  # The other warnings of a row are kept.
  expect_warning(
    expect_warning(
      predict(size, data.frame(p2 = c(1e-5, 0.01))),
      "predict row 2 failed"
    ),
    "in 1 row\\."
  )

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_warning(plot(size))
})

test_that("the smallest count is in respondents and in the rarer outcome", {
  for (p in list(c(0.01, 1e-5), c(0.99, 1 - 1e-5))) {
    expect_warning(
      size <- power_prop(p[1], p2 = p[2], resp_rate = 0.5, method = "logodds"),
      "cell count is 1e-05",
      fixed = TRUE
    )
    expect_equal(size$n * 0.5 * 1e-5, 1e-5)
  }
})

test_that("the names of an input do not change a log-odds result", {
  common <- list(
    p1 = 0.3,
    alpha = 0.05,
    deff = 1.2,
    resp_rate = 0.8,
    eligibility_rate = 0.9,
    eligible_per_unit = 1.1,
    N = 1e5
  )
  modes <- list(
    size = c(common, list(p2 = 0.4, power = 0.8, ratio = 1.5)),
    power = c(common, list(p2 = 0.4, n = c(300, 200))),
    mde = c(common, list(n = c(300, 200), power = 0.8))
  )
  solve <- function(args) {
    fit <- do.call(power_prop, c(args, list(method = "logodds")))
    unname(c(fit$n, fit$power, fit$effect, fit$detectable))
  }
  for (mode in names(modes)) {
    args <- modes[[mode]]
    expected <- solve(args)
    for (input in names(args)) {
      named <- args
      names(named[[input]]) <- letters[seq_along(args[[input]])]
      expect_equal(solve(named), expected, info = paste(mode, input))
    }
  }
  expect_warning(
    power_prop(c(baseline = 0.01), p2 = 1e-5, method = "logodds"),
    class = "svyplan_warning_logodds_direction"
  )
})
