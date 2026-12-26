set.seed(123)
x_lnorm <- rlnorm(1000, meanlog = 6, sdlog = 1.5)
x_unif <- runif(500, 10, 100)

test_that("validates x input", {
  expect_error(strata_bound("abc"), "numeric vector")
  expect_error(strata_bound(1), "at least 2")
  expect_error(strata_bound(c(1, NA, 3)), "NA")
  expect_error(strata_bound(c(1, Inf, 3)), "finite")
  expect_error(strata_bound(c(1, -Inf, 3)), "finite")
})

test_that("validates n_strata", {
  expect_error(strata_bound(x_unif), "'n_strata' is required")
  expect_error(strata_bound(x_unif, n_strata = 1), "integer >= 2")
  expect_error(strata_bound(x_unif, n_strata = NA), "integer >= 2")
  expect_error(strata_bound(x_unif, n_strata = 3.5), "integer >= 2")
  expect_error(strata_bound(x_unif, n_strata = "3"), "integer >= 2")
  expect_error(
    strata_bound(c(1, 1, 1), n_strata = 4, n = 2, method = "cumrootf"),
    "fewer unique"
  )
})

test_that("validates whole-number controls and accepts whole doubles", {
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100.5, method = "cumrootf"),
    "'n' must be an integer"
  )
  expect_error(
    strata_bound(
      x_unif,
      n_strata = 3,
      n = 100,
      method = "cumrootf",
      n_class = 2.5
    ),
    "'n_class' must be an integer"
  )
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, method = "lh", max_iter = 0),
    "'max_iter' must be an integer"
  )
  expect_error(
    strata_bound(
      x_unif,
      n_strata = 3,
      n = 100,
      method = "kozak",
      n_restart = 1.5
    ),
    "'n_restart' must be an integer"
  )
  expect_error(
    strata_bound(
      x_unif,
      n_strata = 3,
      n = 100,
      method = "cumrootf",
      n_class = .Machine$integer.max + 1
    ),
    "'n_class' must be an integer"
  )

  expect_no_error(
    strata_bound(
      x_unif,
      n_strata = 3.0,
      n = 100.0,
      method = "cumrootf",
      n_class = 50.0
    )
  )
  expect_no_error(
    strata_bound(
      x_unif,
      n_strata = 3.0,
      n = 100.0,
      method = "kozak",
      max_iter = 200.0,
      n_restart = 30.0
    )
  )
})

test_that("validates finite thresholds and costs", {
  expect_error(
    strata_bound(
      x_unif,
      n_strata = 3,
      n = 100,
      method = "cumrootf",
      take_all_above = Inf
    ),
    "finite numeric scalar"
  )
  expect_error(
    strata_bound(
      x_unif,
      n_strata = 3,
      n = 100,
      method = "cumrootf",
      unit_cost = Inf
    ),
    "positive and finite"
  )
})

test_that("validates method", {
  expect_error(
    strata_bound(x_unif, n_strata = 3, method = "invalid"),
    "'method' must be one of"
  )
})

test_that("lh and kozak require n or cv", {
  expect_error(strata_bound(x_unif, n_strata = 3, method = "lh"), "requires")
  expect_error(strata_bound(x_unif, n_strata = 3, method = "kozak"), "requires")
})

test_that("cumrootf and geo work without n or cv", {
  res <- strata_bound(x_unif, n_strata = 3, method = "cumrootf")
  expect_s3_class(res, "svyplan_strata")
  res2 <- strata_bound(x_lnorm, n_strata = 3, method = "geo")
  expect_s3_class(res2, "svyplan_strata")
})

test_that("cannot specify both n and cv", {
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, cv = 0.05),
    "at most one"
  )
})

test_that("errors when requested n is below feasible minimum", {
  expect_error(
    strata_bound(x_unif, n_strata = 4, n = 3, method = "cumrootf"),
    "minimum feasible"
  )
})

test_that("errors when requested n is above feasible maximum", {
  expect_error(
    strata_bound(
      x_unif,
      n_strata = 3,
      n = length(x_unif) + 1,
      method = "cumrootf"
    ),
    "maximum feasible"
  )
})

test_that("validates alloc", {
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, alloc = 42),
    "must be one of"
  )
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, alloc = "invalid"),
    "'alloc' must be one of"
  )
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, alloc = list(q1 = 1)),
    "must be one of"
  )
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, alloc = "power", alloc_q = 2),
    "numeric scalar in \\[0, 1\\]"
  )
  expect_error(
    strata_bound(
      x_unif,
      n_strata = 3,
      n = 100,
      alloc = "power",
      alloc_q = -0.1
    ),
    "numeric scalar in \\[0, 1\\]"
  )
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, alloc = "power", alloc_q = "a"),
    "numeric scalar in \\[0, 1\\]"
  )
})

test_that("validates unit_cost", {
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, unit_cost = -1),
    "positive"
  )
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, unit_cost = c(1, NA)),
    "positive"
  )
})

test_that("validates take_all", {
  expect_error(
    strata_bound(x_unif, n_strata = 3, n = 100, take_all_above = "a"),
    "numeric scalar"
  )
  expect_error(
    strata_bound(
      x_unif,
      n_strata = 3,
      n = 100,
      take_all_above = max(x_unif) + 1
    ),
    "no units"
  )
  expect_error(
    strata_bound(
      x_unif,
      n_strata = 3,
      n = 100,
      take_all_above = min(x_unif) - 1
    ),
    "all units"
  )
})

test_that("take_all marks only the last stratum as take-all", {
  set.seed(1)
  x <- c(runif(95, 1, 100), runif(5, 200, 300))
  thr <- as.numeric(quantile(x, 0.95))
  res <- strata_bound(
    x,
    n_strata = 3,
    n = 30,
    take_all_above = thr,
    method = "cumrootf"
  )
  expect_equal(which(res$strata$take_all), 3L)
  expect_equal(res$strata$n[3], res$strata$N[3])
})

test_that("take_all includes equality and CV sizing accounts for the census stratum", {
  x <- c(1:89, rep(90, 5), 91:100)
  res <- strata_bound(
    x,
    n_strata = 3,
    cv = 0.05,
    method = "cumrootf",
    take_all_above = 90
  )

  expect_equal(res$strata$N[3], sum(x >= 90))
  expect_equal(res$strata$n[3], res$strata$N[3])
  expect_lte(res$cv, 0.05 + 1e-10)
})

test_that("take_all CV regression meets its requested precision", {
  res <- strata_bound(
    1:100,
    n_strata = 3,
    cv = 0.05,
    method = "cumrootf",
    take_all_above = 90
  )
  expect_equal(res$strata$N[3], 11L)
  expect_lte(res$cv, 0.05 + 1e-10)
})

test_that("take-all search reserves its census budget", {
  set.seed(1)
  x <- c(runif(60, 1, 100), runif(40, 200, 300))

  for (method in c("lh", "kozak")) {
    args <- list(
      x = x,
      n_strata = 3,
      n = 70,
      take_all_above = 200,
      method = method,
      max_iter = 50L
    )
    if (method == "kozak") {
      args$n_restart <- 10L
    }
    res <- do.call(strata_bound, args)
    expect_equal(sum(res$strata$n), 70L, info = method)
    expect_equal(res$strata$n[res$strata$take_all], 40L, info = method)
    expect_lte(res$cv, 0.0081)
  }
})

test_that("take-all CV search uses the full-population target", {
  set.seed(1)
  x <- c(runif(60, 1, 100), runif(40, 200, 300))
  target_cv <- 0.008
  expected_target_V <- (target_cv * mean(x) * length(x) / 60)^2
  direct <- svyplan:::.strata_lh(
    sort(x[x < 200]),
    L = 2L,
    n_total = NULL,
    target_cv = target_cv,
    alloc = "neyman",
    q = 0.5,
    cost_h = c(1, 1),
    max_iter = 50L,
    target_V = expected_target_V
  )
  res <- strata_bound(
    x,
    n_strata = 3,
    cv = target_cv,
    take_all_above = 200,
    method = "lh",
    max_iter = 50L
  )

  expect_equal(res$boundaries[1], direct$bk, tolerance = 1e-8)
  expect_lte(res$cv, target_cv + 1e-10)
})

test_that("cumrootf: uniform data yields reasonable strata", {
  res <- strata_bound(x_unif, n_strata = 3, n = 100, method = "cumrootf")
  expect_s3_class(res, "svyplan_strata")
  expect_equal(res$n_strata, 3L)
  expect_length(res$boundaries, 2L)
  expect_true(all(res$boundaries > min(x_unif)))
  expect_true(all(res$boundaries < max(x_unif)))
  expect_true(all(diff(res$boundaries) > 0))
})

test_that("cumrootf: custom n_class respected", {
  res1 <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 100,
    method = "cumrootf",
    n_class = 50
  )
  res2 <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 100,
    method = "cumrootf",
    n_class = 200
  )
  expect_s3_class(res1, "svyplan_strata")
  expect_s3_class(res2, "svyplan_strata")
})

test_that("cumrootf: 4 strata yields 3 boundaries", {
  res <- strata_bound(x_lnorm, n_strata = 4, n = 150, method = "cumrootf")
  expect_length(res$boundaries, 3L)
  expect_equal(nrow(res$strata), 4L)
})

test_that("geo: boundaries form geometric progression", {
  x_pos <- x_lnorm
  res <- strata_bound(x_pos, n_strata = 4, n = 200, method = "geo")
  bk <- c(min(x_pos), res$boundaries, max(x_pos))
  ratios <- bk[-1] / bk[-length(bk)]
  expect_true(max(abs(diff(ratios))) < 0.01)
})

test_that("geo: errors on non-positive x", {
  x_neg <- c(-1, 1:10)
  expect_error(strata_bound(x_neg, n_strata = 3, method = "geo"), "positive")
})

test_that("geo: correct boundary count", {
  res <- strata_bound(x_lnorm, n_strata = 5, n = 200, method = "geo")
  expect_length(res$boundaries, 4L)
})

test_that("lh: converges on lognormal data", {
  skip_on_cran()
  res <- strata_bound(x_lnorm, n_strata = 3, n = 200, method = "lh")
  expect_s3_class(res, "svyplan_strata")
  expect_true(res$converged)
  expect_equal(res$method, "lh")
})

test_that("kozak: converges on lognormal data", {
  skip_on_cran()
  res <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 200,
    method = "kozak",
    n_restart = 5L,
    max_iter = 50L
  )
  expect_s3_class(res, "svyplan_strata")
  expect_equal(res$method, "kozak")
})

test_that("kozak cv matches target approximately", {
  skip_on_cran()
  target_cv <- 0.10
  res <- strata_bound(
    x_lnorm,
    n_strata = 4,
    cv = target_cv,
    method = "kozak",
    n_restart = 10L,
    max_iter = 100L
  )
  expect_true(res$cv <= target_cv * 1.5)
})

test_that("kozak n matches target approximately", {
  skip_on_cran()
  target_n <- 200
  res <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = target_n,
    method = "kozak",
    n_restart = 5L,
    max_iter = 50L
  )
  expect_true(abs(res$n - target_n) / target_n < 0.5)
})

test_that("proportional allocation: n_h proportional to N", {
  res <- strata_bound(
    x_unif,
    n_strata = 3,
    n = 100,
    method = "cumrootf",
    alloc = "proportional"
  )
  df <- res$strata
  prop_alloc <- df$n / sum(df$n)
  prop_pop <- df$N / sum(df$N)
  expect_true(max(abs(prop_alloc - prop_pop)) < 0.15)
})

test_that("neyman allocation: n_h proportional to N * sd", {
  res <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 200,
    method = "cumrootf",
    alloc = "neyman"
  )
  df <- res$strata
  expected_prop <- df$N * df$sd
  expected_prop <- expected_prop / sum(expected_prop)
  actual_prop <- df$n / sum(df$n)
  expect_true(cor(actual_prop, expected_prop) > 0.8)
})

test_that("power allocation works", {
  res <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 200,
    method = "cumrootf",
    alloc = "power",
    alloc_q = 0.5
  )
  expect_s3_class(res, "svyplan_strata")
  expect_equal(res$alloc, "power")
  expect_equal(res$params$alloc_q, 0.5)
})

test_that("n_h >= 2 per stratum", {
  res <- strata_bound(x_lnorm, n_strata = 5, n = 50, method = "cumrootf")
  expect_true(all(res$strata$n >= 2))
})

test_that("take-all stratum works", {
  skip_on_cran()
  thresh <- quantile(x_lnorm, 0.90)
  res <- strata_bound(x_lnorm, n_strata = 3, n = 200, take_all_above = thresh)
  expect_s3_class(res, "svyplan_strata")
  expect_true(any(res$strata$take_all))
  take_all_row <- res$strata[res$strata$take_all, ]
  expect_equal(take_all_row$n, take_all_row$N)
})

test_that("output class is svyplan_strata", {
  res <- strata_bound(x_unif, n_strata = 3, n = 100, method = "cumrootf")
  expect_s3_class(res, "svyplan_strata")
  expect_true(inherits(res, "list"))
})

test_that("strata df has correct columns", {
  res <- strata_bound(x_unif, n_strata = 3, n = 100, method = "cumrootf")
  expected_cols <- c(
    "stratum",
    "lower",
    "upper",
    "N",
    "share",
    "sd",
    "mean",
    "n",
    "take_all"
  )
  expect_equal(names(res$strata), expected_cols)
})

test_that("as.integer returns ceiling(n)", {
  res <- strata_bound(x_unif, n_strata = 3, n = 100, method = "cumrootf")
  expect_equal(as.integer(res), as.integer(ceiling(res$n)))
})

test_that("as.double returns total sample size", {
  res <- strata_bound(x_unif, n_strata = 3, n = 100, method = "cumrootf")
  expect_identical(as.double(res), as.double(res$n))
  expect_length(res$boundaries, res$n_strata - 1L)
})

test_that("as.data.frame returns strata df", {
  res <- strata_bound(x_unif, n_strata = 3, n = 100, method = "cumrootf")
  expect_identical(as.data.frame(res), res$strata)
})

test_that("strata summaries retain full numerical precision", {
  res <- strata_bound(x_lnorm, n_strata = 4, n = 100, method = "cumrootf")
  bins <- findInterval(x_lnorm, res$boundaries, left.open = TRUE) + 1L
  groups <- split(x_lnorm, factor(bins, levels = seq_len(res$n_strata)))
  expected_sd <- vapply(
    groups,
    function(x) if (length(x) < 2L) 0 else sd(x),
    numeric(1L)
  )
  expected_share <- tabulate(bins, nbins = res$n_strata) / length(x_lnorm)

  expect_equal(res$strata$sd, unname(expected_sd), tolerance = 1e-12)
  expect_identical(res$strata$share, expected_share)
  expect_false(identical(res$strata$sd, round(res$strata$sd, 4L)))
})

test_that("print returns invisible(x)", {
  res <- strata_bound(x_unif, n_strata = 3, n = 100, method = "cumrootf")
  out <- capture.output(val <- print(res))
  expect_identical(val, res)
  expect_true(length(out) > 0)
})

test_that("format returns informative string", {
  res <- strata_bound(x_unif, n_strata = 3, n = 100, method = "cumrootf")
  fmt <- format(res)
  expect_true(grepl("svyplan_strata", fmt))
  expect_true(grepl("cumrootf", fmt))
  expect_true(grepl("3 strata", fmt))
})

test_that("boundaries partition x into exactly n_strata groups", {
  res <- strata_bound(x_lnorm, n_strata = 4, n = 200, method = "cumrootf")
  bins <- findInterval(x_lnorm, res$boundaries, left.open = TRUE) + 1L
  expect_equal(length(unique(bins)), 4L)
  expect_equal(sum(res$strata$N), length(x_lnorm))
})

test_that("sum(n_h) equals n", {
  res <- strata_bound(x_unif, n_strata = 3, n = 100, method = "cumrootf")
  expect_equal(sum(res$strata$n), res$n)
})

test_that("works on simulated lognormal (realistic skewed data)", {
  skip_on_cran()
  set.seed(999)
  x_skew <- rlnorm(2000, meanlog = 8, sdlog = 2)
  res <- strata_bound(
    x_skew,
    n_strata = 5,
    n = 500,
    method = "kozak",
    n_restart = 5L,
    max_iter = 50L
  )
  expect_s3_class(res, "svyplan_strata")
  expect_equal(nrow(res$strata), 5L)
  expect_true(all(res$strata$N > 0))
})

test_that("lh with cv mode works", {
  skip_on_cran()
  res <- strata_bound(x_lnorm, n_strata = 3, cv = 0.10, method = "lh")
  expect_s3_class(res, "svyplan_strata")
  expect_true(res$n > 0)
})

test_that("kozak outperforms or matches cumrootf", {
  skip_on_cran()
  res_cr <- strata_bound(x_lnorm, n_strata = 4, n = 200, method = "cumrootf")
  res_kz <- strata_bound(
    x_lnorm,
    n_strata = 4,
    n = 200,
    method = "kozak",
    n_restart = 10L,
    max_iter = 100L
  )
  expect_true(res_kz$cv <= res_cr$cv * 1.2)
})

test_that("unit_cost parameter is scalar-recycled", {
  res <- strata_bound(
    x_unif,
    n_strata = 3,
    n = 100,
    method = "cumrootf",
    unit_cost = 5
  )
  expect_s3_class(res, "svyplan_strata")
})

test_that("unit_cost parameter with per-stratum vector", {
  res <- strata_bound(
    x_unif,
    n_strata = 3,
    n = 100,
    method = "cumrootf",
    unit_cost = c(1, 2, 5)
  )
  expect_s3_class(res, "svyplan_strata")
})

test_that("params captures expected fields", {
  skip_on_cran()
  res <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 200,
    method = "kozak",
    n_restart = 15L,
    max_iter = 50L
  )
  expect_equal(res$params$N, length(x_lnorm))
  expect_equal(res$params$max_iter, 50L)
  expect_equal(res$params$n_restart, 15L)
})

test_that("2 strata works (single boundary)", {
  res <- strata_bound(x_unif, n_strata = 2, n = 80, method = "cumrootf")
  expect_length(res$boundaries, 1L)
  expect_equal(nrow(res$strata), 2L)
})

test_that("lh handles skewed data without NA crash", {
  skip_on_cran()
  set.seed(5)
  x_skew <- rlnorm(500, meanlog = 8, sdlog = 3)
  res <- strata_bound(x_skew, n_strata = 4, n = 100, method = "lh")
  expect_s3_class(res, "svyplan_strata")
})

test_that("lh max_iter > 1 improves over max_iter = 1 on skewed data", {
  skip_on_cran()
  set.seed(1021)
  x_skew <- rlnorm(800, meanlog = 6, sdlog = 2)
  res1 <- strata_bound(
    x_skew,
    n_strata = 4,
    n = 200,
    method = "lh",
    max_iter = 1L
  )
  res200 <- strata_bound(
    x_skew,
    n_strata = 4,
    n = 200,
    method = "lh",
    max_iter = 200L
  )
  expect_true(res200$cv <= res1$cv)
})

test_that("power alloc q = 1 matches neyman", {
  res_ney <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 200,
    method = "cumrootf",
    alloc = "neyman"
  )
  res_pow <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 200,
    method = "cumrootf",
    alloc = "power",
    alloc_q = 1
  )
  expect_equal(res_pow$strata$n, res_ney$strata$n)
})

test_that("power alloc q = 0 differs from neyman on skewed data", {
  set.seed(7)
  x_skew <- rlnorm(2000, meanlog = 6, sdlog = 2)
  res_ney <- strata_bound(
    x_skew,
    n_strata = 4,
    n = 400,
    method = "cumrootf",
    alloc = "neyman"
  )
  res_pow <- strata_bound(
    x_skew,
    n_strata = 4,
    n = 400,
    method = "cumrootf",
    alloc = "power",
    alloc_q = 0
  )
  expect_false(identical(res_pow$strata$n, res_ney$strata$n))
  expect_equal(res_pow$alloc, "power")
})

test_that("power alloc uses default q = 0.5", {
  res <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 200,
    method = "cumrootf",
    alloc = "power"
  )
  expect_equal(res$alloc, "power")
  expect_equal(res$params$alloc_q, 0.5)
})

test_that("print shows allocation label", {
  res_ney <- strata_bound(
    x_unif,
    n_strata = 3,
    n = 100,
    method = "cumrootf",
    alloc = "neyman"
  )
  out_ney <- capture.output(print(res_ney))
  expect_true(any(grepl("^  allocation +neyman$", out_ney)))

  res_pow <- strata_bound(
    x_lnorm,
    n_strata = 3,
    n = 200,
    method = "cumrootf",
    alloc = "power",
    alloc_q = 0.3
  )
  out_pow <- capture.output(print(res_pow))
  expect_true(any(grepl("^  allocation +power, alloc_q = 0\\.3$", out_pow)))
})

test_that("print is the header that the table does not already contain", {
  res <- strata_bound(x_lnorm, n_strata = 4, n = 100)
  out <- capture.output(print(res))
  expect_length(out, 4L + 3L + 1L + 4L)
  expect_lt(max(nchar(out)), 80L)
  # The cut points are the lower/upper columns; naming them again above the
  # table invites a reader to look for a difference that is not there.
  expect_false(any(grepl("^Boundaries:", out)))
  expect_false(any(grepl("^---$", out)))
  # Convergence reads as part of the method that searched for the boundaries.
  expect_identical(out[1L], "Strata boundaries (4 strata)")
  expect_match(out[2L], "coordinate search, converged$")
  expect_false(any(grepl("^Converged:", out)))
})

test_that("a non-iterative method claims no convergence either way", {
  # `converged` is NA for cumrootf, and an unmeasured fact must not print as
  # "not converged": isFALSE(NA) is FALSE, which is what keeps it silent.
  res <- strata_bound(x_lnorm, n_strata = 4, method = "cumrootf", n = 100)
  expect_true(is.na(res$converged))
  out <- capture.output(print(res))
  expect_match(out[2L], "^  method +Dalenius-Hodges$")
  expect_false(any(grepl("converged", out, ignore.case = TRUE)))
})

test_that("boundaries print at reading precision, never in exponent form", {
  # The frame reaches 3e4 here, which is where a %g format would switch.
  res <- strata_bound(x_lnorm, n_strata = 4, n = 100)
  out <- capture.output(print(res))
  expect_false(any(grepl("e\\+", out)))
  expect_identical(
    .fmt_boundary(c(8.634646, 428.413168, 30184.6939)),
    c("8.6346", "428.41", "30185")
  )
  # Formatted one at a time: a shared format pads every cut point to the
  # widest one's decimals.
  expect_identical(.fmt_boundary(c(1.5, 1000)), c("1.5", "1000"))
})

test_that("alloc field stores method name for all methods", {
  for (a in c("proportional", "neyman", "optimal")) {
    res <- strata_bound(
      x_unif,
      n_strata = 3,
      n = 100,
      method = "cumrootf",
      alloc = a
    )
    expect_equal(res$alloc, a)
    expect_null(res$params$alloc_q)
  }
})

test_that("cumrootf falls back to distinct-value boundaries on discrete data", {
  # Three of the four distinct values carry one unit each, so no stratification
  # into four sampled strata exists. The fallback still produces the distinct
  # value boundaries and warns, and the design is then refused rather than
  # returned with strata that cannot be sampled.
  expect_warning(
    expect_error(
      strata_bound(
        rep(1:4, c(100, 1, 1, 1)),
        n_strata = 4,
        n = 20,
        method = "cumrootf"
      ),
      "at least two population units"
    ),
    "adjacent distinct values"
  )

  expect_warning(
    x <- strata_bound(
      rep(1:4, c(100, 4, 6, 5)),
      n_strata = 4,
      n = 20,
      method = "cumrootf"
    ),
    "adjacent distinct values"
  )
  d <- x$strata
  expect_equal(nrow(d), 4L)
  expect_true(all(d$N >= 2))
  expect_equal(sum(d$N), 115)
  expect_length(x$boundaries, 3L)
  expect_true(all(diff(x$boundaries) > 0))
  expect_equal(sum(d$n), 20L)
})

test_that("unit_cost length must be 1 or n_strata", {
  set.seed(1)
  x <- rlnorm(200)
  expect_error(
    strata_bound(
      x,
      n_strata = 3,
      n = 30,
      method = "cumrootf",
      alloc = "optimal",
      unit_cost = c(1, 2)
    ),
    "length 1 or 3"
  )
})

test_that("cv-mode integer allocation meets the cv target", {
  set.seed(123)
  aux <- rlnorm(100)
  x <- strata_bound(aux, n_strata = 2, cv = 0.211, method = "cumrootf")
  d <- x$strata
  W <- d$N / sum(d$N)
  cv_int <- sqrt(sum(W^2 * d$sd^2 * (1 - d$n / d$N) / d$n)) / mean(aux)
  expect_lte(cv_int, 0.211 * 1.01)
})

test_that("strata cv describes the integer allocation", {
  set.seed(123)
  aux <- rlnorm(100)
  x <- strata_bound(aux, n_strata = 2, cv = 0.211, method = "cumrootf")
  d <- x$strata
  W <- d$N / sum(d$N)
  cv_chk <- sqrt(sum(W^2 * d$sd^2 * (1 - d$n / d$N) / d$n)) / mean(aux)
  expect_equal(x$cv, cv_chk, tolerance = 1e-4)
  expect_lte(x$cv, 0.211 + 1e-10)
  expect_equal(x$params$cv_target, 0.211)
  y <- strata_bound(aux, n_strata = 3, n = 30, method = "cumrootf")
  expect_equal(sum(y$strata$n), 30L)
  expect_true(all(y$strata$n >= 2))
})

## The cv mode's whole allocation against every whole allocation

# Every whole allocation with at least two units a sampled stratum and the
# census of a take-all stratum, with its cost, sample and variance,
# sum W^2 S^2 deff (1 / (r n) - 1 / N).
strata_plans <- function(fit, cost, deff, resp) {
  d <- fit$strata
  grid <- as.matrix(expand.grid(lapply(seq_len(nrow(d)), function(h) {
    if (d$take_all[h]) d$N[h] else min(2, d$N[h]):d$N[h]
  })))
  a <- d$share^2 * d$sd^2 * deff
  V <- drop((1 / grid) %*% (a / resp)) - sum(a / d$N)
  list(
    cost = drop(grid %*% cost),
    n = rowSums(grid),
    V = V,
    ybar = sum(d$share * d$mean)
  )
}

test_that("a cv-mode allocation is the smallest whole allocation", {
  for (seed in 1:12) {
    set.seed(seed)
    x <- round(stats::rlnorm(sample(40:70, 1), 3, 0.8), 1)
    H <- if (seed %% 3 == 0) 3L else sample(2:3, 1)
    cost <- round(stats::runif(H, 1, 10), 1)
    deff <- stats::runif(1, 1, 2)
    resp <- stats::runif(1, 0.6, 1)
    take_all <- if (seed %% 3 == 0) stats::quantile(x, 0.95) else NULL
    cv <- stats::runif(1, 0.06, 0.15)
    for (alloc in c("neyman", "optimal")) {
      fit <- strata_bound(
        x,
        n_strata = H,
        cv = cv,
        alloc = alloc,
        unit_cost = if (alloc == "optimal") cost,
        take_all_above = take_all,
        deff = deff,
        resp_rate = resp
      )
      plans <- strata_plans(fit, cost, deff, resp)
      ok <- sqrt(plans$V) / plans$ybar <= cv
      label <- paste("seed", seed, alloc)
      if (alloc == "optimal") {
        expect_equal(
          sum(fit$strata$n * cost),
          min(plans$cost[ok]),
          tolerance = 1e-9,
          label = label
        )
      } else {
        expect_equal(fit$n, min(plans$n[ok]), label = label)
      }
      expect_lte(fit$cv, cv)
      d <- fit$strata
      V <- sum(d$share^2 * d$sd^2 * deff * (1 / (resp * d$n) - 1 / d$N))
      expect_equal(
        fit$cv,
        sqrt(V) / plans$ybar,
        tolerance = 1e-9,
        label = label
      )
      expect_true(all(fit$strata$n[!fit$strata$take_all] >= 2), label = label)
      expect_identical(
        fit$strata$n[fit$strata$take_all],
        fit$strata$N[fit$strata$take_all]
      )
      expect_identical(fit$search$status, "optimal", label = label)
      expect_identical(fit$search$family, "whole units")
    }
  }
})

test_that("n_alloc() at a floor of two finds the same whole allocation", {
  for (seed in 1:10) {
    set.seed(seed)
    x <- round(stats::rlnorm(sample(60:400, 1), 3, 1), 1)
    cost <- round(stats::runif(4, 1, 5), 1)
    cv <- stats::runif(1, 0.03, 0.15)
    for (alloc in c("neyman", "optimal")) {
      uc <- if (alloc == "optimal") cost
      sb <- strata_bound(
        x,
        n_strata = 4,
        cv = cv,
        alloc = alloc,
        unit_cost = uc,
        deff = 1.3,
        resp_rate = 0.8
      )
      st <- sb$strata
      st$unit_cost <- uc
      fit <- n_alloc(
        st,
        cv = cv,
        alloc = alloc,
        deff = 1.3,
        resp_rate = 0.8,
        min_n_stratum = 2
      )
      expect_identical(
        as.integer(fit$detail$.n),
        st$n,
        label = paste("seed", seed, alloc)
      )
    }
  }
})

test_that("one sampled stratum with a take-all stratum requires no search", {
  set.seed(3)
  x <- round(stats::rlnorm(60, 3, 0.8), 1)
  cut <- stats::quantile(x, 0.95)
  for (target in list(list(n = 20), list(cv = 0.1))) {
    fits <- lapply(c("lh", "kozak", "cumrootf", "geo"), function(m) {
      do.call(
        strata_bound,
        c(list(x, n_strata = 2, method = m, take_all_above = cut), target)
      )
    })
    for (fit in fits) {
      label <- paste(fit$method, names(target))
      expect_identical(fit$boundaries, unname(cut), label = label)
      expect_identical(fit$strata$N, c(57L, 3L), label = label)
      expect_identical(fit$strata$n, fits[[1]]$strata$n, label = label)
      expect_identical(fit$strata$take_all, c(FALSE, TRUE), label = label)
    }
    expect_true(fits[[1]]$converged)
    expect_true(fits[[2]]$converged)
    if (!is.null(target$n)) {
      expect_identical(fits[[1]]$strata$n, c(17L, 3L))
    } else {
      expect_lte(fits[[1]]$cv, 0.1)
    }
  }
})

test_that("cv-mode rules and the n mode keep their rounding", {
  set.seed(9)
  x <- round(stats::rlnorm(60, 3, 1))
  # Rounding each stratum up gives 4, 3 and 6 units at these boundaries,
  # where 3, 3 and 5 meet the cv.
  ney <- strata_bound(x, n_strata = 3, cv = 0.1)
  expect_identical(ney$strata$N, c(41L, 13L, 6L))
  expect_identical(ney$strata$n, c(3L, 3L, 5L))
  for (alloc in c("proportional", "power")) {
    fit <- strata_bound(x, n_strata = 3, cv = 0.1, alloc = alloc)
    n_total <- .strata_n_for_cv(x, fit$boundaries, 0.1, alloc, 0.5, rep(1, 3))
    cont <- .strata_alloc(x, fit$boundaries, n_total, alloc, 0.5, rep(1, 3))$n_h
    expect_identical(
      fit$strata$n,
      as.integer(pmin(ceiling(cont - 1e-9), fit$strata$N)),
      label = alloc
    )
    expect_null(fit$search)
  }
  fixed <- strata_bound(x, n_strata = 3, n = 20)
  expect_null(fixed$search)
  expect_identical(sum(fixed$strata$n), 20L)
})

test_that("print reports a strata search at its node limit", {
  set.seed(1)
  fit <- strata_bound(stats::rlnorm(300, 3, 1), n_strata = 3, cv = 0.05)
  expect_identical(fit$search$status, "optimal")
  expect_false(any(grepl("node limit", capture.output(print(fit)))))
  fit$search$status <- "limit"
  fit$search$gap <- 0.01
  expect_true(any(grepl(
    "^  search +stopped at the node limit, gap 1%",
    capture.output(print(fit))
  )))
})

test_that("kozak handles highly discrete data without NA crashes", {
  set.seed(7)
  # The tied tail admits no four sampled strata, so this must be a clean
  # refusal rather than an NA or a stratum of one unit.
  expect_error(
    strata_bound(
      rep(1:6, c(200, 1, 1, 1, 1, 1)),
      n_strata = 4,
      n = 30,
      method = "kozak"
    ),
    "at least two population units"
  )

  x <- strata_bound(
    rep(1:6, c(200, 3, 2, 4, 2, 3)),
    n_strata = 4,
    n = 30,
    method = "kozak"
  )
  expect_equal(nrow(x$strata), 4L)
  expect_true(all(x$strata$N >= 2))
  expect_equal(sum(x$strata$n), 30L)
})

test_that("cumrootf errors when distinct values are fewer than strata", {
  expect_error(
    strata_bound(
      rep(1:3, c(50, 3, 2)),
      n_strata = 4,
      n = 20,
      method = "cumrootf"
    ),
    "unique values"
  )
})

test_that("the strata table is a valid n_alloc frame", {
  set.seed(3)
  x <- rlnorm(4000, 6, 1)
  sb <- strata_bound(x, n_strata = 4, cv = 0.05, method = "lh")

  expect_true(all(c("N", "sd", "mean") %in% names(sb$strata)))
  # The means are the stratum means of x, recomputed from the boundaries.
  bins <- cut(x, c(-Inf, sb$boundaries, Inf), labels = FALSE)
  expect_equal(sb$strata$mean, as.numeric(tapply(x, bins, mean)))

  # The handoff runs without the caller reconstructing anything.
  expect_s3_class(n_alloc(sb$strata, cv = 0.05), "svyplan_alloc")
})

test_that("strata_bound and n_alloc agree on the same design", {
  set.seed(3)
  x <- rlnorm(4000, 6, 1)
  for (spec in list(c(1, 1), c(1.8, 0.85), c(2.5, 0.7))) {
    deff <- spec[1L]
    resp_rate <- spec[2L]
    sb <- strata_bound(
      x,
      n_strata = 4,
      cv = 0.05,
      method = "lh",
      deff = deff,
      resp_rate = resp_rate
    )
    continuous <- .strata_n_for_cv(
      x,
      sb$boundaries,
      0.05,
      "neyman",
      0.5,
      rep(1, 4),
      deff = deff,
      resp_rate = resp_rate
    )
    expect_equal(
      continuous,
      n_alloc(
        sb$strata,
        cv = 0.05,
        deff = deff,
        resp_rate = resp_rate
      )$continuous$n,
      tolerance = 1e-8
    )
  }
})

test_that("deff and resp_rate default to the identity", {
  set.seed(3)
  x <- rlnorm(4000, 6, 1)
  base <- strata_bound(x, n_strata = 4, cv = 0.05, method = "lh")
  expect_equal(base$n, 44)
  expect_equal(base$cv, 0.0497897, tolerance = 1e-6)
  expect_equal(
    base$n,
    strata_bound(
      x,
      n_strata = 4,
      cv = 0.05,
      method = "lh",
      deff = 1,
      resp_rate = 1
    )$n
  )

  # A design effect raises the required sample; a response rate raises it
  # further, because 'n' is what gets fielded.
  expect_gt(strata_bound(x, n_strata = 4, cv = 0.05, deff = 1.8)$n, base$n)
  expect_gt(
    strata_bound(x, n_strata = 4, cv = 0.05, deff = 1.8, resp_rate = 0.85)$n,
    strata_bound(x, n_strata = 4, cv = 0.05, deff = 1.8)$n
  )
  # At a fixed n, they worsen the achieved cv instead.
  expect_gt(
    strata_bound(x, n_strata = 4, n = 400, deff = 2)$cv,
    strata_bound(x, n_strata = 4, n = 400)$cv
  )
})

test_that("a scalar deff does not move the boundaries", {
  set.seed(3)
  x <- rlnorm(4000, 6, 1)
  plain <- strata_bound(x, n_strata = 4, cv = 0.05, method = "lh")$boundaries
  scaled <- strata_bound(
    x,
    n_strata = 4,
    cv = 0.05,
    method = "lh",
    deff = 1.8,
    resp_rate = 0.85
  )$boundaries
  expect_equal(scaled, plain, tolerance = 0.01)
})

test_that("strata_bound accepts a plan", {
  set.seed(3)
  x <- rlnorm(4000, 6, 1)
  plan <- svyplan(deff = 1.8, resp_rate = 0.85, alloc = "power", alloc_q = 0.3)

  from_plan <- strata_bound(x, n_strata = 4, cv = 0.05, plan = plan)
  explicit <- strata_bound(
    x,
    n_strata = 4,
    cv = 0.05,
    deff = 1.8,
    resp_rate = 0.85,
    alloc = "power",
    alloc_q = 0.3
  )
  expect_equal(from_plan$boundaries, explicit$boundaries)
  expect_equal(from_plan$n, explicit$n)

  # An explicit argument still wins.
  expect_equal(
    strata_bound(x, n_strata = 4, cv = 0.05, plan = plan, deff = 1)$n,
    strata_bound(
      x,
      n_strata = 4,
      cv = 0.05,
      resp_rate = 0.85,
      alloc = "power",
      alloc_q = 0.3
    )$n
  )

  # A scalar unit_cost is a design constant and passes through; a vector one
  # is frame-ordered and is rejected rather than silently misapplied.
  expect_s3_class(
    strata_bound(x, n_strata = 4, cv = 0.05, plan = svyplan(unit_cost = 2)),
    "svyplan_strata"
  )
  expect_error(
    strata_bound(
      x,
      n_strata = 4,
      cv = 0.05,
      plan = svyplan(unit_cost = c(1, 2, 3, 4))
    ),
    "orders costs from the lowest to the highest stratum"
  )
  expect_error(
    strata_bound(x, n_strata = 4, cv = 0.05, plan = "nope"),
    "must be a svyplan object"
  )
})

test_that("controls that the chosen method does not use are an error", {
  x <- rlnorm(500, meanlog = 5, sdlog = 1)
  expect_error(
    strata_bound(x, n_strata = 3, n = 100, method = "geo", n_restart = 99),
    "'n_restart' applies only to method"
  )
  expect_error(
    strata_bound(x, n_strata = 3, n = 100, method = "lh", n_class = 20),
    "'n_class' applies only to method"
  )
  expect_error(
    strata_bound(x, n_strata = 3, n = 100, method = "cumrootf", max_iter = 50),
    "'max_iter' applies only to method"
  )
  expect_s3_class(
    strata_bound(
      x,
      n_strata = 3,
      n = 100,
      method = "kozak",
      n_restart = 5,
      max_iter = 50
    ),
    "svyplan_strata"
  )
  expect_s3_class(
    strata_bound(x, n_strata = 3, n = 100, method = "cumrootf", n_class = 20),
    "svyplan_strata"
  )
})

test_that("max_iter defaults to 200 for the iterative methods", {
  x <- rlnorm(300, meanlog = 5, sdlog = 1)
  res <- strata_bound(x, n_strata = 3, n = 100, method = "lh")
  expect_equal(res$params$max_iter, 200)
})

## Kozak's random search

test_that("kozak enumerates a small problem and returns its exact optimum", {
  skip_on_cran()
  set.seed(4)
  x <- round(rlnorm(400, 3, 0.8))
  xu <- sort(unique(x))
  expect_lte(choose(length(xu) - 1, 2), 10000)
  fit <- strata_bound(x, n_strata = 3, n = 60, method = "kozak")
  expect_true(fit$converged)

  cv_of <- function(k) {
    g <- findInterval(x, xu[k], left.open = TRUE) + 1L
    N_h <- tabulate(g, 3L)
    if (any(N_h < 2L)) {
      return(Inf)
    }
    fr <- data.frame(
      stratum = 1:3,
      N = N_h,
      sd = vapply(1:3, function(h) sd(x[g == h]), numeric(1L)),
      mean = vapply(1:3, function(h) mean(x[g == h]), numeric(1L))
    )
    n_alloc(fr, n = 60, alloc = "neyman")$continuous$cv
  }
  sets <- combn(length(xu) - 1L, 2L)
  cvs <- apply(sets, 2L, cv_of)
  best <- sets[, which.min(cvs)]
  expect_equal(unname(fit$boundaries), xu[best])
})

test_that("kozak converges by its stopping rule and matches LH on a smooth frame", {
  skip_on_cran()
  set.seed(12345)
  x <- rlnorm(2000, 6, 1.2)
  set.seed(1)
  kz <- strata_bound(
    x,
    n_strata = 4,
    cv = 0.05,
    method = "kozak",
    alloc = "proportional"
  )
  lh <- strata_bound(
    x,
    n_strata = 4,
    cv = 0.05,
    method = "lh",
    alloc = "proportional"
  )
  expect_true(kz$converged)
  expect_lte(kz$n, lh$n)
})

test_that("the half-population default below the stratum floor is an error", {
  expect_error(
    strata_bound(1:6, 3, method = "cumrootf"),
    "half the population, 3 units, below the minimum feasible 6"
  )
  expect_error(
    strata_bound((1:9)^2, 3, method = "geo"),
    "half the population, 4.5 units"
  )
  expect_s3_class(strata_bound(1:12, 3, method = "cumrootf"), "svyplan_strata")
})

test_that("a sample larger than the population is an error before the search", {
  set.seed(1)
  x <- rlnorm(200)
  expect_error(
    strata_bound(x, n_strata = 3, n = 500, method = "lh"),
    "'n' is infeasible: maximum feasible is 200, the population size"
  )
  expect_error(
    strata_bound(x, n_strata = 3, n = 500, method = "kozak"),
    "maximum feasible is 200"
  )
})

## Unequal unit costs and take-all nonresponse

test_that("optimal boundaries with unequal unit costs minimize the cost", {
  cost_of <- function(x, bk, uc, cv) {
    g <- findInterval(x, c(-Inf, bk, Inf))
    if (any(tabulate(g, 3) < 2)) {
      return(Inf)
    }
    fr <- data.frame(
      stratum = 1:3,
      N = tabulate(g, 3),
      sd = vapply(1:3, function(h) sd(x[g == h]), 1),
      mean = vapply(1:3, function(h) mean(x[g == h]), 1),
      unit_cost = uc
    )
    r <- tryCatch(n_alloc(fr, cv = cv, alloc = "optimal"), error = function(e) {
      NULL
    })
    if (is.null(r)) Inf else sum(r$continuous$detail$.n * uc)
  }
  uc <- c(1, 4, 16)
  for (seed in 1:2) {
    set.seed(seed)
    x <- rlnorm(1500, 4, 0.9)
    sb <- strata_bound(
      x,
      n_strata = 3,
      cv = 0.03,
      alloc = "optimal",
      unit_cost = uc
    )
    found <- cost_of(x, sb$strata$upper[1:2], uc, 0.03)
    qs <- quantile(x, seq(0.05, 0.95, by = 0.05))
    grid <- Inf
    for (i in seq_along(qs)) {
      for (j in seq_along(qs)) {
        if (j > i) grid <- min(grid, cost_of(x, qs[c(i, j)], uc, 0.03))
      }
    }
    expect_lte(found, grid * 1.01)
  }
})

test_that("a take-all stratum too variable for the target is named", {
  set.seed(11)
  x <- rlnorm(3000, 4, 1)
  ta <- quantile(x, 0.99)
  expect_error(
    strata_bound(
      x,
      n_strata = 4,
      cv = 0.009,
      take_all_above = ta,
      resp_rate = 0.3
    ),
    "the take-all stratum alone gives cv"
  )
  fit <- strata_bound(
    x,
    n_strata = 4,
    cv = 0.02,
    take_all_above = ta,
    resp_rate = 0.6
  )
  st <- fit$strata
  fr <- data.frame(
    stratum = seq_len(nrow(st)),
    N = st$N,
    sd = st$sd,
    mean = st$mean,
    take_all = st$take_all
  )
  expect_lte(prec_alloc(fr, n = st$n, resp_rate = 0.6)$cv, 0.02 + 1e-8)
})

## A histogram end never becomes a cumrootf boundary

test_that("cumrootf keeps its cuts inside the data", {
  x1 <- c(rep(1, 5), 2:10, rep(89, 500), 90, 91, 92)
  expect_error(
    suppressWarnings(strata_bound(
      x1,
      n_strata = 4,
      method = "cumrootf",
      take_all_above = 90
    )),
    "at least two population units"
  )
  x2 <- c(rep(1, 5), 2:10, rep(89, 500), 89.5, 89.6, 89.7, 91, 92)
  expect_error(
    suppressWarnings(strata_bound(
      x2,
      n_strata = 4,
      method = "cumrootf",
      take_all_above = 89.5
    )),
    "at least two population units"
  )
  s3 <- suppressWarnings(strata_bound(
    c(1:20, rep(89, 500)),
    n_strata = 3,
    method = "cumrootf"
  ))
  expect_equal(s3$boundaries, c(14.5, 54.5))
  expect_lt(
    max(suppressWarnings(.strata_cumrootf(c(1:20, rep(89, 500)), 3))),
    89
  )
})

test_that("a cv target with a take-all stratum is an error at a zero mean", {
  expect_error(
    strata_bound(
      c(-30, -10:10, 30),
      n_strata = 3,
      cv = 0.1,
      take_all_above = 30
    ),
    "undefined when 'x' has mean zero"
  )
})

## Fixed-n boundaries at a zero mean

# Rung 1, shift invariance.
test_that("fixed-n boundaries move with a shift of x, a zero mean included", {
  set.seed(3)
  big <- round(rnorm(200, 0, 10))
  big <- big - mean(big)
  cases <- list(
    list(x = c(-5:-1, 1:5), n = 6, method = "lh", tab = NULL),
    list(x = c(-5:-1, 1:5, 100, 200), n = 8, method = "lh", tab = 50),
    list(x = big, n = 40, method = "lh", tab = NULL),
    list(x = big, n = 40, method = "kozak", tab = NULL)
  )
  for (k in cases) {
    at <- function(shift) {
      strata_bound(
        k$x + shift,
        n_strata = 3,
        n = k$n,
        method = k$method,
        take_all_above = if (!is.null(k$tab)) k$tab + shift
      )
    }
    zero <- at(0)
    moved <- at(1000)
    expect_equal(
      zero$boundaries + 1000,
      moved$boundaries,
      tolerance = 1e-9,
      info = k$method
    )
    expect_identical(zero$strata$n, moved$strata$n)
  }
  expect_identical(mean(c(-5:-1, 1:5)), 0)
})

## Eligibility in the strata design

# Rung 1, the variance with N * eligibility_rate in the correction.
test_that("strata_bound() reads the eligible population as n_alloc() does", {
  set.seed(7)
  x <- rlnorm(500, 3, 0.8)
  grid <- expand.grid(
    deff = c(1, 1.6),
    resp_rate = c(1, 0.7),
    eligibility_rate = c(1, 0.6, 0.3)
  )
  for (i in seq_len(nrow(grid))) {
    a <- as.list(grid[i, ])
    sb <- do.call(strata_bound, c(list(x, n_strata = 4, cv = 0.05), a))
    st <- sb$strata
    v <- sum(
      st$share^2 *
        st$sd^2 *
        a$deff /
        (st$n * a$resp_rate * a$eligibility_rate) *
        (1 - st$n * a$resp_rate / st$N)
    )
    expect_equal(sb$cv, sqrt(v) / mean(x), tolerance = 1e-10)
    na <- do.call(n_alloc, c(list(st, cv = 0.05), a))
    expect_identical(as.integer(na$detail$.n), as.integer(st$n))
    expect_equal(na$cv, sb$cv, tolerance = 1e-10)
  }
})

## The LH search on a skewed frame

test_that("lh needs no more than cumrootf on skewed frames", {
  seen <- character()
  for (seed in c(1, 3, 5)) {
    for (L in c(3, 5)) {
      set.seed(seed)
      x <- rlnorm(1000, 3, 1.5)
      n_of <- function(m) {
        strata_bound(x, n_strata = L, cv = 0.03, method = m)$n
      }
      expect_lte(n_of("lh"), n_of("cumrootf"))
      seen <- c(seen, paste(seed, L))
    }
  }
  expect_length(unique(seen), 6L)
})

## LH on discrete data

## The start was clamped to the second distinct value, and quantiles tied on
## discrete data gave equal starting boundaries, so a stratum began empty
## and no single move could fill it. x = (1 x 50, 2 x 50, 1e9 x 10) was
## refused although
## (1, 2) is a partition with no variance. Oracle: every frame here has a
## valid partition, since each distinct value appears at least 3 times.
test_that("lh partitions discrete data at every range", {
  x <- c(rep(1, 50), rep(2, 50), rep(1e9, 10))
  fit <- strata_bound(x, n_strata = 3, n = 20, method = "lh")
  expect_equal(unname(fit$boundaries), c(1, 2))
  expect_equal(fit$strata$sd, c(0, 0, 0))

  set.seed(5)
  checked <- 0L
  for (i in seq_len(120)) {
    top <- 10^sample(3:12, 1)
    L <- sample(3:4, 1)
    xu <- sort(unique(c(
      1,
      2,
      round(10^runif(sample(2:5, 1), 0.5, log10(top) - 0.5)),
      top
    )))
    x <- rep(xu, sample(3:40, length(xu), replace = TRUE))
    fit <- tryCatch(
      strata_bound(x, n_strata = L, n = 20, method = "lh"),
      error = function(e) conditionMessage(e)
    )
    expect_false(is.character(fit), info = paste(i, top))
    if (!is.character(fit)) {
      expect_true(all(fit$boundaries %in% xu), info = i)
      expect_false(anyDuplicated(fit$boundaries) > 0, info = i)
    }
    checked <- checked + 1L
  }
  expect_identical(checked, 120L)
})

## Interval labels of close boundaries

## Labels were formatted at 3 significant digits, so boundaries 1000.15 and
## 1000.30 both read 1e+03, and equal labels merge two strata in a factor.
## Oracle: findInterval() on the boundaries, which predict() labels.
test_that("predict() labels every stratum apart", {
  set.seed(1)
  x <- c(1000 + runif(400, 0, 0.4), 2000 + runif(40))
  fit <- strata_bound(x, n_strata = 4, n = 40, method = "cumrootf")
  checked <- 0L
  for (base in 10^(0:9)) {
    for (off in 10^(-3:0)) {
      fit$boundaries <- base + off * c(1, 2, 4)
      y <- base + off * c(0, 1.5, 3, 6)
      p <- predict(fit, y)
      info <- paste(base, off)
      expect_identical(nlevels(p), 4L, info = info)
      expect_false(anyDuplicated(levels(p)) > 0, info = info)
      expect_identical(
        as.integer(p),
        findInterval(y, fit$boundaries, left.open = TRUE) + 1L,
        info = info
      )
      checked <- checked + 1L
    }
  }
  expect_identical(checked, 40L)
})

## A cv target at mean zero

## The refusal sat inside the take_all_above branch, so without it the call
## returned a census with cv Inf.
test_that("a cv target at mean zero is an error with or without a take-all", {
  x <- c(-10, -5, -1, 1, 5, 10)
  msg <- "a 'cv' target is undefined when 'x' has mean zero"
  expect_error(strata_bound(x, n_strata = 2, cv = 0.05, method = "lh"), msg)
  expect_error(
    strata_bound(x, n_strata = 2, cv = 0.05, method = "lh", take_all_above = 9),
    msg
  )
})
