test_that("n_alloc: neyman allocation correctness", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15)
  )
  res <- n_alloc(frame, n = 600, alloc = "neyman")
  expect_s3_class(res, "svyplan_alloc")
  expect_equal(res$type, "alloc")
  expect_equal(res$method, "neyman")
  expect_true(!is.null(res$continuous$detail))
  expect_true(abs(sum(res$continuous$detail$.n) - 600) < 1)

  a_h <- frame$N * frame$sd
  expected_frac <- a_h / sum(a_h)
  actual_frac <- res$continuous$detail$.n / sum(res$continuous$detail$.n)
  expect_equal(actual_frac, expected_frac, tolerance = 0.02)
})

test_that("n_alloc: proportional allocation", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15)
  )
  res <- n_alloc(frame, n = 600, alloc = "proportional")
  expected_frac <- frame$N / sum(frame$N)
  actual_frac <- res$continuous$detail$.n / sum(res$continuous$detail$.n)
  expect_equal(actual_frac, expected_frac, tolerance = 0.02)
})

test_that("n_alloc: optimal allocation with cost", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    unit_cost = c(1, 4, 1)
  )
  res <- n_alloc(frame, n = 600, alloc = "optimal")
  a_h <- frame$N * frame$sd / sqrt(c(1, 4, 1))
  expected_frac <- a_h / sum(a_h)
  actual_frac <- res$continuous$detail$.n / sum(res$continuous$detail$.n)
  expect_equal(actual_frac, expected_frac, tolerance = 0.02)
  expect_true("unit_cost" %in% names(res$continuous$detail))
  expect_false("cost" %in% names(res$continuous$detail))
})

test_that("n_alloc: power allocation", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 80, 60)
  )
  res <- n_alloc(frame, n = 600, alloc = "power", alloc_q = 0.5)
  a_h <- frame$sd / abs(frame$mean) * (frame$N * abs(frame$mean))^0.5
  expected_frac <- a_h / sum(a_h)
  actual_frac <- res$continuous$detail$.n / sum(res$continuous$detail$.n)
  expect_equal(actual_frac, expected_frac, tolerance = 0.02)
})

test_that("n_alloc: ORIC rounding preserves sum", {
  frame <- data.frame(
    N = c(100, 200, 300, 400),
    sd = c(5, 10, 15, 8)
  )
  res <- n_alloc(frame, n = 50)
  n_int <- res$detail$.n
  expect_equal(sum(n_int), 50L)
  expect_true(all(n_int == floor(n_int)))
})

test_that("n_alloc: min_n_stratum floor respected", {
  frame <- data.frame(
    N = c(10000, 10, 10),
    sd = c(100, 1, 1)
  )
  res <- n_alloc(frame, n = 20, min_n_stratum = 5)
  expect_true(all(res$continuous$detail$.n >= 5 - 1e-6))
})

test_that("n_alloc: max_weight column constraint", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    max_weight = c(10, 10, 10)
  )
  res <- n_alloc(frame, n = 600)
  weights <- frame$N / res$continuous$detail$.n
  expect_true(all(weights <= 10 + 0.5))
})

test_that("n_alloc: take_all column", {
  frame <- data.frame(
    N = c(1000, 2000, 50),
    sd = c(10, 20, 15),
    take_all = c(FALSE, FALSE, TRUE)
  )
  res <- n_alloc(frame, n = 400)
  expect_equal(res$continuous$detail$.n[3], 50, tolerance = 1e-6)
})

test_that("n_alloc: tight take-all allocation preserves requested total", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(10, 100, 40),
    sd = c(100, 1, 5),
    take_all = c(FALSE, FALSE, TRUE)
  )
  res <- n_alloc(frame, n = 45, alloc = "neyman")

  expect_equal(sum(res$continuous$detail$.n), 45, tolerance = 1e-8)
  expect_equal(res$continuous$detail$.n[frame$take_all], 40, tolerance = 1e-8)
  expect_equal(sum(res$detail$.n), 45L)
})

test_that("n_alloc: cv target without domains", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60)
  )
  res <- n_alloc(frame, cv = 0.05)
  expect_true(res$continuous$cv <= 0.05 + 1e-3)
})

test_that("n_alloc: cv target requires mean", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15)
  )
  expect_error(n_alloc(frame, cv = 0.05), "mean")
})

test_that("n_alloc: budget mode", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    unit_cost = c(1, 2, 1.5)
  )
  res <- n_alloc(frame, budget = 500)
  expect_s3_class(res, "svyplan_alloc")
  total_cost <- sum(res$continuous$detail$.n * frame$unit_cost)
  expect_true(abs(total_cost - 500) < 1)
})

test_that("n_alloc: explicit domains parameter", {
  frame <- data.frame(
    region = c("N", "N", "S", "S"),
    N = c(1000, 2000, 1500, 500),
    sd = c(10, 20, 15, 8),
    mean = c(50, 70, 60, 45)
  )
  res <- n_alloc(frame, domains = "region", cv = 0.05)
  expect_false(is.null(res$continuous$domains))
  expect_equal(nrow(res$continuous$domains), 2L)
  expect_true(all(res$continuous$domains$.cv <= 0.05 + 1e-3))
})

test_that("n_alloc: domain n target", {
  frame <- data.frame(
    region = c("N", "N", "S", "S"),
    N = c(1000, 2000, 1500, 500),
    sd = c(10, 20, 15, 8),
    mean = c(50, 70, 60, 45)
  )
  res <- n_alloc(frame, domains = "region", n = 500)
  expect_false(is.null(res$continuous$domains))
})

test_that("n_alloc: detail columns", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15)
  )
  res <- n_alloc(frame, n = 600)
  expect_true(all(
    c("stratum", "N", "sd", ".n", ".weight") %in% names(res$continuous$detail)
  ))
  expect_true(all(
    c("stratum", "N", "sd", ".n", ".weight") %in% names(res$detail)
  ))
})

test_that("n_alloc: se/moe/cv stored on object", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60)
  )
  res <- n_alloc(frame, n = 600)
  expect_true(!is.na(res$continuous$se))
  expect_true(!is.na(res$continuous$moe))
  expect_true(!is.na(res$continuous$cv))
})

test_that("n_alloc: print output", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60)
  )
  res <- n_alloc(frame, n = 600)
  out <- capture.output(print(res))
  expect_identical(out[1L], "Stratified allocation (optimal, 3 strata)")
})

test_that("n_alloc: format output", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15)
  )
  res <- n_alloc(frame, n = 600)
  fmt <- format(res)
  expect_true(grepl("alloc", fmt))
})

test_that("n_alloc: as.integer returns total n", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15)
  )
  res <- n_alloc(frame, n = 600)
  expect_equal(as.integer(res), as.integer(ceiling(res$continuous$n)))
})

test_that("n_alloc: validation errors", {
  expect_error(n_alloc(data.frame(N = 1:3), n = 10), "sd.*var")
  expect_error(
    n_alloc(data.frame(N = -1, sd = 1), n = 10),
    "positive"
  )
  expect_error(
    n_alloc(data.frame(N = 100, sd = -1), n = 10),
    "non-negative"
  )
  expect_error(
    n_alloc(data.frame(N = c(10, 20), sd = c(1, 2)), n = 5, cv = 0.1),
    "exactly one"
  )
  expect_error(
    n_alloc(data.frame(N = c(10, 20), sd = c(1, 2))),
    "exactly one"
  )
  expect_error(
    n_alloc(data.frame(N = c(10, 20), sd = c(1, 2)), n = 100),
    "maximum feasible"
  )
})

test_that("n_alloc: conflicting frame columns are an error", {
  f_both_sv <- data.frame(N = c(100, 200), sd = c(1, 2), var = c(1, 4))
  expect_error(n_alloc(f_both_sv, n = 50), "not both")
  f_both_mp <- data.frame(
    N = c(100, 200),
    sd = c(1, 2),
    mean = c(10, 20),
    p = c(0.1, 0.2)
  )
  expect_error(n_alloc(f_both_mp, cv = 0.05), "not both")
})

test_that("n_alloc: p must be in [0, 1]", {
  expect_error(
    n_alloc(
      data.frame(N = c(100, 200), sd = c(1, 2), p = c(0.3, 1.5)),
      cv = 0.05
    ),
    "\\[0, 1\\]"
  )
  expect_error(
    n_alloc(
      data.frame(N = c(100, 200), sd = c(1, 2), p = c(-0.1, 0.5)),
      cv = 0.05
    ),
    "\\[0, 1\\]"
  )
})

test_that("n_alloc: duplicate stratum labels are an error", {
  expect_error(
    n_alloc(
      data.frame(
        stratum = c("A", "A", "B"),
        N = c(100, 200, 300),
        sd = c(1, 2, 3)
      ),
      n = 50
    ),
    "duplicate stratum"
  )
})

test_that("n_alloc: a duplicate stratum within a domain is an error", {
  expect_error(
    n_alloc(
      data.frame(
        region = c("N", "N", "S"),
        stratum = c("U", "U", "U"),
        N = c(100, 200, 300),
        sd = c(1, 2, 3),
        mean = c(50, 60, 55)
      ),
      domains = "region",
      cv = 0.05
    ),
    "duplicate stratum.*domain"
  )
})

test_that("n_alloc: same stratum label across domains is allowed", {
  frame <- data.frame(
    region = c("N", "S"),
    stratum = c("Urban", "Urban"),
    N = c(1000, 2000),
    sd = c(10, 20),
    mean = c(50, 60)
  )
  res <- n_alloc(frame, domains = "region", cv = 0.05)
  expect_s3_class(res, "svyplan_alloc")
})

test_that("n_alloc: max_weight < 1 is an error", {
  expect_error(
    n_alloc(
      data.frame(N = c(100, 200), sd = c(1, 2), max_weight = c(0.5, 10)),
      n = 50
    ),
    ">= 1"
  )
})

test_that("n_alloc: all-zero sd warns", {
  expect_warning(
    n_alloc(data.frame(N = c(100, 200), sd = c(0, 0)), n = 50),
    "no variability"
  )
})

test_that("n_alloc: all-zero mean warns about Inf CV", {
  expect_warning(
    n_alloc(
      data.frame(N = c(100, 200), sd = c(1, 2), mean = c(0, 0)),
      n = 50
    ),
    "CV will be Inf"
  )
})

test_that("n_alloc: single stratum", {
  frame <- data.frame(N = 1000, sd = 10)
  res <- n_alloc(frame, n = 100)
  expect_true(abs(res$continuous$detail$.n - 100) < 1)
})

test_that("n_alloc: all take_all", {
  frame <- data.frame(
    N = c(50, 30),
    sd = c(10, 5),
    take_all = c(TRUE, TRUE)
  )
  res <- n_alloc(frame, n = 80)
  expect_equal(res$continuous$detail$.n[1], 50, tolerance = 1e-6)
  expect_equal(res$continuous$detail$.n[2], 30, tolerance = 1e-6)
})

test_that("n_alloc: infeasible n (too small)", {
  frame <- data.frame(
    N = c(100, 200, 300),
    sd = c(10, 20, 15)
  )
  expect_error(n_alloc(frame, n = 0.5), "minimum feasible")
})

test_that("n_alloc: domain print output", {
  frame <- data.frame(
    region = c("N", "N", "S", "S"),
    N = c(1000, 2000, 1500, 500),
    sd = c(10, 20, 15, 8),
    mean = c(50, 70, 60, 45)
  )
  res <- n_alloc(frame, domains = "region", cv = 0.05)
  out <- capture.output(print(res))
  expect_true(any(grepl("Domains", out)))
})

test_that("n_alloc: resp_rate and deff params stored", {
  frame <- data.frame(
    N = c(1000, 2000),
    sd = c(10, 20)
  )
  res <- n_alloc(frame, n = 300, resp_rate = 0.8, deff = 1.5)
  expect_equal(res$params$resp_rate, 0.8)
  expect_equal(res$params$deff, 1.5)
})

test_that("n_alloc: unit_cost column in data", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    unit_cost = c(1, 4, 1)
  )
  res <- n_alloc(frame, n = 600, alloc = "optimal")
  expect_equal(res$method, "optimal")
  expect_equal(res$detail$unit_cost, frame$unit_cost)
})

test_that("n_alloc: a 'cost' frame column is an error that names 'unit_cost'", {
  frame <- data.frame(
    N = c(1000, 2000),
    sd = c(10, 20),
    cost = c(1, 2)
  )
  expect_error(
    n_alloc(frame, n = 300),
    "per-stratum cost column is .unit_cost."
  )
})

test_that("n_alloc: cv domain convergence", {
  frame <- data.frame(
    region = c("A", "A", "B", "B", "B"),
    N = c(1000, 500, 2000, 1500, 800),
    sd = c(10, 20, 15, 8, 12),
    mean = c(50, 70, 60, 45, 55)
  )
  res <- n_alloc(frame, domains = "region", cv = 0.04)
  expect_true(all(res$continuous$domains$.cv <= 0.04 + 1e-3))
})

test_that("n_alloc: var column alternative to sd", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    var = c(100, 400, 225),
    mean = c(50, 70, 60)
  )
  res <- n_alloc(frame, n = 600)
  expect_s3_class(res, "svyplan_alloc")
})

test_that("n_alloc: p column alternative to mean", {
  frame <- data.frame(
    N = c(1000, 2000),
    sd = c(0.49, 0.48),
    p = c(0.3, 0.5)
  )
  res <- n_alloc(frame, cv = 0.10)
  expect_true(!is.na(res$continuous$cv))
})

test_that("prec_alloc: basic usage", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60)
  )
  res <- prec_alloc(frame = frame, n = c(100, 200, 300))
  expect_s3_class(res, "svyplan_prec")
  expect_equal(res$type, "alloc")
  expect_true(!is.na(res$se))
  expect_true(!is.na(res$cv))
  expect_identical(names(formals(prec_alloc))[1L], "frame")
  expect_identical(names(formals(prec_alloc.default))[1L], "frame")
  expect_identical(names(formals(prec_alloc.svyplan_alloc))[1L], "frame")
})

test_that("prec_alloc: round-trip from n_alloc", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60)
  )
  res_n <- n_alloc(frame, n = 600)
  res_p <- prec_alloc(res_n)
  expect_s3_class(res_p, "svyplan_prec")
  expect_equal(res_p$cv, res_n$continuous$cv, tolerance = 1e-4)
})

test_that("prec_alloc: validation", {
  frame <- data.frame(
    N = c(1000, 2000),
    sd = c(10, 20)
  )
  expect_error(prec_alloc(frame, n = c(100)), "length")
  expect_error(prec_alloc(frame, n = c(-1, 100)), "positive")
})

test_that("n_alloc: predict grid", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60)
  )
  res <- n_alloc(frame, n = 600)
  grid <- predict(res, data.frame(deff = c(1, 1.5, 2)))
  expect_equal(nrow(grid), 3L)
  expect_true(".n" %in% names(grid))
})

test_that("n_alloc: predict with resp_rate", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60)
  )
  res <- n_alloc(frame, n = 600)
  grid <- predict(res, data.frame(resp_rate = c(0.8, 0.9, 1.0)))
  expect_equal(nrow(grid), 3L)
})

test_that("n_alloc: predict returns cost column", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60),
    unit_cost = c(1, 2, 1.5)
  )
  res <- n_alloc(frame, n = 600)
  grid <- predict(res, data.frame(deff = c(1, 1.5)))
  expect_true(".cost" %in% names(grid))
})

test_that("n_alloc: several mode switches in predict are an error", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60)
  )
  res <- n_alloc(frame, n = 600)
  expect_error(
    predict(res, data.frame(n = 500, cv = 0.05)),
    "one of the three at a time"
  )
})

test_that("n_alloc: predict switches from n to cv mode", {
  frame <- data.frame(
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 15),
    mean = c(50, 70, 60)
  )
  res <- n_alloc(frame, n = 600)
  grid <- predict(res, data.frame(cv = c(0.05, 0.10)))
  expect_equal(nrow(grid), 2L)
  expect_true(grid$.n[1] > grid$.n[2])
})

test_that("n_alloc: domains must be character", {
  frame <- data.frame(N = 100, sd = 10, region = "A")
  expect_error(n_alloc(frame, domains = 1, n = 50), "character")
})

test_that("n_alloc: domains columns must exist in frame", {
  frame <- data.frame(N = 100, sd = 10)
  expect_error(n_alloc(frame, domains = "region", n = 50), "not found")
})

test_that("n_alloc: extra columns ignored when domains is NULL", {
  frame <- data.frame(
    region = c("N", "S"),
    N = c(1000, 2000),
    sd = c(10, 15),
    mean = c(50, 60)
  )
  res <- n_alloc(frame, n = 100)
  expect_null(res$domains)
})

test_that("cluster mode matches n_cluster closed forms for one stratum", {
  fr <- data.frame(
    stratum = "A",
    N = 1e9,
    sd = 0.458,
    mean = 0.3,
    icc_1 = 0.05,
    cost_1 = 500,
    cost_2 = 50
  )
  res <- n_alloc(fr, cv = 0.05)
  nc <- n_cluster(
    cv = 0.05,
    icc = 0.05,
    unit_relvar = (0.458 / 0.3)^2,
    stage_cost = c(500, 50)
  )
  expect_equal(
    res$continuous$detail$.take_2,
    nc$continuous$n[["stage_2"]],
    tolerance = 1e-6
  )
  expect_equal(
    res$continuous$detail$.n_1,
    nc$continuous$n[["stage_1"]],
    tolerance = 1e-4
  )
  expect_equal(res$continuous$n, nc$continuous$total_n, tolerance = 1e-4)

  resb <- n_alloc(fr, budget = 100000)
  ncb <- n_cluster(
    budget = 100000,
    icc = 0.05,
    unit_relvar = (0.458 / 0.3)^2,
    stage_cost = c(500, 50)
  )
  expect_equal(resb$continuous$cv, ncb$continuous$cv, tolerance = 1e-4)
})

test_that("cluster mode aggregate CV matches the hand formula", {
  fr <- data.frame(
    stratum = c("Urban", "Rural"),
    N = c(50000, 150000),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    cost_1 = c(300, 600),
    cost_2 = c(40, 60)
  )
  res <- n_alloc(fr, cv = 0.05)
  d <- res$continuous$detail
  W <- fr$N / sum(fr$N)
  S_eff <- fr$sd * sqrt(1 + fr$icc_1 * (d$.take_2 - 1))
  V <- sum(W^2 * S_eff^2 * (1 - d$.n_eff / fr$N) / d$.n_eff)
  expect_equal(sqrt(V) / sum(W * fr$mean), 0.05, tolerance = 1e-8)
  expect_equal(res$continuous$cv, 0.05, tolerance = 1e-8)
  expect_true(all(c(".take_2", ".n_1") %in% names(d)))
  expect_true(all(c(".take_2", ".n_1") %in% names(res$detail)))
  expect_equal(d$sd, fr$sd)
})

test_that("cluster mode respects a fixed take_2 column", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(4e4, 6e4),
    sd = c(10, 14),
    mean = c(50, 60),
    icc_1 = c(0.05, 0.05),
    take_2 = c(20, 10)
  )
  res <- n_alloc(fr, cv = 0.02)
  expect_equal(res$continuous$detail$.take_2, c(20, 10))

  fr$take_2 <- c(20, NA)
  fr$cost_1 <- c(300, 300)
  fr$cost_2 <- c(30, 30)
  res2 <- n_alloc(fr, cv = 0.02)
  expect_equal(res2$continuous$detail$.take_2[1], 20)
  expect_equal(
    res2$continuous$detail$.take_2[2],
    sqrt(300 / 30 * 0.95 / 0.05),
    tolerance = 1e-8
  )
})

test_that("cluster mode works with constraints and n mode", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(2e4, 3e4, 5e4),
    sd = c(8, 12, 10),
    mean = c(40, 55, 48),
    icc_1 = rep(0.05, 3),
    take_2 = rep(12, 3),
    take_all = c(FALSE, FALSE, FALSE)
  )
  res <- n_alloc(fr, n = 3000, min_n_stratum = 500)
  expect_equal(sum(res$continuous$detail$.n), 3000, tolerance = 1e-6)
  expect_true(all(res$continuous$detail$.n >= 500 - 1e-8))
  expect_equal(res$continuous$detail$.n_1, res$continuous$detail$.n / 12)
})

test_that("cluster mode round-trips through prec_alloc", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(5e4, 1.5e5),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    cost_1 = c(300, 600),
    cost_2 = c(40, 60)
  )
  res <- n_alloc(fr, cv = 0.05)
  prec <- prec_alloc(res, solution = "continuous")
  expect_equal(prec$cv, res$continuous$cv, tolerance = 1e-8)
  back <- n_alloc(prec)
  expect_equal(
    back$continuous$detail$.n,
    res$continuous$detail$.n,
    tolerance = 1e-6
  )
})

test_that("cluster mode validates its columns", {
  fr <- data.frame(stratum = "A", N = 1e4, sd = 10, mean = 50, icc_1 = 0.05)
  expect_error(n_alloc(fr, cv = 0.02), "'cost_1', 'cost_2' are required")
  fr$cost_1 <- 300
  expect_error(n_alloc(fr, cv = 0.02), "supplied together")
  fr$cost_2 <- 30
  fr$unit_cost <- 5
  expect_error(n_alloc(fr, cv = 0.02), "instead of 'unit_cost'")
  fr$unit_cost <- NULL
  expect_error(n_alloc(fr, cv = 0.02, unit_cost = 5), "instead of 'unit_cost'")
  fr$icc_1 <- 1.5
  expect_error(n_alloc(fr, cv = 0.02), "icc")
  fr$icc_1 <- 0.05
  fr$take_2 <- 0.5
  expect_error(n_alloc(fr, cv = 0.02), "take_2")
})

test_that("cluster mode var_ratio_1 requires an exact column name", {
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(5000, 8000),
    sd = c(10, 12),
    mean = c(50, 60),
    icc_1 = c(0.05, 0.05),
    take_2 = c(12, 12)
  )
  base <- n_alloc(fr, n = 600)
  fr$var_ratio_psu_backup <- c(2, 9)
  same <- n_alloc(fr, n = 600)
  expect_equal(same$continuous$detail$.n, base$continuous$detail$.n)

  fr$var_ratio_psu_backup <- NULL
  fr$var_ratio_1 <- c(2, 9)
  with_k <- n_alloc(fr, n = 600)
  expect_false(isTRUE(all.equal(with_k$continuous$cv, base$continuous$cv)))
  S_eff <- fr$sd * sqrt(fr$var_ratio_1 * (1 + fr$icc_1 * (fr$take_2 - 1)))
  d <- with_k$continuous$detail
  W <- fr$N / sum(fr$N)
  V <- sum(W^2 * S_eff^2 * (1 - d$.n_eff / fr$N) / d$.n_eff)
  expect_equal(
    with_k$continuous$cv,
    sqrt(V) / sum(W * fr$mean),
    tolerance = 1e-8
  )
})

test_that("cluster mode budget solve requires stage costs", {
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(5000, 8000),
    sd = c(10, 12),
    mean = c(50, 60),
    icc_1 = c(0.05, 0.05),
    take_2 = c(12, 12)
  )
  expect_error(
    n_alloc(fr, budget = 10000),
    "requires stage cost columns 'cost_1', 'cost_2'"
  )
  fr$cost_1 <- 300
  fr$cost_2 <- 30
  expect_silent(n_alloc(fr, budget = 100000))
})

test_that("cluster columns without icc_1 are an error", {
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(5000, 8000),
    sd = c(10, 12),
    cost_1 = c(300, 300),
    cost_2 = c(30, 30)
  )
  expect_error(n_alloc(fr, n = 500), "require an 'icc_1' column")
  fr2 <- data.frame(
    stratum = c("a", "b"),
    N = c(5000, 8000),
    sd = c(10, 12),
    var_ratio_1 = c(1, 2)
  )
  expect_error(n_alloc(fr2, n = 500), "require an 'icc_1' column")
})

test_that("cluster mode guards take_2 against the stratum population", {
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(300, 8000),
    sd = c(10, 12),
    mean = c(50, 60),
    icc_1 = c(0.05, 0.05),
    take_2 = c(500, 12)
  )
  expect_error(n_alloc(fr, n = 200), "exceeds the stratum population")

  fr$take_2 <- c(NA, 12)
  fr$icc_1 <- c(1e-6, 0.05)
  fr$cost_1 <- c(30000, 300)
  fr$cost_2 <- c(3, 30)
  # the frame also drives one stratum to a single PSU, which warns in its
  # own right, so both conditions are caught here
  expect_warning(
    expect_warning(res <- n_alloc(fr, n = 200), "clamped to 'N'"),
    "single PSU"
  )
  expect_equal(res$continuous$detail$.take_2[1], 300)
})

test_that("budget-mode integer allocation stays within budget", {
  fr <- data.frame(
    N = rep(100, 3),
    sd = c(1, 5, 10),
    mean = rep(5, 3),
    unit_cost = c(1, 10, 100)
  )
  x <- n_alloc(fr, budget = 180, alloc = "optimal")
  expect_lte(sum(x$detail$.n * fr$unit_cost), 180)
  expect_equal(
    sum(x$continuous$detail$.n * fr$unit_cost),
    180,
    tolerance = 1e-6
  )
})

test_that("cv-mode integer allocation meets the cv target", {
  fr <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  x <- n_alloc(fr, cv = 0.02)
  d <- x$detail
  W <- d$N / sum(d$N)
  v_int <- sum(W^2 * d$sd^2 * (1 - d$.n / d$N) / d$.n)
  cv_int <- sqrt(v_int) / sum(W * d$mean)
  expect_lte(cv_int, 0.02 + 1e-10)
})

test_that("missing domain values are an error", {
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(5000, 8000),
    sd = c(10, 12),
    region = c("N", NA)
  )
  expect_error(
    n_alloc(fr, n = 500, domains = "region"),
    "must not contain missing values"
  )
})

test_that("domain values containing the separator do not collide", {
  fr <- data.frame(
    stratum = c("s1", "s2"),
    N = c(5000, 8000),
    sd = c(10, 12),
    d1 = c("a:b", "a"),
    d2 = c("c", "b:c")
  )
  x <- n_alloc(fr, n = 500, domains = c("d1", "d2"))
  expect_equal(nrow(x$continuous$domains), 2L)
})

test_that("fractional lower bounds are integerized before feasibility", {
  fr <- data.frame(N = 100, sd = 1, mean = 1, unit_cost = 1)
  expect_error(
    n_alloc(fr, budget = 1.7, min_n_stratum = 1.5),
    "integer lower bounds"
  )
  x <- n_alloc(fr, budget = 3, min_n_stratum = 1.5)
  expect_gte(min(x$detail$.n), 2)
  expect_lte(sum(x$detail$.n * fr$unit_cost), 3)
})

test_that("fixed-total rounding respects integer bounds or errors", {
  fr <- data.frame(N = c(100, 100), sd = c(1, 1), mean = c(1, 1))
  expect_error(n_alloc(fr, n = 3, min_n_stratum = 1.5), "no integer allocation")
  x <- n_alloc(fr, n = 4, min_n_stratum = 1.5)
  expect_equal(x$detail$.n, c(2L, 2L))
  expect_equal(sum(x$detail$.n), 4L)
})

test_that("operational element metrics match the integer allocation", {
  fr <- data.frame(
    N = rep(100, 3),
    sd = c(1, 5, 10),
    mean = rep(5, 3),
    unit_cost = c(1, 10, 100)
  )
  x <- n_alloc(fr, budget = 180, alloc = "optimal")
  op <- x
  d <- x$detail
  expect_equal(op$n, sum(d$.n))
  expect_equal(op$cost, sum(d$.n * fr$unit_cost))
  expect_lte(op$cost, 180)
  W <- d$N / sum(d$N)
  cv_chk <- sqrt(sum(W^2 * d$sd^2 * (1 - d$.n / d$N) / d$.n)) /
    sum(W * d$mean)
  expect_equal(op$cv, cv_chk, tolerance = 1e-10)
  expect_identical(as.integer(x), as.integer(op$n))
})

test_that("cluster-mode operational design uses whole PSUs within budget", {
  fr <- data.frame(
    N = 1000,
    sd = 10,
    mean = 50,
    icc_1 = 0.05,
    cost_1 = 500,
    cost_2 = 50
  )
  # a budget this small buys one PSU, which warns
  expect_warning(x <- n_alloc(fr, budget = 1200), "single PSU")
  d <- x$detail
  op <- x
  expect_true(all(d$.n_1 == round(d$.n_1)))
  expect_true(all(d$.take_2 == round(d$.take_2)))
  expect_equal(d$.n, d$.n_1 * d$.take_2)
  expect_equal(op$cost, sum(d$.n_1 * (fr$cost_1 + fr$cost_2 * d$.take_2)))
  expect_lte(op$cost, 1200)
  expect_error(n_alloc(fr, budget = 500), "cannot fund one whole PSU")
})

test_that("cluster-mode operational cv design meets the target", {
  fr <- data.frame(
    stratum = c("U", "R"),
    N = c(50000, 150000),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    cost_1 = c(300, 600),
    cost_2 = c(40, 60)
  )
  x <- n_alloc(fr, cv = 0.05)
  op <- x
  expect_lte(op$cv, 0.05 + 1e-10)
  d <- x$detail
  expect_equal(d$.n, d$.n_1 * d$.take_2)
})

test_that("cluster operational designs enforce lower and take-all bounds", {
  constrained <- data.frame(
    N = 80,
    sd = 1,
    mean = 1,
    icc_1 = 0.1,
    take_2 = 7,
    cost_1 = 500,
    cost_2 = 50
  )
  expect_error(
    n_alloc(constrained, budget = 2200, min_n_stratum = 17),
    "cannot fund.*lower bounds"
  )

  # take_all claimed an ultimate-unit census with a within-PSU take of 2 still
  # in force, and reported cv = 0 for it. Taking every PSU is not a census.
  census <- data.frame(
    N = 5,
    sd = 1,
    mean = 1,
    icc_1 = 0.05,
    take_2 = 2,
    take_all = TRUE
  )
  expect_error(n_alloc(census, n = 5), "does not imply an ultimate-unit census")
})

test_that("cluster n-mode comes as close to the total as whole takes allow", {
  fr <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(61, 83, 97),
    sd = c(1, 2, 3),
    mean = c(4, 5, 6),
    icc_1 = c(0.03, 0.08, 0.12),
    cost_1 = 500,
    cost_2 = 50
  )
  expect_warning(x <- n_alloc(fr, n = 73, min_n_stratum = 8), "single PSU")
  d <- x$detail

  gap <- abs(73 - sum(d$.n))
  up <- d$.n + d$.take_2 <= floor(d$.upper + 1e-9)
  down <- d$.n - d$.take_2 >= ceiling(d$.lower - 1e-9)
  expect_true(all(abs(73 - sum(d$.n) - d$.take_2[up]) >= gap))
  expect_true(all(abs(73 - sum(d$.n) + d$.take_2[down]) >= gap))
  expect_equal(d$.n, d$.n_1 * d$.take_2)
  expect_true(all(d$.n >= ceiling(d$.lower - 1e-9)))
  expect_true(all(d$.n <= floor(d$.upper + 1e-9)))
})

test_that("cluster n-mode keeps a fixed take fixed and moves the total instead", {
  fr <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(61, 83, 97),
    sd = c(1, 2, 3),
    mean = c(4, 5, 6),
    icc_1 = c(0.03, 0.08, 0.12),
    take_2 = c(7, 9, 11)
  )
  x <- n_alloc(fr, n = 73, min_n_stratum = 8)
  d <- x$detail

  # the take is what was asked for, in every stratum
  expect_equal(d$.take_2, c(7L, 9L, 11L))
  expect_equal(d$.n, d$.n_1 * d$.take_2)
  expect_true(all(d$.n >= ceiling(d$.lower - 1e-9)))
  expect_true(all(d$.n <= floor(d$.upper + 1e-9)))
  # the total is the price of that, and it stays close
  expect_lt(abs(sum(d$.n) - 73L), 0.1 * 73)
})

test_that("a fixed take survives a stratum total with no useful divisor", {
  # 601 is prime: factoring it would hand the fixed take of 10 the nearest
  # divisor, which is 1, and field 601 clusters of one element each
  fr <- data.frame(
    stratum = "a",
    N = 4000,
    sd = 10,
    mean = 50,
    icc_1 = 0.05,
    take_2 = 10,
    cost_1 = 500,
    cost_2 = 50
  )
  x <- n_alloc(fr, n = 601)

  expect_equal(x$detail$.take_2, 10L)
  expect_equal(x$detail$.n_1, 60L)
  expect_equal(x$detail$.n, 600L)
})

test_that("randomized operational invariants hold", {
  set.seed(2026)
  for (r in seq_len(20)) {
    H <- sample(2:4, 1)
    fr <- data.frame(
      N = sample(500:5000, H),
      sd = runif(H, 1, 20),
      mean = runif(H, 20, 80),
      unit_cost = sample(1:50, H)
    )
    budget <- sum(fr$unit_cost) * runif(1, 3, 30)
    x <- try(n_alloc(fr, budget = budget), silent = TRUE)
    if (!inherits(x, "try-error")) {
      expect_lte(x$cost, budget + 1e-8)
    }
    target <- runif(1, 0.01, 0.08)
    y <- try(n_alloc(fr, cv = target), silent = TRUE)
    if (!inherits(y, "try-error")) {
      expect_lte(y$cv, target + 1e-10)
      expect_true(all(y$detail$.n >= 1))
      expect_true(all(y$detail$.n <= fr$N))
    }
  }
})

test_that("randomized clustered operational invariants hold", {
  set.seed(713)
  for (r in seq_len(20)) {
    H <- sample(1:4, 1)
    fr <- data.frame(
      stratum = letters[seq_len(H)],
      N = sample(30:500, H),
      sd = runif(H, 0.2, 3),
      mean = runif(H, 2, 10),
      icc_1 = runif(H, 0.01, 0.25),
      take_2 = sample(2:12, H, replace = TRUE),
      cost_1 = runif(H, 100, 600),
      cost_2 = runif(H, 5, 60)
    )
    min_n_stratum <- sample(1:min(15, min(fr$N)), 1)
    min_cost <- sum(
      ceiling(min_n_stratum / fr$take_2) *
        (fr$cost_1 + fr$cost_2 * fr$take_2)
    )
    budget <- min_cost * runif(1, 1, 3)
    # random budgets leave some strata on a single PSU, which warns; the
    # bounds and cost are what this property is about
    x <- suppressWarnings(
      try(
        n_alloc(fr, budget = budget, min_n_stratum = min_n_stratum),
        silent = TRUE
      )
    )
    if (!inherits(x, "try-error")) {
      d <- x$detail
      expect_true(all(d$.n >= ceiling(d$.lower - 1e-9)))
      expect_true(all(d$.n <= floor(d$.upper + 1e-9)))
      expect_equal(d$.n, d$.n_1 * d$.take_2)
      expect_lte(x$cost, budget + 1e-8)
    }
  }
})

test_that("precision assessment reports when issued counts miss a stratum floor", {
  frame <- data.frame(
    stratum = c("A", "B", "C"),
    region = c("N", "N", "S"),
    N = c(1000, 1800, 1200)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("cov", "inc"), each = 3),
    p = c(0.5, 0.4, 0.6, NA, NA, NA),
    mean = c(NA, NA, NA, 50, 55, 60),
    sd = c(NA, NA, NA, 10, 12, 15)
  )
  targets <- data.frame(
    name = c("cov", "inc"),
    domain = c(".overall", "region"),
    level = c(NA, "N"),
    cv = c(0.06, NA),
    moe = c(NA, 3)
  )
  adopted <- c(90, 150, 120)

  direct <- prec_alloc_joint(
    frame,
    n = adopted,
    measures = measures,
    targets = targets,
    min_n_stratum = 100
  )
  fitted <- prec_alloc_joint(
    n_alloc_joint(
      frame,
      measures = measures,
      targets = targets,
      min_n_stratum = 100
    ),
    n = adopted
  )
  expect_equal(direct$bounds, fitted$bounds)
  expect_equal(direct$bounds$.lower, rep(100, 3))
  expect_true(direct$bounds$.lower_violation[1L])
  expect_false(direct$bounds$.pass[1L])

  # Without the floor the same allocation clears its bounds.
  loose <- prec_alloc_joint(
    frame,
    n = adopted,
    measures = measures,
    targets = targets
  )
  expect_true(all(loose$bounds$.pass))

  classic <- prec_alloc(
    data.frame(N = c(100, 200), sd = c(1, 2)),
    n = c(10, 20),
    min_n_stratum = 15
  )
  expect_identical(classic$detail$.within_bounds, c(FALSE, TRUE))
})

test_that("stratum means that cancel give an undefined CV, not a huge one", {
  # sum(W * mean) lands on rounding noise rather than on zero here, and how
  # much noise depends on the platform's accumulator, so the aggregate mean
  # is compared against the scale of its own terms
  f <- data.frame(N = c(1000, 1000), sd = c(2, 2), mean = c(0.1, -0.1))
  expect_identical(n_alloc(f, n = 200)$continuous$cv, Inf)
  expect_identical(
    n_alloc(transform(f, mean = c(1 / 3, -1 / 3)), n = 200)$continuous$cv,
    Inf
  )
  expect_true(is.finite(
    n_alloc(transform(f, mean = c(5, 5)), n = 200)$continuous$cv
  ))
})

test_that("the aggregate CV does not depend on the outcome's unit", {
  f <- data.frame(N = c(1000, 2000), sd = c(2, 3), mean = c(10, 12))
  ref <- n_alloc(f, n = 200)$continuous$cv
  for (scale in c(1e-6, 1e-12, 1e-20)) {
    rescaled <- transform(f, sd = sd * scale, mean = mean * scale)
    expect_equal(n_alloc(rescaled, n = 200)$continuous$cv, ref)
  }
})

## Stratum and domain precision on allocation objects

test_that("stratum precision matches a direct stratified-SRS computation", {
  f <- data.frame(
    stratum = letters[1:4],
    N = c(800, 1200, 1500, 300),
    sd = c(3, 4, 5, 2),
    mean = c(5, 7.5, 8, 3)
  )
  n <- c(100, 150, 200, 60)
  d <- prec_alloc(f, n = n)$detail

  # se of the stratum's own mean, S_h sqrt((1 - n_h/N_h) / n_h)
  expect_equal(d$.se, f$sd * sqrt((1 - n / f$N) / n))
  expect_equal(d$.moe, qnorm(0.975) * d$.se)
  expect_equal(d$.cv, d$.se / f$mean)
})

test_that("the variance share is a partition of the aggregate variance", {
  f <- data.frame(
    N = c(800, 1200, 1500, 300),
    sd = c(3, 4, 5, 2),
    mean = c(5, 7.5, 8, 3)
  )
  p <- prec_alloc(f, n = c(100, 150, 200, 60))
  W <- f$N / sum(f$N)
  expect_equal(sum(p$detail$.share), 1)
  expect_equal(sum(W^2 * p$detail$.se^2), p$se^2)
  expect_equal(p$detail$.share, W^2 * p$detail$.se^2 / p$se^2)
})

test_that("the variance share of a census is undefined, not zero", {
  # .share is term/V. A census drives V to exactly 0, so no stratum holds a
  # share of it. NA is the answer here, and 0 would be a false partition.
  f <- data.frame(N = c(800, 1200), sd = c(3, 4), mean = c(5, 7.5))
  p <- prec_alloc(f, n = f$N)

  expect_equal(p$se, 0)
  expect_true(all(is.na(p$detail$.share)))
  expect_false(any(p$detail$.share %in% 0))
})

test_that("prec_alloc reports the same domain table n_alloc does", {
  f <- data.frame(
    N = c(800, 1200, 1500, 300),
    sd = c(3, 4, 5, 2),
    mean = c(5, 7.5, 8, 3),
    dom = c("N", "N", "S", "S")
  )
  fit <- n_alloc(f, cv = 0.05, domains = "dom")
  assessed <- prec_alloc(f, n = fit$continuous$detail$.n, domains = "dom")
  planned <- fit$continuous$domains
  expect_equal(planned$.target, c(0.05, 0.05))
  expect_equal(assessed$domains, planned[names(planned) != ".target"])
  expect_equal(assessed$cv, fit$continuous$cv)
})

test_that("stratum CV is absent when the frame has no mean", {
  d <- prec_alloc(
    data.frame(N = c(800, 1200), sd = c(3, 4)),
    n = c(100, 150)
  )$detail
  expect_true(all(is.na(d$.cv)))
  expect_true(all(is.finite(d$.se)))
})

test_that("a take-all stratum with no variability contributes no variance", {
  f <- data.frame(
    N = c(500, 1000),
    sd = c(0, 4),
    mean = c(2, 7),
    take_all = c(TRUE, FALSE)
  )
  d <- n_alloc(f, n = 700)$continuous$detail
  expect_identical(d$.se[1], 0)
  expect_identical(d$.share[1], 0)
  expect_identical(d$.share[2], 1)
})

## Per-stratum deff and resp_rate

test_that("the four allocation rules include their response and deff factors", {
  f <- data.frame(
    N = c(800, 1200, 1500, 300),
    sd = sqrt(c(9, 16, 25, 4)),
    unit_cost = c(1, 2, 4, 1.5),
    mean = c(5, 7, 8, 3)
  )
  d <- c(1.5, 1.2, 2, 1)
  r <- c(0.9, 0.8, 0.85, 1)
  adj <- sqrt(d / r)
  n <- 600
  prop_to <- function(a) n * a / sum(a)

  expect_equal(
    n_alloc(
      f,
      n = n,
      alloc = "neyman",
      deff = d,
      resp_rate = r
    )$continuous$detail$.n,
    prop_to(f$N * f$sd * adj)
  )
  expect_equal(
    n_alloc(
      f,
      n = n,
      alloc = "optimal",
      deff = d,
      resp_rate = r
    )$continuous$detail$.n,
    prop_to(f$N * f$sd * adj / sqrt(f$unit_cost))
  )
  expect_equal(
    n_alloc(
      f,
      n = n,
      alloc = "power",
      alloc_q = 0.5,
      deff = d,
      resp_rate = r
    )$continuous$detail$.n,
    prop_to(f$sd / abs(f$mean) * (f$N * abs(f$mean))^0.5 * adj)
  )
  # proportional is a count rule: 1 / r, and no deff
  expect_equal(
    n_alloc(
      f,
      n = n,
      alloc = "proportional",
      deff = d,
      resp_rate = r
    )$continuous$detail$.n,
    prop_to(f$N / r)
  )
})


test_that("the allocation rules use the eligible count of each stratum", {
  f <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55),
    unit_cost = c(1, 4, 1)
  )
  r <- c(0.7, 0.8, 0.9)
  el <- c(0.6, 0.9, 1)
  epu <- c(1, 2, 1.5)
  d <- c(1.2, 1, 1.5)
  e <- el * epu
  lambda <- r * e
  n <- 600
  prop_to <- function(a) n * a / sum(a)
  fit <- function(alloc, ...) {
    n_alloc(
      f,
      n = n,
      alloc = alloc,
      resp_rate = r,
      eligibility_rate = el,
      eligible_per_unit = epu,
      deff = d,
      fpc = "none",
      ...
    )$continuous$detail$.n
  }

  expect_equal(fit("neyman"), prop_to(f$N * e * f$sd * sqrt(d / lambda)))
  expect_equal(
    fit("optimal"),
    prop_to(f$N * e * f$sd * sqrt(d / (lambda * f$unit_cost)))
  )
  expect_equal(
    fit("power", alloc_q = 0.3),
    prop_to(f$sd / f$mean * (f$N * e * f$mean)^0.3 * sqrt(d / lambda))
  )
  expect_equal(fit("proportional"), prop_to(f$N / r))
  expect_equal(
    n_alloc(
      data.frame(N = c(100, 400)),
      n = 30,
      alloc = "power",
      alloc_q = 1,
      eligibility_rate = c(1, 0.25)
    )$continuous$detail$.n,
    c(10, 20)
  )
})

test_that("proportional allocation self-weights the responding sample", {
  f <- data.frame(N = c(800, 1200, 1500, 300), sd = rep(1, 4))
  r <- c(0.6, 0.9, 0.95, 0.75)
  n_h <- n_alloc(
    f,
    n = 600,
    alloc = "proportional",
    resp_rate = r
  )$continuous$detail$.n
  respondent_weight <- f$N / (n_h * r)
  expect_equal(respondent_weight, rep(respondent_weight[1], 4))
})

test_that("a constant vector is identical to the scalar it repeats", {
  f <- data.frame(
    N = c(800, 1200, 1500, 300),
    sd = sqrt(c(9, 16, 25, 4)),
    mean = c(5, 7, 8, 3)
  )
  for (a in c("neyman", "optimal", "proportional", "power")) {
    scalar <- n_alloc(f, n = 600, alloc = a, deff = 1.7, resp_rate = 0.8)
    vector <- n_alloc(
      f,
      n = 600,
      alloc = a,
      deff = rep(1.7, 4),
      resp_rate = rep(0.8, 4)
    )
    expect_identical(vector$continuous$detail$.n, scalar$continuous$detail$.n)
    expect_identical(vector$continuous$cv, scalar$continuous$cv)
    expect_identical(vector$continuous$se, scalar$continuous$se)
  }
})

test_that("frame columns and vector arguments are two routes to one design", {
  f <- data.frame(N = c(800, 1200, 1500, 300), sd = sqrt(c(9, 16, 25, 4)))
  d <- c(1.5, 1.2, 2, 1)
  r <- c(0.9, 0.8, 0.85, 1)
  from_args <- n_alloc(f, n = 600, deff = d, resp_rate = r)$continuous$detail$.n
  from_cols <- n_alloc(
    transform(f, deff = d, resp_rate = r),
    n = 600
  )$continuous$detail$.n
  expect_identical(from_cols, from_args)

  # NA in a column falls back to the scalar argument
  expect_identical(
    n_alloc(
      transform(f, deff = c(1.5, 1.2, NA, NA)),
      n = 600,
      deff = 2
    )$continuous$detail$.n,
    n_alloc(f, n = 600, deff = c(1.5, 1.2, 2, 2))$continuous$detail$.n
  )
  # a vector argument overrides the column outright
  expect_identical(
    n_alloc(
      transform(f, deff = rep(9, 4)),
      n = 600,
      deff = d
    )$continuous$detail$.n,
    n_alloc(f, n = 600, deff = d)$continuous$detail$.n
  )
})

test_that("params keeps the arguments as supplied", {
  f <- data.frame(N = c(800, 1200), sd = c(3, 4))
  expect_identical(n_alloc(f, n = 200, deff = 1.5)$params$deff, 1.5)
  expect_identical(n_alloc(f, n = 200, deff = c(1.5, 2))$params$deff, c(1.5, 2))
})

test_that("per-stratum values reach the domain and precision tables", {
  f <- data.frame(
    N = c(800, 1200, 1500, 300),
    sd = sqrt(c(9, 16, 25, 4)),
    mean = c(5, 7, 8, 3),
    dom = c("A", "A", "B", "B")
  )
  d <- c(1.5, 1.2, 2, 1)
  r <- c(0.9, 0.8, 0.85, 1)
  fit <- n_alloc(f, n = 600, domains = "dom", deff = d, resp_rate = r)
  n_h <- fit$continuous$detail$.n
  # each stratum's own se reads its own deff and response rate
  expect_equal(
    fit$continuous$detail$.se,
    f$sd * sqrt(pmax(0, 1 - n_h * r / f$N) / (n_h * r / d))
  )
  assessed <- prec_alloc(f, n = n_h, domains = "dom", deff = d, resp_rate = r)
  expect_equal(assessed$domains, fit$continuous$domains)
})

test_that("malformed per-stratum values are an error", {
  f <- data.frame(N = c(800, 1200, 1500), sd = c(3, 4, 5))
  expect_error(
    n_alloc(f, n = 300, deff = c(1, 2)),
    "length 1 or nrow\\(frame\\)"
  )
  expect_error(n_alloc(f, n = 300, deff = c(1, 2, -1)), "positive finite")
  expect_error(n_alloc(f, n = 300, resp_rate = c(1, 0.5, 1.5)), "\\(0, 1\\]")
  expect_error(
    n_alloc(transform(f, resp_rate = c(0.9, 0.8, 0)), n = 300),
    "\\(0, 1\\]"
  )
})

test_that("effective_n nets a per-stratum response rate to one overall rate", {
  f <- data.frame(
    N = c(800, 1200, 1500, 300),
    sd = sqrt(c(9, 16, 25, 4)),
    mean = c(5, 7, 8, 3)
  )
  r <- c(0.9, 0.8, 0.85, 1)
  fit <- n_alloc(f, n = 600, resp_rate = r)
  overall <- sum(fit$continuous$detail$.n * r) / sum(fit$continuous$detail$.n)
  expect_equal(
    as.double(effective_n(fit, solution = "continuous")),
    600 * overall / as.double(design_effect(fit, solution = "continuous"))
  )
})

## Classic cluster mode: the PSU universe as a feasibility bound

test_that("N_1 bounds the classic cluster allocation and its integerization", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(50000, 60000),
    sd = c(10, 12),
    icc_1 = c(0.05, 0.05),
    take_2 = c(10, 10),
    cost_1 = c(500, 500),
    cost_2 = c(10, 10),
    N_1 = c(60, 600)
  )
  res <- n_alloc(fr, n = 2000)
  d <- res$continuous$detail
  di <- res$detail

  # Unbounded, stratum A wanted about 82 PSUs from a universe of 60.
  expect_true(all(d$.n_1 <= d$N_1 + 1e-8))
  expect_true(all(di$.n_1 <= d$N_1))
  expect_equal(d$.upper[1], 60 * 10)
  expect_true(d$.binding[1])
  expect_equal(d$.bound_source[1], "N_1")
  expect_equal(d$.frac_1, d$.n_1 / d$N_1)

  odd <- n_alloc(fr, n = 1995)
  expect_true(any(odd$continuous$detail$.n_1 != odd$detail$.n_1))
  expect_equal(
    odd$continuous$detail$.frac_1,
    odd$continuous$detail$.n_1 / odd$detail$N_1
  )
  expect_equal(
    odd$detail$.frac_1,
    odd$detail$.n_1 / odd$detail$N_1
  )
})

test_that("a missing N_1 does not change the unbounded approximation", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(50000, 60000),
    sd = c(10, 12),
    icc_1 = c(0.05, 0.05),
    take_2 = c(10, 10),
    cost_1 = c(500, 500),
    cost_2 = c(10, 10)
  )
  d <- n_alloc(fr, n = 2000)$continuous$detail
  expect_equal(d$.n, c(819.6721, 1180.3279), tolerance = 1e-4)
  expect_false(".frac_1" %in% names(d))
  expect_true(all(is.na(d$.bound_source)))
})

test_that("N_1 is validated and requires icc_1", {
  base <- data.frame(
    stratum = c("A", "B"),
    N = c(5000, 6000),
    sd = c(10, 12),
    icc_1 = c(0.05, 0.05),
    take_2 = c(10, 10)
  )
  bad <- base
  bad$N_1 <- c(60.5, 600)
  expect_error(n_alloc(bad, n = 200), "positive whole numbers")

  too_many <- base
  too_many$N_1 <- c(50000, 600)
  expect_error(n_alloc(too_many, n = 200), "must not exceed")

  orphan <- data.frame(
    stratum = c("A", "B"),
    N = c(500, 600),
    sd = c(10, 12),
    N_1 = c(5, 6)
  )
  expect_error(n_alloc(orphan, n = 200), "require an 'icc_1' column")
})

test_that("an unreachable total blames the PSU universe, not the population", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(50000, 60000),
    sd = c(10, 12),
    icc_1 = c(0.05, 0.05),
    take_2 = c(10, 10),
    cost_1 = c(500, 500),
    cost_2 = c(10, 10),
    N_1 = c(60, 600)
  )
  # 6600 ultimate units are reachable, far short of the 50000 + 60000 frame.
  err <- tryCatch(n_alloc(fr, n = 8000, fpc = "unit"), error = conditionMessage)
  expect_match(err, "PSU universe")
  expect_match(err, "with-replacement first-stage approximation")
  expect_match(err, "not a statement that the target is unattainable")
})

test_that("a PSU universe below the lower bound is a distinct message", {
  fr <- data.frame(
    stratum = "A",
    N = 5000,
    sd = 10,
    icc_1 = 0.05,
    take_2 = 10,
    N_1 = 3,
    min_n_stratum = 100
  )
  expect_error(
    n_alloc(fr, n = 30),
    "PSU universe 'N_1' caps the stratum below its own lower bound"
  )
})

test_that("an appreciable PSU sampling fraction is disclosed, not warned about", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(50000, 60000),
    sd = c(10, 12),
    icc_1 = c(0.05, 0.05),
    take_2 = c(10, 10),
    cost_1 = c(500, 500),
    cost_2 = c(10, 10),
    N_1 = c(60, 600)
  )
  expect_no_warning(res <- n_alloc(fr, n = 2000, fpc = "unit"))
  expect_output(print(res), "with-replacement first stage")
  expect_output(print(res), "bound active in A")

  ## 10 and 12 units per PSU still hold the fixed take of 10.
  fr$N_1 <- c(5000, 5000)
  expect_silent(
    out <- capture.output(print(n_alloc(fr, n = 2000, fpc = "unit")))
  )
  expect_false(any(grepl("with-replacement first stage", out)))
})

test_that("integerization is bounded by N_1 independently of the element bound", {
  # The element bound is met (19 * 5 = 95) by 19 PSUs from a universe of 10,
  # so the PSU count needs a bound of its own.
  fr <- data.frame(
    stratum = "A",
    N = 5000,
    sd = 10,
    mean = 50,
    icc_1 = 0.05,
    cost_1 = 475,
    cost_2 = 100,
    N_1 = 10
  )
  fit <- n_alloc(fr, n = 95, alloc = "neyman", fpc = "unit")
  d <- fit$continuous$detail
  expect_equal(d$.take_2, 9.5, tolerance = 1e-9)
  expect_equal(d$.upper, 95)
  expect_lte(fit$detail$.n_1, d$N_1)
  expect_equal(fit$detail$.n_1, 10L)
})

## The whole-unit budget design stays inside the budget. Lifting a stratum to
## its whole lower bound, here 333.67 to 334 at 10 a unit, used to overspend
## when the other stratum's size was already whole and nothing was floored
## away to pay for it.

test_that("a budget design whose lower bound rounds up stays in budget", {
  frame <- data.frame(
    stratum = 1:2,
    N = c(1001, 5000),
    sd = c(1, 50),
    mean = c(50, 60),
    unit_cost = c(10, 1),
    max_weight = c(3, NA)
  )
  budget <- 10 * 1001 / 3 + 500
  fit <- n_alloc(frame, budget = budget, alloc = "optimal")
  expect_lte(sum(frame$unit_cost * fit$detail$.n), budget)
  expect_true(all(
    fit$detail$.n >= ceiling(fit$continuous$detail$.lower - 1e-9)
  ))
})

## Budget rounding scores the variance the result reports

test_that("budget rounding weighs each stratum by its design effect and response", {
  fr <- data.frame(N = c(100, 100), sd = 1, mean = 1)
  for (case in list(
    list(deff = c(1, 4), resp_rate = 1),
    list(deff = 1, resp_rate = c(1, 0.25))
  )) {
    f <- n_alloc(
      fr,
      budget = 10,
      alloc = "optimal",
      deff = case$deff,
      resp_rate = case$resp_rate
    )
    # Every whole allocation spending the budget, with at least one unit.
    se2 <- vapply(
      1:9,
      function(k) {
        prec_alloc(
          fr,
          n = c(k, 10 - k),
          deff = case$deff,
          resp_rate = case$resp_rate
        )$se^2
      },
      0
    )
    expect_identical(f$detail$.n, c(3L, 7L))
    expect_equal(f$se^2, min(se2))
  }
  # A stratum without variance gives up its unit first, and an empty one
  # with variance is never chosen.
  expect_identical(
    .round_within_budget(c(1, 2), c(1, 1), 2, c(0, 1), c(10, 10), c(0, 0.25)),
    c(0L, 2L)
  )
  expect_identical(
    .round_within_budget(c(1, 2), c(1, 1), 1, c(0, 1), c(10, 10), c(0, 0.25)),
    c(0L, 1L)
  )
})

## Per-stratum floors

test_that("min_n_stratum takes one floor per stratum, as a vector or column", {
  sizes <- data.frame(
    stratum = c("small", "b", "c", "d"),
    N = c(6000, 150000, 90000, 40000)
  )
  scalar <- n_alloc(
    sizes,
    n = 200,
    alloc = "power",
    alloc_q = 0.25,
    min_n_stratum = 15
  )
  same <- n_alloc(
    sizes,
    n = 200,
    alloc = "power",
    alloc_q = 0.25,
    min_n_stratum = rep(15, 4)
  )
  expect_equal(same$continuous$detail$.n, scalar$continuous$detail$.n)

  plain <- n_alloc(sizes, n = 200, alloc = "power", alloc_q = 0.25)
  expect_lt(plain$continuous$detail$.n[1], 40)
  vec <- n_alloc(
    sizes,
    n = 200,
    alloc = "power",
    alloc_q = 0.25,
    min_n_stratum = c(40, NA, NA, NA)
  )
  w <- sizes$N[-1]^0.25
  expect_equal(vec$continuous$detail$.n, c(40, 160 * w / sum(w)))
  expect_equal(vec$detail$.n[1], 40)
  expect_equal(sum(vec$detail$.n), 200)

  col <- n_alloc(
    transform(sizes, min_n_stratum = c(40, NA, NA, NA)),
    n = 200,
    alloc = "power",
    alloc_q = 0.25
  )
  expect_equal(col$continuous$detail$.n, vec$continuous$detail$.n)
  over <- n_alloc(
    transform(sizes, min_n_stratum = c(40, NA, NA, NA)),
    n = 200,
    alloc = "power",
    alloc_q = 0.25,
    min_n_stratum = 5
  )
  expect_equal(over$continuous$detail$.n, plain$continuous$detail$.n)

  expect_equal(predict(vec, data.frame(n = 200))$n, 200)
  expect_output(print(vec), "min_n_stratum = per stratum")
})

test_that("per-stratum floors are validated", {
  sizes <- data.frame(stratum = c("a", "b"), N = c(1000, 2000))
  expect_error(
    n_alloc(sizes, n = 100, alloc = "proportional", min_n_stratum = c(5, 5, 5)),
    "one number, or one per 'frame' row"
  )
  expect_error(
    n_alloc(sizes, n = 100, alloc = "proportional", min_n_stratum = c(5, -1)),
    "positive and finite, or NA"
  )
  expect_equal(
    n_alloc(
      sizes,
      n = 100,
      alloc = "proportional",
      min_n_stratum = c(NA, NA)
    )$continuous$detail$.n,
    n_alloc(sizes, n = 100, alloc = "proportional")$continuous$detail$.n
  )
})

test_that("joint allocation honors a floor per stratum", {
  frame <- data.frame(stratum = c("A", "B", "C"), N = c(1000, 1800, 1200))
  measures <- data.frame(
    stratum = frame$stratum,
    name = "coverage",
    p = c(0.5, 0.4, 0.6)
  )
  targets <- data.frame(name = "coverage", cv = 0.06)
  base <- n_alloc_joint(frame, measures = measures, targets = targets)
  lift <- base$continuous$detail$.n[1] + 50
  fl <- n_alloc_joint(
    frame,
    measures = measures,
    targets = targets,
    min_n_stratum = c(lift, NA, NA)
  )
  expect_gte(fl$continuous$detail$.n[1], lift - 1e-8)
  expect_equal(
    fl$continuous$detail$.n,
    n_alloc_joint(
      transform(frame, min_n_stratum = c(lift, NA, NA)),
      measures = measures,
      targets = targets
    )$continuous$detail$.n
  )
  expect_equal(
    prec_alloc_joint(fl, solution = "continuous")$detail$.achieved,
    prec_alloc_joint(
      frame,
      n = fl$continuous$detail$.n,
      measures = measures,
      targets = targets
    )$detail$.achieved
  )
})

## A fixed allocation assessed over the whole and its domains

test_that("joint prec_alloc() sums domain variances with eligible weights", {
  regions <- data.frame(
    stratum = c("Coast", "Centre", "East"),
    region = c("Coast", "Centre", "East"),
    N = c(60000, 150000, 40000)
  )
  mcpr <- data.frame(
    stratum = regions$stratum,
    name = "mcpr",
    p = c(0.22, 0.19, 0.08),
    deff = c(1.02, 1.09, 1.65)^2,
    resp_rate = c(0.84, 0.91, 0.88),
    eligible_per_unit = c(0.59, 1.23, 2.30)
  )
  n <- c(850, 1525, 975)
  res <- prec_alloc_joint(
    regions,
    n = n,
    measures = mcpr,
    targets = data.frame(
      name = "mcpr",
      domain = c(".overall", "region"),
      cv = 0.10
    )
  )
  d <- res$detail
  se <- mapply(
    function(p, n, N, deff, r, e) {
      x <- prec_prop(
        p,
        n = n,
        N = N,
        deff = deff,
        resp_rate = r,
        eligible_per_unit = e
      )
      x$cv * p
    },
    mcpr$p,
    n,
    regions$N,
    mcpr$deff,
    mcpr$resp_rate,
    mcpr$eligible_per_unit
  )
  expect_equal(
    d$.achieved[d$domain == "region"],
    (se / mcpr$p)[match(d$level[d$domain == "region"], regions$stratum)]
  )
  W <- regions$N *
    mcpr$eligible_per_unit /
    sum(regions$N * mcpr$eligible_per_unit)
  expect_equal(
    d$.achieved[d$domain == ".overall"],
    sqrt(sum(W^2 * se^2)) / sum(W * mcpr$p)
  )
  expect_identical(d$.pass[d$level %in% "East"], FALSE)
})

test_that("an all-NA min_n_stratum overrides a frame floor in joint mode", {
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(1000, 2000),
    min_n_stratum = c(500, NA)
  )
  measures <- data.frame(stratum = frame$stratum, name = "p", p = 0.5)
  targets <- data.frame(name = "p", cv = 0.1)
  none <- n_alloc_joint(
    frame,
    measures = measures,
    targets = targets,
    min_n_stratum = c(NA, NA)
  )
  bare <- n_alloc_joint(frame[, 1:2], measures = measures, targets = targets)
  expect_equal(none$continuous$detail$.n, bare$continuous$detail$.n)
  floored <- n_alloc_joint(frame, measures = measures, targets = targets)
  expect_equal(floored$continuous$detail$.n[1], 500)
  pa <- prec_alloc_joint(
    frame,
    n = c(100, 100),
    measures = measures,
    targets = targets,
    min_n_stratum = c(NA, NA)
  )
  expect_false(any(pa$bounds$.lower_violation))
  expect_true(prec_alloc_joint(
    frame,
    n = c(100, 100),
    measures = measures,
    targets = targets
  )$bounds$.lower_violation[1])
})

test_that("a one-stratum NA floor means no floor, classic and joint", {
  one <- data.frame(stratum = "A", N = 1000, min_n_stratum = NA_real_)
  classic <- n_alloc(one, n = 100, alloc = "proportional")
  expect_equal(classic$continuous$detail$.n, 100)
  expect_output(print(classic), "\n  n +100\n")
  m <- data.frame(stratum = "A", name = "p", p = 0.5)
  t <- data.frame(name = "p", cv = 0.1)
  expect_equal(
    n_alloc_joint(one, measures = m, targets = t)$continuous$detail$.n,
    n_alloc_joint(one[, 1:2], measures = m, targets = t)$continuous$detail$.n
  )
  expect_no_error(prec_alloc_joint(one, n = 50, measures = m, targets = t))
  two <- data.frame(stratum = c("A", "B"), N = c(1000, 2000))
  expect_equal(
    n_alloc(
      two,
      n = 100,
      alloc = "proportional",
      min_n_stratum = NA_real_
    )$continuous$detail$.n,
    n_alloc(two, n = 100, alloc = "proportional")$continuous$detail$.n
  )
})

## A proportion frame supplies its own variance

.p_frame <- function() {
  data.frame(
    stratum = c("a", "b", "c"),
    N = c(3800, 2500, 250),
    p = c(0.48, 0.595, 0.158)
  )
}

test_that("classic and joint read the same variance from p at one stage", {
  f <- .p_frame()
  n <- c(400, 300, 100)
  joint <- prec_alloc_joint(
    f[c("stratum", "N")],
    n = n,
    measures = data.frame(stratum = f$stratum, name = "p", p = f$p),
    targets = data.frame(name = "p", cv = 0.05)
  )
  expect_equal(prec_alloc(f, n = n)$cv, joint$cv)
  explicit <- transform(f, sd = sqrt(p * (1 - p) * N / (N - 1)))
  expect_equal(prec_alloc(f, n = n)$cv, prec_alloc(explicit, n = n)$cv)
  expect_false(isTRUE(all.equal(
    prec_alloc(f, n = n)$cv,
    prec_alloc(transform(f, sd = sqrt(p * (1 - p))), n = n)$cv,
    tolerance = 1e-10
  )))
})

test_that("classic and joint read the same variance from p at two stages", {
  cl <- transform(
    .p_frame(),
    icc_1 = 0.1,
    take_2 = 10,
    N_1 = c(380, 250, 25),
    cost_1 = 10,
    cost_2 = 1
  )
  n <- c(400, 300, 100)
  joint <- prec_alloc_joint(
    cl[setdiff(names(cl), "p")],
    n = n,
    measures = data.frame(stratum = cl$stratum, name = "p", p = cl$p),
    targets = data.frame(name = "p", cv = 0.05)
  )
  expect_equal(prec_alloc(cl, n = n)$cv, joint$cv)
  expect_equal(
    prec_alloc(cl, n = n)$cv,
    prec_alloc(transform(cl, sd = sqrt(p * (1 - p))), n = n)$cv
  )
})

test_that("a supplied sd or var keeps priority over p", {
  f <- transform(.p_frame(), sd = c(0.3, 0.4, 0.2))
  expect_equal(
    n_alloc(f, cv = 0.05)$continuous$detail$.n,
    n_alloc(transform(f, p = NULL, mean = p), cv = 0.05)$continuous$detail$.n
  )
})

test_that("every rule and target accepts p alone", {
  f <- .p_frame()
  explicit <- transform(f, sd = sqrt(p * (1 - p) * N / (N - 1)))
  for (alloc in c("neyman", "optimal", "power")) {
    expect_equal(
      n_alloc(f, n = 600, alloc = alloc)$continuous$detail$.n,
      n_alloc(explicit, n = 600, alloc = alloc)$continuous$detail$.n
    )
  }
  expect_equal(
    n_alloc(f, cv = 0.05)$continuous$detail$.n,
    n_alloc(explicit, cv = 0.05)$continuous$detail$.n
  )
  prop <- n_alloc(f, n = 600, alloc = "proportional")
  expect_false(is.na(prop$continuous$cv))
  expect_output(print(prop), "\n  cv +0\\.[0-9]")
})

test_that("p alone needs more than one expected eligible unit in a larger stratum", {
  f <- .p_frame()
  f$N[3] <- 2
  expect_error(
    prec_alloc(f, n = c(100, 100, 1), eligibility_rate = 0.5),
    "'N \\* eligibility_rate' must be greater than 1 in every stratum"
  )
})

## The first-stage fraction note follows the correction

test_that("the PSU fraction note is printed only without the stage correction", {
  island <- data.frame(
    stratum = "Island",
    N = 2892,
    p = 0.314,
    icc_1 = 0.23,
    take_2 = 16,
    N_1 = 16
  )
  cv <- 0.10 / (qnorm(0.975) * 0.314)
  staged <- capture.output(print(n_alloc(island, cv = cv, fpc = "stage")))
  expect_false(any(grepl("available PSUs", staged)))
  unit <- capture.output(print(n_alloc(island, n = 16 * 8, fpc = "unit")))
  expect_true(any(grepl("with-replacement first stage", unit)))
})

test_that("an allocation's rmoe divides by the mean of the population in scope", {
  frame <- data.frame(
    stratum = c("a", "b"),
    N = c(1000, 1000),
    mean = c(10, 100),
    sd = c(5, 10)
  )
  as_column <- n_alloc(transform(frame, eligibility_rate = c(1, 0.1)), n = 100)
  as_arg <- n_alloc(frame, n = 100, eligibility_rate = c(1, 0.1))
  for (fit in list(as_column, as_arg)) {
    expect_equal(fit$continuous$rmoe, qnorm(0.975) * fit$continuous$cv)
    expect_equal(fit$continuous$rmoe, fit$continuous$moe / (20000 / 1100))
    expect_equal(
      prec_alloc(fit, solution = "continuous")$rmoe,
      fit$continuous$rmoe
    )
    expect_equal(prec_alloc(fit)$rmoe, fit$rmoe)
  }
  expect_equal(as_column$continuous$rmoe, 0.07785942, tolerance = 1e-6)
})

test_that("n_alloc() supports moe and rmoe targets across element, cluster, and domain frames", {
  frame <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55),
    unit_cost = c(1, 1.5, 1)
  )
  fit_moe <- n_alloc(frame, moe = 1.5, alloc = "optimal")
  expect_s3_class(fit_moe, "svyplan_alloc")
  expect_equal(fit_moe$continuous$moe, 1.5, tolerance = 1e-6)
  expect_lte(fit_moe$moe, 1.5 + 1e-6)
  expect_equal(
    prec_alloc(fit_moe, solution = "continuous")$moe,
    1.5,
    tolerance = 1e-6
  )
  expect_equal(
    n_alloc(prec_alloc(fit_moe), moe = 1.5)$continuous$n,
    fit_moe$continuous$n,
    tolerance = 1e-6
  )

  fit_rmoe <- n_alloc(frame, rmoe = 0.03, alloc = "neyman")
  expect_equal(fit_rmoe$continuous$rmoe, 0.03, tolerance = 1e-6)
  expect_lte(fit_rmoe$rmoe, 0.03 + 1e-6)
  # rmoe = z * cv, so rmoe = z * 0.02 matches cv = 0.02
  z <- stats::qnorm(0.975)
  expect_equal(
    n_alloc(frame, rmoe = z * 0.02)$continuous$detail$.n,
    n_alloc(frame, cv = 0.02)$continuous$detail$.n,
    tolerance = 1e-6
  )

  # Domain moe target holds inside every domain
  fd <- data.frame(
    province = c("North", "North", "South", "South"),
    stratum = c("Urban", "Rural", "Urban", "Rural"),
    N = c(2000, 3000, 1800, 3200),
    sd = c(12, 18, 10, 16),
    mean = c(55, 48, 58, 50)
  )
  dom_moe <- n_alloc(fd, domains = "province", moe = 2.0)
  expect_true(all(dom_moe$continuous$domains$.moe <= 2.0 + 1e-6))
  expect_true(all(dom_moe$domains$.moe <= 2.0 + 1e-6))

  # Cluster frame with moe target
  fc <- data.frame(
    stratum = c("Urban", "Rural"),
    N = c(50000, 150000),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    cost_1 = c(300, 600),
    cost_2 = c(40, 60)
  )
  cl_moe <- n_alloc(fc, moe = 0.025, alloc = "optimal")
  expect_equal(cl_moe$continuous$moe, 0.025, tolerance = 1e-6)
  expect_lte(cl_moe$moe, 0.025 + 1e-6)

  # predict() can vary moe and rmoe
  grid <- predict(fit_moe, data.frame(moe = c(1.0, 1.5, 2.0)))
  expect_equal(grid$moe, c(1.0, 1.5, 2.0), tolerance = 1e-6)
  expect_true(all(diff(grid$n) < 0))
})

test_that("classic n_alloc(), n_alloc_joint(), and n_multi() accept strict data.frame subclasses", {
  fr_df <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  fr_tbl <- .strict_df(fr_df)
  expect_no_warning(
    expect_equal(
      n_alloc(fr_tbl, cv = 0.03)$continuous$detail$.n,
      n_alloc(fr_df, cv = 0.03)$continuous$detail$.n
    )
  )
  expect_no_warning(
    expect_equal(
      prec_alloc(fr_tbl, n = c(100, 120, 80))$se,
      prec_alloc(fr_df, n = c(100, 120, 80))$se
    )
  )

  ms_df <- data.frame(
    stratum = rep(fr_df$stratum, 2),
    name = rep(c("p1", "m1"), each = 3),
    p = c(0.3, 0.4, 0.5, NA, NA, NA),
    mean = c(NA, NA, NA, 50, 60, 55),
    sd = c(NA, NA, NA, 10, 15, 8)
  )
  tg_df <- data.frame(name = c("p1", "m1"), cv = c(0.06, 0.04))
  expect_no_warning(
    expect_equal(
      n_alloc_joint(
        .strict_df(fr_df[, c("stratum", "N")]),
        .strict_df(ms_df),
        targets = .strict_df(tg_df)
      )$continuous$detail$.n,
      n_alloc_joint(
        fr_df[, c("stratum", "N")],
        ms_df,
        targets = tg_df
      )$continuous$detail$.n
    )
  )

  ind_df <- data.frame(
    name = c("p1", "m1"),
    p = c(0.3, NA),
    var = c(NA, 100),
    mean = c(NA, 50),
    cv = c(0.05, 0.04)
  )
  expect_no_warning(
    expect_equal(
      n_multi(.strict_df(ind_df))$continuous$n,
      n_multi(ind_df)$continuous$n
    )
  )
})

## A precision target in any unit

## A margin or standard error was compared with its goal plus an absolute
## 1e-8. With sd scaled by 1e-9 and the margin with it, every allocation
## stopped at n = 2, and the whole design was sized apart from it. Oracle
## (rung 1, invariance): scaling sd and moe by one factor leaves every size
## unchanged, and at scale 1 the proportional n is the closed-form SRS size.
test_that("a margin of error sizes the same design in any unit", {
  base <- data.frame(
    stratum = c("A", "B"),
    N = c(50000, 50000),
    sd = c(1, 3),
    region = c("N", "S")
  )
  cl <- transform(
    base,
    N = c(20000, 30000),
    icc_1 = 0.05,
    take_2 = 10,
    cost_1 = 100,
    cost_2 = 5
  )
  free <- transform(cl, N_1 = c(400, 500), take_2 = NULL)
  size <- function(fr, s, ...) {
    r <- suppressWarnings(
      n_alloc(transform(fr, sd = sd * s), moe = 0.1 * s, ...)
    )
    c(r$continuous$n, r$n, r$detail$.n)
  }
  cases <- list(
    proportional = list(base, alloc = "proportional"),
    ceiling = list(
      base,
      alloc = "proportional",
      max_n_stratum = c(A = 2000, B = 900.5)
    ),
    domains = list(base, alloc = "neyman", domains = "region"),
    cluster = list(cl, alloc = "optimal"),
    cluster_domains = list(cl, alloc = "optimal", domains = "region"),
    free_take_domains = list(
      free,
      alloc = "proportional",
      domains = "region",
      fpc = "stage"
    )
  )
  n0 <- (qnorm(0.975) / 0.1)^2 * mean(base$sd^2)
  expect_equal(
    size(base, 1, alloc = "proportional")[1],
    n0 / (1 + n0 / sum(base$N))
  )
  checked <- character(0)
  for (k in names(cases)) {
    ref <- do.call(size, c(cases[[k]][1], s = 1, cases[[k]][-1]))
    for (s in 10^seq(-12, 12, by = 3)) {
      got <- do.call(size, c(cases[[k]][1], s = s, cases[[k]][-1]))
      expect_equal(got, ref, tolerance = 1e-6, info = paste(k, s))
    }
    checked <- c(checked, k)
  }
  expect_identical(checked, names(cases))

  ## Targets out of reach, continuously, in whole units under fractional
  ## ceilings, and in one domain.
  z <- qnorm(0.975)
  moe_at <- function(n) z * sqrt(sum(0.25 * base$sd^2 / n * (1 - n / base$N)))
  between <- (moe_at(c(1000.5, 1000.5)) + moe_at(c(1000, 1000))) / 2
  short <- list(
    list(
      "unattainable under current",
      0.1,
      alloc = "neyman",
      max_n_stratum = c(A = 2000, B = 400)
    ),
    list(
      "in whole units under the stratum ceilings",
      between,
      alloc = "proportional",
      max_n_stratum = c(A = 1000.5, B = 1000.5)
    ),
    list(
      "in domain 'S'",
      0.1,
      alloc = "proportional",
      domains = "region",
      max_n_stratum = c(A = 2000, B = 400)
    )
  )
  for (k in short) {
    for (s in c(1, 1e-9)) {
      expect_error(
        do.call(
          n_alloc,
          c(list(transform(base, sd = sd * s), moe = k[[2]] * s), k[-(1:2)])
        ),
        k[[1]],
        fixed = TRUE
      )
    }
  }
})

test_that("the wave update of the help gives the next draw by stratum", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(4000, 3000, 1000),
    sd = c(10, 20, 40)
  )
  issued <- n_alloc(frame, n = 300)$detail$.n
  frame$sd <- c(12, 18, 60)
  update <- n_alloc(frame, n = 500, min_n_stratum = issued)
  draw <- update$detail$.n - issued
  expect_length(draw, 3)
  expect_equal(sum(draw), 500 - 300)
  expect_true(all(draw >= 0))
})
