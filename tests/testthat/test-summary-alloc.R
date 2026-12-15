test_that("the stage table labels take columns at every stage", {
  allocation <- data.frame(
    stratum = "A",
    n_1_continuous = 2.4,
    n_1_integer = 3,
    take_2_continuous = 3.5,
    take_2_integer = 4,
    take_3_continuous = 9.2,
    take_3_integer = 9
  )
  expect_identical(
    names(.stage_rows(allocation)),
    c(
      "stratum",
      "n_1 continuous",
      "n_1",
      "take_2 continuous",
      "take_2",
      "take_3 continuous",
      "take_3"
    )
  )
  supplied <- data.frame(stratum = "A", n_1 = 3, take_2 = 4)
  expect_identical(names(.stage_rows(supplied)), c("stratum", "n_1", "take_2"))
  expect_null(.stage_rows(data.frame(stratum = "A", n = 3)))
})

summary_alloc_frame <- function() {
  data.frame(
    stratum = c("Urban", "Rural", "Remote"),
    N = c(12000, 30000, 8000),
    sd = c(5, 8, 12),
    mean = c(20, 18, 15),
    unit_cost = c(1, 1.4, 3),
    resp_rate = c(0.90, 0.82, 0.70)
  )
}

summary_alloc_cluster_frame <- function(domains = FALSE) {
  out <- data.frame(
    stratum = c("Urban", "Rural"),
    N = c(50000, 150000),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    cost_1 = c(300, 600),
    cost_2 = c(40, 60),
    resp_rate = c(0.90, 0.80),
    resp_rate_1 = c(0.95, 0.90),
    N_1 = c(1000, 2000)
  )
  if (domains) {
    out$region <- c("N", "S")
  }
  out
}

test_that("n_alloc summary evaluates the operational field design", {
  x <- n_alloc(summary_alloc_frame(), n = 1200, deff = 1.4)
  s <- summary(x)

  expect_s3_class(s, "summary.svyplan_alloc")
  expect_identical(
    names(s),
    c(
      "kind",
      "question",
      "basis",
      "solution",
      "method",
      "mode",
      "overall",
      "continuous",
      "allocation",
      "precision",
      "bounds",
      "domains",
      "assumptions"
    )
  )
  expect_identical(s$kind, "design")
  expect_identical(s$mode, "n")
  expect_match(s$question, "fixed sample of 1200.*Neyman")
  expect_equal(s$overall$n, x$integer$n)
  expect_equal(s$overall$cost, x$integer$cost)
  expect_equal(s$overall$se, x$integer$se)
  expect_equal(s$overall$moe, x$integer$moe)
  expect_equal(s$overall$cv, x$integer$cv)
  expect_equal(s$continuous$n, x$n)
  expect_equal(s$continuous$se, x$se)
  expect_equal(s$allocation$n_integer, x$integer$detail$.n)
  expect_equal(s$allocation$n_continuous, x$detail$.n)
  expect_equal(
    s$overall$expected_respondents,
    sum(x$integer$detail$.n * c(0.90, 0.82, 0.70))
  )
  expect_equal(sum(s$precision$variance_share), 1)
  expect_equal(s$overall$design_df, as.double(design_df(x)))
  expect_identical(nrow(s$bounds), nrow(x$detail))
  expect_null(s$domains)
  expect_true(all(vapply(
    s$allocation,
    function(z) {
      is.numeric(z) || is.character(z)
    },
    logical(1L)
  )))
  expect_error(summary(x, digits = 3), "unused argument")

  compact <- capture.output(print(x))
  expect_true(any(grepl("^  expected respondents +960.4$", compact)))
})

test_that("n_alloc summary print is sectioned and fits an ordinary console", {
  x <- n_alloc(summary_alloc_frame(), n = 1200, deff = 1.4)
  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  out <- capture.output(expect_invisible(print(summary(x))))

  expect_identical(out[1L], "Stratified allocation (Neyman, 3 strata)")
  headings <- c(
    "Integer solution",
    "Continuous solution",
    "Allocation",
    "Precision by stratum",
    "Assumptions",
    "Planning inputs"
  )
  expect_true(all(headings %in% out))
  expect_true(any(grepl("^  bounds +none active$", out)))
  expect_false(any(grepl("^Bounds", out)))
  allocation <- out[which(out == "Allocation") + 1L]
  expect_match(allocation, "respondents +weight +cost$")
  expect_true(all(nchar(out) <= 60L))
})

test_that("prec_alloc summary evaluates the supplied allocation exactly", {
  frame <- summary_alloc_frame()
  n <- c(171.5, 717.25, 311.75)
  x <- prec_alloc(frame, n = n, deff = 1.4)
  s <- summary(x)

  expect_identical(s$kind, "assessment")
  expect_identical(s$mode, "assessment")
  expect_match(s$question, "assess a supplied")
  expect_null(s$continuous)
  expect_null(s$bounds)
  expect_equal(s$overall$n, sum(n))
  expect_equal(s$overall$se, x$se)
  expect_equal(s$overall$moe, x$moe)
  expect_equal(s$overall$cv, x$cv)
  expect_equal(s$allocation$n_supplied, n)
  expect_false("n_integer" %in% names(s$allocation))
  expect_equal(s$precision$se, x$detail$.se)
  expect_equal(s$precision$variance_share, x$detail$.share)

  compact <- capture.output(print(x))
  expect_identical(compact[1L], "Stratified allocation precision (3 strata)")
  expect_true(any(grepl("^  n +1200.5$", compact)))
  expect_true(any(grepl("^  expected respondents +960.7$", compact)))

  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  out <- capture.output(print(s))
  expect_identical(out[1L], "Stratified allocation precision (3 strata)")
  expect_false(any(grepl("Continuous solution", out, fixed = TRUE)))
  expect_false(any(grepl("^Bounds", out)))
  expect_true("Supplied allocation" %in% out)
  expect_true(all(nchar(out) <= 60L))
})

test_that("cluster summaries use whole operational stages and stage costs", {
  frame <- summary_alloc_cluster_frame()
  x <- n_alloc(frame, budget = 100000, deff = 1.2)
  s <- summary(x)

  expect_equal(s$allocation$n_integer, x$integer$detail$.n)
  expect_equal(s$allocation$n_1_integer, x$integer$detail$.n_1)
  expect_equal(s$allocation$take_2_integer, x$integer$detail$.take_2)
  expect_equal(
    s$allocation$n_integer,
    s$allocation$n_1_integer * s$allocation$take_2_integer
  )
  expect_equal(s$overall$se, x$integer$se)
  expect_equal(s$overall$moe, x$integer$moe)
  expect_equal(s$overall$cv, x$integer$cv)
  expect_equal(s$overall$cost, x$integer$cost)
  expect_equal(sum(s$allocation$cost), x$integer$cost)
  expect_equal(s$assumptions$response_rate, c(0.855, 0.72))

  old <- options(width = 60)
  on.exit(options(old), add = TRUE)
  out <- capture.output(print(s))
  expect_match(out[1L], "^Stratified allocation \\(.*, 2 stages, 2 strata\\)$")
  stages <- out[which(out == "Stage decisions") + 1L]
  expect_match(stages, "n_1 continuous +n_1 +take_2 continuous +take_2$")
  expect_true(any(grepl(
    sprintf("^  n_1 +%d$", sum(x$integer$detail$.n_1)),
    out
  )))
  expect_true(all(nchar(out) <= 60L))
})

test_that("domain summaries are recomputed on the field design", {
  frame <- summary_alloc_cluster_frame(domains = TRUE)
  x <- n_alloc(frame, cv = 0.05, domains = "region", deff = c(1.1, 1.3))
  s <- summary(x)

  expect_equal(s$domains$n, x$integer$detail$.n)
  expect_equal(s$overall$worst_domain_cv, max(s$domains$cv))
  expect_equal(x$integer$cv, x$integer$rmoe / qnorm(0.975))
  expect_equal(s$continuous$worst_domain_cv, max(x$domains$.cv))

  out <- capture.output(print(s))
  expect_true(any(grepl("^  worst domain cv +", out)))
  expect_true(any(grepl("Domain allocation", out, fixed = TRUE)))
  expect_true(any(grepl("not additive", out, fixed = TRUE)))
  expect_true(any(grepl("Domain precision", out, fixed = TRUE)))
  expect_false(any(grepl("1_N", out, fixed = TRUE)))
  expect_true(all(nchar(out) <= 80L))
})

test_that("active allocation bounds are named in the summary", {
  frame <- data.frame(
    stratum = c("Small", "Large"),
    N = c(20, 1000),
    sd = c(5, 10),
    mean = c(20, 30),
    take_all = c(TRUE, FALSE)
  )
  s <- summary(n_alloc(frame, n = 100))

  expect_true(s$bounds$binding[s$bounds$stratum == "Small"])
  expect_identical(s$bounds$source[s$bounds$stratum == "Small"], "take_all")
  out <- capture.output(print(s))
  expect_true("Bounds (1 of 2 strata at a bound)" %in% out)
  expect_true(any(grepl("^  bounds +1 active \\(1 take_all\\)$", out)))
  expect_true(any(grepl("take_all", out, fixed = TRUE)))
})

test_that("summary of a non-allocation result is not an allocation summary", {
  expect_s3_class(summary(n_prop(p = 0.3, moe = 0.05)), "summary.svyplan_n")
  expect_s3_class(
    summary(n_pooled(var = 100, moe = 1, occasions = 4)),
    "summary.svyplan_n"
  )
  expect_false(inherits(
    summary(n_pooled(var = 100, moe = 1, occasions = 4)),
    "summary.svyplan_alloc"
  ))
})

## Eligibility rate and eligible units per unit are reported apart

test_that("a classic allocation shows the scope rate and the yield apart", {
  f <- data.frame(stratum = c("A", "B"), N = c(1000, 2000), sd = c(1, 2))
  a <- n_alloc(f, n = 300, eligible_per_unit = 1.5)
  s <- capture.output(summary(a))
  expect_false(any(grepl("eligibility rate", s)))
  expect_true(any(grepl("^  eligible_per_unit +1.5$", s)))
  expect_false(any(grepl("eligibility_rate", s)))
  b <- n_alloc(f, n = 300, eligibility_rate = 0.8, eligible_per_unit = 1.5)
  s <- capture.output(summary(b))
  expect_true(any(grepl("^  eligibility_rate +0.8$", s)))
  expect_true(any(grepl("^  eligible_per_unit +1.5$", s)))
  assumed <- function(x) {
    out <- capture.output(print(x))
    paste(
      trimws(out[seq(grep("^  assumptions", out), length(out))]),
      collapse = " "
    )
  }
  expect_match(assumed(a), "eligible_per_unit = 1.5")
  col <- n_alloc(transform(f, eligible_per_unit = c(1.5, 2)), n = 300)
  expect_match(assumed(col), "eligible_per_unit = 1.5 to 2 by stratum")
  expect_true(any(grepl(
    "^  expected respondents +450.0$",
    capture.output(print(a))
  )))
})

test_that("the summary names a moe or rmoe target", {
  f <- data.frame(
    stratum = c("A", "B"),
    N = c(1000, 2000),
    sd = c(1, 2),
    mean = c(5, 6)
  )
  expect_true(any(grepl(
    "attaining moe = 0.1",
    capture.output(summary(n_alloc(f, moe = 0.1)))
  )))
  expect_true(any(grepl(
    "attaining rmoe = 0.02",
    capture.output(summary(n_alloc(f, rmoe = 0.02)))
  )))
})
