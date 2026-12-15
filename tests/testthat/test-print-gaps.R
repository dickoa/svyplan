## Displays and refusals that hid or misnamed what a result holds

## A domain named by its internal key

## The search line of an allocation named a domain by its internal key
## (`1_N`) in curly quotes, and two refusals named it by the same key. Each
## now shows the domain as summary() labels it, in plain quotes.
test_that("a search line and two errors name the domain by its values", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    region = c("N", "N", "S"),
    N = 200,
    mean = 10,
    sd = c(2, 9.02, 2),
    unit_cost = c(4, 1, 1)
  )
  fit <- n_alloc(
    fr,
    cv = 0.114105214604767,
    alloc = "optimal",
    domains = "region",
    fpc = "none",
    min_n_domain = data.frame(domain = "region", level = "N", min_n = 25)
  )
  for (out in list(
    capture.output(print(fit)),
    capture.output(print(summary(fit)))
  )) {
    txt <- paste(out, collapse = "\n")
    expect_match(txt, "floor repair raised 'N',", fixed = TRUE)
    expect_no_match(txt, "1_N", fixed = TRUE)
    expect_no_match(txt, "‘", fixed = TRUE)
  }
  ind <- data.frame(
    name = c("a", "b", "c"),
    p = c(0.3, 0.5, 0.4),
    cv = c(0.08, 0.06, 0.07),
    domain = c("north", "north", "south"),
    share = c(0.4, 0.5, 0.6)
  )
  expect_error(
    n_multi(ind, domains = "domain", domain_sampling = "natural"),
    "varies within 'north'$"
  )
  ic <- data.frame(
    name = c("a", "b", "c"),
    p = c(0.3, 0.5, 0.4),
    cv = c(0.08, 0.06, 0.07),
    domain = c("north", "north", "south"),
    area = "x",
    icc_1 = 0.05,
    N_1 = c(100, 120, 90),
    N = 1e5
  )
  expect_error(
    n_cluster(ic, domains = "domain", stage_cost = c(500, 50)),
    "varies in domain 'north'$"
  )
  expect_error(
    n_cluster(ic, domains = c("domain", "area"), stage_cost = c(500, 50)),
    "varies in domain 'domain=north, area=x'$"
  )
})

## A heading over no rows

## Under a budget the two-phase summary has no field rows, and its
## "Field design" heading stood over nothing.
test_that("an empty field block drops its heading", {
  frame4 <- data.frame(
    stratum = c("A", "B", "C", "D"),
    share = c(0.35, 0.25, 0.25, 0.15),
    sd = c(12, 25, 8, 40),
    mean = c(40, 70, 35, 90),
    unit_cost = c(2, 5, 1, 9)
  )
  budget <- capture.output(print(summary(
    n_twophase(frame4, phase1_cost = 1, budget = 50000)
  )))
  expect_false("Integer solution" %in% budget)
  cv <- capture.output(print(summary(
    n_twophase(frame4, phase1_cost = 1, cv = 0.05)
  )))
  expect_true("Integer solution" %in% cv)
  expect_identical(
    .titled_block("Integer solution", list(a = NULL)),
    character(0)
  )
})

## An assessment outside its bounds

## prec_alloc() and prec_twophase() stored .within_bounds FALSE for a
## stratum under min_n_stratum, and neither print nor summary showed it.
## summary()$bounds was NULL for assessments.
test_that("an assessment shows a violated bound and names it", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(500, 2000, 3000),
    mean = c(10, 12, 15),
    sd = c(3, 4, 6)
  )
  a <- prec_alloc(fr, n = c(20, 200, 200), min_n_stratum = 50)
  expect_identical(a$detail$.bound_source, c("min_n_stratum", NA, NA))
  for (out in list(
    capture.output(print(a)),
    capture.output(print(summary(a)))
  )) {
    expect_true(any(grepl("^  bounds +1 violated \\(min_n_stratum\\)$", out)))
  }
  b <- summary(a)$bounds
  expect_identical(b$.within_bounds, c(FALSE, TRUE, TRUE))
  expect_identical(b$lower, c(50, 50, 50))
  ok <- prec_alloc(fr, n = c(60, 200, 200), min_n_stratum = 50)
  expect_false(any(grepl("bounds", capture.output(print(ok)))))
  expect_null(summary(prec_alloc(fr, n = c(20, 200, 200)))$bounds)
  fr2 <- data.frame(
    stratum = c("A", "B"),
    share = c(0.4, 0.6),
    mean = c(10, 12),
    sd = c(3, 4),
    unit_cost = c(2, 3)
  )
  t2 <- prec_twophase(
    fr2,
    n_phase1 = 500,
    n = c(20, 200),
    phase1_cost = 1,
    min_n_stratum = 50,
    max_n_stratum = 150
  )
  expect_identical(t2$detail$.bound_source, c("min_n_stratum", "max_n_stratum"))
  expect_true(any(grepl(
    "^  bounds +2 violated \\(min_n_stratum, max_n_stratum\\)$",
    capture.output(print(t2))
  )))
})

## A read-back that hid its basis

## prec_multi() on an n_multi() fit printed n = 384.1459 without the
## "(continuous optimum)" mark its siblings carry, and without the deff and
## response rate the precision rests on.
test_that("a multi-indicator read-back marks its size and its assumptions", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05),
    deff = 1.5
  )
  fit <- n_multi(ind, resp_rate = 0.8)
  out <- capture.output(print(prec_multi(fit, solution = "continuous")))
  expect_true(any(grepl("^  n +720.2735 \\(continuous solution\\)$", out)))
  expect_true(any(grepl("assumptions +deff = 1.5, resp_rate = 0.8$", out)))
  expect_identical(
    prec_multi(fit, solution = "continuous")$params$solution,
    "continuous"
  )
  changed <- capture.output(print(prec_multi(
    fit,
    resp_rate = 0.9,
    solution = "continuous"
  )))
  expect_true(any(grepl("continuous, from the original fit", changed)))
  plain <- prec_multi(data.frame(name = "a", p = 0.3, n = 400))
  expect_null(plain$params$solution)
})

## Summaries that dropped an input

## summary(n_prop()) warned about a census that the fit did not, n_multi()
## summaries left out N and df, which change n, and change and pooled
## summaries left out their estimand, change summaries the ratio too.
test_that("summaries keep the inputs that set the size, without a new warning", {
  expect_no_warning(summary(n_prop(p = 0.3, moe = 0.001, N = 100)))
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05),
    N = 5000,
    df = 30
  )
  m <- n_multi(ind)
  s <- summary(m)
  expect_identical(s$assumptions$N, 5000)
  expect_identical(s$assumptions$df, 30)
  expect_true(any(grepl("N = 5000, df = 30", capture.output(print(m)))))
  ch <- n_change(
    p = c(0.30, 0.36),
    moe = 0.02,
    overlap = 0.5,
    overlap_cor = 0.5,
    ratio = 1.5
  )
  sc <- summary(ch)
  expect_identical(sc$assumptions$p, c(0.30, 0.36))
  expect_identical(sc$assumptions$ratio, 1.5)
  out <- capture.output(print(sc))
  expect_true(any(grepl("^  p +\\(0.3, 0.36\\)$", out)))
  expect_true(any(grepl("^  ratio +1.5$", out)))
  expect_null(
    summary(n_change(p = c(0.30, 0.36), moe = 0.02))$assumptions$ratio
  )
  po <- summary(n_pooled(p = 0.3, moe = 0.03, occasions = 3))
  expect_identical(po$assumptions$p, 0.3)
  expect_true(any(grepl("^  p +0.3$", capture.output(print(po)))))
})

## A two-phase issue refused in terms of nu

## prec_twophase(n = ) with a zero or too large issue was refused in terms
## of 'nu', an argument the call did not use.
test_that("a bad issue is an error in prec_twophase(), stated in terms of n", {
  fr2 <- data.frame(
    stratum = c("A", "B"),
    share = c(0.4, 0.6),
    mean = c(10, 12),
    sd = c(3, 4),
    unit_cost = c(2, 3)
  )
  expect_error(
    prec_twophase(fr2, n_phase1 = 500, n = c(10, 0), phase1_cost = 1),
    "'n' is 0 for 'B', whose phase-1 share is positive"
  )
  expect_error(
    prec_twophase(fr2, n_phase1 = 500, n = c(10, 400), phase1_cost = 1),
    "'n' exceeds the phase-1 count of 'B'"
  )
  expect_no_error(
    prec_twophase(fr2, n_phase1 = 500, n = c(10, 300), phase1_cost = 1)
  )
})
