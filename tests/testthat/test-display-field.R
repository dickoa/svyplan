## Printed blocks that describe the fielded design

test_that("repeated-survey sizes print the single-survey layout", {
  out <- capture.output(print(n_pooled(
    var = 100,
    moe = 2,
    occasions = 3,
    resp_rate = 0.8,
    eligibility_rate = 0.9
  )))
  expect_true("  moe                   2 at 95%" %in% out)
  expect_match(
    paste(trimws(out[(length(out) - 1L):length(out)]), collapse = " "),
    "occasions = 3, var = 100, deff = 1, resp_rate = 0.8, eligibility_rate = 0.9$"
  )
  expect_false(any(grepl("^  se ", out)))
  expect_false(any(grepl("summary()", out, fixed = TRUE)))
  out <- capture.output(print(n_change(var = 100, moe = 2)))
  expect_false(any(grepl("summary()", out, fixed = TRUE)))
})

test_that("the overlap share includes the frame", {
  f <- n_change(
    var = 100,
    moe = 1.5,
    overlap = 0.2,
    overlap_cor = 0.6,
    N = 1200
  )
  vo <- prec_change(
    var = 100,
    n = f$continuous$n,
    overlap = 0.2,
    overlap_cor = 0.6,
    N = 1200
  )$se^2
  vi <- prec_change(var = 100, n = f$continuous$n, N = 1200)$se^2
  expect_equal(f$params$overlap_share, vo / vi, tolerance = 1e-12)
  expect_gt(f$params$overlap_share, 1)
  expect_match(
    paste(capture.output(print(f)), collapse = " "),
    sprintf("%.1f%% of the independent variance", 100 * vo / vi),
    fixed = TRUE
  )
  g <- n_change(var = 100, moe = 1.5, overlap = 0.6, overlap_cor = 0.6)
  expect_equal(g$params$overlap_share, 1 - 0.6 * 0.6, tolerance = 1e-12)
  expect_equal(
    prec_change(g)$params$overlap_share,
    1 - 0.6 * 0.6,
    tolerance = 1e-12
  )
})

test_that("a power print shows the power of the size it prints", {
  f <- power_mean(effect = 4, var = 100, deff = 1.37)
  whole <- ceiling(f$continuous$n)
  at <- power_mean(
    effect = 4,
    var = 100,
    deff = 1.37,
    n = whole,
    power = NULL
  )$power
  expect_equal(f$power, at, tolerance = 1e-12)
  out <- capture.output(print(f))
  expect_identical(out[2], sprintf("  n per group  %d", whole))
  expect_identical(
    out[3],
    sprintf("  power        %s (target 0.8)", .fmt_versus(at, 0.8))
  )
  expect_match(out[5], "var = 100")
  p <- power_prop(p1 = 0.3, p2 = 0.4, ratio = 1.5)
  expect_equal(
    p$power,
    power_prop(p1 = 0.3, p2 = 0.4, n = p$n, power = NULL)$power,
    tolerance = 1e-12
  )
  d <- power_did(treat = c(0.3, 0.4), control = c(0.3, 0.32), outcome = "prop")
  expect_equal(
    d$power,
    power_did(
      treat = c(0.3, 0.4),
      control = c(0.3, 0.32),
      outcome = "prop",
      n = ceiling(d$continuous$n),
      power = NULL
    )$power,
    tolerance = 1e-12
  )
  expect_match(capture.output(print(d))[2], "^  n per arm per wave +[0-9]+$")
})

test_that("the largest domain prints its own binding indicator", {
  ind <- data.frame(
    name = c("a", "b", "a", "b"),
    region = c("N", "N", "S", "S"),
    p = c(0.5, 0.1, 0.3, 0.05),
    moe = c(0.02, 0.03, 0.05, 0.01),
    share = c(0.8, 0.8, 0.2, 0.2)
  )
  x <- n_multi(ind, domains = "region", domain_sampling = "natural")
  expect_identical(x$binding, "b")
  expect_match(
    capture.output(print(x))[3],
    "  largest domain  2401 (binding a)",
    fixed = TRUE
  )
})

test_that("the two-phase print reads the pool phase 1 classifies", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(0.6, 0.4),
    sd = c(12, 25),
    unit_cost = c(20, 50)
  )
  x <- n_twophase(
    fr,
    phase1_cost = 1,
    cv = 0.05,
    mean = 50,
    resp_rate = 0.9,
    eligibility_rate = 0.7
  )
  tab <- svyplan:::.twophase_strata_rows(x)
  pinned <- x$detail$take_all
  expect_true(any(pinned))
  ## A pinned stratum takes its whole pool, floor(n_1 * 0.63 * share).
  n1 <- x$n[["n_phase1"]]
  pool <- floor(n1 * 0.63 * fr$share[pinned])
  expect_identical(x$detail$.n_issued[pinned], pool)
  expect_equal(
    as.numeric(tab$nu[pinned]),
    pool / (fr$share[pinned] * n1),
    tolerance = 1e-3
  )
  expect_true(all(as.numeric(tab$nu[pinned]) <= 0.63))
})

test_that("stratum labels follow the assignment rule", {
  set.seed(1)
  x <- round(rlnorm(2000, 3, 1))
  s <- strata_bound(
    x,
    n_strata = 4,
    n = 200,
    method = "cumrootf",
    take_all_above = 150
  )
  cut_at <- predict(s, s$boundaries)
  expect_identical(as.integer(cut_at), 1:3 + c(0L, 0L, 1L))
  expect_identical(
    levels(cut_at),
    c("[-Inf,20]", "(20,55]", "(55,150)", "[150,Inf]")
  )
  expect_equal(as.vector(table(predict(s, x))), s$strata$N)
  expect_identical(
    svyplan:::.strata_interval_labels(c(1, 20, 55, 150, 907), FALSE),
    c("[1,20]", "(20,55]", "(55,150]", "(150,907]")
  )
})

test_that("the power curve holds the solved point and stops at N", {
  small <- power_mean(effect = 20, var = 100)
  expect_lt(small$continuous$n, 10)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_no_warning(plot(small))
  b <- power_prop(p1 = 0.3, p2 = 0.4, N = 400)
  reach <- svyplan:::.power_curve_reach(b, b$continuous$n, 3 * b$continuous$n)
  expect_lt(reach, 3 * b$continuous$n)
  expect_false(is.na(svyplan:::.power_curve_grid(b, reach)))
  expect_true(is.na(svyplan:::.power_curve_grid(b, reach + 1)))
  d <- power_did(
    treat = c(0.3, 0.4),
    control = c(0.3, 0.32),
    outcome = "prop",
    n = 300,
    power = 0.8,
    effect = NULL,
    N = 2000
  )
  expect_no_warning(plot(d))
})

test_that("summaries keep numbers and every repeated-survey assumption", {
  x <- n_panel(
    n_prop(p = 0.3, moe = 0.05),
    retention = c(0.9, 0.85, 0.8),
    design = "rotating",
    start = "gradual"
  )
  s <- summary(x)
  expect_true(all(vapply(
    s$waves[c("retention", "resp_prob", "n_resp", "se", "moe")],
    is.numeric,
    logical(1L)
  )))
  expect_true(all(vapply(
    s$periods[c("entrants", "n_resp", "se")],
    is.numeric,
    logical(1L)
  )))
  expect_identical(
    summary(n_change(var = 100, moe = 2))$assumptions$overlap_draw,
    "fixed"
  )
  expect_identical(
    summary(n_pooled(
      var = 100,
      moe = 2,
      occasions = 3,
      overlap_draw = "independent"
    ))$assumptions$overlap_draw,
    "independent"
  )
})
