test_that("print.svyplan_n outputs correctly", {
  result <- n_prop(p = 0.3, moe = 0.05, deff = 1.5)
  out <- capture.output(print(result))
  expect_match(out[1], "Sample size for proportion")
  expect_match(out[2], "^  n +485$")
  expect_true(any(grepl("deff = 1.5", out, fixed = TRUE)))
})

test_that("print.svyplan_cluster outputs correctly", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  out <- capture.output(print(result))
  expect_identical(out[1], "Optimal cluster allocation (2 stages, budget)")
  expect_match(
    out[2],
    "^  integer solution +[0-9]+ x [0-9]+ \\([0-9]+ units\\)$"
  )
  expect_match(out[3], "^  cv +0\\.[0-9]+$")
})

test_that("print.svyplan_varcomp outputs correctly", {
  set.seed(1019)
  frame <- data.frame(
    income = rnorm(200, 50000, 10000),
    district = rep(1:20, each = 10)
  )
  result <- varcomp(income ~ district, data = frame)
  out <- capture.output(print(result))
  expect_match(out[1], "Variance components")
  expect_identical(
    out[2],
    sprintf("  icc             %s", .fmt_sig(result$icc))
  )
  expect_true(any(grepl("^  between_relvar +[0-9.]+$", out)))
})

test_that("format methods return strings", {
  result <- n_prop(p = 0.3, moe = 0.05)
  expect_true(is.character(format(result)))
  expect_match(format(result), "svyplan_n")
})

test_that("as.integer.svyplan_n returns ceiling", {
  result <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(as.integer(result), ceiling(result$continuous$n))
})

test_that("as.double.svyplan_n returns the integer size", {
  result <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(as.double(result), 323)
})

test_that("as.integer.svyplan_cluster returns the operational stage vector", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_identical(
    as.integer(result),
    setNames(as.integer(result$n), c("stage_1", "stage_2"))
  )
  expect_length(as.integer(result), 2L)
  expect_lte(result$cost, 100000)
})

test_that("cluster integer coercion preserves three-stage names", {
  result <- n_cluster(
    stage_cost = c(500, 50, 5),
    icc = c(0.05, 0.1),
    budget = 100000,
    unit_relvar = 1
  )
  expect_identical(
    names(as.integer(result)),
    c("stage_1", "stage_2", "stage_3")
  )
  expect_identical(unname(as.integer(result)), as.integer(result$n))
})

test_that("print returns invisible(x)", {
  result <- n_prop(p = 0.3, moe = 0.05)
  capture.output(expect_invisible(print(result)))
})

test_that("print shows fixed_cost when > 0", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    fixed_cost = 5000,
    unit_relvar = 1
  )
  out <- capture.output(print(result))
  expect_true(any(grepl("fixed_cost = 5000", out, fixed = TRUE)))
})

test_that("print hides fixed_cost when 0", {
  result <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  out <- capture.output(print(result))
  expect_false(any(grepl("fixed", out)))
})

test_that("print shows field design and continuous solution for cluster", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  out <- capture.output(print(x))
  expect_true(any(grepl("^  integer solution ", out)))
  expect_false(any(grepl("continuous", out)))
  expect_true(any(grepl(
    sprintf("\\(%d units\\)$", x$total_n),
    out
  )))
})

test_that("as.double.svyplan_cluster returns the integer stage sizes", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_equal(as.double(x), x$n)
  expect_length(as.double(x), length(as.integer(x)))
})

test_that("format.svyplan_cluster shows unrounded", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  fmt <- format(x)
  expected_unrounded <- format(
    signif(x$continuous$total_n, 8),
    trim = TRUE,
    scientific = FALSE
  )
  expect_match(fmt, "unrounded")
  expect_true(grepl(expected_unrounded, fmt, fixed = TRUE))
})

test_that("cluster print and format handle pathological stage sizes", {
  x <- structure(
    list(
      n = c(n_psu = 3.99303258914344e-15, n_per_psu = 150518950596651648),
      stages = 2L,
      total_n = 601.027075016102,
      se = NA_real_,
      moe = NA_real_,
      cv = 0.2,
      cost = 30051.3537508051,
      params = list(resp_rate = 1),
      targets = NULL,
      detail = NULL,
      binding = NULL,
      domains = NULL
    ),
    class = c("svyplan_cluster", "list")
  )

  expect_no_error(capture.output(print(x)))
  expect_no_error(format(x))
})

test_that("count printing does not coerce large finite sizes to integers", {
  objects <- list(
    n_prop(p = 0.5, moe = 0.05, resp_rate = 1e-9),
    prec_prop(p = 0.5, n = 3e9),
    prec_mean(var = 100, n = 3e9),
    power_prop(p1 = 0.3, p2 = 0.3001, resp_rate = 1e-4),
    power_mean(var = 100, effect = 0.001, resp_rate = 1e-4),
    n_change(p = c(0.3, 0.31), moe = 0.001, resp_rate = 1e-5),
    n_pooled(p = 0.3, occasions = 2, moe = 0.001, resp_rate = 1e-5),
    n_multi(data.frame(p = 0.5, moe = 0.05), resp_rate = 1e-9)
  )
  for (object in objects) {
    expect_no_error(capture.output(print(object)))
  }
})

test_that("print.svyplan_power shows vector n", {
  res <- power_prop(p1 = 0.30, p2 = 0.35, ratio = 2)
  out <- capture.output(print(res))
  expect_true(any(grepl("^  n1 +[0-9]+$", out)))
  expect_true(any(grepl("^  n2 +[0-9]+$", out)))
  expect_true(any(grepl("^  total n +[0-9]+$", out)))
})

test_that("print.svyplan_power shows method for arcsine", {
  res <- power_prop(p1 = 0.15, p2 = 0.18, method = "arcsine")
  out <- capture.output(print(res))
  expect_true(any(grepl("method = arcsine", out)))
})

test_that("print.svyplan_power shows one-sided", {
  res <- power_prop(p1 = 0.30, p2 = 0.35, alternative = "one.sided")
  out <- capture.output(print(res))
  expect_true(any(grepl("alternative = one.sided", out, fixed = TRUE)))
})

test_that("format.svyplan_power handles vector n", {
  res <- power_mean(effect = 5, var = 100, ratio = 2)
  fmt <- format(res)
  expect_match(fmt, ",")
})

test_that("as.data.frame.svyplan_n returns the alloc detail table", {
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(100, 200),
    sd = c(5, 10)
  )
  res <- n_alloc(frame, n = 50, alloc = "neyman")
  df <- as.data.frame(res)
  expect_identical(df$.solution, rep("integer", 2L))
  expect_identical(df[names(df) != ".solution"], res$detail)
  expect_true(all(c("stratum", ".n", ".weight") %in% names(df)))
})

test_that("as.data.frame.svyplan_n returns domains for n_multi", {
  targets <- data.frame(
    name = "stunting",
    domain = c("urban", "rural"),
    p = c(0.25, 0.35),
    cv = 0.08
  )
  res <- n_multi(targets, domains = "domain")
  tab <- as.data.frame(res, solution = "continuous")
  expect_identical(tab[names(res$continuous$domains)], res$continuous$domains)
  expect_identical(
    tab$.solution,
    rep("continuous", nrow(res$continuous$domains))
  )
  expect_identical(
    as.data.frame(res)[names(res$continuous$domains)],
    res$domains
  )

  no_dom <- n_multi(data.frame(name = "x", p = 0.3, cv = 0.08))
  tab <- as.data.frame(no_dom, solution = "continuous")
  expect_identical(
    tab[names(no_dom$continuous$detail)],
    no_dom$continuous$detail
  )
})

test_that("as.data.frame.svyplan_n returns one-row summary otherwise", {
  res <- n_prop(p = 0.3, moe = 0.05)
  df <- as.data.frame(res)
  expect_equal(nrow(df), 1L)
  expect_equal(df$n, as.numeric(as.integer(res)))
  df <- as.data.frame(res, solution = "continuous")
  expect_equal(df$n, res$continuous$n)
})

test_that("as.data.frame.svyplan_cluster returns one row per solution", {
  res <- n_cluster(
    budget = 100000,
    icc = 0.05,
    unit_relvar = 1,
    stage_cost = c(500, 50)
  )
  df <- as.data.frame(res, solution = c("integer", "continuous"))
  expect_named(
    df,
    c(".solution", "stage_1", "stage_2", ".total_n", ".cv", ".cost")
  )
  expect_identical(df$.solution, c("integer", "continuous"))
  sizes <- unname(as.matrix(df[c("stage_1", "stage_2")]))
  expect_equal(sizes[1, ], unname(as.numeric(as.integer(res))))
  expect_equal(sizes[2, ], unname(res$continuous$n))
  expect_equal(df$.total_n, df$stage_1 * df$stage_2)
  expect_equal(df$.cost, df$stage_1 * (500 + 50 * df$stage_2))
  expect_equal(
    df$.cv,
    sqrt((1 + 0.05 * (df$stage_2 - 1)) / df$.total_n),
    tolerance = 1e-12
  )
  expect_identical(as.data.frame(res), df[1, ])
})

test_that("as.data.frame.svyplan_cluster returns domains when present", {
  targets <- data.frame(
    name = "s",
    domain = c("u", "r"),
    p = c(0.25, 0.35),
    cv = 0.08,
    icc_1 = 0.05
  )
  res <- n_cluster(targets, domains = "domain", stage_cost = c(500, 50))
  both <- as.data.frame(res, solution = c("integer", "continuous"))
  expect_named(
    both,
    c("domain", ".solution", names(res$continuous$domains)[-1L])
  )
  expect_equal(
    both[both$.solution == "continuous", names(res$continuous$domains)],
    res$continuous$domains,
    ignore_attr = TRUE
  )
  expect_equal(
    both[both$.solution == "integer", names(res$continuous$domains)],
    res$domains,
    ignore_attr = TRUE
  )
})

test_that("as.data.frame.svyplan_prec returns a single-indicator summary", {
  res <- prec_prop(p = 0.3, n = 400)
  df <- as.data.frame(res)

  expect_identical(names(df), c("n", "se", "moe", "cv", "rmoe"))
  expect_equal(nrow(df), 1L)
  expect_equal(df$n, 400)
  expect_equal(df$se, res$se)
})

test_that("as.data.frame.svyplan_prec returns cluster stages", {
  res <- prec_cluster(
    n = c(n_psu = 30, n_per_psu = 10),
    icc = 0.05,
    unit_relvar = 1
  )
  df <- as.data.frame(res)

  expect_identical(
    names(df),
    c("n_psu", "n_per_psu", "total_n", "se", "moe", "cv")
  )
  expect_equal(df$total_n, 300)
  expect_equal(df$cv, res$cv)
})

test_that("as.data.frame.svyplan_prec returns detail when available", {
  targets <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.4),
    n = c(400, 500)
  )
  res <- prec_multi(targets)

  expect_identical(as.data.frame(res), res$detail)
})

test_that("as.data.frame.svyplan_power has a stable two-group schema", {
  equal <- power_prop(p1 = 0.30, p2 = 0.35)
  unequal <- power_prop(p1 = 0.30, p2 = 0.35, ratio = 2)
  expected_names <- c(
    ".solution",
    "n1",
    "n2",
    "power",
    "effect",
    "type",
    "solved"
  )

  equal_df <- as.data.frame(equal, solution = "continuous")
  unequal_df <- as.data.frame(unequal, solution = "continuous")
  expect_identical(names(equal_df), expected_names)
  expect_identical(names(unequal_df), expected_names)
  expect_equal(equal_df$n1, equal_df$n2)
  expect_equal(c(unequal_df$n1, unequal_df$n2), unname(unequal$continuous$n))
})

test_that("a single binding constraint prints on one line with the total", {
  z <- .bethel_fixture()
  fit <- n_alloc_joint(z$frame, measures = z$measures, targets = z$targets)
  expect_equal(sum(fit$continuous$constraints$.binding), 1L)
  expect_lt(
    sum(fit$continuous$constraints$.binding),
    nrow(fit$continuous$constraints)
  )

  out <- capture.output(print(fit))
  b <- fit$continuous$constraints[fit$continuous$constraints$.binding, ]
  rows <- out[seq(
    grep("^Binding in the continuous solve$", out) + 2L,
    length(out)
  )]
  expect_length(rows, 1L)
  expect_match(rows, paste0("^", b$name, " "))
  # the total is on the targets line, so one named row of several is clear
  total <- sprintf(
    "%d of %d pass",
    nrow(fit$continuous$constraints),
    nrow(fit$continuous$constraints)
  )
  expect_true(any(grepl(paste0("^  targets +", total, "$"), out)))
  # confirmations that never vary are gone
  expect_false(any(grepl("optimal", out, fixed = TRUE)))
  expect_false(any(grepl("bounds", out, fixed = TRUE)))

  prec_out <- capture.output(
    print(prec_alloc_joint(fit, solution = "continuous"))
  )
  expect_true(any(grepl("^Binding$", prec_out)))
  expect_true(any(grepl(paste0("^  targets +", total, "$"), prec_out)))
})

test_that("active bounds are reported only when some are active", {
  z <- .bethel_fixture()
  bounded <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    min_n_stratum = min(z$frame$N)
  )
  expect_true(any(grepl(
    "^  bounds +[0-9]+ active \\(",
    capture.output(print(bounded))
  )))
})

test_that("print omits the subset label when every constraint is shown", {
  z <- .bethel_fixture()
  z$targets <- z$targets[1L, , drop = FALSE]
  fit <- n_alloc_joint(z$frame, measures = z$measures, targets = z$targets)
  expect_identical(nrow(fit$continuous$constraints), 1L)

  out <- capture.output(print(fit))
  expect_false(any(grepl("showing", out, fixed = TRUE)))
  expect_false(any(grepl("see $constraints", out, fixed = TRUE)))
})

## Probabilities never print as a bound they are not

test_that("a probability that rounds onto a bound keeps its own digits", {
  # Two decimals wherever they read well, and more where rounding would name
  # a value the validators refuse.
  expect_identical(svyplan:::.fmt_prob(0.95), "0.95")
  expect_identical(svyplan:::.fmt_prob(0.8), "0.80")
  expect_identical(svyplan:::.fmt_prob(0.05), "0.05")
  expect_identical(svyplan:::.fmt_prob(0.999), "0.999")
  expect_identical(svyplan:::.fmt_prob(0.9999999), "0.9999999")
  expect_identical(svyplan:::.fmt_prob(0.001), "0.001")
  # The bounds themselves are legal for some arguments and print plainly.
  expect_identical(svyplan:::.fmt_prob(1), "1.00")
  expect_identical(svyplan:::.fmt_prob(0), "0.00")
})

test_that("a response rate below 1 never prints as 1", {
  # The line appears only because the rate is below 1, so showing 1.00 would
  # contradict the test that produced it.
  out <- capture.output(print(n_prop(0.3, moe = 0.05, resp_rate = 0.999)))
  expect_true(any(grepl("resp_rate = 0.999", out, fixed = TRUE)))
  expect_false(any(grepl("resp_rate = 1.00", out, fixed = TRUE)))
  expect_true(any(grepl(
    "resp_rate = 0\\.8$",
    capture.output(print(n_prop(0.3, moe = 0.05, resp_rate = 0.8)))
  )))
})

test_that("allocation and stage response rates never round onto a bound", {
  frame <- data.frame(
    stratum = c("a", "b"),
    N = c(4000, 6000),
    var = c(4, 9),
    mean = c(10, 12)
  )
  out <- capture.output(print(
    n_alloc(frame, cv = 0.05, alloc = "neyman", resp_rate = 0.999)
  ))
  expect_true(any(grepl("resp_rate = 0.999", out, fixed = TRUE)))
  expect_false(any(grepl("resp_rate = 1.00", out, fixed = TRUE)))

  frame$resp_rate <- c(0.999, 0.004)
  out <- capture.output(print(summary(
    n_alloc(frame, cv = 0.05, alloc = "neyman")
  )))
  expect_true(any(grepl(
    "resp_rate +0.004 to 0.999 by stratum",
    out
  )))

  out <- capture.output(print(n_cluster(
    stage_cost = c(500, 50),
    icc = 0.01,
    cv = 0.05,
    unit_relvar = 1,
    resp_rate = c(0.999, 0.004)
  )))
  expect_true(any(grepl("resp_rate = (0.999, 0.004)", out, fixed = TRUE)))
})

test_that("a small alpha prints as itself", {
  out <- capture.output(print(power_mean(var = 100, effect = 2, alpha = 0.001)))
  expect_true(any(grepl("alpha = 0.001", out, fixed = TRUE)))
  expect_false(any(grepl("alpha = 0.00,", out, fixed = TRUE)))
})

## One string per object

test_that("format() returns one string for every result class", {
  frame <- data.frame(
    stratum = c("A", "B", "C", "D"),
    share = c(0.35, 0.25, 0.25, 0.15),
    sd = c(12, 25, 8, 40),
    mean = c(40, 70, 35, 90),
    unit_cost = c(2, 5, 1, 9)
  )
  objects <- list(
    n_prop(p = 0.3, moe = 0.05),
    n_change(p = c(0.3, 0.35), moe = 0.03, ratio = 2),
    n_cluster(stage_cost = c(500, 50), icc = 0.05, cv = 0.05, unit_relvar = 1),
    prec_prop(p = 0.3, n = 400),
    prec_cluster(
      icc = 0.05,
      n = c(n_psu = 50, n_per_psu = 10),
      unit_relvar = 1
    ),
    power_prop(p1 = 0.3, p2 = 0.35),
    n_twophase(frame, phase1_cost = 1, budget = 50000)
  )
  for (x in objects) {
    expect_length(format(x), 1L)
    expect_false(grepl("NA", format(x)), info = class(x)[1L])
  }
  # The pair is each size rounded up, which keeps the requested ratio.
  expect_match(format(objects[[2L]]), "n=2839 then 1420")
  expect_match(format(objects[[5L]]), "cv=0.0539")
  expect_match(
    format(objects[[7L]]),
    "n_phase1=16927, n_phase2=8092, cv=0.0050"
  )
})

test_that("a two-phase result and a two-occasion change convert to tables", {
  frame <- data.frame(
    stratum = c("A", "B", "C", "D"),
    share = c(0.35, 0.25, 0.25, 0.15),
    sd = c(12, 25, 8, 40),
    mean = c(40, 70, 35, 90),
    unit_cost = c(2, 5, 1, 9)
  )
  fit <- n_twophase(frame, phase1_cost = 1, budget = 50000)
  expect_s3_class(fit, "list")
  tab <- as.data.frame(fit, solution = "continuous")
  expect_identical(tab[names(tab) != ".solution"], fit$continuous$detail)
  expect_identical(
    as.data.frame(fit)[names(fit$detail)],
    fit$detail
  )
  change <- as.data.frame(n_change(p = c(0.3, 0.35), moe = 0.03, ratio = 2))
  expect_identical(change$occasion, 1:2)
  expect_null(as.data.frame(n_prop(p = 0.3, moe = 0.05))$occasion)
})

test_that("one-row tables and allocation predictions have rmoe", {
  x <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(
    as.data.frame(x, solution = "continuous")$rmoe,
    x$continuous$rmoe
  )
  expect_equal(as.data.frame(x)$rmoe, x$rmoe)
  p <- prec_prop(p = 0.3, n = 300)
  expect_equal(as.data.frame(p)$rmoe, p$rmoe)
  expect_true(is.na(as.data.frame(prec_mean(var = 100, n = 300))$rmoe))
  a <- n_alloc(
    data.frame(stratum = c("a", "b"), N = c(1000, 2000), p = c(0.2, 0.4)),
    cv = 0.05
  )
  expect_equal(predict(a, data.frame(alpha = 0.05))$.rmoe, a$rmoe)
})

test_that("cv() and SE() read every result class", {
  skip_if_not_installed("survey")
  frame <- data.frame(
    stratum = c("A", "B"),
    share = c(3500, 2500) / 6000,
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  twophase <- n_twophase(frame, phase1_cost = 1, cv = 0.02)
  panel <- n_panel(n_prop(p = 0.3, moe = 0.03), retention = c(0.9, 0.9))
  set.seed(1)
  strata <- strata_bound(rlnorm(500), n_strata = 3, cv = 0.05)
  ## A fit is read at its integer solution, as prec_*() assesses it.
  for (x in list(twophase, panel)) {
    expect_equal(survey::cv(x), x$cv, info = class(x)[1L])
  }
  expect_equal(survey::cv(strata), strata$cv)
  expect_equal(survey::cv(panel), prec_panel(panel)$cv, tolerance = 1e-12)
  expect_equal(survey::SE(panel), prec_panel(panel)$se, tolerance = 1e-12)
  expect_equal(
    survey::SE(twophase),
    prec_twophase(twophase)$se,
    tolerance = 1e-12
  )
  expect_true(is.na(survey::SE(strata)))
})

## summary() without a structured method prints as print() does

test_that("summary() of a result with no structured summary is the result", {
  checked <- character(0)
  for (case in list(
    list("prec_mean", prec_mean(var = 4, n = 100, mean = 2)),
    list("power_prop", power_prop(p1 = 0.30, p2 = 0.35)),
    list(
      "prec_multi",
      prec_multi(data.frame(name = c("a", "b"), p = c(0.3, 0.1), n = 400))
    )
  )) {
    x <- case[[2]]
    s <- summary(x)
    expect_identical(s, x, info = case[[1]])
    out <- capture.output(print(s))
    expect_identical(out, capture.output(print(x)), info = case[[1]])
    expect_false(any(grepl("Length", out)), info = case[[1]])
    checked <- c(checked, case[[1]])
  }
  expect_setequal(checked, c("prec_mean", "power_prop", "prec_multi"))
  expect_error(summary(n_prop(0.3, moe = 0.05), digits = 3), "unused argument")
})
