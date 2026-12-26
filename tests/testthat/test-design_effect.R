test_that("clustering component follows the two-stage variance model", {
  expect_equal(as.double(design_effect(icc = 0.05, take = 25)), 2.2)
  expect_equal(as.double(design_effect(icc = 0, take = 25)), 1)
  expect_equal(as.double(design_effect(icc = 1, take = 25)), 25)
  expect_equal(as.double(design_effect(icc = 0.05, take = 1)), 1)
  expect_equal(
    as.double(design_effect(icc = 0.05, take = 25, var_ratio = 1.5)),
    1.5 * 2.2
  )
})

test_that("clustering component follows the three-stage variance model", {
  d <- c(0.01, 0.05)
  # var_ratio_2 is the within-PSU counterpart of var_ratio_1, so the pair is not free.
  var_ratio <- c(1.2, 1.2 * (1 - d[1]))
  expected <- var_ratio[1] * d[1] * 10 * 4 + var_ratio[2] * (1 + d[2] * 3)
  expect_equal(
    as.double(design_effect(icc = d, take = c(10, 4), var_ratio = var_ratio)),
    expected
  )
  # With var_ratio unset, var_ratio_2 follows from var_ratio_1 * (1 - icc_1): the
  # decomposition leaves it no freedom.
  expect_equal(
    as.double(design_effect(icc = d, take = c(10, 4))),
    d[1] * 40 + (1 - d[1]) * (1 + d[2] * 3)
  )
})

test_that("clustering component reproduces prec_cluster precision exactly", {
  specs <- list(
    list(cost = c(500, 50), icc = 0.05, var_ratio = 1, unit_relvar = 1),
    list(
      cost = c(500, 100, 50),
      icc = c(0.01, 0.05),
      var_ratio = 1,
      unit_relvar = 1
    ),
    list(
      cost = c(500, 100, 50),
      icc = c(0.01, 0.05),
      var_ratio = c(1.2, 1.2 * 0.99),
      unit_relvar = 2
    )
  )
  for (spec in specs) {
    plan <- n_cluster(
      stage_cost = spec$cost,
      icc = spec$icc,
      var_ratio = spec$var_ratio,
      unit_relvar = spec$unit_relvar,
      cv = 0.05
    )
    deff <- as.double(design_effect(plan, solution = "continuous"))
    expect_equal(
      deff,
      plan$continuous$cv^2 * plan$continuous$total_n / spec$unit_relvar
    )
    expect_equal(
      effective_n(plan, solution = "continuous"),
      spec$unit_relvar / plan$continuous$cv^2
    )
  }
})

test_that("named icc and var_ratio vectors are reordered to canonical stage order", {
  straight <- design_effect(
    icc = c(0.01, 0.05),
    take = c(10, 4),
    var_ratio = c(1.2, 1.2 * 0.99)
  )
  swapped <- design_effect(
    icc = c(icc_2 = 0.05, icc_1 = 0.01),
    take = c(10, 4),
    var_ratio = c(var_ratio_2 = 1.2 * 0.99, var_ratio_1 = 1.2)
  )
  expect_equal(as.double(swapped), as.double(straight))
})

test_that("clustering component validates its inputs", {
  expect_error(design_effect(icc = 0.05), "both 'icc' and 'take'")
  expect_error(design_effect(take = 25), "both 'icc' and 'take'")
  expect_error(design_effect(icc = 1.2, take = 25), "in \\[0, 1\\]")
  expect_error(design_effect(icc = -0.1, take = 25), "in \\[0, 1\\]")
  expect_error(
    design_effect(icc = c(0.1, 0.2, 0.3), take = c(5, 2)),
    "must have length 3"
  )
  expect_error(
    design_effect(icc = c(0.01, 0.05), take = 10),
    "must have length 2"
  )
  expect_error(
    design_effect(icc = 0.05, take = c(10, 4)),
    "must have length 1"
  )
  expect_error(
    design_effect(icc = 0.05, take = 0.5),
    ">= 1"
  )
  expect_error(
    design_effect(icc = c(0.01, 0.05), take = c(10, 4), var_ratio = c(1, 2, 3)),
    "'var_ratio' must contain 1 or 2"
  )
  expect_error(
    design_effect(icc = 0.05, take = 25, var_ratio = -1),
    "positive finite"
  )
})

test_that("weighting component is Kish's weighting loss", {
  w <- c(1, 1, 1, 1, 5)
  expect_equal(
    as.double(design_effect(weights = w)),
    length(w) * sum(w^2) / sum(w)^2
  )
  expect_equal(as.double(design_effect(weights = rep(3, 100))), 1)
  expect_equal(
    as.double(design_effect(weights = w)),
    as.double(design_effect(weights = 7 * w))
  )
  set.seed(9)
  expect_gte(as.double(design_effect(weights = runif(50, 1, 9))), 1)
})

test_that("weighting component from an allocation matches expanded weights", {
  N <- c(50000, 120000)
  n <- c(600, 400)
  w <- rep(N / n, times = n)
  expect_equal(
    as.double(design_effect(strata = data.frame(N = N, n = n))),
    as.double(design_effect(weights = w))
  )
})

test_that("proportional allocation costs nothing in weighting", {
  N <- c(4000, 3000, 3000)
  prop <- 600 * N / sum(N)
  expect_equal(
    as.double(design_effect(strata = data.frame(N = N, n = prop))),
    1
  )
})

test_that("stratification component is the proportional-allocation gain", {
  frame <- data.frame(N = c(50000, 120000), sd = c(12, 20), mean = c(55, 48))
  share <- frame$N / sum(frame$N)
  within <- sum(share * frame$sd^2)
  mu <- sum(share * frame$mean)
  between <- sum(share * (frame$mean - mu)^2)
  expect_equal(
    as.double(design_effect(strata = frame)),
    within / (within + between)
  )
  expect_lte(as.double(design_effect(strata = frame)), 1)
})

test_that("stratification gain is 1 when stratum means are equal", {
  frame <- data.frame(N = c(100, 200), sd = c(3, 5), mean = c(7, 7))
  expect_equal(as.double(design_effect(strata = frame)), 1)
})

test_that("var and p are accepted as aliases of sd and mean", {
  a <- design_effect(
    strata = data.frame(N = c(10, 20), sd = c(0.2, 0.3), mean = c(0.5, 0.8))
  )
  b <- design_effect(
    strata = data.frame(N = c(10, 20), var = c(0.04, 0.09), p = c(0.5, 0.8))
  )
  expect_equal(as.double(a), as.double(b))
})

test_that("components multiply", {
  frame <- data.frame(
    N = c(50000, 120000),
    n = c(600, 400),
    sd = c(12, 20),
    mean = c(55, 48)
  )
  full <- design_effect(icc = 0.05, take = 25, strata = frame)
  parts <- attr(full, "components")
  expect_named(parts, c("cluster", "weight", "strata"))
  expect_equal(as.double(full), prod(parts))
  expect_equal(
    unname(parts[["cluster"]]),
    as.double(design_effect(icc = 0.05, take = 25))
  )
})

test_that("the weighting component may only be supplied once", {
  frame <- data.frame(N = c(10, 20), n = c(5, 5))
  expect_error(
    design_effect(weights = c(1, 2), strata = frame),
    "either 'weights' or 'n' in 'strata'"
  )
})

test_that("at least one component is required", {
  expect_error(design_effect(), "no design components")
})

test_that("strata table is validated", {
  expect_error(design_effect(strata = list(N = 1)), "non-empty data frame")
  expect_error(
    design_effect(strata = data.frame(n = 1:2)),
    "must have an 'N' column"
  )
  expect_error(
    design_effect(strata = data.frame(N = c(10, 20))),
    "requires 'n' .* or 'sd' and 'mean'"
  )
  expect_error(
    design_effect(strata = data.frame(N = c(10, 20), n = c(20, 5))),
    "cannot exceed"
  )
  expect_error(
    design_effect(strata = data.frame(N = c(10, -1), n = c(5, 1))),
    "must be positive"
  )
  expect_error(
    design_effect(strata = data.frame(N = c(10, 20), n = c(NA, 5))),
    "finite non-missing"
  )
  expect_error(
    design_effect(
      strata = data.frame(N = c(10, 20), sd = c(-1, 2), mean = c(1, 2))
    ),
    "must be non-negative"
  )
  expect_error(
    design_effect(strata = data.frame(N = c(10, 20), sd = c(1, 2))),
    "requires 'mean'"
  )
  expect_error(
    design_effect(
      strata = data.frame(N = c(10, 20), sd = c(0, 0), mean = c(0, 0))
    ),
    "no within-stratum variability"
  )
  # a stratification that explains everything has a component of zero, which
  # is not a design effect either
  expect_error(
    design_effect(
      strata = data.frame(N = c(10, 20), sd = c(0, 0), mean = c(7, 9))
    ),
    "no within-stratum variability"
  )
})

test_that("the stratification component does not depend on the outcome's unit", {
  s <- data.frame(N = c(1000, 2000), sd = c(2, 3), mean = c(10, 12))
  ref <- design_effect(strata = s)$deff
  for (scale in c(1e-4, 1e-9, 1e-20)) {
    rescaled <- transform(s, sd = sd * scale, mean = mean * scale)
    expect_equal(design_effect(strata = rescaled)$deff, ref)
  }
})

test_that("weights are validated", {
  expect_error(design_effect(weights = c(1, 0, 2)), "only positive")
  expect_error(design_effect(weights = c(1, NA)), "must not contain NA")
  expect_error(design_effect(weights = c(1, Inf)), "only finite")
  expect_error(design_effect(weights = c(1, -Inf)), "only finite")
  expect_error(design_effect(weights = character(0)), "non-empty numeric")
})

test_that("a bare numeric first argument is an error that names the components", {
  expect_error(design_effect(runif(10, 1, 5)), "components by name")
  expect_error(design_effect(runif(10, 1, 5)), "survey::svymean")
})

test_that("varcomp supplies icc and var_ratio, the design supplies the takes", {
  set.seed(314)
  frame <- data.frame(
    income = rnorm(200, 50000, 10000),
    district = rep(1:20, each = 10)
  )
  vc <- varcomp(income ~ district, data = frame)
  expect_equal(
    as.double(design_effect(vc, take = 25)),
    unname(vc$var_ratio * (1 + vc$icc * 24))
  )
  expect_error(design_effect(vc), "both 'icc' and 'take'")
})

test_that("three-stage varcomp needs both takes", {
  # A frame with genuine nesting, so the estimated components are stable
  # enough to be internally consistent.
  set.seed(1618)
  district <- rep(1:20, each = 60)
  village <- rep(1:200, each = 6)
  frame <- data.frame(
    income = 50000 +
      rnorm(20, 0, 4000)[district] +
      rnorm(200, 0, 3000)[village] +
      rnorm(1200, 0, 9000),
    district = district,
    village = village
  )
  vc <- varcomp(income ~ district / village, data = frame)
  expect_error(design_effect(vc, take = 5), "must have length 2")
  expect_s3_class(design_effect(vc, take = c(5, 4)), "svyplan_deff")
})

test_that("a stratified varcomp is an error that names its table", {
  set.seed(11)
  d <- data.frame(
    y = rnorm(120),
    ea = rep(1:12, each = 10),
    region = rep(c("N", "S"), each = 60)
  )
  vc <- varcomp(y ~ ea, data = d, strata = ~region)
  expect_error(design_effect(vc, take = 10), "stratified varcomp")
})

test_that("an allocation returns its own variance ratio, not a decomposition", {
  frame <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  alloc <- n_alloc(frame, n = 600)
  deff <- design_effect(alloc, solution = "continuous")
  parts <- attr(deff, "components")
  expect_named(parts, "allocation")

  d <- alloc$continuous$detail
  W <- d$N / sum(d$N)
  total <- sum(W * d$sd^2) + sum(W * (d$mean - sum(W * d$mean))^2)
  expect_equal(
    as.double(deff),
    sum(d$.n) * sum(W^2 * d$sd^2 / d$.n) / total
  )
})

test_that("extra weights are an additional Kish factor on the allocation", {
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(1e5, 1e5),
    sd = c(1, 2),
    mean = c(1, 1)
  )
  alloc <- n_alloc(frame, n = 200, alloc = "neyman")
  extra <- rep(c(1, 4), c(150, 50))
  deff <- design_effect(alloc, weights = extra)
  parts <- attr(deff, "components")

  expect_named(parts, c("allocation", "weight"))
  expect_equal(unname(parts[["allocation"]]), as.double(design_effect(alloc)))
  expect_equal(
    unname(parts[["weight"]]),
    as.double(design_effect(weights = extra))
  )
  expect_equal(as.double(deff), prod(unname(parts)))
})

test_that("a generalized allocation has no single variance ratio", {
  frame <- data.frame(
    stratum = c("North urban", "North rural", "South urban"),
    region = c("North", "North", "South"),
    N = c(1000, 1800, 1200)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("coverage", "income"), each = 3),
    p = c(0.5, 0.4, 0.6, NA, NA, NA),
    mean = c(NA, NA, NA, 50, 55, 60),
    sd = c(NA, NA, NA, 10, 12, 15)
  )
  targets <- data.frame(
    name = c("coverage", "income"),
    domain = c(".overall", "region"),
    level = c(NA, "North"),
    cv = c(0.06, NA),
    moe = c(NA, 3)
  )
  fit <- n_alloc_joint(frame, measures = measures, targets = targets)
  expect_error(design_effect(fit), "do not share one variance ratio")
  expect_error(effective_n(fit), "do not share one variance ratio")
})

test_that("an allocation without stratum means cannot form a ratio", {
  frame <- data.frame(stratum = c("A", "B"), N = c(1e5, 1e5), sd = c(1, 2))
  alloc <- n_alloc(frame, n = 200, alloc = "neyman")
  expect_error(design_effect(alloc), "not identified")
  expect_error(design_effect(alloc), "prec_alloc")
})

test_that("a clustered allocation contributes its stratum cluster factors", {
  frame <- data.frame(
    stratum = c("Urban", "Rural"),
    N = c(50000, 150000),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    cost_1 = c(300, 600),
    cost_2 = c(40, 60)
  )
  alloc <- n_alloc(frame, cv = 0.05)
  deff <- design_effect(alloc, solution = "continuous")
  d <- alloc$continuous$detail
  # the per-stratum factors enter the ratio stratum by stratum, not averaged
  factor_h <- 1 + frame$icc_1 * (d$.take_2 - 1)
  W <- d$N / sum(d$N)
  total <- sum(W * d$sd^2) + sum(W * (d$mean - sum(W * d$mean))^2)
  expect_equal(
    as.double(deff),
    sum(d$.n) * sum(W^2 * d$sd^2 * factor_h / d$.n) / total
  )
})

test_that("a clustered allocation deff is the exact variance ratio when sd agree", {
  # with equal stratum sd the Kish product is exact, whatever the sizes,
  # means, takes and var_ratio are
  base <- data.frame(
    stratum = c("A", "B"),
    N = c(3e5, 1.7e6),
    sd = c(2, 2),
    mean = c(10, 14),
    icc_1 = c(0.01, 0.20),
    var_ratio_1 = c(1.3, 0.8),
    take_2 = 10,
    cost_1 = 100,
    cost_2 = 1
  )
  for (tweak in list(
    base,
    transform(base, mean = c(12, 12)),
    transform(base, N = c(1e6, 1e6)),
    transform(base, var_ratio_1 = c(1, 1))
  )) {
    fit <- n_alloc(tweak, n = 2000, alloc = "neyman")
    d <- fit$continuous$detail
    W <- d$N / sum(d$N)
    D_h <- tweak$var_ratio_1 * (1 + tweak$icc_1 * (d$.take_2 - 1))
    S2 <- sum(W * d$sd^2) + sum(W * (d$mean - sum(W * d$mean))^2)
    exact <- sum(d$.n) * sum(W^2 * d$sd^2 * D_h / d$.n) / S2
    expect_equal(
      as.double(design_effect(fit, solution = "continuous")),
      exact,
      tolerance = 1e-8
    )
  }
})

test_that("a result with one indicator returns its input design effect", {
  fits <- list(
    n_prop(p = 0.3, moe = 0.05, deff = 1.5),
    n_mean(sd = 10, moe = 1, deff = 1.5),
    n_change(p = c(0.3, 0.4), moe = 0.05, deff = 1.5),
    n_pooled(p = 0.3, occasions = 3, moe = 0.05, deff = 1.5),
    prec_prop(0.3, 400, deff = 1.5),
    prec_change(p = c(0.3, 0.4), n = 400, deff = 1.5)
  )
  for (fit in fits) {
    expect_s3_class(design_effect(fit), "svyplan_deff")
    expect_equal(as.double(design_effect(fit)), 1.5)
  }
  expect_equal(as.double(design_effect(n_prop(p = 0.3, moe = 0.05))), 1)
  expect_error(
    design_effect(n_multi(data.frame(p = 0.3, moe = 0.05))),
    "each indicator"
  )
  expect_error(
    design_effect(fits[[1]], weights = c(1, 2)),
    "'weights' cannot be combined"
  )
  expect_error(design_effect(fits[[5]], aux_r2 = 0.2), "'aux_r2' cannot be")
})

test_that("design effects can be used directly and combined", {
  deff <- design_effect(icc = 0.05, take = 20)
  expect_s3_class(deff, "svyplan_deff")
  expect_true(is.numeric(deff))
  expect_length(deff, 1L)
  expect_equal(as.double(deff), 1.95)

  by_deff <- n_prop(p = 0.3, moe = 0.05, deff = deff)
  by_number <- n_prop(p = 0.3, moe = 0.05, deff = 1.95)
  expect_equal(by_deff$continuous$n, by_number$continuous$n)

  expect_equal(deff * 2, 3.9)
  expect_false(inherits(deff * 2, "svyplan_deff"))
  expect_equal(sqrt(deff), sqrt(1.95))
  expect_false(inherits(sqrt(deff), "svyplan_deff"))
  expect_true(deff > 1)
})

test_that("display and export methods are explicit", {
  deff <- design_effect(
    icc = 0.05,
    take = 20,
    strata = data.frame(
      N = c(10, 20),
      n = c(5, 5),
      sd = c(2, 3),
      mean = c(5, 8)
    )
  )
  out <- capture.output(print(deff))
  expect_identical(
    out[1:2],
    c(
      "Design effect (planning)",
      sprintf("  deff        %s", .fmt_sig(as.double(deff)))
    )
  )
  expect_match(
    paste(out, collapse = " "),
    "clustering [0-9.]+, weighting [0-9.]+,"
  )
  expect_false(any(grepl("icc = ", out, fixed = TRUE)))

  s <- summary(deff)
  expect_s3_class(s, "summary.svyplan_deff")
  expect_equal(s$deff, as.double(deff))
  expect_identical(s$components, attr(deff, "components"))
  expect_identical(s$notes, attr(deff, "notes"))
  expect_output(print(s), "Design effect summary")
  expect_output(print(s), "clustering")
  expect_output(print(s), "weighting")
  expect_output(print(s), "stratification")
  expect_output(print(s), "overall")
  expect_output(print(s), "the components multiply")
  expect_output(print(s), "approximate multiplicative decomposition")
  expect_identical(format(deff), format(as.double(deff)))

  df <- as.data.frame(deff)
  expect_equal(nrow(df), 1L)
  expect_named(df, c("deff", "deff_cluster", "deff_weight", "deff_strata"))
  expect_equal(df$deff, as.double(deff))
  expect_equal(df$deff, df$deff_cluster * df$deff_weight * df$deff_strata)
})

test_that("a one-component summary names its model without a product note", {
  deff <- design_effect(icc = 0.05, take = 25, var_ratio = 1.4)
  shown <- capture.output(summary(deff))

  expect_match(paste(shown, collapse = "\n"), "clustering\\s+3\\.08\n")
  expect_match(paste(shown, collapse = "\n"), "overall\\s+3\\.08\n")
  expect_true(any(grepl("^  basis +cluster variance model$", shown)))
  expect_true(any(grepl("var_ratio = 1.4", shown, fixed = TRUE)))
  expect_false(any(grepl("components multiply", shown, fixed = TRUE)))
})

test_that("three-stage summary discloses both ICCs, takes, and variance ratios", {
  deff <- design_effect(
    icc = c(0.01, 0.05),
    take = c(10, 4),
    var_ratio = c(1.2, 1.1)
  )
  shown <- paste(capture.output(summary(deff)), collapse = "\n")

  expect_match(shown, "icc = \\(0.01, 0.05\\)")
  expect_match(shown, "take = \\(10, 4\\)")
  expect_match(gsub("\n +", " ", shown), "var_ratio = \\(1.2, 1.1\\)")
})

test_that("allocation summaries distinguish direct and adjusted ratios", {
  frame <- data.frame(
    stratum = c("Urban", "Rural"),
    N = c(50000, 150000),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    cost_1 = c(300, 600),
    cost_2 = c(40, 60)
  )
  alloc <- n_alloc(frame, cv = 0.05)
  direct <- paste(
    capture.output(summary(design_effect(alloc))),
    collapse = "\n"
  )
  adjusted <- paste(
    capture.output(summary(design_effect(alloc, weights = c(1, 1, 2, 2)))),
    collapse = "\n"
  )

  expect_match(direct, "basis  direct allocation variance ratio\n")
  expect_match(direct, "per-stratum clustering")
  expect_match(
    adjusted,
    "direct allocation variance ratio with a Kish weighting adjustment"
  )
  expect_match(adjusted, "the components multiply")
})

test_that("an unused argument is an error", {
  expect_error(
    design_effect(icc = 0.05, take = 20, methd = "kish"),
    "unused argument.*methd"
  )
  expect_error(
    design_effect(
      n_cluster(
        stage_cost = c(500, 50),
        icc = 0.05,
        cv = 0.05,
        unit_relvar = 1
      ),
      methd = "kish"
    ),
    "unused argument.*methd"
  )
})

test_that("the three-stage factor reduces to var_ratio_1 without clustering", {
  # D = var_ratio_1 icc_1 m q + var_ratio_2 (1 + icc_2 (q - 1)). At m = q = 1 no
  # clustering is left, so D must be var_ratio_1. That holds only when
  # var_ratio_2 = var_ratio_1 (1 - icc_1), which is why var_ratio_2 is derived rather than
  # defaulted to 1.
  for (d1 in c(0.01, 0.05, 0.2304)) {
    for (kp in c(1, 1.4)) {
      expect_equal(
        as.double(design_effect(
          icc = c(d1, 0.15),
          take = c(1, 1),
          var_ratio = kp
        )),
        kp
      )
    }
  }
})

test_that("the three-stage factor matches the exact variance decomposition", {
  # With components (sigma1^2, sigma2^2, sigma3^2) summing to S^2, the design
  # effect of an a x m x q design is 1 + d1(mq - 1) + d2(q - 1) on
  # total-referenced deltas. The package's within-PSU-referenced icc_2 is
  # d2 / (1 - d1).
  s1 <- 1.2
  s2 <- 0.9
  s3 <- 2.0
  total <- s1^2 + s2^2 + s3^2
  d1 <- s1^2 / total
  d2 <- s2^2 / total
  icc_2 <- d2 / (1 - d1)

  for (spec in list(
    c(m = 1, q = 1),
    c(m = 4, q = 3),
    c(m = 8, q = 5),
    c(m = 10, q = 1)
  )) {
    m <- spec[["m"]]
    q <- spec[["q"]]
    expect_equal(
      as.double(design_effect(icc = c(d1, icc_2), take = c(m, q))),
      1 + d1 * (m * q - 1) + d2 * (q - 1),
      tolerance = 1e-10
    )
  }
})

test_that("an icc_1 of 1 identifies no three-stage design", {
  expect_error(
    design_effect(icc = c(1, 0.15), take = c(4, 3)),
    "leaves no within-stage variance"
  )
})

test_that("as.list gives the same fields as as.data.frame", {
  deff <- design_effect(
    icc = 0.05,
    take = 20,
    strata = data.frame(
      N = c(10, 20),
      n = c(5, 5),
      sd = c(2, 3),
      mean = c(5, 8)
    )
  )

  lst <- as.list(deff)
  expect_type(lst, "list")
  expect_identical(lst, as.list(as.data.frame(deff)))
  expect_named(lst, c("deff", "deff_cluster", "deff_weight", "deff_strata"))
  expect_equal(lst$deff, as.double(deff))
  expect_equal(lst$deff, lst$deff_cluster * lst$deff_weight * lst$deff_strata)
})

test_that("as.list on a one-component design effect repeats the overall value", {
  lst <- as.list(design_effect(icc = 0.05, take = 25))
  expect_named(lst, c("deff", "deff_cluster"))
  expect_equal(lst$deff, 2.2)
  expect_equal(lst$deff_cluster, 2.2)
})

test_that("components are reachable by name through $ and [[", {
  deff <- design_effect(
    icc = 0.05,
    take = 20,
    strata = data.frame(
      N = c(10, 20),
      n = c(5, 5),
      sd = c(2, 3),
      mean = c(5, 8)
    )
  )

  expect_equal(deff$deff, as.double(deff))
  expect_equal(deff$deff_cluster, 1.95)
  expect_equal(deff$deff_strata, as.list(deff)$deff_strata)

  # every access route agrees on names and values
  for (nm in names(as.list(deff))) {
    expect_equal(deff[[nm]], as.list(deff)[[nm]])
    expect_equal(deff[[nm]], as.data.frame(deff)[[nm]])
  }

  # a numeric index still reads the underlying vector
  expect_equal(deff[[1L]], as.double(deff))
})

test_that("naming a field a design effect lacks is an error", {
  deff <- design_effect(icc = 0.05, take = 25)
  expect_error(deff$deff_strata, "no field 'deff_strata'")
  expect_error(deff$deff_strata, "available: deff, deff_cluster")
  expect_error(deff[["nope"]], "no field 'nope'")
})

test_that("an unused argument of as.list is an error", {
  deff <- design_effect(icc = 0.05, take = 25)
  expect_error(as.list(deff, methd = "kish"), "unused argument.*methd")
})

test_that("design_effect and effective_n read a prec_cluster result", {
  p <- prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 1)

  deff <- design_effect(p)
  expect_s3_class(deff, "svyplan_deff")
  expect_equal(as.double(deff), 1 + 0.05 * (12 - 1))
  expect_equal(effective_n(p), 600 / (1 + 0.05 * 11))

  # the n_cluster route agrees on the same design
  expect_equal(as.double(design_effect(p)), as.double(deff))
})

test_that("other prec types return the deff given as input", {
  pp <- prec_prop(p = 0.3, n = 400, deff = 1.5)
  expect_equal(as.double(design_effect(pp)), 1.5)
  expect_equal(effective_n(pp), 400 / 1.5)
  expect_error(
    design_effect(pp, strata = data.frame(N = 1:2, n = 1:2)),
    "'strata' cannot be combined"
  )
})

test_that("a planning design effect cannot be modified in place", {
  d <- design_effect(icc = 0.05, take = 5)
  expect_error(
    {
      d[1] <- 99
    },
    "cannot be modified in place"
  )
  expect_error(
    {
      d[[1]] <- 99
    },
    "cannot be modified in place"
  )
  expect_error(pmax(d, 99), "cannot be modified in place")
  # A replacement would leave the value no longer the product of the
  # components the object still carries.
  expect_equal(as.double(d), prod(attr(d, "components")), tolerance = 1e-12)
})

## Cluster results read the responding take

test_that("effective_n() of a cluster result equals 1 / cv^2", {
  cases <- list(
    list(resp_rate = 0.5),
    list(resp_rate = c(0.5, 1)),
    list(resp_rate = 0.5, eligible_per_unit = 0.41),
    list(resp_rate = 0.9, eligible_per_unit = 2),
    list(resp_rate = c(0.8, 0.7), eligible_per_unit = 1.5)
  )
  for (rates in cases) {
    x <- do.call(
      prec_cluster,
      c(list(c(100, 20), icc = 0.05, unit_relvar = 1), rates)
    )
    expect_equal(effective_n(x), 1 / x$cv^2)
    rr <- rates[["resp_rate"]] %||% 1
    r_u <- if (length(rr) == 2L) rr[2L] else rr[1L]
    take <- 20 * r_u * (rates[["eligible_per_unit"]] %||% 1)
    expect_equal(as.double(design_effect(x)), 1 + 0.05 * (take - 1))
  }
  z <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1,
    resp_rate = 0.5,
    stage_n = c(NA, 20)
  )
  expect_equal(effective_n(z, solution = "continuous"), 1 / z$continuous$cv^2)
  e <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1,
    resp_rate = 0.9,
    eligible_per_unit = 2.3,
    stage_n = c(NA, 20)
  )
  expect_equal(effective_n(e, solution = "continuous"), 1 / e$continuous$cv^2)
})

test_that("a three-stage result reads the SSU and ultimate responding takes", {
  x <- prec_cluster(
    c(50, 6, 10),
    icc = c(0.05, 0.1),
    resp_rate = c(0.9, 0.8, 0.7),
    eligible_per_unit = 1.4,
    unit_relvar = 1
  )
  expect_equal(effective_n(x), 1 / x$cv^2)
  expect_equal(
    as.double(design_effect(x)),
    as.double(design_effect(
      icc = c(0.05, 0.1),
      take = c(6 * 0.8, 10 * 0.7 * 1.4),
      var_ratio = x$params$var_ratio
    ))
  )
})

test_that("an allocation's design effect reads a frame deff like the argument", {
  frame <- data.frame(
    stratum = c("a", "b"),
    N = c(1000, 2000),
    mean = c(10, 20),
    sd = c(5, 10)
  )
  from_frame <- n_alloc(transform(frame, deff = c(2, 3)), n = 200)
  from_arg <- n_alloc(frame, n = 200, deff = c(2, 3))
  expect_equal(from_frame$continuous$cv, from_arg$continuous$cv)
  expect_equal(
    as.double(design_effect(from_frame, solution = "continuous")),
    as.double(design_effect(from_arg, solution = "continuous"))
  )
  expect_equal(
    as.double(design_effect(from_frame, solution = "continuous")),
    1.988455,
    tolerance = 1e-6
  )
  expect_equal(
    effective_n(from_frame, solution = "continuous"),
    effective_n(from_arg, solution = "continuous")
  )

  cluster <- transform(frame, take_2 = 10, icc_1 = c(0.03, 0.06))
  from_frame <- n_alloc(transform(cluster, deff = c(1.2, 1.5)), n = 1000)
  from_arg <- n_alloc(cluster, n = 1000, deff = c(1.2, 1.5))
  expect_equal(
    as.double(design_effect(from_frame, solution = "continuous")),
    as.double(design_effect(from_arg, solution = "continuous"))
  )
  expect_gt(
    as.double(design_effect(from_frame, solution = "continuous")),
    as.double(design_effect(n_alloc(cluster, n = 1000)))
  )
})

## A take clamped to one expected response

test_that("a fit clamped to one expected response gives its design effect", {
  for (rate in c(0.06, 0.1, 0.36, 0.72)) {
    cl <- suppressWarnings(n_cluster(
      stage_cost = c(10, 500),
      icc = 0.9,
      cv = 0.05,
      resp_rate = rate,
      unit_relvar = 1
    ))
    expect_true(is.finite(as.numeric(design_effect(cl))))
    expect_true(is.finite(as.numeric(effective_n(cl))))
  }
  expect_error(design_effect(icc = 0.1, take = 0.5), "finite numbers >= 1")
})

## Stratification from a proportion column

test_that("a strata table with p alone gives the stratification component", {
  st <- data.frame(N = c(1000, 2000), n = c(100, 200), p = c(0.1, 0.8))
  ref <- transform(st, p = NULL, sd = sqrt(p * (1 - p)), mean = p)
  expect_equal(
    as.numeric(design_effect(strata = st)),
    as.numeric(design_effect(strata = ref))
  )
  expect_lt(as.numeric(design_effect(strata = st)), 0.6)
  expect_error(
    design_effect(strata = transform(st, p = c(5, 10))),
    "must be in \\[0, 1\\]"
  )
  expect_error(
    design_effect(
      strata = data.frame(N = 1:2 * 1000, sd = 1, var = 1, mean = 1:2)
    ),
    "both 'sd' and 'var'"
  )
  expect_error(
    design_effect(
      strata = data.frame(N = 1:2 * 1000, sd = 1, p = c(0.1, 0.2), mean = 1:2)
    ),
    "both 'mean' and 'p'"
  )
})

test_that("a weighting design effect does not depend on the weight scale", {
  w <- c(1, 2, 3, 5)
  base <- as.numeric(design_effect(weights = w))
  expect_equal(as.numeric(design_effect(weights = w * 1e155)), base)
  expect_equal(as.numeric(design_effect(weights = w * 1e-170)), base)
})

test_that("a free-take allocation reports the design effect of its field design", {
  ## Oracle: the field design assessed with its whole PSU counts and takes,
  ## whose standard error is the stored operational one.
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(4000, 6000),
    N_1 = c(200, 300),
    icc_1 = c(0.05, 0.1),
    sd = c(5, 3),
    mean = 10,
    cost_1 = c(200, 150),
    cost_2 = c(10, 17)
  )
  fr3 <- data.frame(
    stratum = c("a", "b"),
    N = c(40000, 60000),
    N_1 = c(200, 300),
    N_2 = c(2000, 3000),
    icc_1 = c(0.05, 0.1),
    icc_2 = 0.2,
    sd = c(5, 3),
    mean = 10,
    cost_1 = 200,
    cost_2 = 40,
    cost_3 = 5
  )
  seen <- character()
  for (frame in list(fr, fr3)) {
    for (al in c("optimal", "neyman", "proportional")) {
      fit <- suppressWarnings(n_alloc(
        frame,
        cv = 0.03,
        alloc = al,
        fpc = "unit"
      ))
      d <- fit$detail
      takes <- d[grep("^\\.take_[0-9]$", names(d))]
      names(takes) <- sub("^\\.", "", names(takes))
      field <- do.call(prec_alloc, c(list(fit, n = d$.n), takes))
      expect_equal(field$se, fit$se, tolerance = 1e-12)
      expect_equal(
        as.double(design_effect(fit)),
        as.double(design_effect(field)),
        tolerance = 1e-12
      )
      expect_equal(
        as.double(effective_n(fit)),
        as.double(effective_n(field)),
        tolerance = 1e-12
      )
      seen <- c(seen, paste(length(takes), al))
    }
  }
  expect_setequal(
    seen,
    paste(rep(1:2, each = 3), c("optimal", "neyman", "proportional"))
  )
  fixed <- suppressWarnings(n_alloc(
    transform(fr, take_2 = c(10, 8)),
    cv = 0.03,
    fpc = "unit"
  ))
  expect_equal(as.double(design_effect(fixed)), 1.471326, tolerance = 1e-6)
})

## A size-only allocation read continuously

## The continuous solution was ignored on an allocation from stratum sizes
## alone, which kept its whole counts (17, 34, 50 of 101) and returned
## 1.000098. Under proportional allocation the continuous takes give every
## unit the same weight, so Kish's loss is exactly 1.
test_that("a size-only allocation reads its continuous takes when asked", {
  fr <- data.frame(stratum = c("A", "B", "C"), N = c(1000, 2000, 3000))
  a <- n_alloc(fr, n = 101, alloc = "proportional")
  expect_equal(as.numeric(design_effect(a, solution = "continuous")), 1)
  W <- fr$N / sum(fr$N)
  n_int <- a$detail$.n
  expect_equal(as.numeric(design_effect(a)), sum(n_int) * sum(W^2 / n_int))
  expect_gt(as.numeric(design_effect(a)), 1 + 1e-5)
})

## Classed numbers in data frame columns

## A design effect put in a column with dplyr::mutate() kept its class,
## because vctrs restores the attributes after slicing unless the class
## defines `[`. Printing the frame then stopped, since format() refused the
## arguments of format.data.frame(), and n_multi() stopped at the refusal
## of `[<-` when it filled the column. The `[` methods return bare doubles,
## and the tests below reproduce the rest in base R.
test_that("subsetting a classed number returns a bare double", {
  objs <- list(
    deff = design_effect(icc = 0.04, take = 16),
    df = design_df(n_psu = 40, n_strata = 10),
    overlap = design_overlap("2-2-2"),
    rotation = design_rotation("2-2-2")
  )
  for (nm in names(objs)) {
    x <- objs[[nm]]
    method <- getS3method("[", class(x)[1L], optional = TRUE)
    expect_true(is.function(method), label = nm)
    i <- rep(1L, 3L)
    expect_identical(method(x, i), rep(as.double(x)[1L], 3L), label = nm)
    expect_identical(method(x), as.double(x), label = nm)
  }
})

test_that("format gives the value and accepts the arguments of format()", {
  d <- design_effect(icc = 0.03, take = 20, weights = rep(c(1, 3), c(400, 100)))
  expect_identical(format(d, digits = 3), format(as.double(d), digits = 3))
  expect_identical(format(d, nsmall = 2), format(as.double(d), nsmall = 2))
})

test_that("a data frame holding a classed number prints its values", {
  d <- design_effect(icc = 0.04, take = 16)
  one <- list2DF(list(stratum = "a", deff = d))
  expect_s3_class(one$deff, "svyplan_deff")
  expect_identical(
    capture.output(print(one)),
    capture.output(print(data.frame(stratum = "a", deff = 1.6)))
  )
  ov <- design_overlap("2-2-2", max_lag = 3)
  lags <- list2DF(list(lag = 1:3, overlap = ov))
  expect_s3_class(lags$overlap, "svyplan_overlap")
  expect_identical(
    capture.output(print(lags)),
    capture.output(print(data.frame(lag = 1:3, overlap = c(0.5, 0, 0.25))))
  )
})

test_that("a classed design effect column gives the plain-number results", {
  d <- design_effect(icc = 0.04, take = 16)
  ind <- data.frame(dom = "a", name = "y", p = 0.3, moe = 0.05)
  classed <- n_multi(list2DF(c(ind, list(deff = d))), domains = "dom")
  plain <- n_multi(transform(ind, deff = as.double(d)), domains = "dom")
  expect_identical(classed$domains, plain$domains)
  expect_equal(classed$continuous$n, plain$continuous$n, tolerance = 0)

  targets <- data.frame(name = "y", cv = 0.1)
  measures <- data.frame(stratum = "a", name = "y", p = 0.3)
  fit <- function(frame) {
    p <- prec_alloc_joint(frame, n = 30, measures = measures, targets = targets)
    predict(p, data.frame(var_mult = c(1, 2)))
  }
  strata <- data.frame(stratum = "a", N = 1000)
  expect_identical(
    fit(list2DF(c(strata, list(deff = d)))),
    fit(transform(strata, deff = as.double(d)))
  )
})

## Homogeneity within strata

# Rung 2. Three strata with separated means. The reference is the variance of
# the stratified two-stage design over that of a simple random sample.
test_that("icc within strata gives the exact design effect of a stratified design", {
  set.seed(5)
  mean_zero <- function(n) as.vector(scale(rnorm(n)))
  strata <- c("a", "b", "c")
  d <- do.call(
    rbind,
    lapply(1:3, function(h) {
      psu <- rep(1:60, each = 40)
      within <- unlist(lapply(1:60, function(i) mean_zero(40)))
      y <- sqrt(0.08) * mean_zero(60)[psu] + sqrt(0.92) * within
      data.frame(st = strata[h], psu = paste(h, psu), y = 20 + 4 * h + 8 * y)
    })
  )
  sd_h <- unname(tapply(d$y, d$st, sd))
  mean_h <- unname(tapply(d$y, d$st, mean))
  within <- varcomp(y ~ psu, data = d, strata = ~st)$strata
  whole <- varcomp(y ~ psu, data = d)
  factor_h <- within$var_ratio_1 * (1 + within$icc_1 * 19)
  for (n in list(c(400, 400, 400), c(200, 400, 600))) {
    alloc <- data.frame(N = 2400, n = n, sd = sd_h, mean = mean_h)
    S2 <- mean(sd_h^2) + mean((mean_h - mean(mean_h))^2)
    exact <- sum(sd_h^2 * factor_h / (9 * n)) * sum(n) / S2
    planned <- design_effect(
      icc = within$icc_1[1],
      take = 20,
      var_ratio = within$var_ratio_1[1],
      strata = alloc
    )
    expect_equal(as.numeric(planned), exact, tolerance = 1e-3)
    expect_warning(
      too_large <- design_effect(whole, take = 20, strata = alloc),
      "includes the variance between strata"
    )
    expect_gt(as.numeric(too_large), 1.5 * exact)
  }
})

test_that("the product is exact under proportional allocation with unequal sd", {
  N <- c(20000, 50000, 80000)
  sd <- c(4, 9, 15)
  mean <- c(30, 24, 41)
  W <- N / sum(N)
  S2 <- sum(W * sd^2) + sum(W * (mean - sum(W * mean))^2)
  exact <- sum(W * sd^2) * (1 + 0.06 * 19) / S2
  planned <- design_effect(
    icc = 0.06,
    take = 20,
    strata = data.frame(N = N, n = N / 100, sd = sd, mean = mean)
  )
  expect_equal(as.numeric(planned), exact, tolerance = 1e-12)
})

test_that("the icc warning needs a data varcomp and the stratum means", {
  set.seed(1)
  d <- data.frame(
    y = rnorm(400, rep(rnorm(20), each = 20)),
    psu = rep(1:20, each = 20)
  )
  vc <- varcomp(y ~ psu, data = d)
  s <- data.frame(N = c(100, 300), n = c(20, 30), sd = 1, mean = c(0, 1))
  expect_no_warning(design_effect(vc, take = 10))
  expect_no_warning(design_effect(vc, take = 10, strata = s[c("N", "n")]))
  expect_no_warning(design_effect(icc = 0.05, take = 10, strata = s))
  expect_no_warning(
    design_effect(varcomp(deff = 1.8, take = 20), take = 10, strata = s)
  )
})
