## T1. Counting rules, one per design shape

test_that("certainty PSU allocations cannot be counted as element samples", {
  frame <- data.frame(stratum = "S", N = 1000, take_2 = 10)
  psu <- data.frame(stratum = "S", psu_id = 1:10, N = c(550, rep(50, 9)))
  measures <- data.frame(stratum = "S", name = "y", p = .3, icc_1 = .08)
  fit <- n_alloc_joint(
    frame,
    measures = measures,
    targets = data.frame(name = "y", cv = .2),
    psu = psu
  )
  expect_true(any(fit$psu$.certainty))
  expect_error(
    design_df(fit),
    "does not accept allocations containing certainty PSUs"
  )
})

test_that("PSU registers without certainty units count operational PSUs", {
  frame <- data.frame(stratum = "S", N = 1000, take_2 = 10)
  psu <- data.frame(stratum = "S", psu_id = 1:20, N = 50)
  measures <- data.frame(stratum = "S", name = "y", p = .3, icc_1 = .08)
  fit <- n_alloc_joint(
    frame,
    measures = measures,
    targets = data.frame(name = "y", cv = .2),
    psu = psu
  )
  expect_false(any(fit$psu$.certainty))
  expect_equal(fit$detail$.n_psu_draw, 10)
  d <- design_df(fit)
  expect_equal(as.double(d), 9)
  expect_equal(d$n_units, 10)
  expect_identical(d$stage, "psu")
  expect_equal(d$strata$n_units, 10)
})

test_that("PSU-register counts subtract one constraint per stratum", {
  frame <- data.frame(stratum = c("A", "B"), N = 1000, take_2 = 10)
  psu <- data.frame(
    stratum = rep(c("A", "B"), each = 20),
    psu_id = 1:40,
    N = 50
  )
  measures <- data.frame(stratum = c("A", "B"), name = "y", p = .3, icc_1 = .08)
  targets <- data.frame(
    name = "y",
    cv = .2,
    domain = "stratum",
    level = c("A", "B")
  )
  fit <- n_alloc_joint(frame, measures = measures, targets = targets, psu = psu)
  expect_false(any(fit$psu$.certainty))
  d <- design_df(fit)
  expect_equal(d$strata$n_units, c(10, 10))
  expect_equal(d$strata$df, c(9, 9))
  expect_equal(as.double(d), 18)
  expect_identical(d$n_strata, 2L)
})

.zoned_degf <- function(fit, m) {
  tab <- fit$psu[!is.na(fit$psu$.zone), , drop = FALSE]
  tab$id <- seq_len(nrow(tab))
  drawn <- do.call(
    rbind,
    lapply(
      split(tab, paste(tab$stratum, tab$.zone)),
      function(z) z[seq_len(m), ]
    )
  )
  drawn$group <- if (m == 1L) {
    drawn$.variance_stratum
  } else {
    paste(drawn$stratum, drawn$.zone)
  }
  design <- survey::svydesign(
    ids = ~id,
    strata = ~group,
    weights = rep(1, nrow(drawn)),
    data = drawn
  )
  survey::degf(design)
}

test_that("a zoned register counts its variance strata", {
  skip_if_not_installed("survey")
  frame <- data.frame(stratum = "A", N = 100000, take_2 = 10)
  psu <- data.frame(stratum = "A", N = rep(1000, 100))
  measures <- data.frame(stratum = "A", name = "y", p = 0.5, icc_1 = 0.05)
  targets <- data.frame(name = "y", cv = 0.08)
  for (m in 1:2) {
    fit <- n_alloc_joint(
      frame,
      measures = measures,
      targets = targets,
      psu = psu,
      n_psu_per_zone = m
    )
    expect_false(any(fit$psu$.certainty))
    d <- design_df(fit)
    expect_equal(as.double(d), 12)
    expect_equal(as.double(d), .zoned_degf(fit, m))
  }
  expect_output(print(d), "24 PSUs - 12 variance strata")
  expect_output(print(summary(d)), "minus variance strata")
})

test_that("zones collapsed across strata give a stratum no df", {
  skip_if_not_installed("survey")
  z <- .psu_wide_register(11)
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    psu = z$psu,
    n_psu_per_zone = 1
  )
  expect_false(any(fit$psu$.certainty))
  d <- design_df(fit)
  expect_equal(as.double(d), .zoned_degf(fit, 1L))
  expect_identical(d$strata$.status, c("ok", "ok", "collapsed"))
  # Each stratum keeps its zones less the variance strata they fall in, and
  # the stratum whose single zone joins another's variance stratum keeps none.
  groups <- tapply(fit$psu$.variance_stratum, fit$psu$stratum, function(x) {
    length(unique(x[!is.na(x)]))
  })
  expect_equal(
    d$strata$df,
    fit$detail$.n_zone - as.numeric(groups[fit$detail$stratum])
  )
  expect_identical(d$strata$df[3], 0)
  expect_equal(
    d$n_strata,
    length(unique(fit$psu$.variance_stratum[!is.na(fit$psu$.variance_stratum)]))
  )
})

# Without its variance strata a one-PSU-per-zone plan would count every
# zone as a stratum, with no df and every stratum "singleton".
test_that("a one-PSU-per-zone plan without its variance strata is an error", {
  z <- .psu_wide_register(11)
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    psu = z$psu,
    n_psu_per_zone = 1
  )
  fit$psu$.variance_stratum <- NULL
  expect_error(design_df(fit), "'.variance_stratum'", fixed = TRUE)
})

test_that("two PSUs per zone give one df per zone in each stratum", {
  frame <- data.frame(stratum = c("A", "B"), N = 1000, take_2 = 10)
  psu <- data.frame(stratum = rep(c("A", "B"), each = 20), N = 50)
  measures <- data.frame(stratum = c("A", "B"), name = "y", p = .3, icc_1 = .08)
  targets <- data.frame(
    name = "y",
    cv = .2,
    domain = "stratum",
    level = c("A", "B")
  )
  fit <- n_alloc_joint(
    frame,
    measures = measures,
    targets = targets,
    psu = psu,
    n_psu_per_zone = 2
  )
  d <- design_df(fit)
  expect_equal(d$strata$df, fit$detail$.n_zone)
  expect_equal(d$strata$n_variance_strata, fit$detail$.n_zone)
  expect_equal(as.double(d), sum(fit$detail$.n_zone))
})

alloc_cluster_frame <- function() {
  data.frame(
    stratum = c("a", "b", "c"),
    N = c(12000, 30000, 8000),
    sd = c(5, 8, 3),
    mean = c(10, 20, 5),
    icc_1 = 0.05,
    take_2 = 12
  )
}

alloc_element_frame <- function() {
  data.frame(
    stratum = c("a", "b", "c"),
    N = c(1000, 2000, 500),
    sd = c(5, 8, 3),
    mean = c(10, 20, 5)
  )
}

test_that("an unstratified element design counts its units", {
  res <- n_prop(p = 0.3, moe = 0.05)
  d <- design_df(res)
  expect_s3_class(d, "svyplan_df")
  expect_equal(as.double(d), ceiling(res$continuous$n) - 1)
  expect_identical(d$stage, "element")
  expect_identical(d$n_strata, 1L)
  expect_null(d$strata)
  expect_null(d$domains)
})

test_that("an unstratified cluster design counts its whole PSUs", {
  plan <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  d <- design_df(plan)
  expect_equal(as.double(d), plan$n[["stage_1"]] - 1)
  expect_identical(d$stage, "psu")
  # the whole-unit count, never the continuous optimum
  expect_false(isTRUE(all.equal(
    as.double(d),
    plan$continuous$n[["stage_1"]] - 1
  )))
})

test_that("a stratified element allocation counts units minus strata", {
  alloc <- n_alloc(alloc_element_frame(), n = 300)
  d <- design_df(alloc)
  expect_equal(as.double(d), sum(alloc$detail$.n) - 3)
  expect_identical(d$stage, "element")
})

test_that("a stratified cluster allocation counts PSUs minus strata", {
  alloc <- n_alloc(alloc_cluster_frame(), n = 3000)
  d <- design_df(alloc)
  expect_equal(as.double(d), sum(alloc$detail$.n_1) - 3)
  expect_identical(d$stage, "psu")
  expect_equal(d$n_units, sum(alloc$detail$.n_1))
})

test_that("a stratification counts its allocation", {
  set.seed(9)
  sb <- strata_bound(rlnorm(500, 5, 1), n_strata = 3, n = 200)
  d <- design_df(sb)
  expect_equal(as.double(d), sum(sb$strata$n) - 3)
  expect_identical(d$stage, "element")
})

test_that("a two-phase allocation counts its phase-2 units", {
  frame <- data.frame(
    stratum = c("a", "b"),
    share = c(1, 2) / 3,
    sd = c(5, 8),
    mean = c(10, 20),
    unit_cost = c(20, 20)
  )
  tp <- n_twophase(frame, phase1_cost = 2, budget = 20000)
  d <- design_df(tp)
  expect_equal(as.double(d), sum(tp$detail$.n_issued) - 2)
})

test_that("counts can be given directly with no plan", {
  expect_equal(as.double(design_df(n_psu = 300, n_strata = 20)), 280)
  expect_equal(as.double(design_df(n = 1200)), 1199)
  expect_identical(design_df(n_psu = 300)$stage, "psu")
  expect_identical(design_df(n = 300)$stage, "element")

  expect_error(design_df(n_psu = 300, n = 1200), "exactly one of")
  expect_error(design_df(), "exactly one of")
  expect_error(design_df(n_psu = 20, n_strata = 25), "cannot exceed")
  expect_error(design_df(n_psu = 0), "must be an integer >= 1")
  expect_error(design_df(1:3, n_psu = 10), "must be a svyplan result")
})

## T2. The tables and the identities that tie them to the scalar

test_that("the per-stratum table sums to the scalar", {
  alloc <- n_alloc(alloc_cluster_frame(), n = 3000)
  d <- design_df(alloc)
  expect_identical(
    names(d$strata),
    c("stratum", "n_units", "df", ".status")
  )
  expect_equal(sum(d$strata$df), as.double(d))
  expect_true(all(d$strata$.status == "ok"))
})

test_that("per-domain df is exact and sums to the scalar when domains partition", {
  frame <- alloc_cluster_frame()
  frame$province <- c("N", "N", "S")
  alloc <- n_alloc(frame, n = 3000, domains = "province")
  d <- design_df(alloc)

  expect_identical(
    names(d$domains),
    c("province", ".n_units", ".df", ".status")
  )
  expect_equal(sum(d$domains$.df), as.double(d))

  # a domain's df is its own strata's contribution, computed independently
  north <- d$strata[c(1, 2), ]
  expect_equal(
    d$domains$.df[d$domains$province == "N"],
    sum(north$n_units) - 2
  )
})

test_that("domains covering part of the frame give less than the design df", {
  frame <- alloc_cluster_frame()
  frame$province <- c("N", "N", "S")
  alloc <- n_alloc(frame, n = 3000, domains = "province")
  d <- design_df(alloc)
  expect_true(all(d$domains$.df < as.double(d)))
})

test_that("a take-all stratum is a census in element mode and drops out", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(100, 2000, 500),
    sd = c(5, 8, 3),
    mean = c(10, 20, 5),
    take_all = c(TRUE, FALSE, FALSE)
  )
  alloc <- n_alloc(frame, n = 400)
  d <- design_df(alloc)
  expect_identical(d$strata$.status, c("census", "ok", "ok"))
  expect_equal(d$strata$df[1L], 0)
  expect_identical(d$n_strata, 2L)
  expect_equal(as.double(d), sum(alloc$detail$.n[2:3]) - 2)
  expect_equal(sum(d$strata$df), as.double(d))
})

test_that("take_all is an error in cluster mode, not applied in part", {
  # It used to be accepted and treated as an element-level census while the
  # PSU stage kept sampling, which is not a design: the within-PSU take still
  # applies, so no stratum is enumerated.
  frame <- alloc_cluster_frame()
  frame$N[1L] <- 600
  frame$take_all <- c(TRUE, FALSE, FALSE)
  expect_error(n_alloc(frame, n = 3000), "take_all.*not supported")
})

test_that("cluster strata contribute their PSUs minus one to design df", {
  frame <- alloc_cluster_frame()
  frame$N[1L] <- 600
  alloc <- n_alloc(frame, n = 3000)
  d <- design_df(alloc)
  expect_false(any(d$strata$.status == "census"))
  expect_equal(as.double(d), sum(alloc$detail$.n_1) - 3)
})

## T3. Singleton strata

test_that("a one-PSU stratum is marked and warns naming the stratum", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(200, 60000, 8000),
    sd = c(1, 20, 3),
    mean = c(10, 20, 5),
    icc_1 = 0.05,
    take_2 = 40
  )
  expect_warning(
    alloc <- n_alloc(frame, n = 3000),
    "single PSU",
    class = "svyplan_warning_lonely_psu"
  )
  expect_warning(
    d <- design_df(alloc),
    "'a', 'c'",
    class = "svyplan_warning_lonely_psu"
  )
  expect_identical(d$strata$.status, c("singleton", "ok", "singleton"))
  expect_equal(d$strata$df, c(0, d$strata$n_units[2L] - 1, 0))
  expect_equal(sum(d$strata$df), as.double(d))

  # it fires whether or not the caller ever looks at the table
  expect_warning(design_df(alloc), "no within-stratum variance")
})

test_that("a one-unit element stratum warns as a lonely PSU", {
  f <- data.frame(
    stratum = c("a", "b"),
    N = c(50, 10000),
    sd = c(0.1, 20),
    mean = 10
  )
  fit <- n_alloc(f, n = 200)
  expect_identical(fit$detail$.n[1L], 1L)
  expect_warning(
    design_df(fit),
    "single unit",
    class = "svyplan_warning_lonely_psu"
  )
})

test_that("a whole design on a single PSU warns at construction", {
  expect_warning(
    n_cluster(
      stage_cost = c(5000, 50),
      icc = 0.05,
      budget = 9000,
      unit_relvar = 1
    ),
    "single PSU",
    class = "svyplan_warning_lonely_psu"
  )
  expect_warning(
    n_cluster(
      data.frame(name = "a", p = 0.3, cv = 0.5, icc_1 = 0.05),
      stage_cost = c(5000, 50),
      budget = 9000
    ),
    "single PSU"
  )
})

test_that("a small but positive df is reported, never warned about", {
  frame <- data.frame(
    stratum = c("a", "b"),
    N = c(4000, 6000),
    sd = c(5, 8),
    mean = c(10, 20),
    icc_1 = 0.05,
    take_2 = 30
  )
  alloc <- n_alloc(frame, n = 300)
  expect_silent(d <- design_df(alloc))
  expect_lt(as.double(d), 20)
  expect_match(capture.output(print(d))[2], "^  df  [0-9]+ \\(")
})

## T4. The object behaves as the number it is

test_that("svyplan_df is drop-in numeric", {
  alloc <- n_alloc(alloc_cluster_frame(), n = 3000)
  d <- design_df(alloc)
  value <- sum(alloc$detail$.n_1) - 3

  expect_true(is.numeric(d))
  expect_length(d, 1L)
  expect_equal(as.double(d), value)
  expect_equal(d + 1, value + 1)
  expect_false(inherits(d + 1, "svyplan_df"))
  expect_equal(sqrt(d), sqrt(value))
  expect_true(d > 10)
  expect_equal(qt(0.975, d), qt(0.975, value))
  expect_s3_class(n_prop(p = 0.3, moe = 0.05, df = d), "svyplan_n")
})

test_that("svyplan_df fields are reached by name and unknown ones error", {
  d <- design_df(n_psu = 300, n_strata = 20)
  expect_equal(d$df, 280)
  expect_equal(d[["df"]], 280)
  expect_equal(d[[1L]], 280)
  expect_equal(as.list(d)$n_units, 300)
  expect_error(d$deff, "no field 'deff' in a design df")
  expect_error(d$deff, "available: df, n_units, n_strata, stage")

  df_row <- as.data.frame(d)
  expect_identical(nrow(df_row), 1L)
  expect_identical(
    names(df_row),
    c("df", "n_units", "n_strata", "stage", "method", "nominal")
  )
  expect_identical(format(d), "280")
})

test_that("summary replaces the meaningless scalar numeric summary", {
  d <- design_df(n_psu = 300, n_strata = 20)
  s <- summary(d)

  expect_s3_class(s, "summary.svyplan_df")
  expect_identical(
    names(s),
    c(
      "df",
      "n_units",
      "n_strata",
      "stage",
      "strata",
      "domains",
      "basis",
      "method",
      "nominal"
    )
  )
  expect_equal(s$df, 280)
  expect_equal(s$n_units, 300)
  expect_identical(s$n_strata, 20L)
  expect_identical(s$stage, "psu")
  expect_null(s$strata)
  expect_null(s$domains)
  expect_match(s$basis, "PSUs minus contributing strata")

  out <- capture.output(expect_invisible(print(s)))
  expect_match(out[1L], "Design degrees of freedom summary")
  expect_true(any(grepl("^overall +300 +20 +280$", out)))
  expect_true(any(grepl("^  stage +PSU$", out)))
  expect_true(any(grepl(
    "^  note +per-stratum counts were not supplied$",
    out
  )))
  expect_false(any(grepl("Min.", out, fixed = TRUE)))
  expect_error(summary(d, digits = 2), "unused argument")
})

test_that("summary prints additive strata and separate domain detail", {
  frame <- alloc_cluster_frame()
  frame$province <- c("N", "N", "S")
  d <- design_df(n_alloc(frame, n = 3000, domains = "province"))
  s <- summary(d)

  expect_identical(s$strata, d$strata)
  expect_identical(s$domains, d$domains)
  expect_equal(sum(s$strata$df), s$df)

  out <- capture.output(print(s))
  expect_true(any(grepl("^stratum +units +constraints +design df$", out)))
  expect_true(any(grepl(
    sprintf("^overall .* %g$", s$df),
    out
  )))
  expect_true(any(grepl("^Domains ", out)))
  expect_true(any(grepl("not additive to the overall row", out, fixed = TRUE)))
  expect_true(any(grepl("province", out, fixed = TRUE)))
})

test_that("summary distinguishes sampled and counted units for a census", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(100, 2000, 500),
    sd = c(5, 8, 3),
    mean = c(10, 20, 5),
    take_all = c(TRUE, FALSE, FALSE)
  )
  s <- summary(design_df(n_alloc(frame, n = 400)))
  out <- capture.output(print(s))

  expect_true(any(grepl("^stratum +sampled +counted +constraints", out)))
  expect_true(any(grepl("census", out, fixed = TRUE)))
})

test_that("a multi-indicator result has no single design to count", {
  res <- n_multi(data.frame(name = "a", p = 0.3, moe = 0.05))
  expect_error(design_df(res), "sizes several indicators against one design")
})

## T5. df in the interval arithmetic

test_that("df widens the interval for every proportion method and the mean", {
  for (m in c("wald", "wilson", "logodds", "beta")) {
    plain <- n_prop(p = 0.2, moe = 0.04, method = m)
    tight <- n_prop(p = 0.2, moe = 0.04, method = m, df = 12)
    expect_gt(tight$continuous$n, plain$continuous$n)
  }
  expect_gt(
    n_mean(var = 100, moe = 1, df = 12)$continuous$n,
    n_mean(var = 100, moe = 1)$continuous$n
  )
})

test_that("df = Inf reproduces the normal result where the quantile is substituted", {
  for (m in c("wald", "wilson", "logodds")) {
    expect_equal(
      n_prop(p = 0.2, moe = 0.04, method = m, df = Inf)$continuous$n,
      n_prop(p = 0.2, moe = 0.04, method = m)$continuous$n,
      tolerance = 1e-6
    )
  }
  expect_equal(
    n_mean(var = 100, moe = 1, df = Inf)$continuous$n,
    n_mean(var = 100, moe = 1)$continuous$n,
    tolerance = 1e-8
  )
  expect_equal(
    prec_prop(p = 0.2, n = 500, df = Inf)$moe,
    prec_prop(p = 0.2, n = 500)$moe,
    tolerance = 1e-8
  )
})

test_that("the beta baseline is the SRS df, and more df changes nothing", {
  # The reference df is n - 1, never below df.
  n <- 500
  expect_equal(
    prec_prop(p = 0.2, n = n, method = "beta", df = n - 1)$moe,
    prec_prop(p = 0.2, n = n, method = "beta")$moe,
    tolerance = 1e-10
  )
  for (df in c(n, 10 * n, Inf)) {
    expect_equal(
      prec_prop(p = 0.2, n = n, method = "beta", df = df)$moe,
      prec_prop(p = 0.2, n = n, method = "beta")$moe,
      tolerance = 1e-10
    )
  }
  expect_gt(
    prec_prop(p = 0.2, n = n, method = "beta", df = 20)$moe,
    prec_prop(p = 0.2, n = n, method = "beta")$moe
  )
})

test_that("moe = q * se applies to wald and the mean engine only", {
  wald <- prec_prop(p = 0.2, n = 500, method = "wald", df = 15)
  expect_equal(wald$moe, qt(0.975, 15) * wald$se, tolerance = 1e-10)

  pm <- prec_mean(var = 100, n = 500, df = 15)
  expect_equal(pm$moe, qt(0.975, 15) * pm$se, tolerance = 1e-10)

  # The other three draw a different interval around the same standard error,
  # so their half-width is not q * se and must not be read back as one.
  for (m in c("wilson", "logodds", "beta")) {
    res <- prec_prop(p = 0.2, n = 500, method = m, df = 15)
    expect_equal(res$se, wald$se, tolerance = 1e-12)
    expect_false(isTRUE(all.equal(res$moe, qt(0.975, 15) * res$se)))
  }
})

test_that("cv is invariant to df and to the interval method", {
  # df switches the interval quantile; it does not enter the sampling variance
  for (m in c("wald", "wilson", "logodds", "beta")) {
    expect_equal(
      prec_prop(p = 0.2, n = 500, method = m, df = 15)$cv,
      prec_prop(p = 0.2, n = 500, method = m)$cv,
      tolerance = 1e-12
    )
  }
  expect_equal(
    prec_mean(var = 100, mean = 20, n = 500, df = 15)$cv,
    prec_mean(var = 100, mean = 20, n = 500)$cv,
    tolerance = 1e-12
  )

  base <- prec_prop(p = 0.2, n = 500, method = "wald", df = 15)$cv
  for (m in c("wilson", "logodds", "beta")) {
    expect_equal(
      prec_prop(p = 0.2, n = 500, method = m, df = 15)$cv,
      base,
      tolerance = 1e-12
    )
  }
})

test_that("Korn-Graubard and Wald agree on the direction and rough size of the widening", {
  ratio <- function(m) {
    n_prop(p = 0.05, moe = 0.02, method = m, df = 20)$continuous$n /
      n_prop(p = 0.05, moe = 0.02, method = m)$continuous$n
  }
  expect_gt(ratio("beta"), 1)
  expect_gt(ratio("wald"), 1)
  expect_equal(ratio("beta"), ratio("wald"), tolerance = 0.1)
})

test_that("a round trip with df set is exact", {
  for (m in c("wald", "wilson", "logodds", "beta")) {
    res <- n_prop(p = 0.2, moe = 0.04, method = m, df = 18)
    back <- prec_prop(res, solution = "continuous")
    expect_equal(back$params$df, 18)
    expect_equal(back$moe, 0.04, tolerance = 1e-8)
    expect_equal(n_prop(back)$continuous$n, res$continuous$n, tolerance = 1e-8)
  }
  mres <- n_mean(var = 100, mean = 20, moe = 1, df = 18)
  expect_equal(prec_mean(mres, solution = "continuous")$params$df, 18)
  expect_equal(
    prec_mean(mres, solution = "continuous")$moe,
    1,
    tolerance = 1e-8
  )
  expect_equal(
    n_mean(prec_mean(mres, solution = "continuous"))$continuous$n,
    mres$continuous$n,
    tolerance = 1e-8
  )
})

test_that("confint reads the design's own df", {
  wide <- confint(prec_prop(p = 0.3, n = 200, df = 8))
  narrow <- confint(prec_prop(p = 0.3, n = 200))
  expect_gt(diff(as.numeric(wide)), diff(as.numeric(narrow)))

  wide_mean <- confint(prec_mean(var = 100, mean = 20, n = 200, df = 8))
  narrow_mean <- confint(prec_mean(var = 100, mean = 20, n = 200))
  expect_gt(diff(as.numeric(wide_mean)), diff(as.numeric(narrow_mean)))
})

test_that("df is validated wherever it is accepted", {
  expect_error(
    n_prop(p = 0.3, moe = 0.05, df = 0.5),
    "must be a single number >= 1"
  )
  expect_error(
    prec_prop(p = 0.3, n = 100, df = -1),
    "must be a single number >= 1"
  )
  expect_error(
    n_mean(var = 100, moe = 1, df = 0),
    "must be a single number >= 1"
  )
  expect_error(
    prec_mean(var = 100, n = 100, df = NA),
    "must be a single number >= 1"
  )
})

test_that("df is an error in the power functions, with the reason", {
  expect_error(
    power_prop(p1 = 0.3, p2 = 0.4, df = 10),
    "not accepted by the power functions"
  )
  expect_error(
    power_mean(var = 100, effect = 5, df = 10),
    "a t-based power calculation is a different procedure"
  )
  expect_error(
    power_did(
      p1_pre = 0.3,
      p1_post = 0.4,
      p2_pre = 0.3,
      p2_post = 0.35,
      df = 10
    ),
    "not accepted by the power functions"
  )
})

## T6. Plans, domains, and the loop back to design_df()

test_that("a plan passes df to the sizing functions", {
  alloc <- n_alloc(alloc_cluster_frame(), n = 3000)
  plan <- svyplan(deff = 1.8, df = design_df(alloc))
  expect_equal(
    n_prop(p = 0.3, moe = 0.05, plan = plan)$continuous$n,
    n_prop(
      p = 0.3,
      moe = 0.05,
      deff = 1.8,
      df = as.double(design_df(alloc))
    )$continuous$n
  )
  expect_equal(
    n_mean(var = 100, moe = 1, plan = plan)$continuous$n,
    n_mean(
      var = 100,
      moe = 1,
      deff = 1.8,
      df = as.double(design_df(alloc))
    )$continuous$n
  )
  expect_error(svyplan(df = 0.5), "must be a single number >= 1")
})

test_that("per-domain df applies to an indicators table row by row", {
  frame <- alloc_cluster_frame()
  frame$province <- c("N", "N", "S")
  alloc <- n_alloc(frame, n = 3000, domains = "province")
  doms <- design_df(alloc)$domains

  ind <- data.frame(
    name = c("a", "b"),
    province = c("N", "S"),
    p = c(0.3, 0.3),
    moe = c(0.05, 0.05)
  )
  ind$df <- doms$.df[match(ind$province, doms$province)]
  res <- n_multi(ind, domains = "province")

  # each row reproduces the single-indicator size at its own domain's df
  expect_equal(
    res$continuous$domains$.n[res$continuous$domains$province == "N"],
    n_prop(
      p = 0.3,
      moe = 0.05,
      df = doms$.df[doms$province == "N"]
    )$continuous$n
  )
  expect_equal(
    res$continuous$domains$.n[res$continuous$domains$province == "S"],
    n_prop(
      p = 0.3,
      moe = 0.05,
      df = doms$.df[doms$province == "S"]
    )$continuous$n
  )
})

test_that("the cluster and allocation prints report their design df", {
  alloc <- n_alloc(alloc_cluster_frame(), n = 3000)
  out <- capture.output(print(alloc))
  expect_true(any(grepl("^  design df +", out)))
  expect_true(any(grepl(
    sprintf("^  design df +%g$", as.double(design_df(alloc))),
    out
  )))

  plan <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  expect_true(any(grepl("^  design df +[0-9]+$", capture.output(print(plan)))))
})

test_that("design degrees of freedom cannot be modified in place", {
  f <- design_df(n_psu = 40, n_strata = 4)
  expect_error(
    {
      f[1] <- 99
    },
    "cannot be modified in place"
  )
  expect_error(
    {
      f[[1]] <- 99
    },
    "cannot be modified in place"
  )
  expect_equal(as.double(f), 36)
})

## Satterthwaite degrees of freedom from the variance shares

.sat_frame <- data.frame(
  stratum = c("a", "b", "c"),
  N = c(500, 50000, 8000),
  sd = c(200, 5, 30),
  mean = c(1000, 20, 80)
)

test_that("satterthwaite combines the strata by their variance shares", {
  fit <- n_alloc(.sat_frame, n = 600, alloc = "proportional")
  got <- design_df(fit, method = "satterthwaite")
  share <- fit$detail$.share
  nu <- fit$detail$.n - 1
  expect_equal(as.double(got), 1 / sum(share^2 / nu), tolerance = 1e-12)
  expect_equal(attr(got, "nominal"), as.double(design_df(fit)))
  expect_gt(as.double(got), min(nu))
  expect_lte(as.double(got), sum(nu))
  expect_equal(got$strata$.share, share)
})

test_that("a small stratum with most of the variance lowers the value", {
  fit <- n_alloc(.sat_frame[1:2, ], n = 400, alloc = "proportional")
  expect_lt(as.double(design_df(fit, method = "satterthwaite")), 10)
  expect_equal(as.double(design_df(fit)), 398)
})

test_that("a cluster allocation counts PSUs in each stratum's df", {
  frame <- transform(.sat_frame, icc_1 = 0.05, take_2 = 10)
  fit <- n_alloc(frame, n = 3000)
  got <- design_df(fit, method = "satterthwaite")
  nu <- fit$detail$.n_1 - 1
  share <- fit$detail$.share
  expect_equal(as.double(got), 1 / sum(share^2 / nu), tolerance = 1e-12)
  expect_identical(attr(got, "stage"), "psu")
})

test_that("satterthwaite prints with its nominal count", {
  fit <- n_alloc(.sat_frame, n = 600, alloc = "proportional")
  out <- capture.output(print(design_df(fit, method = "satterthwaite")))
  expect_true(any(grepl("^  df +[0-9.]+ \\(Satterthwaite\\)$", out)))
  expect_true(any(grepl("^  nominal +597 \\(", out)))
})

test_that("satterthwaite is an error without one share per stratum", {
  register <- data.frame(stratum = "A", N = rep(1000, 100))
  zoned <- n_alloc_joint(
    data.frame(stratum = "A", N = 100000, take_2 = 10),
    measures = data.frame(stratum = "A", name = "y", p = 0.5, icc_1 = 0.05),
    targets = data.frame(name = "y", cv = 0.08),
    psu = register,
    n_psu_per_zone = 2
  )
  expect_error(design_df(zoned, method = "satterthwaite"), "zoned register")
})

test_that("the summary of a Satterthwaite df names it and its nominal count", {
  f <- data.frame(
    stratum = c("a", "b"),
    N = c(500, 50000),
    sd = c(200, 5),
    mean = c(1000, 20)
  )
  d <- design_df(
    n_alloc(f, n = 400, alloc = "proportional"),
    method = "satterthwaite"
  )
  s <- summary(d)
  expect_identical(s$method, "satterthwaite")
  expect_equal(s$nominal, 398)
  expect_output(print(s), "basis  Satterthwaite")
  expect_output(print(s), "variance share")
  nominal <- summary(design_df(n_alloc(f, n = 400, alloc = "proportional")))
  expect_output(print(nominal), "counted units minus contributing strata")
})

test_that("Satterthwaite is an error for a single size", {
  expect_error(
    design_df(n_prop(p = 0.5, moe = 0.1), method = "satterthwaite"),
    "a single size has one stratum"
  )
})

## Precision results, domains and single-size types

test_that("a prec_cluster() result counts its whole PSUs", {
  d <- design_df(prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 1))
  expect_equal(as.double(d), 49)
  expect_equal(attr(d, "n_units"), 50)
  fit <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  expect_error(
    design_df(prec_cluster(fit, solution = "continuous")),
    "continuous count"
  )
  expect_equal(
    as.double(design_df(prec_cluster(fit))),
    fit$n[["stage_1"]] - 1
  )
  three <- prec_cluster(n = c(20, 4, 6), icc = c(0.05, 0.1), unit_relvar = 1)
  expect_equal(as.double(design_df(three)), 19)
})

test_that("a prec_alloc() result counts like an allocation", {
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(1000, 2000),
    mean = c(10, 20),
    sd = c(5, 10)
  )
  p <- prec_alloc(fr, n = c(10, 40))
  expect_equal(as.double(design_df(p)), 48)
  expect_equal(
    as.double(design_df(p, method = "satterthwaite")),
    as.double(design_df(n_alloc(fr, n = 50), method = "satterthwaite")),
    tolerance = 0.5
  )
  expect_error(design_df(prec_prop(p = 0.3, n = 100)), "'proportion' result")
})

test_that("change and pooled sizes are an error, ratio sizes are counted", {
  expect_error(
    design_df(n_change(var = 100, moe = 2)),
    "more than one occasion"
  )
  expect_error(
    design_df(n_change(var = 100, moe = 2, ratio = 2)),
    "more than one occasion"
  )
  expect_error(
    design_df(n_pooled(p = 0.3, occasions = 4, moe = 0.02, overlap = 0.5)),
    "more than one occasion"
  )
  r <- n_ratio(
    r = 2,
    cv_num = 1.1,
    cv_den = 0.6,
    component_cor = 0.7,
    cv = 0.05
  )
  expect_equal(as.double(design_df(r)), ceiling(r$continuous$n) - 1)
})

test_that("a cluster plan with domains counts each domain as a stratum", {
  tab <- data.frame(
    name = "y",
    p = 0.3,
    cv = 0.1,
    icc_1 = 0.05,
    region = c("A", "B")
  )
  x <- n_cluster(tab, stage_cost = c(100, 10), domains = "region")
  op <- x$domains
  d <- design_df(x)
  expect_equal(as.double(d), sum(op$stage_1) - 2)
  expect_equal(d$domains$region, c("A", "B"))
  expect_equal(d$domains$.df, op$stage_1 - 1)
  expect_equal(sum(d$domains$.df), as.double(d))
  three <- n_cluster(
    transform(tab, icc_2 = 0.02),
    stage_cost = c(100, 30, 10),
    domains = "region"
  )
  expect_equal(
    as.double(design_df(three)),
    sum(three$domains$stage_1) - 2
  )
})

test_that("a prec_alloc() result without a fielded count table is an error", {
  fr <- data.frame(stratum = c("A", "B"), N = c(1000, 2000))
  generalized <- prec_alloc_joint(
    fr,
    n = c(50, 60),
    measures = data.frame(stratum = c("A", "B"), name = "y", p = c(0.3, 0.4)),
    targets = data.frame(name = "y", cv = 0.1)
  )
  expect_error(design_df(generalized), "joint prec_alloc_joint\\(\\) result")

  el <- data.frame(
    stratum = c("a", "b"),
    N = c(1000, 2000),
    mean = c(10, 20),
    sd = c(5, 10)
  )
  expect_error(
    design_df(prec_alloc(n_alloc(el, n = 51), solution = "continuous")),
    "stratum counts that are not whole"
  )

  cl <- data.frame(
    stratum = c("a", "b"),
    N = c(400, 900),
    mean = c(10, 20),
    sd = c(5, 10),
    icc_1 = c(0.05, 0.1),
    cost_1 = c(100, 150),
    cost_2 = 10
  )
  plan <- n_alloc(cl, cv = 0.05)
  expect_error(
    design_df(prec_alloc(plan, solution = "continuous")),
    "PSU counts that are not whole"
  )
  expect_no_error(design_df(prec_alloc(plan)))
  fixed <- transform(cl, take_2 = 10, cost_1 = NULL, cost_2 = NULL)
  d <- design_df(prec_alloc(fixed, n = c(30, 120)))
  expect_equal(as.double(d), 3 + 12 - 2)
  expect_error(
    design_df(prec_alloc(fixed, n = c(35, 120))),
    "PSU counts that are not whole"
  )
})

## The df accessors carry the method

test_that("as.list and as.data.frame keep the method and the nominal count", {
  a <- n_alloc(
    data.frame(stratum = c("A", "B"), N = c(1000, 2000), sd = c(1, 2)),
    n = 300
  )
  ds <- design_df(a, method = "satterthwaite")
  expect_identical(as.list(ds)$method, "satterthwaite")
  expect_equal(as.data.frame(ds)$nominal, as.double(design_df(a)))
  expect_identical(as.data.frame(design_df(a))$method, "nominal")
  expect_true(is.na(as.data.frame(design_df(a))$nominal))
})

## A stratum the design leaves empty

test_that("an empty stratum is unsampled, not a singleton", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(0.01, 0.99),
    sd = 10,
    mean = 50,
    unit_cost = 1
  )
  z <- suppressWarnings(n_twophase(f, phase1_cost = 1, budget = 60))
  expect_no_warning(d <- design_df(z))
  st <- attr(d, "strata")
  expect_identical(st$.status[st$n_units == 0], "unsampled")
  expect_equal(attr(d, "n_strata"), 1L)
  expect_equal(as.double(d), sum(st$n_units) - 1)
})

test_that("the Satterthwaite count needs the variance shares only up to scale", {
  a <- n_alloc(
    data.frame(
      stratum = c("A", "B", "C"),
      N = c(1000, 2000, 500),
      sd = c(1, 2, 3)
    ),
    n = 300
  )
  nominal <- design_df(a)
  share <- c(0.2, 0.3, 0.5)
  census <- rep(FALSE, 3)
  expect_equal(
    as.double(.df_satterthwaite(nominal, share, census)),
    as.double(.df_satterthwaite(nominal, 2 * share, census))
  )
})

## A cluster stratum that draws all of its PSUs

# Rung 1 by hand. Stratum A draws all 3 PSUs and gives no df.
test_that("a stratum drawing every PSU is a first-stage census", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(300, 200000),
    N_1 = c(3, 2000),
    sd = c(3000, 10),
    mean = 50,
    icc_1 = 0.05,
    take_2 = 10,
    cost_1 = 100,
    cost_2 = 10
  )
  for (fpc in c("unit", "stage", "none")) {
    fit <- suppressWarnings(n_alloc(fr, cv = 0.03, fpc = fpc))
    a <- fit$detail$.n_1
    expect_identical(a[1], 3L, info = fpc)
    d <- design_df(fit)
    expect_identical(as.numeric(d), a[2] - 1, info = fpc)
    tab <- summary(d)$strata
    expect_identical(tab$.status, c("census", "ok"))
    expect_identical(tab$df, c(0, a[2] - 1))
  }
})

# A stratum whose only PSU is drawn is a census, so n_alloc() gives no
# one-PSU warning there, at two stages and at three.
test_that("a one-PSU stratum drawn whole is a census, not a lonely PSU", {
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(100, 20000),
    N_1 = c(1, 200),
    sd = c(3, 10),
    mean = 50,
    icc_1 = 0.05,
    take_2 = 10,
    cost_1 = 100,
    cost_2 = 10
  )
  fr3 <- transform(fr, N_2 = c(10, 2000), take_3 = 5, icc_2 = 0.02, cost_3 = 5)
  for (frame in list(fr, fr3)) {
    expect_no_warning(fit <- n_alloc(frame, cv = 0.03))
    expect_equal(fit$detail$.n_1[1L], 1)
    expect_no_warning(d <- design_df(fit))
    expect_identical(d$strata$.status, c("census", "ok"))
  }
})

# n_alloc_joint() warns at construction for a sampled stratum with one
# PSU, as n_alloc() does, on the fixed-take and the free-take routes, and
# stays quiet for a stratum whose only PSU is drawn.
test_that("a joint cluster allocation warns at construction for a lonely PSU", {
  frame <- data.frame(
    stratum = c("a", "b"),
    N = c(200, 60000),
    N_1 = c(20, 600),
    cost_1 = 100,
    cost_2 = 10
  )
  measures <- data.frame(
    stratum = c("a", "b"),
    name = "y",
    sd = c(1, 20),
    mean = c(10, 20),
    icc_1 = 0.05
  )
  targets <- data.frame(name = "y", cv = 0.03)
  cls <- "svyplan_warning_lonely_psu"
  expect_warning(
    fit <- n_alloc_joint(
      transform(frame, take_2 = 10),
      measures,
      targets = targets,
      fpc = "unit"
    ),
    "stratum 'a'",
    class = cls
  )
  expect_equal(fit$detail$.n_1[1L], 1)
  expect_warning(
    n_alloc_joint(
      frame,
      measures,
      targets = targets,
      take_2_min = 2,
      take_2_max = 20,
      fpc = "unit"
    ),
    "stratum 'a'",
    class = cls
  )
  census <- transform(frame, take_2 = 10, N = c(20, 60000), N_1 = c(1, 600))
  expect_no_warning(
    fit <- n_alloc_joint(census, measures, targets = targets, fpc = "unit")
  )
  expect_equal(fit$detail$.n_1[1L], 1)
})

# A design that takes the only PSU of a known population is a first-stage
# census, so neither the sizing nor the precision route warns.
test_that("a single PSU that is the whole population gives no warning", {
  expect_no_warning(n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 9000,
    unit_relvar = 1,
    N = c(1, 5000)
  ))
  expect_no_warning(
    prec_cluster(c(1, 20), icc = 0.05, unit_relvar = 1, N = c(1, 5000))
  )
  expect_warning(
    prec_cluster(c(1, 20), icc = 0.05, unit_relvar = 1, N = c(40, 5000)),
    class = "svyplan_warning_lonely_psu"
  )
})

## A first-stage census given through indicator columns or per domain is
## not a lonely PSU: the warning and design_df() read the validated
## population on every route, and a domain warning names its domains.

test_that("an indicator-table census gives no warning on any route", {
  ind <- data.frame(
    name = "a",
    var = 1,
    mean = 10,
    cv = 0.05,
    icc_1 = 0.05,
    N_1 = 1,
    N = 40
  )
  expect_no_warning(n_cluster(ind, stage_cost = c(500, 50), stage_n = c(1, NA)))
  expect_warning(
    n_cluster(
      transform(ind, N_1 = 6, N = 240),
      stage_cost = c(500, 50),
      stage_n = c(1, NA)
    ),
    class = "svyplan_warning_lonely_psu"
  )

  dom <- data.frame(
    name = c("a", "b"),
    var = 1,
    mean = 10,
    cv = 0.05,
    icc_1 = 0.05,
    dom = c("x", "y"),
    N_1 = c(1, 6),
    N = c(40, 240)
  )
  for (args in list(
    list(stage_n = c(1, NA)),
    list(budget = 3000, allocation = "joint")
  )) {
    ws <- list()
    fit <- withCallingHandlers(
      do.call(
        n_cluster,
        c(list(dom, stage_cost = c(500, 50), domains = "dom"), args)
      ),
      warning = function(w) {
        ws[[length(ws) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }
    )
    expect_length(ws, 1L)
    expect_s3_class(ws[[1L]], "svyplan_warning_lonely_psu")
    expect_match(conditionMessage(ws[[1L]]), "stratum 'y' has a single PSU")
    expect_equal(unname(fit$domains$stage_1), c(1, 1))
    expect_warning(
      d <- design_df(fit),
      "'y'",
      class = "svyplan_warning_lonely_psu"
    )
    expect_identical(d$strata$.status, c("census", "singleton"))
    expect_identical(d$domains$.status, c("census", "singleton"))
    expect_equal(d$df, 0)
    expect_equal(d$n_strata, 1)
  }

  tab <- data.frame(
    name = c("a", "b"),
    var = 1,
    mean = 10,
    icc_1 = 0.05,
    n_1 = 1,
    take_2 = 10,
    dom = c("x", "y"),
    N_1 = c(1, 4),
    N = c(40, 160)
  )
  expect_warning(
    prec_cluster(tab, domains = "dom"),
    "stratum 'y' has a single PSU",
    class = "svyplan_warning_lonely_psu"
  )
  one <- tab[1L, setdiff(names(tab), c("dom", "N_1", "N"))]
  expect_warning(prec_cluster(one), class = "svyplan_warning_lonely_psu")
  expect_no_warning(prec_cluster(transform(one, N_1 = 1, N = 40)))
  expect_no_warning(prec_cluster(transform(one, n_1 = 2)))
})

## A single PSU given to prec_cluster() warns as the sizing route does,
## and a summary of a single-PSU fit does not repeat the fit's warning.

test_that("a given design on a single PSU warns, and its summary stays quiet", {
  expect_warning(
    p <- prec_cluster(c(1, 20), icc = 0.05, unit_relvar = 1),
    "single PSU, so no between-PSU variance can be estimated",
    class = "svyplan_warning_lonely_psu"
  )
  expect_true(is.finite(p$cv))
  expect_no_warning(prec_cluster(c(2, 20), icc = 0.05, unit_relvar = 1))

  fit <- suppressWarnings(n_cluster(
    stage_cost = c(5000, 50),
    icc = 0.05,
    budget = 9000,
    unit_relvar = 1
  ))
  expect_equal(fit$n[[1L]], 1)
  expect_no_warning(summary(fit))
  expect_warning(prec_cluster(fit, n = as.integer(fit)), "single PSU")
})

## Stratum names that repeat across domains left rows and messages that
## could not be told apart. Oracle: the columns of the input frame (rung 1).

test_that("the strata of design_df() name the domains of repeated names", {
  fr <- data.frame(
    province = rep(c("North", "South"), each = 2),
    stratum = rep(c("Urban", "Rural"), 2),
    N = c(2000, 3000, 1800, 3200),
    sd = 10
  )
  a <- prec_alloc(fr, n = c(1, 30, 20, 1), domains = "province")
  expect_warning(
    d <- design_df(a),
    "strata 'North/Urban', 'South/Rural' each",
    class = "svyplan_warning_lonely_psu"
  )
  expect_identical(as.list(d$strata[1:2]), as.list(fr[1:2]))
  expect_match(
    paste(trimws(capture.output(print(d))), collapse = " "),
    "no df from  North/Urban (singleton), South/Rural (singleton)",
    fixed = TRUE
  )
  lines <- capture.output(print(summary(d)))
  tab <- lines[which(lines == "Strata") + 1:6]
  keys <- vapply(strsplit(tab, " {2,}"), `[`, "", 1L)
  expect_identical(keys, c("province", fr$province, "overall"))
  named <- vapply(strsplit(tab[2:5], " {2,}"), `[`, "", 2L)
  expect_identical(named, fr$stratum)

  fr$stratum <- letters[1:4]
  a <- prec_alloc(fr, n = rep(20, 4), domains = "province")
  expect_identical(names(design_df(a)$strata)[1L], "stratum")
})

## A stratum whose population is one unit is observed in full. It has no df
## and no variance to estimate, and a second unit does not exist.

test_that("a stratum of one unit in the population is a census", {
  fr <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(100, 50, 1),
    sd = c(3, 4, NA),
    mean = 9
  )
  joint <- list(
    frame = fr[c("stratum", "N")],
    measures = data.frame(name = "y", fr[c("stratum", "mean", "sd")]),
    targets = data.frame(name = "y", cv = 0.05)
  )
  n <- c(13, 7, 1)
  fits <- list(
    n_alloc(fr, n = 21),
    n_alloc(fr, cv = 0.05, resp_rate = 0.8),
    prec_alloc(fr, n = n),
    do.call(n_alloc_joint, joint)
  )
  for (fit in fits) {
    expect_no_warning(d <- design_df(fit))
    units <- d$strata$n_units
    expect_identical(d$strata$.status, c("ok", "ok", "census"))
    expect_equal(units[3], 1)
    expect_equal(d$df, sum(units[1:2]) - 2)
    expect_equal(d$n_strata, 2)
  }
  expect_equal(
    expect_no_warning(design_df(fits[[1]], method = "satterthwaite"))$n_strata,
    2
  )
  fr$dom <- c("x", "x", "y")
  d <- expect_no_warning(design_df(n_alloc(fr, n = 21, domains = "dom")))
  expect_identical(d$domains$.status, c("ok", "census"))
})

test_that("one unit from a larger stratum remains a singleton", {
  fr <- data.frame(stratum = c("a", "b"), N = c(100, 1), sd = c(3, 1), mean = 9)
  single <- function(fit) {
    expect_warning(d <- design_df(fit), "'b' has a single unit")
    expect_identical(d$strata$.status, c("ok", "singleton"))
  }
  ## An infinite population, and N = 2
  single(prec_alloc(fr, n = c(10, 1), fpc = "none"))
  single(prec_alloc(transform(fr, N = c(100, 2)), n = c(10, 1)))
})

test_that("one unit with a planned nonresponse variance is a singleton", {
  fr <- data.frame(
    stratum = c("a", "b"),
    N = c(100, 1),
    sd = c(3, 60),
    mean = 9
  )
  fit <- prec_alloc(fr, n = c(10, 1), resp_rate = 0.8)
  expect_gt(fit$detail$.share[2], 0)
  for (method in c("nominal", "satterthwaite")) {
    expect_warning(
      d <- design_df(fit, method = method),
      "'b' has a single unit"
    )
    expect_identical(d$strata$.status, c("ok", "singleton"))
    ## Its variance has no df, so the approximation gives 0
    expect_equal(d$df, if (method == "nominal") 9 else 0)
  }
  ## Without the variance, or with a full response, the df are those of 'a'
  controls <- list(
    prec_alloc(transform(fr, sd = c(3, 0)), n = c(10, 1), resp_rate = 0.8),
    prec_alloc(fr, n = c(10, 1)),
    prec_alloc(fr, n = c(10, 1), eligible_per_unit = 3)
  )
  for (fit in controls) {
    expect_equal(fit$detail$.share[2], 0)
    d <- expect_no_warning(design_df(fit, method = "satterthwaite"))
    expect_identical(d$strata$.status, c("ok", "census"))
    expect_equal(d$df, 9)
  }
})

test_that("the status in a joint design does not depend on the table", {
  frame <- data.frame(stratum = c("a", "b"), N = c(100, 1))
  measures <- data.frame(
    stratum = rep(c("a", "b"), 2),
    name = rep(c("y", "z"), each = 2),
    sd = c(3, 60, 3, 0),
    mean = 9
  )
  targets <- data.frame(name = c("y", "z"), cv = 0.9)
  status <- function(frame, measures, ...) {
    fit <- n_alloc_joint(
      frame,
      measures = measures,
      targets = targets,
      min_n_stratum = 1,
      ...
    )
    warned <- FALSE
    d <- withCallingHandlers(
      design_df(fit),
      svyplan_warning_lonely_psu = function(w) {
        if (grepl("'b'", conditionMessage(w))) {
          warned <<- TRUE
        }
        invokeRestart("muffleWarning")
      }
    )
    b <- d$strata$.status[d$strata$stratum == "b"]
    expect_identical(warned, b == "singleton")
    b
  }
  for (value in c(1, 3)) {
    u <- c(1, value)
    expect_identical(
      status(transform(frame, eligible_per_unit = u), measures),
      "census"
    )
    expect_identical(
      status(frame, transform(measures, eligible_per_unit = rep(u, 2))),
      "census"
    )
  }
  ## A response rate in the frame, in the measures or as a scalar
  r <- c(1, 0.8)
  low <- transform(measures, resp_rate = rep(r, 2))
  expect_identical(
    status(transform(frame, resp_rate = r), measures),
    "singleton"
  )
  expect_identical(status(frame, low), "singleton")
  expect_identical(status(frame, measures, resp_rate = 0.8), "singleton")
  ## Rows in another order, and a value in the measures before the frame
  expect_identical(status(frame[2:1, ], low[c(4, 1, 3, 2), ]), "singleton")
  expect_identical(
    status(
      transform(frame, resp_rate = r),
      transform(measures, resp_rate = c(1, 1, 1, NA))
    ),
    "census"
  )
  ## Nonresponse of the indicator without variance only
  expect_identical(
    status(frame, transform(measures, resp_rate = c(1, 1, 1, 0.8))),
    "census"
  )
  ## A proportion of one eligible unit has no variance, of three it has
  p <- data.frame(stratum = c("a", "b"), name = "y", p = 0.3)
  targets <- targets[1, ]
  expect_identical(status(frame, p, resp_rate = 0.8), "census")
  expect_identical(
    status(frame, transform(p, eligible_per_unit = 3), resp_rate = 0.8),
    "singleton"
  )
})
