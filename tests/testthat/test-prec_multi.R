test_that("prec_multi simple mode computes per-indicator precision", {
  targets <- data.frame(
    name = c("stunting", "vaccination", "anemia"),
    p = c(0.30, 0.70, 0.10),
    n = c(400, 400, 400)
  )
  result <- prec_multi(targets)
  expect_s3_class(result, "svyplan_prec")
  expect_equal(result$type, "multi")
  expect_equal(nrow(result$detail), 3L)

  for (i in 1:3) {
    p <- targets$p[i]
    se_exp <- sqrt(p * (1 - p) / 400)
    expect_equal(result$detail$.se[i], se_exp, tolerance = 1e-6)
  }
})

test_that("prec_multi simple mode with deff and resp_rate", {
  targets <- data.frame(
    name = c("stunting", "vaccination"),
    p = c(0.30, 0.70),
    n = c(500, 500),
    deff = c(1.5, 2.0),
    resp_rate = c(0.8, 0.9)
  )
  result <- prec_multi(targets)
  expect_equal(nrow(result$detail), 2L)

  n_eff <- 500 * 0.8 / 1.5
  se_exp <- sqrt(0.3 * 0.7 / n_eff)
  expect_equal(result$detail$.se[1], se_exp, tolerance = 1e-6)
})

test_that("prec_multi simple mode honors global prop_method", {
  targets <- data.frame(p = 0.05, n = 400)

  res_wilson <- prec_multi(targets, prop_method = "wilson")
  ref_wilson <- prec_prop(p = 0.05, n = 400, method = "wilson")
  expect_equal(res_wilson$detail$.se[1], ref_wilson$se, tolerance = 1e-6)
  expect_equal(res_wilson$detail$.moe[1], ref_wilson$moe, tolerance = 1e-6)
  expect_equal(res_wilson$detail$.cv[1], ref_wilson$cv, tolerance = 1e-6)

  res_logodds <- prec_multi(targets, prop_method = "logodds")
  ref_logodds <- prec_prop(p = 0.05, n = 400, method = "logodds")
  expect_equal(res_logodds$detail$.se[1], ref_logodds$se, tolerance = 1e-6)
  expect_equal(res_logodds$detail$.moe[1], ref_logodds$moe, tolerance = 1e-6)
  expect_equal(res_logodds$detail$.cv[1], ref_logodds$cv, tolerance = 1e-6)
})

test_that("prec_multi targets prop_method overrides the global default", {
  targets <- data.frame(
    name = c("rare", "common"),
    p = c(0.05, 0.5),
    n = c(400, 400),
    prop_method = c("wilson", NA)
  )

  res <- prec_multi(targets, prop_method = "wald")
  ref_rare <- prec_prop(p = 0.05, n = 400, method = "wilson")
  ref_common <- prec_prop(p = 0.5, n = 400, method = "wald")

  expect_equal(res$detail$.moe[1], ref_rare$moe, tolerance = 1e-6)
  expect_equal(res$detail$.moe[2], ref_common$moe, tolerance = 1e-6)
})

test_that("prec_multi prop_method is ignored for mean rows", {
  targets <- data.frame(
    name = c("prop_ind", "mean_ind"),
    p = c(0.05, NA),
    var = c(NA, 100),
    mean = c(NA, 50),
    n = c(400, 400),
    prop_method = c("wilson", "logodds")
  )

  res <- prec_multi(targets)
  ref_prop <- prec_prop(p = 0.05, n = 400, method = "wilson")
  ref_mean <- prec_mean(var = 100, mean = 50, n = 400)

  expect_equal(res$detail$.moe[1], ref_prop$moe, tolerance = 1e-6)
  expect_equal(res$detail$.moe[2], ref_mean$moe, tolerance = 1e-6)
  expect_equal(res$detail$.cv[2], ref_mean$cv, tolerance = 1e-6)
})

test_that("prec_multi validates prop_method values in simple mode", {
  expect_error(
    prec_multi(data.frame(p = 0.3, n = 100), prop_method = "bad"),
    "'prop_method' must be one of"
  )
  expect_error(
    prec_multi(data.frame(p = 0.3, n = 100, prop_method = "bad")),
    "'prop_method' values must be one of"
  )
})

test_that("prec_multi multistage mode computes per-indicator CV", {
  targets <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    n_1 = c(50, 50),
    take_2 = c(12, 12),
    icc_1 = c(0.02, 0.05)
  )
  result <- prec_cluster(targets, stage_cost = c(500, 50))
  expect_equal(result$type, "cluster")
  expect_equal(nrow(result$detail), 2L)
  expect_true(all(!is.na(result$detail$.cv)))
})

test_that("prec_multi requires n column", {
  targets <- data.frame(p = 0.3, moe = 0.05)
  expect_error(prec_multi(targets), "must contain an 'n' column")
})

test_that("prec_multi.svyplan_n preserves proportion method from n_multi()", {
  targets <- data.frame(p = 0.05, moe = 0.02)
  n_res <- n_multi(targets, prop_method = "wilson")
  p_res <- prec_multi(n_res, solution = "continuous")
  ref <- prec_prop(p = 0.05, n = n_res$continuous$n, method = "wilson")

  expect_equal(p_res$detail$.moe[1], ref$moe, tolerance = 1e-6)
  expect_equal(p_res$detail$.cv[1], ref$cv, tolerance = 1e-6)
})

test_that("prec_multi simple errors on invalid p", {
  expect_error(
    prec_multi(data.frame(p = 0, n = 100)),
    "p.*\\(0, 1\\)"
  )
  expect_error(
    prec_multi(data.frame(p = 1, n = 100)),
    "p.*\\(0, 1\\)"
  )
  expect_error(
    prec_multi(data.frame(p = -0.1, n = 100)),
    "p.*\\(0, 1\\)"
  )
})

test_that("prec_multi simple errors on invalid var", {
  expect_error(
    prec_multi(data.frame(var = -10, n = 100)),
    "var.*positive"
  )
  expect_error(
    prec_multi(data.frame(var = 0, n = 100)),
    "var.*positive"
  )
})

test_that("prec_multi simple reads a zero mu as no relative scale", {
  # Closed form: se = sqrt(10 / 100), with cv and rmoe NA at a zero level.
  x <- prec_multi(data.frame(var = 10, mean = 0, n = 100))
  expect_equal(x$detail$.se, sqrt(10 / 100))
  expect_true(is.na(x$detail$.cv))
  expect_error(
    prec_multi(data.frame(var = 10, mean = Inf, n = 100)),
    "must be finite"
  )
})

test_that("a negative mu round trips, since CV divides by its absolute value", {
  x <- n_multi(data.frame(var = 100, mean = -5, cv = 0.1))
  p <- prec_multi(x)
  expect_s3_class(p, "svyplan_prec")
  expect_equal(p$detail$.cv, 0.1, tolerance = 1e-8)

  # the sign of mu does not move the size, only its magnitude does
  expect_equal(
    x$continuous$n,
    n_multi(data.frame(var = 100, mean = 5, cv = 0.1))$continuous$n
  )
})

test_that("prec_multi cluster requires take_2 column", {
  targets <- data.frame(
    p = 0.3,
    n_1 = 50,
    icc_1 = 0.05
  )
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 50)),
    "requires 'n_1' and stage take columns"
  )
})

test_that("prec_multi 3-stage requires take_3 column", {
  targets <- data.frame(
    p = 0.3,
    n_1 = 50,
    take_2 = 10,
    icc_1 = 0.05,
    icc_2 = 0.1
  )
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 100, 50)),
    "a 3-stage table requires take column\\(s\\) 'take_3'"
  )
  expect_error(
    prec_cluster(
      transform(targets, icc_2 = NULL),
      stage_cost = c(500, 100, 50)
    ),
    "a 3-stage table requires take column\\(s\\) 'take_3'"
  )
  expect_error(prec_cluster(targets), "'icc_2'.*past the last stage")
})

test_that("prec_multi cluster errors on NA in take_2", {
  targets <- data.frame(
    p = c(0.3, 0.1),
    n_1 = c(50, 50),
    take_2 = c(10, NA),
    icc_1 = c(0.05, 0.02)
  )
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 50)),
    "take_2.*non-NA"
  )
})

test_that("prec_multi cluster errors on negative unit_relvar", {
  targets <- data.frame(
    p = 0.3,
    n_1 = 50,
    take_2 = 10,
    icc_1 = 0.05,
    unit_relvar = -1
  )
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 50)),
    "unit_relvar.*positive"
  )
})

test_that("prec_multi cluster errors on zero unit_relvar", {
  targets <- data.frame(
    p = 0.3,
    n_1 = 50,
    take_2 = 10,
    icc_1 = 0.05,
    unit_relvar = 0
  )
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 50)),
    "unit_relvar.*positive"
  )
})

test_that("prec_multi cluster errors on negative var_ratio_1", {
  targets <- data.frame(
    p = 0.3,
    n_1 = 50,
    take_2 = 10,
    icc_1 = 0.05,
    var_ratio_1 = -1
  )
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 50)),
    "var_ratio_1.*positive"
  )
})

test_that("prec_multi cluster errors on negative var_ratio_2", {
  targets <- data.frame(
    p = 0.3,
    n_1 = 50,
    take_2 = 10,
    take_3 = 5,
    icc_1 = 0.05,
    icc_2 = 0.05,
    var_ratio_2 = -1
  )
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 100, 50)),
    "var_ratio_2.*positive"
  )
})

test_that("prec_multi cluster errors on missing icc_1", {
  targets <- data.frame(p = 0.3, n_1 = 50, take_2 = 10)
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 50)),
    "requires.*icc_1"
  )
})

test_that("prec_multi cluster errors on icc_1 out of range", {
  targets <- data.frame(p = 0.3, n_1 = 50, take_2 = 2, icc_1 = -2)
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 50)),
    "icc_1.*\\[0, 1\\]"
  )
  targets2 <- data.frame(p = 0.3, n_1 = 50, take_2 = 2, icc_1 = 1.5)
  expect_error(
    prec_cluster(targets2, stage_cost = c(500, 50)),
    "icc_1.*\\[0, 1\\]"
  )
})

test_that("prec_multi cluster errors on NA icc_1", {
  targets <- data.frame(p = 0.3, n_1 = 50, take_2 = 10, icc_1 = NA_real_)
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 50)),
    "icc_1.*finite numbers in \\[0, 1\\]"
  )
})

test_that("prec_multi 3-stage errors on missing icc_2", {
  targets <- data.frame(
    p = 0.3,
    n_1 = 50,
    take_2 = 10,
    take_3 = 5,
    icc_1 = 0.05
  )
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 100, 50)),
    "requires.*icc_2"
  )
})

test_that("prec_multi 3-stage errors on NA icc_2", {
  targets <- data.frame(
    p = 0.3,
    n_1 = 50,
    take_2 = 10,
    take_3 = 5,
    icc_1 = 0.05,
    icc_2 = NA_real_
  )
  expect_error(
    prec_cluster(targets, stage_cost = c(500, 100, 50)),
    "icc_2.*finite numbers in \\[0, 1\\]"
  )
})

test_that("prec_multi errors on gross n above a finite row N with the label", {
  tg <- data.frame(
    name = c("ok", "bad"),
    p = c(0.3, 0.4),
    n = c(50, 120),
    N = c(Inf, 100)
  )
  expect_error(prec_multi(tg), "for bad")
})

test_that("prop_method reaches the multistage path and Wald is unchanged", {
  base <- data.frame(name = "stunting", p = 0.10, moe = 0.03, icc_1 = 0.02)
  sizes <- vapply(
    c("wald", "wilson", "logodds", "beta"),
    function(m) {
      tg <- base
      tg$prop_method <- m
      n_cluster(tg, stage_cost = c(500, 50))$continuous$total_n
    },
    numeric(1L)
  )

  # A Wald moe target still converts as moe / (z p), so the Wald size is the
  # one the package returned before the conversion became method-specific.
  expect_equal(unname(sizes[["wald"]]), 546.5310, tolerance = 1e-4)
  expect_equal(
    unname(sizes[["wald"]]),
    n_cluster(base, stage_cost = c(500, 50))$continuous$total_n,
    tolerance = 1e-10
  )

  # The stricter intervals demand more, in the order they demand it in the
  # single-indicator path.
  expect_true(all(diff(unname(sizes)) > 0))
})

test_that("the multistage moe round trip closes under every method", {
  for (m in c("wald", "wilson", "logodds", "beta")) {
    tg <- data.frame(
      name = "stunting",
      p = 0.10,
      moe = 0.03,
      icc_1 = 0.02,
      prop_method = m
    )
    achieved <- prec_cluster(
      n_cluster(tg, stage_cost = c(500, 50)),
      solution = "continuous"
    )
    expect_equal(achieved$detail$.moe, 0.03, tolerance = 1e-8)
    expect_equal(
      achieved$detail$.se,
      achieved$detail$.cv * 0.10,
      tolerance = 1e-12
    )
  }
})

test_that("a negative mean keeps the multistage moe conversion positive", {
  tg <- data.frame(
    name = "balance",
    var = 100,
    mean = -10,
    moe = 1,
    icc_1 = 0.05
  )
  res <- n_cluster(tg, stage_cost = c(500, 50))
  expect_gt(res$continuous$detail$.cv_target, 0)
  expect_equal(
    res$continuous$detail$.cv_target,
    res$continuous$detail$.cv,
    tolerance = 1e-6
  )

  achieved <- prec_cluster(res, solution = "continuous")
  expect_gt(achieved$detail$.se, 0)
  expect_equal(achieved$detail$.moe, 1, tolerance = 1e-8)
})

test_that("prec_multi applies a row's df to mean indicators", {
  tg <- data.frame(name = "x", var = 100, n = 100, mean = 10, df = 5)
  expect_equal(
    prec_multi(tg)$detail$.moe,
    prec_mean(var = 100, n = 100, mean = 10, df = 5)$moe,
    tolerance = 1e-10
  )

  # The quantile has to move, otherwise the row silently reports the normal
  # interval that the documented promise says df replaces.
  expect_gt(
    prec_multi(tg)$detail$.moe,
    prec_multi(data.frame(
      name = "x",
      var = 100,
      n = 100,
      mean = 10
    ))$detail$.moe
  )
})

test_that("df is applied per row across mixed indicator types", {
  tg <- data.frame(
    name = c("prop", "mean"),
    p = c(0.3, NA),
    var = c(NA, 100),
    n = c(100, 100),
    mean = c(NA, 10),
    df = c(NA, 5)
  )
  res <- prec_multi(tg)
  expect_equal(
    res$detail$.moe[1],
    prec_prop(p = 0.3, n = 100)$moe,
    tolerance = 1e-10
  )
  expect_equal(
    res$detail$.moe[2],
    prec_mean(var = 100, n = 100, mean = 10, df = 5)$moe,
    tolerance = 1e-10
  )
})

test_that("a negative mean does not misdirect budget-mode binding", {
  # The demanding indicator carries the negative mean. A signed conversion
  # makes its target negative, so the worst-ratio search cannot select it.
  tg <- data.frame(
    name = c("balance", "income"),
    var = c(100, 400),
    mean = c(-10, 50),
    moe = c(1, 10),
    icc_1 = c(0.05, 0.05)
  )
  res <- n_cluster(tg, stage_cost = c(500, 50), budget = 200000)

  expect_true(all(res$continuous$detail$.cv_target > 0))
  expect_equal(res$continuous$binding, "balance")
  expect_true(res$continuous$detail$.binding[res$detail$name == "balance"])
})

## The default prec_cluster() path reported only .cv, leaving .se, .moe
## and .rmoe NA against a \value that promises all four.

test_that("prec_cluster() fills every detail column from sizes alone", {
  indicators <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    n_1 = c(60, 60),
    take_2 = c(12, 12),
    icc_1 = c(0.02, 0.05)
  )
  d <- prec_cluster(indicators)$detail

  expect_true(all(is.finite(d$.se)))
  expect_true(all(is.finite(d$.moe)))
  expect_true(all(is.finite(d$.rmoe)))
  expect_true(all(is.finite(d$.cv)))

  expect_equal(d$.se, d$.cv * indicators$p, tolerance = 1e-12)
  expect_equal(d$.moe, stats::qnorm(0.975) * d$.se, tolerance = 1e-10)
  expect_equal(d$.rmoe, d$.moe / indicators$p, tolerance = 1e-12)
})

test_that("prec_cluster() scales .se by each estimand without a target", {
  mean_row <- prec_cluster(data.frame(
    var = 100,
    mean = -10,
    n_1 = 60,
    take_2 = 12,
    icc_1 = 0.05
  ))$detail
  expect_gt(mean_row$.se, 0)
  expect_equal(mean_row$.se, mean_row$.cv * 10, tolerance = 1e-12)

  ratio_row <- prec_cluster(data.frame(
    r = 0.4,
    cv_num = 0.5,
    cv_den = 0.3,
    component_cor = 0.6,
    n_1 = 60,
    take_2 = 12,
    icc_1 = 0.03
  ))$detail
  expect_equal(ratio_row$.se, ratio_row$.cv * 0.4, tolerance = 1e-12)
  expect_equal(ratio_row$.rmoe, ratio_row$.moe / 0.4, tolerance = 1e-12)
})

test_that("a cv-target allocation reports .se and .moe on the way back", {
  fit <- n_cluster(
    data.frame(
      name = c("a", "b"),
      p = c(0.3, 0.1),
      cv = c(0.10, 0.15),
      icc_1 = c(0.02, 0.05)
    ),
    stage_cost = c(500, 50)
  )
  d <- prec_cluster(fit, solution = "continuous")$detail

  expect_true(all(is.finite(d$.se)))
  expect_equal(d$.se, d$.cv * c(0.3, 0.1), tolerance = 1e-12)
  expect_true(all(d$.cv <= c(0.10, 0.15) + 1e-8))
  expect_equal(max(d$.cv - c(0.10, 0.15)), 0, tolerance = 1e-6)
})

test_that("a prec object with no mode round trips on its cv", {
  # The indicators round trip reads .moe only on a stored "moe" mode,
  # never on the column being populated. Now that a result built from sizes
  # alone carries a .moe, keying off the column instead would silently
  # restate the target through a row's interval method, exact only under Wald.
  p <- prec_cluster(
    data.frame(
      name = c("a", "b"),
      p = c(0.30, 0.10),
      n_1 = c(60, 60),
      take_2 = c(12, 12),
      icc_1 = c(0.02, 0.05)
    ),
    stage_cost = c(500, 50)
  )
  expect_null(p$params$mode)

  back <- n_cluster(p)
  expect_equal(back$params$mode, "cv")
  expect_equal(
    back$continuous$detail$.cv_target,
    p$detail$.cv,
    tolerance = 1e-10
  )
})

## Assessing a sizing result

test_that("prec_multi(fit) assesses every row at the size the fit chose", {
  fit <- n_multi(data.frame(
    name = c("easy", "hard"),
    p = 0.5,
    moe = c(0.10, 0.01)
  ))
  pr <- prec_multi(fit, solution = "continuous")
  expect_equal(pr$cv, fit$continuous$detail$.cv)
  expect_equal(pr$params$indicators$n, rep(fit$continuous$n, 2))
  expect_equal(n_multi(pr)$continuous$n, fit$continuous$n)
})

test_that("prec_multi(fit) assesses a domain at its quota or its yield", {
  ind <- data.frame(
    name = "a",
    p = 0.5,
    moe = 0.05,
    dom = c("A", "B"),
    share = c(0.25, 0.75)
  )
  sep <- n_multi(ind, domains = "dom")
  expect_equal(
    prec_multi(sep, solution = "continuous")$params$indicators$n,
    sep$continuous$domains$.n
  )

  nat <- n_multi(ind, domains = "dom", domain_sampling = "natural")
  pr <- prec_multi(nat, solution = "continuous")
  expect_equal(pr$params$indicators$n, nat$continuous$n * c(0.25, 0.75))
  expect_equal(pr$cv[1], prec_prop(0.5, n = nat$continuous$n * 0.25)$cv)
  expect_lt(pr$cv[2], pr$cv[1])
  expect_equal(n_multi(pr)$continuous$n, nat$continuous$n, tolerance = 1e-8)
})

test_that("prec_multi(fit) drops the floors that shaped the size", {
  binding <- n_multi(data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.02),
    moe = c(0.05, 0.01),
    min_cases = c(NA, 60)
  ))
  slack <- n_multi(data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.02),
    moe = c(0.05, 0.01),
    min_cases = c(NA, 1)
  ))
  for (fit in list(binding, slack)) {
    pr <- prec_multi(fit, solution = "continuous")
    expect_equal(pr$cv, fit$continuous$detail$.cv)
    expect_null(pr$params$indicators$min_cases)
  }
  doms <- n_multi(
    data.frame(
      name = c("a", "w"),
      p = c(0.3, NA),
      moe = c(0.05, NA),
      min_respondents = c(NA, 900),
      dom = rep(c("A", "B"), each = 2)
    ),
    domains = "dom"
  )
  pr <- prec_multi(doms, solution = "continuous")
  expect_identical(pr$params$indicators$name, c("a", "a"))
  expect_equal(pr$params$indicators$n, doms$continuous$domains$.n)
  expect_equal(n_multi(pr)$continuous$n, doms$continuous$n)
})

test_that("prec_multi() keeps the domain key on every row of $detail", {
  ind <- data.frame(
    lga = c("A", "B", "C"),
    name = "mcpr",
    p = c(0.2, 0.08, 0.15),
    n = c(800, 900, 1000),
    eligible_per_unit = c(0.6, 2.3, 1.2)
  )
  pr <- prec_multi(ind, domains = "lga")
  expect_identical(names(pr$detail)[1:2], c("lga", "name"))
  expect_identical(pr$detail$lga, ind$lga)
  shuffled <- prec_multi(ind[c(3, 1, 2), ], domains = "lga")$detail
  expect_equal(
    shuffled[match(ind$lga, shuffled$lga), ],
    pr$detail,
    ignore_attr = TRUE
  )
  no_domain <- transform(ind[, -1], name = paste0("mcpr_", ind$lga))
  expect_identical(names(prec_multi(no_domain)$detail)[1], "name")

  cl <- prec_cluster(
    data.frame(
      region = c("N", "S"),
      name = "a",
      p = 0.3,
      n_1 = 40,
      take_2 = 10,
      icc_1 = 0.05
    ),
    domains = "region"
  )
  expect_identical(cl$detail$region, c("N", "S"))
})
