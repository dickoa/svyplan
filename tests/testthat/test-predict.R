test_that("predict.svyplan_n returns correct shape for proportions", {
  x <- n_prop(p = 0.3, moe = 0.05, deff = 1.5)
  nd <- expand.grid(deff = c(1, 1.5, 2), resp_rate = c(0.8, 0.9))
  res <- predict(x, nd)

  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 6L)
  expect_true(all(
    c("deff", "resp_rate", ".solution", ".n", ".se", ".moe", ".cv") %in%
      names(res)
  ))
})

test_that("higher deff produces larger n for proportions", {
  x <- n_prop(p = 0.3, moe = 0.05)
  nd <- data.frame(deff = c(1, 2, 3))
  res <- predict(x, nd)

  expect_true(all(diff(res$.n) > 0))
})

test_that("single-row identity for n_prop", {
  x <- n_prop(p = 0.3, moe = 0.05, deff = 1.5, resp_rate = 0.9)
  nd <- data.frame(p = 0.3, moe = 0.05, deff = 1.5, resp_rate = 0.9)
  res <- predict(x, nd, solution = "continuous")

  expect_equal(res$.n, x$continuous$n, tolerance = 1e-8)
  expect_equal(res$.se, x$continuous$se, tolerance = 1e-8)
})

test_that("predict.svyplan_n switches from moe to cv mode", {
  x <- n_prop(p = 0.3, moe = 0.05)
  nd <- data.frame(cv = c(0.05, 0.10))
  res <- predict(x, nd, solution = "continuous")

  ref1 <- n_prop(p = 0.3, cv = 0.05)
  ref2 <- n_prop(p = 0.3, cv = 0.10)
  expect_equal(res$.n[1], ref1$continuous$n, tolerance = 1e-8)
  expect_equal(res$.n[2], ref2$continuous$n, tolerance = 1e-8)
})

test_that("predict.svyplan_n works for means", {
  x <- n_mean(var = 100, moe = 2, deff = 1.5)
  nd <- data.frame(deff = c(1, 2))
  res <- predict(x, nd)

  expect_equal(nrow(res), 2L)
  expect_true(res$.n[2] > res$.n[1])
})

test_that("single-row identity for n_mean", {
  x <- n_mean(var = 100, mean = 50, cv = 0.05, N = 5000)
  nd <- data.frame(var = 100, mean = 50, cv = 0.05, N = 5000)
  res <- predict(x, nd, solution = "continuous")

  expect_equal(res$.n, x$continuous$n, tolerance = 1e-8)
})

test_that("no duplicate columns when newdata overlaps result names", {
  x <- n_prop(p = 0.3, moe = 0.05)
  nd <- data.frame(moe = c(0.03, 0.05))
  res <- predict(x, nd)
  expect_equal(sum(names(res) == "moe"), 1L)
  expect_named(res, c("moe", ".solution", ".n", ".se", ".moe", ".cv", ".rmoe"))

  nd2 <- data.frame(cv = c(0.05, 0.10))
  res2 <- predict(x, nd2)
  expect_equal(sum(names(res2) == "cv"), 1L)

  cl <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  nd3 <- data.frame(cv = c(0.03, 0.05))
  res3 <- predict(cl, nd3)
  expect_equal(sum(names(res3) == "cv"), 1L)

  pw <- power_prop(p1 = 0.30, p2 = 0.35, n = 500, power = NULL)
  nd4 <- data.frame(n = c(200, 500))
  res4 <- predict(pw, nd4)
  expect_equal(sum(names(res4) == "n"), 1L)
})

test_that("predict.svyplan_n errors on two precision targets in one row", {
  x <- n_prop(p = 0.3, moe = 0.05)
  nd <- data.frame(moe = 0.05, cv = 0.10)
  expect_error(predict(x, nd), "Row 1 has more than one")
})

test_that("predict.svyplan_multi supports scenario grids", {
  targets <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05)
  )
  x <- n_multi(targets)
  res <- predict(
    x,
    data.frame(deff = c(1, 1.5), target_mult = c(1, 0.8)),
    solution = "continuous"
  )
  expect_equal(nrow(res), 2L)
  expect_equal(res$.n[1], x$continuous$n, tolerance = 1e-8)
  expect_gt(res$.n[2], res$.n[1])
  expect_error(predict(x, data.frame(cv = 0.05)), "unknown parameter")
})

test_that("predict.svyplan_cluster varies budget", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  nd <- data.frame(budget = c(50000, 100000, 200000))
  res <- predict(x, nd, solution = "continuous")

  expect_equal(nrow(res), 3L)
  expect_true(all(
    c(".stage_1", ".stage_2", ".total_n", ".cv", ".cost") %in% names(res)
  ))
  expect_true(all(diff(res$.cv) < 0))
})

test_that("predict.svyplan_cluster varies cv", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  nd <- data.frame(cv = c(0.03, 0.05, 0.10))
  res <- predict(x, nd, solution = "continuous")

  expect_true(all(diff(res$.cost) < 0))
})

test_that("predict.svyplan_cluster supports varying icc only", {
  cl <- n_cluster(
    stage_cost = c(750, 100),
    icc = 0.05,
    unit_relvar = 1,
    var_ratio = 1,
    budget = 1e5
  )
  nd <- data.frame(icc = c(0.01, 0.05, 0.10, 0.20))
  res <- predict(cl, nd, solution = "continuous")

  expect_equal(nrow(res), 4L)
  expect_equal(res$icc, nd$icc)

  ref_cv <- vapply(
    nd$icc,
    function(d) {
      n_cluster(
        stage_cost = c(750, 100),
        icc = d,
        unit_relvar = 1,
        var_ratio = 1,
        budget = 1e5
      )$continuous$cv
    },
    numeric(1)
  )
  expect_equal(res$.cv, ref_cv, tolerance = 1e-8)
})

test_that("predict.svyplan_cluster supports varying var_ratio in 2-stage", {
  cl <- n_cluster(
    stage_cost = c(750, 100),
    icc = 0.05,
    unit_relvar = 1,
    var_ratio = 1,
    budget = 1e5
  )
  nd <- data.frame(var_ratio_1 = c(0.8, 1.0, 1.2))
  res <- predict(cl, nd, solution = "continuous")

  ref_cv <- vapply(
    nd$var_ratio_1,
    function(kval) {
      n_cluster(
        stage_cost = c(750, 100),
        icc = 0.05,
        unit_relvar = 1,
        var_ratio = kval,
        budget = 1e5
      )$continuous$cv
    },
    numeric(1)
  )
  expect_equal(res$.cv, ref_cv, tolerance = 1e-8)

  nd_alias <- data.frame(var_ratio = c(0.8, 1.0, 1.2))
  res_alias <- predict(cl, nd_alias, solution = "continuous")
  expect_equal(res_alias$.cv, ref_cv, tolerance = 1e-8)
})

test_that("predict.svyplan_cluster varies unit_relvar", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    unit_relvar = 1,
    cv = 0.05
  )
  nd <- data.frame(unit_relvar = c(0.5, 1, 2))
  res <- predict(x, nd, solution = "continuous")

  expect_equal(nrow(res), 3L)
  expect_true(all(diff(res$.total_n) > 0))
})

test_that("predict.svyplan_cluster uses original mode when no cv/budget in newdata", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  nd <- data.frame(resp_rate_1 = c(0.8, 0.9, 1.0))
  res <- predict(x, nd, solution = "continuous")

  expect_equal(nrow(res), 3L)
  expect_true(res$.stage_1[1] > res$.stage_1[3])
})

test_that("predict.svyplan_cluster supports varying stage costs", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  nd <- data.frame(cost_1 = c(500, 800), cost_2 = c(50, 120))
  res <- predict(x, nd, solution = "continuous")
  ref <- vapply(
    seq_len(nrow(nd)),
    function(i) {
      n_cluster(
        stage_cost = c(nd$cost_1[i], nd$cost_2[i]),
        icc = 0.05,
        budget = 100000,
        unit_relvar = 1
      )$continuous$cv
    },
    numeric(1)
  )
  expect_equal(res$.cv, ref, tolerance = 1e-8)

  x3 <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    budget = 200000,
    unit_relvar = 1
  )
  nd3 <- data.frame(
    cost_1 = c(500, 800),
    cost_2 = c(100, 150),
    cost_3 = c(50, 80)
  )
  res3 <- predict(x3, nd3, solution = "continuous")
  ref3 <- vapply(
    seq_len(nrow(nd3)),
    function(i) {
      n_cluster(
        stage_cost = c(nd3$cost_1[i], nd3$cost_2[i], nd3$cost_3[i]),
        icc = c(0.01, 0.05),
        budget = 200000,
        unit_relvar = 1
      )$continuous$cv
    },
    numeric(1)
  )
  expect_equal(res3$.cv, ref3, tolerance = 1e-8)
})

test_that("predict.svyplan_cluster supports stage-wise icc and var_ratio in 3-stage", {
  x <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    var_ratio = c(1.0, 1.0),
    budget = 200000,
    unit_relvar = 1
  )
  nd <- data.frame(
    icc_1 = c(0.01, 0.02),
    icc_2 = c(0.05, 0.08),
    var_ratio_1 = c(1.0, 1.2),
    var_ratio_2 = c(1.0 * (1 - 0.01), 1.2 * (1 - 0.02))
  )
  res <- predict(x, nd, solution = "continuous")

  ref <- vapply(
    seq_len(nrow(nd)),
    function(i) {
      n_cluster(
        stage_cost = c(500, 100, 50),
        icc = c(nd$icc_1[i], nd$icc_2[i]),
        var_ratio = c(nd$var_ratio_1[i], nd$var_ratio_2[i]),
        budget = 200000,
        unit_relvar = 1
      )$continuous$cv
    },
    numeric(1)
  )
  expect_equal(res$.cv, ref, tolerance = 1e-8)
})

test_that("out-of-range cost columns are an error in predict.svyplan_cluster", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  nd <- data.frame(cost_2 = 50, cost_3 = 50)
  expect_error(predict(x, nd), "unknown parameter")
})

test_that("overlapping icc/var_ratio aliases are an error in predict.svyplan_cluster", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    var_ratio = 1,
    budget = 100000,
    unit_relvar = 1
  )
  expect_error(
    predict(x, data.frame(icc = 0.05, icc_1 = 0.05)),
    "multiple columns"
  )
  expect_error(
    predict(x, data.frame(var_ratio = 1, var_ratio_1 = 1)),
    "multiple columns"
  )
})

test_that("scalar icc/var_ratio for 3 stages is an error in predict.svyplan_cluster", {
  x <- n_cluster(
    stage_cost = c(500, 100, 50),
    icc = c(0.01, 0.05),
    var_ratio = c(1, 1),
    budget = 200000,
    unit_relvar = 1
  )
  expect_error(
    predict(x, data.frame(icc = 0.02)),
    "icc_1'.*icc_2"
  )
  expect_error(
    predict(x, data.frame(var_ratio = 1.1)),
    "var_ratio_1'.*var_ratio_2"
  )
})

test_that("predict.svyplan_cluster errors on both cv and budget", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  nd <- data.frame(cv = 0.05, budget = 100000)
  expect_error(predict(x, nd), "cannot contain both")
})

test_that("predict.svyplan_cluster re-solves a several-indicators result", {
  targets <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  x <- n_cluster(targets, stage_cost = c(500, 50))
  g <- predict(x, data.frame(target_mult = c(1, 1.5)), solution = "continuous")
  expect_equal(g$.total_n[1], x$continuous$total_n, tolerance = 1e-10)
  looser <- transform(targets, cv = cv * 1.5)
  expect_equal(
    g$.total_n[2],
    n_cluster(looser, stage_cost = c(500, 50))$continuous$total_n,
    tolerance = 1e-10
  )
  expect_error(predict(x, data.frame(cv = 0.05)), "unknown parameter")
})

test_that("predict.svyplan_power varies n (solved for power)", {
  pw <- power_prop(p1 = 0.30, p2 = 0.35, n = 500, power = NULL)
  nd <- data.frame(n = seq(200, 800, 200))
  res <- predict(pw, nd)

  expect_equal(nrow(res), 4L)
  expect_true(all(c("n", ".power", ".effect") %in% names(res)))
  expect_true(all(diff(res$.power) > 0))
})

test_that("predict.svyplan_power varies power (solved for n)", {
  pw <- power_prop(p1 = 0.30, p2 = 0.35)
  nd <- data.frame(power = c(0.70, 0.80, 0.90))
  res <- predict(pw, nd)

  expect_true(all(diff(res$n) > 0))
})

test_that("predict.svyplan_power works for means", {
  pw <- power_mean(effect = 5, var = 100, n = 200, power = NULL)
  nd <- data.frame(n = c(100, 200, 400))
  res <- predict(pw, nd)

  expect_true(all(diff(res$power) > 0))
})

test_that("predict.svyplan_power errors for solved-for param in newdata", {
  pw <- power_prop(p1 = 0.30, p2 = 0.35)
  expect_error(predict(pw, data.frame(n = 500)), "unknown parameter")
})

test_that("predict.svyplan_prec varies n for proportions", {
  x <- prec_prop(p = 0.3, n = 400)
  nd <- data.frame(n = c(100, 400, 1600))
  res <- predict(x, nd)

  expect_equal(nrow(res), 3L)
  expect_true(all(c(".se", ".moe", ".cv") %in% names(res)))
  expect_true(all(diff(res$.se) < 0))
})

test_that("predict.svyplan_prec varies n for means", {
  x <- prec_mean(var = 100, n = 400, mean = 50)
  nd <- data.frame(n = c(100, 400, 1600))
  res <- predict(x, nd)

  expect_length(res$.se, 3L)
  expect_true(all(diff(res$.se) < 0))
})

test_that("single-row identity for prec_prop", {
  x <- prec_prop(p = 0.3, n = 400, deff = 1.5, resp_rate = 0.9)
  nd <- data.frame(p = 0.3, n = 400, deff = 1.5, resp_rate = 0.9)
  res <- predict(x, nd)

  expect_equal(res$.se, x$se, tolerance = 1e-8)
  expect_equal(res$.moe, x$moe, tolerance = 1e-8)
})

test_that("predict.svyplan_prec errors for cluster type", {
  x <- prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 1)
  expect_error(predict(x, data.frame(n = 100)), "not supported")
})

test_that("predict errors for non-data.frame newdata", {
  x <- n_prop(p = 0.3, moe = 0.05)
  expect_error(predict(x, list(deff = 1)), "must be a data frame")
})

test_that("predict errors for empty newdata", {
  x <- n_prop(p = 0.3, moe = 0.05)
  expect_error(predict(x, data.frame()), "at least one")
})

test_that("predict errors for unknown param names", {
  x <- n_prop(p = 0.3, moe = 0.05)
  expect_error(predict(x, data.frame(bogus = 1)), "unknown parameter")
})

test_that("predict errors for non-numeric columns", {
  x <- n_prop(p = 0.3, moe = 0.05)
  expect_error(
    predict(x, data.frame(deff = "high", stringsAsFactors = FALSE)),
    "non-numeric"
  )
})

test_that("predict produces NA + warning on row failure", {
  x <- n_prop(p = 0.3, moe = 0.05)
  nd <- data.frame(p = c(0.3, 0, 0.5))
  expect_warning(
    res <- predict(x, nd),
    "predict row 2 failed"
  )
  expect_true(is.na(res$.n[2]))
  expect_false(is.na(res$.n[1]))
  expect_false(is.na(res$.n[3]))
})

test_that("predict.svyplan_cluster supports fixed_cost in newdata", {
  x <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    fixed_cost = 5000,
    unit_relvar = 1
  )
  nd <- data.frame(fixed_cost = c(0, 5000, 10000))
  res <- predict(x, nd, solution = "continuous")
  expect_equal(nrow(res), 3L)
  expect_true("fixed_cost" %in% names(res))
  expect_true(res$.cost[3] > res$.cost[1])
  expect_equal(res$.stage_1[1], res$.stage_1[2], tolerance = 1e-8)
})

test_that("predict.svyplan_power errors for vector n object", {
  pw <- power_prop(p1 = 0.30, p2 = 0.35, ratio = 2)
  expect_error(
    predict(pw, data.frame(power = 0.90)),
    "does not support power objects with unequal-group n"
  )
})

test_that("predict.svyplan_power passes method through for power_prop", {
  pw <- power_prop(
    p1 = 0.15,
    p2 = 0.18,
    n = 2000,
    power = NULL,
    alternative = "one.sided",
    method = "arcsine"
  )
  nd <- data.frame(n = c(1000, 2000, 3000))
  res <- predict(pw, nd)
  expect_equal(nrow(res), 3L)
  expect_true(all(diff(res$power) > 0))
})

test_that("predict.svyplan_power supports varying alternative", {
  pw <- power_prop(p1 = 0.30, p2 = 0.35, n = 500, power = NULL)
  nd <- data.frame(
    alternative = c("two.sided", "one.sided"),
    stringsAsFactors = FALSE
  )
  res <- predict(pw, nd)
  expect_equal(nrow(res), 2L)
  expect_true(res$.power[2] > res$.power[1])
})

test_that("predict works for cluster-mode n_alloc objects", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(50000, 150000),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    take_2 = c(12, 12)
  )
  x <- n_alloc(fr, n = 1000)
  p <- predict(x, data.frame(n = c(1000, 1100)), solution = "continuous")
  expect_equal(nrow(p), 2L)
  expect_equal(p$.cv[1], x$continuous$cv, tolerance = 1e-10)
})

test_that("predict on a classic allocation keeps its domains", {
  fr <- data.frame(
    region = rep(c("N", "S"), each = 2),
    area = rep(c("u", "r"), 2),
    N = c(5000, 3000, 4000, 2000),
    sd = c(2, 3, 2.5, 4),
    mean = 10
  )
  x <- n_alloc(fr, cv = 0.02, domains = "region")
  p <- predict(x, data.frame(cv = c(0.02, 0.03)), solution = "continuous")
  expect_equal(p$.n[1], x$continuous$n, tolerance = 1e-10)
  expect_gt(p$.n[1], n_alloc(fr, cv = 0.02)$continuous$n)
})

test_that("predict keeps the beta interval's df", {
  x <- n_prop(0.02, moe = 0.01, method = "beta", df = 25)
  # deff = 1 is what the object already has, so the size must not move
  expect_equal(
    predict(x, data.frame(deff = 1), solution = "continuous")$.n,
    x$continuous$n
  )

  p <- prec_prop(p = 0.02, n = 900, deff = 2, method = "beta", df = 25)
  expect_equal(predict(p, data.frame(deff = 2))$.moe, p$moe)
})

test_that("df can be varied on a beta grid", {
  x <- n_prop(0.02, moe = 0.01, method = "beta", df = 25)
  g <- predict(x, data.frame(df = c(10, 25, 100)), solution = "continuous")

  expect_equal(g$.n[2], x$continuous$n)
  # fewer degrees of freedom widen the interval, so the size rises
  expect_true(all(diff(g$.n) < 0))
})

test_that("documented sizing parameters are accepted in compatible grids", {
  cases <- list(
    proportion = list(
      object = n_prop(p = 0.3, moe = 0.05),
      grids = list(
        p = data.frame(p = 0.35),
        moe = data.frame(moe = 0.04),
        rmoe = data.frame(rmoe = 0.15),
        cv = data.frame(cv = 0.1),
        alpha = data.frame(alpha = 0.1),
        N = data.frame(N = 5000),
        deff = data.frame(deff = 1.2),
        resp_rate = data.frame(resp_rate = 0.9),
        df = data.frame(df = 30),
        min_cases = data.frame(min_cases = 20)
      )
    ),
    mean = list(
      object = n_mean(var = 100, mean = 50, moe = 2),
      grids = list(
        var = data.frame(var = 120),
        mean = data.frame(mean = 45),
        moe = data.frame(moe = 1.8),
        rmoe = data.frame(rmoe = 0.04),
        cv = data.frame(cv = 0.04),
        alpha = data.frame(alpha = 0.1),
        N = data.frame(N = 5000),
        deff = data.frame(deff = 1.2),
        resp_rate = data.frame(resp_rate = 0.9),
        df = data.frame(df = 30)
      )
    ),
    ratio = list(
      object = n_ratio(
        r = 2,
        cv_num = 0.5,
        cv_den = 0.3,
        component_cor = 0.4,
        cv = 0.1
      ),
      grids = list(
        r = data.frame(r = 2.2),
        cv_num = data.frame(cv_num = 0.55),
        cv_den = data.frame(cv_den = 0.32),
        component_cor = data.frame(component_cor = 0.3),
        moe = data.frame(moe = 0.2),
        rmoe = data.frame(rmoe = 0.1),
        cv = data.frame(cv = 0.08),
        alpha = data.frame(alpha = 0.1),
        N = data.frame(N = 5000),
        deff = data.frame(deff = 1.2),
        resp_rate = data.frame(resp_rate = 0.9),
        df = data.frame(df = 30)
      )
    )
  )

  for (case in cases) {
    for (grid in case$grids) {
      expect_s3_class(predict(case$object, grid), "data.frame")
    }
    expect_error(
      predict(case$object, data.frame(undocumented = 1)),
      "unknown parameter"
    )
  }
})

test_that("documented precision parameters are accepted in compatible grids", {
  cases <- list(
    proportion = list(
      object = prec_prop(p = 0.3, n = 400),
      grids = list(
        p = data.frame(p = 0.35),
        n = data.frame(n = 500),
        alpha = data.frame(alpha = 0.1),
        N = data.frame(N = 5000),
        deff = data.frame(deff = 1.2),
        resp_rate = data.frame(resp_rate = 0.9),
        df = data.frame(df = 30)
      )
    ),
    mean = list(
      object = prec_mean(var = 100, n = 400, mean = 50),
      grids = list(
        var = data.frame(var = 120),
        n = data.frame(n = 500),
        mean = data.frame(mean = 45),
        alpha = data.frame(alpha = 0.1),
        N = data.frame(N = 5000),
        deff = data.frame(deff = 1.2),
        resp_rate = data.frame(resp_rate = 0.9),
        df = data.frame(df = 30)
      )
    ),
    ratio = list(
      object = prec_ratio(
        r = 2,
        n = 400,
        cv_num = 0.5,
        cv_den = 0.3,
        component_cor = 0.4
      ),
      grids = list(
        r = data.frame(r = 2.2),
        n = data.frame(n = 500),
        cv_num = data.frame(cv_num = 0.55),
        cv_den = data.frame(cv_den = 0.32),
        component_cor = data.frame(component_cor = 0.3),
        alpha = data.frame(alpha = 0.1),
        N = data.frame(N = 5000),
        deff = data.frame(deff = 1.2),
        resp_rate = data.frame(resp_rate = 0.9),
        df = data.frame(df = 30)
      )
    )
  )

  for (case in cases) {
    for (grid in case$grids) {
      expect_s3_class(predict(case$object, grid), "data.frame")
    }
    expect_error(
      predict(case$object, data.frame(undocumented = 1)),
      "unknown parameter"
    )
  }

  solved_p <- prec_prop(p = NULL, n = 400, cv = 0.1)
  expect_s3_class(predict(solved_p, data.frame(cv = 0.08)), "data.frame")
  solved_rmoe <- prec_prop(p = NULL, n = 400, rmoe = 0.3, method = "wilson")
  expect_s3_class(predict(solved_rmoe, data.frame(rmoe = 0.25)), "data.frame")
  solved_mu <- prec_mean(var = 100, n = 400, cv = 0.05)
  expect_s3_class(predict(solved_mu, data.frame(cv = 0.04)), "data.frame")
})

test_that("a failed last row reads NA and keeps the other rows", {
  x <- n_prop(p = 0.3, moe = 0.05)
  expect_warning(
    res <- predict(x, data.frame(p = c(0.3, 2)), solution = "continuous"),
    "row 2 failed"
  )
  expect_equal(nrow(res), 2L)
  expect_equal(res$.n[1], x$continuous$n, tolerance = 1e-10)
  expect_true(all(is.na(res[2, c(".n", ".se", ".moe", ".cv", ".rmoe")])))
  expect_identical(res$.solution, c("continuous", "continuous"))
})

test_that("failed first and last rows of a classic allocation grid read NA", {
  fr <- data.frame(
    stratum = 1:3,
    N = c(100, 200, 50),
    sd = c(1, 2, 3),
    unit_cost = c(1, 2, 3)
  )
  x <- n_alloc(fr, n = 60, min_n_stratum = 20)
  res <- suppressWarnings(predict(x, data.frame(n = c(30, 60, 400))))
  expect_equal(nrow(res), 3L)
  expect_equal(res$n, c(30, 60, 400))
  expect_true(is.na(res$.se[1]) && is.na(res$.se[3]))
  expect_false(is.na(res$.se[2]))

  x <- n_alloc(fr, budget = 100)
  res <- suppressWarnings(predict(x, data.frame(budget = c(100, 1e5))))
  expect_equal(nrow(res), 2L)
  expect_equal(res$.cost[1], 100, tolerance = 1e-8)
  expect_true(is.na(res$.cost[2]) && is.na(res$.se[2]))
})

test_that("a varied target is reported with its achieved value", {
  x <- n_prop(p = 0.3, cv = 0.05, min_cases = 400)
  res <- predict(
    x,
    data.frame(cv = c(0.03, 0.05, 0.08)),
    solution = "continuous"
  )
  expect_equal(res$cv, c(0.03, 0.05, 0.08))
  expect_equal(res$.cv[1], 0.03, tolerance = 1e-10)
  expect_equal(res$.cv[2:3], rep(res$.se[3] / 0.3, 2), tolerance = 1e-10)
  expect_lt(res$.cv[3], 0.045)

  fr <- data.frame(
    stratum = 1:3,
    N = c(100, 200, 50),
    sd = c(1, 2, 3),
    mean = 5
  )
  a <- n_alloc(fr, cv = 0.05, min_n_stratum = 20)
  res <- predict(a, data.frame(cv = c(0.05, 0.5)))
  expect_equal(res$cv, c(0.05, 0.5))
  expect_lt(res$.cv[2], 0.06)

  m <- predict(
    n_prop(p = 0.3, moe = 0.05),
    data.frame(moe = 0.04),
    solution = "continuous"
  )
  expect_equal(m$.moe, 0.04, tolerance = 1e-10)
  pw <- predict(
    power_prop(p1 = 0.3, p2 = 0.4, power = 0.8),
    data.frame(power = 0.9),
    solution = "continuous"
  )
  expect_equal(pw$.power, 0.9, tolerance = 1e-6)
})

test_that("a swept input is not repeated as a result column", {
  pw <- power_prop(p1 = 0.30, p2 = 0.35, n = 500, power = NULL)
  res <- predict(pw, data.frame(n = c(100, 200)))
  expect_named(res, c("n", ".power", ".effect"))
  cl <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    stage_n = c(NA, 10),
    unit_relvar = 1
  )
  res <- predict(cl, data.frame(take_2 = c(5, 10)))
  expect_equal(sum(names(res) == "take_2"), 1L)
  expect_false(any(grepl("_achieved$", names(res))))
})

## Every result type reproduces its fit through predict()

test_that("predict() at a fit's own values returns the fit, rates included", {
  e <- list(resp_rate = 0.9, eligibility_rate = 0.7)
  strata <- data.frame(
    stratum = c("a", "b"),
    N = c(1000, 2000),
    p = c(0.2, 0.4)
  )
  fits <- list(
    do.call(n_prop, c(list(p = 0.3, moe = 0.03, N = 5000), e)),
    do.call(
      n_prop,
      c(list(p = 0.3, moe = 0.03, N = 5000, eligible_per_unit = 1.5), e)
    ),
    do.call(n_mean, c(list(var = 100, moe = 1, N = 5000), e)),
    do.call(
      n_ratio,
      c(
        list(
          r = 0.5,
          cv_num = 0.3,
          cv_den = 0.2,
          component_cor = 0.5,
          cv = 0.05,
          N = 5000
        ),
        e
      )
    ),
    do.call(n_change, c(list(p = c(0.3, 0.35), moe = 0.03, N = 5000), e)),
    do.call(n_pooled, c(list(p = 0.3, moe = 0.02, occasions = 3, N = 5000), e)),
    do.call(n_alloc, c(list(strata, cv = 0.05), e)),
    do.call(n_alloc, c(list(strata, n = 500), e)),
    do.call(power_prop, c(list(p1 = 0.3, p2 = 0.35, N = 5000), e)),
    do.call(power_mean, c(list(var = 100, effect = 2, N = 5000), e)),
    do.call(
      power_did,
      c(
        list(
          treat = c(0.3, 0.4),
          control = c(0.3, 0.32),
          outcome = "prop",
          N = 6000,
          overlap = 0.5,
          overlap_cor = 0.4
        ),
        e
      )
    ),
    do.call(prec_prop, c(list(p = 0.3, n = 800, N = 5000), e)),
    do.call(prec_mean, c(list(var = 100, n = 800, N = 5000), e)),
    do.call(
      prec_ratio,
      c(
        list(
          r = 0.5,
          cv_num = 0.3,
          cv_den = 0.2,
          component_cor = 0.5,
          n = 800,
          N = 5000
        ),
        e
      )
    ),
    do.call(
      prec_change,
      c(
        list(
          p = c(0.3, 0.35),
          n = 800,
          N = 5000,
          overlap = 0.5,
          overlap_cor = 0.6
        ),
        e
      )
    ),
    do.call(
      prec_pooled,
      c(
        list(
          var = 100,
          mean = 20,
          n = 500,
          occasions = 4,
          overlap = 0.75,
          cor_decay = 0.8
        ),
        e
      )
    ),
    do.call(prec_alloc, c(list(strata, n = c(300, 500)), e)),
    do.call(
      n_mean,
      c(list(var = 100, moe = 1, N = 5000, eligible_per_unit = 2.6), e)
    ),
    do.call(
      prec_mean,
      c(list(var = 100, n = 800, N = 5000, eligible_per_unit = 2.6), e)
    ),
    do.call(
      power_prop,
      c(list(p1 = 0.3, p2 = 0.35, N = 5000, eligible_per_unit = 2.6), e)
    ),
    do.call(
      power_mean,
      c(list(var = 100, effect = 2, N = 5000, eligible_per_unit = 2.6), e)
    ),
    do.call(
      power_did,
      c(
        list(
          treat = c(0.3, 0.4),
          control = c(0.3, 0.32),
          outcome = "prop",
          N = 6000,
          overlap = 0.5,
          overlap_cor = 0.4,
          eligible_per_unit = 2.6
        ),
        e
      )
    )
  )
  for (x in fits) {
    label <- paste(class(x)[1L], x$type)
    if (inherits(x, "svyplan_prec")) {
      res <- predict(x, data.frame(alpha = 0.05))
      expect_equal(res$.se, x$se, info = label)
    } else if (identical(x$type, "change")) {
      res <- predict(x, data.frame(alpha = 0.05), solution = "continuous")
      expect_equal(
        c(res$.n1, res$.n2),
        rep_len(x$continuous$n, 2L),
        info = label
      )
    } else if (inherits(x, c("svyplan_n", "svyplan_power"))) {
      res <- predict(x, data.frame(alpha = 0.05), solution = "continuous")
      expect_equal(res$.n, x$continuous$n, info = label)
      expect_equal(
        res$.cv %||% res$.power,
        x$continuous$cv %||% x$continuous$power,
        info = label
      )
    } else if (inherits(x, "svyplan_alloc")) {
      res <- predict(x, data.frame(alpha = 0.05), solution = "continuous")
      expect_equal(res$.n, x$continuous$n, info = label)
      expect_equal(res$.cv, x$continuous$cv, info = label)
    } else {
      res <- predict(x, data.frame(alpha = 0.05))
      expect_equal(res$n, x$n, info = label)
      expect_equal(res$cv, x$cv, info = label)
    }
  }

  for (epu in c(1, 1.5)) {
    cl <- do.call(
      n_cluster,
      c(
        list(
          stage_cost = c(500, 50),
          icc = 0.05,
          cv = 0.05,
          eligible_per_unit = epu,
          unit_relvar = 1
        ),
        e
      )
    )
    res <- predict(cl, data.frame(icc = 0.05), solution = "continuous")
    expect_equal(c(res$.stage_1, res$.stage_2), unname(cl$continuous$n))
    expect_equal(res$.total_n, cl$continuous$total_n)
  }
})

test_that("predict() on a budget allocation keeps its eligibility rate", {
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
  fit <- n_alloc_joint(
    frame,
    measures = measures,
    targets = targets,
    objective = "income",
    budget = 1000,
    eligibility_rate = 0.7
  )
  res <- predict(fit, data.frame(budget = 1000))
  expect_equal(
    res$.objective_value,
    as.numeric(fit$objective_value),
    tolerance = 1e-5
  )
  cont <- predict(fit, data.frame(budget = 1000), solution = "continuous")
  expect_equal(cont$.cv, fit$continuous$objective$.cv)
})

## Precision of a change, a pooled estimate and an allocation

test_that("predict() varies the sizes of a change by occasion", {
  ch <- prec_change(
    var = 100,
    change = 5,
    n = c(1200, 800),
    overlap = 0.5,
    overlap_cor = 0.6
  )
  res <- predict(ch, data.frame(n2 = c(700, 900)))
  expect_equal(
    res$.se,
    vapply(
      c(700, 900),
      function(n2) {
        prec_change(
          var = 100,
          change = 5,
          n = c(1200, n2),
          overlap = 0.5,
          overlap_cor = 0.6
        )$se
      },
      numeric(1)
    )
  )
  res <- predict(ch, data.frame(n1 = 1000))
  expect_equal(
    res$.se,
    prec_change(
      var = 100,
      change = 5,
      n = c(1000, 800),
      overlap = 0.5,
      overlap_cor = 0.6
    )$se
  )
  res <- predict(ch, data.frame(n = c(900, 1100)))
  expect_equal(
    res$.se[2L],
    prec_change(
      var = 100,
      change = 5,
      n = 1100,
      overlap = 0.5,
      overlap_cor = 0.6
    )$se
  )
  expect_error(
    predict(ch, data.frame(n = 900, n1 = 900)),
    "'n' together with 'n1' or 'n2'"
  )
})

test_that("predict() varies a pooled precision within its lag profile", {
  flat <- prec_pooled(
    p = 0.3,
    n = 500,
    occasions = 4,
    overlap = 0.5,
    overlap_cor = 0.6
  )
  res <- predict(flat, data.frame(occasions = c(3, 5), overlap = c(0.5, 0.8)))
  expect_equal(
    res$.se[2L],
    prec_pooled(
      p = 0.3,
      n = 500,
      occasions = 5,
      overlap = 0.8,
      overlap_cor = 0.6
    )$se
  )
  decay <- prec_pooled(
    var = 100,
    mean = 20,
    n = 500,
    occasions = 4,
    overlap = 0.75,
    cor_decay = 0.8
  )
  res <- predict(decay, data.frame(cor_decay = 0.6))
  expect_equal(
    res$.se,
    prec_pooled(
      var = 100,
      mean = 20,
      n = 500,
      occasions = 4,
      overlap = 0.75,
      cor_decay = 0.6
    )$se
  )
  ## A decay fit extends its decay to another number of occasions.
  expect_equal(
    predict(decay, data.frame(occasions = 3))$.se,
    prec_pooled(
      var = 100,
      mean = 20,
      n = 500,
      occasions = 3,
      overlap = 0.75,
      cor_decay = 0.8
    )$se
  )
  expect_error(
    predict(flat, data.frame(overlap_cor = 0.5, cor_decay = 0.8)),
    "both 'overlap_cor' and 'cor_decay'"
  )
})

test_that("predict() rescales an allocation or compares candidate ones", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(3000, 5000, 2000),
    p = c(0.2, 0.4, 0.3),
    region = c("N", "N", "S")
  )
  fixed <- prec_alloc(frame, n = c(300, 500, 200), domains = "region")
  res <- predict(fixed, data.frame(n = c(750, 1000)))
  scaled <- prec_alloc(frame, n = c(300, 500, 200) * 0.75, domains = "region")
  expect_equal(res$.cv[1L], scaled$cv)
  expect_equal(res$.cv[2L], fixed$cv)
  expect_equal(res$.max_domain_cv[1L], max(scaled$domains$.cv))
  cand <- data.frame(n = I(list(c(300, 500, 200), c(250, 250, 250))))
  res <- predict(fixed, cand)
  expect_equal(res$.total_n, c(1000, 750))
  expect_equal(
    res$.cv[2L],
    prec_alloc(frame, n = c(250, 250, 250), domains = "region")$cv
  )
  bad <- data.frame(alpha = 0.05)
  bad$n <- list(c(1, 2))
  expect_error(predict(fixed, bad), "must give 3 stratum sizes")
  expect_equal(
    predict(fixed, data.frame(eligible_per_unit = 2))$.se,
    prec_alloc(
      frame,
      n = c(300, 500, 200),
      domains = "region",
      eligible_per_unit = 2
    )$se
  )
})

test_that("predict() on a joint allocation precision reports its constraints", {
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
  fit <- n_alloc_joint(
    frame,
    measures = measures,
    targets = targets,
    eligible_per_unit = 1.5
  )
  fixed <- prec_alloc_joint(fit, n = fit$detail$.n)
  res <- predict(fixed, data.frame(deff = c(1, 1.5)))
  expect_equal(res$.max_ratio[1L], max(fixed$detail$.ratio))
  again <- prec_alloc_joint(fit, n = fit$detail$.n, deff = 1.5)
  expect_equal(res$.max_ratio[2L], max(again$detail$.ratio))
  expect_identical(
    res$.feasible,
    c(all(fixed$detail$.pass), all(again$detail$.pass))
  )
  expect_equal(res$.n_fail[2L], sum(!again$detail$.pass))
  expect_null(res$objective_value)
  res <- predict(fixed, data.frame(eligible_per_unit = 1))
  expect_equal(
    res$.max_ratio,
    max(
      prec_alloc_joint(
        frame,
        n = fit$detail$.n,
        measures = measures,
        targets = targets
      )$detail$.ratio
    )
  )
})

## cor_decay varies over a shaped overlap profile

test_that("predict() varies cor_decay on a rotation profile", {
  ov <- design_overlap("4-8-4")
  x <- n_pooled(
    var = 1,
    moe = 0.1,
    occasions = 13,
    overlap = ov,
    cor_decay = 0.8
  )
  res <- predict(
    x,
    data.frame(cor_decay = c(0.6, 0.8)),
    solution = "continuous"
  )
  expect_equal(
    res$.n[1L],
    n_pooled(
      var = 1,
      moe = 0.1,
      occasions = 13,
      overlap = ov,
      cor_decay = 0.6
    )$continuous$n
  )
  expect_equal(res$.n[2L], x$continuous$n)
  y <- prec_pooled(
    var = 1,
    n = 100,
    occasions = 13,
    overlap = ov,
    cor_decay = 0.8
  )
  expect_equal(
    predict(y, data.frame(cor_decay = 0.6))$.se,
    prec_pooled(
      var = 1,
      n = 100,
      occasions = 13,
      overlap = ov,
      cor_decay = 0.6
    )$se
  )
  # a constant correlation can be replaced by a decay
  z <- n_pooled(
    var = 1,
    moe = 0.1,
    occasions = 13,
    overlap = ov,
    overlap_cor = 0.5
  )
  expect_equal(predict(z, data.frame(cor_decay = 0.6))$n, res$n[1L])
  # the shaped overlap itself stays fixed
  expect_error(predict(y, data.frame(overlap = 0.5)), "overlap")
})

test_that("a joint assessment grid is feasible only within its budget", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(30, 40, 50),
    unit_cost = c(1, 1, 2)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("a", "b"), each = 3),
    mean = 1,
    sd = c(1, 2, 4, 4, 2, 1)
  )
  fit <- n_alloc_joint(frame, measures, objective = "a", budget = 50)
  out <- predict(
    prec_alloc_joint(fit),
    data.frame(
      n = I(list(c(10, 10, 10), c(20, 20, 20), c(10, 10, 15)))
    )
  )
  expect_identical(out$.cost, c(40, 80, 50))
  expect_identical(out$.within_budget, c(TRUE, FALSE, TRUE))
  expect_identical(out$.feasible, c(TRUE, FALSE, TRUE))
  expect_output(
    print(prec_alloc_joint(fit, n = c(20, 20, 20))),
    "budget +50 \\(exceeded by 30\\)"
  )
  goal <- n_alloc_joint(
    frame,
    measures,
    targets = data.frame(name = "a", cv = 0.3)
  )
  none <- predict(prec_alloc_joint(goal), data.frame(alpha = c(0.05, 0.1)))
  expect_identical(none$.within_budget, c(NA, NA))
  expect_identical(none$.feasible, c(TRUE, TRUE))
})

test_that("a negative sd fails its row in the mean grids", {
  for (fit in list(n_mean(sd = 4, moe = 1), prec_mean(sd = 4, n = 100))) {
    expect_warning(
      out <- predict(fit, data.frame(sd = c(-4, 4))),
      "'sd' must contain positive finite values"
    )
    computed <- setdiff(names(out), c("sd", ".solution"))
    expect_true(all(is.na(out[1, computed])))
    expect_false(is.na((out$.se %||% out$se)[2]))
  }
})


## A flat overlap or correlation varied on a pooled size

## predict() on an n_pooled() fit refused overlap and overlap_cor, which
## predict() on a pooled precision accepts. Oracle (rung 1): each row is the
## refit with that argument.
test_that("predict() varies a flat overlap and correlation of an n_pooled() fit", {
  fit <- n_pooled(
    var = 100,
    occasions = 3,
    overlap = 0.5,
    overlap_cor = 0.6,
    moe = 2
  )
  refit <- function(overlap = 0.5, overlap_cor = 0.6, occasions = 3) {
    n_pooled(
      var = 100,
      occasions = occasions,
      overlap = overlap,
      overlap_cor = overlap_cor,
      moe = 2
    )$continuous$n
  }
  g <- predict(
    fit,
    data.frame(overlap = c(0.25, 0.75)),
    solution = "continuous"
  )
  expect_equal(g$.n, c(refit(overlap = 0.25), refit(overlap = 0.75)))
  g <- predict(
    fit,
    data.frame(overlap_cor = c(0.2, 0.9)),
    solution = "continuous"
  )
  expect_equal(g$.n, c(refit(overlap_cor = 0.2), refit(overlap_cor = 0.9)))
  g <- predict(
    fit,
    expand.grid(overlap = c(0.3, 0.8), occasions = c(2, 4)),
    solution = "continuous"
  )
  expect_equal(
    g$.n,
    mapply(
      function(o, k) refit(overlap = o, occasions = k),
      g$overlap,
      g$occasions
    )
  )
  rotated <- n_pooled(
    var = 100,
    occasions = 2,
    overlap = design_overlap("2-2-2", max_lag = 1),
    overlap_cor = 0.6,
    moe = 2
  )
  g <- predict(
    rotated,
    data.frame(overlap = c(0.25, 0.75)),
    solution = "continuous"
  )
  expect_equal(
    g$.n,
    c(refit(0.25, occasions = 2), refit(0.75, occasions = 2))
  )
  shaped <- n_pooled(
    var = 100,
    occasions = 3,
    overlap = c(0.5, 0.3),
    overlap_cor = 0.6,
    moe = 2
  )
  expect_error(
    predict(shaped, data.frame(overlap = 0.4)),
    "unknown parameter"
  )
})
