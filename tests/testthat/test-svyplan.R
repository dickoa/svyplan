test_that("svyplan constructor creates valid object", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  expect_s3_class(plan, "svyplan_profile")
  expect_equal(plan$defaults$deff, 1.5)
  expect_equal(plan$defaults$resp_rate, 0.9)
})

test_that("svyplan empty constructor", {
  plan <- svyplan()
  expect_s3_class(plan, "svyplan_profile")
  expect_length(plan$defaults, 0L)
})

test_that("svyplan with all core params", {
  plan <- svyplan(alpha = 0.10, N = 50000, deff = 1.8, resp_rate = 0.85)
  expect_equal(plan$defaults$alpha, 0.10)
  expect_equal(plan$defaults$N, 50000)
  expect_equal(plan$defaults$deff, 1.8)
  expect_equal(plan$defaults$resp_rate, 0.85)
})

test_that("svyplan with cluster context", {
  plan <- svyplan(
    stage_cost = c(500, 50),
    icc = 0.05,
    resp_rate = c(0.85, 1),
    unit_relvar = 1
  )
  expect_equal(plan$defaults$stage_cost, c(500, 50))
  expect_equal(plan$defaults$icc, 0.05)
  expect_equal(plan$defaults$resp_rate, c(0.85, 1))
})

test_that("svyplan with extended defaults", {
  plan <- svyplan(alternative = "one.sided", overlap = 0.5, overlap_cor = 0.6)
  expect_equal(plan$defaults$alternative, "one.sided")
  expect_equal(plan$defaults$overlap, 0.5)
  expect_equal(plan$defaults$overlap_cor, 0.6)
})

test_that("an ambiguous method parameter is an error in svyplan", {
  expect_error(svyplan(method = "arcsine"), "unknown default")
})

test_that("svyplan accepts prop_method default", {
  plan <- svyplan(prop_method = "wilson")
  expect_equal(plan$defaults$prop_method, "wilson")
})

test_that("svyplan validates core typed params", {
  expect_error(svyplan(alpha = 2), "alpha")
  expect_error(svyplan(alpha = 0), "alpha")
  expect_error(svyplan(deff = -1), "deff")
  expect_error(svyplan(resp_rate = 0), "resp_rate")
  expect_error(svyplan(resp_rate = 1.5), "resp_rate")
  expect_error(svyplan(N = 0), "'N' must be greater than 1")
  expect_error(svyplan(N = NA_real_), "'N' must be greater than 1")
  expect_error(
    svyplan(stage_cost = 10),
    "'stage_cost' must be a numeric vector"
  )
})

test_that("svyplan validates every supported default", {
  bad <- list(
    icc = 2,
    unit_relvar = -1,
    var_ratio = 0,
    fixed_cost = -10,
    unit_cost = -2,
    alternative = "sideways",
    ratio = 0,
    overlap = 2,
    overlap_cor = -1,
    alloc = "mystery",
    min_n_stratum = 0,
    alloc_q = 3
  )

  for (nm in names(bad)) {
    args <- setNames(list(bad[[nm]]), nm)
    expect_error(do.call(svyplan, args), nm, fixed = TRUE)
  }
})

test_that("svyplan accepts valid extended defaults", {
  plan <- svyplan(
    stage_cost = c(cost_1 = 500, cost_2 = 50),
    icc = c(icc_1 = 0.05),
    unit_relvar = 1.2,
    var_ratio = c(var_ratio_1 = 1),
    fixed_cost = 5000,
    unit_cost = c(1, 1.5),
    alternative = "one.sided",
    ratio = 1.5,
    overlap = 0.2,
    overlap_cor = 0.4,
    alloc = "power",
    min_n_stratum = 20,
    alloc_q = 0.5
  )

  expect_s3_class(plan, "svyplan_profile")
  expect_equal(plan$defaults$icc, c(icc_1 = 0.05))
  expect_equal(plan$defaults$alloc, "power")
})

test_that("svyplan validates related cluster defaults together", {
  expect_error(
    svyplan(stage_cost = c(500, 100, 50), icc = 0.05, unit_relvar = 1),
    "'icc' must have length 2"
  )
  expect_error(
    svyplan(
      stage_cost = c(500, 50),
      icc = 0.05,
      var_ratio = c(1, 2),
      unit_relvar = 1
    ),
    "'var_ratio' must have length 1"
  )
})

test_that("unknown defaults are an error in svyplan", {
  expect_error(svyplan(p = 0.3), "unknown default")
  expect_error(svyplan(var = 100), "unknown default")
  expect_error(svyplan(n = 400), "unknown default")
  expect_error(svyplan(effect = 5), "unknown default")
})

test_that("unnamed arguments are an error in svyplan", {
  expect_error(svyplan(0.05), "all arguments.*must be named")
})

test_that("duplicate names are an error in svyplan", {
  expect_error(do.call(svyplan, list(deff = 1, deff = 2)), "unique")
})

test_that("print.svyplan produces output", {
  plan <- svyplan(deff = 1.5, N = 10000)
  out <- capture.output(print(plan))
  expect_identical(
    out,
    c("Planning profile (2 defaults)", "  deff  1.5", "  N     10000")
  )
})

test_that("print.svyplan empty plan", {
  plan <- svyplan()
  out <- capture.output(print(plan))
  expect_identical(out, "Planning profile (empty)")
})

test_that("print.svyplan formats vector values", {
  plan <- svyplan(stage_cost = c(500, 50))
  out <- capture.output(print(plan))
  expect_identical(out[2L], "  stage_cost  500, 50")
})

test_that("update.svyplan modifies parameters", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  plan2 <- update(plan, deff = 2.0)
  expect_equal(plan2$defaults$deff, 2.0)
  expect_equal(plan2$defaults$resp_rate, 0.9)
})

test_that("update.svyplan adds new parameters", {
  plan <- svyplan(deff = 1.5)
  plan2 <- update(plan, alpha = 0.10)
  expect_equal(plan2$defaults$deff, 1.5)
  expect_equal(plan2$defaults$alpha, 0.10)
})

test_that("update.svyplan validates modified params", {
  plan <- svyplan()
  expect_error(update(plan, alpha = 5), "alpha")
  expect_error(update(plan, alloc = "mystery"), "alloc")
})

test_that("n_prop uses plan defaults", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9, N = 10000)
  res <- n_prop(p = 0.3, moe = 0.05, plan = plan)
  ref <- n_prop(p = 0.3, moe = 0.05, deff = 1.5, resp_rate = 0.9, N = 10000)
  expect_equal(res$continuous$n, ref$continuous$n)
  expect_equal(res$params$deff, 1.5)
  expect_equal(res$params$resp_rate, 0.9)
  expect_equal(res$params$N, 10000)
})

test_that("n_prop explicit override takes precedence over plan", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res <- n_prop(p = 0.3, moe = 0.05, plan = plan, deff = 2.0)
  ref <- n_prop(p = 0.3, moe = 0.05, deff = 2.0, resp_rate = 0.9)
  expect_equal(res$continuous$n, ref$continuous$n)
  expect_equal(res$params$deff, 2.0)
})

test_that("n_prop without plan is unchanged", {
  res <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(res$params$deff, 1)
  expect_equal(res$params$resp_rate, 1)
  expect_equal(res$params$N, Inf)
})

test_that("n_prop ignores irrelevant plan defaults", {
  plan <- svyplan(
    deff = 1.5,
    stage_cost = c(500, 50),
    icc = 0.05,
    unit_relvar = 1
  )
  res <- n_prop(p = 0.3, moe = 0.05, plan = plan)
  ref <- n_prop(p = 0.3, moe = 0.05, deff = 1.5)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("n_mean uses plan defaults", {
  plan <- svyplan(deff = 1.8, N = 50000)
  res <- n_mean(var = 100, moe = 2, plan = plan)
  ref <- n_mean(var = 100, moe = 2, deff = 1.8, N = 50000)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("n_mean explicit override takes precedence over plan", {
  plan <- svyplan(deff = 1.8)
  res <- n_mean(var = 100, moe = 2, plan = plan, deff = 1.0)
  ref <- n_mean(var = 100, moe = 2, deff = 1.0)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("prec_prop uses plan defaults", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res <- prec_prop(p = 0.3, n = 400, plan = plan)
  ref <- prec_prop(p = 0.3, n = 400, deff = 1.5, resp_rate = 0.9)
  expect_equal(res$se, ref$se)
  expect_equal(res$moe, ref$moe)
})

test_that("prec_mean uses plan defaults", {
  plan <- svyplan(deff = 1.5, N = 5000)
  res <- prec_mean(var = 100, n = 400, mean = 50, plan = plan)
  ref <- prec_mean(var = 100, n = 400, mean = 50, deff = 1.5, N = 5000)
  expect_equal(res$se, ref$se)
  expect_equal(res$cv, ref$cv)
})

test_that("power_prop uses plan defaults", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res <- power_prop(p1 = 0.30, p2 = 0.35, plan = plan)
  ref <- power_prop(p1 = 0.30, p2 = 0.35, deff = 1.5, resp_rate = 0.9)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("power_prop explicit alpha takes precedence over plan", {
  plan <- svyplan(alpha = 0.10)
  res <- power_prop(p1 = 0.30, p2 = 0.35, plan = plan, alpha = 0.05)
  ref <- power_prop(p1 = 0.30, p2 = 0.35, alpha = 0.05)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("power_mean uses plan defaults", {
  plan <- svyplan(deff = 1.5, alpha = 0.10)
  res <- power_mean(effect = 5, var = 100, plan = plan)
  ref <- power_mean(effect = 5, var = 100, deff = 1.5, alpha = 0.10)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("power_did uses plan defaults", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res <- power_did(
    treat = c(50, 55),
    control = c(50, 52),
    outcome = "mean",
    var = 100,
    effect = 3,
    plan = plan
  )
  ref <- power_did(
    treat = c(50, 55),
    control = c(50, 52),
    outcome = "mean",
    var = 100,
    effect = 3,
    deff = 1.5,
    resp_rate = 0.9
  )
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("n_cluster uses plan for stage_cost/icc", {
  plan <- svyplan(
    stage_cost = c(500, 50),
    icc = 0.05,
    resp_rate = c(0.85, 1),
    unit_relvar = 1
  )
  res <- n_cluster(cv = 0.05, plan = plan)
  ref <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    resp_rate = c(0.85, 1),
    unit_relvar = 1
  )
  expect_equal(res$continuous$n, ref$continuous$n)
  expect_equal(res$continuous$cv, ref$continuous$cv)
})

test_that("n_cluster with budget from plan", {
  plan <- svyplan(stage_cost = c(500, 50), icc = 0.05, unit_relvar = 1)
  res <- n_cluster(budget = 100000, plan = plan)
  ref <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 100000,
    unit_relvar = 1
  )
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("n_cluster explicit stage_cost overrides plan", {
  plan <- svyplan(stage_cost = c(500, 50), icc = 0.05, unit_relvar = 1)
  res <- n_cluster(stage_cost = c(800, 80), cv = 0.05, plan = plan)
  ref <- n_cluster(
    stage_cost = c(800, 80),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("n_cluster requires stage_cost and icc", {
  expect_error(n_cluster(cv = 0.05), "'stage_cost' is required")
  expect_error(
    n_cluster(stage_cost = c(500, 50), cv = 0.05),
    "'icc' is required"
  )
})

test_that("prec_cluster uses plan defaults", {
  plan <- svyplan(
    stage_cost = c(500, 50),
    icc = 0.05,
    resp_rate = c(0.9, 1),
    unit_relvar = 1
  )
  res <- prec_cluster(n = c(50, 12), plan = plan)
  ref <- prec_cluster(
    n = c(50, 12),
    icc = 0.05,
    resp_rate = c(0.9, 1),
    unit_relvar = 1
  )
  expect_equal(res$cv, ref$cv)
})

test_that("prec_cluster requires icc", {
  expect_error(prec_cluster(n = c(50, 12)), "'icc' is required")
})

test_that("n_cluster( ) uses plan for stage_cost", {
  targets <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  plan <- svyplan(stage_cost = c(500, 50))
  res <- suppressMessages(n_cluster(targets, plan = plan))
  ref <- suppressMessages(n_cluster(targets, stage_cost = c(500, 50)))
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("n_multi uses plan prop_method in simple mode", {
  plan <- svyplan(prop_method = "wilson")
  res <- n_multi(data.frame(p = 0.05, moe = 0.02), plan = plan)
  ref <- n_multi(data.frame(p = 0.05, moe = 0.02), prop_method = "wilson")
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("prec_multi uses plan prop_method in simple mode", {
  plan <- svyplan(prop_method = "wilson")
  res <- prec_multi(data.frame(p = 0.05, n = 400), plan = plan)
  ref <- prec_multi(data.frame(p = 0.05, n = 400), prop_method = "wilson")
  expect_equal(res$detail$.moe[1], ref$detail$.moe[1], tolerance = 1e-6)
})

test_that("n_alloc uses plan defaults", {
  frame <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res <- n_alloc(frame, n = 600, plan = plan)
  ref <- n_alloc(frame, n = 600, deff = 1.5, resp_rate = 0.9)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("prec_alloc uses plan defaults", {
  frame <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  plan <- svyplan(deff = 1.5, alpha = 0.10)
  res <- prec_alloc(frame, n = c(200, 200, 200), plan = plan)
  ref <- prec_alloc(frame, n = c(200, 200, 200), deff = 1.5, alpha = 0.10)
  expect_equal(res$se, ref$se)
  expect_equal(res$cv, ref$cv)
})

test_that("plan = NULL gives identical results to no plan", {
  res1 <- n_prop(p = 0.3, moe = 0.05, plan = NULL)
  res2 <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(res1$continuous$n, res2$continuous$n)
})

test_that("empty plan is no-op", {
  plan <- svyplan()
  res <- n_prop(p = 0.3, moe = 0.05, plan = plan)
  ref <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("invalid plan argument errors", {
  expect_error(
    n_prop(p = 0.3, moe = 0.05, plan = list(deff = 1.5)),
    "'plan' must be a svyplan object"
  )
})

test_that("plan with explicit default value (deff=1) -- explicit takes precedence", {
  plan <- svyplan(deff = 1.8)
  res <- n_prop(p = 0.3, moe = 0.05, plan = plan, deff = 1)
  ref <- n_prop(p = 0.3, moe = 0.05, deff = 1)
  expect_equal(res$continuous$n, ref$continuous$n)
  expect_equal(res$params$deff, 1)
})

test_that("pipe: plan |> n_prop", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res <- plan |> n_prop(0.3, moe = 0.05)
  ref <- n_prop(p = 0.3, moe = 0.05, deff = 1.5, resp_rate = 0.9)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("pipe: plan |> n_mean", {
  plan <- svyplan(deff = 1.8, N = 50000)
  res <- plan |> n_mean(100, moe = 2)
  ref <- n_mean(var = 100, moe = 2, deff = 1.8, N = 50000)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("pipe: plan |> prec_prop", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res <- plan |> prec_prop(0.3, n = 400)
  ref <- prec_prop(p = 0.3, n = 400, deff = 1.5, resp_rate = 0.9)
  expect_equal(res$se, ref$se)
})

test_that("pipe: plan |> prec_mean", {
  plan <- svyplan(deff = 1.5)
  res <- plan |> prec_mean(100, n = 400, mean = 50)
  ref <- prec_mean(var = 100, n = 400, mean = 50, deff = 1.5)
  expect_equal(res$cv, ref$cv)
})

test_that("pipe: plan |> power_prop", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res <- plan |> power_prop(0.30, p2 = 0.35)
  ref <- power_prop(p1 = 0.30, p2 = 0.35, deff = 1.5, resp_rate = 0.9)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("pipe: plan |> power_mean", {
  plan <- svyplan(deff = 1.5)
  res <- plan |> power_mean(100, effect = 5)
  ref <- power_mean(effect = 5, var = 100, deff = 1.5)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("pipe: plan |> power_did", {
  plan <- svyplan(deff = 1.5)
  res <- plan |>
    power_did(
      c(50, 55),
      control = c(50, 52),
      outcome = "mean",
      var = 100,
      effect = 3
    )
  ref <- power_did(
    treat = c(50, 55),
    control = c(50, 52),
    outcome = "mean",
    var = 100,
    effect = 3,
    deff = 1.5
  )
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("pipe: plan |> n_cluster (stage_cost/icc from plan)", {
  plan <- svyplan(
    stage_cost = c(500, 50),
    icc = 0.05,
    resp_rate = c(0.85, 1),
    unit_relvar = 1
  )
  res <- plan |> n_cluster(cv = 0.05)
  ref <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    resp_rate = c(0.85, 1),
    unit_relvar = 1
  )
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("pipe: plan |> prec_cluster", {
  plan <- svyplan(stage_cost = c(500, 50), icc = 0.05, unit_relvar = 1)
  res <- plan |> prec_cluster(c(50, 12))
  ref <- prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 1)
  expect_equal(res$cv, ref$cv)
})

test_that("pipe: plan |> n_cluster( )", {
  targets <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  plan <- svyplan(stage_cost = c(500, 50))
  res <- suppressMessages(plan |> n_cluster(targets))
  ref <- suppressMessages(n_cluster(targets, stage_cost = c(500, 50)))
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("pipe: plan |> n_alloc", {
  frame <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res <- plan |> n_alloc(frame, n = 600)
  ref <- n_alloc(frame, n = 600, deff = 1.5, resp_rate = 0.9)
  expect_equal(res$continuous$n, ref$continuous$n)
})

test_that("pipe: plan |> prec_alloc", {
  frame <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  plan <- svyplan(deff = 1.5, alpha = 0.10)
  res <- plan |> prec_alloc(frame, n = c(200, 200, 200))
  ref <- prec_alloc(frame, n = c(200, 200, 200), deff = 1.5, alpha = 0.10)
  expect_equal(res$se, ref$se)
})

test_that("pipe result equals plan= result for n_prop", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9, N = 10000)
  res_pipe <- plan |> n_prop(0.3, moe = 0.05)
  res_plan <- n_prop(p = 0.3, moe = 0.05, plan = plan)
  expect_equal(res_pipe$continuous$n, res_plan$continuous$n)
})

test_that("pipe result equals plan= result for n_cluster", {
  plan <- svyplan(
    stage_cost = c(500, 50),
    icc = 0.05,
    resp_rate = 0.85,
    unit_relvar = 1
  )
  res_pipe <- plan |> n_cluster(cv = 0.05)
  res_plan <- n_cluster(cv = 0.05, plan = plan)
  expect_equal(res_pipe$continuous$n, res_plan$continuous$n)
})

test_that("named pipe: plan |> n_prop(p = ...) matches all styles", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res_named_plan <- n_prop(p = 0.3, moe = 0.05, plan = plan)
  res_pos_pipe <- plan |> n_prop(0.3, moe = 0.05)
  res_named_pipe <- plan |> n_prop(p = 0.3, moe = 0.05)
  expect_equal(res_named_pipe$continuous$n, res_named_plan$continuous$n)
  expect_equal(res_named_pipe$continuous$n, res_pos_pipe$continuous$n)
})

test_that("named pipe: plan |> n_mean(var = ...) matches all styles", {
  plan <- svyplan(deff = 1.8, N = 50000)
  res_named_plan <- n_mean(var = 100, moe = 2, plan = plan)
  res_pos_pipe <- plan |> n_mean(100, moe = 2)
  res_named_pipe <- plan |> n_mean(var = 100, moe = 2)
  expect_equal(res_named_pipe$continuous$n, res_named_plan$continuous$n)
  expect_equal(res_named_pipe$continuous$n, res_pos_pipe$continuous$n)
})

test_that("named pipe: plan |> prec_prop(p = ...) matches all styles", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res_named_plan <- prec_prop(p = 0.3, n = 400, plan = plan)
  res_pos_pipe <- plan |> prec_prop(0.3, n = 400)
  res_named_pipe <- plan |> prec_prop(p = 0.3, n = 400)
  expect_equal(res_named_pipe$se, res_named_plan$se)
  expect_equal(res_named_pipe$se, res_pos_pipe$se)
})

test_that("named pipe: plan |> prec_mean(var = ...) matches all styles", {
  plan <- svyplan(deff = 1.5)
  res_named_plan <- prec_mean(var = 100, n = 400, mean = 50, plan = plan)
  res_pos_pipe <- plan |> prec_mean(100, n = 400, mean = 50)
  res_named_pipe <- plan |> prec_mean(var = 100, n = 400, mean = 50)
  expect_equal(res_named_pipe$cv, res_named_plan$cv)
  expect_equal(res_named_pipe$cv, res_pos_pipe$cv)
})

test_that("named pipe: plan |> power_prop(p1 = ...) matches all styles", {
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res_named_plan <- power_prop(p1 = 0.30, p2 = 0.35, plan = plan)
  res_pos_pipe <- plan |> power_prop(0.30, p2 = 0.35)
  res_named_pipe <- plan |> power_prop(p1 = 0.30, p2 = 0.35)
  expect_equal(res_named_pipe$continuous$n, res_named_plan$continuous$n)
  expect_equal(res_named_pipe$continuous$n, res_pos_pipe$continuous$n)
})

test_that("named pipe: plan |> power_mean(var = ...) matches all styles", {
  plan <- svyplan(deff = 1.5)
  res_named_plan <- power_mean(effect = 5, var = 100, plan = plan)
  res_pos_pipe <- plan |> power_mean(100, effect = 5)
  res_named_pipe <- plan |> power_mean(effect = 5, var = 100)
  expect_equal(res_named_pipe$continuous$n, res_named_plan$continuous$n)
  expect_equal(res_named_pipe$continuous$n, res_pos_pipe$continuous$n)
})

test_that("named pipe: plan |> power_did(treat = ...) matches all styles", {
  plan <- svyplan(deff = 1.5)
  args <- list(control = c(50, 52), outcome = "mean", var = 100, effect = 3)
  res_named_plan <- do.call(
    power_did,
    c(list(treat = c(50, 55), plan = plan), args)
  )
  res_pos_pipe <- do.call(power_did, c(list(plan, c(50, 55)), args))
  res_named_pipe <- plan |>
    power_did(
      treat = c(50, 55),
      control = c(50, 52),
      outcome = "mean",
      var = 100,
      effect = 3
    )
  expect_equal(res_named_pipe$continuous$n, res_named_plan$continuous$n)
  expect_equal(res_named_pipe$continuous$n, res_pos_pipe$continuous$n)
})

test_that("named pipe: plan |> n_cluster(cv = ...) matches all styles", {
  plan <- svyplan(
    stage_cost = c(500, 50),
    icc = 0.05,
    resp_rate = c(0.85, 1),
    unit_relvar = 1
  )
  res_named_plan <- n_cluster(cv = 0.05, plan = plan)
  res_pos_pipe <- plan |> n_cluster(cv = 0.05)
  expect_equal(res_pos_pipe$continuous$n, res_named_plan$continuous$n)
})

test_that("named pipe: plan |> prec_cluster(n = ...) matches all styles", {
  plan <- svyplan(icc = 0.05, unit_relvar = 1)
  res_named_plan <- prec_cluster(n = c(50, 12), plan = plan)
  res_pos_pipe <- plan |> prec_cluster(c(50, 12))
  res_named_pipe <- plan |> prec_cluster(n = c(50, 12))
  expect_equal(res_named_pipe$cv, res_named_plan$cv)
  expect_equal(res_named_pipe$cv, res_pos_pipe$cv)
})

test_that("named pipe: plan |> n_cluster() matches all styles", {
  targets <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  plan <- svyplan(stage_cost = c(500, 50))
  res_named_plan <- suppressMessages(n_cluster(targets, plan = plan))
  res_named_pipe <- suppressMessages(plan |> n_cluster(targets))
  expect_equal(res_named_pipe$continuous$n, res_named_plan$continuous$n)
  expect_error(
    suppressMessages(plan |> n_cluster(indicators = targets)),
    "pass the indicator table as the first argument"
  )
})

test_that("named pipe: plan |> n_alloc(frame = ...) matches all styles", {
  frame <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  plan <- svyplan(deff = 1.5, resp_rate = 0.9)
  res_named_plan <- n_alloc(frame, n = 600, plan = plan)
  res_pos_pipe <- plan |> n_alloc(frame, n = 600)
  res_named_pipe <- plan |> n_alloc(frame = frame, n = 600)
  expect_equal(res_named_pipe$continuous$n, res_named_plan$continuous$n)
  expect_equal(res_named_pipe$continuous$n, res_pos_pipe$continuous$n)
})

test_that("named pipe: plan |> prec_alloc(frame = ...) matches all styles", {
  frame <- data.frame(
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55)
  )
  plan <- svyplan(deff = 1.5)
  res_named_plan <- prec_alloc(frame, n = c(200, 200, 200), plan = plan)
  res_pos_pipe <- plan |> prec_alloc(frame, n = c(200, 200, 200))
  res_named_pipe <- plan |> prec_alloc(frame = frame, n = c(200, 200, 200))
  expect_equal(res_named_pipe$se, res_named_plan$se)
  expect_equal(res_named_pipe$se, res_pos_pipe$se)
})

test_that("named pipe: plan |> prec_cluster() with stage_cost", {
  targets <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    n_1 = c(50, 50),
    take_2 = c(12, 12),
    icc_1 = c(0.02, 0.05)
  )
  plan <- svyplan(stage_cost = c(500, 50))
  res_explicit <- prec_cluster(targets, stage_cost = c(500, 50))
  res_named_plan <- prec_cluster(targets, plan = plan)
  res_named_pipe <- plan |> prec_cluster(targets)
  expect_equal(res_named_plan$cv, res_explicit$cv)
  expect_equal(res_named_pipe$cv, res_explicit$cv)
})

test_that("dispatch does not intercept svyplan_prec objects", {
  res_n <- n_prop(p = 0.3, moe = 0.05)
  res_prec <- prec_prop(res_n)
  expect_s3_class(res_prec, "svyplan_prec")
})

test_that("dispatch does not intercept svyplan_n objects", {
  res_prec <- prec_prop(p = 0.3, n = 400)
  res_n <- n_prop(res_prec)
  expect_s3_class(res_n, "svyplan_n")
})

test_that("multiple unnamed svyplan objects in ... errors", {
  plan1 <- svyplan(deff = 1.5)
  plan2 <- svyplan(deff = 2.0)
  expect_error(
    n_prop(0.3, plan1, plan2, moe = 0.05),
    "multiple svyplan objects"
  )
})

test_that("unnamed plan + named plan= errors", {
  p1 <- svyplan(deff = 1.5)
  p2 <- svyplan(deff = 2.0)
  expect_error(
    n_prop(0.3, p1, moe = 0.05, plan = p2),
    "multiple svyplan objects"
  )
})

test_that("first-arg plan + named plan= errors", {
  p1 <- svyplan(deff = 1.5)
  p2 <- svyplan(deff = 2.0)
  expect_error(
    n_prop(p1, p = 0.3, moe = 0.05, plan = p2),
    "multiple svyplan objects"
  )
})

test_that("plan prop_method applies to method in the prop family", {
  pl <- svyplan(prop_method = "wilson")
  expect_equal(
    n_prop(p = 0.3, moe = 0.05, plan = pl)$continuous$n,
    n_prop(p = 0.3, moe = 0.05, method = "wilson")$continuous$n
  )
  expect_equal(
    prec_prop(p = 0.3, n = 400, plan = pl)$moe,
    prec_prop(p = 0.3, n = 400, method = "wilson")$moe
  )
  expect_equal(
    n_prop(p = 0.3, moe = 0.05, plan = pl, method = "logodds")$continuous$n,
    n_prop(p = 0.3, moe = 0.05, method = "logodds")$continuous$n
  )
})

test_that("plan prop_method outside a function's choices is ignored", {
  pl <- svyplan(prop_method = "wilson")
  res <- power_prop(p1 = 0.15, p2 = 0.18, plan = pl)
  expect_equal(res$continuous$n, power_prop(p1 = 0.15, p2 = 0.18)$continuous$n)
  pl2 <- svyplan(prop_method = "logodds")
  expect_equal(
    power_prop(p1 = 0.15, p2 = 0.18, plan = pl2)$continuous$n,
    power_prop(p1 = 0.15, p2 = 0.18, method = "logodds")$continuous$n
  )
})

test_that("svyplan stores min_n_domain separately from min_n_stratum", {
  plan <- svyplan(min_n_stratum = 20, min_n_domain = 300)
  expect_equal(plan$defaults$min_n_stratum, 20)
  expect_equal(plan$defaults$min_n_domain, 300)
  expect_error(svyplan(min_n_domain = -1), "min_n_domain", fixed = TRUE)

  targets <- data.frame(
    name = rep(c("a", "b"), each = 2),
    region = rep(c("N", "S"), 2),
    p = c(0.3, 0.4, 0.5, 0.2),
    moe = 0.05
  )
  # min_n_domain reaches n_multi(); min_n_stratum is not one of its arguments
  from_plan <- n_multi(targets, domains = "region", plan = plan)
  direct <- n_multi(targets, domains = "region", min_n_domain = 300)
  expect_equal(from_plan$continuous$n, direct$continuous$n)
  expect_equal(from_plan$params$min_n_domain, 300)
})

test_that("a plan default reaches n_multi without disturbing prop_method", {
  # Regression: the plan-merge path materializes every formal, so the
  # unresolved prop_method default arrived as its full choice vector.
  targets <- data.frame(
    name = rep(c("a", "b"), each = 2),
    region = rep(c("N", "S"), 2),
    p = c(0.3, 0.4, 0.5, 0.2),
    moe = 0.05
  )
  # min_n_domain is applicable to n_multi() but prop_method is not set,
  # so the merge must leave prop_method at its own default.
  expect_equal(
    n_multi(
      targets,
      domains = "region",
      plan = svyplan(min_n_domain = 300)
    )$continuous$n,
    n_multi(targets, domains = "region", min_n_domain = 300)$continuous$n
  )
  expect_equal(
    n_multi(
      targets,
      domains = "region",
      plan = svyplan(prop_method = "wilson")
    )$continuous$n,
    n_multi(targets, domains = "region", prop_method = "wilson")$continuous$n
  )
  n_targets <- transform(targets, n = 500, moe = NULL)
  expect_equal(
    prec_multi(
      n_targets,
      domains = "region",
      plan = svyplan(prop_method = "wilson")
    )$cv,
    prec_multi(n_targets, domains = "region", prop_method = "wilson")$cv
  )
})

test_that("documented plan defaults match accepted defaults", {
  rd_path <- testthat::test_path("..", "..", "man", "svyplan.Rd")
  rd <- if (file.exists(rd_path)) {
    tools::parse_Rd(rd_path)
  } else {
    tools::Rd_db("svyplan")[["svyplan.Rd"]]
  }
  arguments <- rd[vapply(
    rd,
    function(x) identical(attr(x, "Rd_tag"), "\\arguments"),
    logical(1L)
  )][[1L]]
  items <- arguments[vapply(
    arguments,
    function(x) identical(attr(x, "Rd_tag"), "\\item"),
    logical(1L)
  )]
  dots <- items[vapply(
    items,
    function(x) identical(paste(unlist(x[[1L]]), collapse = ""), "..."),
    logical(1L)
  )][[1L]]
  code <- dots[[2L]][vapply(
    dots[[2L]],
    function(x) identical(attr(x, "Rd_tag"), "\\code"),
    logical(1L)
  )]
  documented <- vapply(
    code,
    function(x) paste(unlist(x), collapse = ""),
    character(1L)
  )

  expect_setequal(documented, svyplan:::.svyplan_allowed_defaults())
})

## A sizing result given as a sizing function's input

test_that("a sizing result as input is an error in every sizing function", {
  methods <- ls(asNamespace("svyplan")[[".__S3MethodsTable__."]])
  sizing <- sub(
    "\\.svyplan_prec$",
    "",
    grep("^n_[a-z_]+\\.svyplan_prec$", methods, value = TRUE)
  )
  fr <- data.frame(stratum = c("A", "B"), N = c(4000, 3000), p = c(0.5, 0.4))
  results <- list(
    n = n_prop(p = 0.3, moe = 0.05),
    multi = n_multi(data.frame(
      name = c("a", "b"),
      p = c(0.3, 0.5),
      moe = 0.06
    )),
    alloc = n_alloc(fr, cv = 0.1),
    joint = n_alloc_joint(
      fr[1:2],
      data.frame(stratum = c("A", "B"), name = "y", p = c(0.5, 0.4)),
      targets = data.frame(name = "y", cv = 0.1)
    ),
    cluster = n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      cv = 0.05,
      unit_relvar = 1
    ),
    twophase = n_twophase(
      data.frame(
        stratum = c("A", "B"),
        share = c(3500, 2500) / 6000,
        sd = c(12, 25),
        mean = c(40, 70),
        unit_cost = c(2, 5)
      ),
      phase1_cost = 1,
      budget = 20000
    ),
    power = power_prop(p1 = 0.3, p2 = 0.4, power = 0.8)
  )
  checked <- character()
  for (fn in sizing) {
    for (kind in names(results)) {
      err <- expect_error(
        get(fn)(results[[kind]], resp_rate = 0.9),
        sprintf(
          "is a sizing result, not an input. To size again, call %s()",
          fn
        ),
        fixed = TRUE,
        label = paste(fn, kind)
      )
      expect_identical(
        grepl("predict()", conditionMessage(err), fixed = TRUE),
        kind != "twophase",
        label = paste(fn, kind)
      )
    }
    checked <- c(checked, fn)
  }
  expect_setequal(
    checked,
    c(
      "n_alloc",
      "n_alloc_joint",
      "n_change",
      "n_cluster",
      "n_mean",
      "n_multi",
      "n_pooled",
      "n_prop",
      "n_ratio",
      "n_twophase"
    )
  )
  expect_s3_class(
    n_alloc_joint(prec_alloc_joint(results$joint)),
    "svyplan_alloc_joint"
  )
  expect_s3_class(
    n_prop(svyplan(resp_rate = 0.9), p = 0.3, moe = 0.05),
    "svyplan_n"
  )
})

## Plan profile validation

test_that("empty and non-numeric values and unnamed updates are an error in a profile", {
  expect_error(svyplan(N = numeric(0)), "'N' must have at least one value")
  expect_identical(names(svyplan(N = NULL)$defaults), character(0))
  expect_error(svyplan(df = TRUE), "'df' must be a single number >= 1")
  expect_error(
    suppressWarnings(svyplan(df = "abc")),
    "'df' must be a single number >= 1"
  )
  p <- svyplan(deff = 2, N = 100)
  expect_error(update(p, 0.1), "must be named")
  expect_error(update(p, deff = 3, deff = 4), "must be named, each name once")
  expect_identical(names(update(p, N = NULL)$defaults), "deff")
  v <- varcomp(
    y ~ g,
    data = data.frame(
      y = c(1, 3, 2, 5, 4, 6, 8, 7, 9, 12, 10, 11),
      g = rep(1:4, each = 3)
    )
  )
  out <- capture.output(print(svyplan(icc = v)))
  expect_identical(out[2], "  icc  0.9375 (from varcomp(), 2 stages)")
  expect_equal(
    n_prop(p = 0.3, moe = 0.05, plan = svyplan(N = NULL))$continuous$n,
    n_prop(p = 0.3, moe = 0.05)$continuous$n
  )
})

## format() of a profile is a one-line identity like the result classes',
## where it returned the bare default values.

test_that("format() of a profile counts its defaults on one line", {
  expect_identical(
    format(svyplan(deff = 1.5, resp_rate = 0.8)),
    "svyplan [2 defaults]"
  )
  expect_identical(format(svyplan(deff = 1.5)), "svyplan [1 default]")
  expect_identical(format(svyplan()), "svyplan [0 defaults]")
  expect_identical(
    format(svyplan(deff = 1.5, resp_rate = NULL)),
    "svyplan [1 default]"
  )
  expect_error(format(svyplan(), width = 20), "width")
})
