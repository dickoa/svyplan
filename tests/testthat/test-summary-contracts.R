## Component names and types of the structured summaries
##
## A relayout of the console display changes how a summary prints, never
## what it returns. These tests pin the returned structure of each summary
## a display batch touches.

expect_summary_shape <- function(s, fields, types) {
  expect_identical(names(s), fields)
  expect_identical(
    vapply(s[names(types)], function(v) class(v)[1L], ""),
    types
  )
}

## S1. Scalar sizes from n_prop(), n_mean() and n_ratio()

scalar_fields <- c(
  "kind",
  "type",
  "method",
  "target",
  "estimand",
  "binding",
  "min_cases",
  "sizes",
  "precision",
  "expected_cases",
  "interval",
  "level",
  "assumptions"
)

test_that("a proportion summary keeps its fields and types", {
  s <- summary(n_prop(
    p = 0.1,
    moe = 0.03,
    method = "wilson",
    deff = 1.5,
    resp_rate = 0.8,
    N = 10000,
    alpha = 0.1
  ))
  expect_s3_class(s, "summary.svyplan_n")
  expect_summary_shape(
    s,
    scalar_fields,
    c(
      kind = "character",
      type = "character",
      method = "character",
      target = "list",
      estimand = "character",
      sizes = "numeric",
      precision = "numeric",
      expected_cases = "numeric",
      interval = "numeric",
      level = "numeric",
      assumptions = "list"
    )
  )
  expect_identical(
    names(s$sizes),
    c("continuous", "integer", "respondents", "effective")
  )
  expect_identical(names(s$precision), c("se", "moe", "rmoe", "cv"))
  expect_identical(names(s$target), c("scale", "value"))
  expect_identical(
    names(s$assumptions),
    c("alpha", "deff", "resp_rate", "N")
  )
  expect_identical(s$estimand, "p = 0.1")
})

test_that("a binding min_cases and eligible units keep their fields", {
  s <- summary(n_prop(p = 0.02, moe = 0.02, min_cases = 30))
  expect_identical(names(s), scalar_fields)
  expect_identical(s$binding, "min_cases")
  expect_identical(s$min_cases, 30)
  s <- summary(n_prop(
    p = 0.3,
    moe = 0.05,
    resp_rate = 0.9,
    eligible_per_unit = 1.7,
    df = 30
  ))
  expect_identical(
    names(s$sizes),
    c("continuous", "integer", "respondents", "eligible", "effective")
  )
  expect_identical(
    names(s$assumptions),
    c("alpha", "deff", "resp_rate", "eligible_per_unit", "df")
  )
})

test_that("mean and ratio summaries name their inputs", {
  s <- summary(n_mean(var = 225, mean = 100, rmoe = 0.05))
  expect_identical(names(s), scalar_fields)
  expect_null(s$expected_cases)
  expect_identical(s$estimand, "mean = 100")
  expect_identical(s$assumptions$var, 225)
  s <- summary(n_mean(var = 225, moe = 2))
  expect_identical(s$estimand, "var = 225")
  expect_null(s$assumptions$var)
  s <- summary(n_ratio(
    r = 0.5,
    cv_num = 1,
    cv_den = 0.8,
    component_cor = 0.3,
    moe = 0.05
  ))
  expect_identical(
    names(s$assumptions),
    c(
      "alpha",
      "deff",
      "resp_rate",
      "cv_num",
      "cv_den",
      "component_cor",
      "unit_relvar"
    )
  )
})

## S2. Joint allocations from n_alloc_joint() and prec_alloc_joint()

joint_contract_fit <- function() {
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
  n_alloc_joint(
    frame,
    measures,
    targets = data.frame(
      name = c("coverage", "income"),
      domain = c(".overall", "region"),
      level = c(NA, "North"),
      cv = c(0.06, NA),
      moe = c(NA, 3)
    ),
    objective = "income",
    budget = 400
  )
}

joint_fields <- c(
  "kind",
  "question",
  "basis",
  "solution",
  "mode",
  "stages",
  "status",
  "overall",
  "continuous",
  "allocation",
  "constraints",
  "objective",
  "bounds",
  "optimization",
  "assumptions",
  "sensitivity_note"
)

test_that("a joint design summary keeps its fields and types", {
  s <- summary(joint_contract_fit())
  expect_s3_class(s, "summary.svyplan_alloc_joint")
  expect_identical(names(s), joint_fields)
  expect_identical(
    names(s$overall),
    c(
      "n",
      "cost",
      "n_constraints",
      "n_pass",
      "n_violated",
      "all_pass",
      "feasible",
      "n_floors",
      "n_floors_pass",
      "n_bound_violations",
      "objective_value",
      "objective_components",
      "objective_worst",
      "budget",
      "budget_residual"
    )
  )
  expect_identical(
    names(s$allocation),
    c("stratum", "population", "n_continuous", "n_integer", "weight", "cost")
  )
  expect_identical(
    names(s$bounds),
    c(
      "stratum",
      "lower",
      "continuous",
      "integer",
      "upper",
      "continuous_status",
      "integer_status"
    )
  )
  expect_type(s$sensitivity_note, "character")
})

test_that("a joint assessment summary keeps its fields", {
  fit <- joint_contract_fit()
  s <- summary(prec_alloc_joint(fit, n = fit$detail$.n))
  expect_identical(
    names(s),
    setdiff(joint_fields, "sensitivity_note")
  )
  expect_identical(s$kind, "assessment")
  expect_null(s$continuous)
  expect_identical(
    names(s$allocation),
    c("stratum", "population", "n_supplied", "weight", "cost")
  )
})

## S3. Stratified allocations from n_alloc() and prec_alloc()

strat_frame <- function() {
  data.frame(
    stratum = c("A", "B", "C"),
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55),
    unit_cost = c(1, 1.5, 1)
  )
}

test_that("a stratified design summary keeps its fields and types", {
  s <- summary(n_alloc(strat_frame(), cv = 0.03))
  expect_summary_shape(
    s,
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
      "assumptions",
      "search"
    ),
    c(
      kind = "character",
      question = "character",
      method = "character",
      mode = "character",
      overall = "list",
      continuous = "list",
      allocation = "data.frame",
      precision = "data.frame",
      bounds = "data.frame",
      assumptions = "list"
    )
  )
  expect_identical(
    names(s$overall),
    c(
      "n",
      "expected_respondents",
      "cost",
      "se",
      "moe",
      "rmoe",
      "cv",
      "design_df"
    )
  )
  expect_identical(
    names(s$allocation),
    c(
      "stratum",
      "population",
      "response_rate",
      "unit_cost",
      "n_continuous",
      "n_integer",
      "expected_respondents",
      "weight",
      "cost"
    )
  )
  expect_identical(
    names(s$precision),
    c("stratum", "effective_n", "se", "moe", "rmoe", "cv", "variance_share")
  )
  expect_identical(
    names(s$bounds),
    c("stratum", "lower", "integer", "upper", "binding", "source")
  )
  expect_identical(
    names(s$assumptions),
    c(
      "alpha",
      "deff",
      "response_rate",
      "eligibility_rate",
      "eligible_per_unit",
      "unit_response_rate",
      "psu_response_rate",
      "df",
      "fpc",
      "min_n_stratum",
      "max_n_stratum",
      "alloc_q"
    )
  )
})

test_that("a stratified assessment summary keeps its fields", {
  s <- summary(prec_alloc(strat_frame(), n = c(200, 200, 200)))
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
  expect_identical(s$kind, "assessment")
  expect_null(s$continuous)
  expect_null(s$bounds)
  expect_identical(
    names(s$overall),
    c("n", "expected_respondents", "cost", "se", "moe", "rmoe", "cv")
  )
  expect_identical(
    names(s$allocation),
    c(
      "stratum",
      "population",
      "response_rate",
      "unit_cost",
      "n_supplied",
      "expected_respondents",
      "weight",
      "cost"
    )
  )
})

## S4. Cluster designs from n_cluster()

test_that("a single-indicator cluster summary keeps its fields and types", {
  s <- summary(n_cluster(
    c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 2,
    resp_rate = c(0.95, 0.85)
  ))
  expect_summary_shape(
    s,
    c(
      "kind",
      "stages",
      "question",
      "design",
      "integer",
      "eligible",
      "cost",
      "assumptions",
      "search",
      "mode"
    ),
    c(
      kind = "character",
      stages = "integer",
      question = "character",
      design = "data.frame",
      integer = "numeric",
      eligible = "logical",
      cost = "numeric",
      assumptions = "list",
      search = "list",
      mode = "character"
    )
  )
  expect_identical(
    names(s$integer),
    c("respondents", "net_take", "deff", "effective", "df")
  )
  expect_identical(names(s$design), c("row", "integer", "continuous"))
})

test_that("a multi-indicator cluster summary keeps its fields and types", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.1),
    cv = c(0.1, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  s <- summary(n_cluster(ind, stage_cost = c(500, 50)))
  expect_summary_shape(
    s,
    c(
      "kind",
      "stages",
      "question",
      "design",
      "domains",
      "domain_values",
      "total",
      "worst",
      "binding",
      "binding_cause",
      "indicators",
      "cost",
      "assumptions",
      "search",
      "mode"
    ),
    c(
      kind = "character",
      design = "data.frame",
      total = "numeric",
      worst = "list",
      binding = "character",
      indicators = "data.frame",
      cost = "numeric",
      assumptions = "list"
    )
  )
  expect_identical(
    names(s$indicators),
    c(
      "domain",
      "name",
      "target_scale",
      "target",
      "achieved",
      "cv",
      "cv_target",
      "needs",
      "binding",
      "icc_1",
      "unit_relvar",
      "var_ratio_1",
      "resp_rate_1",
      "resp_rate"
    )
  )
  expect_identical(names(s$worst), c("name", "domain", "cv"))
  d <- summary(n_cluster(
    data.frame(
      region = c("N", "S"),
      name = "y",
      p = c(0.5, 0.4),
      cv = 0.08,
      icc_1 = 0.05
    ),
    stage_cost = c(50, 10),
    domains = "region"
  ))
  expect_identical(
    names(d$domains),
    c("domain", "stage_1", "stage_2", "total_n", "cv", "cost", "binding")
  )
  expect_identical(names(d$total), c("total_n", "cost"))
})

## S5. Multi-indicator sizes from n_multi()

test_that("a multi-indicator summary keeps its fields and types", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.1),
    moe = c(0.05, 0.03)
  )
  s <- summary(n_multi(ind, resp_rate = 0.8))
  fields <- c(
    "kind",
    "sizes",
    "binding",
    "binding_cause",
    "n_domain_max",
    "domains",
    "domain_values",
    "indicators",
    "assumptions"
  )
  expect_identical(names(s), fields)
  expect_identical(names(s$sizes), c("continuous", "integer", "respondents"))
  expect_identical(
    names(s$indicators),
    c(
      "domain",
      "name",
      "target_scale",
      "target",
      "achieved",
      "cv",
      "deff",
      "integer",
      "respondents",
      "needs",
      "binding",
      "constraint"
    )
  )
  expect_identical(
    names(s$assumptions),
    c(
      "alpha",
      "deff",
      "resp_rate",
      "eligibility_rate",
      "eligible_per_unit",
      "prop_method",
      "domain_sampling",
      "min_n_domain",
      "N",
      "df"
    )
  )

  dom <- data.frame(
    name = c("a", "a"),
    region = c("N", "S"),
    p = c(0.3, 0.35),
    moe = 0.05
  )
  d <- summary(n_multi(dom, domains = "region", min_n_domain = 400))
  expect_identical(names(d), fields)
  expect_identical(names(d$domains), c("domain", "integer", "binding"))
  expect_identical(names(d$domain_values), "region")
  expect_type(d$n_domain_max, "double")
})

## S6. Pooled and change sizes from n_pooled() and n_change()

test_that("pooled and change summaries keep their fields and types", {
  pooled <- summary(n_pooled(
    p = 0.3,
    moe = 0.05,
    occasions = 4,
    overlap = 0.5,
    overlap_cor = 0.6,
    resp_rate = 0.9
  ))
  expect_identical(
    names(pooled),
    c(
      "kind",
      "type",
      "method",
      "occasions",
      "target",
      "sizes",
      "overlap_line",
      "precision",
      "assumptions"
    )
  )
  expect_identical(
    names(pooled$sizes),
    c("continuous", "integer", "total_integer", "respondents", "effective")
  )
  expect_type(pooled$overlap_line, "character")
  expect_length(pooled$overlap_line, 1L)
  expect_identical(names(pooled$precision), c("se", "moe", "rmoe", "cv"))

  change <- summary(n_change(
    p = c(0.3, 0.35),
    moe = 0.05,
    overlap = 0.5,
    overlap_cor = 0.6
  ))
  expect_identical(
    names(change),
    c("kind", "type", "method", "target", "n", "precision", "assumptions")
  )
  expect_true(all(
    c("continuous", "integer", "respondents", "effective") %in% names(change$n)
  ))
  expect_type(change$n$integer, "double")
  expect_identical(
    names(change$assumptions),
    c(
      "p",
      "alpha",
      "deff",
      "resp_rate",
      "eligibility_rate",
      "eligible_per_unit",
      "ratio",
      "overlap",
      "overlap_cor",
      "overlap_draw",
      "N",
      "df"
    )
  )
})

## S7. Two-phase designs from n_twophase()

test_that("a two-phase summary keeps its fields and types", {
  f <- data.frame(
    stratum = c("A", "B"),
    share = c(0.6, 0.4),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5),
    resp_rate = c(0.8, 0.7)
  )
  fit <- n_twophase(f, phase1_cost = 1, cv = 0.02)
  s <- summary(fit)
  expect_identical(
    names(s),
    c("plan", "n", "continuous", "detail", "single_phase", "params")
  )
  expect_identical(s$plan, fit)
  expect_identical(s$n, fit$n)
  expect_identical(s$continuous, fit$continuous)
  expect_identical(s$single_phase, fit$single_phase)
  expect_s3_class(s$detail, "data.frame")
  expect_true(all(
    c(
      "stratum",
      "nu_continuous",
      "nu_integer",
      "n_continuous",
      "n_integer"
    ) %in%
      names(s$detail)
  ))
  numeric <- setdiff(names(s$detail), c("stratum", "take_all"))
  expect_true(all(vapply(s$detail[numeric], is.numeric, NA)))
})

## S8. Design effects and design degrees of freedom

test_that("design effect and design df summaries keep their fields", {
  d <- design_effect(
    icc = 0.05,
    take = 25,
    strata = data.frame(
      N = c(50000, 120000),
      n = c(600, 400),
      sd = c(12, 20),
      mean = c(55, 48)
    )
  )
  s <- summary(d)
  expect_identical(names(s), c("deff", "components", "notes", "basis"))
  expect_identical(s$components, attr(d, "components"))
  expect_type(s$basis, "character")

  df <- summary(design_df(n_psu = 300, n_strata = 20))
  expect_identical(
    names(df),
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
  expect_identical(df$df, 280)
  expect_identical(df$method, "nominal")
})

## S9. Panels and schedules

test_that("panel and schedule summaries keep their fields", {
  plan <- n_panel(
    n_prop(p = 0.5, moe = 0.03),
    retention = c(0.9, 0.9, 0.9),
    resp_rate = 0.75,
    design = "rotating",
    start = "immediate"
  )
  s <- summary(plan)
  expect_identical(
    names(s),
    c(
      "plan",
      "recruit",
      "n_resp",
      "n_in_sample",
      "waves",
      "periods",
      "composition"
    )
  )
  expect_identical(s$plan, plan)
  expect_s3_class(s$waves, "data.frame")
  expect_true(is.numeric(s$waves$se))

  x <- design_schedule(
    plan,
    horizon = 6,
    horizon_policy = "continuing",
    refreshment = "entrant_register",
    rounding = "ceiling"
  )
  sx <- summary(x)
  expect_identical(
    names(sx),
    c(
      "schedule",
      "issue",
      "selections",
      "overlap",
      "tail_commitments",
      "activity"
    )
  )
  expect_identical(sx$issue, x$issue)
  expect_identical(sx$activity, x$schedule)
})
