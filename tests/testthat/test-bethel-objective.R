test_that("fixed-budget objective mode has stable public result semantics", {
  z <- .bethel_fixture()
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = "income",
    budget = 5000
  )

  expect_s3_class(fit, "svyplan_alloc_joint")
  expect_s3_class(fit, "svyplan_alloc")
  expect_identical(fit$method, "bethel")
  expect_identical(fit$params$mode, "budget_objective")
  expect_equal(fit$params$budget, 5000)
  expect_s3_class(fit$continuous$objective, "data.frame")
  expect_true(all(
    c(
      "component",
      "name",
      "domain",
      "level",
      "priority",
      ".relvar",
      ".cv",
      ".contribution",
      ".share"
    ) %in%
      names(fit$continuous$objective)
  ))
  expect_equal(
    fit$continuous$objective_value,
    sum(fit$continuous$objective$.contribution)
  )
  expect_equal(
    fit$continuous$objective$.cv,
    sqrt(fit$continuous$objective$.relvar)
  )
  expect_true(all(fit$continuous$constraints$.pass))
  expect_true(all(fit$constraints$.pass))
  expect_lte(fit$cost, 5000)
  expect_equal(fit$budget_residual, 5000 - fit$cost)
  expect_true(fit$optimization$budget_binding)
})

test_that("incomplete objective specifications are an error in the mode table", {
  z <- .bethel_fixture()
  expect_error(
    n_alloc_joint(z$frame, measures = z$measures, objective = "income"),
    "'objective' requires 'budget'"
  )
  expect_error(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      objective = "income"
    ),
    "'objective' requires 'budget'"
  )
  expect_error(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      budget = 5000
    ),
    "'budget' requires 'objective'"
  )
  expect_error(
    n_alloc_joint(z$frame, objective = "income", budget = 5000),
    "requires 'measures'"
  )
  expect_error(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      objective = "income",
      budget = 5000,
      n = 100
    ),
    "belongs to n_alloc\\(\\)"
  )
})

test_that("an objective needs no targets", {
  z <- .bethel_fixture()
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    objective = "vaccination",
    budget = 4000,
    min_n_stratum = 5
  )
  expect_identical(nrow(fit$continuous$constraints), 0L)
  expect_true(fit$all_pass)
  expect_lte(fit$cost, 4000)
  expect_equal(fit$params$achieved$cost, 4000)
})

test_that("objective specifications are validated", {
  z <- .bethel_fixture()
  bad <- function(objective, ...) {
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      objective = objective,
      budget = 5000,
      ...
    )
  }
  expect_error(
    bad(data.frame(name = "income", weight = 2)),
    "'priority'"
  )
  expect_error(
    bad(data.frame(name = "income", cv = 0.05)),
    "relative-variance units"
  )
  expect_error(
    bad(data.frame(name = "income", priority = -1)),
    "non-negative"
  )
  expect_error(
    bad(data.frame(name = c("income", "vaccination"), priority = c(0, 0))),
    "at least one objective 'priority' must be positive"
  )
  expect_error(
    bad(data.frame(name = c("income", "income"), priority = c(1, 1))),
    "duplicate indicator-domain objective components"
  )
  expect_error(
    bad(data.frame(
      name = "income",
      domain = "region",
      level = "Nowhere",
      priority = 1
    )),
    "objective component domain 'region=Nowhere' is empty"
  )
  expect_error(
    bad(data.frame(name = "income", level = "North", priority = 1)),
    "'objective\\$level' requires a 'domain' column"
  )
  expect_error(
    bad(data.frame(name = "absent", priority = 1)),
    "missing measures for indicator 'absent'"
  )
})

test_that("an objective on a negligible total is an error, as a CV target is", {
  z <- .bethel_fixture()
  # N = c(1000, 2000, 1500, 1000), so these means total exactly zero
  z$measures$mean[z$measures$name == "income"] <- c(2, -1, 0, 0)
  expect_error(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      objective = "income",
      budget = 5000
    ),
    "objective is undefined for component 'income@.overall'"
  )
})

test_that("priorities are scale free and zero priorities are inert", {
  z <- .bethel_fixture()
  base <- data.frame(
    name = c("vaccination", "income"),
    domain = ".overall",
    level = NA_character_,
    priority = c(2, 1)
  )
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = base,
    budget = 6000
  )

  scaled <- base
  scaled$priority <- scaled$priority * 37.5
  rescaled <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = scaled,
    budget = 6000
  )
  expect_equal(
    rescaled$continuous$detail$.n,
    fit$continuous$detail$.n,
    tolerance = 1e-8
  )
  expect_equal(
    rescaled$continuous$objective_value,
    37.5 * fit$continuous$objective_value,
    tolerance = 1e-8
  )

  inert <- rbind(
    base,
    data.frame(
      name = "income",
      domain = "residence",
      level = "Urban",
      priority = 0
    )
  )
  ignored <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = inert,
    budget = 6000
  )
  expect_equal(
    ignored$continuous$detail$.n,
    fit$continuous$detail$.n,
    tolerance = 1e-8
  )
  expect_equal(
    ignored$continuous$objective_value,
    fit$continuous$objective_value,
    tolerance = 1e-10
  )
})

test_that("the character shorthand matches the equal-priority long form", {
  z <- .bethel_fixture()
  short <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = c("vaccination", "income"),
    budget = 6000
  )
  long <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = data.frame(
      name = c("vaccination", "income"),
      domain = ".overall",
      level = NA_character_,
      priority = c(1, 1)
    ),
    budget = 6000
  )
  expect_equal(short$continuous$detail$.n, long$continuous$detail$.n)
  expect_equal(
    short$continuous$objective_value,
    long$continuous$objective_value
  )
})

test_that("the optimum is monotone in the budget and in target tightness", {
  z <- .bethel_fixture()
  objective <- "income"
  budgets <- c(3000, 4000, 5000, 6000)
  values <- vapply(
    budgets,
    function(b) {
      n_alloc_joint(
        z$frame,
        measures = z$measures,
        targets = z$targets,
        objective = objective,
        budget = b
      )$continuous$objective_value
    },
    numeric(1L)
  )
  expect_true(all(diff(values) <= 1e-12))

  loose <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = objective,
    budget = 5000
  )
  tight <- z$targets
  tight$cv[1L] <- tight$cv[1L] / 2
  tightened <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = tight,
    objective = objective,
    budget = 5000
  )
  expect_gte(
    tightened$continuous$objective_value,
    loose$continuous$objective_value - 1e-12
  )
})

test_that("non-binding targets leave the budget-only solution unchanged", {
  z <- .bethel_fixture()
  bare <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    objective = "income",
    budget = 4000,
    min_n_stratum = 5
  )
  slack <- data.frame(
    name = "vaccination",
    domain = ".overall",
    level = NA_character_,
    cv = 5
  )
  expect_warning(
    padded <- n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = slack,
      objective = "income",
      budget = 4000,
      min_n_stratum = 5
    ),
    "'cv' is 5, or 500%"
  )
  expect_equal(
    padded$continuous$detail$.n,
    bare$continuous$detail$.n,
    tolerance = 1e-6
  )
  expect_equal(
    padded$continuous$objective_value,
    bare$continuous$objective_value,
    tolerance = 1e-10
  )
  expect_false(padded$continuous$constraints$.binding)
})

test_that("budget mode is the dual of minimum-cost mode", {
  z <- .bethel_fixture()
  budgeted <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = "income",
    budget = 6000
  )
  pinned <- rbind(
    z$targets,
    data.frame(
      name = "income",
      domain = ".overall",
      level = NA_character_,
      cv = sqrt(budgeted$continuous$objective_value),
      moe = NA_real_
    )
  )
  cheapest <- n_alloc_joint(z$frame, measures = z$measures, targets = pinned)

  expect_equal(cheapest$params$achieved$cost, 6000, tolerance = 1e-6)
  expect_equal(
    cheapest$continuous$detail$.n,
    budgeted$continuous$detail$.n,
    tolerance = 1e-5
  )
})

test_that("the continuous solution spends the budget unless bounds intervene", {
  z <- .bethel_fixture()
  spent <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = "income",
    budget = 6000
  )
  expect_equal(spent$params$achieved$cost, 6000, tolerance = 1e-6)
  expect_true(spent$optimization$budget_binding)
  expect_true(is.finite(spent$optimization$budget_sensitivity))
  expect_lt(spent$optimization$budget_sensitivity, 0)

  census_cost <- sum(z$frame$N * z$frame$unit_cost)
  capped <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = "income",
    budget = census_cost * 2
  )
  expect_false(capped$optimization$budget_binding)
  expect_equal(capped$continuous$detail$.n, z$frame$N)
  expect_equal(capped$params$achieved$cost, census_cost)
  expect_gt(capped$optimization$budget_residual, 0)
})

test_that("the three infeasibility cases are distinguished", {
  z <- .bethel_fixture()
  unattainable <- .bethel_multistage_fixture(2L)
  unattainable$targets$cv[1L] <- 1e-6
  expect_error(
    n_alloc_joint(
      unattainable$frame,
      measures = unattainable$measures,
      targets = unattainable$targets,
      objective = "vaccination",
      budget = 1e7
    ),
    "precision targets are infeasible"
  )
  expect_error(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      objective = "income",
      budget = 100
    ),
    "cannot fund the precision targets.*short by"
  )
  # Continuous-feasible but integer-infeasible: the fractional lower bounds fit
  # the budget while their whole-unit counterparts do not.
  expect_error(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      objective = "income",
      budget = 473,
      min_n_stratum = 100.5
    ),
    "no integer allocation fits the budget"
  )
})

test_that("the operational design is feasible, affordable, and whole", {
  z <- .bethel_fixture()
  for (budget in c(3500, 4200, 5000, 6000)) {
    fit <- n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      objective = "income",
      budget = budget
    )
    expect_lte(fit$cost, budget)
    expect_true(all(fit$constraints$.pass))
    expect_true(all(fit$detail$.n == floor(fit$detail$.n)))
    expect_true(all(
      fit$detail$.n >= ceiling(fit$continuous$detail$.lower - 1e-9)
    ))
    expect_true(all(
      fit$detail$.n <= floor(fit$continuous$detail$.upper + 1e-9)
    ))
    expect_gte(fit$objective_value, fit$continuous$objective_value - 1e-12)
  }
})

test_that("fixed-take multistage budget objectives keep the take identities", {
  for (stages in c(2L, 3L)) {
    z <- .bethel_multistage_fixture(stages)
    fit <- n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      objective = "vaccination",
      budget = 400000,
      fpc = "unit"
    )
    take <- if (stages == 2L) {
      fit$continuous$detail$.take_2
    } else {
      fit$continuous$detail$.take_2 * fit$continuous$detail$.take_3
    }
    expect_equal(fit$continuous$detail$.n, fit$continuous$detail$.n_1 * take)
    expect_equal(fit$detail$.n, fit$detail$.n_1 * take)
    expect_equal(fit$detail$.n_1, floor(fit$detail$.n_1))
    expect_lte(fit$cost, 400000)
    expect_true(all(fit$constraints$.pass))
  }
})

test_that("budget-objective results round trip through prec_alloc", {
  z <- .bethel_fixture()
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = "income",
    budget = 6000
  )
  assessed <- prec_alloc_joint(fit, solution = "continuous")
  expect_equal(assessed$objective_value, fit$continuous$objective_value)
  expect_equal(assessed$objective, fit$continuous$objective)
  expect_equal(assessed$params$budget, 6000)
  assessed <- prec_alloc_joint(fit)
  expect_equal(assessed$objective_value, fit$objective_value)
  expect_equal(assessed$objective, fit$objective)

  again <- n_alloc_joint(assessed)
  expect_equal(
    again$continuous$detail$.n,
    fit$continuous$detail$.n,
    tolerance = 1e-6
  )
  expect_equal(
    again$continuous$objective_value,
    fit$continuous$objective_value,
    tolerance = 1e-9
  )

  bare <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    objective = "vaccination",
    budget = 4000,
    min_n_stratum = 5
  )
  expect_equal(
    n_alloc_joint(prec_alloc_joint(bare))$continuous$detail$.n,
    bare$continuous$detail$.n,
    tolerance = 1e-6
  )
})

test_that("direct joint assessment reports objective components", {
  z <- .bethel_fixture()
  assessed <- prec_alloc_joint(
    z$frame,
    n = c(400, 700, 600, 400),
    measures = z$measures,
    targets = z$targets,
    objective = "income",
    budget = 3000
  )
  expect_equal(assessed$objective_value, sum(assessed$objective$.contribution))
  expect_equal(
    assessed$params$budget_residual,
    3000 - assessed$params$achieved$cost
  )
  expect_error(
    prec_alloc_joint(
      z$frame,
      n = c(400, 700, 600, 400),
      measures = z$measures,
      targets = z$targets,
      budget = 3000
    ),
    "'budget' requires 'objective'"
  )
})

test_that("predict returns the budget frontier and flags infeasible points", {
  z <- .bethel_fixture()
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = "income",
    budget = 5000
  )
  frontier <- predict(
    fit,
    data.frame(budget = c(4000, 5000, 6000)),
    solution = "continuous"
  )

  expect_equal(frontier$budget, c(4000, 5000, 6000))
  expect_true(all(frontier$.feasible))
  expect_true(all(diff(frontier$.objective_value) <= 1e-12))
  expect_equal(frontier$.cv, sqrt(frontier$.objective_value))
  expect_equal(frontier$.objective_value[2L], fit$continuous$objective_value)
  whole <- predict(fit, data.frame(budget = c(4000, 5000, 6000)))
  expect_true(all(whole$.cost <= whole$budget))
  expect_equal(whole$.objective_value[2L], fit$objective_value)

  expect_warning(
    partial <- predict(fit, data.frame(budget = c(100, 5000))),
    "infeasible"
  )
  expect_false(partial$.feasible[1L])
  expect_true(is.na(partial$.objective_value[1L]))
  expect_true(partial$.feasible[2L])

  expect_error(
    predict(fit, data.frame(cv = 0.1)),
    "unknown parameter"
  )
  targets_only <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets
  )
  expect_error(
    predict(targets_only, data.frame(budget = 5000)),
    "unknown parameter"
  )
})

test_that("print names the question each mode answers", {
  z <- .bethel_fixture()
  budgeted <- capture.output(print(n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = "income",
    budget = 5000
  )))
  expect_true(any(grepl("^  budget +5000$", budgeted)))
  expect_true(any(grepl("weighted relative variance", budgeted)))

  cheapest <- capture.output(print(
    n_alloc_joint(z$frame, measures = z$measures, targets = z$targets)
  ))
  expect_false(any(grepl("budget", cheapest)))
  expect_false(any(grepl("weighted relative variance", cheapest)))
})

test_that("an unaffordable budget names a budget that would work", {
  z <- .bethel_fixture()
  base <- n_alloc_joint(z$frame, measures = z$measures, targets = z$targets)
  cost0 <- base$params$achieved$cost

  err <- tryCatch(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      objective = "income",
      budget = cost0
    ),
    error = function(e) conditionMessage(e)
  )
  expect_true(grepl("Raise 'budget' to at least", err, fixed = TRUE))

  suggested <- as.numeric(sub(
    ".*Raise 'budget' to at least ([0-9.]+).*",
    "\\1",
    gsub("\n", " ", err)
  ))
  expect_true(is.finite(suggested))
  expect_gt(suggested, cost0)

  # the number the message names must itself be affordable
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    objective = "income",
    budget = suggested
  )
  expect_lte(fit$cost, suggested)
})

## A budget that buys the objective's floor is not spent on the upper bounds

test_that("a budget above the objective's floor returns an affordable design", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(1000, 1000),
    region = c("North", "South")
  )
  me <- data.frame(stratum = c("A", "B"), name = "y", mean = 50, sd = 10)
  ob <- data.frame(name = "y", domain = "region", level = "North")
  fit <- function(budget, ...) {
    n_alloc_joint(fr, me, objective = ob, budget = budget, unit_cost = 1, ...)
  }
  z <- fit(1200)
  expect_lte(sum(z$continuous$detail$.n), 1200)
  expect_equal(z$continuous$detail$.n[1], 1000, tolerance = 1e-6)
  expect_equal(z$cost, 1001)
  expect_false(z$optimization$budget_binding)
  expect_gte(z$optimization$budget_residual, 0)
  expect_match(
    paste(capture.output(print(z)), collapse = "\n"),
    "objective reaches its floor below it"
  )
  south <- fit(
    1200,
    targets = data.frame(
      name = "y",
      domain = "region",
      level = "South",
      cv = 0.05
    )
  )
  expect_lte(sum(south$continuous$detail$.n), 1200)
  expect_lte(south$cost, 1200)
  expect_true(all(south$continuous$constraints$.pass))
  expect_equal(sum(fit(500)$continuous$detail$.n), 500, tolerance = 1e-6)
  census <- fit(2500)
  expect_equal(census$continuous$detail$.n, c(1000, 1000))
  expect_match(
    paste(capture.output(print(census)), collapse = "\n"),
    "sits at its upper bounds"
  )
  every <- n_alloc_joint(
    fr,
    me,
    objective = data.frame(name = "y"),
    budget = 1200,
    unit_cost = 1
  )
  expect_equal(every$continuous$detail$.n, c(600, 600), tolerance = 1e-6)
  expect_true(every$optimization$budget_binding)
})

## A small eligible yield is measured on the scale of its own total

test_that("a tiny yield does not make the objective's total negligible", {
  fr <- data.frame(stratum = c("A", "B"), N = c(1e9, 1e9), region = c("a", "b"))
  me <- data.frame(stratum = c("A", "B"), name = "y", mean = c(50, 60), sd = 10)
  fit <- function(...) {
    n_alloc_joint(
      fr,
      me,
      budget = 1000,
      unit_cost = 1,
      ...
    )$continuous$detail$.n
  }
  expect_equal(
    fit(objective = data.frame(name = "y"), eligibility_rate = 1e-8),
    fit(objective = data.frame(name = "y"))
  )
  expect_equal(
    fit(
      objective = data.frame(name = "y", domain = "region", level = "a"),
      eligibility_rate = 1e-8
    ),
    c(999, 1)
  )
  het <- transform(me, eligibility_rate = c(1e-8, 2e-8))
  expect_true(all(is.finite(
    n_alloc_joint(
      fr,
      het,
      objective = data.frame(name = "y"),
      budget = 1000,
      unit_cost = 1
    )$continuous$detail$.n
  )))
  cancel <- transform(me, mean = c(50, -50))
  expect_error(
    n_alloc_joint(
      fr,
      cancel,
      objective = data.frame(name = "y"),
      budget = 1000,
      unit_cost = 1
    ),
    "zero or negligible total"
  )
})


## The frontier grid without targets or floors

## With an objective and no targets or floors, the grid started at half the
## fitted budget, below the cheapest design. Oracle (rung 1): every stratum
## at one unit costs 4 + 4.
test_that("the default frontier starts at the cheapest design", {
  frame <- data.frame(stratum = c("A", "B"), N = c(10, 12), unit_cost = 4)
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("a", "b"), each = 2),
    sd = c(3, 10, 5, 4),
    mean = 5
  )
  fit <- n_alloc_joint(frame, measures, objective = c("a", "b"), budget = 9)
  expect_equal(.budget_grid(fit, 6), seq(8, 18, length.out = 6))
  pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(plot(fit, npoints = 6))
  floored <- n_alloc_joint(
    frame,
    measures,
    objective = c("a", "b"),
    budget = 30,
    min_n_stratum = 3
  )
  expect_equal(.budget_grid(floored, 4)[1L], 24)
})

# The solver state rides on the result as an attribute, not in $params.
# A fit saved with it in $params would move the frontier start without a
# message, so it is an error.
test_that("a joint result keeps its solver state out of $params", {
  frame <- data.frame(stratum = c("A", "B"), N = c(10, 12), unit_cost = 4)
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("a", "b"), each = 2),
    sd = c(3, 10, 5, 4),
    mean = 5
  )
  fit <- n_alloc_joint(frame, measures, objective = c("a", "b"), budget = 9)
  z <- .psu_wide_register(11)
  register <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    psu = z$psu,
    n_psu_per_zone = 1
  )
  for (x in list(fit, prec_alloc_joint(fit), register)) {
    expect_null(x$params[["problem"]])
    expect_type(.joint_problem(x), "list")
  }
  old <- fit
  old$params$problem <- attr(old, "problem")
  attr(old, "problem") <- NULL
  msg <- "'$params$problem' is the layout of an earlier version"
  expect_error(.budget_grid(old, 3), msg, fixed = TRUE)
  expect_error(summary(old), msg, fixed = TRUE)
})

## The free-take routes kept a reporting problem with no targets, so the
## grid priced a fractional PSU and started at 3 for a design costing 21,
## and at 10 for a register design costing 420. Oracle (rung 1): one PSU per
## stratum at the smallest take, priced by hand.
test_that("the default frontier of a free-take fit starts at one PSU per stratum", {
  frame <- data.frame(
    stratum = "a",
    N = 1000,
    N_1 = 100,
    cost_1 = 20,
    cost_2 = 1
  )
  measures <- data.frame(
    stratum = "a",
    name = "y",
    mean = 1,
    sd = 1,
    icc_1 = .1
  )
  for (rule in c("sum", "worst")) {
    fit <- n_alloc_joint(
      frame,
      measures,
      objective = "y",
      budget = 100,
      take_2_min = 1,
      take_2_max = 10,
      objective_rule = rule
    )
    expect_no_warning(grid <- .budget_grid(fit, 6))
    expect_equal(grid, seq(20 + 1, 200, length.out = 6), info = rule)
    pdf(NULL)
    expect_no_warning(plot(fit, npoints = 6))
    dev.off()
  }

  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(2000, 1600),
    cost_1 = 200,
    cost_2 = 5
  )
  psu <- data.frame(
    stratum = rep(frame$stratum, each = 8),
    N = c(600, rep(200, 7), 450, 220, 165, rep(153, 5))
  )
  measures <- data.frame(
    stratum = frame$stratum,
    name = "y",
    p = c(0.5, 0.4),
    icc_1 = 0.05
  )
  fit <- n_alloc_joint(
    frame,
    measures,
    objective = "y",
    psu = psu,
    budget = 8000,
    take_2_min = 2,
    take_2_max = 20
  )
  expect_equal(.budget_grid(fit, 4)[1L], 2 * (200 + 2 * 5))
})
