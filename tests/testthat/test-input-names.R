## Column names, argument names and defaults of the planning functions

el_frame <- function(...) {
  data.frame(
    stratum = c("A", "B"),
    N = c(20000, 8000),
    sd = c(10, 20),
    mean = 50,
    ...
  )
}

test_that("a mistyped column gives a warning that names the known one", {
  cases <- list(
    resp_rate = "resp_rat",
    deff = "DEFF",
    take_all = "Take_All",
    unit_cost = "unit.cost",
    unit_cost = "unit_cots",
    max_n_stratum = "max_n_strata",
    eligibility_rate = "eligiblity_rate"
  )
  for (i in seq_along(cases)) {
    fr <- el_frame()
    fr[[cases[[i]]]] <- 1
    expect_warning(
      n_alloc(fr, n = 500),
      paste0(cases[[i]], ".*did you mean .*", names(cases)[i]),
      label = cases[[i]]
    )
  }
  expect_warning(
    n_multi(data.frame(p = 0.3, moe = 0.05, resp_rat = 0.8)),
    "resp_rate"
  )
  expect_warning(
    n_cluster(
      data.frame(p = 0.3, cv = 0.05, icc_1 = 0.05, Alpha = 0.1),
      stage_cost = c(500, 50)
    ),
    "alpha"
  )
  expect_warning(
    n_twophase(
      data.frame(share = c(0.2, 0.8), p = c(0.7, 0.05), unit_cots = 20),
      phase1_cost = 2,
      cv = 0.1
    ),
    "unit_cost"
  )
})

test_that("a mistyped column gives one warning and none in a refit", {
  expect_warning(x <- n_alloc(el_frame(resp_rat = 0.5), n = 500), "resp_rate")
  expect_no_warning(p <- prec_alloc(x))
  expect_no_warning(n_alloc(p, cv = 0.02))
  expect_no_warning(predict(x, data.frame(n = 600)))
})

test_that("label columns, known columns and named domains give no warning", {
  expect_no_warning(n_alloc(
    el_frame(region = "a", shp = "s", type = "u", n = 3, P = 1, method = "f"),
    n = 500
  ))
  expect_no_warning(n_alloc(el_frame(resp_rate = 0.9, resp_rat = 0.5), n = 500))
  expect_no_warning(
    n_alloc(el_frame(starta = c("u", "v")), n = 500, domains = "starta")
  )
  measures <- data.frame(stratum = c("A", "B"), name = "x", sd = 10, mean = 50)
  expect_no_warning(n_alloc_joint(
    transform(el_frame()[1:2], leveld = c("u", "v")),
    measures,
    targets = data.frame(name = "x", cv = 0.02, domain = "leveld")
  ))
})

test_that("no column that a table reads is reported as a mistyped one", {
  for (reads in c(
    "frame",
    "measures",
    "targets",
    "objective",
    "twophase",
    "indicators"
  )) {
    known <- .table_columns(reads)
    expect_false(anyDuplicated(known) > 0L, label = reads)
    near <- vapply(known, .near_column, "", known = known)
    expect_true(all(is.na(near)), label = reads)
  }
})

test_that("a floor on cases or respondents is an error where it is not applied", {
  measures <- data.frame(stratum = c("A", "B"), name = "x", sd = 10, mean = 50)
  targets <- data.frame(name = "x", cv = 0.02)
  phases <- data.frame(share = c(0.2, 0.8), p = c(0.7, 0.05))
  for (col in c("min_cases", "min_respondents")) {
    add <- function(d, v = 30) {
      d[[col]] <- v
      d
    }
    msg <- paste0("'", col, "' in .* is not applied")
    fr <- el_frame()
    expect_error(n_alloc(add(fr), n = 500), msg)
    expect_error(prec_alloc(add(fr), n = c(100, 100)), msg)
    expect_error(n_alloc_joint(add(fr[1:2]), measures, targets = targets), msg)
    expect_error(n_alloc_joint(fr[1:2], add(measures), targets = targets), msg)
    expect_error(n_alloc_joint(fr[1:2], measures, targets = add(targets)), msg)
    expect_error(n_twophase(add(phases), phase1_cost = 2, cv = 0.1), msg)
    expect_no_error(n_alloc(add(fr, NA), n = 500))
  }
})

## Proportions in the cluster functions

test_that("p gives the unit relvariance of the cluster functions", {
  by_p <- n_cluster(stage_cost = c(500, 50), icc = 0.05, p = 0.3, cv = 0.05)
  by_relvar <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    unit_relvar = 0.7 / 0.3,
    cv = 0.05
  )
  expect_identical(by_p$n, by_relvar$n)
  ## The variance of a proportion in m clusters of b, over p squared.
  m <- 50
  b <- 12
  v <- 0.3 * 0.7 * (1 + 0.05 * (b - 1)) / (m * b)
  got <- prec_cluster(c(m, b), icc = 0.05, p = 0.3)
  expect_equal(got$cv, sqrt(v) / 0.3, tolerance = 1e-12)
})

test_that("p replaces the unit relvariance of a profile and of a fit", {
  want <- n_cluster(stage_cost = c(500, 50), icc = 0.05, p = 0.3, cv = 0.05)
  profile <- svyplan(stage_cost = c(500, 50), icc = 0.05, unit_relvar = 9)
  expect_identical(n_cluster(p = 0.3, cv = 0.05, plan = profile)$n, want$n)
  expect_identical(n_cluster(profile, p = 0.3, cv = 0.05)$n, want$n)
  expect_equal(
    prec_cluster(want, p = 0.5)$cv,
    prec_cluster(want$n, icc = 0.05, p = 0.5)$cv
  )
})

test_that("p is refused with another source of the unit relvariance", {
  expect_error(
    n_cluster(c(500, 50), icc = 0.05, p = 0.3, unit_relvar = 1, cv = 0.05),
    "'p' or 'unit_relvar', not both"
  )
  expect_error(n_cluster(c(500, 50), icc = 0.05, p = 1, cv = 0.05), "'p' must")
  set.seed(1)
  d <- data.frame(y = rbinom(400, 1, 0.3), psu = rep(1:20, 20))
  vc <- varcomp(y ~ psu, data = d)
  expect_error(
    n_cluster(c(500, 50), icc = vc, p = 0.3, cv = 0.1),
    "Leave 'p' unset"
  )
})

test_that("a two-stage indicator table accepts icc", {
  tab <- data.frame(p = 0.3, cv = 0.05, icc = 0.05)
  numbered <- setNames(tab, c("p", "cv", "icc_1"))
  expect_identical(
    n_cluster(tab, stage_cost = c(500, 50))$n,
    n_cluster(numbered, stage_cost = c(500, 50))$n
  )
  expect_error(n_cluster(tab, stage_cost = c(500, 50, 5)), "icc_1")
  sizes <- data.frame(p = 0.3, n_1 = 50, take_2 = 12, icc = 0.05)
  expect_equal(
    prec_cluster(sizes)$detail$.cv,
    prec_cluster(c(50, 12), icc = 0.05, p = 0.3)$cv
  )
})

test_that("the error for a margin shows a table call that runs", {
  for (target in list(list(moe = 0.05), list(rmoe = 0.15))) {
    msg <- tryCatch(
      do.call(
        n_cluster,
        c(list(stage_cost = c(500, 50), icc = 0.05, p = 0.3), target)
      ),
      error = conditionMessage
    )
    call <- sub("^.* as in ", "", msg)
    expect_s3_class(eval(parse(text = call)), "svyplan_cluster")
  }
})

## Power with the size and the effect given

test_that("n and an effect without power give the power", {
  expect_identical(
    power_prop(p1 = 0.3, p2 = 0.4, n = 250),
    power_prop(p1 = 0.3, p2 = 0.4, n = 250, power = NULL)
  )
  se <- sqrt(2 * 400 / 250)
  z <- qnorm(0.975)
  x <- power_mean(effect = 5, sd = 20, n = 250)
  expect_identical(x$solved, "power")
  expect_equal(x$power, pnorm(5 / se - z) + pnorm(-5 / se - z))
  profile <- svyplan(deff = 1.5)
  expect_identical(
    power_prop(profile, p1 = 0.3, p2 = 0.4, n = 250)$solved,
    "power"
  )
})

test_that("power_did solves for the power of the paths unless power is given", {
  did <- function(...) {
    power_did(c(0.3, 0.4), c(0.3, 0.37), outcome = "prop", ...)
  }
  x <- did(n = 800)
  expect_identical(x$solved, "power")
  expect_equal(x$effect, 0.03)
  v <- sum(c(0.3, 0.4, 0.3, 0.37) * c(0.7, 0.6, 0.7, 0.63)) / 800
  z <- qnorm(0.975)
  want <- pnorm(0.03 / sqrt(v) - z) + pnorm(-0.03 / sqrt(v) - z)
  expect_equal(x$power, want, tolerance = 1e-10)
  y <- did(n = 800, power = 0.8)
  expect_identical(y$solved, "mde")
  expect_identical(did(n = 800, plan = svyplan(deff = 1.5))$solved, "power")
  expect_identical(did()$solved, "n")
})

## Labels, costs and defaults

test_that("a two-phase design keeps the label columns of its frame", {
  tw <- data.frame(
    group = c("response", "refusal"),
    follow = c(TRUE, FALSE),
    note = 1:2,
    share = c(0.2, 0.8),
    p = c(0.7, 0.05),
    unit_cost = 20
  )
  x <- n_twophase(tw, phase1_cost = 2, cv = 0.1)
  p <- prec_twophase(x)
  fits <- list(
    x,
    p,
    n_twophase(p),
    prec_twophase(tw, n_phase1 = 500, n = c(50, 50))
  )
  for (fit in fits) {
    expect_identical(
      names(fit$detail)[1:4],
      c("stratum", "group", "follow", "share")
    )
    expect_identical(fit$detail$group, tw$group)
    expect_identical(fit$detail$follow, tw$follow)
  }
  expect_identical(as.data.frame(x)$group, tw$group)
  plain <- n_twophase(tw[-(1:3)], phase1_cost = 2, cv = 0.1)
  expect_identical(x$n, plain$n)
})

test_that("a cost is printed when a cost was given", {
  cost_rows <- function(x) {
    out <- c(capture.output(print(x)), capture.output(print(summary(x))))
    any(grepl("(^  cost )|( cost$)", out))
  }
  expect_false(cost_rows(n_alloc(el_frame(), n = 500)))
  expect_false(cost_rows(n_alloc(el_frame(), cv = 0.02)))
  expect_false(cost_rows(prec_alloc(el_frame(), n = c(100, 100))))
  expect_true(cost_rows(n_alloc(el_frame(unit_cost = c(2, 3)), n = 500)))
  expect_true(cost_rows(n_alloc(el_frame(unit_cost = 2), n = 500)))
  expect_true(cost_rows(n_alloc(el_frame(), budget = 500)))
})

test_that("the default rule is the optimal one, equal to Neyman without costs", {
  fr <- data.frame(
    N = c(4000, 9000, 2000),
    sd = c(12, 7, 30),
    mean = 60,
    unit_cost = c(10, 25, 120)
  )
  x <- n_alloc(fr, cv = 0.02)
  expect_identical(x$method, "optimal")
  expect_lt(x$cost, n_alloc(fr, cv = 0.02, alloc = "neyman")$cost)
  share <- fr$N * fr$sd / sqrt(fr$unit_cost)
  got <- n_alloc(fr, n = 300)$continuous$detail$.n
  expect_equal(got, 300 * share / sum(share), tolerance = 1e-8)
  for (cost in list(NULL, 7)) {
    fr$unit_cost <- cost
    for (target in list(list(n = 300), list(cv = 0.02))) {
      a <- do.call(n_alloc, c(list(fr), target))
      b <- do.call(n_alloc, c(list(fr, alloc = "neyman"), target))
      expect_identical(a$detail$.n, b$detail$.n)
    }
  }
  set.seed(3)
  y <- rlnorm(2000)
  a <- strata_bound(y, n_strata = 4, cv = 0.03)
  b <- strata_bound(y, n_strata = 4, cv = 0.03, alloc = "neyman")
  expect_identical(a$boundaries, b$boundaries)
  expect_identical(a$strata$n, b$strata$n)
})

test_that("a profile has a class that no result has", {
  profile <- svyplan(deff = 1.5)
  expect_identical(class(profile), "svyplan_profile")
  expect_s3_class(update(profile, deff = 2), "svyplan_profile")
  expect_output(print(profile), "Planning profile")
  expect_error(svyplan(method = "wilson"), "Use 'prop_method'")
})

test_that("the table of an indicator design names the binding row", {
  tab <- data.frame(name = c("a", "b"), p = c(0.3, 0.2), cv = 0.05, icc = 0.05)
  x <- n_cluster(tab, stage_cost = c(ea = 500, hh = 50))
  df <- as.data.frame(x, solution = c("integer", "continuous"))
  expect_named(
    df,
    c(".solution", "ea", "hh", ".total_n", ".cv", ".cost", ".binding")
  )
  expect_identical(df$.binding, c("b", "b"))
  expect_equal(df$.cost, df$ea * (500 + 50 * df$hh))
})
